# PYTHON_ARGCOMPLETE_OK
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Friendly, colorful, lightweight CLI front door to the OpenVax ecosystem."""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
from collections.abc import Sequence

from .guide import (
    check_environment,
    render_check_report,
    render_route_plan,
    render_welcome_guide,
)
from .router import (
    OPENVAX_PATHS,
    PATH_MULTIMODAL,
    VALID_BACKENDS,
    OpenVaxRequest,
    execute_route,
    route_request,
)
from .style import Styler, should_use_color
from .version import __version__


def _add_pipeline_input_flags(p: argparse.ArgumentParser) -> None:
    """Attach both ready Vaxrank input flags and optional Magnetar NGS input flags."""
    p.add_argument("--sample", default="patient", help="Patient / sample identifier (default: %(default)s).")
    p.add_argument("--output", "-o", default="./openvax_out", help="Output directory or cloud URI (s3://, gs://).")
    p.add_argument("--species", default="human", help="Host species (default: %(default)s).")
    p.add_argument("--genome-build", default="GRCh38", help="Reference genome build (default: %(default)s).")

    # Path 1: Ready Vaxrank / tumor-specific antigen inputs (skip heavy NGS!)
    g_ready = p.add_argument_group("Ready Vaxrank Inputs (Path 1 — skips heavy NGS completely)")
    g_ready.add_argument("--vcf", action="append", default=None, metavar="PATH", help="Somatic SNV/indel or SV VCF (repeatable).")
    g_ready.add_argument("--sv-vcf", action="append", default=None, metavar="PATH", help="Somatic structural variant VCF (repeatable).")
    g_ready.add_argument("--germline-vcf", default=None, help="Matched normal germline VCF (for Isovar cis-phasing).")
    g_ready.add_argument("--rna-bam", "--bam", dest="rna_bam", default=None, help="Aligned tumor RNA BAM or CRAM.")
    g_ready.add_argument(
        "--mhc-alleles",
        action="append",
        default=None,
        help="Patient HLA/MHC alleles (comma-separated or repeatable, e.g. HLA-A*02:01,HLA-B*07:02).",
    )
    g_ready.add_argument("--mhc-allele-status", default=None, help="MHC allele status TSV (e.g. LILAC + T1K).")
    g_ready.add_argument("--mhc-predictor", default=None, help="MHC predictor for Vaxrank (default: mhcflurry when alleles given).")
    g_ready.add_argument("--fusions", action="append", default=None, metavar="PATH", help="RNA fusion predictions TSV (Arriba / STAR-Fusion / pbfusion).")
    g_ready.add_argument("--gene-expression", default=None, help="Linear gene TPM expression table.")
    g_ready.add_argument("--cn-segments", default=None, help="Allele-specific copy-number segments table.")
    g_ready.add_argument("--clonality-input", default=None, help="PURPLE / FACETS clonality & CN input.")
    g_ready.add_argument("--purity-evidence", default=None, help="Shared DNA/RNA purity_evidence.v1 JSON.")
    g_ready.add_argument("--tumor-purity", type=float, default=None, help="Tumor purity in [0, 1].")
    g_ready.add_argument("--cancer-type", default=None, help="Cancer type label (e.g. LUAD, SKCM).")
    g_ready.add_argument("--reference-fallback", default=None, choices=("never", "rna_alt", "always"))
    g_ready.add_argument("--vaxrank-arg", action="append", default=None, metavar="ARG", help="Extra arg forwarded to vaxrank (repeatable).")

    # Paths 2-4: Optional raw NGS inputs (delegates heavy prep to magnetar)
    g_ngs = p.add_argument_group("Optional Raw NGS Inputs (Paths 2-4 — automatically delegates heavy prep to `magnetar`)")
    g_ngs.add_argument("--manifest", default=None, help="Multi-modality PatientManifest JSON/YAML (Path 4).")
    g_ngs.add_argument("--run-name", help="Short description for a new Magnetar run under --output.")
    g_ngs.add_argument("--profile", help="Magnetar site profile for a manifest workflow.")
    g_ngs.add_argument("--allow-realign", action="store_true", help="Permit realignment explicitly marked in a manifest.")
    g_ngs.add_argument("--worker-lifetime-seconds", type=int, help="Require runplz to bound each submitted VM lifetime.")
    g_ngs.add_argument("--submit-workflow", action="store_true",
                       help="Submit the compiled manifest driver through runplz. May start paid workers.")
    g_ngs.add_argument("--intake", nargs="+", default=None, metavar="SRC", help="Vendor PDF (BostonGene/Tempus), manifest, dir, or cloud URIs.")
    g_ngs.add_argument("--pdf-password", default=None, help="Password for encrypted clinical delivery PDFs.")
    g_ngs.add_argument("--tumor-dna-fastq-1", default=None)
    g_ngs.add_argument("--tumor-dna-fastq-2", default=None)
    g_ngs.add_argument("--normal-dna-fastq-1", default=None)
    g_ngs.add_argument("--normal-dna-fastq-2", default=None)
    g_ngs.add_argument("--tumor-dna-bam", default=None, help="Tumor DNA BAM/CRAM needing calling or HLA slicing.")
    g_ngs.add_argument("--normal-dna-bam", default=None, help="Matched normal DNA BAM/CRAM.")
    g_ngs.add_argument("--rna-fastq-1", default=None)
    g_ngs.add_argument("--rna-fastq-2", default=None)
    g_ngs.add_argument("--rna-sra-url", default=None, help="RNA SRA URL or accession (e.g. SRR8615617).")
    g_ngs.add_argument("--reference-fasta", default=None)
    g_ngs.add_argument("--transcriptome-fasta", default=None)
    g_ngs.add_argument("--annotation-gtf", default=None)
    g_ngs.add_argument("--long-reads", action="store_true", help="Enable ONT/PacBio long-read mode in magnetar.")
    g_ngs.add_argument("--gpu", dest="use_gpu", action="store_true", help="Enable GPU acceleration (Parabricks / DeepSomatic / ClairS) in magnetar.")
    g_ngs.add_argument("--gpu-type", default=None, help="GPU model label (e.g. L4, A100).")
    g_ngs.add_argument("--hifiasm-minisv", action="store_true", help="Include Heng Li hifiasm normal assembly + lh3/minisv SV filtering.")
    g_ngs.add_argument("--backend", choices=list(VALID_BACKENDS), help="Override the site backend (default local without a profile).")
    g_ngs.add_argument("--ngs-preset", default="auto", help="Magnetar NGS preset override (default: auto).")
    g_ngs.add_argument("--ngs-tools", default=None, help="Comma-separated magnetar tool override.")
    g_ngs.add_argument("--reconcile-vcfs", action="store_true", help="Reconcile multi-modality somatic SNV/SV VCFs before Vaxrank.")
    g_ngs.add_argument("--skip-ngs", action="store_true", help="Force Path 1 (skip magnetar and run Vaxrank directly).")


def _request_from_args(args: argparse.Namespace) -> OpenVaxRequest:
    alleles: list[str] = []
    for raw in args.mhc_alleles or ():
        for tok in str(raw).split(","):
            cleaned = tok.strip()
            if cleaned and cleaned not in alleles:
                alleles.append(cleaned)
    return OpenVaxRequest(
        sample=args.sample,
        output_dir=args.output,
        species=args.species,
        genome_build=args.genome_build,
        vcfs=tuple(args.vcf or ()),
        sv_vcfs=tuple(args.sv_vcf or ()),
        germline_vcf=args.germline_vcf,
        rna_bam=args.rna_bam,
        mhc_alleles=tuple(alleles),
        mhc_allele_status=args.mhc_allele_status,
        mhc_predictor=args.mhc_predictor,
        fusions=tuple(args.fusions or ()),
        gene_expression=args.gene_expression,
        cn_segments=args.cn_segments,
        clonality_input=args.clonality_input,
        purity_evidence=args.purity_evidence,
        tumor_purity=args.tumor_purity,
        cancer_type=args.cancer_type,
        reference_fallback=args.reference_fallback,
        vaxrank_extra_args=tuple(args.vaxrank_arg or ()),
        manifest=args.manifest,
        intake=tuple(args.intake or ()),
        pdf_password=args.pdf_password,
        tumor_dna_fastq_1=args.tumor_dna_fastq_1,
        tumor_dna_fastq_2=args.tumor_dna_fastq_2,
        normal_dna_fastq_1=args.normal_dna_fastq_1,
        normal_dna_fastq_2=args.normal_dna_fastq_2,
        tumor_dna_bam=args.tumor_dna_bam,
        normal_dna_bam=args.normal_dna_bam,
        rna_fastq_1=args.rna_fastq_1,
        rna_fastq_2=args.rna_fastq_2,
        rna_sra_url=args.rna_sra_url,
        reference_fasta=args.reference_fasta,
        transcriptome_fasta=args.transcriptome_fasta,
        annotation_gtf=args.annotation_gtf,
        skip_ngs=bool(args.skip_ngs),
        long_reads=bool(args.long_reads),
        use_gpu=bool(args.use_gpu),
        gpu_type=args.gpu_type,
        hifiasm_minisv=bool(args.hifiasm_minisv),
        backend=args.backend,
        run_name=args.run_name,
        profile=args.profile,
        submit_workflow=args.submit_workflow,
        allow_realign=args.allow_realign,
        worker_lifetime_seconds=args.worker_lifetime_seconds,
        ngs_preset=args.ngs_preset,
        ngs_tools=args.ngs_tools,
        reconcile_vcfs=bool(args.reconcile_vcfs),
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="openvax",
        description=(
            "Lightweight, friendly CLI for OpenVax neoantigen / tumor-specific antigen (TSA) prediction: "
            "runs Vaxrank directly when VCFs/RNA/HLA are ready, or delegates heavy NGS prep to `magnetar`."
        ),
    )
    parser.add_argument("--version", action="version", version=f"openvax {__version__}")
    color_grp = parser.add_mutually_exclusive_group()
    color_grp.add_argument("--color", dest="force_color", action="store_true", default=None, help="Force ANSI color output.")
    color_grp.add_argument("--no-color", dest="force_color", action="store_false", help="Disable ANSI color output.")

    sub = parser.add_subparsers(dest="command", metavar="COMMAND")

    # guide / paths
    p_guide = sub.add_parser("guide", aliases=["paths"], help="Show the colorful visual guide to OpenVax and its 4 paths.")
    p_guide.add_argument("--json", dest="output_json", action="store_true", help="Emit path definitions as JSON.")

    # check / doctor
    p_check = sub.add_parser("check", aliases=["doctor"], help="Check which OpenVax tools and paths are ready locally.")
    p_check.add_argument("--json", dest="output_json", action="store_true", help="Emit readiness report as JSON.")

    # explain (dry-run router preview)
    p_exp = sub.add_parser("explain", aliases=["plan"], help="Explain which path & commands your inputs will take (without executing).")
    _add_pipeline_input_flags(p_exp)
    p_exp.add_argument("--json", dest="output_json", action="store_true", help="Emit route plan as JSON.")

    # run
    p_run = sub.add_parser("run", help="Auto-route inputs: run Vaxrank directly (Path 1), or run Magnetar NGS -> Vaxrank (Paths 2-4).")
    _add_pipeline_input_flags(p_run)
    p_run.add_argument("--dry-run", action="store_true", help="Print the chosen path & commands without executing.")
    p_run.add_argument("--json", dest="output_json", action="store_true", help="Emit route decision as JSON.")

    for name, description in (("status", "Inspect workflow progress or write a local HTML timeline."),
                              ("estimate", "Estimate workflow time and cost from offline rates.")):
        view = sub.add_parser(name, help=description)
        view.add_argument("directory", help="Magnetar workflow directory.")
        view.add_argument("--json", action="store_true")
        if name == "status":
            view.add_argument("--watch", action="store_true")
            view.add_argument("--html", action="store_true")
        else:
            view.add_argument("--rates", help="Site rate card JSON.")

    # ngs pass-through directly to magnetar
    p_ngs = sub.add_parser("ngs", help="Delegate directly to `magnetar` for heavy NGS commands (intake, workflow, consensus, tools).")
    p_ngs.add_argument("magnetar_args", nargs=argparse.REMAINDER, help="Arguments forwarded verbatim to `magnetar`.")

    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    use_color = should_use_color(force=args.force_color)
    st = Styler(color=use_color)

    if not args.command:
        print(render_welcome_guide(color=use_color))
        return 0

    if args.command in ("guide", "paths"):
        if args.output_json:
            payload = [
                {
                    "path_id": p.path_id,
                    "number": p.number,
                    "title": p.title,
                    "badge": p.badge,
                    "starts_with": p.starts_with,
                    "runs": p.runs,
                    "skips": p.skips,
                    "typical_time": p.typical_time,
                    "example_cmd": p.example_cmd,
                }
                for p in OPENVAX_PATHS
            ]
            print(json.dumps(payload, indent=2))
        else:
            print(render_welcome_guide(color=use_color))
        return 0

    if args.command in ("check", "doctor"):
        report = check_environment()
        if args.output_json:
            print(json.dumps(report.to_dict(), indent=2))
        else:
            print(render_check_report(report, color=use_color))
        return 0

    if args.command in ("ngs", "status", "estimate"):
        mag_bin = shutil.which("magnetar")
        if mag_bin is None:
            print(
                f"{st.red('openvax:', bold=True)} `magnetar` is not installed on PATH.\n"
                f"  Install the heavy NGS companion with: {st.cyan('pip install git+https://github.com/openvax/magnetar.git')}",
                file=sys.stderr,
            )
            return 2
        if args.command != "ngs":
            forwarded = [args.command, args.directory]
            for flag in ("watch", "html", "json"):
                if getattr(args, flag, False):
                    forwarded.append("--" + flag)
            if getattr(args, "rates", None):
                forwarded.extend(["--rates", args.rates])
            proc = subprocess.run([mag_bin, *forwarded], check=False)
            if proc.returncode == 2:
                print(f"Check the workflow directory and that your Magnetar supports `magnetar {args.command}`.",
                      file=sys.stderr)
            return int(proc.returncode)
        forwarded = list(args.magnetar_args or ())
        if forwarded and forwarded[0] == "--":
            forwarded = forwarded[1:]
        proc = subprocess.run([mag_bin, *forwarded], check=False)
        return int(proc.returncode)

    if args.command in ("explain", "plan", "run"):
        try:
            req = _request_from_args(args)
            decision = route_request(req)
        except ValueError as exc:
            print(f"{st.red('openvax: error:', bold=True)} {exc}", file=sys.stderr)
            return 2

        preview = args.command in ("explain", "plan") or getattr(args, "dry_run", False)
        workflow_json = args.output_json and not preview and decision.path_id == PATH_MULTIMODAL
        if args.output_json and not workflow_json:
            print(json.dumps(decision.to_dict(), indent=2))
        elif not args.output_json:
            print(render_route_plan(decision, color=use_color))

        if preview:
            return 0

        try:
            return execute_route(decision, dry_run=False, workflow_json=workflow_json)
        except (ValueError, OSError, RuntimeError) as exc:
            print(f"{st.red('openvax: error:', bold=True)} {exc}", file=sys.stderr)
            return 2

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
