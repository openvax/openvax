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
    p.add_argument(
        "--output",
        "-o",
        default="./openvax_out",
        help="Output directory (local path required for direct Vaxrank and manifest workflow plans; s3:// and gs:// supported on Magnetar run routes).",
    )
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
    g_ready.add_argument(
        "--mhc-loh-alleles",
        action="append",
        default=None,
        help="HLA/MHC alleles lost via tumor LOH (comma-separated or repeatable).",
    )
    g_ready.add_argument("--mhc-allele-status", default=None, help="MHC allele status TSV (e.g. LILAC + T1K).")
    g_ready.add_argument("--mhc-predictor", default=None, help="MHC predictor for Vaxrank (default: mhcflurry when alleles given).")
    g_ready.add_argument(
        "--fusions",
        action="append",
        default=None,
        metavar="PATH",
        help=(
            "Translated RNA fusion inputs for Vaxrank: Arriba TSV (peptide_sequence), "
            "STAR-Fusion coding-effect TSV (--examine_coding_effect with FUSION_TRANSL), "
            "generic translated TSV, or Isovar fusion JSON (not raw breakpoint tables such as "
            "pbfusion BEDPE or untranslated STAR-Fusion predictions)."
        ),
    )
    g_ready.add_argument("--gene-expression", default=None, help="Linear gene TPM expression table.")
    g_ready.add_argument("--cn-segments", default=None, help="Allele-specific copy-number segments table.")
    g_ready.add_argument("--clonality-input", action="append", default=None, metavar="PATH", help="PURPLE / FACETS / Parakeet clonality & CN input (repeatable).")
    g_ready.add_argument("--purity-evidence", default=None, help="Shared DNA/RNA purity_evidence.v1 JSON.")
    g_ready.add_argument("--tumor-purity", type=float, default=None, help="Tumor purity in [0, 1].")
    g_ready.add_argument(
        "--cancer-type",
        default=None,
        help="Cancer type label (e.g. LUAD, SKCM). On direct Vaxrank DNA-only runs without --rna-bam or --gene-expression, enables cohort proxy expression; when --rna-bam is set without --gene-expression, retained as sample metadata only.",
    )
    g_ready.add_argument("--reference-fallback", default=None, choices=("never", "rna_alt", "always"))
    g_ready.add_argument("--num-workers", type=int, default=None, help="Parallel worker count for Isovar/Vaxrank RNA assembly.")
    g_ready.add_argument(
        "--duplicate-candidates",
        default=None,
        choices=("error", "best", "worst"),
        help="Vaxrank/Topiary duplicate-candidate policy when isoforms produce differing scores (e.g. 'best').",
    )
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
    g_ngs.add_argument("--gpu-type", default=None, help="GPU model label (e.g. G4, L4, A100).")
    g_ngs.add_argument("--force-gpu", action="append", default=None, metavar="STAGE", help="Force a manifest stage ID/glob to its GPU implementation (repeatable).")
    g_ngs.add_argument("--force-cpu", action="append", default=None, metavar="STAGE", help="Force a manifest stage ID/glob to its CPU implementation (repeatable).")
    g_ngs.add_argument("--hifiasm-minisv", action="store_true", help="Include Heng Li hifiasm normal assembly + lh3/minisv SV filtering.")
    g_ngs.add_argument("--personal-normal-refine", action="store_true", help="Enable opt-in 100%%-read hifiasm diploid personal normal & chr6p MHC refinement.")
    g_ngs.add_argument("--pangenome-gfa", default=None, help="Optional HPRC minigraph pangenome GFA path/URI for personal normal refinement.")
    g_ngs.add_argument("--backend", choices=list(VALID_BACKENDS), help="Override the site backend (default local without a profile).")
    g_ngs.add_argument("--ngs-preset", default="auto", help="Magnetar NGS preset override (default: auto).")
    g_ngs.add_argument("--ngs-tools", default=None, help="Comma-separated magnetar tool override.")
    g_ngs.add_argument("--reconcile-vcfs", action="store_true", help="Reconcile multi-modality somatic SNV/SV VCFs before Vaxrank.")
    g_ngs.add_argument("--skip-ngs", action="store_true", help="Force Path 1 (skip magnetar and run Vaxrank directly).")


def _split_csv_flags(values: Sequence[str] | None) -> tuple[str, ...]:
    out: list[str] = []
    for raw in values or ():
        for tok in str(raw).split(","):
            cleaned = tok.strip()
            if cleaned and cleaned not in out:
                out.append(cleaned)
    return tuple(out)


def _request_from_args(args: argparse.Namespace) -> OpenVaxRequest:
    alleles = _split_csv_flags(args.mhc_alleles)
    loh_alleles = _split_csv_flags(args.mhc_loh_alleles)
    clonality_inputs = tuple(args.clonality_input or ())
    return OpenVaxRequest(
        sample=args.sample,
        output_dir=args.output,
        species=args.species,
        genome_build=args.genome_build,
        vcfs=tuple(args.vcf or ()),
        sv_vcfs=tuple(args.sv_vcf or ()),
        germline_vcf=args.germline_vcf,
        rna_bam=args.rna_bam,
        mhc_alleles=alleles,
        mhc_loh_alleles=loh_alleles,
        mhc_allele_status=args.mhc_allele_status,
        mhc_predictor=args.mhc_predictor,
        fusions=tuple(args.fusions or ()),
        gene_expression=args.gene_expression,
        cn_segments=args.cn_segments,
        clonality_input=clonality_inputs[0] if clonality_inputs else None,
        clonality_inputs=clonality_inputs,
        purity_evidence=args.purity_evidence,
        tumor_purity=args.tumor_purity,
        cancer_type=args.cancer_type,
        reference_fallback=args.reference_fallback,
        num_workers=args.num_workers,
        duplicate_candidates=args.duplicate_candidates,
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
        force_gpu=tuple(args.force_gpu or ()),
        force_cpu=tuple(args.force_cpu or ()),
        hifiasm_minisv=bool(args.hifiasm_minisv),
        personal_normal_refine=bool(args.personal_normal_refine),
        pangenome_gfa=args.pangenome_gfa,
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

    for name, description in (("status", "Inspect workflow progress, write status.html, or launch the live web console (--serve)."),
                              ("estimate", "Estimate workflow time and cost from offline rates.")):
        view = sub.add_parser(name, help=description)
        view.add_argument("directory", help="Magnetar workflow directory.")
        view.add_argument("--json", action="store_true")
        if name == "status":
            view.add_argument("--watch", action="store_true")
            view.add_argument("--html", action="store_true")
            view.add_argument("--serve", action="store_true", help="Serve the live auto-updating Magnetar web console.")
            view.add_argument("--host", default=None, help="Bind host for --serve (default: 127.0.0.1).")
            view.add_argument("--port", type=int, default=None, help="Bind port for --serve (default: 8765).")
            view.add_argument("--publish-uri", default=None, help="Optional local dir or gs:// URI to publish live snapshots during --serve.")
            view.add_argument("--stage", default=None, help="Inspect one stage and its scheduling decisions.")
            view.add_argument("--at", default=None, help="Replay dispatch at an ISO 8601 timestamp with timezone.")
            view.add_argument("--prebake-progress", default=None, help="Explicit path to prebake-progress.json/.jsonl.")
        else:
            view.add_argument("--rates", help="Site rate card JSON.")

    for name, description in (
        ("schedule", "Plan machines, sharding, and canonical CPU/GPU tool choices via `magnetar schedule`."),
        ("report", "Generate an end-of-run execution report (machines, tools, timings, data) via `magnetar report`."),
        ("dossier", "Build a self-contained HTML/SVG + JSON Sample Dossier via `magnetar dossier`."),
    ):
        p_fwd = sub.add_parser(name, help=description)
        p_fwd.add_argument("magnetar_args", nargs=argparse.REMAINDER, help=f"Arguments forwarded verbatim to `magnetar {name}`.")

    # ngs pass-through directly to magnetar
    p_ngs = sub.add_parser("ngs", help="Delegate directly to `magnetar` for heavy NGS commands (intake, workflow, consensus, tools).")
    p_ngs.add_argument("magnetar_args", nargs=argparse.REMAINDER, help="Arguments forwarded verbatim to `magnetar`.")

    return parser


_PASSTHROUGH_SUBCOMMANDS = frozenset({"ngs", "schedule", "report", "dossier"})


def _parse_passthrough(argv: Sequence[str] | None) -> argparse.Namespace | None:
    """Bypass argparse flag parsing for Magnetar pass-through subcommands (e.g. ``openvax dossier --patient ...``)."""
    tokens = list(sys.argv[1:] if argv is None else argv)
    force_color: bool | None = None
    idx = 0
    while idx < len(tokens):
        tok = tokens[idx]
        if tok == "--color":
            if force_color is False:
                return None  # let argparse report mutually exclusive error
            force_color = True
            idx += 1
        elif tok == "--no-color":
            if force_color is True:
                return None
            force_color = False
            idx += 1
        else:
            break
    if idx >= len(tokens) or tokens[idx] not in _PASSTHROUGH_SUBCOMMANDS:
        return None
    subcmd = tokens[idx]
    rest = tokens[idx + 1 :]
    if rest in (["-h"], ["--help"]):
        return None
    return argparse.Namespace(command=subcmd, force_color=force_color, magnetar_args=rest)


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = _parse_passthrough(argv) or parser.parse_args(argv)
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

    if args.command in ("ngs", "status", "estimate", "schedule", "report", "dossier"):
        mag_bin = shutil.which("magnetar")
        if mag_bin is None:
            print(
                f"{st.red('openvax:', bold=True)} `magnetar` is not installed on PATH.\n"
                f"  Install the heavy NGS companion with: {st.cyan('pip install git+https://github.com/openvax/magnetar.git')}",
                file=sys.stderr,
            )
            return 2
        if args.command in ("status", "estimate"):
            forwarded = [args.command, args.directory]
            for flag in ("watch", "html", "serve", "json"):
                if getattr(args, flag, False):
                    forwarded.append("--" + flag)
            for opt, attr in (
                ("--rates", "rates"),
                ("--host", "host"),
                ("--port", "port"),
                ("--publish-uri", "publish_uri"),
                ("--stage", "stage"),
                ("--at", "at"),
                ("--prebake-progress", "prebake_progress"),
            ):
                val = getattr(args, attr, None)
                if val is not None:
                    forwarded.extend([opt, str(val)])
            proc = subprocess.run([mag_bin, *forwarded], check=False)
            if proc.returncode == 2:
                print(f"Check the workflow directory and that your Magnetar supports `magnetar {args.command}`.",
                      file=sys.stderr)
            return int(proc.returncode)
        forwarded = list(args.magnetar_args or ())
        if forwarded and forwarded[0] == "--":
            forwarded = forwarded[1:]
        if args.command != "ngs":
            forwarded = [args.command, *forwarded]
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
