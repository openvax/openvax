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

"""Command-line interface for ``openvax2``."""

from __future__ import annotations

import argparse
import importlib
import json
import shlex
import sys
from collections.abc import Sequence

from .assemble import assemble_vaxrank_inputs
from .intake import intake_from_sources
from .planner import PipelineInputs, build_plan
from .registry import PRESETS, VALID_BACKENDS, list_presets, list_tools
from .runner import run_pipeline
from .version import __version__


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="openvax2",
        description=(
            "Modern OpenVax end-to-end input pipeline (minibwa, Mutect2, Manta/Sniffles2 SVs, "
            "matched germline, STAR chimeric RNA, Arriba fusions, LILAC + MHC-BAF, T1K, "
            "piscem/oarfish Rust RNA quant) with local & cloud I/O and runplz execution."
        ),
    )
    parser.add_argument("--version", action="version", version=f"openvax2 {__version__}")
    sub = parser.add_subparsers(dest="command", metavar="COMMAND")

    # tools
    p_tools = sub.add_parser("tools", help="List curated optional bioinformatics tools.")
    p_tools.add_argument("--json", dest="output_json", action="store_true", help="Emit JSON.")

    # presets
    p_presets = sub.add_parser("presets", help="List named workflow presets.")
    p_presets.add_argument("--json", dest="output_json", action="store_true", help="Emit JSON.")

    # intake
    p_intake = sub.add_parser(
        "intake",
        help="Extract & classify genomic URIs from vendor PDFs (BostonGene/Tempus), manifests, dirs, or cloud URIs.",
    )
    p_intake.add_argument("sources", nargs="+", help="PDFs, CSV/TSV/TXT/JSON manifests, directories, or URIs.")
    p_intake.add_argument("--sample", default=None, help="Optional sample name override.")
    p_intake.add_argument("--pdf-password", default=None, help="Password for encrypted clinical PDFs.")
    p_intake.add_argument("--output", "-o", default=None, help="Write JSON intake report to this path.")
    p_intake.add_argument("--json", dest="output_json", action="store_true", help="Print JSON report.")

    # run
    p_run = sub.add_parser(
        "run",
        help="Plan, render, and optionally execute an openvax2 pipeline via runplz or locally.",
    )
    p_run.add_argument("--intake", nargs="+", default=None, metavar="SRC", help="Vendor PDF(s), manifest(s), dirs, or URIs to auto-classify.")
    p_run.add_argument("--pdf-password", default=None, help="Password for encrypted clinical PDFs passed to --intake.")
    p_run.add_argument("--sample", default=None, help="Sample identifier.")
    p_run.add_argument("--species", default="human", help="Host species (default: %(default)s).")
    p_run.add_argument("--genome-build", default="GRCh38", help="Reference build: GRCh37 or GRCh38 (default: %(default)s).")
    p_run.add_argument("--long-reads", action="store_true", help="Use long-read aligner/SV/RNA quant (minimap2 + sniffles2 + oarfish).")
    p_run.add_argument("--tumor-purity", type=float, default=None, help="Tumor purity in [0, 1].")
    p_run.add_argument("--tumor-dna-fastq-1", default=None)
    p_run.add_argument("--tumor-dna-fastq-2", default=None)
    p_run.add_argument("--normal-dna-fastq-1", default=None)
    p_run.add_argument("--normal-dna-fastq-2", default=None)
    p_run.add_argument("--tumor-dna-bam", default=None, help="Tumor DNA BAM or CRAM (local, s3://, gs://, https://).")
    p_run.add_argument("--normal-dna-bam", default=None, help="Matched normal DNA BAM or CRAM (local, s3://, gs://, https://).")
    p_run.add_argument("--rna-fastq-1", default=None)
    p_run.add_argument("--rna-fastq-2", default=None)
    p_run.add_argument("--rna-sra-url", default=None, help="RNA SRA URL or bare SRR accession.")
    p_run.add_argument("--rna-bam", default=None, help="Aligned RNA BAM or CRAM.")
    p_run.add_argument("--reference-fasta", default=None)
    p_run.add_argument("--transcriptome-fasta", default=None)
    p_run.add_argument("--annotation-gtf", default=None)
    p_run.add_argument("--star-index", default=None)
    p_run.add_argument("--existing-vcf", default=None)
    p_run.add_argument("--existing-sv-vcf", default=None)
    p_run.add_argument("--existing-germline-vcf", default=None)
    p_run.add_argument("--existing-rna-bam", default=None)
    p_run.add_argument("--existing-fusions", default=None)
    p_run.add_argument("--existing-mhc-alleles", default=None)
    p_run.add_argument("--existing-mhc-status", default=None)
    p_run.add_argument("--existing-gene-expression", default=None)
    p_run.add_argument("--existing-clonality-input", default=None)
    p_run.add_argument("--preset", default="auto", choices=list(PRESETS))
    p_run.add_argument("--tools", default=None, help="Comma-separated tool override (e.g. minibwa,manta,lilac,piscem).")
    p_run.add_argument("--skip-tools", default=None, help="Comma-separated tools to skip.")
    p_run.add_argument("--backend", default="colab", choices=list(VALID_BACKENDS))
    p_run.add_argument("--output", "-o", required=True, help="Output destination: local directory, s3://bucket/prefix, or gs://bucket/prefix.")
    p_run.add_argument("--staging-dir", default=None, help="Local staging directory when --output is s3:// or gs://.")
    p_run.add_argument("--runplz-bin", default=None)
    p_run.add_argument("--max-runtime-seconds", type=int, default=5400)
    p_run.add_argument("--no-high-mem", action="store_true")
    p_run.add_argument("--dry-run", action="store_true", help="Write plan and runplz script without executing.")
    p_run.add_argument("--json", dest="output_json", action="store_true", help="Print JSON output.")

    # assemble
    p_asm = sub.add_parser("assemble", help="Assemble completed pipeline outputs into Vaxrank-ready inputs & flags.")
    p_asm.add_argument("output_dir", help="Local directory containing completed tool outputs.")
    p_asm.add_argument("--sample", default="patient")
    p_asm.add_argument("--tumor-purity", type=float, default=None)
    p_asm.add_argument(
        "--reference-fallback",
        default=None,
        choices=("never", "rna_alt", "always"),
        help="Explicit --reference-fallback policy emitted for Vaxrank (default: 'always' when pairing --bam with --gene-expression).",
    )
    p_asm.add_argument("--json", dest="output_json", action="store_true")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    try:
        argcomplete_mod = importlib.import_module("argcomplete")
        argcomplete_mod.autocomplete(parser)
    except ImportError:
        pass

    args = parser.parse_args(argv)
    if not args.command:
        parser.print_help()
        return 0

    if args.command == "tools":
        if args.output_json:
            print(json.dumps([t.to_dict() for t in list_tools()], indent=2))
        else:
            print("Curated optional openvax2 tools (CPU-only by default):\n")
            for spec in list_tools():
                tag = "auto" if spec.default_in_auto else "opt-in"
                print(f"  {spec.name:<18s} [{tag:<6s} | {spec.species_support:<13s} | ~{spec.recommended_ram_gb:>2d}G] -> {', '.join(spec.produces)}")
                print(f"                     {spec.display_name}: {spec.summary}")
        return 0

    if args.command == "presets":
        if args.output_json:
            print(json.dumps([p.to_dict() for p in list_presets()], indent=2))
        else:
            print("Curated openvax2 presets (CPU-only):\n")
            for p in list_presets():
                tools_s = ", ".join(p.tools) if p.tools else "(inferred from inputs)"
                print(f"  {p.name:<18s} (~{p.recommended_ram_gb:>2d}G)  {p.summary}")
                print(f"                     tools: {tools_s}")
        return 0

    if args.command == "intake":
        report = intake_from_sources(args.sources, sample=args.sample, pdf_password=args.pdf_password)
        if args.output:
            from pathlib import Path

            out_p = Path(args.output)
            out_p.parent.mkdir(parents=True, exist_ok=True)
            out_p.write_text(json.dumps(report.to_dict(), indent=2), encoding="utf-8")
        if args.output_json:
            print(json.dumps(report.to_dict(), indent=2))
        else:
            print(f"Intake report for sample={report.sample} (vendors: {', '.join(report.vendor_hints) or 'generic'}):")
            for item in report.items:
                print(f"  [{item.confidence:<6s}] {item.role:<24s} <- {item.uri}")
            if report.unclassified:
                print(f"  Unclassified ({len(report.unclassified)}): {', '.join(report.unclassified[:5])}")
            for w in report.warnings:
                print(f"  Warning: {w}", file=sys.stderr)
        return 0

    if args.command == "assemble":
        assembled = assemble_vaxrank_inputs(
            args.output_dir,
            sample=args.sample,
            tumor_purity=args.tumor_purity,
            reference_fallback=args.reference_fallback,
        )
        if args.output_json:
            print(json.dumps(assembled.to_dict(), indent=2))
        else:
            print(f"Assembled Vaxrank inputs in {assembled.output_dir}:")
            if assembled.recommended_vaxrank_flags:
                print(f"  vaxrank {shlex.join(assembled.recommended_vaxrank_flags)}")
            for w in assembled.warnings:
                print(f"  Warning: {w}", file=sys.stderr)
        return 0

    if args.command == "run":
        merged_kwargs: dict = {}
        if args.intake:
            intake_report = intake_from_sources(args.intake, sample=args.sample, pdf_password=args.pdf_password)
            merged_kwargs.update(intake_report.slots_dict())

        explicit_fields = (
            "sample", "species", "genome_build", "tumor_dna_fastq_1", "tumor_dna_fastq_2",
            "normal_dna_fastq_1", "normal_dna_fastq_2", "tumor_dna_bam", "normal_dna_bam",
            "rna_fastq_1", "rna_fastq_2", "rna_sra_url", "rna_bam", "reference_fasta",
            "transcriptome_fasta", "annotation_gtf", "star_index", "existing_vcf",
            "existing_sv_vcf", "existing_germline_vcf", "existing_rna_bam", "existing_fusions",
            "existing_mhc_status", "existing_gene_expression", "existing_clonality_input",
            "tumor_purity",
        )
        for field_name in explicit_fields:
            val = getattr(args, field_name)
            if val is not None:
                merged_kwargs[field_name] = val
        if args.long_reads:
            merged_kwargs["long_reads"] = True
        if args.existing_mhc_alleles:
            merged_kwargs["existing_mhc_alleles"] = tuple(
                tok.strip() for tok in args.existing_mhc_alleles.split(",") if tok.strip()
            )
        merged_kwargs.setdefault("sample", "patient")

        skip_tools = tuple(tok.strip() for tok in (args.skip_tools or "").split(",") if tok.strip())
        try:
            inputs = PipelineInputs(**merged_kwargs)
            plan = build_plan(
                inputs,
                output=args.output,
                preset=args.preset,
                tools=args.tools,
                skip_tools=skip_tools,
                backend=args.backend,
                high_mem=not args.no_high_mem,
                max_runtime_seconds=args.max_runtime_seconds,
                local_staging_dir=args.staging_dir,
            )
            result = run_pipeline(plan, execute=not args.dry_run, runplz_bin=args.runplz_bin)
        except (ValueError, FileNotFoundError, RuntimeError) as exc:
            print(f"openvax2: error: {exc}", file=sys.stderr)
            raise SystemExit(2) from exc

        if args.output_json:
            print(json.dumps(result.to_dict(), indent=2))
        else:
            print(f"openvax2 ({plan.preset}) for {plan.inputs.sample} -> {plan.output.raw} [{plan.backend}, CPU-only, ~{plan.recommended_ram_gb}G]:")
            for st in plan.stages:
                print(f"  - {st.tool:<18s} ({st.display_name}): {st.reason}")
            print(f"  Plan:    {result.plan_path}")
            print(f"  Script:  {result.script_path}")
            print(f"  Command: {shlex.join(result.command)}")
        return 0

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
