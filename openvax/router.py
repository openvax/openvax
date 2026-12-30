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

"""Lightweight path router for OpenVax neoantigen / tumor-specific antigen prediction.

Decides cleanly between:
1. **Direct Vaxrank** (skips heavy NGS completely when VCFs / RNA BAM / MHC alleles are ready)
2. **Hybrid Prep (`magnetar` lightweight slice/prep -> `vaxrank`)** when VCFs exist but HLA/RNA prep is still needed
3. **Full Heavy NGS (`magnetar` on `runplz` -> `vaxrank`)** when starting from raw DNA/RNA FASTQs, DNA BAM/CRAMs, or vendor PDFs
4. **Multi-Modality Cohort (`magnetar workflow` + `consensus` -> `vaxrank`)** when starting from a multi-assay `PatientManifest`
"""

from __future__ import annotations

import csv
import gzip
import json
import shutil
import subprocess
import sys
from collections.abc import Sequence
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

PATH_DIRECT = "direct_vaxrank"
PATH_HYBRID = "hybrid_magnetar"
PATH_RAW_NGS = "full_magnetar"
PATH_MULTIMODAL = "multimodal_magnetar"

VALID_BACKENDS = ("local", "slurm", "modal", "gcp", "colab", "brev", "aws", "ssh")
VALID_REFERENCE_FALLBACKS = ("never", "rna_alt", "always")


@dataclass(frozen=True)
class PathDescription:
    """Human-friendly metadata for one of the four paths through OpenVax."""

    path_id: str
    number: int
    title: str
    badge: str
    tone: str
    starts_with: str
    runs: str
    skips: str
    typical_time: str
    example_cmd: str


OPENVAX_PATHS: tuple[PathDescription, ...] = (
    PathDescription(
        path_id=PATH_DIRECT,
        number=1,
        title="Ready-to-Rank (Direct Vaxrank)",
        badge="FASTEST • NO HEAVY NGS",
        tone="green",
        starts_with="Somatic VCF(s) + Tumor RNA BAM + HLA alleles (optional: SV VCF, fusions, gene TPM, CN/purity)",
        runs="vaxrank (varcode -> isovar -> mhctools/mhcflurry -> ranked vaccine peptides)",
        skips="Magnetar NGS alignment, variant calling, and fusion calling completely",
        typical_time="Minutes on a laptop or single CPU node",
        example_cmd="openvax run --vcf somatic.vcf.gz --rna-bam tumor.rna.bam --mhc-alleles HLA-A*02:01,HLA-B*07:02 -o ./out",
    ),
    PathDescription(
        path_id=PATH_HYBRID,
        number=2,
        title="Hybrid Prep (Light Magnetar -> Vaxrank)",
        badge="PARTIAL NGS PREP",
        tone="cyan",
        starts_with="Somatic VCF(s) already called, PLUS raw RNA FASTQs or remote DNA BAM/CRAM needing HLA/LOH/TPM",
        runs="magnetar lightweight prep (Parakeet CN/LOH/HLA + LILAC/T1K + piscem/oarfish/spearfish TPM) -> vaxrank",
        skips="Full DNA alignment and somatic SNV/indel calling (reuses your existing VCFs)",
        typical_time="~15-45 min on CPU (slices MHC from remote S3/GCS BAM/CRAM without full download)",
        example_cmd="openvax run --vcf somatic.vcf.gz --tumor-dna-bam s3://bucket/t.cram --rna-fastq-1 r1.fq.gz -o ./out",
    ),
    PathDescription(
        path_id=PATH_RAW_NGS,
        number=3,
        title="Raw Sequencing or Vendor PDF (Magnetar -> Vaxrank)",
        badge="HEAVY NGS VIA MAGNETAR",
        tone="magenta",
        starts_with="Raw Tumor/Normal DNA + Tumor RNA FASTQs (Illumina, ONT, or PacBio HiFi) or clinical PDF (BostonGene/Tempus)",
        runs="magnetar on runplz (GPU Parabricks / minimap2, DeepSomatic/Severus, STAR+Arriba, Parakeet CN/LOH/HLA/clonality, sample report) -> vaxrank",
        skips="Nothing — runs full end-to-end NGS preparation and hands assembled outputs straight to vaxrank",
        typical_time="<1 hr on GPU cloud (GCP/Modal) to hours on CPU Slurm/HPC depending on depth",
        example_cmd="openvax run --intake delivery.pdf --backend slurm --gpu -o gs://bucket/patient1",
    ),
    PathDescription(
        path_id=PATH_MULTIMODAL,
        number=4,
        title="Multi-Modality Patient (7-Assay Manifest -> Consensus -> Vaxrank)",
        badge="MULTI-CONTAINER RUNPLZ",
        tone="yellow",
        starts_with="PatientManifest JSON combining Illumina WES/WGS + ONT/PacBio WGS + bulk & single-cell RNA",
        runs="Magnetar builds a plan. Add --submit-workflow to execute it and run Vaxrank.",
        skips="Single-container bottlenecks — right-sizes GPU, CPU, and high-RAM steps automatically",
        typical_time="Parallel waves on Slurm HPC (Apptainer/Singularity), GCP, Modal, Brev, or AWS",
        example_cmd="openvax run --manifest patient.manifest.json --backend slurm --gpu -o ./patient1_out",
    ),
)

PATHS_BY_ID: dict[str, PathDescription] = {p.path_id: p for p in OPENVAX_PATHS}


@dataclass(frozen=True)
class OpenVaxRequest:
    """Unified lightweight request accepting either ready Vaxrank inputs or raw NGS inputs."""

    sample: str = "patient"
    output_dir: str = "./openvax_out"
    species: str = "human"
    genome_build: str = "GRCh38"

    # Ready Vaxrank / tumor-specific antigen inputs (Path 1: skip NGS!)
    vcfs: tuple[str, ...] = field(default_factory=tuple)
    sv_vcfs: tuple[str, ...] = field(default_factory=tuple)
    germline_vcf: str | None = None
    rna_bam: str | None = None
    mhc_alleles: tuple[str, ...] = field(default_factory=tuple)
    mhc_loh_alleles: tuple[str, ...] = field(default_factory=tuple)
    mhc_allele_status: str | None = None
    mhc_predictor: str | None = None
    fusions: tuple[str, ...] = field(default_factory=tuple)
    gene_expression: str | None = None
    cn_segments: str | None = None
    clonality_input: str | None = None
    clonality_inputs: tuple[str, ...] = field(default_factory=tuple)
    purity_evidence: str | None = None
    tumor_purity: float | None = None
    cancer_type: str | None = None
    reference_fallback: str | None = None
    num_workers: int | None = None
    duplicate_candidates: str | None = None
    vaxrank_extra_args: tuple[str, ...] = field(default_factory=tuple)

    # Raw NGS / Magnetar inputs (Paths 2-4)
    manifest: str | None = None
    intake: tuple[str, ...] = field(default_factory=tuple)
    pdf_password: str | None = None
    tumor_dna_fastq_1: str | None = None
    tumor_dna_fastq_2: str | None = None
    normal_dna_fastq_1: str | None = None
    normal_dna_fastq_2: str | None = None
    tumor_dna_bam: str | None = None
    normal_dna_bam: str | None = None
    rna_fastq_1: str | None = None
    rna_fastq_2: str | None = None
    rna_sra_url: str | None = None
    reference_fasta: str | None = None
    transcriptome_fasta: str | None = None
    annotation_gtf: str | None = None

    # Execution controls
    skip_ngs: bool = False
    long_reads: bool = False
    use_gpu: bool = False
    gpu_type: str | None = None
    force_gpu: tuple[str, ...] = field(default_factory=tuple)
    force_cpu: tuple[str, ...] = field(default_factory=tuple)
    hifiasm_minisv: bool = False
    personal_normal_refine: bool = False
    pangenome_gfa: str | None = None
    backend: str | None = None
    ngs_preset: str = "auto"
    ngs_tools: str | None = None
    reconcile_vcfs: bool = False
    run_name: str | None = None
    profile: str | None = None
    submit_workflow: bool = False
    allow_realign: bool = False
    worker_lifetime_seconds: int | None = None

    def __post_init__(self) -> None:
        b = str(self.backend or "local").strip().lower()
        if b not in VALID_BACKENDS:
            raise ValueError(f"Unknown backend {self.backend!r}; choose from: {', '.join(VALID_BACKENDS)}")
        if self.backend is not None or not self.profile:
            object.__setattr__(self, "backend", b)
        if (self.profile or self.submit_workflow or self.allow_realign) and (not self.manifest or self.skip_ngs):
            raise ValueError("Workflow submission, site profiles and realignment require a manifest route.")
        if self.worker_lifetime_seconds is not None and (
            not self.submit_workflow or type(self.worker_lifetime_seconds) is not int or self.worker_lifetime_seconds < 1
        ):
            raise ValueError("--worker-lifetime-seconds requires a positive integer and --submit-workflow.")
        if self.run_name is not None and not self.run_name.strip():
            raise ValueError("--run-name requires a description.")
        if self.tumor_purity is not None and not (0.0 <= float(self.tumor_purity) <= 1.0):
            raise ValueError(f"tumor_purity must be in [0.0, 1.0]; got {self.tumor_purity!r}")
        if self.num_workers is not None and (type(self.num_workers) is not int or self.num_workers < 1):
            raise ValueError(f"num_workers must be a positive integer; got {self.num_workers!r}")
        if self.duplicate_candidates is not None and self.duplicate_candidates not in ("error", "best", "worst"):
            raise ValueError(
                f"duplicate_candidates must be 'error', 'best', or 'worst'; got {self.duplicate_candidates!r}"
            )
        if self.reference_fallback is not None and self.reference_fallback not in VALID_REFERENCE_FALLBACKS:
            raise ValueError(
                f"reference_fallback must be one of {', '.join(VALID_REFERENCE_FALLBACKS)}; "
                f"got {self.reference_fallback!r}"
            )
        if self.tumor_dna_fastq_2 and not self.tumor_dna_fastq_1:
            raise ValueError("--tumor-dna-fastq-2 requires --tumor-dna-fastq-1.")
        if self.normal_dna_fastq_2 and not self.normal_dna_fastq_1:
            raise ValueError("--normal-dna-fastq-2 requires --normal-dna-fastq-1.")
        if self.rna_fastq_2 and not self.rna_fastq_1:
            raise ValueError("--rna-fastq-2 requires --rna-fastq-1.")
        if self.pdf_password and not self.intake:
            raise ValueError("--pdf-password requires --intake.")
        merged_clonality: list[str] = []
        if self.clonality_input:
            merged_clonality.append(self.clonality_input)
        for item in self.clonality_inputs:
            if item and item not in merged_clonality:
                merged_clonality.append(item)
        if merged_clonality:
            object.__setattr__(self, "clonality_inputs", tuple(merged_clonality))
            if self.clonality_input is None:
                object.__setattr__(self, "clonality_input", merged_clonality[0])

    @property
    def has_raw_ngs_inputs(self) -> bool:
        return any(
            bool(val)
            for val in (
                self.manifest,
                self.intake,
                self.tumor_dna_fastq_1,
                self.normal_dna_fastq_1,
                self.tumor_dna_bam,
                self.normal_dna_bam,
                self.rna_fastq_1,
                self.rna_sra_url,
            )
        )

    @property
    def has_ready_variant_inputs(self) -> bool:
        return bool(self.vcfs or self.sv_vcfs or self.fusions)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class StepPreview:
    """One human-readable stage in the routed execution plan."""

    name: str
    engine: str  # "magnetar", "runplz", "vaxrank", "skip"
    status: str  # "run", "skip"
    detail: str

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class RouteDecision:
    """Resolved execution plan produced by :func:`route_request`."""

    path_id: str
    reason: str
    runs_magnetar: bool
    runs_vaxrank: bool
    steps: tuple[StepPreview, ...]
    commands: tuple[tuple[str, ...], ...]
    warnings: tuple[str, ...] = field(default_factory=tuple)
    missing_for_direct: tuple[str, ...] = field(default_factory=tuple)
    output_dir: str = "./openvax_out"
    generated_files: tuple[tuple[str, str], ...] = field(default_factory=tuple)

    @property
    def preview_commands(self) -> tuple[tuple[str, ...], ...]:
        return tuple(
            tuple("<redacted>" if idx and cmd[idx - 1] == "--pdf-password" else arg for idx, arg in enumerate(cmd))
            for cmd in self.commands
        )

    @property
    def path_info(self) -> PathDescription:
        return PATHS_BY_ID[self.path_id]

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema": "openvax.route_decision.v1",
            "path_id": self.path_id,
            "path_title": self.path_info.title,
            "reason": self.reason,
            "runs_magnetar": self.runs_magnetar,
            "runs_vaxrank": self.runs_vaxrank,
            "output_dir": self.output_dir,
            "steps": [s.to_dict() for s in self.steps],
            "commands": [list(cmd) for cmd in self.preview_commands],
            "generated_files": [path for path, _ in self.generated_files],
            "warnings": list(self.warnings),
            "missing_for_direct": list(self.missing_for_direct),
        }


def is_remote_uri(path: str) -> bool:
    """Return True when ``path`` is a remote URI such as ``s3://`` or ``gs://``.

    Parameters
    ----------
    path : str
        Local filesystem path or remote URI.

    Returns
    -------
    bool
        ``True`` if ``path`` contains a URI scheme separator ``://``.
    """
    return "://" in str(path)


def needs_vaxrank_input_manifest(req: OpenVaxRequest) -> bool:
    """Return True when direct Vaxrank requires ``--input-manifest`` for fusion inputs.

    Vaxrank requires ``vaxrank.input_manifest.v1`` whenever fusion inputs are
    combined with direct VCF/BAM inputs or when pooling multiple fusion files.

    Parameters
    ----------
    req : OpenVaxRequest
        Parsed OpenVax routing request.

    Returns
    -------
    bool
        ``True`` when ``--input-manifest`` must be emitted instead of ``--fusions``.
    """
    if not req.fusions:
        return False
    return bool(req.vcfs or req.sv_vcfs or req.rna_bam) or len(req.fusions) > 1


def vaxrank_input_manifest_path(req: OpenVaxRequest) -> Path:
    """Return the local ``vaxrank.input_manifest.v1`` JSON path for a direct request.

    Parameters
    ----------
    req : OpenVaxRequest
        Parsed OpenVax routing request with a local ``output_dir``.

    Returns
    -------
    Path
        Path to ``<output_dir>/vaxrank/<sample>.input_manifest.json``.
    """
    return Path(req.output_dir) / "vaxrank" / f"{req.sample}.input_manifest.json"


def build_vaxrank_input_manifest(req: OpenVaxRequest) -> dict[str, Any]:
    """Build a ``vaxrank.input_manifest.v1`` document for joint or multi-fusion ranking.

    Parameters
    ----------
    req : OpenVaxRequest
        Direct Vaxrank request containing one or more fusion tables.

    Returns
    -------
    dict[str, Any]
        JSON-serializable ``vaxrank.input_manifest.v1`` document accepted by
        Vaxrank's YAML/JSON input-manifest loader.
    """
    if not req.fusions:
        raise ValueError("build_vaxrank_input_manifest requires at least one fusion input.")
    doc: dict[str, Any] = {
        "schema": "vaxrank.input_manifest.v1",
        "patient_id": req.sample,
    }
    if req.genome_build:
        doc["reference_assembly"] = req.genome_build
    if req.species:
        doc["host_species"] = req.species
    if req.mhc_alleles:
        doc["mhc_alleles"] = list(req.mhc_alleles)
    doc["inputs"] = [
        {
            "format": "fusions",
            "path": fpath if is_remote_uri(fpath) else str(Path(fpath).expanduser().resolve()),
        }
        for fpath in req.fusions
    ]
    if req.vcfs or req.sv_vcfs or req.rna_bam:
        doc["direct"] = {}
    return doc


def encode_magnetar_vaxrank_args(tokens: Sequence[str]) -> list[str]:
    """Encode forwarded Vaxrank tokens for ``magnetar run --vaxrank-arg``.

    Uses ``--vaxrank-arg=<token>`` so option tokens starting with ``-`` (such as
    ``--num-workers`` or ``--duplicate-candidates``) are parsed as values rather
    than separate Magnetar CLI flags, preserving exact token ordering.

    Parameters
    ----------
    tokens : Sequence[str]
        Ordered Vaxrank CLI argument tokens to forward.

    Returns
    -------
    list[str]
        Encoded ``--vaxrank-arg=<token>`` arguments for ``magnetar run``.
    """
    return [f"--vaxrank-arg={tok}" for tok in tokens]


_TRANSLATED_FUSION_COLUMNS = frozenset({
    "peptide_sequence",
    "protein_sequence",
    "fusion_protein",
    "fusion_transl",
    "fusion_peptide",
    "sequence",
})


def is_isovar_fusion_payload(payload: Any) -> bool:
    """Return True when a parsed JSON payload matches Isovar's candidate/fusion formats.

    Accepts a per-family Isovar result mapping (``schema`` starting with
    ``"isovar."``), a serialized ``RNACandidateSet`` mapping (``candidates``
    list plus ``evidence_sets`` without ``schema``), or a non-empty list of
    such mappings.

    Parameters
    ----------
    payload : Any
        Parsed JSON value loaded from a candidate fusion JSON file.

    Returns
    -------
    bool
        ``True`` if ``payload`` has a recognized Isovar JSON structure.
    """
    if isinstance(payload, list):
        return bool(payload) and all(
            isinstance(item, dict) and is_isovar_fusion_payload(item)
            for item in payload
        )
    if not isinstance(payload, dict):
        return False
    schema = payload.get("schema")
    if isinstance(schema, str) and schema.startswith("isovar."):
        return True
    return (
        "schema" not in payload
        and isinstance(payload.get("candidates"), list)
        and isinstance(payload.get("evidence_sets"), (dict, list))
    )


def validate_direct_fusion_file(path: str | Path) -> str:
    """Validate that an existing local fusion file is rankable by direct Vaxrank.

    Direct Vaxrank ``--fusions`` delegates to Topiary/Vaxrank fusion readers,
    which require translated junction protein sequences (Arriba
    ``peptide_sequence``, STAR-Fusion ``--examine_coding_effect`` with
    ``FUSION_TRANSL``, or a generic translated TSV) or Isovar fusion JSON
    (validated via :func:`is_isovar_fusion_payload`). Raw breakpoint tables
    (such as ``pbfusion`` BEDPE/TSV) and untranslated STAR-Fusion prediction
    files fail or yield zero antigens and are rejected early with actionable
    guidance.

    Parameters
    ----------
    path : str or Path
        Existing local path to a plain or gzip-compressed fusion file.

    Returns
    -------
    str
        Detected format: ``"arriba"``, ``"star_fusion"``, ``"generic"``, or
        ``"isovar"``.
    """
    file_path = Path(path).expanduser()
    with file_path.open("rb") as raw_fh:
        is_gz = raw_fh.read(2) == b"\x1f\x8b"
    use_gzip = is_gz or file_path.suffix.lower() == ".gz"
    name_lower = file_path.name.lower()

    first_nonempty = ""
    header_line = ""
    with (
        gzip.open(file_path, "rt", encoding="utf-8", errors="replace", newline="")
        if use_gzip
        else file_path.open("r", encoding="utf-8", errors="replace", newline="")
    ) as fh:
        for line in fh:
            stripped = line.strip()
            if not stripped:
                continue
            if not first_nonempty:
                first_nonempty = stripped
                if name_lower.endswith((".json", ".json.gz")) or first_nonempty.startswith(("{", "[")):
                    break
            if stripped.startswith("##"):
                continue
            header_line = line
            break

    if name_lower.endswith((".json", ".json.gz")) or first_nonempty.startswith(("{", "[")):
        try:
            with (
                gzip.open(file_path, "rt", encoding="utf-8", errors="replace")
                if use_gzip
                else file_path.open("r", encoding="utf-8", errors="replace")
            ) as fh:
                parsed = json.load(fh)
        except json.JSONDecodeError as exc:
            raise ValueError(
                f"Fusion JSON file {str(path)!r} is not valid JSON: {exc}"
            ) from exc
        if not is_isovar_fusion_payload(parsed):
            raise ValueError(
                f"Fusion JSON file {str(path)!r} is not a recognized Isovar fusion JSON or RNACandidateSet "
                "(expected an object with an 'isovar.*' schema or 'candidates' + 'evidence_sets', "
                "or a non-empty list of such objects)."
            )
        return "isovar"

    if not header_line:
        raise ValueError(
            f"Fusion file {str(path)!r} is empty; expected Arriba TSV, STAR-Fusion coding-effect TSV "
            "(`FUSION_TRANSL`), generic translated fusion TSV, or Isovar fusion JSON."
        )
    delimiter = "\t" if "\t" in header_line else ","
    headers = [h.lstrip("#").strip() for h in next(csv.reader([header_line], delimiter=delimiter))]
    header_set = {h.lower() for h in headers}

    if {"gene1", "gene2", "peptide_sequence"} <= header_set and (
        "breakpoint1" in header_set or "split_reads1" in header_set or "reading_frame" in header_set
    ):
        return "arriba"
    if {"fusionname", "fusion_transl"} <= header_set:
        return "star_fusion"
    if {"fusionname", "leftgene", "rightgene"} <= header_set:
        raise ValueError(
            f"Fusion file {str(path)!r} appears to be an untranslated STAR-Fusion predictions table "
            "(missing 'FUSION_TRANSL' column). Re-run STAR-Fusion "
            "with `--examine_coding_effect` and pass `star-fusion.fusion_predictions.abridged.coding_effect.tsv`, "
            "or supply Arriba TSV (`peptide_sequence`), a generic translated fusion TSV, or Isovar fusion JSON."
        )
    if header_set & _TRANSLATED_FUSION_COLUMNS:
        return "generic"
    raise ValueError(
        f"Fusion file {str(path)!r} lacks a translated protein sequence column (headers: {headers}). "
        "Direct Vaxrank `--fusions` requires Arriba TSV (`peptide_sequence`), STAR-Fusion coding-effect TSV "
        "(`--examine_coding_effect` with `FUSION_TRANSL`), a generic translated fusion TSV "
        "(`peptide_sequence`/`protein_sequence`/`fusion_protein`/`fusion_transl`/`sequence`), or Isovar "
        "fusion JSON. Raw breakpoint files (such as `pbfusion` BEDPE/TSV) must first be translated "
        "before direct Vaxrank ranking."
    )


def validate_direct_request(req: OpenVaxRequest) -> list[str]:
    """Validate direct Vaxrank route constraints and return non-fatal warnings.

    Parameters
    ----------
    req : OpenVaxRequest
        Request routed to Path 1 (direct Vaxrank).

    Returns
    -------
    list[str]
        Explicit warnings (for example, when ``--cancer-type`` is retained as
        sample metadata only and omitted from ``vaxrank``).
    """
    if is_remote_uri(req.output_dir):
        raise ValueError(
            f"Direct Vaxrank route requires a local --output directory; got {req.output_dir!r}. "
            "Pass a local directory or use a Magnetar route for cloud URIs (s3://, gs://)."
        )
    if req.purity_evidence and req.tumor_purity is not None:
        raise ValueError(
            "Cannot combine --purity-evidence and --tumor-purity on direct Vaxrank route; "
            "supply one purity source."
        )
    if needs_vaxrank_input_manifest(req) and any(
        tok == "--input-manifest" or tok.startswith("--input-manifest=")
        for tok in req.vaxrank_extra_args
    ):
        raise ValueError(
            "Cannot combine --fusions with an explicit --input-manifest in --vaxrank-arg; "
            "declare all inputs in one manifest."
        )
    for fpath in req.fusions:
        if not is_remote_uri(fpath) and Path(fpath).expanduser().is_file():
            validate_direct_fusion_file(fpath)

    if not req.skip_ngs:
        unsupported_direct: list[str] = []
        for flag, active in (
            ("--backend", bool(req.backend and req.backend != "local")),
            ("--transcriptome-fasta", bool(req.transcriptome_fasta)),
            ("--annotation-gtf", bool(req.annotation_gtf)),
            ("--long-reads", req.long_reads),
            ("--gpu", req.use_gpu),
            ("--gpu-type", bool(req.gpu_type)),
            ("--ngs-tools", bool(req.ngs_tools)),
            ("--ngs-preset", req.ngs_preset != "auto"),
            ("--force-gpu", bool(req.force_gpu)),
            ("--force-cpu", bool(req.force_cpu)),
            ("--hifiasm-minisv", req.hifiasm_minisv),
            ("--personal-normal-refine", req.personal_normal_refine),
            ("--pangenome-gfa", bool(req.pangenome_gfa)),
            ("--reconcile-vcfs", req.reconcile_vcfs),
        ):
            if active:
                unsupported_direct.append(flag)
        if unsupported_direct:
            raise ValueError(
                "Direct Vaxrank route cannot honor NGS/workflow-only option(s): "
                + ", ".join(unsupported_direct)
                + ". Supply raw NGS inputs or --manifest, or remove these flags."
            )

    has_direct_variants = bool(req.vcfs or req.sv_vcfs)
    if has_direct_variants and req.gene_expression and req.reference_fallback == "never":
        raise ValueError(
            "--gene-expression for direct variants conflicts with --reference-fallback never."
        )
    if has_direct_variants and not req.rna_bam:
        if req.reference_fallback == "rna_alt":
            raise ValueError("--reference-fallback rna_alt requires --rna-bam.")
        if not req.gene_expression and req.cancer_type and req.reference_fallback == "never":
            raise ValueError(
                "--cancer-type DNA-only cohort proxy conflicts with --reference-fallback never."
            )

    warnings: list[str] = []
    if req.cancer_type:
        if req.rna_bam and not req.gene_expression:
            warnings.append(
                f"Retaining --cancer-type {req.cancer_type!r} as sample metadata only and omitting it from "
                "`vaxrank` to preserve RNA-backed analysis (Vaxrank treats --cancer-type without "
                "--gene-expression as DNA-only cohort proxy expression and rejects combining it with --bam)."
            )
        elif not has_direct_variants and not req.gene_expression:
            warnings.append(
                f"Retaining --cancer-type {req.cancer_type!r} as sample metadata only and omitting it from "
                "`vaxrank` because Vaxrank requires direct somatic variants (--vcf) or --gene-expression "
                "when passing --cancer-type."
            )
    return warnings


def validate_magnetar_run_request(req: OpenVaxRequest) -> None:
    """Reject unrepresentable or conflicting options on ``magnetar run`` routes (Paths 2-3).

    Parameters
    ----------
    req : OpenVaxRequest
        Request routed to Path 2 (hybrid prep) or Path 3 (full raw NGS).
    """
    if req.purity_evidence and req.tumor_purity is not None:
        raise ValueError(
            "Cannot combine --purity-evidence and --tumor-purity; supply one purity source."
        )
    for fpath in req.fusions:
        if not is_remote_uri(fpath) and Path(fpath).expanduser().is_file():
            validate_direct_fusion_file(fpath)

    for flag, items in (
        ("--vcf", req.vcfs),
        ("--sv-vcf", req.sv_vcfs),
        ("--fusions", req.fusions),
    ):
        if len(items) > 1:
            raise ValueError(
                f"Multiple {flag} inputs ({len(items)}) cannot be represented by `magnetar run`, "
                f"which accepts a single existing file per slot. Use a multi-modality --manifest (Path 4) "
                f"or direct Vaxrank with --skip-ngs (Path 1)."
            )

    unsupported_run: list[str] = []
    for flag, active in (
        ("--force-gpu", bool(req.force_gpu)),
        ("--force-cpu", bool(req.force_cpu)),
        ("--hifiasm-minisv", req.hifiasm_minisv),
        ("--personal-normal-refine", req.personal_normal_refine),
        ("--pangenome-gfa", bool(req.pangenome_gfa)),
        ("--reconcile-vcfs", req.reconcile_vcfs),
    ):
        if active:
            unsupported_run.append(flag)
    if unsupported_run:
        raise ValueError(
            "Magnetar `run` routes do not support manifest-workflow option(s): "
            + ", ".join(unsupported_run)
            + ". Use a --manifest route (Path 4) or remove these flags."
        )

    if (req.vcfs or req.sv_vcfs) and req.gene_expression and req.reference_fallback == "never":
        raise ValueError(
            "--gene-expression for direct variants conflicts with --reference-fallback never."
        )


def validate_manifest_request(req: OpenVaxRequest) -> None:
    """Reject options that ``magnetar workflow build`` cannot honor on Path 4.

    Parameters
    ----------
    req : OpenVaxRequest
        Request routed to Path 4 (``--manifest``).
    """
    if is_remote_uri(req.output_dir):
        raise ValueError("Workflow plans require a local --output directory. Configure remote storage in the profile.")
    if req.reconcile_vcfs and not req.submit_workflow:
        raise ValueError("--reconcile-vcfs requires --submit-workflow on manifest routes.")

    unsupported_manifest: list[str] = []
    for flag, active in (
        ("--species", req.species != "human"),
        ("--genome-build", req.genome_build != "GRCh38"),
        ("--vcf", bool(req.vcfs)),
        ("--sv-vcf", bool(req.sv_vcfs)),
        ("--germline-vcf", bool(req.germline_vcf)),
        ("--rna-bam", bool(req.rna_bam)),
        ("--mhc-alleles", bool(req.mhc_alleles)),
        ("--mhc-loh-alleles", bool(req.mhc_loh_alleles)),
        ("--mhc-allele-status", bool(req.mhc_allele_status)),
        ("--mhc-predictor", bool(req.mhc_predictor)),
        ("--fusions", bool(req.fusions)),
        ("--gene-expression", bool(req.gene_expression)),
        ("--cn-segments", bool(req.cn_segments)),
        ("--clonality-input", bool(req.clonality_inputs)),
        ("--purity-evidence", bool(req.purity_evidence)),
        ("--tumor-purity", req.tumor_purity is not None),
        ("--cancer-type", bool(req.cancer_type)),
        ("--reference-fallback", bool(req.reference_fallback)),
        ("--num-workers", req.num_workers is not None),
        ("--duplicate-candidates", bool(req.duplicate_candidates)),
        ("--vaxrank-arg", bool(req.vaxrank_extra_args)),
        ("--intake", bool(req.intake)),
        ("--pdf-password", bool(req.pdf_password)),
        ("--tumor-dna-fastq-1", bool(req.tumor_dna_fastq_1)),
        ("--tumor-dna-fastq-2", bool(req.tumor_dna_fastq_2)),
        ("--normal-dna-fastq-1", bool(req.normal_dna_fastq_1)),
        ("--normal-dna-fastq-2", bool(req.normal_dna_fastq_2)),
        ("--tumor-dna-bam", bool(req.tumor_dna_bam)),
        ("--normal-dna-bam", bool(req.normal_dna_bam)),
        ("--rna-fastq-1", bool(req.rna_fastq_1)),
        ("--rna-fastq-2", bool(req.rna_fastq_2)),
        ("--rna-sra-url", bool(req.rna_sra_url)),
        ("--reference-fasta", bool(req.reference_fasta)),
        ("--transcriptome-fasta", bool(req.transcriptome_fasta)),
        ("--annotation-gtf", bool(req.annotation_gtf)),
        ("--long-reads", req.long_reads),
        ("--ngs-tools", bool(req.ngs_tools)),
        ("--ngs-preset", req.ngs_preset != "auto"),
    ):
        if active:
            unsupported_manifest.append(flag)
    if unsupported_manifest:
        raise ValueError(
            "Manifest workflow routes (`--manifest`) cannot honor separate sample inputs or ranking overrides: "
            + ", ".join(unsupported_manifest)
            + ". Declare sample inputs in the manifest or run `magnetar finalize` / Path 1 directly."
        )


def build_vaxrank_argv(req: OpenVaxRequest, *, vaxrank_bin: str = "vaxrank") -> tuple[str, ...]:
    """Assemble clean Vaxrank v3.140+ CLI arguments directly from ready inputs.

    Parameters
    ----------
    req : OpenVaxRequest
        Ready-to-rank direct OpenVax request.
    vaxrank_bin : str, optional
        Vaxrank executable name or path (default: ``"vaxrank"``).

    Returns
    -------
    tuple[str, ...]
        Complete Vaxrank command-line argv tuple.
    """
    validate_direct_request(req)
    out = Path(req.output_dir)
    has_direct_variants = bool(req.vcfs or req.sv_vcfs)
    use_manifest = needs_vaxrank_input_manifest(req)

    argv: list[str] = [vaxrank_bin]
    for vcf in (*req.vcfs, *req.sv_vcfs):
        argv.extend(["--vcf", vcf])
    if req.germline_vcf:
        argv.extend(["--germline-vcf", req.germline_vcf])
    if req.genome_build:
        argv.extend(["--genome", req.genome_build])
    if req.reference_fasta:
        argv.extend(["--genome-fasta", req.reference_fasta])
    if req.rna_bam:
        argv.extend(["--bam", req.rna_bam])
    if use_manifest:
        argv.extend(["--input-manifest", str(vaxrank_input_manifest_path(req))])
    else:
        for fpath in req.fusions:
            argv.extend(["--fusions", fpath])
    if req.mhc_alleles:
        argv.extend(["--mhc-alleles", ",".join(req.mhc_alleles)])
    if req.mhc_loh_alleles:
        argv.extend(["--mhc-loh-alleles", ",".join(req.mhc_loh_alleles)])
    if req.mhc_allele_status:
        argv.extend(["--mhc-allele-status", req.mhc_allele_status])
    if req.mhc_predictor:
        argv.extend(["--mhc-predictor", req.mhc_predictor])
    elif req.mhc_alleles or req.mhc_allele_status:
        argv.extend(["--mhc-predictor", "mhcflurry"])
    if req.gene_expression:
        argv.extend(["--gene-expression", req.gene_expression])
    if req.reference_fallback:
        argv.extend(["--reference-fallback", req.reference_fallback])
    elif has_direct_variants and (req.gene_expression or (not req.rna_bam and req.cancer_type)):
        argv.extend(["--reference-fallback", "always"])
    if req.cn_segments:
        argv.extend(["--cn-segments", req.cn_segments])
    for cpath in req.clonality_inputs:
        argv.extend(["--clonality-input", cpath])
    if req.purity_evidence:
        argv.extend(["--purity-evidence", req.purity_evidence])
    elif req.tumor_purity is not None:
        argv.extend(["--tumor-purity", f"{req.tumor_purity:.4f}"])
    emit_cancer_type = (
        bool(req.cancer_type)
        and not (req.rna_bam and not req.gene_expression)
        and (has_direct_variants or bool(req.gene_expression))
    )
    if emit_cancer_type and req.cancer_type:
        argv.extend(["--cancer-type", req.cancer_type])
    if req.num_workers is not None:
        argv.extend(["--num-workers", str(req.num_workers)])
    if req.duplicate_candidates:
        argv.extend(["--duplicate-candidates", req.duplicate_candidates])
    if has_direct_variants:
        argv.extend(["--output-isovar-csv", str(out / "isovar" / f"{req.sample}.isovar.csv")])
    argv.extend([
        "--output-dir", str(out / "vaxrank"),
        "--output-epitopes", str(out / "topiary" / f"{req.sample}.epitopes.tsv"),
        "--output-neoepitope-report", str(out / "topiary" / f"{req.sample}.neoepitopes.csv"),
        "--output-passing-variants-csv", str(out / "vaxrank" / f"{req.sample}.passing_variants.csv"),
        "--output-tumor-board-dossier", str(out / "vaxrank" / f"{req.sample}.tumor_board_dossier.json"),
        "--output-ascii-report", str(out / "vaxrank" / f"{req.sample}.vaxrank.txt"),
        "--output-json-file", str(out / "vaxrank" / f"{req.sample}.vaxrank.json"),
        "--output-patient-id", req.sample,
    ])
    argv.extend(req.vaxrank_extra_args)
    return tuple(argv)


def build_magnetar_run_argv(
    req: OpenVaxRequest,
    *,
    preset_override: str | None = None,
    magnetar_bin: str = "magnetar",
) -> tuple[str, ...]:
    """Assemble ``magnetar run`` CLI arguments for hybrid (Path 2) or raw NGS (Path 3).

    Parameters
    ----------
    req : OpenVaxRequest
        OpenVax request targeting ``magnetar run``.
    preset_override : str or None, optional
        Optional Magnetar preset override (e.g. ``"mhc-rna"`` for Path 2).
    magnetar_bin : str, optional
        Magnetar executable name or path (default: ``"magnetar"``).

    Returns
    -------
    tuple[str, ...]
        Complete ``magnetar run`` command-line argv tuple.
    """
    argv: list[str] = [
        magnetar_bin,
        "run",
        "--sample", req.sample,
        "--species", req.species,
        "--genome-build", req.genome_build,
        "--backend", req.backend or "local",
        "--output", req.output_dir,
        "--fail-fast",
        "--run-vaxrank",
    ]
    if req.run_name:
        argv.extend(["--run-name", req.run_name])
    preset = preset_override or req.ngs_preset
    if preset:
        argv.extend(["--preset", preset])
    if req.ngs_tools:
        argv.extend(["--tools", req.ngs_tools])
    if req.intake:
        argv.append("--intake")
        argv.extend(req.intake)
    if req.pdf_password:
        argv.extend(["--pdf-password", req.pdf_password])
    opt_pairs = (
        ("--tumor-dna-fastq-1", req.tumor_dna_fastq_1),
        ("--tumor-dna-fastq-2", req.tumor_dna_fastq_2),
        ("--normal-dna-fastq-1", req.normal_dna_fastq_1),
        ("--normal-dna-fastq-2", req.normal_dna_fastq_2),
        ("--tumor-dna-bam", req.tumor_dna_bam),
        ("--normal-dna-bam", req.normal_dna_bam),
        ("--rna-fastq-1", req.rna_fastq_1),
        ("--rna-fastq-2", req.rna_fastq_2),
        ("--rna-sra-url", req.rna_sra_url),
        ("--rna-bam", req.rna_bam),
        ("--reference-fasta", req.reference_fasta),
        ("--transcriptome-fasta", req.transcriptome_fasta),
        ("--annotation-gtf", req.annotation_gtf),
        ("--existing-vcf", req.vcfs[0] if req.vcfs else None),
        ("--existing-sv-vcf", req.sv_vcfs[0] if req.sv_vcfs else None),
        ("--existing-germline-vcf", req.germline_vcf),
        ("--existing-fusions", req.fusions[0] if req.fusions else None),
        ("--existing-mhc-status", req.mhc_allele_status),
        ("--existing-gene-expression", req.gene_expression),
        ("--existing-cn-segments", req.cn_segments),
        ("--existing-clonality-input", req.clonality_input),
        ("--existing-purity-evidence", req.purity_evidence),
        ("--cancer-type", req.cancer_type),
    )
    for flag, val in opt_pairs:
        if val:
            argv.extend([flag, val])
    if req.mhc_alleles:
        argv.extend(["--existing-mhc-alleles", ",".join(req.mhc_alleles)])
    if req.tumor_purity is not None:
        argv.extend(["--tumor-purity", f"{req.tumor_purity:.4f}"])
    if req.long_reads:
        argv.append("--long-reads")
    if req.use_gpu:
        argv.append("--gpu")
    if req.gpu_type:
        argv.extend(["--gpu-type", req.gpu_type])

    forwarded_vaxrank: list[str] = []
    if req.mhc_predictor:
        forwarded_vaxrank.extend(["--mhc-predictor", req.mhc_predictor])
    if req.reference_fallback:
        forwarded_vaxrank.extend(["--reference-fallback", req.reference_fallback])
    if req.mhc_loh_alleles:
        forwarded_vaxrank.extend(["--mhc-loh-alleles", ",".join(req.mhc_loh_alleles)])
    for extra_clonality in req.clonality_inputs[1:]:
        forwarded_vaxrank.extend(["--clonality-input", extra_clonality])
    if req.num_workers is not None:
        forwarded_vaxrank.extend(["--num-workers", str(req.num_workers)])
    if req.duplicate_candidates:
        forwarded_vaxrank.extend(["--duplicate-candidates", req.duplicate_candidates])
    forwarded_vaxrank.extend(req.vaxrank_extra_args)
    argv.extend(encode_magnetar_vaxrank_args(forwarded_vaxrank))
    return tuple(argv)


def build_magnetar_workflow_argv(req: OpenVaxRequest, *, magnetar_bin: str = "magnetar") -> tuple[str, ...]:
    """Assemble ``magnetar workflow build`` CLI arguments for Path 4 (``--manifest``).

    Parameters
    ----------
    req : OpenVaxRequest
        Multi-modality manifest request.
    magnetar_bin : str, optional
        Magnetar executable name or path (default: ``"magnetar"``).

    Returns
    -------
    tuple[str, ...]
        Complete ``magnetar workflow build`` command-line argv tuple.
    """
    assert req.manifest is not None
    argv = [
        magnetar_bin,
        "workflow",
        "build",
        "--manifest", req.manifest,
        "--output", req.output_dir,
    ]
    if req.backend:
        argv.extend(["--backend", req.backend])
    if req.profile:
        argv.extend(["--profile", req.profile])
    if req.run_name:
        argv.extend(["--run-name", req.run_name])
    if req.submit_workflow:
        argv.extend(["--submit", "--run-vaxrank"])
        if req.sample != "patient":
            argv.extend(["--sample", req.sample])
        if not req.reconcile_vcfs:
            argv.append("--no-reconcile")
        if req.worker_lifetime_seconds:
            argv.extend(["--worker-lifetime-seconds", str(req.worker_lifetime_seconds)])
    if req.allow_realign:
        argv.append("--allow-realign")
    if req.use_gpu:
        argv.append("--gpu")
    if req.gpu_type:
        argv.extend(["--gpu-model", req.gpu_type])
    for stage_pat in req.force_gpu:
        argv.extend(["--force-gpu", stage_pat])
    for stage_pat in req.force_cpu:
        argv.extend(["--force-cpu", stage_pat])
    if req.hifiasm_minisv:
        argv.append("--hifiasm-minisv")
    if req.personal_normal_refine:
        argv.append("--personal-normal-refine")
    if req.pangenome_gfa:
        argv.extend(["--pangenome-gfa", req.pangenome_gfa])
    return tuple(argv)


def route_request(
    req: OpenVaxRequest,
    *,
    vaxrank_bin: str = "vaxrank",
    magnetar_bin: str = "magnetar",
) -> RouteDecision:
    """Classify inputs into one of the 4 OpenVax paths and produce exact commands.

    Parameters
    ----------
    req : OpenVaxRequest
        Parsed OpenVax pipeline request.
    vaxrank_bin : str, optional
        Vaxrank executable name or path (default: ``"vaxrank"``).
    magnetar_bin : str, optional
        Magnetar executable name or path (default: ``"magnetar"``).

    Returns
    -------
    RouteDecision
        Resolved route plan, step previews, exact command tuples, generated
        auxiliary files (if any), warnings, and missing-prerequisite diagnostics.
    """
    warnings: list[str] = []
    missing_direct: list[str] = []

    # Path 1: Direct Vaxrank (no heavy NGS inputs OR explicit --skip-ngs)
    if req.skip_ngs or not req.has_raw_ngs_inputs:
        warnings.extend(validate_direct_request(req))
        if req.skip_ngs and req.has_raw_ngs_inputs:
            warnings.append("--skip-ngs set: ignoring raw NGS inputs and routing straight to Vaxrank.")

        has_direct_variants = bool(req.vcfs or req.sv_vcfs)
        use_manifest = needs_vaxrank_input_manifest(req)
        dna_only_mode: str | None = None
        if has_direct_variants and not req.rna_bam:
            if req.gene_expression:
                dna_only_mode = "gene_expression"
            elif req.cancer_type:
                dna_only_mode = "cancer_type_proxy"
            elif req.reference_fallback == "always":
                dna_only_mode = "reference_fallback"

        if not req.has_ready_variant_inputs:
            missing_direct.append("somatic variants (--vcf, --sv-vcf, or --fusions)")
        fusion_only = bool(req.fusions) and not has_direct_variants
        if not fusion_only and not req.rna_bam and dna_only_mode is None:
            missing_direct.append(
                "tumor RNA evidence (--rna-bam, --gene-expression, or explicit DNA-only opt-in via "
                "--reference-fallback always or --cancer-type)"
            )
        if use_manifest:
            if not req.mhc_alleles:
                missing_direct.append(
                    "patient HLA alleles (--mhc-alleles; required in --input-manifest when combining "
                    "VCF/BAM and fusion inputs)"
                )
            if not req.genome_build:
                missing_direct.append("reference genome assembly (--genome-build)")
            if not req.sample or not req.sample.strip():
                missing_direct.append("patient identifier (--sample)")
        elif not req.mhc_alleles and not req.mhc_allele_status:
            missing_direct.append("patient HLA alleles (--mhc-alleles or --mhc-allele-status)")

        vx_cmd = build_vaxrank_argv(req, vaxrank_bin=vaxrank_bin)
        generated_files: tuple[tuple[str, str], ...] = ()
        if use_manifest:
            manifest_content = json.dumps(build_vaxrank_input_manifest(req), indent=2) + "\n"
            generated_files = ((str(vaxrank_input_manifest_path(req)), manifest_content),)

        if dna_only_mode == "gene_expression":
            translation_step = StepPreview(
                name="DNA-only variant translation + bulk gene expression",
                engine="vaxrank",
                status="run",
                detail="No --rna-bam supplied: explicit DNA-only translation (--reference-fallback always) weighted by --gene-expression.",
            )
        elif dna_only_mode == "cancer_type_proxy":
            translation_step = StepPreview(
                name="DNA-only variant translation + cohort proxy expression",
                engine="vaxrank",
                status="run",
                detail=(
                    f"No --rna-bam supplied: explicit DNA-only cohort proxy mode "
                    f"(--cancer-type {req.cancer_type} + --reference-fallback always)."
                ),
            )
        elif dna_only_mode == "reference_fallback":
            translation_step = StepPreview(
                name="DNA-only variant translation (--reference-fallback always)",
                engine="vaxrank",
                status="run",
                detail="No --rna-bam supplied: explicit DNA-only annotation translation via varcode MutantTranscript.",
            )
        elif not has_direct_variants and req.fusions:
            translation_step = StepPreview(
                name="Fusion sequence preparation",
                engine="vaxrank",
                status="run",
                detail="Load fusion peptide candidates directly into Vaxrank for MHC presentation prediction.",
            )
        else:
            detail = "varcode + isovar translate mutant peptides supported by tumor RNA reads."
            if use_manifest:
                detail += " Joint VCF/BAM + fusion candidates are pooled via vaxrank.input_manifest.v1."
            translation_step = StepPreview(
                name="Variant effects & RNA protein phasing",
                engine="vaxrank",
                status="run",
                detail=detail,
            )

        steps = (
            StepPreview(
                name="Heavy NGS prep (magnetar)",
                engine="skip",
                status="skip",
                detail="Skipped — ready downstream inputs go straight to Vaxrank.",
            ),
            translation_step,
            StepPreview(
                name="MHC presentation & TSA vaccine ranking",
                engine="vaxrank",
                status="run",
                detail="mhctools/mhcflurry + vaxrank score and rank top neoantigen vaccine peptides.",
            ),
        )
        if req.skip_ngs:
            reason = "Explicit --skip-ngs requested: running Vaxrank directly."
        elif dna_only_mode == "cancer_type_proxy":
            reason = (
                f"Direct DNA-only Vaxrank opt-in via --cancer-type {req.cancer_type} "
                "cohort proxy (--reference-fallback always) without raw sequencing files."
            )
        elif dna_only_mode == "reference_fallback":
            reason = "Direct DNA-only Vaxrank opt-in via --reference-fallback always without raw sequencing files."
        elif dna_only_mode == "gene_expression":
            reason = (
                "Direct DNA-only Vaxrank opt-in via --gene-expression (--reference-fallback always) "
                "without raw sequencing files."
            )
        else:
            reason = "Ready downstream inputs supplied without raw sequencing files — skipping heavy NGS."
        return RouteDecision(
            path_id=PATH_DIRECT,
            reason=reason,
            runs_magnetar=False,
            runs_vaxrank=True,
            steps=steps,
            commands=(vx_cmd,),
            warnings=tuple(warnings),
            missing_for_direct=tuple(missing_direct),
            output_dir=req.output_dir,
            generated_files=generated_files,
        )

    # Path 4: Multi-modality PatientManifest -> magnetar workflow (runplz) -> unified finalize (consensus/sleuth/benchmark/vaxrank)
    if req.manifest:
        validate_manifest_request(req)
        wf_cmd = build_magnetar_workflow_argv(req, magnetar_bin=magnetar_bin)
        if req.submit_workflow:
            warnings.append("Submitting the driver can provision paid workers. Verify shared storage before submission.")
        steps = (
            StepPreview(
                name="Compile multi-modality DAG (magnetar workflow)",
                engine="magnetar",
                status="run",
                detail=f"Compile multi-modality manifest into multi-container runplz script (backend={req.backend or 'site profile'}).",
            ),
            StepPreview(
                name="Submit the generated workflow",
                engine="runplz",
                status="run",
                detail="Use the backend and directory returned by Magnetar and wait for completion.",
            ),
            StepPreview(
                name="Unified consensus, sleuth QC & assembly (magnetar finalize)",
                engine="magnetar",
                status="run",
                detail="Reconcile short/long-read SNVs/SVs, run pirlygenes sleuth QC & truth benchmark, and wire HLA/RNA/purity.",
            ),
            StepPreview(
                name="Isovar + Topiary + Vaxrank ranking (single pass)",
                engine="vaxrank",
                status="run",
                detail="Run Vaxrank preserving standalone isovar/ CSV, topiary/ epitope TSV, and the tumor board report.",
            ),
        )
        return RouteDecision(
            path_id=PATH_MULTIMODAL,
            reason=("Build, submit and finalize the manifest workflow." if req.submit_workflow else
                    "Build a local plan. Add --submit-workflow to start workers and finalize results."),
            runs_magnetar=True,
            runs_vaxrank=req.submit_workflow,
            steps=steps if req.submit_workflow else steps[:1],
            commands=(wf_cmd,),
            warnings=tuple(warnings),
            output_dir=req.output_dir,
        )

    # Path 2: Hybrid prep — user ALREADY has somatic VCFs, just needs MHC/RNA/SV prep via magnetar
    validate_magnetar_run_request(req)
    if req.has_ready_variant_inputs and not (req.tumor_dna_fastq_1 or req.normal_dna_fastq_1):
        eff_preset = "mhc-rna" if req.ngs_preset == "auto" else req.ngs_preset
        mag_cmd = build_magnetar_run_argv(req, preset_override=eff_preset, magnetar_bin=magnetar_bin)
        steps = (
            StepPreview(
                name="DNA alignment & somatic SNV calling",
                engine="skip",
                status="skip",
                detail="Skipped — reusing your existing somatic VCF(s).",
            ),
            StepPreview(
                name="Lightweight MHC / RNA prep (magnetar)",
                engine="magnetar",
                status="run",
                detail=f"Run magnetar ({eff_preset}) to derive HLA typing/LOH/ASE, gene TPM, or fusions (backend={req.backend}).",
            ),
            StepPreview(
                name="Neoantigen & TSA ranking (vaxrank)",
                engine="vaxrank",
                status="run",
                detail="Combine existing VCFs + magnetar outputs into ranked vaccine peptides.",
            ),
        )
        return RouteDecision(
            path_id=PATH_HYBRID,
            reason="Somatic VCF(s) already present alongside DNA BAM/CRAM or RNA reads — running lightweight magnetar prep then Vaxrank.",
            runs_magnetar=True,
            runs_vaxrank=True,
            steps=steps,
            commands=(mag_cmd,),
            warnings=tuple(warnings),
            output_dir=req.output_dir,
        )

    # Path 3: Full heavy NGS via magnetar -> vaxrank
    mag_cmd = build_magnetar_run_argv(req, magnetar_bin=magnetar_bin)
    mode_tag = "long-read" if req.long_reads else ("GPU" if req.use_gpu else "CPU")
    steps = (
        StepPreview(
            name=f"Heavy NGS calling ({mode_tag}, magnetar)",
            engine="magnetar",
            status="run",
            detail=f"Run magnetar via runplz ({req.backend}): alignment, somatic SNVs/indels, SVs, germline, RNA fusions, HLA, TPM.",
        ),
        StepPreview(
            name="Canonical output assembly",
            engine="magnetar",
            status="run",
            detail="Assemble VCFs, chimeric RNA BAM, fusions, HLA status, gene expression, and purity evidence.",
        ),
        StepPreview(
            name="Neoantigen & TSA ranking (vaxrank)",
            engine="vaxrank",
            status="run",
            detail="Score & rank neoantigens / tumor-specific antigens with varcode + isovar + mhcflurry + vaxrank.",
        ),
    )
    return RouteDecision(
        path_id=PATH_RAW_NGS,
        reason=f"Raw sequencing / vendor intake inputs detected — running magnetar ({req.backend}) then Vaxrank.",
        runs_magnetar=True,
        runs_vaxrank=True,
        steps=steps,
        commands=(mag_cmd,),
        warnings=tuple(warnings),
        output_dir=req.output_dir,
    )


def execute_route(
    decision: RouteDecision,
    *,
    dry_run: bool = False,
    workflow_json: bool = False,
    redirect_child_stdout: bool = False,
) -> int:
    """Execute the routed command(s), failing fast with actionable install hints if missing.

    Parameters
    ----------
    decision : RouteDecision
        Route plan returned by :func:`route_request`.
    dry_run : bool, optional
        If ``True``, validate prerequisites without writing files or launching
        subprocesses.
    workflow_json : bool, optional
        If ``True`` on Path 4, append ``--json`` to ``magnetar workflow build``.
    redirect_child_stdout : bool, optional
        Stream child output to stderr when the caller owns stdout.

    Returns
    -------
    int
        Exit status ``0`` on success.
    """
    if decision.path_id == PATH_DIRECT:
        if is_remote_uri(decision.output_dir):
            raise ValueError(
                f"Direct Vaxrank route requires a local --output directory; got {decision.output_dir!r}."
            )
        if decision.missing_for_direct:
            missing_s = ", ".join(decision.missing_for_direct)
            raise ValueError(
                f"Direct Vaxrank path is missing required inputs: {missing_s}. "
                "Supply them directly or pass raw DNA/RNA inputs so `openvax` can run `magnetar` first."
            )
    if dry_run:
        return 0

    resolved_cmds: list[tuple[str, tuple[str, ...]]] = []
    for cmd in decision.commands:
        exe = cmd[0]
        resolved = exe if Path(exe).is_file() else shutil.which(exe)
        if resolved is None:
            if exe == "magnetar":
                raise FileNotFoundError(
                    "Heavy NGS path requires `magnetar` on PATH.\n"
                    "  Install it with: pip install magnetar  (or: pip install git+https://github.com/openvax/magnetar.git)\n"
                    "  Or pass ready VCFs + RNA BAM + --mhc-alleles to skip NGS and run Vaxrank directly!"
                )
            if exe == "vaxrank":
                raise FileNotFoundError(
                    "Ranking step requires `vaxrank` on PATH.\n"
                    "  Install it with: pip install vaxrank mhcflurry"
                )
            raise FileNotFoundError(f"Required executable {exe!r} not found on PATH.")
        if workflow_json and decision.path_id == PATH_MULTIMODAL:
            cmd = (*cmd, "--json")
        resolved_cmds.append((resolved, cmd))

    if decision.path_id == PATH_DIRECT:
        Path(decision.output_dir).expanduser().resolve().mkdir(parents=True, exist_ok=True)
    for file_path, content in decision.generated_files:
        target = Path(file_path).expanduser().resolve()
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(content, encoding="utf-8")

    for resolved, cmd in resolved_cmds:
        proc = subprocess.run(
            [resolved, *cmd[1:]], check=False, stdout=sys.stderr if redirect_child_stdout else None
        )
        if proc.returncode != 0:
            if proc.returncode == 2 and decision.runs_magnetar:
                options = [x for x in cmd if x in ("--submit", "--run-name", "--profile", "--worker-lifetime-seconds")]
                if options:
                    raise RuntimeError("Check the inputs and installed Magnetar support for " + ", ".join(options) + ".")
            raise RuntimeError(f"{cmd[0]} failed with exit code {proc.returncode}.")
    return 0
