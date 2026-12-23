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

import shutil
import subprocess
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

PATH_DIRECT = "direct_vaxrank"
PATH_HYBRID = "hybrid_magnetar"
PATH_RAW_NGS = "full_magnetar"
PATH_MULTIMODAL = "multimodal_magnetar"

VALID_BACKENDS = ("local", "slurm", "modal", "gcp", "colab", "brev", "aws", "ssh")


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
        runs="magnetar on runplz (GPU Parabricks / minimap2, DeepSomatic/Severus, STAR+Arriba, Parakeet CN/LOH/HLA/clonality, Sample Dossier) -> vaxrank",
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
    engine: str  # "magnetar", "vaxrank", "skip"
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
            "warnings": list(self.warnings),
            "missing_for_direct": list(self.missing_for_direct),
        }


def build_vaxrank_argv(req: OpenVaxRequest, *, vaxrank_bin: str = "vaxrank") -> tuple[str, ...]:
    """Assemble clean Vaxrank v3.131+ CLI arguments directly from ready inputs."""
    out = Path(req.output_dir)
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
    elif req.rna_bam and req.gene_expression:
        argv.extend(["--reference-fallback", "always"])
    if req.cn_segments:
        argv.extend(["--cn-segments", req.cn_segments])
    for cpath in req.clonality_inputs:
        argv.extend(["--clonality-input", cpath])
    if req.purity_evidence:
        argv.extend(["--purity-evidence", req.purity_evidence])
    elif req.tumor_purity is not None:
        argv.extend(["--tumor-purity", f"{req.tumor_purity:.4f}"])
    if req.cancer_type:
        argv.extend(["--cancer-type", req.cancer_type])
    if req.num_workers is not None:
        argv.extend(["--num-workers", str(req.num_workers)])
    if req.duplicate_candidates:
        argv.extend(["--duplicate-candidates", req.duplicate_candidates])
    argv.extend([
        "--output-dir", str(out / "vaxrank"),
        "--output-isovar-csv", str(out / "isovar" / f"{req.sample}.isovar.csv"),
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


def _build_magnetar_run_argv(
    req: OpenVaxRequest,
    *,
    preset_override: str | None = None,
    magnetar_bin: str = "magnetar",
) -> tuple[str, ...]:
    argv: list[str] = [
        magnetar_bin,
        "run",
        "--sample", req.sample,
        "--species", req.species,
        "--genome-build", req.genome_build,
        "--backend", req.backend or "local",
        "--output", req.output_dir,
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
    if req.mhc_loh_alleles:
        argv.extend(["--vaxrank-arg", "--mhc-loh-alleles", "--vaxrank-arg", ",".join(req.mhc_loh_alleles)])
    if req.num_workers is not None:
        argv.extend(["--vaxrank-arg", "--num-workers", "--vaxrank-arg", str(req.num_workers)])
    if req.duplicate_candidates:
        argv.extend(["--vaxrank-arg", "--duplicate-candidates", "--vaxrank-arg", req.duplicate_candidates])
    for extra in req.vaxrank_extra_args:
        argv.extend(["--vaxrank-arg", extra])
    return tuple(argv)


def _multi_input_warnings(req: OpenVaxRequest) -> list[str]:
    """Warn loudly when repeatable Path 1 flags exceed magnetar run's single-file --existing-* slots."""
    out: list[str] = []
    for flag, items in (
        ("--vcf", req.vcfs),
        ("--sv-vcf", req.sv_vcfs),
        ("--fusions", req.fusions),
        ("--clonality-input", req.clonality_inputs),
    ):
        if len(items) > 1:
            out.append(
                f"Multiple {flag} inputs ({len(items)}) supplied; `magnetar run` accepts one existing file per slot "
                f"(using {items[0]!r}). Use a multi-modality --manifest or Path 1 (--skip-ngs) to pass all {len(items)}."
            )
    return out


def _build_magnetar_workflow_argv(req: OpenVaxRequest, *, magnetar_bin: str = "magnetar") -> tuple[str, ...]:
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
    """Classify inputs into one of the 4 OpenVax paths and produce exact commands."""
    warnings: list[str] = []
    missing_direct: list[str] = []

    # Path 1: Direct Vaxrank (no heavy NGS inputs OR explicit --skip-ngs)
    if req.skip_ngs or not req.has_raw_ngs_inputs:
        if req.skip_ngs and req.has_raw_ngs_inputs:
            warnings.append("--skip-ngs set: ignoring raw NGS inputs and routing straight to Vaxrank.")
        if not req.has_ready_variant_inputs:
            missing_direct.append("somatic variants (--vcf, --sv-vcf, or --fusions)")
        if not req.rna_bam and not req.gene_expression and not req.fusions:
            missing_direct.append("tumor RNA evidence (--rna-bam or --gene-expression)")
        if not req.mhc_alleles and not req.mhc_allele_status:
            missing_direct.append("patient HLA alleles (--mhc-alleles or --mhc-allele-status)")

        vx_cmd = build_vaxrank_argv(req, vaxrank_bin=vaxrank_bin)
        steps = (
            StepPreview(
                name="Heavy NGS prep (magnetar)",
                engine="skip",
                status="skip",
                detail="Skipped — ready variant/RNA/HLA inputs go straight to Vaxrank.",
            ),
            StepPreview(
                name="Variant effects & RNA protein phasing",
                engine="vaxrank",
                status="run",
                detail="varcode + isovar translate mutant peptides supported by tumor RNA reads.",
            ),
            StepPreview(
                name="MHC presentation & TSA vaccine ranking",
                engine="vaxrank",
                status="run",
                detail="mhctools/mhcflurry + vaxrank score and rank top neoantigen vaccine peptides.",
            ),
        )
        reason = (
            "Explicit --skip-ngs requested: running Vaxrank directly."
            if req.skip_ngs
            else "Ready downstream inputs supplied without raw sequencing files — skipping heavy NGS."
        )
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
        )

    # Path 4: Multi-modality PatientManifest -> magnetar workflow (runplz) -> unified finalize (consensus/sleuth/benchmark/vaxrank)
    if req.manifest:
        if "://" in req.output_dir:
            raise ValueError("Workflow plans require a local --output directory. Configure remote storage in the profile.")
        wf_cmd = _build_magnetar_workflow_argv(req, magnetar_bin=magnetar_bin)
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
                detail="Run Vaxrank preserving standalone isovar/ CSV, topiary/ epitope TSV, and tumor_board_dossier.json.",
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
    if req.has_ready_variant_inputs and not (req.tumor_dna_fastq_1 or req.normal_dna_fastq_1):
        warnings.extend(_multi_input_warnings(req))
        eff_preset = "mhc-rna" if req.ngs_preset == "auto" else req.ngs_preset
        mag_cmd = _build_magnetar_run_argv(req, preset_override=eff_preset, magnetar_bin=magnetar_bin)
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
    warnings.extend(_multi_input_warnings(req))
    mag_cmd = _build_magnetar_run_argv(req, magnetar_bin=magnetar_bin)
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
) -> int:
    """Execute the routed command(s), failing fast with actionable install hints if missing."""
    if decision.path_id == PATH_DIRECT and decision.missing_for_direct:
        missing_s = ", ".join(decision.missing_for_direct)
        raise ValueError(
            f"Direct Vaxrank path is missing required inputs: {missing_s}. "
            "Supply them directly or pass raw DNA/RNA inputs so `openvax` can run `magnetar` first."
        )
    if dry_run:
        return 0

    if decision.path_id == PATH_DIRECT and "://" not in decision.output_dir:
        Path(decision.output_dir).expanduser().resolve().mkdir(parents=True, exist_ok=True)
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
        proc = subprocess.run([resolved, *cmd[1:]], check=False)
        if proc.returncode != 0:
            if proc.returncode == 2 and decision.runs_magnetar:
                options = [x for x in cmd if x in ("--submit", "--run-name", "--profile", "--worker-lifetime-seconds")]
                if options:
                    raise RuntimeError("Check the inputs and installed Magnetar support for " + ", ".join(options) + ".")
            raise RuntimeError(f"{exe} failed with exit code {proc.returncode}.")
    return 0
