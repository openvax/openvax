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

"""Discover and assemble ``openvax2`` outputs into ready-to-run Vaxrank inputs."""

from __future__ import annotations

import csv
import importlib
import json
import re
from collections import defaultdict
from dataclasses import asdict, dataclass, field, replace
from pathlib import Path
from typing import Any

from .purity import (
    PurityEvidenceRecord,
    SpecimenIdentity,
    load_purity_evidence_record,
    purity_estimate_from_purple_tsv,
    save_purity_evidence_record,
    select_purity_for_dna_ccf,
)

_ENSEMBL_NUM_VER_RE = re.compile(r"^(ENS[A-Z0-9]*?)\.\d+(?=$|_)", re.IGNORECASE)
_GENCODE_TX_RE = re.compile(r"^ENS[A-Z]*T\d+(?:\.\d+)?(?:_PAR_Y)?$", re.IGNORECASE)
_GENCODE_GENE_RE = re.compile(r"^ENS[A-Z]*G\d+(?:\.\d+)?(?:_PAR_Y)?$", re.IGNORECASE)


def normalize_ensembl_id(identifier: str) -> str:
    """Strip only numeric Ensembl/GENCODE version ``.N``, preserving ``_PAR_Y``."""
    cleaned = str(identifier or "").strip().upper()
    if cleaned.startswith("ENS"):
        cleaned = _ENSEMBL_NUM_VER_RE.sub(r"\1", cleaned)
    return cleaned


def rollup_gencode_quant_to_gene_tsv(
    quant_path: str | Path,
    out_tsv: str | Path,
    *,
    id_col: str,
    tpm_col: str,
) -> Path:
    """Pure-Python ``_PAR_Y``-safe additive isoform roll-up for GENCODE pipe-headered
    quant tables (piscem-infer / oarfish / Salmon ``quant.sf`` / Kallisto ``abundance.tsv``)."""
    qpath = Path(quant_path)
    gene_tpm: dict[tuple[str, str], float] = defaultdict(float)
    unmapped = 0
    unmapped_tpm = 0.0
    with open(qpath, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            raw_id = (row.get(id_col) or "").strip()
            raw_v = row.get(tpm_col)
            if not raw_id or raw_v is None:
                continue
            try:
                tpm = float(raw_v)
            except ValueError:
                continue
            parts = raw_id.split("|")
            if len(parts) >= 2 and _GENCODE_TX_RE.match(parts[0]) and _GENCODE_GENE_RE.match(parts[1]):
                gid = normalize_ensembl_id(parts[1])
                sym = parts[5].strip().upper() if len(parts) > 5 and parts[5].strip() not in ("", "-") else ""
                gene_tpm[(gid, sym)] += tpm
            else:
                unmapped += 1
                unmapped_tpm += tpm
    if unmapped > 0:
        raise ValueError(
            f"Could not roll up {unmapped} non-GENCODE transcript(s) ({unmapped_tpm:.4g} TPM) "
            f"in {qpath.name} without a reference transcriptome FASTA or pyensembl genome."
        )
    if not gene_tpm:
        raise ValueError(f"No mapped transcripts found in {qpath}")
    out = Path(out_tsv)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", encoding="utf-8", newline="") as oh:
        writer = csv.writer(oh, delimiter="\t")
        writer.writerow(["gene_id", "gene_symbol", "tpm"])
        for (gid, sym), val in sorted(gene_tpm.items()):
            writer.writerow([gid, sym, f"{val:.6f}"])
    return out


def rollup_oarfish_gencode_to_gene_tsv(
    quant_path: str | Path,
    out_tsv: str | Path,
    *,
    id_col: str = "tname",
    reads_col: str = "num_reads",
) -> Path:
    """Pure-Python ``_PAR_Y``-safe GENCODE roll-up converting oarfish long-read
    transcript counts (``tname``, ``num_reads``) into linear gene TPM."""
    qpath = Path(quant_path)
    gene_reads: dict[tuple[str, str], float] = defaultdict(float)
    total_reads = 0.0
    unmapped = 0
    unmapped_reads = 0.0
    with open(qpath, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            raw_id = (row.get(id_col) or "").strip()
            raw_v = row.get(reads_col)
            if not raw_id or raw_v is None:
                continue
            try:
                reads = float(raw_v)
            except ValueError:
                continue
            if reads < 0:
                continue
            parts = raw_id.split("|")
            if len(parts) >= 2 and _GENCODE_TX_RE.match(parts[0]) and _GENCODE_GENE_RE.match(parts[1]):
                gid = normalize_ensembl_id(parts[1])
                sym = parts[5].strip().upper() if len(parts) > 5 and parts[5].strip() not in ("", "-") else ""
                gene_reads[(gid, sym)] += reads
                total_reads += reads
            else:
                unmapped += 1
                unmapped_reads += reads
    if unmapped > 0:
        raise ValueError(
            f"Could not roll up {unmapped} non-GENCODE transcript(s) ({unmapped_reads:.4g} reads) "
            f"in {qpath.name} without a reference transcriptome FASTA or pyensembl genome."
        )
    if not gene_reads:
        raise ValueError(f"No mapped transcripts found in {qpath}")
    scale = (1_000_000.0 / total_reads) if total_reads > 0 else 0.0
    out = Path(out_tsv)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", encoding="utf-8", newline="") as oh:
        writer = csv.writer(oh, delimiter="\t")
        writer.writerow(["gene_id", "gene_symbol", "tpm"])
        for (gid, sym), r_val in sorted(gene_reads.items()):
            writer.writerow([gid, sym, f"{r_val * scale:.6f}"])
    return out


def _detect_quant_columns(quant_path: Path, default_id: str, default_tpm: str) -> tuple[str, str]:
    """Detect transcript ID and TPM column names from a TSV header."""
    try:
        with open(quant_path, encoding="utf-8") as fh:
            header = fh.readline().strip().split("\t")
    except OSError:
        return default_id, default_tpm
    if "target_name" in header and "tpm" in header:
        return "target_name", "tpm"
    if "Name" in header and "TPM" in header:
        return "Name", "TPM"
    if "target_id" in header and "tpm" in header:
        return "target_id", "tpm"
    return default_id, default_tpm


def _prefer_t1k_genotype_files(paths: list[Path]) -> list[Path]:
    """Prefer ``*_genotype.tsv`` over sibling ``*_expression.tsv`` in the same directory."""
    dirs_with_genotype = {p.parent for p in paths if p.name.lower().endswith("_genotype.tsv")}
    return [
        p
        for p in paths
        if p.name.lower().endswith("_genotype.tsv") or p.parent not in dirs_with_genotype
    ]


@dataclass(frozen=True)
class AssembledVaxrankInputs:
    """Canonical Vaxrank-ready inputs assembled from ``openvax2`` outputs."""

    output_dir: str
    sample: str
    cloud_output_uri: str | None = None
    mhc_alleles: tuple[str, ...] = field(default_factory=tuple)
    vcf_paths: tuple[str, ...] = field(default_factory=tuple)
    sv_vcf_path: str | None = None
    germline_vcf_path: str | None = None
    rna_bam_path: str | None = None
    fusions_path: str | None = None
    fusions_paths: tuple[str, ...] = field(default_factory=tuple)
    clonality_input_path: str | None = None
    purity_evidence_path: str | None = None
    tumor_purity: float | None = None
    mhc_alleles_path: str | None = None
    mhc_allele_status_path: str | None = None
    mhc_baf_audit_path: str | None = None
    gene_expression_table_path: str | None = None
    manifest_path: str | None = None
    discovered_outputs: dict[str, list[str]] = field(default_factory=dict)
    recommended_vaxrank_flags: tuple[str, ...] = field(default_factory=tuple)
    warnings: tuple[str, ...] = field(default_factory=tuple)

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema": "openvax2.assembled_inputs.v1",
            **asdict(self),
            "mhc_alleles": list(self.mhc_alleles),
            "vcf_paths": list(self.vcf_paths),
            "fusions_paths": list(self.fusions_paths),
            "recommended_vaxrank_flags": list(self.recommended_vaxrank_flags),
            "warnings": list(self.warnings),
        }


def discover_outputs(output_dir: str | Path) -> dict[str, list[Path]]:
    """Scan ``output_dir`` for outputs from ``openvax2`` pipeline tools."""
    root = Path(output_dir).expanduser().resolve()
    if not root.exists():
        raise FileNotFoundError(f"Output directory not found: {root}")

    found: dict[str, list[Path]] = {
        "somatic_vcf": [],
        "sv_vcf": [],
        "germline_vcf": [],
        "rna_bam": [],
        "fusions": [],
        "clonality": [],
        "purity_evidence": [],
        "lilac": [],
        "t1k_dna": [],
        "t1k_rna": [],
        "lohhla": [],
        "arcashla": [],
        "mhc_baf": [],
        "gene_expression": [],
        "piscem": [],
        "oarfish": [],
        "kallisto": [],
        "salmon": [],
    }
    for path in sorted(root.rglob("*")):
        if not path.is_file():
            continue
        if "_work" in path.relative_to(root).parts:
            continue
        name_l = path.name.lower()
        rel_l = str(path.relative_to(root)).lower()

        if name_l.endswith(".lilac.tsv"):
            found["lilac"].append(path)
        elif "hlalossprediction" in name_l and name_l.endswith((".tsv", ".txt", ".csv")):
            found["lohhla"].append(path)
        elif name_l.endswith(".quant.tsv") and "arcas" in rel_l:
            found["arcashla"].append(path)
        elif name_l.endswith(("_genotype.tsv", "_expression.tsv")):
            found["t1k_dna" if "dna" in rel_l else "t1k_rna"].append(path)
        elif name_l == "mhc_baf_audit.json":
            found["mhc_baf"].append(path)
        elif name_l in ("gene_expression.tsv", "gene_expression.csv"):
            found["gene_expression"].append(path)
        elif (name_l.endswith(".quant") or name_l == "quant.sf") and "piscem" in rel_l:
            found["piscem"].append(path)
        elif name_l.endswith(".quant") and "oarfish" in rel_l:
            found["oarfish"].append(path)
        elif name_l == "abundance.tsv" and "hla_allele" not in rel_l:
            found["kallisto"].append(path)
        elif name_l == "quant.sf":
            found["salmon"].append(path)
        elif name_l.endswith((".vcf", ".vcf.gz")) and not name_l.endswith(".tbi"):
            if "t1k" in rel_l:
                continue
            if any(tok in rel_l for tok in ("somaticsv", "manta", "delly", "sniffles", "somatic_sv")):
                if "candidate" not in name_l and "diploid" not in name_l:
                    found["sv_vcf"].append(path)
            elif "germline" in rel_l:
                found["germline_vcf"].append(path)
            elif "purple" in rel_l and "somatic" in name_l:
                found["clonality"].append(path)
            elif any(tok in rel_l for tok in ("mutect2", "strelka2", "somatic_snv", "somatic.snvs", "somatic.indels")):
                found["somatic_vcf"].append(path)
        elif name_l.endswith((".bam", ".cram")):
            if "star" in rel_l or "aligned.sortedbycoord.out.bam" in name_l or "tumor_rna" in name_l:
                found["rna_bam"].append(path)
        elif name_l in ("fusions.tsv", "star-fusion.fusion_predictions.tsv", "star-fusion.fusion_predictions.abridged.tsv"):
            found["fusions"].append(path)
        elif name_l.endswith(".purple.purity.tsv") or ("purity_evidence" in name_l and name_l.endswith(".json")):
            found["purity_evidence"].append(path)
        elif any(tok in name_l for tok in ("facets", "purple.cnv.somatic")) and name_l.endswith((".tsv", ".csv")):
            found["clonality"].append(path)
    return found


def _extract_alleles_from_lilac_fallback(lilac_path: Path) -> list[str]:
    alleles: list[str] = []
    with open(lilac_path, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            raw = (row.get("Allele") or "").strip()
            if not raw:
                continue
            canon = raw if raw.startswith("HLA-") else f"HLA-{raw}"
            if canon not in alleles:
                alleles.append(canon)
    return sorted(alleles)


def assemble_vaxrank_inputs(
    output_dir: str | Path,
    *,
    sample: str = "patient",
    cloud_output_uri: str | None = None,
    tumor_purity: float | None = None,
    purity_aliquot_id: str | None = None,
    allow_rna_purity_proxy: bool = False,
    reference_fallback: str | None = None,
    genome=None,
) -> AssembledVaxrankInputs:
    """Assemble ``openvax2`` tool outputs into canonical Vaxrank-ready inputs & flags.

    Emits Vaxrank v3.130+ harmonized CLI flags (repeatable ``--vcf`` for both
    small variants and structural variants, repeatable ``--fusions``,
    ``--gene-expression``, and ``--reference-fallback`` when pairing ``--bam``
    with ``--gene-expression``). When ``vaxrank`` is installed, uses Vaxrank's
    canonical ``mhcgnomes``-backed LILAC/T1K/LOHHLA/arcasHLA bundle merger and
    transcript-to-gene TPM roll-up; otherwise falls back cleanly to pure-Python
    assembly.
    """
    if reference_fallback is not None and reference_fallback not in ("never", "rna_alt", "always"):
        raise ValueError(
            f"reference_fallback must be one of 'never', 'rna_alt', 'always'; got {reference_fallback!r}"
        )

    root = Path(output_dir).expanduser().resolve()
    discovered = discover_outputs(root)
    warnings_list: list[str] = []

    mhc_status_path: Path | None = None
    mhc_alleles_path: Path | None = None
    alleles_out: list[str] = []

    try:
        mhc_status_mod = importlib.import_module("vaxrank.mhc_allele_status")
        mhc_expr_mod = importlib.import_module("vaxrank.mhc_expression")
        MHCAlleleStatusBundle = mhc_status_mod.MHCAlleleStatusBundle
        merge_mhc_allele_status_bundles = mhc_status_mod.merge_mhc_allele_status_bundles
        load_mhc_status_from_tool = mhc_expr_mod.load_mhc_status_from_tool

        merged_bundle = None
        for p in discovered["lilac"]:
            merged_bundle = merge_mhc_allele_status_bundles(merged_bundle, load_mhc_status_from_tool(p, "lilac", tumor_purity=tumor_purity))
        for p in discovered["lohhla"]:
            merged_bundle = merge_mhc_allele_status_bundles(merged_bundle, load_mhc_status_from_tool(p, "lohhla", tumor_purity=tumor_purity))
        if merged_bundle is None and discovered["t1k_dna"]:
            dna_candidates = _prefer_t1k_genotype_files(discovered["t1k_dna"])
            dna_paths = sorted(dna_candidates, key=lambda p: (0 if "tumor" in p.name.lower() else 1, p.name))
            t1k_dna = load_mhc_status_from_tool(dna_paths[0], "t1k")
            merged_bundle = MHCAlleleStatusBundle(
                alleles=tuple(
                    replace(r, bulk_rna_tpm=None, bulk_rna_allele_ratio=None, assay_source="T1K_DNA", notes="T1K DNA genotyping")
                    for r in t1k_dna.alleles
                ),
                source_path=t1k_dna.source_path,
            )
        for p in _prefer_t1k_genotype_files(discovered["t1k_rna"]):
            merged_bundle = merge_mhc_allele_status_bundles(merged_bundle, load_mhc_status_from_tool(p, "t1k", tumor_purity=tumor_purity))
        for p in discovered["arcashla"]:
            merged_bundle = merge_mhc_allele_status_bundles(merged_bundle, load_mhc_status_from_tool(p, "arcashla", tumor_purity=tumor_purity))

        if merged_bundle is not None and not merged_bundle.is_empty():
            mhc_status_path = root / "mhc_allele_status.json"
            mhc_status_path.write_text(json.dumps(merged_bundle.to_dict(), indent=2), encoding="utf-8")
            alleles_out = sorted({rec.allele for rec in merged_bundle.alleles})
            if alleles_out:
                mhc_alleles_path = root / "mhc_alleles.txt"
                mhc_alleles_path.write_text("\n".join(alleles_out) + "\n", encoding="utf-8")
    except ImportError:
        if discovered["lilac"]:
            alleles_out = _extract_alleles_from_lilac_fallback(discovered["lilac"][0])
            if alleles_out:
                mhc_alleles_path = root / "mhc_alleles.txt"
                mhc_alleles_path.write_text("\n".join(alleles_out) + "\n", encoding="utf-8")
            warnings_list.append("Install `vaxrank` to merge multi-assay LILAC/T1K/LOHHLA outputs into mhc_allele_status.json.")

    gene_expr_path: Path | None = None
    if discovered["gene_expression"]:
        gene_expr_path = discovered["gene_expression"][0]
    else:
        target_tsv = root / "gene_expression.tsv"
        if discovered["piscem"]:
            piscem_sorted = sorted(
                discovered["piscem"],
                key=lambda p: (0 if p.name.lower().endswith(".quant") else 1, p.name),
            )
            qpath = piscem_sorted[0]
            id_col, tpm_col = _detect_quant_columns(qpath, "target_name", "tpm")
            raw_quant_info: tuple[Path, str, str] | None = (qpath, id_col, tpm_col)
            is_oarfish_counts = False
        elif discovered["oarfish"]:
            raw_quant_info = (discovered["oarfish"][0], "tname", "num_reads")
            is_oarfish_counts = True
        elif discovered["kallisto"]:
            raw_quant_info = (discovered["kallisto"][0], "target_id", "tpm")
            is_oarfish_counts = False
        elif discovered["salmon"]:
            raw_quant_info = (discovered["salmon"][0], "Name", "TPM")
            is_oarfish_counts = False
        else:
            raw_quant_info = None
            is_oarfish_counts = False

        if raw_quant_info is not None:
            qpath, id_col, tpm_col = raw_quant_info
            if is_oarfish_counts:
                try:
                    gene_expr_path = rollup_oarfish_gencode_to_gene_tsv(
                        qpath,
                        target_tsv,
                        id_col=id_col,
                        reads_col=tpm_col,
                    )
                except (OSError, ValueError) as exc:
                    warnings_list.append(f"Could not roll up {qpath.name} to gene TPM: {exc}")
            else:
                try:
                    proxy_mod = importlib.import_module("vaxrank.proxy_expression")
                    rollup_fn = getattr(proxy_mod, "rollup_transcript_tpm_to_gene", None)
                    if callable(rollup_fn):
                        gene_expr_path = Path(
                            str(
                                rollup_fn(
                                    qpath,
                                    target_tsv,
                                    genome=genome,
                                    id_column=id_col,
                                    value_column=tpm_col,
                                )
                            )
                        )
                    else:
                        gene_expr_path = rollup_gencode_quant_to_gene_tsv(
                            qpath, target_tsv, id_col=id_col, tpm_col=tpm_col
                        )
                except ImportError:
                    try:
                        gene_expr_path = rollup_gencode_quant_to_gene_tsv(
                            qpath, target_tsv, id_col=id_col, tpm_col=tpm_col
                        )
                    except (OSError, ValueError) as exc:
                        warnings_list.append(f"Could not roll up {qpath.name} to gene TPM: {exc}")
                except (OSError, ValueError) as exc:
                    warnings_list.append(f"Could not roll up {qpath.name} to gene TPM: {exc}")

    vcf_paths = tuple(str(p) for p in discovered["somatic_vcf"])
    sv_vcf_paths = tuple(str(p) for p in discovered["sv_vcf"])
    sv_vcf_path = sv_vcf_paths[0] if sv_vcf_paths else None
    germline_vcf_path = str(discovered["germline_vcf"][0]) if discovered["germline_vcf"] else None
    rna_bam_path = str(discovered["rna_bam"][0]) if discovered["rna_bam"] else None
    fusions_paths = tuple(str(p) for p in discovered["fusions"])
    fusions_path = fusions_paths[0] if fusions_paths else None
    clonality_path = str(discovered["clonality"][0]) if discovered["clonality"] else None
    mhc_baf_path = str(discovered["mhc_baf"][0]) if discovered["mhc_baf"] else None

    purity_evidence_path: str | None = None
    resolved_purity = tumor_purity
    if discovered["purity_evidence"]:
        json_records = [p for p in discovered["purity_evidence"] if p.name.lower().endswith(".json")]
        purple_tsvs = [p for p in discovered["purity_evidence"] if p.name.lower().endswith(".purple.purity.tsv")]
        purity_record: PurityEvidenceRecord | None = None
        if json_records:
            purity_evidence_path = str(json_records[0])
            try:
                purity_record = load_purity_evidence_record(json_records[0])
            except (OSError, ValueError, TypeError) as exc:
                warnings_list.append(f"Could not parse purity evidence record {json_records[0].name}: {exc}")
        elif purple_tsvs:
            try:
                est = purity_estimate_from_purple_tsv(
                    purple_tsvs[0],
                    specimen=SpecimenIdentity(specimen_id=sample, aliquot_id=purity_aliquot_id),
                )
                purity_record = PurityEvidenceRecord(specimen_id=sample, estimates=(est,))
                saved = save_purity_evidence_record(purity_record, root / "purity_evidence.json")
                purity_evidence_path = str(saved)
            except (OSError, ValueError) as exc:
                warnings_list.append(f"Could not parse PURPLE purity table {purple_tsvs[0].name}: {exc}")

        if purity_record is not None and resolved_purity is None:
            selection = select_purity_for_dna_ccf(
                purity_record,
                target_aliquot_id=purity_aliquot_id,
                allow_rna_proxy=allow_rna_purity_proxy,
            )
            if selection.selected_purity is not None:
                resolved_purity = selection.selected_purity
            warnings_list.extend(selection.warnings)

    flags: list[str] = []
    emitted_vcfs: list[str] = []
    for vp in (*vcf_paths, *sv_vcf_paths):
        if vp not in emitted_vcfs:
            emitted_vcfs.append(vp)
            flags.extend(["--vcf", vp])
    if germline_vcf_path:
        flags.extend(["--germline-vcf", germline_vcf_path])
    if rna_bam_path:
        flags.extend(["--bam", rna_bam_path])
    for fp in fusions_paths:
        flags.extend(["--fusions", fp])
    if mhc_alleles_path is not None:
        flags.extend(["--mhc-alleles-file", str(mhc_alleles_path)])
    if mhc_status_path is not None:
        flags.extend(["--mhc-allele-status", str(mhc_status_path)])
    if gene_expr_path is not None:
        flags.extend(["--gene-expression", str(gene_expr_path)])
    effective_fallback = reference_fallback
    if effective_fallback is None and gene_expr_path is not None and rna_bam_path is not None and emitted_vcfs:
        effective_fallback = "always"
    if effective_fallback is not None:
        flags.extend(["--reference-fallback", effective_fallback])
    if clonality_path:
        flags.extend(["--clonality-input", clonality_path])
    if resolved_purity is not None:
        flags.extend(["--tumor-purity", str(resolved_purity)])

    manifest_path = root / "vaxrank_inputs.json"
    result = AssembledVaxrankInputs(
        output_dir=str(root),
        sample=sample,
        cloud_output_uri=cloud_output_uri,
        mhc_alleles=tuple(alleles_out),
        vcf_paths=vcf_paths,
        sv_vcf_path=sv_vcf_path,
        germline_vcf_path=germline_vcf_path,
        rna_bam_path=rna_bam_path,
        fusions_path=fusions_path,
        fusions_paths=fusions_paths,
        clonality_input_path=clonality_path,
        purity_evidence_path=purity_evidence_path,
        tumor_purity=resolved_purity,
        mhc_alleles_path=str(mhc_alleles_path) if mhc_alleles_path else None,
        mhc_allele_status_path=str(mhc_status_path) if mhc_status_path else None,
        mhc_baf_audit_path=mhc_baf_path,
        gene_expression_table_path=str(gene_expr_path) if gene_expr_path else None,
        manifest_path=str(manifest_path),
        discovered_outputs={
            key: [str(p.relative_to(root)) for p in paths]
            for key, paths in discovered.items()
            if paths
        },
        recommended_vaxrank_flags=tuple(flags),
        warnings=tuple(warnings_list),
    )
    manifest_path.write_text(json.dumps(result.to_dict(), indent=2), encoding="utf-8")
    return result
