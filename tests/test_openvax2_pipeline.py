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

"""Tests for openvax2 I/O, vendor/PDF intake, DAG planner, runplz runner, and assembly."""

from __future__ import annotations

import ast
import gzip
import importlib.util
import json
import zlib
from pathlib import Path

import pytest

from openvax2 import (
    PRESETS,
    TOOLS,
    DataURI,
    OutputLocation,
    PipelineInputs,
    assemble_vaxrank_inputs,
    build_command,
    build_plan,
    classify_clinical_uris,
    extract_uris_from_pdf,
    get_preset,
    get_tool,
    intake_from_sources,
    list_presets,
    list_tools,
    normalize_ensembl_id,
    render_runplz_script,
    repair_wrapped_uris,
    rollup_gencode_quant_to_gene_tsv,
    rollup_oarfish_gencode_to_gene_tsv,
    run_pipeline,
)
from openvax2.assemble import _prefer_t1k_genotype_files
from openvax2.cli import main as cli_main


def _make_minimal_pdf(lines: list[str], dest: Path) -> Path:
    """Create a valid minimal single-page PDF with a FlateDecode text stream."""
    escaped = [
        line.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")
        for line in lines
    ]
    ops = ["BT /F1 10 Tf 36 750 Td"]
    for idx, text in enumerate(escaped):
        if idx > 0:
            ops.append("0 -14 Td")
        ops.append(f"({text}) Tj")
    ops.append("ET")
    stream_bytes = zlib.compress("\n".join(ops).encode("latin-1"))

    objects = [
        b"1 0 obj\n<< /Type /Catalog /Pages 2 0 R >>\nendobj\n",
        b"2 0 obj\n<< /Type /Pages /Kids [3 0 R] /Count 1 >>\nendobj\n",
        b"3 0 obj\n<< /Type /Page /Parent 2 0 R /MediaBox [0 0 612 792] /Contents 4 0 R >>\nendobj\n",
        (
            f"4 0 obj\n<< /Length {len(stream_bytes)} /Filter /FlateDecode >>\nstream\n".encode("ascii")
            + stream_bytes
            + b"\nendstream\nendobj\n"
        ),
    ]
    buf = bytearray(b"%PDF-1.4\n")
    offsets = [0]
    for obj in objects:
        offsets.append(len(buf))
        buf.extend(obj)
    xref_pos = len(buf)
    buf.extend(f"xref\n0 {len(objects) + 1}\n0000000000 65535 f \n".encode("ascii"))
    for off in offsets[1:]:
        buf.extend(f"{off:010d} 00000 n \n".encode("ascii"))
    buf.extend(
        f"trailer\n<< /Size {len(objects) + 1} /Root 1 0 R >>\nstartxref\n{xref_pos}\n%%EOF\n".encode("ascii")
    )
    dest.write_bytes(bytes(buf))
    return dest


def test_data_uri_and_cloud_output_locations():
    cram = DataURI.parse("s3://clinical-bucket/cohort/patient1_tumor.cram")
    assert cram.scheme == "s3"
    assert cram.bucket == "clinical-bucket"
    assert cram.is_cram is True
    assert cram.is_remote is True
    assert cram.index_uri == "s3://clinical-bucket/cohort/patient1_tumor.cram.crai"

    bam = DataURI.parse("gs://my-gcp-bucket/samples/normal.bam")
    assert bam.scheme == "gs"
    assert bam.file_format == "bam"
    assert bam.index_uri == "gs://my-gcp-bucket/samples/normal.bam.bai"

    sra = DataURI.parse("SRR8615617")
    assert sra.uri == "https://sra-pub-run-odp.s3.amazonaws.com/sra/SRR8615617/SRR8615617"
    assert sra.file_format == "sra"

    s3_out = OutputLocation.parse("s3://vax-results/patient_01/")
    assert s3_out.is_cloud is True
    assert s3_out.scheme == "s3"
    assert s3_out.bucket == "vax-results"
    assert s3_out.prefix == "patient_01"

    gs_out = OutputLocation.parse("gs://vax-gcs/patient_01")
    assert gs_out.is_cloud is True
    assert gs_out.scheme == "gs"

    with pytest.raises(ValueError, match="Unsupported output scheme"):
        OutputLocation.parse("ftp://unsupported.example.org/out")


def test_pdf_vendor_intake_wrapped_uris_bostongene_tempus_and_bucket_keys(tmp_path):
    pdf_path = _make_minimal_pdf(
        [
            "BostonGene / Tempus Clinical Data Delivery Manifest",
            "Sample: BG010720",
            "Tumor DNA CRAM: s3://bostongene-deliveries/BG010720/",
            "BG010720_tumor_wgs.cram",
            "Normal DNA CRAM: s3://bostongene-deliveries/BG010720/",
            "BG010720_normal_blood.cram",
            "Tumor RNA R1: gs://clinical-rna-bucket/BostonGene-BG010720_Tumor-RNA_RNASeq-",
            "tumor_R1.fastq.gz",
            "Tumor RNA R2: gs://clinical-rna-bucket/BostonGene-BG010720_Tumor-RNA_RNASeq-",
            "tumor_R2.fastq.gz",
            "Tempus VCF: s3://tempus-deliveries/TL-23-7CM8EEGZ/annotated_filtered.vcf.gz",
        ],
        tmp_path / "clinical_delivery.pdf",
    )
    uris = extract_uris_from_pdf(pdf_path)
    assert "s3://bostongene-deliveries/BG010720/BG010720_tumor_wgs.cram" in uris
    assert "s3://bostongene-deliveries/BG010720/BG010720_normal_blood.cram" in uris
    assert "gs://clinical-rna-bucket/BostonGene-BG010720_Tumor-RNA_RNASeq-tumor_R1.fastq.gz" in uris
    assert "gs://clinical-rna-bucket/BostonGene-BG010720_Tumor-RNA_RNASeq-tumor_R2.fastq.gz" in uris
    assert "s3://tempus-deliveries/TL-23-7CM8EEGZ/annotated_filtered.vcf.gz" in uris

    report = intake_from_sources([pdf_path])
    assert report.sample == "BG010720"
    assert "bostongene" in report.vendor_hints
    assert "tempus" in report.vendor_hints
    slots = report.slots_dict()
    assert slots["tumor_dna_bam"].endswith("BG010720_tumor_wgs.cram")
    assert slots["normal_dna_bam"].endswith("BG010720_normal_blood.cram")
    assert slots["rna_fastq_1"].endswith("_R1.fastq.gz")
    assert slots["rna_fastq_2"].endswith("_R2.fastq.gz")
    assert slots["existing_vcf"].endswith("annotated_filtered.vcf.gz")
    assert any("CRAM alignment detected" in w for w in report.warnings)

    # Separate Bucket + Path lines in a clinical email/PDF
    sep_text = "S3 Bucket: tempus-partner-data\nPath: cohort1/TL-24-ABC123_tumor_rna.bam\n"
    sep_uris = repair_wrapped_uris(sep_text)
    assert "tempus-partner-data" in sep_uris
    sep_report = classify_clinical_uris(
        ["s3://tempus-partner-data/cohort1/TL-24-ABC123_tumor_rna.bam", "SRR8615617"]
    )
    assert sep_report.slots_dict()["rna_bam"].endswith("TL-24-ABC123_tumor_rna.bam")


def test_registry_presets_and_modern_2026_defaults():
    tools = list_tools()
    assert {t.name for t in tools} == set(TOOLS)
    for t in tools:
        assert t.runtime_profile == "cpu"
        assert get_tool(t.name) == t
    assert {p.name for p in list_presets()} == set(PRESETS)

    # Modern openvax default uses minibwa + manta + star + arriba + lilac + piscem
    ov_preset = get_preset("openvax")
    assert "minibwa" in ov_preset.tools
    assert "manta" in ov_preset.tools
    assert "piscem" in ov_preset.tools

    # Long-read preset uses minimap2 + sniffles2 + oarfish
    lr_preset = get_preset("openvax-longread")
    assert "minimap2" in lr_preset.tools
    assert "sniffles2" in lr_preset.tools
    assert "oarfish" in lr_preset.tools


def test_planner_cram_cloud_outputs_and_dag_chaining():
    plan = build_plan(
        PipelineInputs(
            sample="PATIENT_01",
            tumor_dna_fastq_1="s3://in-bucket/t_R1.fq.gz",
            tumor_dna_fastq_2="s3://in-bucket/t_R2.fq.gz",
            normal_dna_fastq_1="s3://in-bucket/n_R1.fq.gz",
            normal_dna_fastq_2="s3://in-bucket/n_R2.fq.gz",
            rna_fastq_1="gs://rna-bucket/rna_R1.fq.gz",
            rna_fastq_2="gs://rna-bucket/rna_R2.fq.gz",
            annotation_gtf="/refs/gencode.gtf",
        ),
        output="s3://out-bucket/patient_01",
        preset="auto",
        backend="brev",
    )
    assert plan.tool_names == (
        "minibwa",
        "mutect2",
        "bcftools-germline",
        "manta",
        "lilac",
        "mhc-baf",
        "star",
        "arriba",
        "t1k-rna",
        "piscem",
    )
    assert plan.output.is_cloud is True
    assert any("sync directly from worker to s3://out-bucket/patient_01" in n for n in plan.notes)

    # Long-read ONT workflow selects minimap2 + sniffles2 + oarfish
    lr_plan = build_plan(
        PipelineInputs(
            sample="ONT_01",
            tumor_dna_fastq_1="/data/t.fq.gz",
            normal_dna_fastq_1="/data/n.fq.gz",
            rna_fastq_1="/data/rna_ont.fq.gz",
            transcriptome_fasta="/refs/cdna.fa.gz",
            long_reads=True,
        ),
        output="gs://ont-results/ont_01",
        preset="auto",
    )
    assert lr_plan.tool_names == ("minimap2", "bcftools-germline", "sniffles2", "lilac", "mhc-baf", "t1k-rna", "oarfish")

    # Non-human CRAM without reference_fasta must fail loudly
    with pytest.raises(ValueError, match="--reference-fasta"):
        build_plan(
            PipelineInputs(sample="DOG1", species="dog", tumor_dna_bam="/data/dog.cram"),
            tools=("t1k-dna",),
        )


def test_render_runplz_script_valid_python_with_cram_cloud_sync_and_modern_tools():
    plan = build_plan(
        PipelineInputs(
            sample="P_FULL",
            genome_build="GRCh38",
            tumor_dna_fastq_1="s3://in/t1.fq.gz",
            tumor_dna_fastq_2="s3://in/t2.fq.gz",
            normal_dna_fastq_1="s3://in/n1.fq.gz",
            normal_dna_fastq_2="s3://in/n2.fq.gz",
            rna_fastq_1="gs://in/r1.fq.gz",
            rna_fastq_2="gs://in/r2.fq.gz",
            annotation_gtf="/refs/gencode.gtf",
        ),
        output="s3://results-bucket/P_FULL",
        tools=(
            "minibwa", "mutect2", "strelka2", "bcftools-germline", "manta",
            "delly", "sniffles2", "lilac", "t1k-dna", "mhc-baf", "star",
            "arriba", "t1k-rna", "piscem", "oarfish", "kallisto", "salmon",
        ),
        backend="colab",
    )
    script = render_runplz_script(plan)
    ast.parse(script)
    assert "gpu=None" in script
    assert f"min_memory={plan.recommended_ram_gb}" in script
    assert "lh3/minibwa" in script
    assert '"index", "-t"' in script and '"index", "-o"' not in script
    assert "map -t" in script
    assert "piscem" in script and "piscem-infer" in script
    assert '"quant", "-i", str(map_stem), "-l", "auto"' in script
    assert 'id_col="target_name", tpm_col="tpm"' in script
    assert "oarfish" in script
    assert "aws\", \"s3\", \"sync\"" in script
    assert "awscli" in script and "gsutil" in script
    assert '"-T", str(ref_fa)' in script  # CRAM decoding support
    assert "--wildcards" not in script  # portable tarfile extraction for LILAC
    assert script.index("manifest_path.write_text(") < script.index('manifest["cloud_sync"] = sync_outputs_to_cloud(')
    assert script.index('if "minibwa" in stages:') < script.index("Prepare MHC + APM BAM slices")

    cmd = build_command("/tmp/openvax2_pipeline.py", staging_dir="/tmp/stage", backend="colab", runplz_bin="/bin/runplz")
    assert cmd == ("/bin/runplz", "--outputs-dir", "/tmp/stage", "colab", "/tmp/openvax2_pipeline.py")


def test_assemble_and_par_y_safe_gencode_rollup(tmp_path):
    assert normalize_ensembl_id("ENSG00000123456.1") == "ENSG00000123456"
    assert normalize_ensembl_id("ENSG00000123456.1_PAR_Y") == "ENSG00000123456_PAR_Y"

    out_dir = tmp_path / "run_out"
    (out_dir / "mutect2").mkdir(parents=True)
    (out_dir / "mutect2" / "P1.mutect2.somatic_snv_indel.vcf.gz").write_bytes(b"vcf")
    (out_dir / "manta").mkdir()
    (out_dir / "manta" / "P1.manta.somaticSV.vcf.gz").write_bytes(b"sv")
    (out_dir / "germline").mkdir()
    (out_dir / "germline" / "P1.germline.vcf.gz").write_bytes(b"germ")
    (out_dir / "star").mkdir()
    (out_dir / "star" / "P1.Aligned.sortedByCoord.out.bam").write_bytes(b"bam")
    (out_dir / "arriba").mkdir()
    (out_dir / "arriba" / "fusions.tsv").write_text("#gene1\tgene2\nBRAF\tAKAP9\n", encoding="utf-8")
    (out_dir / "lilac").mkdir()
    (out_dir / "lilac" / "P1.lilac.tsv").write_text(
        "Genes\tAllele\tRefTotal\tTumorTotal\tTumorCopyNumber\n"
        "MHC_CLASS_1\tA*01:01\t100\t200\t0.00\n"
        "MHC_CLASS_1\tB*08:01\t100\t200\t0.00\n",
        encoding="utf-8",
    )
    (out_dir / "piscem").mkdir()
    (out_dir / "piscem" / "quant.sf").write_text(
        "Name\tLength\tEffectiveLength\tTPM\tNumReads\n"
        "ENST00000123456.1|ENSG00000123456.1|-|-|G1-201|G1|1000|\t1000\t800\t12.0\t100\n"
        "ENST00000123458.2|ENSG00000123456.1|-|-|G1-202|G1|900|\t900\t700\t30.0\t200\n"
        "ENST00000123457.1_PAR_Y|ENSG00000123456.1_PAR_Y|-|-|G1Y-201|G1Y|1000|\t1000\t800\t58.0\t400\n",
        encoding="utf-8",
    )

    # Pure-Python GENCODE roll-up preserves _PAR_Y and sums isoforms cleanly
    rolled_tsv = rollup_gencode_quant_to_gene_tsv(
        out_dir / "piscem" / "quant.sf",
        tmp_path / "check_rollup.tsv",
        id_col="Name",
        tpm_col="TPM",
    )
    rolled_text = rolled_tsv.read_text(encoding="utf-8")
    assert "ENSG00000123456\tG1\t42.000000" in rolled_text
    assert "ENSG00000123456_PAR_Y\tG1Y\t58.000000" in rolled_text

    assembled = assemble_vaxrank_inputs(out_dir, sample="P1", cloud_output_uri="s3://results/P1")
    flags = list(assembled.recommended_vaxrank_flags)
    for flag in ("--vcf", "--germline-vcf", "--bam", "--fusions", "--mhc-alleles-file", "--gene-expression", "--reference-fallback"):
        assert flag in flags
    assert "--sv-vcf" not in flags
    assert "--gene-expression-table" not in flags
    vcf_values = [flags[i + 1] for i, tok in enumerate(flags) if tok == "--vcf"]
    assert any(v.endswith("P1.mutect2.somatic_snv_indel.vcf.gz") for v in vcf_values)
    assert any(v.endswith("P1.manta.somaticSV.vcf.gz") for v in vcf_values)
    fusions_values = [flags[i + 1] for i, tok in enumerate(flags) if tok == "--fusions"]
    assert len(fusions_values) == 1 and fusions_values[0].endswith("fusions.tsv")
    fb_idx = flags.index("--reference-fallback")
    assert flags[fb_idx + 1] == "always"
    assert assembled.cloud_output_uri == "s3://results/P1"
    assert assembled.fusions_path and assembled.fusions_path.endswith("fusions.tsv")
    assert assembled.fusions_paths == (assembled.fusions_path,)

    # Explicit reference_fallback override and validation
    assembled_rna_alt = assemble_vaxrank_inputs(out_dir, sample="P1", reference_fallback="rna_alt")
    fb_idx2 = assembled_rna_alt.recommended_vaxrank_flags.index("--reference-fallback")
    assert assembled_rna_alt.recommended_vaxrank_flags[fb_idx2 + 1] == "rna_alt"
    with pytest.raises(ValueError, match="reference_fallback"):
        assemble_vaxrank_inputs(out_dir, sample="P1", reference_fallback="invalid")


def test_cli_end_to_end_intake_and_cloud_dry_run(tmp_path, capsys):
    assert cli_main(["tools", "--json"]) == 0
    tools_payload = json.loads(capsys.readouterr().out)
    assert {"minibwa", "piscem", "oarfish", "manta", "sniffles2", "lilac"} <= {t["name"] for t in tools_payload}

    assert cli_main(["presets", "--json"]) == 0
    presets_payload = json.loads(capsys.readouterr().out)
    assert {"auto", "openvax", "openvax-longread", "mhc-rna", "rna-quant"} <= {p["name"] for p in presets_payload}

    pdf_path = _make_minimal_pdf(
        [
            "s3://vendor-bucket/PFO99/PFO99_tumor.cram",
            "s3://vendor-bucket/PFO99/PFO99_normal.cram",
            "gs://vendor-rna/PFO99_rna_R1.fastq.gz",
            "gs://vendor-rna/PFO99_rna_R2.fastq.gz",
        ],
        tmp_path / "manifest.pdf",
    )
    assert cli_main(["intake", str(pdf_path), "--json"]) == 0
    intake_payload = json.loads(capsys.readouterr().out)
    assert intake_payload["resolved_inputs"]["tumor_dna_bam"].endswith("PFO99_tumor.cram")

    staging = tmp_path / "stage_out"
    rc = cli_main([
        "run",
        "--intake", str(pdf_path),
        "--preset", "openvax",
        "--output", "s3://my-vax-outputs/PFO99",
        "--staging-dir", str(staging),
        "--backend", "colab",
        "--dry-run",
        "--json",
    ])
    assert rc == 0
    run_payload = json.loads(capsys.readouterr().out)
    assert run_payload["executed"] is False
    assert run_payload["output_uri"] == "s3://my-vax-outputs/PFO99"
    script_path = Path(run_payload["script_path"])
    assert script_path.is_file()
    ast.parse(script_path.read_text(encoding="utf-8"))

    # Missing runplz raises FileNotFoundError when execute=True
    plan = build_plan(PipelineInputs(sample="P1", rna_fastq_1="/data/r1.fq.gz"), output=str(tmp_path / "o"), tools=("piscem",))
    with pytest.raises(FileNotFoundError, match="requires `runplz`"):
        run_pipeline(plan, execute=True, runplz_bin="/nonexistent/runplz")


def test_piscem_infer_quant_assembly_and_t1k_preference(tmp_path):
    out_dir = tmp_path / "piscem_out"
    (out_dir / "piscem").mkdir(parents=True)
    (out_dir / "piscem" / "P1.quant").write_text(
        "target_name\tlen\teelen\ttpm\tecount\n"
        "ENST00000123456.1|ENSG00000123456.1|-|-|G1-201|G1|1000|\t1000\t800\t15.5\t100\n"
        "ENST00000123458.2|ENSG00000123456.1|-|-|G1-202|G1|900|\t900\t700\t24.5\t150\n"
        "ENST00000123457.1_PAR_Y|ENSG00000123456.1_PAR_Y|-|-|G1Y-201|G1Y|1000|\t1000\t800\t60.0\t400\n",
        encoding="utf-8",
    )
    assembled = assemble_vaxrank_inputs(out_dir, sample="P1")
    assert assembled.gene_expression_table_path is not None
    gene_text = Path(assembled.gene_expression_table_path).read_text(encoding="utf-8")
    assert "ENSG00000123456\tG1\t40.000000" in gene_text
    assert "ENSG00000123456_PAR_Y\tG1Y\t60.000000" in gene_text
    assert "--gene-expression" in assembled.recommended_vaxrank_flags
    assert "--reference-fallback" not in assembled.recommended_vaxrank_flags  # no --bam + --vcf combo

    # T1K genotype files take precedence over sibling *_expression.tsv in the same dir
    t1k_dir_a = tmp_path / "t1k_a"
    t1k_dir_b = tmp_path / "t1k_b"
    kept = _prefer_t1k_genotype_files([
        t1k_dir_a / "s_rna_expression.tsv",
        t1k_dir_a / "s_rna_genotype.tsv",
        t1k_dir_b / "s_rna_expression.tsv",
    ])
    assert kept == [t1k_dir_a / "s_rna_genotype.tsv", t1k_dir_b / "s_rna_expression.tsv"]


def test_assemble_oarfish_normalizes_counts_to_tpm(tmp_path):
    out_dir = tmp_path / "oar_out"
    (out_dir / "oarfish").mkdir(parents=True)
    quant_path = out_dir / "oarfish" / "P_ONT.quant"
    quant_path.write_text(
        "tname\tlen\tnum_reads\n"
        "ENST00000123456.1|ENSG00000123456.1|-|-|G1-201|G1|1000|\t1000\t10.0\n"
        "ENST00000123458.2|ENSG00000123456.1|-|-|G1-202|G1|900|\t900\t15.0\n"
        "ENST00000123457.1_PAR_Y|ENSG00000123456.1_PAR_Y|-|-|G1Y-201|G1Y|1000|\t1000\t75.0\n",
        encoding="utf-8",
    )

    direct = rollup_oarfish_gencode_to_gene_tsv(quant_path, tmp_path / "direct_oar.tsv")
    direct_text = direct.read_text(encoding="utf-8")
    assert "ENSG00000123456\tG1\t250000.000000" in direct_text
    assert "ENSG00000123456_PAR_Y\tG1Y\t750000.000000" in direct_text

    assembled = assemble_vaxrank_inputs(out_dir, sample="P_ONT")
    assert assembled.gene_expression_table_path is not None
    asm_text = Path(assembled.gene_expression_table_path).read_text(encoding="utf-8")
    assert "ENSG00000123456\tG1\t250000.000000" in asm_text
    assert "ENSG00000123456_PAR_Y\tG1Y\t750000.000000" in asm_text


def test_intake_and_planner_existing_fusions_and_gtf_checks():
    report = classify_clinical_uris([
        "s3://b/sample/fusions.tsv",
        "s3://b/sample/fusions.discarded.tsv",
        "s3://b/sample/sample.purple.cnv.somatic.tsv",
    ])
    slots = report.slots_dict()
    assert slots["existing_fusions"] == "s3://b/sample/fusions.tsv"
    assert slots["existing_clonality_input"] == "s3://b/sample/sample.purple.cnv.somatic.tsv"
    assert "s3://b/sample/fusions.discarded.tsv" in report.unclassified

    # Supplying existing_fusions skips arriba in preset="openvax"
    plan_with_fusions = build_plan(
        PipelineInputs(
            sample="P2",
            tumor_dna_bam="/data/t.bam",
            normal_dna_bam="/data/n.bam",
            rna_fastq_1="/data/r1.fq.gz",
            existing_fusions="/data/fusions.tsv",
        ),
        preset="openvax",
    )
    assert "arriba" not in plan_with_fusions.tool_names
    assert "star" in plan_with_fusions.tool_names

    # Human arriba without --annotation-gtf notes automatic human GTF download
    plan_human_auto_gtf = build_plan(
        PipelineInputs(sample="P3", rna_bam="/data/star.bam"),
        tools=("arriba",),
    )
    assert any("auto-download matching human GENCODE/Ensembl GTF" in n for n in plan_human_auto_gtf.notes)

    # Non-human arriba without --annotation-gtf fails fast at plan time
    with pytest.raises(ValueError, match="--annotation-gtf"):
        build_plan(
            PipelineInputs(sample="DOG2", species="dog", rna_bam="/data/dog_rna.bam", reference_fasta="/refs/dog.fa"),
            tools=("arriba",),
        )


def test_rendered_script_helpers_and_cram_rna_support(tmp_path, monkeypatch):
    plan = build_plan(
        PipelineInputs(
            sample="P_HELP",
            genome_build="GRCh38",
            tumor_dna_bam="/data/t.bam",
            existing_rna_bam="s3://bucket/rna.cram",
            reference_fasta="/refs/ref.fa",
        ),
        output="s3://out-bucket/P_HELP",
        tools=("t1k-dna", "t1k-rna", "piscem"),
        backend="brev",
    )
    script_text = render_runplz_script(plan)
    assert 'inputs.get("rna_bam") or inputs.get("existing_rna_bam")' in script_text
    assert '"--reference", str(ref_fa)' in script_text
    assert '"--fld-mean", "200", "--fld-sd", "30"' in script_text
    assert "parse_t1k_alleles" in script_text
    assert "'awscli'" in script_text

    script_file = tmp_path / "rendered_pipeline.py"
    script_file.write_text(script_text, encoding="utf-8")
    spec = importlib.util.spec_from_file_location("rendered_pipeline_mod", script_file)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    # Test parse_t1k_alleles extracts 2-field prefixes from T1K headerless genotype TSV
    gt_tsv = tmp_path / "sample_genotype.tsv"
    gt_tsv.write_text(
        "HLA-A\t2\tHLA-A*01:01:01\t42.0\t30\tHLA-A*02:01:01:02\t38.0\t30\n"
        "HLA-B\t1\tHLA-B*08:01:01\t25.0\t30\t.\t0\t0\n",
        encoding="utf-8",
    )
    assert mod.parse_t1k_alleles(gt_tsv) == ["HLA-A*01:01", "HLA-A*02:01", "HLA-B*08:01"]

    # Test ensure_annotation_gtf decompresses .gtf.gz cleanly for STAR/Arriba
    gz_gtf = tmp_path / "genes.gtf.gz"
    with gzip.open(gz_gtf, "wt", encoding="utf-8") as fh:
        fh.write("chr1\ttest\texon\t1\t100\t.\t+\t.\tgene_id \"G1\";\n")
    plain_gtf = mod.ensure_annotation_gtf("GRCh38", str(gz_gtf), tmp_path / "work", is_human=True)
    assert plain_gtf is not None and plain_gtf.name == "genes.gtf"
    assert "gene_id" in plain_gtf.read_text(encoding="utf-8")

    # Test _resolve_remote_work_dir respects OPENVAX2_WORK_DIR override
    custom_work = tmp_path / "custom_work"
    monkeypatch.setenv("OPENVAX2_WORK_DIR", str(custom_work))
    assert mod._resolve_remote_work_dir() == custom_work
