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

"""Tests for the lightweight, friendly, colorful ``openvax`` CLI and path router."""

from __future__ import annotations

import json
import os
import subprocess

import pytest

from openvax import (
    OPENVAX_PATHS,
    PATH_DIRECT,
    PATH_HYBRID,
    PATH_MULTIMODAL,
    PATH_RAW_NGS,
    OpenVaxRequest,
    build_vaxrank_argv,
    build_vaxrank_input_manifest,
    check_environment,
    encode_magnetar_vaxrank_args,
    execute_route,
    render_check_report,
    render_route_plan,
    render_welcome_guide,
    route_request,
    should_use_color,
    strip_ansi,
    validate_direct_fusion_file,
)
from openvax.cli import build_parser
from openvax.cli import main as cli_main

ARRIBA_FUSION_TSV = (
    "#gene1\tgene2\tbreakpoint1\tbreakpoint2\treading_frame\tsplit_reads1\tsplit_reads2\tconfidence\tpeptide_sequence\n"
    "BCR\tABL1\tchr22:23290413\tchr9:130854064\tin-frame\t12\t8\thigh\tAEMLGDLSV|KALLQALQR\n"
)
STAR_FUSION_CODING_TSV = (
    "#FusionName\tJunctionReadCount\tSpanningFragCount\tLeftGene\tLeftBreakpoint\t"
    "RightGene\tRightBreakpoint\tPROT_FUSION_TYPE\tCDS_LEFT_RANGE\tFUSION_TRANSL\n"
    "EML4--ALK\t15\t7\tEML4^ENSG00000143924\tchr2:42295517:+\t"
    "ALK^ENSG00000171094\tchr2:29223528:-\tINFRAME\t1-27\tMGDQKLSVRAEMLGDLSVKALLQALQR\n"
)
STAR_FUSION_UNTRANSLATED_TSV = (
    "#FusionName\tJunctionReadCount\tSpanningFragCount\tLeftGene\tLeftBreakpoint\tRightGene\tRightBreakpoint\n"
    "EML4--ALK\t15\t7\tEML4^ENSG00000143924\tchr2:42295517:+\tALK^ENSG00000171094\tchr2:29223528:-\n"
)
PBFUSION_BREAKPOINT_TSV = (
    "#chr1\tstart1\tend1\tchr2\tstart2\tend2\n"
    "chr22\t23290413\t23290414\tchr9\t130854064\t130854065\n"
)


def test_welcome_guide_has_color_plain_mode_and_all_four_paths(capsys):
    colored = render_welcome_guide(color=True)
    plain = render_welcome_guide(color=False)
    assert "\033[" in colored
    assert "\033[" not in plain
    assert strip_ansi(colored) == plain

    for path in OPENVAX_PATHS:
        assert f"Path {path.number}:" in plain
    assert "magnetar" in plain
    assert "vaxrank" in plain
    assert "tumor-specific antigen" in plain.lower()

    # Bare `openvax` prints the guide cleanly
    assert cli_main(["--no-color"]) == 0
    out = capsys.readouterr().out
    assert "OPENVAX ECOSYSTEM" in out

    # JSON path listing works
    assert cli_main(["paths", "--json"]) == 0
    paths_json = json.loads(capsys.readouterr().out)
    assert [p["path_id"] for p in paths_json] == [PATH_DIRECT, PATH_HYBRID, PATH_RAW_NGS, PATH_MULTIMODAL]


def test_no_color_and_force_color_env(monkeypatch):
    monkeypatch.delenv("FORCE_COLOR", raising=False)
    monkeypatch.setenv("NO_COLOR", "1")
    assert should_use_color() is False
    assert should_use_color(force=True) is True

    monkeypatch.delenv("NO_COLOR", raising=False)
    monkeypatch.setenv("FORCE_COLOR", "1")
    assert should_use_color() is True
    assert should_use_color(force=False) is False


def test_route_path_1_direct_vaxrank_skips_ngs():
    dec = route_request(
        OpenVaxRequest(
            sample="PT01",
            output_dir="/tmp/pt01_out",
            vcfs=("somatic.snv.vcf.gz",),
            sv_vcfs=("somatic.sv.vcf.gz",),
            germline_vcf="germline.vcf.gz",
            rna_bam="tumor.rna.bam",
            mhc_alleles=("HLA-A*02:01", "HLA-B*07:02"),
            fusions=("arriba.fusions.tsv",),
            gene_expression="gene_expression.tsv",
            purity_evidence="purity_evidence.json",
            cancer_type="LUAD",
        )
    )
    assert dec.path_id == PATH_DIRECT
    assert dec.runs_magnetar is False
    assert dec.runs_vaxrank is True
    assert dec.missing_for_direct == ()
    assert len(dec.commands) == 1
    cmd = dec.commands[0]
    assert cmd[0] == "vaxrank"
    assert cmd.count("--vcf") == 2
    assert "--bam" in cmd
    assert "--fusions" not in cmd
    assert "--input-manifest" in cmd
    assert len(dec.generated_files) == 1
    manifest_path, manifest_text = dec.generated_files[0]
    assert manifest_path.endswith("PT01.input_manifest.json")
    manifest_doc = json.loads(manifest_text)
    assert manifest_doc["schema"] == "vaxrank.input_manifest.v1"
    assert manifest_doc["patient_id"] == "PT01"
    assert manifest_doc["reference_assembly"] == "GRCh38"
    assert manifest_doc["mhc_alleles"] == ["HLA-A*02:01", "HLA-B*07:02"]
    assert manifest_doc["inputs"][0]["format"] == "fusions"
    assert manifest_doc["direct"] == {}
    assert "--mhc-predictor" in cmd and "mhcflurry" in cmd
    assert "--reference-fallback" in cmd and "always" in cmd
    assert "--purity-evidence" in cmd
    assert "--output-isovar-csv" in cmd
    assert "--output-epitopes" in cmd
    assert "--output-neoepitope-report" in cmd
    assert "--output-tumor-board-dossier" in cmd

    rendered = render_route_plan(dec, color=False)
    assert "SKIPPED" in rendered
    assert "VAXRANK" in rendered
    assert "PT01.input_manifest.json" in rendered


def test_route_path_1_skip_ngs_flag_and_missing_hints():
    dec = route_request(
        OpenVaxRequest(
            sample="PT_SKIP",
            tumor_dna_fastq_1="raw_t_R1.fq.gz",
            skip_ngs=True,
        )
    )
    assert dec.path_id == PATH_DIRECT
    assert dec.runs_magnetar is False
    assert any("--skip-ngs" in w for w in dec.warnings)
    assert len(dec.missing_for_direct) == 3

    with pytest.raises(ValueError, match="missing required inputs"):
        execute_route(dec, dry_run=False)


def test_route_path_2_hybrid_magnetar_reuses_existing_vcfs():
    dec = route_request(
        OpenVaxRequest(
            sample="PT_HYB",
            vcfs=("existing.somatic.vcf.gz",),
            tumor_dna_bam="s3://clinical/PT_HYB_tumor.cram",
            rna_fastq_1="s3://clinical/PT_HYB_rna_R1.fq.gz",
            backend="colab",
        )
    )
    assert dec.path_id == PATH_HYBRID
    assert dec.runs_magnetar is True
    assert dec.runs_vaxrank is True
    cmd = dec.commands[0]
    assert cmd[:2] == ("magnetar", "run")
    assert "--preset" in cmd and "mhc-rna" in cmd
    assert "--existing-vcf" in cmd and "existing.somatic.vcf.gz" in cmd
    assert "--run-vaxrank" in cmd


def test_route_path_3_full_magnetar_raw_ngs_and_vendor_pdf():
    dec = route_request(
        OpenVaxRequest(
            sample="PT_RAW",
            intake=("delivery.pdf",),
            backend="slurm",
            use_gpu=True,
            gpu_type="A100",
            long_reads=True,
            output_dir="gs://igi/PT_RAW",
        )
    )
    assert dec.path_id == PATH_RAW_NGS
    assert dec.runs_magnetar is True
    cmd = dec.commands[0]
    assert cmd[:2] == ("magnetar", "run")
    assert "--intake" in cmd and "delivery.pdf" in cmd
    assert "--backend" in cmd and "slurm" in cmd
    assert "--gpu" in cmd and "--gpu-type" in cmd and "A100" in cmd
    assert "--long-reads" in cmd
    assert "--run-vaxrank" in cmd


def test_route_path_4_multimodal_manifest():
    dec = route_request(
        OpenVaxRequest(
            sample="PT_7MOD",
            manifest="patient.manifest.json",
            submit_workflow=True,
            backend="modal",
            use_gpu=True,
            hifiasm_minisv=True,
            reconcile_vcfs=True,
            output_dir="/tmp/pt_7mod",
        )
    )
    assert dec.path_id == PATH_MULTIMODAL
    assert len(dec.commands) == 1
    assert dec.commands[0][:3] == ("magnetar", "workflow", "build")
    assert "--hifiasm-minisv" in dec.commands[0]
    assert "--submit" in dec.commands[0]
    assert "--manifest" in dec.commands[0]
    assert "--run-vaxrank" in dec.commands[0]


def test_named_route_dry_run_and_backend(tmp_path, capsys):
    root = tmp_path / "plans with spaces"
    flags = ["--manifest", "demo patient.json", "--run-name", "baseline review", "--profile", "site one.yaml",
             "--output", str(root)]
    assert cli_main(["run", *flags, "--dry-run", "--json"]) == 0
    build = json.loads(capsys.readouterr().out)["commands"][0]
    assert not root.exists()
    assert "--backend" not in build
    assert build[build.index("--profile") + 1] == "site one.yaml"
    assert build[build.index("--run-name") + 1] == "baseline review"
    assert cli_main(["explain", *flags, "--backend", "local", "--json"]) == 0
    assert "local" in json.loads(capsys.readouterr().out)["commands"][0]
    assert "--run-name" not in route_request(OpenVaxRequest(run_name="demo")).commands[0]
    for vcfs in ((), ("example.vcf",)):
        cmd = route_request(OpenVaxRequest(tumor_dna_bam="input.bam", vcfs=vcfs, run_name="demo")).commands[0]
        assert cmd[cmd.index("--run-name") + 1] == "demo"


@pytest.mark.parametrize("submit", [True, False])
def test_one_manifest_command_for_plan_or_explicit_submission(tmp_path, monkeypatch, submit):
    calls = []
    monkeypatch.setattr("shutil.which", lambda exe: exe)

    def call(cmd, **kwargs):
        calls.append(cmd)
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(subprocess, "run", call)
    flags = ["--submit-workflow", "--worker-lifetime-seconds", "3600"] if submit else []
    root = tmp_path / "new run"
    assert cli_main(["run", "--manifest", "case.yaml", "--run-name", "demo 1", "-o", str(root),
                     "--profile", "site one.yaml", "--allow-realign", "--json", *flags]) == 0
    assert len(calls) == 1
    cmd = calls[0]
    assert cmd[:3] == ["magnetar", "workflow", "build"]
    assert cmd[cmd.index("--output")+1] == str(root)
    assert "--backend" not in cmd
    assert "--json" in cmd and "--allow-realign" in cmd
    assert ("--submit" in cmd) == submit
    assert ("--run-vaxrank" in cmd) == submit
    assert ("3600" in cmd) == submit
    assert not root.exists()


def test_old_magnetar_never_retries_without_flags(monkeypatch, capsys):
    calls = []

    def call(cmd, **kwargs):
        calls.append(cmd)
        return subprocess.CompletedProcess(cmd, 2)

    monkeypatch.setattr("shutil.which", lambda exe: exe)
    monkeypatch.setattr(subprocess, "run", call)
    assert cli_main(["run", "--manifest", "case.yaml", "--run-name", "demo", "--submit-workflow"]) == 2
    assert len(calls) == 1 and "--submit" in capsys.readouterr().err


def test_manifest_guards_and_private_previews():
    with pytest.raises(ValueError):
        OpenVaxRequest(submit_workflow=True)
    with pytest.raises(ValueError):
        OpenVaxRequest(manifest="a", worker_lifetime_seconds=5)
    plan = route_request(OpenVaxRequest(intake=("fake.pdf",), pdf_password="do-not-display"))
    assert "do-not-display" in plan.commands[0]
    assert "do-not-display" not in json.dumps(plan.to_dict())
    assert "do-not-display" not in render_route_plan(plan)


def test_workflow_views(monkeypatch, capsys):
    calls = []
    monkeypatch.setattr("shutil.which", lambda exe: exe)

    def run(cmd, **kwargs):
        calls.append(cmd)
        return subprocess.CompletedProcess(cmd, 2 if "old" in cmd else 0)

    monkeypatch.setattr(subprocess, "run", run)
    assert cli_main(["status", "plan root", "--watch", "--html"]) == 0
    assert cli_main(["estimate", "plan root", "--rates", "site card.json"]) == 0
    assert calls == [["magnetar", "status", "plan root", "--watch", "--html"],
                     ["magnetar", "estimate", "plan root", "--rates", "site card.json"]]
    assert cli_main(["status", "old"]) == 2
    assert "supports" in capsys.readouterr().err


def test_cli_check_explain_direct_execution_and_ngs_passthrough(tmp_path, monkeypatch, capsys):
    # 1. `openvax check --json`
    rc_chk = cli_main(["--no-color", "check", "--json"])
    assert rc_chk == 0
    chk_payload = json.loads(capsys.readouterr().out)
    assert chk_payload["schema"] == "openvax.environment_check.v1"
    assert any(t["name"] == "magnetar" for t in chk_payload["tools"])
    assert any(t["name"] == "vaxrank" for t in chk_payload["tools"])

    rendered_chk = render_check_report(check_environment(), color=False)
    assert "OPENVAX ENVIRONMENT CHECK" in rendered_chk

    # 2. `openvax explain --json` (dry run)
    rc_exp = cli_main([
        "--no-color",
        "explain",
        "--vcf", "t.vcf.gz",
        "--rna-bam", "t.rna.bam",
        "--mhc-alleles", "HLA-A*02:01,HLA-B*07:02",
        "--output", str(tmp_path / "exp_out"),
        "--json",
    ])
    assert rc_exp == 0
    exp_payload = json.loads(capsys.readouterr().out)
    assert exp_payload["path_id"] == PATH_DIRECT
    assert exp_payload["runs_magnetar"] is False

    # 3. Live shim execution for Path 1 (`vaxrank`), Path 3 (`magnetar`), and `openvax ngs`
    bin_dir = tmp_path / "fake_bin"
    bin_dir.mkdir()
    vx_log = tmp_path / "vaxrank_argv.json"
    mag_log = tmp_path / "magnetar_argv.json"

    (bin_dir / "vaxrank").write_text(
        f"#!/usr/bin/env python3\nimport json, sys\nopen({str(vx_log)!r}, 'w').write(json.dumps(sys.argv[1:]))\n",
        encoding="utf-8",
    )
    (bin_dir / "magnetar").write_text(
        f"#!/usr/bin/env python3\nimport json, sys\nopen({str(mag_log)!r}, 'w').write(json.dumps(sys.argv[1:]))\n",
        encoding="utf-8",
    )
    (bin_dir / "vaxrank").chmod(0o755)
    (bin_dir / "magnetar").chmod(0o755)
    monkeypatch.setenv("PATH", str(bin_dir) + os.pathsep + os.environ.get("PATH", ""))

    # Path 1 runs vaxrank directly (magnetar never invoked)
    rc_direct = cli_main([
        "--no-color",
        "run",
        "--sample", "DIRECT1",
        "--vcf", "somatic.vcf.gz",
        "--rna-bam", "tumor.rna.bam",
        "--mhc-alleles", "HLA-A*02:01",
        "--output", str(tmp_path / "direct_out"),
    ])
    assert rc_direct == 0
    assert vx_log.is_file()
    assert not mag_log.is_file()
    vx_argv = json.loads(vx_log.read_text(encoding="utf-8"))
    assert "--vcf" in vx_argv and "somatic.vcf.gz" in vx_argv
    assert "--bam" in vx_argv and "tumor.rna.bam" in vx_argv

    # Path 3 delegates cleanly to magnetar
    rc_ngs = cli_main([
        "--no-color",
        "run",
        "--sample", "RAW1",
        "--tumor-dna-fastq-1", "t_R1.fq.gz",
        "--rna-fastq-1", "r_R1.fq.gz",
        "--backend", "slurm",
        "--output", str(tmp_path / "raw_out"),
    ])
    assert rc_ngs == 0
    mag_argv = json.loads(mag_log.read_text(encoding="utf-8"))
    assert mag_argv[0] == "run"
    assert "--run-vaxrank" in mag_argv
    assert "--tumor-dna-fastq-1" in mag_argv

    # `openvax ngs ...` forwards straight to `magnetar`
    rc_pass = cli_main(["--no-color", "ngs", "tools", "--json"])
    assert rc_pass == 0
    assert json.loads(mag_log.read_text(encoding="utf-8")) == ["tools", "--json"]


def test_path1_forwards_genome_fasta_repeatable_clonality_loh_workers_and_duplicates(tmp_path, capsys):
    rc = cli_main([
        "--no-color",
        "explain",
        "--sample", "COLO829",
        "--genome-build", "GRCh37",
        "--reference-fasta", "hg19.fa",
        "--vcf", "somatic.vcf.gz",
        "--rna-bam", "rna.bam",
        "--gene-expression", "expression.tsv",
        "--mhc-alleles", "HLA-A*01:01,HLA-B*08:01",
        "--mhc-loh-alleles", "HLA-B*08:01,HLA-C*07:06",
        "--clonality-input", "t1.clonality.tsv",
        "--clonality-input", "t2.clonality.tsv",
        "--num-workers", "16",
        "--duplicate-candidates", "best",
        "--output", str(tmp_path / "out"),
        "--json",
    ])
    assert rc == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["path_id"] == PATH_DIRECT
    cmd = payload["commands"][0]
    assert cmd[cmd.index("--genome") + 1] == "GRCh37"
    assert cmd[cmd.index("--genome-fasta") + 1] == "hg19.fa"
    assert cmd[cmd.index("--mhc-loh-alleles") + 1] == "HLA-B*08:01,HLA-C*07:06"
    assert cmd[cmd.index("--num-workers") + 1] == "16"
    assert cmd[cmd.index("--duplicate-candidates") + 1] == "best"
    clonality_vals = [cmd[i + 1] for i, tok in enumerate(cmd) if tok == "--clonality-input"]
    assert clonality_vals == ["t1.clonality.tsv", "t2.clonality.tsv"]


def test_path2_hybrid_forwarding_and_path4_magnetar_v02_flags():
    # Path 2 forwards Vaxrank policies via --vaxrank-arg=<tok> and enables --fail-fast.
    dec_hyb = route_request(
        OpenVaxRequest(
            sample="PT_HYB",
            vcfs=("snv.vcf.gz",),
            tumor_dna_bam="tumor.bam",
            mhc_loh_alleles=("HLA-B*08:01",),
            num_workers=8,
            duplicate_candidates="best",
            reference_fallback="never",
            mhc_predictor="other",
            clonality_inputs=("c1.tsv", "c2.tsv"),
        )
    )
    assert dec_hyb.path_id == PATH_HYBRID
    cmd_hyb = dec_hyb.commands[0]
    assert "--fail-fast" in cmd_hyb
    assert cmd_hyb[cmd_hyb.index("--existing-clonality-input") + 1] == "c1.tsv"
    forwarded = [tok.split("=", 1)[1] for tok in cmd_hyb if tok.startswith("--vaxrank-arg=")]
    assert forwarded == [
        "--mhc-predictor", "other",
        "--reference-fallback", "never",
        "--mhc-loh-alleles", "HLA-B*08:01",
        "--clonality-input", "c2.tsv",
        "--num-workers", "8",
        "--duplicate-candidates", "best",
    ]
    assert "--vaxrank-arg" not in cmd_hyb

    # Path 4 forwards --force-gpu, --force-cpu, --personal-normal-refine, --pangenome-gfa.
    dec_mm = route_request(
        OpenVaxRequest(
            sample="PT_V02",
            manifest="patient.yaml",
            use_gpu=True,
            force_gpu=("star_*",),
            force_cpu=("align_ont_*",),
            personal_normal_refine=True,
            pangenome_gfa="hprc.gfa.gz",
            output_dir="/tmp/pt_v02",
        )
    )
    assert dec_mm.path_id == PATH_MULTIMODAL
    cmd_mm = dec_mm.commands[0]
    assert cmd_mm[cmd_mm.index("--force-gpu") + 1] == "star_*"
    assert cmd_mm[cmd_mm.index("--force-cpu") + 1] == "align_ont_*"
    assert "--personal-normal-refine" in cmd_mm
    assert cmd_mm[cmd_mm.index("--pangenome-gfa") + 1] == "hprc.gfa.gz"


def test_magnetar_vaxrank_arg_encoding_for_hybrid_and_raw_routes():
    import argparse

    assert encode_magnetar_vaxrank_args(["--num-workers", "8", "--foo=bar"]) == [
        "--vaxrank-arg=--num-workers",
        "--vaxrank-arg=8",
        "--vaxrank-arg=--foo=bar",
    ]

    # Mirror Magnetar's argparse `--vaxrank-arg` definition to verify flag-like tokens parse cleanly.
    parser = argparse.ArgumentParser()
    parser.add_argument("--vaxrank-arg", action="append", default=[])

    for path_id, base_kwargs in (
        (PATH_HYBRID, {"vcfs": ("s.vcf",), "rna_fastq_1": "reads.fq"}),
        (PATH_RAW_NGS, {"tumor_dna_fastq_1": "t_R1.fq.gz", "rna_fastq_1": "r_R1.fq.gz"}),
    ):
        dec = route_request(
            OpenVaxRequest(
                **base_kwargs,
                mhc_loh_alleles=("HLA-A*02:01", "HLA-B*07:02"),
                num_workers=8,
                duplicate_candidates="best",
                vaxrank_extra_args=("--min-rna-alt-reads", "2", "--output-csv=out.csv"),
            )
        )
        assert dec.path_id == path_id
        cmd = dec.commands[0]
        assert "--vaxrank-arg" not in cmd
        vax_flags = [tok for tok in cmd if tok.startswith("--vaxrank-arg=")]
        ns = parser.parse_args(vax_flags)
        assert ns.vaxrank_arg == [
            "--mhc-loh-alleles", "HLA-A*02:01,HLA-B*07:02",
            "--num-workers", "8",
            "--duplicate-candidates", "best",
            "--min-rna-alt-reads", "2",
            "--output-csv=out.csv",
        ]


def test_paired_explicit_overrides_change_downstream_or_fail_loudly():
    # Paired tests on Path 2 (hybrid) & Path 3 (raw): explicit policy changes effective command.
    for base_kwargs in (
        {"vcfs": ("v.vcf",), "rna_fastq_1": "r.fq"},
        {"tumor_dna_fastq_1": "t.fq", "rna_fastq_1": "r.fq"},
    ):
        base_cmd = route_request(OpenVaxRequest(**base_kwargs)).commands[0]
        fb_cmd = route_request(OpenVaxRequest(**base_kwargs, reference_fallback="never")).commands[0]
        pred_cmd = route_request(OpenVaxRequest(**base_kwargs, mhc_predictor="other")).commands[0]
        assert "--vaxrank-arg=--reference-fallback" not in base_cmd
        assert "--vaxrank-arg=--reference-fallback" in fb_cmd and "--vaxrank-arg=never" in fb_cmd
        assert "--vaxrank-arg=--mhc-predictor" not in base_cmd
        assert "--vaxrank-arg=--mhc-predictor" in pred_cmd and "--vaxrank-arg=other" in pred_cmd

    # Path 2/3 reject multi-file inputs that overflow magnetar run's single --existing-* slot.
    with pytest.raises(ValueError, match="Multiple --vcf inputs"):
        route_request(OpenVaxRequest(vcfs=("a.vcf", "b.vcf"), tumor_dna_bam="tumor.bam"))
    with pytest.raises(ValueError, match="Multiple --sv-vcf inputs"):
        route_request(OpenVaxRequest(sv_vcfs=("a.sv.vcf", "b.sv.vcf"), tumor_dna_bam="tumor.bam"))
    with pytest.raises(ValueError, match="Multiple --fusions inputs"):
        route_request(OpenVaxRequest(fusions=("a.tsv", "b.tsv"), tumor_dna_bam="tumor.bam"))

    # Path 2/3 reject workflow-only flags instead of silently dropping them.
    for bad_kwargs in (
        {"hifiasm_minisv": True},
        {"force_gpu": ("star_*",)},
        {"force_cpu": ("snv_*",)},
        {"personal_normal_refine": True},
        {"pangenome_gfa": "hprc.gfa.gz"},
        {"reconcile_vcfs": True},
    ):
        with pytest.raises(ValueError, match="manifest-workflow"):
            route_request(OpenVaxRequest(tumor_dna_fastq_1="t.fq", **bad_kwargs))

    # Path 4 (--manifest) rejects separate inputs and ranking overrides instead of silently dropping them.
    for bad_kwargs in (
        {"vcfs": ("s.vcf",)},
        {"rna_bam": "tumor.bam"},
        {"mhc_alleles": ("HLA-A*02:01",)},
        {"mhc_loh_alleles": ("HLA-B*07:02",)},
        {"mhc_predictor": "other"},
        {"reference_fallback": "never"},
        {"num_workers": 8},
        {"duplicate_candidates": "best"},
        {"vaxrank_extra_args": ("--foo",)},
        {"tumor_dna_fastq_1": "t.fq"},
        {"species": "mouse"},
        {"genome_build": "GRCh37"},
        {"reconcile_vcfs": True},
    ):
        with pytest.raises(ValueError):
            route_request(OpenVaxRequest(manifest="patient.yaml", output_dir="/tmp/mm", **bad_kwargs))

    # Path 1 rejects conflicting purity sources and NGS/workflow-only flags when not --skip-ngs.
    with pytest.raises(ValueError, match="--purity-evidence and --tumor-purity"):
        route_request(
            OpenVaxRequest(
                vcfs=("s.vcf",),
                rna_bam="r.bam",
                mhc_alleles=("HLA-A*02:01",),
                purity_evidence="purity.json",
                tumor_purity=0.6,
            )
        )
    with pytest.raises(ValueError, match="NGS/workflow-only"):
        route_request(
            OpenVaxRequest(
                vcfs=("s.vcf",),
                rna_bam="r.bam",
                mhc_alleles=("HLA-A*02:01",),
                use_gpu=True,
            )
        )
    with pytest.raises(ValueError, match="--tumor-dna-fastq-1"):
        OpenVaxRequest(tumor_dna_fastq_2="t_R2.fq.gz")
    with pytest.raises(ValueError, match="--pdf-password"):
        OpenVaxRequest(pdf_password="secret")


def test_direct_vaxrank_rejects_cloud_output_uris_and_creates_no_local_scheme_dirs(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    bin_dir = tmp_path / "fake_bin"
    bin_dir.mkdir()
    vx_log = tmp_path / "vx.json"
    (bin_dir / "vaxrank").write_text(
        f"#!/usr/bin/env python3\nimport json, sys\nopen({str(vx_log)!r}, 'w').write(json.dumps(sys.argv[1:]))\n",
        encoding="utf-8",
    )
    (bin_dir / "vaxrank").chmod(0o755)
    monkeypatch.setenv("PATH", str(bin_dir) + os.pathsep + os.environ.get("PATH", ""))

    # Cloud URIs are rejected in build_vaxrank_argv, route_request, explain, and run.
    for uri, scheme_dir in (("gs://test/path", "gs:"), ("s3://test/path", "s3:")):
        req = OpenVaxRequest(
            vcfs=("somatic.vcf.gz",),
            rna_bam="tumor.rna.bam",
            mhc_alleles=("HLA-A*02:01",),
            output_dir=uri,
        )
        with pytest.raises(ValueError, match="local --output directory"):
            build_vaxrank_argv(req)
        with pytest.raises(ValueError, match="local --output directory"):
            route_request(req)
        assert cli_main([
            "--no-color", "run",
            "--vcf", "somatic.vcf.gz",
            "--rna-bam", "tumor.rna.bam",
            "--mhc-alleles", "HLA-A*02:01",
            "--output", uri,
        ]) == 2
        assert "local --output directory" in capsys.readouterr().err
        assert not (tmp_path / scheme_dir).exists()
        assert not vx_log.exists()

    # Local output path works cleanly.
    local_out = tmp_path / "local_run"
    assert cli_main([
        "--no-color", "run",
        "--vcf", "somatic.vcf.gz",
        "--rna-bam", "tumor.rna.bam",
        "--mhc-alleles", "HLA-A*02:01",
        "--output", str(local_out),
    ]) == 0
    assert local_out.is_dir()
    assert vx_log.is_file()


def test_direct_vcf_only_fusion_only_and_joint_input_manifest(tmp_path, monkeypatch, capsys):
    fusion_file = tmp_path / "arriba.fusions.tsv"
    fusion_file.write_text(ARRIBA_FUSION_TSV, encoding="utf-8")

    # 1. VCF-only: emits --vcf, no --input-manifest, no generated files.
    dec_vcf = route_request(
        OpenVaxRequest(
            sample="PT_VCF",
            output_dir=str(tmp_path / "out_vcf"),
            vcfs=("a.vcf",),
            rna_bam="rna.bam",
            mhc_alleles=("HLA-A*02:01",),
        )
    )
    assert "--vcf" in dec_vcf.commands[0]
    assert "--input-manifest" not in dec_vcf.commands[0]
    assert "--output-isovar-csv" in dec_vcf.commands[0]
    assert dec_vcf.generated_files == ()

    # 2. Single fusion-only: emits --fusions, no --input-manifest.
    dec_fus = route_request(
        OpenVaxRequest(
            sample="PT_FUS",
            output_dir=str(tmp_path / "out_fus"),
            fusions=(str(fusion_file),),
            mhc_alleles=("HLA-A*02:01",),
        )
    )
    assert dec_fus.missing_for_direct == ()
    assert "--fusions" in dec_fus.commands[0]
    assert "--output-isovar-csv" not in dec_fus.commands[0]
    assert "--input-manifest" not in dec_fus.commands[0]
    assert dec_fus.generated_files == ()

    # 3. Joint VCF + BAM + fusions: emits --input-manifest JSON (not --fusions) and writes only on run.
    joint_out = tmp_path / "out_joint"
    assert cli_main([
        "--no-color", "explain",
        "--sample", "PT_JOINT",
        "--vcf", "a.vcf",
        "--rna-bam", "rna.bam",
        "--fusions", str(fusion_file),
        "--mhc-alleles", "HLA-A*02:01",
        "--output", str(joint_out),
        "--json",
    ]) == 0
    exp = json.loads(capsys.readouterr().out)
    cmd = exp["commands"][0]
    assert "--fusions" not in cmd
    assert "--input-manifest" in cmd
    manifest_path = tmp_path / "out_joint" / "vaxrank" / "PT_JOINT.input_manifest.json"
    assert exp["generated_files"] == [str(manifest_path)]
    assert not manifest_path.exists()

    # Joint manifest without explicit --mhc-alleles flags missing prerequisite even if --mhc-allele-status is set.
    dec_no_alleles = route_request(
        OpenVaxRequest(
            sample="PT_NO_HLA",
            output_dir=str(tmp_path / "out_nohla"),
            vcfs=("a.vcf",),
            rna_bam="rna.bam",
            fusions=(str(fusion_file),),
            mhc_allele_status="status.tsv",
        )
    )
    assert any("--mhc-alleles" in m for m in dec_no_alleles.missing_for_direct)

    # Executing Path 1 writes the manifest JSON before calling vaxrank.
    bin_dir = tmp_path / "fake_bin"
    bin_dir.mkdir()
    seen_manifest = tmp_path / "seen_manifest.json"
    (bin_dir / "vaxrank").write_text(
        "#!/usr/bin/env python3\n"
        "import json, pathlib, sys\n"
        "argv = sys.argv[1:]\n"
        "mp = argv[argv.index('--input-manifest') + 1]\n"
        f"pathlib.Path({str(seen_manifest)!r}).write_text(pathlib.Path(mp).read_text(encoding='utf-8'), encoding='utf-8')\n",
        encoding="utf-8",
    )
    (bin_dir / "vaxrank").chmod(0o755)
    monkeypatch.setenv("PATH", str(bin_dir) + os.pathsep + os.environ.get("PATH", ""))

    assert cli_main([
        "--no-color", "run",
        "--sample", "PT_JOINT",
        "--vcf", "a.vcf",
        "--rna-bam", "rna.bam",
        "--fusions", str(fusion_file),
        "--mhc-alleles", "HLA-A*02:01",
        "--output", str(joint_out),
    ]) == 0
    assert manifest_path.is_file()
    written = json.loads(seen_manifest.read_text(encoding="utf-8"))
    assert written == build_vaxrank_input_manifest(
        OpenVaxRequest(
            sample="PT_JOINT",
            vcfs=("a.vcf",),
            rna_bam="rna.bam",
            fusions=(str(fusion_file),),
            mhc_alleles=("HLA-A*02:01",),
        )
    )
    assert written["inputs"] == [{"format": "fusions", "path": str(fusion_file.resolve())}]
    assert written["direct"] == {}


def test_direct_rna_cancer_type_and_dna_only_modes(tmp_path):
    # 1. RNA BAM + cancer_type (no gene_expression): preserve RNA-backed analysis, omit --cancer-type with warning.
    dec_rna_ct = route_request(
        OpenVaxRequest(
            sample="PT_RNA_CT",
            output_dir=str(tmp_path / "rna_ct"),
            vcfs=("a.vcf",),
            rna_bam="rna.bam",
            mhc_alleles=("HLA-A*02:01",),
            cancer_type="SKCM",
        )
    )
    assert dec_rna_ct.missing_for_direct == ()
    assert "--bam" in dec_rna_ct.commands[0]
    assert "--cancer-type" not in dec_rna_ct.commands[0]
    assert any("sample metadata only" in w and "SKCM" in w for w in dec_rna_ct.warnings)

    # 2. RNA BAM + gene_expression + cancer_type: keep all three with --reference-fallback always.
    dec_rna_expr_ct = route_request(
        OpenVaxRequest(
            sample="PT_RNA_EXPR",
            output_dir=str(tmp_path / "rna_expr"),
            vcfs=("a.vcf",),
            rna_bam="rna.bam",
            gene_expression="expr.tsv",
            mhc_alleles=("HLA-A*02:01",),
            cancer_type="SKCM",
        )
    )
    assert dec_rna_expr_ct.missing_for_direct == ()
    assert "--bam" in dec_rna_expr_ct.commands[0]
    assert "--gene-expression" in dec_rna_expr_ct.commands[0]
    assert "--cancer-type" in dec_rna_expr_ct.commands[0]
    assert "--reference-fallback" in dec_rna_expr_ct.commands[0]
    assert dec_rna_expr_ct.warnings == ()

    # 3. DNA-only via --reference-fallback always (no BAM, no gene_expression): ready and explicit.
    dec_dna_fb = route_request(
        OpenVaxRequest(
            sample="PT_DNA_FB",
            output_dir=str(tmp_path / "dna_fb"),
            vcfs=("a.vcf",),
            mhc_alleles=("HLA-A*02:01",),
            reference_fallback="always",
        )
    )
    assert dec_dna_fb.missing_for_direct == ()
    cmd_fb = dec_dna_fb.commands[0]
    assert "--bam" not in cmd_fb
    assert cmd_fb[cmd_fb.index("--reference-fallback") + 1] == "always"
    assert "DNA-only" in dec_dna_fb.reason
    assert any("DNA-only" in s.name for s in dec_dna_fb.steps)

    # 4. DNA-only via --cancer-type SKCM (no BAM, no gene_expression): ready and explicit cohort proxy.
    dec_dna_ct = route_request(
        OpenVaxRequest(
            sample="PT_DNA_CT",
            output_dir=str(tmp_path / "dna_ct"),
            vcfs=("a.vcf",),
            mhc_alleles=("HLA-A*02:01",),
            cancer_type="SKCM",
        )
    )
    assert dec_dna_ct.missing_for_direct == ()
    cmd_ct = dec_dna_ct.commands[0]
    assert "--bam" not in cmd_ct
    assert cmd_ct[cmd_ct.index("--cancer-type") + 1] == "SKCM"
    assert cmd_ct[cmd_ct.index("--reference-fallback") + 1] == "always"
    assert "DNA-only" in dec_dna_ct.reason
    assert "cohort proxy" in dec_dna_ct.reason

    # 5. VCF + alleles alone without RNA or explicit DNA-only opt-in still requires RNA evidence.
    dec_missing = route_request(
        OpenVaxRequest(
            sample="PT_MISS",
            output_dir=str(tmp_path / "miss"),
            vcfs=("a.vcf",),
            mhc_alleles=("HLA-A*02:01",),
        )
    )
    assert any("tumor RNA evidence" in m for m in dec_missing.missing_for_direct)
    with pytest.raises(ValueError, match="missing required inputs"):
        execute_route(dec_missing, dry_run=False)

    # 6. Contradictory direct fallback/expression combinations fail fast.
    with pytest.raises(ValueError, match="conflicts with --reference-fallback never"):
        route_request(
            OpenVaxRequest(
                vcfs=("a.vcf",),
                rna_bam="rna.bam",
                gene_expression="expr.tsv",
                mhc_alleles=("HLA-A*02:01",),
                reference_fallback="never",
            )
        )
    with pytest.raises(ValueError, match="conflicts with --reference-fallback never"):
        route_request(
            OpenVaxRequest(
                vcfs=("a.vcf",),
                mhc_alleles=("HLA-A*02:01",),
                cancer_type="SKCM",
                reference_fallback="never",
            )
        )
    with pytest.raises(ValueError, match="--reference-fallback rna_alt requires --rna-bam"):
        route_request(
            OpenVaxRequest(
                vcfs=("a.vcf",),
                mhc_alleles=("HLA-A*02:01",),
                reference_fallback="rna_alt",
            )
        )

    # 7. Fusion-only with --cancer-type omits --cancer-type with metadata warning.
    dec_fus_ct = route_request(
        OpenVaxRequest(
            output_dir=str(tmp_path / "fus_ct"),
            fusions=("f.tsv",),
            mhc_alleles=("HLA-A*02:01",),
            cancer_type="SKCM",
        )
    )
    assert "--cancer-type" not in dec_fus_ct.commands[0]
    assert any("sample metadata only" in w for w in dec_fus_ct.warnings)


def test_direct_fusion_format_diagnostics_for_pbfusion_and_star_fusion(tmp_path):
    import gzip

    arriba_file = tmp_path / "arriba.fusions.tsv"
    arriba_file.write_text(ARRIBA_FUSION_TSV, encoding="utf-8")
    arriba_gz = tmp_path / "arriba.fusions.tsv.gz"
    with gzip.open(arriba_gz, "wt", encoding="utf-8") as fh:
        fh.write(ARRIBA_FUSION_TSV)

    star_coding = tmp_path / "star-fusion.coding_effect.tsv"
    star_coding.write_text(STAR_FUSION_CODING_TSV, encoding="utf-8")
    star_plain = tmp_path / "star-fusion.predictions.tsv"
    star_plain.write_text(STAR_FUSION_UNTRANSLATED_TSV, encoding="utf-8")
    pbfusion_file = tmp_path / "kinnex.pbfusion.bedpe"
    pbfusion_file.write_text(PBFUSION_BREAKPOINT_TSV, encoding="utf-8")
    generic_file = tmp_path / "generic_fusions.tsv"
    generic_file.write_text("fusion_name\tprotein_sequence\nBCR--ABL1\tAEMLGDLSV|KALLQALQR\n", encoding="utf-8")
    isovar_json = tmp_path / "isovar_fusions.json"
    isovar_json.write_text(json.dumps({"schema": "isovar.candidates.v1", "candidates": []}), encoding="utf-8")

    # Accepted translated / Isovar formats pass validation cleanly.
    assert validate_direct_fusion_file(arriba_file) == "arriba"
    assert validate_direct_fusion_file(arriba_gz) == "arriba"
    assert validate_direct_fusion_file(star_coding) == "star_fusion"
    assert validate_direct_fusion_file(generic_file) == "generic"
    assert validate_direct_fusion_file(isovar_json) == "isovar"

    # Raw 6-column pbfusion breakpoint table is rejected with actionable guidance.
    with pytest.raises(ValueError, match="pbfusion.*translated|translated.*pbfusion"):
        route_request(
            OpenVaxRequest(
                output_dir=str(tmp_path / "out_pb"),
                fusions=(str(pbfusion_file),),
                mhc_alleles=("HLA-A*02:01",),
            )
        )

    # Plain untranslated STAR-Fusion predictions table is rejected before returning 0 antigens.
    with pytest.raises(ValueError, match="FUSION_TRANSL.*--examine_coding_effect|--examine_coding_effect.*FUSION_TRANSL"):
        route_request(
            OpenVaxRequest(
                output_dir=str(tmp_path / "out_star"),
                fusions=(str(star_plain),),
                mhc_alleles=("HLA-A*02:01",),
            )
        )

    # CLI help text documents translated fusion / Isovar requirements rather than raw pbfusion.
    help_text = build_parser().format_help()
    run_sub = next(
        a.choices["run"] for a in build_parser()._actions if hasattr(a, "choices") and isinstance(a.choices, dict) and "run" in a.choices
    )
    run_help = run_sub.format_help()
    assert "FUSION_TRANSL" in run_help
    assert "Isovar fusion JSON" in run_help
    assert "(Arriba / STAR-Fusion / pbfusion)" not in run_help
    assert "openvax" in help_text


def test_live_magnetar_cli_parser_accepts_hybrid_and_raw_commands():
    magnetar_cli = pytest.importorskip("magnetar.cli")
    magnetar_assemble = pytest.importorskip("magnetar.assemble")
    parser = magnetar_cli.build_parser()

    for base_kwargs in (
        {"vcfs": ("s.vcf",), "rna_fastq_1": "reads.fq"},
        {"tumor_dna_fastq_1": "t_R1.fq.gz", "rna_fastq_1": "r_R1.fq.gz"},
    ):
        dec = route_request(
            OpenVaxRequest(
                **base_kwargs,
                mhc_loh_alleles=("HLA-A*02:01",),
                clonality_inputs=("c1.tsv", "c2.tsv"),
                num_workers=8,
                duplicate_candidates="best",
                reference_fallback="never",
                mhc_predictor="other",
                vaxrank_extra_args=("--min-rna-alt-reads", "2"),
            )
        )
        ns = parser.parse_args(list(dec.commands[0][1:]))
        assert ns.fail_fast is True
        assert ns.run_vaxrank is True
        assert ns.existing_clonality_input == "c1.tsv"
        expected_forwarded = [
            "--mhc-predictor", "other",
            "--reference-fallback", "never",
            "--mhc-loh-alleles", "HLA-A*02:01",
            "--clonality-input", "c2.tsv",
            "--num-workers", "8",
            "--duplicate-candidates", "best",
            "--min-rna-alt-reads", "2",
        ]
        assert ns.vaxrank_arg == expected_forwarded

        # Verify the final Vaxrank command assembled by Magnetar preserves all forwarded tokens in order.
        assembled = magnetar_assemble.AssembledVaxrankInputs(
            output_dir="/tmp/out",
            sample="patient",
            recommended_vaxrank_flags=("--vcf", "s.vcf", "--bam", "rna.bam", "--clonality-input", "c1.tsv"),
        )
        final_vx = list(
            magnetar_assemble.build_vaxrank_command(
                assembled,
                vaxrank_bin="vaxrank",
                extra_args=ns.vaxrank_arg,
            )
        )
        assert final_vx[-len(expected_forwarded) :] == expected_forwarded

    # Also verify Path 4 (`magnetar workflow build`) parses cleanly through Magnetar's real CLI parser.
    dec_mm = route_request(
        OpenVaxRequest(
            sample="PT_MM",
            manifest="patient.yaml",
            submit_workflow=True,
            backend="gcp",
            use_gpu=True,
            force_gpu=("star_*",),
            force_cpu=("align_ont_*",),
            hifiasm_minisv=True,
            personal_normal_refine=True,
            pangenome_gfa="hprc.gfa.gz",
            reconcile_vcfs=True,
            output_dir="/tmp/pt_mm",
        )
    )
    ns_mm = parser.parse_args(list(dec_mm.commands[0][1:]))
    assert ns_mm.command == "workflow"
    assert ns_mm.workflow_command == "build"
    assert ns_mm.manifest == "patient.yaml"
    assert ns_mm.submit is True
    assert ns_mm.run_vaxrank is True
    assert ns_mm.force_gpu == ["star_*"]
    assert ns_mm.force_cpu == ["align_ont_*"]
    assert ns_mm.personal_normal_refine is True
    assert ns_mm.pangenome_gfa == "hprc.gfa.gz"


def test_live_vaxrank_validator_accepts_direct_manifest_and_rna_modes(tmp_path):
    from pathlib import Path

    vaxrank_parser = pytest.importorskip("vaxrank.cli.arg_parser")
    vaxrank_scope = pytest.importorskip("vaxrank.input_scope")
    vaxrank_ext = pytest.importorskip("vaxrank.external_rescoring")
    vaxrank_fusion = pytest.importorskip("vaxrank.fusion_input")
    topiary_fusion = pytest.importorskip("topiary.io_fusion")

    fusion_file = tmp_path / "arriba.fusions.tsv"
    fusion_file.write_text(ARRIBA_FUSION_TSV, encoding="utf-8")
    fusion_file_2 = tmp_path / "star_fusion.coding_effect.tsv"
    fusion_file_2.write_text(STAR_FUSION_CODING_TSV, encoding="utf-8")
    star_plain = tmp_path / "star_fusion.plain.tsv"
    star_plain.write_text(STAR_FUSION_UNTRANSLATED_TSV, encoding="utf-8")
    pbfusion_file = tmp_path / "kinnex.pbfusion.tsv"
    pbfusion_file.write_text(PBFUSION_BREAKPOINT_TSV, encoding="utf-8")

    # Validate direct-route fusion fixtures through real Topiary/Vaxrank readers (#50).
    assert topiary_fusion.detect_fusion_format(fusion_file) == "arriba"
    assert len(vaxrank_fusion.antigens_from_fusions(fusion_file).antigens) == 1
    assert topiary_fusion.detect_fusion_format(fusion_file_2) == "star_fusion"
    assert len(vaxrank_fusion.antigens_from_fusions(fusion_file_2).antigens) == 1
    # Older readers return no rows. Current readers reject the missing column.
    try:
        untranslated = vaxrank_fusion.antigens_from_fusions(star_plain)
    except ValueError as exc:
        assert "FUSION_TRANSL" in str(exc)
    else:
        assert not untranslated.antigens
    with pytest.raises(ValueError, match=r"Unrecognized fusion (?:file )?headers"):
        topiary_fusion.detect_fusion_format(pbfusion_file)
    with pytest.raises(ValueError, match="FUSION_TRANSL"):
        route_request(OpenVaxRequest(fusions=(str(star_plain),), mhc_alleles=("HLA-A*02:01",)))
    with pytest.raises(ValueError, match="pbfusion"):
        route_request(OpenVaxRequest(fusions=(str(pbfusion_file),), mhc_alleles=("HLA-A*02:01",)))

    cases = [
        # VCF-only + RNA BAM + cancer_type (retained as metadata only)
        OpenVaxRequest(
            sample="PT_VCF",
            output_dir=str(tmp_path / "out_vcf"),
            vcfs=("a.vcf",),
            rna_bam="rna.bam",
            mhc_alleles=("HLA-A*02:01",),
            cancer_type="SKCM",
        ),
        # Fusion-only (with metadata-only cancer_type)
        OpenVaxRequest(
            sample="PT_FUS",
            output_dir=str(tmp_path / "out_fus"),
            fusions=(str(fusion_file),),
            mhc_alleles=("HLA-A*02:01",),
            cancer_type="SKCM",
        ),
        # Multi-fusion via generated --input-manifest
        OpenVaxRequest(
            sample="PT_MULTIFUS",
            output_dir=str(tmp_path / "out_multifus"),
            fusions=(str(fusion_file), str(fusion_file_2)),
            mhc_alleles=("HLA-A*02:01",),
        ),
        # Joint VCF + BAM + fusion via generated --input-manifest
        OpenVaxRequest(
            sample="PT_JOINT",
            output_dir=str(tmp_path / "out_joint"),
            vcfs=("a.vcf",),
            rna_bam="rna.bam",
            fusions=(str(fusion_file),),
            mhc_alleles=("HLA-A*02:01",),
        ),
        # VCF + RNA BAM + gene_expression + cancer_type
        OpenVaxRequest(
            sample="PT_RNA_EXPR_CT",
            output_dir=str(tmp_path / "out_rna_expr_ct"),
            vcfs=("a.vcf",),
            rna_bam="rna.bam",
            gene_expression="expr.tsv",
            mhc_alleles=("HLA-A*02:01",),
            cancer_type="SKCM",
        ),
        # DNA-only via --gene-expression
        OpenVaxRequest(
            sample="PT_DNA_EXPR",
            output_dir=str(tmp_path / "out_dna_expr"),
            vcfs=("a.vcf",),
            gene_expression="expr.tsv",
            mhc_alleles=("HLA-A*02:01",),
        ),
        # DNA-only via --reference-fallback always
        OpenVaxRequest(
            sample="PT_DNA_FB",
            output_dir=str(tmp_path / "out_dna_fb"),
            vcfs=("a.vcf",),
            mhc_alleles=("HLA-A*02:01",),
            reference_fallback="always",
        ),
        # DNA-only via --cancer-type SKCM cohort proxy
        OpenVaxRequest(
            sample="PT_DNA_CT",
            output_dir=str(tmp_path / "out_dna_ct"),
            vcfs=("a.vcf",),
            mhc_alleles=("HLA-A*02:01",),
            cancer_type="SKCM",
        ),
    ]
    for req in cases:
        dec = route_request(req)
        assert dec.missing_for_direct == ()
        for fpath, content in dec.generated_files:
            p = Path(fpath)
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_text(content, encoding="utf-8")
        args = vaxrank_parser.parse_vaxrank_args(list(dec.commands[0][1:]))
        vaxrank_parser.check_args(args)
        if req.sample == "PT_VCF":
            assert args.vcf == ["a.vcf"]
            assert args.bam == "rna.bam"
            assert args.cancer_type is None
        elif req.sample == "PT_FUS":
            assert [fmt for fmt, _, _ in vaxrank_ext.external_input_specs(args)] == ["fusions"]
            assert args.cancer_type is None
        elif req.sample == "PT_MULTIFUS":
            specs = vaxrank_ext.external_input_specs(args)
            assert [fmt for fmt, _, _ in specs] == ["fusions", "fusions"]
            assert [path for _, path, _ in specs] == [str(fusion_file.resolve()), str(fusion_file_2.resolve())]
        elif req.sample == "PT_JOINT":
            specs, direct_decl = vaxrank_scope.read_input_manifest(args.input_manifest, include_direct=True)
            assert [fmt for fmt, _, _ in specs] == ["fusions"]
            assert specs[0][1] == str(fusion_file.resolve())
            assert direct_decl["patient_id"] == "PT_JOINT"
            assert direct_decl["reference_assembly"] == "GRCh38"
            assert direct_decl["mhc_alleles"] == ["HLA-A*02:01"]
            assert [fmt for fmt, _, _ in vaxrank_ext.external_input_specs(args)] == ["fusions"]
            assert args.vcf == ["a.vcf"]
            assert args.bam == "rna.bam"
            # Verify both candidate sources validate together under Vaxrank's shared scope rules.
            direct_scope = vaxrank_scope.scope_from_mapping(direct_decl, "direct")
            fusion_scope = vaxrank_scope.scope_from_mapping(specs[0][2], specs[0][1])
            shared = vaxrank_scope.validate_input_scopes(
                (
                    vaxrank_scope.InputProvenance("direct", "vcf", "a.vcf", "0" * 64, direct_scope),
                    vaxrank_scope.InputProvenance("fusion", "fusions", specs[0][1], "1" * 64, fusion_scope),
                ),
                prediction_alleles=("HLA-A*02:01",),
            )
            assert shared.patient_id == "PT_JOINT"
            assert shared.reference_assembly == "GRCh38"
            assert shared.mhc_alleles == ("HLA-A*02:01",)
        elif req.sample == "PT_RNA_EXPR_CT":
            assert args.bam == "rna.bam"
            assert args.gene_expression == "expr.tsv"
            assert args.cancer_type == "SKCM"
            assert args.reference_fallback == "always"
        elif req.sample == "PT_DNA_FB":
            assert args.bam is None
            assert args.reference_fallback == "always"
        elif req.sample == "PT_DNA_CT":
            assert args.bam is None
            assert args.cancer_type == "SKCM"
            assert args.reference_fallback == "always"


def test_status_live_console_and_schedule_report_and_sample_report_delegators(monkeypatch, capsys):
    calls: list[list[str]] = []
    monkeypatch.setattr("shutil.which", lambda exe: exe)

    def _run(cmd, **kwargs):
        calls.append(cmd)
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(subprocess, "run", _run)
    assert cli_main([
        "status", "run_dir", "--serve", "--host", "0.0.0.0", "--port", "9000",
        "--publish-uri", "gs://b/console", "--stage", "rank_unified",
    ]) == 0
    assert cli_main(["schedule", "patient.yaml", "--target-minutes", "60", "--json"]) == 0
    assert cli_main(["report", "run_dir", "--format", "md"]) == 0
    assert cli_main(["--no-color", "sample-report", "--patient", "COLO829", "-o", "out_dir"]) == 0
    assert cli_main(["ngs", "--version"]) == 0
    assert calls == [
        [
            "magnetar", "status", "run_dir", "--serve",
            "--host", "0.0.0.0", "--port", "9000",
            "--publish-uri", "gs://b/console", "--stage", "rank_unified",
        ],
        ["magnetar", "schedule", "patient.yaml", "--target-minutes", "60", "--json"],
        ["magnetar", "report", "run_dir", "--format", "md"],
        ["magnetar", "sample-report", "--patient", "COLO829", "-o", "out_dir"],
        ["magnetar", "--version"],
    ]

    # Verify updated check & guide surface modern ecosystem components and commands.
    assert cli_main(["--no-color", "check", "--json"]) == 0
    tools = {t["name"] for t in json.loads(capsys.readouterr().out)["tools"]}
    assert {"topiary", "pirlygenes", "parakeet", "vaxrank", "magnetar"} <= tools
    guide_plain = render_welcome_guide(color=False)
    for subcmd in ("openvax status", "openvax estimate", "openvax schedule", "openvax report", "openvax sample-report"):
        assert subcmd in guide_plain


def test_render_route_plan_uses_runplz_badge_for_submitted_manifest_workflow():
    dec = route_request(
        OpenVaxRequest(
            sample="PT_SUBMIT",
            manifest="patient.yaml",
            submit_workflow=True,
            backend="gcp",
            output_dir="/tmp/pt_submit",
        )
    )
    rendered = render_route_plan(dec, color=False)
    submit_line = next(line for line in rendered.splitlines() if "Submit the generated workflow" in line)
    assert "[RUNPLZ]" in submit_line
    assert "[VAXRANK]" not in submit_line
    assert any("[MAGNETAR]" in line and "Compile multi-modality DAG" in line for line in rendered.splitlines())
    assert any("[VAXRANK]" in line and "Vaxrank ranking" in line for line in rendered.splitlines())


def test_direct_route_rejects_nonlocal_backend_and_magnetar_run_validates_purity_and_fusions(tmp_path):
    # Path 1 rejects non-local --backend unless --skip-ngs is explicit.
    with pytest.raises(ValueError, match="--backend"):
        route_request(
            OpenVaxRequest(
                vcfs=("somatic.vcf.gz",),
                rna_bam="tumor.rna.bam",
                mhc_alleles=("HLA-A*02:01",),
                backend="slurm",
            )
        )
    dec_local = route_request(
        OpenVaxRequest(
            vcfs=("somatic.vcf.gz",),
            rna_bam="tumor.rna.bam",
            mhc_alleles=("HLA-A*02:01",),
            backend="local",
        )
    )
    assert dec_local.path_id == PATH_DIRECT

    # Paths 2 & 3 reject combining --purity-evidence with --tumor-purity.
    for base_kwargs in (
        {"vcfs": ("somatic.vcf.gz",), "tumor_dna_bam": "tumor.bam"},
        {"tumor_dna_fastq_1": "t_R1.fq.gz", "rna_fastq_1": "r_R1.fq.gz"},
    ):
        with pytest.raises(ValueError, match="--purity-evidence and --tumor-purity"):
            route_request(
                OpenVaxRequest(
                    **base_kwargs,
                    purity_evidence="purity.json",
                    tumor_purity=0.55,
                )
            )

    # Paths 2 & 3 preflight-validate existing local --fusions files.
    arriba_file = tmp_path / "arriba.fusions.tsv"
    arriba_file.write_text(ARRIBA_FUSION_TSV, encoding="utf-8")
    pbfusion_file = tmp_path / "kinnex.pbfusion.bedpe"
    pbfusion_file.write_text(PBFUSION_BREAKPOINT_TSV, encoding="utf-8")
    star_plain = tmp_path / "star-fusion.predictions.tsv"
    star_plain.write_text(STAR_FUSION_UNTRANSLATED_TSV, encoding="utf-8")

    for base_kwargs in (
        {"vcfs": ("somatic.vcf.gz",), "tumor_dna_bam": "tumor.bam"},
        {"tumor_dna_fastq_1": "t_R1.fq.gz", "rna_fastq_1": "r_R1.fq.gz"},
    ):
        dec_ok = route_request(OpenVaxRequest(**base_kwargs, fusions=(str(arriba_file),)))
        assert str(arriba_file) in dec_ok.commands[0]
        with pytest.raises(ValueError, match="pbfusion"):
            route_request(OpenVaxRequest(**base_kwargs, fusions=(str(pbfusion_file),)))
        with pytest.raises(ValueError, match="FUSION_TRANSL"):
            route_request(OpenVaxRequest(**base_kwargs, fusions=(str(star_plain),)))


def test_validate_direct_fusion_file_handles_long_comments_and_strict_isovar_json(tmp_path):
    import gzip

    long_comments = "".join(f"##meta_header_{i:03d}={'x' * 80}\n" for i in range(80))
    assert len(long_comments) > 6000
    long_arriba = tmp_path / "long_header.arriba.tsv"
    long_arriba.write_text(long_comments + ARRIBA_FUSION_TSV, encoding="utf-8")
    long_arriba_gz = tmp_path / "long_header.arriba.tsv.gz"
    with gzip.open(long_arriba_gz, "wt", encoding="utf-8") as fh:
        fh.write(long_comments + ARRIBA_FUSION_TSV)

    assert validate_direct_fusion_file(long_arriba) == "arriba"
    assert validate_direct_fusion_file(long_arriba_gz) == "arriba"

    # Valid Isovar JSON formats: per-family schema, RNACandidateSet, and list of Isovar records.
    for idx, payload in enumerate((
        {"schema": "isovar.fusion_rna.v3", "fusions": []},
        {"sample_id": "PT1", "source": "isovar", "candidates": [], "evidence_sets": {}},
        [{"schema": "isovar.fusion_rna.v3", "fusions": []}],
    )):
        p = tmp_path / f"valid_isovar_{idx}.json"
        p.write_text(json.dumps(payload), encoding="utf-8")
        assert validate_direct_fusion_file(p) == "isovar"

    # Non-Isovar JSON payloads are rejected instead of being misclassified as Isovar fusion JSON.
    for idx, payload in enumerate((
        {"patient": "PT1"},
        {"schema": "vaxrank.input_manifest.v1", "inputs": []},
        [],
        [{"foo": "bar"}],
    )):
        p = tmp_path / f"invalid_isovar_{idx}.json"
        p.write_text(json.dumps(payload), encoding="utf-8")
        with pytest.raises(ValueError, match="Isovar fusion JSON"):
            validate_direct_fusion_file(p)


def test_report_help_and_migration_without_magnetar(monkeypatch, capsys):
    monkeypatch.setattr("shutil.which", lambda _: None)
    for command in (["--help"], ["sample-report", "--help"]):
        with pytest.raises(SystemExit) as exc:
            cli_main(command)
        assert exc.value.code == 0
        text = capsys.readouterr().out
        assert "sample-report" in text and "YAML" in text and "dossier" not in text
    with pytest.raises(SystemExit) as exc:
        cli_main(["--no-color", "dossier", "--help"])
    assert exc.value.code == 2
    assert "openvax sample-report" in capsys.readouterr().err


def test_sample_report_matches_magnetar_parser(monkeypatch):
    magnetar = pytest.importorskip("magnetar.cli")
    parser = magnetar.build_parser()
    monkeypatch.setattr("shutil.which", lambda _: "magnetar")

    def validate(argv, **kwargs):
        args = parser.parse_args(argv[1:])
        assert args.command == "sample-report"
        assert args.patient == "ID" and args.output_dir == "example" and args.output_json
        return subprocess.CompletedProcess(argv, 0)

    monkeypatch.setattr(subprocess, "run", validate)
    assert cli_main(["sample-report", "--patient", "ID", "--output-dir", "example", "--json"]) == 0


@pytest.mark.parametrize("flags, route", [
    (["--vcf", "somatic.vcf", "--rna-bam", "tumor.bam", "--mhc-alleles", "HLA-A*02:01"], PATH_DIRECT),
    (["--vcf", "somatic.vcf", "--rna-fastq-1", "reads.fq"], PATH_HYBRID),
    (["--intake", "delivery.pdf"], PATH_RAW_NGS),
    (["--manifest", "patient.yaml"], PATH_MULTIMODAL),
    (["--manifest", "patient.yaml", "--submit-workflow"], PATH_MULTIMODAL),
])
def test_previews_agree_and_never_execute(flags, route, capsys, monkeypatch, tmp_path):
    monkeypatch.setattr("openvax.cli.execute_route", lambda *a, **kw: pytest.fail("unexpected execution"))
    monkeypatch.chdir(tmp_path)
    plans = []
    for command in (["explain"], ["run", "--dry-run"]):
        assert cli_main([*command, *flags, "--json"]) == 0
        plans.append(json.loads(capsys.readouterr().out))
    assert plans[0] == plans[1]
    assert plans[0]["path_id"] == route
    assert not list(tmp_path.iterdir())
    if route == PATH_MULTIMODAL:
        assert ("--submit" in plans[0]["commands"][0]) == ("--submit-workflow" in flags)
