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
from pathlib import Path

import pytest

from openvax import (
    OPENVAX_PATHS,
    PATH_DIRECT,
    PATH_HYBRID,
    PATH_MULTIMODAL,
    PATH_RAW_NGS,
    OpenVaxRequest,
    check_environment,
    execute_route,
    render_check_report,
    render_route_plan,
    render_welcome_guide,
    route_request,
    should_use_color,
    strip_ansi,
)
from openvax.cli import main as cli_main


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
            backend="modal",
            use_gpu=True,
            hifiasm_minisv=True,
            reconcile_vcfs=True,
            output_dir="/tmp/pt_7mod",
        )
    )
    assert dec.path_id == PATH_MULTIMODAL
    assert len(dec.commands) == 2
    assert dec.commands[0][:3] == ("magnetar", "workflow", "build")
    assert "--hifiasm-minisv" in dec.commands[0]
    assert dec.commands[1][:2] == ("magnetar", "finalize")
    assert "--manifest" in dec.commands[1]
    assert "--run-vaxrank" in dec.commands[1]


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


@pytest.mark.parametrize("state", ["completed", "planned", "failed", "simulated", "mismatched", "escaped", "old",
                                   "submit", "submission-failed", "incomplete"])
def test_named_handoff(tmp_path, monkeypatch, capsys, state):
    calls = []
    root = tmp_path / "experiment root"
    name = "2026-12-18-16h16m46s-demo-PT1-aabbcc0011"
    destination = (tmp_path if state == "escaped" else root) / name
    destination.mkdir(parents=True)
    plan = destination / "workflow_spec.json"
    driver = destination / "workflow.py"
    plan.touch()
    driver.touch()
    monkeypatch.setattr("shutil.which", lambda exe: exe)
    submit = state in ("submit", "submission-failed", "incomplete")

    def call(cmd, **kwargs):
        calls.append(cmd)
        if cmd[0] == "runplz":
            assert cmd == ["runplz", "local", str(driver), "--outputs-dir", str(destination / "jobs")]
            return subprocess.CompletedProcess(cmd, 1 if state == "submission-failed" else 0)
        if cmd[1] == "workflow":
            if state == "old":
                return subprocess.CompletedProcess(cmd, 2, "")
            data = {"run_id": name, "workflow_spec_path": str(plan), "runplz_script_path": str(driver),
                    "workflow": {"output_uri": str(destination), "runtime": {"backend": "local"},
                                 "metadata": {"run_id": name}}}
        elif cmd[1] == "status":
            assert Path(cmd[2]) == destination
            current = state
            if submit:
                current = "completed" if state == "submit" and any(c[0] == "runplz" for c in calls) else "planned"
            data = {"state": current, "run_id": "wrong" if state == "mismatched" else name}
        else:
            assert cmd[1] == "finalize" and Path(cmd[2]) == destination
            data = {}
        return subprocess.CompletedProcess(cmd, 0, json.dumps(data))

    monkeypatch.setattr(subprocess, "run", call)
    flags = ["--submit-workflow"] if submit else []
    rc = cli_main(["run", "--manifest", "case.yaml", "--run-name", "demo", "-o", str(root), *flags])
    completed = state in ("completed", "submit")
    assert rc == (0 if completed else 2)
    assert any(c[1] == "finalize" for c in calls) == completed
    assert sum(c[0] == "runplz" for c in calls) == int(submit)
    if state == "old":
        assert "--run-name" in capsys.readouterr().err and len(calls) == 1
    if state == "escaped":
        assert len(calls) == 1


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
