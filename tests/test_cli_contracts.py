"""Check stream ownership and shell behavior at the process boundary."""

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from openvax.style import should_use_color


def invoke(args, **env):
    return subprocess.run(
        [sys.executable, "-m", "openvax.cli", *args],
        capture_output=True,
        text=True,
        env={**os.environ, **env},
        check=False,
    )


@pytest.mark.parametrize(
    "inputs",
    [
        ["--vcf", "demo.vcf", "--rna-bam", "demo.bam", "--mhc-alleles", "HLA-A*02:01"],
        ["--tumor-dna-fastq-1", "demo.fastq"],
    ],
)
def test_json_owns_stdout_even_with_noisy_children(tmp_path, inputs):
    for name in ("magnetar", "vaxrank"):
        tool = tmp_path / name
        tool.write_text('#!/bin/sh\necho progress\necho diagnostic >&2\nexit "$STATUS"\n')
        tool.chmod(0o755)
    flags = [*inputs, "-o", str(tmp_path / "out")]
    preview = invoke(["run", *flags, "--dry-run", "--json"], PATH=str(tmp_path))
    assert preview.returncode == 0 and not preview.stderr
    expected = json.loads(preview.stdout)
    for status in ("0", "7"):
        result = invoke(["run", *flags, "--json"], PATH=str(tmp_path), STATUS=status)
        assert (result.returncode == 0) == (status == "0")
        assert json.loads(result.stdout) == expected
        assert "progress" in result.stderr and "diagnostic" in result.stderr
    human = invoke(["run", *flags], PATH=str(tmp_path), STATUS="0")
    assert human.returncode == 0
    assert "progress" in human.stdout and "diagnostic" in human.stderr


def test_manifest_delegates_json_to_magnetar(tmp_path):
    tool = tmp_path / "magnetar"
    tool.write_text("""#!/bin/sh
[ "$1" = workflow ] && [ "$2" = build ] || exit 1
for flag do
  if [ "$flag" = --json ]; then echo '{"from":"magnetar"}'; exit 0; fi
done
exit 1
""")
    tool.chmod(0o755)
    result = invoke(["run", "--manifest", "plan.yaml", "--json"], PATH=str(tmp_path))
    assert result.returncode == 0 and not result.stderr
    assert json.loads(result.stdout) == {"from": "magnetar"}


@pytest.mark.parametrize(
    ("line", "candidate"),
    [
        ("openvax ex", "explain"),
        ("openvax status --wa", "--watch"),
    ],
)
def test_completion_precedes_dispatch(tmp_path, line, candidate):
    pytest.importorskip("argcomplete")
    choices = tmp_path / "choices"
    result = invoke(
        [],
        _ARGCOMPLETE="1",
        COMP_LINE=line,
        COMP_POINT=str(len(line)),
        _ARGCOMPLETE_IFS="\n",
        _ARGCOMPLETE_STDOUT_FILENAME=str(choices),
    )
    assert result.returncode == 0
    assert not result.stdout and not result.stderr
    assert candidate in choices.read_text().split()


def test_completion_without_argcomplete_never_dispatches():
    result = subprocess.run(
        [sys.executable, "-S", "-m", "openvax.cli", "ngs", "--version"],
        check=False,
        env={**os.environ, "_ARGCOMPLETE": "1", "PATH": ""},
        capture_output=True,
    )
    assert result.returncode == 0 and not result.stdout and not result.stderr


def test_status_and_estimate_explain_their_flags():
    for command in ("status", "estimate"):
        result = invoke([command, "--help"])
        assert result.returncode == 0 and "as JSON" in result.stdout
        if command == "status":
            assert "Refresh workflow" in result.stdout and "Write status.html" in result.stdout


def test_automatic_color_respects_terminal_and_empty_no_color(monkeypatch):
    class Terminal:
        def isatty(self):
            return True

    monkeypatch.delenv("FORCE_COLOR", raising=False)
    monkeypatch.delenv("NO_COLOR", raising=False)
    monkeypatch.setenv("TERM", "dumb")
    assert not should_use_color(stream=Terminal())
    assert should_use_color(force=True, stream=Terminal())
    monkeypatch.setenv("TERM", "xterm")
    assert should_use_color(stream=Terminal())
    monkeypatch.setenv("NO_COLOR", "")
    assert not should_use_color(stream=Terminal())
    assert "\x1b" not in invoke(["--color", "guide", "--json"]).stdout


@pytest.mark.parametrize(
    ("missing", "failure", "status"),
    [
        ("ruff", "", 1),
        ("ty", "", 1),
        ("", "ruff", 9),
        ("", "ty", 9),
        ("", "", 0),
    ],
)
def test_lint_requires_both_checkers(tmp_path, missing, failure, status):
    python = tmp_path / "python"
    python.write_text("""#!/bin/sh
[ "$1" = -m ] || exit 10
[ "$2" != "$MISSING" ] || exit 1
[ "$3" = --version ] && exit 0
[ "$2" != ty ] || [ -x "$5" ] || exit 11
echo "$2"
[ "$2" != "$FAILURE" ] || exit 9
exit 0
""")
    python.chmod(0o755)
    result = subprocess.run(
        [Path(__file__).resolve().parents[1] / "lint.sh"],
        env={
            **os.environ,
            "PATH": f"{tmp_path}{os.pathsep}{os.environ['PATH']}",
            "PYTHON": python.name,
            "MISSING": missing,
            "FAILURE": failure,
        },
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == status
    if missing:
        assert missing in result.stderr and ".[dev]" in result.stderr
    elif status == 0:
        assert result.stdout.splitlines() == ["ruff", "ty"]
