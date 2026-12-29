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

"""Friendly, colorful guides, path diagrams, and readiness checks for ``openvax``."""

from __future__ import annotations

import importlib.util
import shlex
import shutil
import sys
from dataclasses import asdict, dataclass
from typing import Any

from .router import (
    OPENVAX_PATHS,
    PATH_DIRECT,
    PATH_HYBRID,
    PATH_MULTIMODAL,
    PATH_RAW_NGS,
    RouteDecision,
)
from .style import Styler, visible_len
from .version import __version__

MAGNETAR_COMMANDS = {
    "schedule": "Plan machines, sharding and CPU/GPU assignments.",
    "report": "Summarize a run's machines, tools, timings and data.",
    "sample-report": "Write a sample summary in HTML and YAML. Use --json to print the file paths.",
    "ngs": "Forward a Magnetar command such as intake, workflow or consensus.",
}

_ECOSYSTEM_COMPONENTS: tuple[tuple[str, str, str, str], ...] = (
    ("vaxrank", "vaxrank", "vaxrank", "Neoantigen & tumor-specific antigen (TSA) vaccine ranking"),
    ("varcode", "varcode", "", "Genomic variant -> mutant protein effect prediction"),
    ("isovar", "isovar", "", "Mutant peptide phasing & RNA read-level confirmation"),
    ("topiary", "topiary", "topiary", "Unified MHC epitope prediction & ranking DSL"),
    ("mhctools", "mhctools", "", "Unified wrapper for MHC Class I & II presentation predictors"),
    ("mhcflurry", "mhcflurry", "mhcflurry-predict", "Fast open-source MHC Class I binding & presentation"),
    ("magnetar", "magnetar", "magnetar", "Optional heavy multi-modal NGS pipeline (Slurm/Modal/GCP/Colab)"),
    ("runplz", "runplz", "runplz", "Remote execution backend for magnetar (Slurm, Modal, GCP, Colab)"),
    ("pirlygenes", "pirlygenes", "", "Holistic bulk RNA tumor lineage, purity & Sleuth QC"),
    ("parakeet", "parakeet", "", "Fast CUDA/OpenMP/Metal kernels for unified CN/LOH/clonality"),
)


@dataclass(frozen=True)
class ToolStatus:
    """Availability status for one OpenVax ecosystem package or CLI."""

    name: str
    installed: bool
    detail: str
    resolved_path: str | None = None

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class EnvironmentCheck:
    """Structured output of ``openvax check``."""

    python_version: str
    tools: tuple[ToolStatus, ...]
    ready_paths: tuple[str, ...]
    hints: tuple[str, ...]

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema": "openvax.environment_check.v1",
            "python_version": self.python_version,
            "tools": [t.to_dict() for t in self.tools],
            "ready_paths": list(self.ready_paths),
            "hints": list(self.hints),
        }


def _has_python_module(mod_name: str) -> str | None:
    try:
        spec = importlib.util.find_spec(mod_name)
    except ModuleNotFoundError:
        return None
    if spec is None:
        return None
    return str(spec.origin) if spec.origin else mod_name


def check_environment() -> EnvironmentCheck:
    """Inspect which OpenVax ecosystem packages are available and which paths are ready."""
    statuses: list[ToolStatus] = []
    avail: dict[str, bool] = {}

    for label, mod_name, cli_name, desc in _ECOSYSTEM_COMPONENTS:
        cli_path = shutil.which(cli_name) if cli_name else None
        mod_path = _has_python_module(mod_name)
        ok = bool(cli_path or mod_path)
        avail[label] = ok
        statuses.append(
            ToolStatus(
                name=label,
                installed=ok,
                detail=desc,
                resolved_path=cli_path or mod_path,
            )
        )

    ready_paths: list[str] = []
    if avail.get("vaxrank"):
        ready_paths.append(PATH_DIRECT)
    if avail.get("magnetar") and avail.get("vaxrank"):
        ready_paths.extend([PATH_HYBRID, PATH_RAW_NGS, PATH_MULTIMODAL])

    hints: list[str] = []
    if not avail.get("vaxrank"):
        hints.append("Install core vaccine ranking (Path 1):  pip install vaxrank mhcflurry")
    elif not avail.get("mhcflurry"):
        hints.append("Install local MHC predictor (recommended):  pip install mhcflurry")
    if not avail.get("magnetar"):
        hints.append(
            "Install heavy NGS prep (Paths 2-4):  pip install git+https://github.com/openvax/magnetar.git"
        )
    if avail.get("magnetar") and not avail.get("runplz"):
        hints.append("For remote Slurm / Modal / GCP / Colab execution:  pip install runplz")

    py_ver = f"{sys.version_info.major}.{sys.version_info.minor}.{sys.version_info.micro}"
    return EnvironmentCheck(
        python_version=py_ver,
        tools=tuple(statuses),
        ready_paths=tuple(ready_paths),
        hints=tuple(hints),
    )


def render_welcome_guide(*, color: bool = True) -> str:
    """Render the colorful, scannable OpenVax guide explaining what it does and all 4 paths."""
    st = Styler(color=color)
    out: list[str] = []

    hero_lines = [
        (
            f"{st.cyan('OpenVax', bold=True)} {st.dim(f'v{__version__}')}  —  "
            f"{st.bold('Open-source Neoantigen & Tumor-Specific Antigen (TSA) Prediction')}"
        ),
        "",
        "Turn tumor sequencing — or already-called VCFs & RNA BAMs — into ranked",
        "personalized cancer vaccine peptide candidates.",
        "",
        (
            f"  {st.magenta('magnetar', bold=True)} {st.dim('(optional heavy NGS)')}  "
            f"{st.dim('──▶')}  {st.blue('varcode + isovar + mhcflurry', bold=True)}  "
            f"{st.dim('──▶')}  {st.green('vaxrank', bold=True)} {st.dim('(ranked TSA peptides)')}"
        ),
        f"  {st.dim('↑ Skip this completely when you already have VCFs + RNA BAM + HLA alleles!')}",
    ]
    out.append(st.card("OPENVAX ECOSYSTEM", hero_lines, tone="cyan"))
    out.append("")
    out.append(st.rule("Choose Your Path (openvax run auto-detects from your inputs!)", tone="cyan"))
    out.append("")

    for p in OPENVAX_PATHS:
        title = f"Path {p.number}: {p.title}"
        body = [
            f"{st.badge(p.badge, p.tone)}  {st.dim(p.typical_time)}",
            f"  {st.bold('Start with:')} {p.starts_with}",
            f"  {st.bold('Runs:')}       {p.runs}",
            f"  {st.bold('Skips:')}      {st.dim(p.skips)}",
            f"  {st.bold('Example:')}    {st.cyan(p.example_cmd)}",
        ]
        out.append(st.card(title, body, tone=p.tone))
        out.append("")

    out.append(st.rule("Friendly Commands", tone="blue"))
    cmds = [
        ("openvax guide", "Show this visual map of OpenVax and all 4 paths"),
        ("openvax check", "See which tools & paths are ready in your environment right now"),
        ("openvax explain ...", "Preview which path & commands your inputs will take (dry run)"),
        ("openvax run ...", "Auto-route: run Vaxrank directly, or run Magnetar NGS -> Vaxrank"),
        ("openvax status ...", "Inspect workflow progress or serve the live web console (--serve)"),
        ("openvax estimate ...", "Simulate workflow wall time and cost from offline site rates"),
        *((f"openvax {name} ...", description) for name, description in MAGNETAR_COMMANDS.items()),
    ]
    for cmd_s, desc in cmds:
        pad = " " * max(1, 22 - len(cmd_s))
        out.append(f"  {st.green(cmd_s, bold=True)}{pad}{desc}")
    out.append("")
    return "\n".join(out)


def render_route_plan(decision: RouteDecision, *, color: bool = True) -> str:
    """Render a clear, color-coded explanation of the chosen OpenVax path & commands."""
    st = Styler(color=color)
    info = decision.path_info
    out: list[str] = []

    header_lines = [
        f"{st.badge(f'PATH {info.number} • {info.badge}', info.tone)}  {st.bold(info.title)}",
        f"{st.bold('Why:')}    {decision.reason}",
        f"{st.bold('Output:')} {st.cyan(decision.output_dir)}",
    ]
    out.append(st.card("OPENVAX ROUTE PLAN", header_lines, tone=info.tone))
    out.append("")
    out.append(st.rule("Pipeline Steps", tone=info.tone))

    for idx, step in enumerate(decision.steps, start=1):
        if step.status == "skip":
            tag = st.badge("SKIPPED", "dim")
            name_s = st.dim(step.name)
            detail_s = st.dim(step.detail)
        elif step.engine == "magnetar":
            tag = st.badge("MAGNETAR", "magenta")
            name_s = st.magenta(step.name, bold=True)
            detail_s = step.detail
        elif step.engine == "runplz":
            tag = st.badge("RUNPLZ", "cyan")
            name_s = st.cyan(step.name, bold=True)
            detail_s = step.detail
        elif step.engine == "vaxrank":
            tag = st.badge("VAXRANK", "green")
            name_s = st.green(step.name, bold=True)
            detail_s = step.detail
        else:
            tag = st.badge(step.engine.upper(), "blue")
            name_s = st.blue(step.name, bold=True)
            detail_s = step.detail
        pad = " " * max(1, 12 - visible_len(tag))
        out.append(f"  {st.dim(f'{idx}.')} {tag}{pad}{name_s}")
        out.append(f"       {detail_s}")

    if decision.generated_files:
        out.append("")
        out.append(st.rule("Generated Files (written on run)", tone="cyan"))
        for fpath, _ in decision.generated_files:
            out.append(f"  {st.cyan('•', bold=True)} {fpath}")

    if decision.missing_for_direct:
        out.append("")
        out.append(st.rule("Needed Before Running Direct Vaxrank", tone="yellow"))
        for item in decision.missing_for_direct:
            out.append(f"  {st.yellow('•', bold=True)} {item}")

    if decision.warnings:
        out.append("")
        for w in decision.warnings:
            out.append(f"  {st.yellow('Warning:', bold=True)} {w}")

    out.append("")
    out.append(st.rule("Exact Command(s)", tone="blue"))
    for cmd in decision.preview_commands:
        out.append(f"  {st.dim('$')} {st.cyan(shlex.join(cmd))}")
    out.append("")
    return "\n".join(out)


def render_check_report(report: EnvironmentCheck, *, color: bool = True) -> str:
    """Render a colorful environment readiness dashboard for ``openvax check``."""
    st = Styler(color=color)
    out: list[str] = []

    ready_set = set(report.ready_paths)
    path_badges = []
    for p in OPENVAX_PATHS:
        if p.path_id in ready_set:
            path_badges.append(st.badge(f"✓ Path {p.number}: {p.title.split(' (')[0]}", "green"))
        else:
            path_badges.append(st.badge(f"○ Path {p.number}: {p.title.split(' (')[0]}", "dim"))

    summary_lines = [
        (
            f"Python {st.bold(report.python_version)}   •   "
            f"{st.green(str(len(report.ready_paths)), bold=True)}/4 paths ready locally"
        ),
        " ".join(path_badges[:2]),
        " ".join(path_badges[2:]),
    ]
    tone = "green" if report.ready_paths else "yellow"
    out.append(st.card("OPENVAX ENVIRONMENT CHECK", summary_lines, tone=tone))
    out.append("")
    out.append(st.rule("Ecosystem Packages", tone="cyan"))

    for t in report.tools:
        badge = st.badge("READY  ", "green") if t.installed else st.badge("MISSING", "dim")
        name_s = st.bold(f"{t.name:<12s}") if t.installed else st.dim(f"{t.name:<12s}")
        out.append(f"  {badge} {name_s} {t.detail}")

    if report.hints:
        out.append("")
        out.append(st.rule("Next Steps to Unlock More Paths", tone="yellow"))
        for h in report.hints:
            out.append(f"  {st.yellow('→', bold=True)} {h}")
    out.append("")
    return "\n".join(out)
