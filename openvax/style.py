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

"""Zero-dependency ANSI terminal styling helpers for the friendly ``openvax`` CLI."""

from __future__ import annotations

import os
import re
import sys
from collections.abc import Sequence

_ANSI_ESCAPE_RE = re.compile(r"\x1b\[[0-9;]*m")

RESET = "\033[0m"
BOLD = "\033[1m"
DIM = "\033[2m"

CYAN = "\033[36m"
BRIGHT_CYAN = "\033[96m"
GREEN = "\033[32m"
BRIGHT_GREEN = "\033[92m"
BLUE = "\033[34m"
BRIGHT_BLUE = "\033[94m"
MAGENTA = "\033[35m"
BRIGHT_MAGENTA = "\033[95m"
YELLOW = "\033[33m"
BRIGHT_YELLOW = "\033[93m"
RED = "\033[31m"
BRIGHT_RED = "\033[91m"
WHITE = "\033[97m"


def should_use_color(*, force: bool | None = None, stream=None) -> bool:
    """Return True when ANSI colors should be emitted (respects ``NO_COLOR`` & TTY)."""
    if force is not None:
        return bool(force)
    if "NO_COLOR" in os.environ:
        return False
    if os.environ.get("FORCE_COLOR", "").strip().lower() in ("1", "true", "yes"):
        return True
    if os.environ.get("TERM") == "dumb":
        return False
    target = stream if stream is not None else sys.stdout
    return bool(hasattr(target, "isatty") and target.isatty())


def strip_ansi(text: str) -> str:
    """Strip ANSI escape sequences (for visible width alignment and plain tests)."""
    return _ANSI_ESCAPE_RE.sub("", text)


def visible_len(text: str) -> int:
    return len(strip_ansi(text))


class Styler:
    """Lightweight ANSI formatter that degrades cleanly to plain text."""

    def __init__(self, *, color: bool = True) -> None:
        self.color = color

    def paint(self, text: str, *codes: str) -> str:
        if not self.color or not codes:
            return text
        return f"{''.join(codes)}{text}{RESET}"

    def bold(self, text: str) -> str:
        return self.paint(text, BOLD)

    def dim(self, text: str) -> str:
        return self.paint(text, DIM)

    def cyan(self, text: str, *, bold: bool = False) -> str:
        return self.paint(text, BRIGHT_CYAN, BOLD) if bold else self.paint(text, CYAN)

    def green(self, text: str, *, bold: bool = False) -> str:
        return self.paint(text, BRIGHT_GREEN, BOLD) if bold else self.paint(text, GREEN)

    def blue(self, text: str, *, bold: bool = False) -> str:
        return self.paint(text, BRIGHT_BLUE, BOLD) if bold else self.paint(text, BLUE)

    def magenta(self, text: str, *, bold: bool = False) -> str:
        return self.paint(text, BRIGHT_MAGENTA, BOLD) if bold else self.paint(text, MAGENTA)

    def yellow(self, text: str, *, bold: bool = False) -> str:
        return self.paint(text, BRIGHT_YELLOW, BOLD) if bold else self.paint(text, YELLOW)

    def red(self, text: str, *, bold: bool = False) -> str:
        return self.paint(text, BRIGHT_RED, BOLD) if bold else self.paint(text, RED)

    def badge(self, label: str, tone: str = "green") -> str:
        tones = {
            "green": (BRIGHT_GREEN, BOLD),
            "cyan": (BRIGHT_CYAN, BOLD),
            "blue": (BRIGHT_BLUE, BOLD),
            "magenta": (BRIGHT_MAGENTA, BOLD),
            "yellow": (BRIGHT_YELLOW, BOLD),
            "red": (BRIGHT_RED, BOLD),
            "dim": (DIM,),
        }
        codes = tones.get(tone, (BOLD,))
        return self.paint(f"[{label}]", *codes)

    def rule(self, title: str = "", *, width: int = 78, tone: str = "cyan") -> str:
        if not title:
            return self.paint("─" * width, DIM)
        prefix = "── "
        clean_len = visible_len(title)
        rem = max(4, width - len(prefix) - clean_len - 1)
        tone_code = {
            "cyan": BRIGHT_CYAN,
            "green": BRIGHT_GREEN,
            "magenta": BRIGHT_MAGENTA,
            "yellow": BRIGHT_YELLOW,
            "blue": BRIGHT_BLUE,
        }.get(tone, BRIGHT_CYAN)
        return (
            self.paint(prefix, DIM)
            + self.paint(title, tone_code, BOLD)
            + " "
            + self.paint("─" * rem, DIM)
        )

    def card(self, title: str, body_lines: Sequence[str], *, tone: str = "cyan", width: int = 78) -> str:
        """Render a clean rounded-border card that aligns properly even with ANSI codes."""
        border_code = {
            "cyan": CYAN,
            "green": GREEN,
            "magenta": MAGENTA,
            "yellow": YELLOW,
            "blue": BLUE,
            "red": RED,
        }.get(tone, CYAN)
        inner = max(width - 4, *(visible_len(line) for line in (title, *body_lines)))
        top_title = f" {title} "
        top_fill = max(1, inner + 1 - visible_len(top_title))
        top = (
            self.paint("╭─", border_code)
            + self.paint(top_title, border_code, BOLD)
            + self.paint("─" * top_fill + "╮", border_code)
        )
        rows = [top]
        for line in body_lines:
            pad = max(0, inner - visible_len(line))
            rows.append(
                self.paint("│ ", border_code)
                + line
                + (" " * pad)
                + self.paint(" │", border_code)
            )
        rows.append(self.paint("╰" + "─" * (inner + 2) + "╯", border_code))
        return "\n".join(rows)
