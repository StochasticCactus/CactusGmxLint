# SPDX-License-Identifier: GPL-3.0-or-later
"""Terminal colors. Each level has its own color AND symbol AND label, so
nothing depends on color alone:

    NOTE          cyan                     ●
    WARNING       yellow                   ▲
    ERROR         white on red background  ✖
    SILENT ERROR  white on magenta bg      ◆

Green is only used for "all clear", blue only for file headers.
"""

from __future__ import annotations

import os
import sys

from cactuslint.findings import Severity

RESET = "\033[0m"
BOLD = "\033[1m"
DIM = "\033[2m"

LEVEL_FG = {
    Severity.NOTE: "\033[36m",
    Severity.WARNING: "\033[33m",
    Severity.ERROR: "\033[31m",
    Severity.SILENT_ERROR: "\033[35m",
}
LEVEL_BADGE = {
    Severity.NOTE: "\033[1;36m",
    Severity.WARNING: "\033[1;30;43m",
    Severity.ERROR: "\033[1;97;41m",
    Severity.SILENT_ERROR: "\033[1;97;45m",
}
GREEN = "\033[1;32m"
BLUE = "\033[1;34m"

SYMBOLS = {Severity.NOTE: "●", Severity.WARNING: "▲", Severity.ERROR: "✖", Severity.SILENT_ERROR: "◆"}
ASCII_SYMBOLS = {Severity.NOTE: "i", Severity.WARNING: "!", Severity.ERROR: "x", Severity.SILENT_ERROR: "#"}


def enable_windows_ansi() -> None:
    if os.name != "nt":
        return
    try:  # pragma: no cover - Windows only
        import ctypes

        kernel32 = ctypes.windll.kernel32
        handle = kernel32.GetStdHandle(-11)
        mode = ctypes.c_uint32()
        if kernel32.GetConsoleMode(handle, ctypes.byref(mode)):
            kernel32.SetConsoleMode(handle, mode.value | 0x0004)
    except Exception:
        pass


def want_color(choice: str, stream) -> bool:
    if choice == "always":
        return True
    if choice == "never":
        return False
    if os.environ.get("NO_COLOR"):
        return False
    if os.environ.get("FORCE_COLOR") or os.environ.get("CLICOLOR_FORCE"):
        return True
    return hasattr(stream, "isatty") and stream.isatty()


def unicode_ok(stream) -> bool:
    enc = (getattr(stream, "encoding", None) or "").lower()
    return "utf" in enc


class Painter:
    def __init__(self, color: bool, unicode: bool = True):
        self.color = color
        self.unicode = unicode

    def paint(self, text: str, code: str) -> str:
        return f"{code}{text}{RESET}" if self.color else text

    def symbol(self, sev: Severity) -> str:
        return (SYMBOLS if self.unicode else ASCII_SYMBOLS)[sev]

    def badge(self, sev: Severity) -> str:
        text = f" {self.symbol(sev)} {sev.label} "
        return self.paint(text, LEVEL_BADGE[sev]) if self.color else f"[{sev.label}]"

    def fg(self, text: str, sev: Severity) -> str:
        return self.paint(text, LEVEL_FG[sev])

    def bar(self, sev: Severity) -> str:
        return self.fg("▌" if self.unicode else "|", sev)

    def dim(self, text: str) -> str:
        return self.paint(text, DIM)

    def bold(self, text: str) -> str:
        return self.paint(text, BOLD)

    def header(self, text: str) -> str:
        return self.paint(text, BLUE)

    def good(self, text: str) -> str:
        return self.paint(text, GREEN)

    def rule_line(self, width: int) -> str:
        return self.dim(("━" if self.unicode else "=") * width)


def stdout_painter(choice: str) -> Painter:
    enable_windows_ansi()
    return Painter(want_color(choice, sys.stdout), unicode_ok(sys.stdout))
