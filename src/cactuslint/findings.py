# SPDX-License-Identifier: GPL-3.0-or-later
"""Severity levels and the Finding record every rule produces."""

from __future__ import annotations

import enum
from dataclasses import dataclass, field


class Severity(enum.IntEnum):
    """The four levels, from least to most dangerous."""

    NOTE = 1  # something to pay attention to
    WARNING = 2  # potential error, may or may not cause artifacts
    ERROR = 3  # grompp will refuse this
    SILENT_ERROR = 4  # grompp accepts this, but the results will be wrong

    @property
    def label(self) -> str:
        return _LABELS[self]

    @property
    def slug(self) -> str:
        return _SLUGS[self]

    @property
    def meaning(self) -> str:
        return _MEANINGS[self]

    @classmethod
    def parse(cls, text: str) -> Severity:
        key = text.strip().lower().replace("_", "-").replace(" ", "-")
        if key in _ALIASES:
            return _ALIASES[key]
        raise ValueError(
            f"unknown level '{text}' (use one of: note, warning, error, silent-error)"
        )


_LABELS = {
    Severity.NOTE: "NOTE",
    Severity.WARNING: "WARNING",
    Severity.ERROR: "ERROR",
    Severity.SILENT_ERROR: "SILENT ERROR",
}
_SLUGS = {
    Severity.NOTE: "note",
    Severity.WARNING: "warning",
    Severity.ERROR: "error",
    Severity.SILENT_ERROR: "silent-error",
}
_MEANINGS = {
    Severity.NOTE: "Something to pay attention to.",
    Severity.WARNING: "A potential error: it may or may not cause artifacts.",
    Severity.ERROR: "grompp will refuse this input (or needs -maxwarn to accept it).",
    Severity.SILENT_ERROR: "grompp accepts this, but the simulation will be wrong or will fail later.",
}
_ALIASES = {
    "1": Severity.NOTE,
    "note": Severity.NOTE,
    "info": Severity.NOTE,
    "2": Severity.WARNING,
    "warning": Severity.WARNING,
    "warn": Severity.WARNING,
    "3": Severity.ERROR,
    "error": Severity.ERROR,
    "grompp-error": Severity.ERROR,
    "4": Severity.SILENT_ERROR,
    "silent": Severity.SILENT_ERROR,
    "silent-error": Severity.SILENT_ERROR,
    "silenterror": Severity.SILENT_ERROR,
    "wrong-results": Severity.SILENT_ERROR,
}


@dataclass(frozen=True)
class Fix:
    """A concrete, machine-applicable change to an MDP file.

    * ``value`` set: set ``key`` to ``value`` (adds the line if missing).
    * ``value`` None and ``rename`` None: comment the line out.
    * ``rename`` set: rename the key, keeping (or replacing, if ``value`` set) the value.
    """

    key: str
    value: str | None = None
    rename: str | None = None
    remove: bool = False

    def describe(self) -> str:
        if self.remove:
            return f"remove the '{self.key}' line"
        if self.rename:
            if self.value is not None:
                return f"{self.rename} = {self.value}"
            return f"rename '{self.key}' to '{self.rename}'"
        return f"{self.key} = {self.value}"


@dataclass
class Finding:
    rule: str
    severity: Severity
    message: str
    file: str | None = None
    line: int | None = None
    fixes: tuple[Fix, ...] = ()
    hint: str | None = None
    why: str | None = None
    cite: tuple[str, ...] = ()
    key: str | None = None
    origin: str = "rule"  # "rule", "forcefield", "project"
    extra: dict = field(default_factory=dict)

    def fix_text(self) -> str | None:
        if self.hint:
            return self.hint
        if self.fixes:
            return "; ".join(f.describe() for f in self.fixes)
        return None

    def identity(self) -> tuple:
        return (self.rule, self.file, self.line, self.message)

    def to_dict(self) -> dict:
        return {
            "rule": self.rule,
            "level": self.severity.slug,
            "level_number": int(self.severity),
            "message": self.message,
            "file": self.file,
            "line": self.line,
            "key": self.key,
            "fix": self.fix_text(),
            "fixes": [
                {"key": f.key, "value": f.value, "rename": f.rename, "remove": f.remove}
                for f in self.fixes
            ],
            "why": self.why,
            "cite": list(self.cite),
        }
