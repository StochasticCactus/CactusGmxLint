# SPDX-License-Identifier: GPL-3.0-or-later
"""'This key should have this value' checks.

Used both by force-field profiles (TOML files) and by the [ expect ] section
of a project's cactuslint.cfg, so both behave identically.
"""

from __future__ import annotations

import fnmatch
import math
from dataclasses import dataclass, field
from pathlib import Path

from cactuslint.findings import Finding, Fix, Severity
from cactuslint.mdp import schema
from cactuslint.mdp.parser import MdpFile, to_float
from cactuslint.mdp.schema import norm

OPS = {"=", "==", "!=", "<", "<=", ">", ">=", "range", "set", "unset"}
_OP_WORDS = {"<": "<", "<=": "≤", ">": ">", ">=": "≥"}


@dataclass
class Expectation:
    rule: str
    key: str
    op: str = "="
    alternatives: list[list[str]] = field(default_factory=list)
    number: float | None = None
    lo: float | None = None
    hi: float | None = None
    severity: Severity = Severity.WARNING
    severity_for: dict[str, Severity] = field(default_factory=dict)
    why: str | None = None
    cite: tuple[str, ...] = ()
    when: list[str] = field(default_factory=list)  # protocol conditions: "membrane", "!fep"
    stages: list[str] = field(default_factory=list)  # "production", "!em"
    only_if: dict[str, list[str]] = field(default_factory=dict)
    files: str | None = None  # glob on the MDP file name
    fix_value: str | None = None
    owner: str = ""  # "CHARMM36m" or "your cactuslint.cfg (line 12)"
    origin: str = "forcefield"
    source_file: str | None = None
    source_line: int | None = None

    # ------------------------------------------------------------------
    def applies(self, mdp: MdpFile, protocols: set[str], stage: str) -> bool:
        if self.files:
            name = Path(mdp.path).name
            if not (fnmatch.fnmatch(name, self.files) or fnmatch.fnmatch(mdp.path, self.files)):
                return False
        for cond in self.when:
            neg = cond.startswith("!")
            tag = cond.lstrip("!")
            if neg == (tag in protocols):
                return False
        positives = [s for s in self.stages if not s.startswith("!")]
        negatives = [s[1:] for s in self.stages if s.startswith("!")]
        if positives and stage not in positives:
            return False
        if stage in negatives:
            return False
        for key, allowed in self.only_if.items():
            actual = mdp.enum(key) if _is_enum(key) else (mdp.raw(key) or "")
            if not any(_equal(actual, a) for a in allowed):
                return False
        return True

    def describe_expected(self) -> str:
        k = self.key
        if self.op in ("=", "=="):
            alts = [" ".join(a) for a in self.alternatives]
            if len(alts) == 1:
                return f"{k} = {alts[0]}"
            return f"{k} = " + " or ".join(alts)
        if self.op == "!=":
            alts = [" ".join(a) for a in self.alternatives]
            return f"{k} not " + " / ".join(alts)
        if self.op == "range":
            if self.lo is not None and self.hi is not None:
                return f"{k} between {_fmt(self.lo)} and {_fmt(self.hi)}"
            if self.lo is not None:
                return f"{k} ≥ {_fmt(self.lo)}"
            return f"{k} ≤ {_fmt(self.hi)}"
        if self.op == "set":
            return f"{k} to be set explicitly"
        if self.op == "unset":
            return f"{k} not to be set"
        return f"{k} {_OP_WORDS[self.op]} {_fmt(self.number)}"

    # ------------------------------------------------------------------
    def evaluate(self, mdp: MdpFile) -> Finding | None:
        entry = mdp.entry(self.key)
        explicit = entry is not None and entry.value != ""
        if self.op == "set":
            if explicit:
                return None
            return self._finding(mdp, f"{self._display(mdp)} is not set", None, ())
        if self.op == "unset":
            if not explicit:
                return None
            return self._finding(
                mdp,
                f"{entry.key} = {entry.value} is set",
                entry.line,
                (Fix(entry.key, None, remove=True),),
            )

        raw = mdp.raw(self.key)
        actual = raw.split() if raw else []
        if _is_enum(self.key):
            actual = mdp.enums(self.key)
        if not actual:
            # Nothing to compare: the key is unset and has no default.
            if self.op in ("=", "=="):
                return self._finding(
                    mdp, f"{self._display(mdp)} is not set", None, self._fixes(mdp, actual)
                )
            return None

        ok = self._check(actual)
        if ok:
            return None
        if explicit:
            have = f"{entry.key} = {entry.value}"
            line = entry.line
        else:
            have = f"{self._display(mdp)} is not set (GROMACS default: {' '.join(actual)})"
            line = None
        severity = self.severity
        if self.severity_for:
            for v in actual:
                for sv_key, sv in self.severity_for.items():
                    if _equal(v, sv_key):
                        severity = sv
        return self._finding(mdp, have, line, self._fixes(mdp, actual), severity)

    def _check(self, actual: list[str]) -> bool:
        if self.op in ("=", "=="):
            return any(_match(actual, alt) for alt in self.alternatives)
        if self.op == "!=":
            return not any(_match(actual, alt) for alt in self.alternatives)
        numbers = [to_float(a) for a in actual]
        if any(n is None for n in numbers):
            return False
        if self.op == "range":
            return all(
                (self.lo is None or n >= self.lo - 1e-12) and (self.hi is None or n <= self.hi + 1e-12)
                for n in numbers
            )
        t = self.number
        return all(
            {
                "<": n < t,
                "<=": n <= t + 1e-12,
                ">": n > t,
                ">=": n >= t - 1e-12,
            }[self.op]
            for n in numbers
        )

    def _fixes(self, mdp: MdpFile, actual: list[str]) -> tuple[Fix, ...]:
        key = mdp.written_key(self.key)
        value: str | None = self.fix_value
        if value is None:
            if self.op in ("=", "==") and self.alternatives:
                alt = self.alternatives[0]
                if len(alt) == 1 and len(actual) > 1:
                    value = " ".join(alt * len(actual))
                else:
                    value = " ".join(alt)
            elif self.op == "range":
                nums = [to_float(a) for a in actual]
                if all(n is not None for n in nums) and len(nums) == 1:
                    n = nums[0]
                    if self.lo is not None and n < self.lo:
                        value = _fmt(self.lo)
                    elif self.hi is not None and n > self.hi:
                        value = _fmt(self.hi)
            elif self.op in ("<=", ">=") and len(actual) == 1:
                value = _fmt(self.number)
        if value is None:
            return ()
        return (Fix(key, value),)

    def _display(self, mdp: MdpFile) -> str:
        return mdp.written_key(self.key)

    def _finding(
        self,
        mdp: MdpFile,
        have: str,
        line: int | None,
        fixes: tuple[Fix, ...],
        severity: Severity | None = None,
    ) -> Finding:
        message = f"{have}, but {self.owner} expects {self.describe_expected()}."
        return Finding(
            rule=self.rule,
            severity=severity or self.severity,
            message=message,
            file=mdp.path,
            line=line,
            fixes=fixes,
            why=self.why,
            cite=self.cite,
            key=self.key,
            origin=self.origin,
        )


def _is_enum(key: str) -> bool:
    found = schema.lookup(key)
    return bool(found and found.option.is_enum)


def _equal(a: str, b: str) -> bool:
    fa, fb = to_float(a), to_float(b)
    if fa is not None and fb is not None:
        return math.isclose(fa, fb, rel_tol=1e-6, abs_tol=1e-12)
    na, nb = norm(a), norm(b)
    if na == nb:
        return True
    # Potential-shift-Verlet is GROMACS' old spelling of Potential-shift.
    shift = {"potentialshift", "potentialshiftverlet"}
    return na in shift and nb in shift


def _match(actual: list[str], alt: list[str]) -> bool:
    if len(alt) == len(actual):
        return all(_equal(a, b) for a, b in zip(actual, alt))
    if len(alt) == 1:
        return all(_equal(a, alt[0]) for a in actual)
    return False


def _fmt(x: float | None) -> str:
    if x is None:
        return "?"
    return f"{x:g}"
