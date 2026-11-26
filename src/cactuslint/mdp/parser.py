# SPDX-License-Identifier: GPL-3.0-or-later
"""Parse .mdp files into entries with line numbers, and give typed access.

Every accessor falls back to the GROMACS default when a key is not set, so a
rule can ask ``mdp.real("rvdw")`` and get 1.0 for an MDP that never mentions
rvdw, exactly as grompp would.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

from cactuslint.mdp import schema
from cactuslint.mdp.schema import norm

_SUPPRESS = re.compile(r"cactuslint\s*:\s*disable(-file)?\s*=\s*([A-Za-z0-9_,\s-]+)", re.I)


@dataclass
class MdpEntry:
    key: str  # as written in the file
    norm: str  # normalized for lookups
    value: str  # raw value, stripped
    line: int  # 1-based line number
    comment: str = ""  # inline comment text after ';'

    @property
    def words(self) -> list[str]:
        return self.value.split()


@dataclass
class MdpProblem:
    line: int
    kind: str  # "no-equals", "empty-key"
    text: str


@dataclass
class MdpFile:
    path: str
    lines: list[str]
    entries: list[MdpEntry] = field(default_factory=list)
    problems: list[MdpProblem] = field(default_factory=list)
    suppress_lines: dict[int, set[str]] = field(default_factory=dict)
    suppress_file: set[str] = field(default_factory=set)
    _by_norm: dict[str, list[MdpEntry]] = field(default_factory=dict)

    @property
    def name(self) -> str:
        return Path(self.path).name

    # ---- raw access -------------------------------------------------------
    def entry(self, key: str) -> MdpEntry | None:
        """The effective (last) entry for a key, or None if not set."""
        found = self._by_norm.get(norm(key))
        return found[-1] if found else None

    def all_entries(self, key: str) -> list[MdpEntry]:
        return list(self._by_norm.get(norm(key), []))

    def is_set(self, key: str) -> bool:
        e = self.entry(key)
        return e is not None and e.value != ""

    def line(self, key: str) -> int | None:
        e = self.entry(key)
        return e.line if e else None

    def written_key(self, key: str) -> str:
        """The spelling the user used for this key, or the official name."""
        e = self.entry(key)
        if e is not None:
            return e.key
        return schema.display_name(key)

    def keys_matching(self, prefix_norm: str) -> list[MdpEntry]:
        return [e for e in self.entries if e.norm.startswith(prefix_norm)]

    # ---- typed access with GROMACS defaults ------------------------------
    def raw(self, key: str) -> str | None:
        """The value string: as written, else the GROMACS default, else None."""
        e = self.entry(key)
        if e is not None and e.value != "":
            return e.value
        found = schema.lookup(key)
        if found is not None:
            return found.option.default
        return None

    def words(self, key: str) -> list[str]:
        value = self.raw(key)
        return value.split() if value else []

    def real(self, key: str) -> float | None:
        value = self.raw(key)
        if value is None:
            return None
        parts = value.split()
        if not parts:
            return None
        return to_float(parts[0])

    def int(self, key: str) -> int | None:
        value = self.raw(key)
        if value is None:
            return None
        parts = value.split()
        if not parts:
            return None
        return to_int(parts[0])

    def reals(self, key: str) -> list[float] | None:
        """All values as floats; None if any value is not a number."""
        out = []
        for w in self.words(key):
            f = to_float(w)
            if f is None:
                return None
            out.append(f)
        return out

    def ints(self, key: str) -> list[int] | None:
        out = []
        for w in self.words(key):
            i = to_int(w)
            if i is None:
                return None
            out.append(i)
        return out

    def enum(self, key: str) -> str:
        """Canonical lowercase value of an enumerated option ('' if unset and no default)."""
        value = self.raw(key)
        if not value:
            return ""
        first = value.split()[0]
        found = schema.lookup(key)
        if found is not None and found.option.choices:
            canon = found.option.canonical_choice(first)
            if canon is not None:
                return canon
        return first.lower()

    def enums(self, key: str) -> list[str]:
        found = schema.lookup(key)
        out = []
        for w in self.words(key):
            canon = found.option.canonical_choice(w) if found else None
            out.append(canon if canon is not None else w.lower())
        return out

    def yes(self, key: str) -> bool:
        return self.enum(key) in ("yes", "true")

    def defines(self) -> list[str]:
        """Macro names from 'define = -DPOSRES -DFOO=1'."""
        out = []
        for w in self.words("define"):
            if w.startswith("-D"):
                out.append(w[2:].split("=", 1)[0])
        return out

    def define_values(self) -> dict[str, str]:
        out = {}
        for w in self.words("define"):
            if w.startswith("-D"):
                name, _, val = w[2:].partition("=")
                out[name] = val
        return out

    def include_dirs(self) -> list[str]:
        out = []
        for w in self.words("include"):
            if w.startswith("-I"):
                out.append(w[2:])
        return out

    def is_suppressed(self, rule: str, line: int | None) -> bool:
        r = rule.upper()
        if r in self.suppress_file or "ALL" in self.suppress_file:
            return True
        if line is not None:
            ids = self.suppress_lines.get(line, set())
            return r in ids or "ALL" in ids
        return False


def to_float(text: str) -> float | None:
    try:
        value = float(text)
    except ValueError:
        return None
    if value != value:  # NaN
        return None
    return value


def to_int(text: str) -> int | None:
    t = text.strip()
    if re.fullmatch(r"[+-]?\d+", t):
        return int(t)
    return None


def parse_mdp_text(text: str, path: str = "<mdp>") -> MdpFile:
    lines = text.splitlines()
    mdp = MdpFile(path=path, lines=lines)
    for i, raw in enumerate(lines, start=1):
        content, sep, comment = raw.partition(";")
        comment = comment.strip() if sep else ""
        if comment:
            m = _SUPPRESS.search(comment)
            if m:
                ids = {x.strip().upper() for x in re.split(r"[,\s]+", m.group(2)) if x.strip()}
                if m.group(1):
                    mdp.suppress_file |= ids
                else:
                    mdp.suppress_lines.setdefault(i, set()).update(ids)
        content = content.strip()
        if not content:
            continue
        if "=" not in content:
            mdp.problems.append(MdpProblem(i, "no-equals", content))
            continue
        key, _, value = content.partition("=")
        key = key.strip()
        value = value.strip()
        if not key:
            mdp.problems.append(MdpProblem(i, "empty-key", content))
            continue
        entry = MdpEntry(key=key, norm=norm(key), value=value, line=i, comment=comment)
        mdp.entries.append(entry)
        mdp._by_norm.setdefault(entry.norm, []).append(entry)
    return mdp


def parse_mdp(path: str | Path) -> MdpFile:
    p = Path(path)
    text = p.read_text(encoding="utf-8", errors="replace")
    return parse_mdp_text(text, str(p))
