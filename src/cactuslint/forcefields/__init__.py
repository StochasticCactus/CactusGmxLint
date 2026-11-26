# SPDX-License-Identifier: GPL-3.0-or-later
"""Force-field profiles: what each force field expects from an .mdp file.

Profiles are TOML files in this directory (data, not code), each requirement
carrying a literature citation.  ``--ff`` also accepts a path to your own
TOML profile written in the same format.
"""

from __future__ import annotations

import difflib
import re
import sys
from dataclasses import dataclass, field
from importlib import resources
from pathlib import Path

from cactuslint.expectations import Expectation
from cactuslint.findings import Severity

if sys.version_info >= (3, 11):
    import tomllib
else:  # pragma: no cover
    import tomli as tomllib


@dataclass
class ForceField:
    id: str
    name: str
    family: str
    resolution: str
    aliases: list[str]
    include_patterns: list[str]
    summary: str
    typical_compressibility: float
    water_models: list[str]
    defaults: dict[str, list]
    references: dict[str, str]
    expectations: list[Expectation]
    notices: list[str] = field(default_factory=list)
    source: str = ""

    @property
    def atomistic(self) -> bool:
        return self.resolution == "atomistic"

    def cite_text(self, keys: tuple[str, ...]) -> list[str]:
        return [self.references[k] for k in keys if k in self.references]


def _alias_norm(text: str) -> str:
    return re.sub(r"[^a-z0-9]", "", text.lower())


def _load_toml(data: dict, source: str) -> ForceField:
    ff = data["forcefield"]
    name = ff["name"]
    refs = data.get("references", {})
    expectations = []
    for item in data.get("expect", []):
        exp = Expectation(
            rule=item["id"],
            key=item["key"],
            severity=Severity.parse(item.get("severity", "warning")),
            severity_for={k: Severity.parse(v) for k, v in item.get("severity_for", {}).items()},
            why=item.get("why"),
            when=list(item.get("when", [])),
            stages=list(item.get("stages", [])),
            only_if={k: [str(x) for x in v] for k, v in item.get("only_if", {}).items()},
            fix_value=item.get("fix"),
            owner=name,
            origin="forcefield",
        )
        exp.cite = tuple(refs[k] for k in item.get("cite", []) if k in refs)
        if "equals" in item:
            exp.op = "="
            exp.alternatives = [str(v).split() for v in item["equals"]]
        elif "not" in item:
            exp.op = "!="
            exp.alternatives = [str(v).split() for v in item["not"]]
        else:
            exp.op = "range"
            exp.lo = item.get("min")
            exp.hi = item.get("max")
        expectations.append(exp)
    return ForceField(
        id=ff["id"],
        name=name,
        family=ff.get("family", ff["id"]),
        resolution=ff.get("resolution", "atomistic"),
        aliases=[_alias_norm(a) for a in ff.get("aliases", [])] + [_alias_norm(ff["id"])],
        include_patterns=[p.lower() for p in ff.get("include_patterns", [])],
        summary=ff.get("summary", ""),
        typical_compressibility=float(ff.get("typical_compressibility", 4.5e-5)),
        water_models=[w.lower() for w in ff.get("water_models", [])],
        defaults=ff.get("defaults", {}),
        references=refs,
        expectations=expectations,
        notices=list(ff.get("notices", [])),
        source=source,
    )


_CACHE: dict[str, ForceField] | None = None


def builtin() -> dict[str, ForceField]:
    global _CACHE
    if _CACHE is None:
        out = {}
        pkg = resources.files("cactuslint.forcefields")
        for entry in sorted(pkg.iterdir(), key=lambda p: p.name):
            if entry.name.endswith(".toml"):
                data = tomllib.loads(entry.read_text(encoding="utf-8"))
                ff = _load_toml(data, entry.name)
                out[ff.id] = ff
        _CACHE = out
    return _CACHE


def load_file(path: str | Path) -> ForceField:
    p = Path(path)
    data = tomllib.loads(p.read_text(encoding="utf-8"))
    return _load_toml(data, str(p))


def resolve(name: str) -> ForceField | None:
    """Find a profile by (fuzzy) name: 'Charmm36M', 'amber99sb-ildn', 'OPLS-AA/M', a .toml path."""
    if name.lower().endswith(".toml") and Path(name).is_file():
        return load_file(name)
    key = _alias_norm(name)
    profiles = builtin()
    for ff in profiles.values():
        if key in ff.aliases:
            return ff
    # Longest alias that is a prefix of the given name: 'amber14sb_parmbsc1' -> amber.
    best: tuple[int, ForceField] | None = None
    for ff in profiles.values():
        for alias in ff.aliases:
            # Only versioned aliases (charmm36, amber14sb, gromos54a7) match as a prefix.
            if len(alias) >= 6 and any(ch.isdigit() for ch in alias) and key.startswith(alias):
                if best is None or len(alias) > best[0]:
                    best = (len(alias), ff)
    return best[1] if best else None


def suggest(name: str) -> str | None:
    key = _alias_norm(name)
    choices = {a: ff.id for ff in builtin().values() for a in ff.aliases}
    best = difflib.get_close_matches(key, list(choices), n=1, cutoff=0.6)
    return choices[best[0]] if best else None


def detect_from_includes(include_paths: list[str]) -> tuple[ForceField, str] | None:
    """Guess the force field from '#include "charmm36-jul2022.ff/forcefield.itp"' lines."""
    profiles = builtin()
    for inc in include_paths:
        low = inc.replace("\\", "/").lower()
        parts = low.split("/")
        candidates = [p for p in parts if p.endswith(".ff")] or [parts[-1]]
        for cand in candidates:
            for ff in profiles.values():
                for pat in ff.include_patterns:
                    if pat in cand:
                        return ff, inc
    return None


def detect_from_defaults(defaults: dict) -> list[ForceField]:
    """Profiles whose [ defaults ] signature matches the topology's."""
    scored = []
    for ff in builtin().values():
        if matches_defaults(ff, defaults) is True:
            n = sum(1 for k in ff.defaults if defaults.get(k) is not None)
            scored.append((n, ff))
    if not scored:
        return []
    best = max(n for n, _ in scored)
    return [ff for n, ff in scored if n == best]


def matches_defaults(ff: ForceField, defaults: dict) -> bool | None:
    """True/False if the topology [ defaults ] is consistent with the profile; None if unknown."""
    if not ff.defaults or not defaults:
        return None
    checked = False
    for key, allowed in ff.defaults.items():
        if key not in defaults or defaults[key] is None:
            continue
        actual = defaults[key]
        checked = True
        ok = False
        for a in allowed:
            if isinstance(a, str):
                ok = ok or str(actual).lower() == a.lower()
            else:
                try:
                    ok = ok or abs(float(actual) - float(a)) < 0.002
                except (TypeError, ValueError):
                    pass
        if not ok:
            return False
    return True if checked else None
