# SPDX-License-Identifier: GPL-3.0-or-later
"""Index groups: reading .ndx files, and rebuilding GROMACS' default groups
(System, Protein, non-Protein, Water, SOL, Ion, Water_and_ions, ...) when no
index file is given."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

from cactuslint import residues


@dataclass
class IndexProblem:
    message: str
    line: int | None


@dataclass
class Groups:
    """Group name -> sorted 0-based atom indices (None = name known, atoms unknown)."""

    source: str  # "index file" or "default groups"
    path: str | None
    groups: dict[str, list[int] | None] = field(default_factory=dict)
    problems: list[IndexProblem] = field(default_factory=list)
    natoms: int | None = None

    def find(self, name: str) -> str | None:
        """Case-insensitive lookup; returns the stored spelling."""
        if name in self.groups:
            return name
        low = name.lower()
        for k in self.groups:
            if k.lower() == low:
                return k
        return None

    def atoms(self, name: str) -> list[int] | None:
        k = self.find(name)
        return self.groups.get(k) if k else None

    @property
    def is_default(self) -> bool:
        return self.source == "default groups"


def parse_ndx(path: str | Path) -> Groups:
    p = Path(path)
    g = Groups(source="index file", path=str(p))
    current: list[int] | None = None
    seen: dict[str, int] = {}
    for lineno, line in enumerate(p.read_text(encoding="utf-8", errors="replace").splitlines(), start=1):
        text = line.strip()
        if not text:
            continue
        if text.startswith("["):
            name = text.strip("[] \t")
            if name in seen:
                g.problems.append(
                    IndexProblem(f"Group '{name}' appears twice (also on line {seen[name]}); grompp uses the first one.", lineno)
                )
                current = []  # read and discard
                continue
            seen[name] = lineno
            current = []
            g.groups[name] = current
            continue
        if current is None:
            g.problems.append(IndexProblem("Numbers before the first [ group ] header.", lineno))
            continue
        for tok in text.split():
            try:
                current.append(int(tok) - 1)
            except ValueError:
                g.problems.append(IndexProblem(f"'{tok}' is not an atom number.", lineno))
                break
    for atoms in g.groups.values():
        if atoms is not None:
            atoms.sort()
    return g


_BACKBONE = {"N", "CA", "C"}
_MAINCHAIN = {"N", "CA", "C", "O", "O1", "O2", "OC1", "OC2", "OT", "OT1", "OT2", "OXT"}


def default_groups(resnames: list[str], atomnames: list[str]) -> Groups:
    """Rebuild the groups grompp/make_ndx create when no index file is given."""
    g = Groups(source="default groups", path=None, natoms=len(resnames))
    n = len(resnames)
    g.groups["System"] = list(range(n))
    kinds = [residues.classify(r) for r in resnames]
    protein = [i for i in range(n) if kinds[i] == "protein"]
    if protein:
        g.groups["Protein"] = protein
        g.groups["Protein-H"] = [i for i in protein if not residues.is_hydrogen(atomnames[i], None)]
        g.groups["C-alpha"] = [i for i in protein if atomnames[i] == "CA"]
        g.groups["Backbone"] = [i for i in protein if atomnames[i] in _BACKBONE]
        g.groups["MainChain"] = [i for i in protein if atomnames[i] in _MAINCHAIN]
        g.groups["MainChain+Cb"] = [i for i in protein if atomnames[i] in _MAINCHAIN | {"CB"}]
        g.groups["MainChain+H"] = [i for i in protein if atomnames[i] in _MAINCHAIN | {"H", "H1", "H2", "H3", "HN", "HT1", "HT2", "HT3"}]
        g.groups["SideChain"] = [i for i in protein if atomnames[i] not in _MAINCHAIN | {"H", "H1", "H2", "H3", "HN", "HT1", "HT2", "HT3"}]
        g.groups["SideChain-H"] = [i for i in g.groups["SideChain"] if not residues.is_hydrogen(atomnames[i], None)]
        g.groups["Prot-Masses"] = protein
        g.groups["non-Protein"] = [i for i in range(n) if kinds[i] != "protein"]
    for kind, label in (("dna", "DNA"), ("rna", "RNA")):
        idx = [i for i in range(n) if kinds[i] == kind]
        if idx:
            g.groups[label] = idx
    other = [i for i in range(n) if kinds[i] == "other"]
    if other:
        g.groups["Other"] = other
        by_res: dict[str, list[int]] = {}
        for i in other:
            by_res.setdefault(resnames[i], []).append(i)
        for r, idx in by_res.items():
            g.groups.setdefault(r, idx)
    water = [i for i in range(n) if kinds[i] == "water"]
    ions = [i for i in range(n) if kinds[i] == "ion"]
    if water:
        g.groups["Water"] = water
        for r in dict.fromkeys(resnames[i] for i in water):
            g.groups.setdefault(r, [i for i in water if resnames[i] == r])
        g.groups["non-Water"] = [i for i in range(n) if kinds[i] != "water"]
    if ions:
        g.groups["Ion"] = ions
        for r in dict.fromkeys(resnames[i] for i in ions):
            g.groups.setdefault(r, [i for i in ions if resnames[i] == r])
    if water and ions:
        g.groups["Water_and_ions"] = sorted(water + ions)
    return g
