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
    authoritative: bool = True  # False: default groups guessed without the installed residuetypes.dat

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


_BUILTIN_TYPE = {"protein": "Protein", "dna": "DNA", "rna": "RNA", "water": "Water", "ion": "Ion", "other": "Other"}


def default_groups(resnames: list[str], atomnames: list[str], restypes: dict[str, str] | None = None) -> Groups:
    """Rebuild the groups grompp/make_ndx create when no index file is given.

    Follows GROMACS' analyse(): every residue gets the type listed for it in residuetypes.dat
    (anything not listed is "Other"); types are visited in order of first appearance.
    ``restypes`` (upper-case residue name -> type, from the installed residuetypes.dat) makes the
    result match grompp exactly; without it a built-in table is used and the groups are a best guess.
    """
    g = Groups(source="default groups", path=None, natoms=len(resnames))
    g.authoritative = restypes is not None
    n = len(resnames)
    g.groups["System"] = list(range(n))
    if restypes is not None:
        types = [restypes.get(r.strip().upper(), "Other") for r in resnames]
    else:
        types = [_BUILTIN_TYPE[residues.classify(r)] for r in resnames]
    kinds = [t.lower() for t in types]
    special = {"protein", "dna", "rna", "water"}
    water_idx: list[int] = []
    ion_idx: list[int] = []
    for kind in dict.fromkeys(kinds):
        idx = [i for i in range(n) if kinds[i] == kind]
        label = types[idx[0]]
        if kind == "protein":
            protein = idx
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
            if len(protein) < n:
                g.groups["non-Protein"] = [i for i in range(n) if kinds[i] != "protein"]
        elif kind == "water":
            water_idx = idx
            g.groups[label] = idx
            g.groups.setdefault("SOL", idx)  # grompp always adds 'SOL', whatever the water residue is called
            if len(idx) < n:
                g.groups["non-Water"] = [i for i in range(n) if kinds[i] != "water"]
        elif kind == "ion":
            ion_idx = idx
            g.groups[label] = idx
        else:
            g.groups.setdefault(label, idx)
            # analyse_other: one group per residue name that is not protein, nucleic acid or water
            for r in dict.fromkeys(resnames[i] for i in range(n) if kinds[i] not in special):
                g.groups.setdefault(r, [i for i in range(n) if resnames[i] == r])
    if water_idx and ion_idx:
        g.groups["Water_and_ions"] = sorted(water_idx + ion_idx)
    return g
