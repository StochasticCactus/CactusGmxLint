# SPDX-License-Identifier: GPL-3.0-or-later
"""Read GROMACS .top/.itp files the way grompp does: #include, #define,
#ifdef/#ifndef/#else/#endif, directives, molecule types and [ molecules ].

Only what the checks need is kept (atoms, charges, masses, position
restraints, [ defaults ], [ atomtypes ], [ molecules ]); bonded parameters
are skipped quickly so big force-field files stay fast.
"""

from __future__ import annotations

import os
from dataclasses import dataclass, field
from pathlib import Path

from cactuslint import gromacs
from cactuslint.findings import Severity

# Directives that define parameters and must come before any [ moleculetype ].
PARAM_DIRECTIVES = {
    "atomtypes",
    "bondtypes",
    "pairtypes",
    "angletypes",
    "dihedraltypes",
    "constrainttypes",
    "nonbond_params",
    "cmaptypes",
}
MOLECULE_DIRECTIVES = {
    "atoms",
    "bonds",
    "pairs",
    "pairs_nb",
    "angles",
    "dihedrals",
    "exclusions",
    "settles",
    "constraints",
    "position_restraints",
    "distance_restraints",
    "dihedral_restraints",
    "orientation_restraints",
    "angle_restraints",
    "angle_restraints_z",
    "virtual_sites1",
    "virtual_sites2",
    "virtual_sites3",
    "virtual_sites4",
    "virtual_sitesn",
    "cmap",
    "polarization",
    "water_polarization",
    "thole_polarization",
}
KNOWN_DIRECTIVES = (
    PARAM_DIRECTIVES
    | MOLECULE_DIRECTIVES
    | {"defaults", "moleculetype", "system", "molecules", "implicit_genborn_params", "intermolecular_interactions"}
)
WATER_ITP_NAMES = {
    "tip3p", "tip4p", "tip5p", "spc", "spce", "opc", "opc3", "tips3p", "tip4pew", "tip4p2005",
    "tip3p_charmm", "tip3pfb", "tip4pfb", "swm4", "tip5pe",
}


@dataclass(slots=True)
class Atom:
    nr: int
    type: str
    resnr: int
    resname: str
    name: str
    charge: float
    mass: float | None


@dataclass
class AtomType:
    name: str
    mass: float | None
    charge: float | None
    params: tuple[str, ...]
    file: str
    line: int


@dataclass
class MoleculeType:
    name: str
    nrexcl: int | None
    file: str
    line: int
    atoms: list[Atom] = field(default_factory=list)
    posres: list[tuple[int, str, int]] = field(default_factory=list)
    has_settles: bool = False

    @property
    def charge(self) -> float:
        return sum(a.charge for a in self.atoms)


@dataclass
class Include:
    target: str
    resolved: str | None
    file: str
    line: int


@dataclass
class TopProblem:
    rule: str
    severity: Severity
    message: str
    file: str
    line: int | None
    hint: str | None = None
    why: str | None = None


@dataclass
class Topology:
    path: str
    defines: dict[str, str]
    defaults: dict | None = None
    defaults_where: tuple[str, int] | None = None
    atomtypes: dict[str, AtomType] = field(default_factory=dict)
    moleculetypes: dict[str, MoleculeType] = field(default_factory=dict)
    molecules: list[tuple[str, int, str, int]] = field(default_factory=list)
    system_name: str = ""
    includes: list[Include] = field(default_factory=list)
    ifdef_names: set[str] = field(default_factory=set)
    problems: list[TopProblem] = field(default_factory=list)
    files_read: list[str] = field(default_factory=list)
    saw_system: bool = False
    saw_molecules: bool = False
    gmx_top_dirs: tuple[str, ...] = ()

    # ---- derived information --------------------------------------------
    def moltype(self, name: str) -> MoleculeType | None:
        if name in self.moleculetypes:
            return self.moleculetypes[name]
        low = name.lower()
        for k, v in self.moleculetypes.items():
            if k.lower() == low:
                return v
        return None

    @property
    def natoms(self) -> int | None:
        total = 0
        for name, count, _, _ in self.molecules:
            mt = self.moltype(name)
            if mt is None:
                return None
            total += len(mt.atoms) * count
        return total

    def total_charge(self) -> float | None:
        total = 0.0
        for name, count, _, _ in self.molecules:
            mt = self.moltype(name)
            if mt is None:
                return None
            total += mt.charge * count
        return total

    def include_targets(self) -> list[str]:
        return [i.target for i in self.includes]

    def water_models(self) -> set[str]:
        out = set()
        for inc in self.includes:
            base = Path(inc.target.replace("\\", "/")).stem.lower()
            if base in WATER_ITP_NAMES:
                out.add(base)
        return out

    def atom_mass(self, atom: Atom) -> float | None:
        if atom.mass is not None:
            return atom.mass
        at = self.atomtypes.get(atom.type)
        return at.mass if at else None

    def iter_atoms(self):
        """Yield (molecule name, atom) for every atom of the system in order."""
        for name, count, _, _ in self.molecules:
            mt = self.moltype(name)
            if mt is None:
                continue
            for _ in range(count):
                for atom in mt.atoms:
                    yield name, atom


_FILE_CACHE: dict[str, list[str]] = {}


def _read_lines(path: str) -> list[str]:
    if path not in _FILE_CACHE:
        with open(path, encoding="utf-8", errors="replace") as fh:
            _FILE_CACHE[path] = fh.read().splitlines()
    return _FILE_CACHE[path]


def _is_number(text: str) -> bool:
    try:
        float(text)
    except ValueError:
        return False
    return True


def _is_library_file(path: str, top_dirs: tuple[str, ...]) -> bool:
    """A force-field file (inside a *.ff folder or the GROMACS share/top folder), not the user's own."""
    p = Path(path).resolve()
    if any(parent.suffix == ".ff" for parent in p.parents):
        return True
    for d in top_dirs:
        try:
            p.relative_to(Path(d).resolve())
            return True
        except ValueError:
            continue
    return False


class _Parser:
    def __init__(self, top: Topology, include_dirs: list[str]):
        self.top = top
        self.include_dirs = include_dirs
        self.directive: str | None = None
        self.current: MoleculeType | None = None
        self.seen_moleculetype = False
        self.defaults_count = 0
        self.depth = 0
        self.preamble_reported: set[str] = set()

    # -- include resolution ------------------------------------------------
    def resolve(self, target: str, from_file: str) -> str | None:
        t = target.strip()
        if os.path.isabs(t):
            return t if os.path.isfile(t) else None
        bases = [os.path.dirname(os.path.abspath(from_file))]
        bases += self.include_dirs
        bases += list(self.top.gmx_top_dirs)
        for base in bases:
            cand = os.path.join(base, t)
            if os.path.isfile(cand):
                return cand
        return None

    # -- main loop -----------------------------------------------------------
    def parse_file(self, path: str) -> None:
        self.depth += 1
        if self.depth > 64:
            self.top.problems.append(
                TopProblem("CL821", Severity.ERROR, "Includes are nested more than 64 levels deep (recursive #include?).", path, None)
            )
            self.depth -= 1
            return
        self.top.files_read.append(path)
        try:
            lines = _read_lines(path)
        except OSError as exc:
            self.top.problems.append(
                TopProblem("CL801", Severity.ERROR, f"Cannot read '{path}': {exc.strerror}.", path, None)
            )
            self.depth -= 1
            return
        stack: list[list[bool]] = []  # [active, taken_else]
        active = True
        i = 0
        n = len(lines)
        while i < n:
            lineno = i + 1
            raw = lines[i]
            i += 1
            while raw.rstrip().endswith("\\") and i < n:
                raw = raw.rstrip()[:-1] + " " + lines[i]
                i += 1
            text = raw.split(";", 1)[0].strip()
            if not text:
                continue
            if text.startswith("#"):
                parts = text[1:].strip().split(None, 1)
                if not parts:
                    continue
                word = parts[0]
                arg = parts[1].strip() if len(parts) > 1 else ""
                if word in ("ifdef", "ifndef"):
                    name = arg.split()[0] if arg else ""
                    self.top.ifdef_names.add(name)
                    cond = name in self.top.defines
                    if word == "ifndef":
                        cond = not cond
                    stack.append([active, False])
                    active = active and cond
                    stack[-1].append(cond)  # remember own condition
                elif word == "else":
                    if not stack:
                        self.top.problems.append(TopProblem("CL821", Severity.ERROR, "#else without a matching #ifdef.", path, lineno))
                        continue
                    parent_active, _, cond = stack[-1]
                    stack[-1][1] = True
                    active = parent_active and not cond
                elif word == "endif":
                    if not stack:
                        self.top.problems.append(TopProblem("CL821", Severity.ERROR, "#endif without a matching #ifdef.", path, lineno))
                        continue
                    active = stack.pop()[0]
                elif not active:
                    continue
                elif word == "include":
                    target = arg.strip().strip('"').strip("<>").strip()
                    resolved = self.resolve(target, path)
                    self.top.includes.append(Include(target, resolved, path, lineno))
                    if resolved is None:
                        self._missing_include(target, path, lineno)
                    else:
                        self.parse_file(resolved)
                elif word == "define":
                    bits = arg.split(None, 1)
                    if bits:
                        self.top.defines[bits[0]] = bits[1] if len(bits) > 1 else ""
                elif word == "undef":
                    self.top.defines.pop(arg.strip(), None)
                continue
            if not active:
                continue
            if text.startswith("["):
                name = text.strip("[] \t").lower()
                self.enter_directive(name, path, lineno)
                continue
            self.data_line(text, path, lineno)
        if stack:
            self.top.problems.append(
                TopProblem("CL821", Severity.ERROR, f"{len(stack)} #ifdef/#ifndef block(s) are never closed with #endif.", path, None)
            )
        self.depth -= 1

    def _missing_include(self, target: str, path: str, lineno: int) -> None:
        is_ff = ".ff/" in target.replace("\\", "/") or ".ff\\" in target
        if is_ff and not self.top.gmx_top_dirs:
            self.top.problems.append(
                TopProblem(
                    "CL801",
                    Severity.NOTE,
                    f"Could not find '{target}' (no GROMACS force-field directory found on this computer), so checks that need force-field files are skipped.",
                    path,
                    lineno,
                    hint="Set GMXLIB or GMXDATA, or put the .ff folder next to the topology, if you want these checks.",
                )
            )
            return
        searched = [os.path.dirname(os.path.abspath(path))] + self.include_dirs + list(self.top.gmx_top_dirs)
        self.top.problems.append(
            TopProblem(
                "CL801",
                Severity.ERROR,
                f"#include \"{target}\" not found.",
                path,
                lineno,
                hint="Check the file name and folder. grompp looked in: " + ", ".join(dict.fromkeys(searched)),
                why="grompp stops with 'Topology include file ... not found'.",
            )
        )

    def enter_directive(self, name: str, path: str, lineno: int) -> None:
        self.directive = name
        if name not in KNOWN_DIRECTIVES:
            self.top.problems.append(
                TopProblem("CL821", Severity.WARNING, f"Unknown directive [ {name} ].", path, lineno,
                           why="grompp stops with 'Unknown directive'. Check for typos.")
            )
        if name == "defaults":
            self.defaults_count += 1
            if self.defaults_count > 1:
                first = self.top.defaults_where
                where = f" (first one: {Path(first[0]).name} line {first[1]})" if first else ""
                self.top.problems.append(
                    TopProblem(
                        "CL813",
                        Severity.ERROR,
                        f"A second [ defaults ] section{where}.",
                        path,
                        lineno,
                        hint="Delete the [ defaults ] section from the ligand/molecule .itp; the force field already has one.",
                        why="grompp stops: 'Found a second defaults directive'. This usually comes from an .itp made by ACPYPE, LigParGen or CGenFF that was meant as a standalone topology.",
                    )
                )
            elif self.seen_moleculetype or self.top.atomtypes:
                self.top.problems.append(
                    TopProblem("CL813", Severity.ERROR, "[ defaults ] must be the first directive in the topology.", path, lineno,
                               why="grompp stops with 'Invalid order for directive defaults'.")
                )
            else:
                self.top.defaults_where = (path, lineno)
        elif name in PARAM_DIRECTIVES and self.seen_moleculetype:
            self.top.problems.append(
                TopProblem(
                    "CL813",
                    Severity.ERROR,
                    f"[ {name} ] comes after a [ moleculetype ].",
                    path,
                    lineno,
                    hint=f"Move this [ {name} ] block (or the #include of the .itp that holds it) above the first molecule definition, right after the force-field #include.",
                    why=f"grompp stops with 'Invalid order for directive {name}'. All parameter sections must come before any molecule is defined.",
                )
            )
        elif name == "moleculetype":
            self.seen_moleculetype = True
            self.current = None
        elif name == "system":
            self.top.saw_system = True
        elif name == "molecules":
            self.top.saw_molecules = True

    def data_line(self, text: str, path: str, lineno: int) -> None:
        d = self.directive
        if d is None:
            # grompp silently ignores text before the first directive (the force fields shipped with
            # GROMACS start with a '*' banner). Mention it once per file, and only for the user's own files.
            if path not in self.preamble_reported and not _is_library_file(path, self.top.gmx_top_dirs):
                self.preamble_reported.add(path)
                self.top.problems.append(
                    TopProblem("CL821", Severity.NOTE,
                               f"Text before the first [ directive ] is ignored by grompp: '{text[:40]}'.", path, lineno)
                )
            return
        cols = text.split()
        if d == "defaults":
            self._defaults(cols)
        elif d == "atomtypes":
            self._atomtype(cols, path, lineno)
        elif d == "moleculetype":
            name = cols[0]
            nrexcl = int(cols[1]) if len(cols) > 1 and cols[1].lstrip("-").isdigit() else None
            if name in self.top.moleculetypes:
                prev = self.top.moleculetypes[name]
                self.top.problems.append(
                    TopProblem(
                        "CL806",
                        Severity.ERROR,
                        f"Molecule type '{name}' is defined twice (first in {Path(prev.file).name} line {prev.line}).",
                        path,
                        lineno,
                        hint="Remove the duplicate #include or rename one of the molecule types.",
                        why="grompp stops: 'moleculetype ... is redefined'.",
                    )
                )
            mt = MoleculeType(name, nrexcl, path, lineno)
            self.top.moleculetypes[name] = mt
            self.current = mt
        elif d == "atoms":
            self._atom(cols, path, lineno)
        elif d == "position_restraints":
            if self.current is not None and cols and cols[0].isdigit():
                self.current.posres.append((int(cols[0]), path, lineno))
        elif d == "settles":
            if self.current is not None:
                self.current.has_settles = True
        elif d == "molecules":
            if len(cols) >= 2 and cols[1].lstrip("-").isdigit():
                self.top.molecules.append((cols[0], int(cols[1]), path, lineno))
            else:
                self.top.problems.append(
                    TopProblem("CL821", Severity.ERROR, f"Cannot read [ molecules ] line '{text}' (expected: name count).", path, lineno)
                )
        elif d == "system":
            self.top.system_name = (self.top.system_name + " " + text).strip()

    def _defaults(self, cols: list[str]) -> None:
        if self.top.defaults is not None:
            return
        d: dict = {}
        try:
            d["nbfunc"] = int(cols[0]) if len(cols) > 0 else None
            d["comb_rule"] = int(cols[1]) if len(cols) > 1 else None
        except ValueError:
            pass
        d["gen_pairs"] = cols[2].lower() if len(cols) > 2 else None
        d["fudge_lj"] = float(cols[3]) if len(cols) > 3 and _is_number(cols[3]) else None
        d["fudge_qq"] = float(cols[4]) if len(cols) > 4 and _is_number(cols[4]) else None
        self.top.defaults = d

    def _atomtype(self, cols: list[str], path: str, lineno: int) -> None:
        if not cols:
            return
        name = cols[0]
        mass = charge = None
        for i in range(3, len(cols)):
            if cols[i] in ("A", "D", "S", "V") and _is_number(cols[i - 1]) and _is_number(cols[i - 2]):
                mass = float(cols[i - 2])
                charge = float(cols[i - 1])
                break
        params = tuple(cols[1:])
        prev = self.top.atomtypes.get(name)
        if prev is not None:
            same = _same_params(prev.params, params)
            self.top.problems.append(
                TopProblem(
                    "CL814",
                    Severity.NOTE if same else Severity.WARNING,
                    f"Atom type '{name}' is defined again (first in {Path(prev.file).name} line {prev.line})"
                    + (" with the same parameters." if same else " with DIFFERENT parameters; the later definition wins."),
                    path,
                    lineno,
                    hint="Remove the duplicate [ atomtypes ] entry, or rename the ligand atom type if it really must differ.",
                    why="grompp warns about redefined atom types. If the parameters differ, every molecule using this type (including the protein or lipids!) silently gets the new parameters.",
                )
            )
        self.top.atomtypes[name] = AtomType(name, mass, charge, params, path, lineno)

    def _atom(self, cols: list[str], path: str, lineno: int) -> None:
        if self.current is None:
            self.top.problems.append(
                TopProblem("CL821", Severity.ERROR, "[ atoms ] line outside of a [ moleculetype ].", path, lineno)
            )
            return
        if len(cols) < 5:
            self.top.problems.append(
                TopProblem("CL821", Severity.ERROR, f"Cannot read [ atoms ] line '{' '.join(cols)}'.", path, lineno)
            )
            return
        try:
            nr = int(cols[0])
            resnr = int("".join(ch for ch in cols[2] if ch.isdigit() or ch == "-") or 0)
        except ValueError:
            self.top.problems.append(
                TopProblem("CL821", Severity.ERROR, f"Cannot read [ atoms ] line '{' '.join(cols)}'.", path, lineno)
            )
            return
        charge = None
        if len(cols) > 6 and _is_number(cols[6]):
            charge = float(cols[6])
        mass = float(cols[7]) if len(cols) > 7 and _is_number(cols[7]) else None
        if charge is None:
            at = self.top.atomtypes.get(cols[1])
            charge = at.charge if at and at.charge is not None else 0.0
        self.current.atoms.append(Atom(nr, cols[1], resnr, cols[3], cols[4], charge, mass))


def _same_params(a: tuple[str, ...], b: tuple[str, ...]) -> bool:
    if len(a) != len(b):
        return False
    for x, y in zip(a, b):
        if _is_number(x) and _is_number(y):
            if abs(float(x) - float(y)) > 1e-6 * max(1.0, abs(float(x))):
                return False
        elif x != y:
            return False
    return True


def parse_topology(
    path: str | Path,
    defines: dict[str, str] | None = None,
    include_dirs: list[str] | None = None,
) -> Topology:
    top = Topology(path=str(path), defines=dict(defines or {}))
    top.gmx_top_dirs = gromacs.top_dirs()
    parser = _Parser(top, [str(Path(d)) for d in (include_dirs or [])])
    parser.parse_file(str(path))
    if not top.saw_system:
        top.problems.append(
            TopProblem("CL817", Severity.ERROR, "The topology has no [ system ] section.", str(path), None,
                       why="grompp needs [ system ] (a title) followed by [ molecules ].")
        )
    if not top.saw_molecules:
        top.problems.append(
            TopProblem("CL817", Severity.ERROR, "The topology has no [ molecules ] section.", str(path), None,
                       why="Without [ molecules ] grompp does not know which molecules, and how many, are in your system.")
        )
    return top
