# SPDX-License-Identifier: GPL-3.0-or-later
"""Read coordinate files: .gro (fixed columns, any precision) and basic .pdb."""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from pathlib import Path


@dataclass
class StructProblem:
    message: str
    line: int | None
    hint: str | None = None


@dataclass
class Structure:
    path: str
    title: str = ""
    natoms_declared: int | None = None
    resnr: list[int] = field(default_factory=list)
    resname: list[str] = field(default_factory=list)
    atomname: list[str] = field(default_factory=list)
    x: list[float] = field(default_factory=list)
    y: list[float] = field(default_factory=list)
    z: list[float] = field(default_factory=list)
    line_of_first_atom: int = 3
    # Box vectors a, b, c in nm.
    box: tuple[tuple[float, float, float], ...] | None = None
    problems: list[StructProblem] = field(default_factory=list)

    @property
    def natoms(self) -> int:
        return len(self.atomname)

    @property
    def name(self) -> str:
        return Path(self.path).name

    def file_line(self, index: int) -> int:
        """File line number of atom `index` (0-based)."""
        return self.line_of_first_atom + index

    def box_lengths(self) -> tuple[float, float, float] | None:
        if not self.box:
            return None
        return tuple(math.sqrt(sum(c * c for c in v)) for v in self.box)  # type: ignore[return-value]

    def max_cutoff(self, pbc: str = "xyz") -> float | None:
        """Largest cut-off GROMACS allows for this box (half the shortest box vector,
        and no larger than the smallest diagonal element)."""
        if not self.box:
            return None
        a, b, c = self.box
        vecs = [a, b] if pbc == "xy" else [a, b, c]
        diag = [a[0], b[1]] if pbc == "xy" else [a[0], b[1], c[2]]
        min_len2 = min(sum(x * x for x in v) for v in vecs)
        min_diag = min(diag)
        return math.sqrt(min(0.25 * min_len2, min_diag * min_diag))


def _gro_fields(line: str) -> tuple[float, float, float] | None:
    tail = line[20:]
    first = tail.find(".")
    if first < 0:
        return None
    second = tail.find(".", first + 1)
    if second < 0:
        return None
    width = second - first
    try:
        vals = [float(tail[i * width:(i + 1) * width]) for i in range(3)]
        return vals[0], vals[1], vals[2]
    except ValueError:
        parts = tail.split()
        if len(parts) >= 3:
            try:
                return float(parts[0]), float(parts[1]), float(parts[2])
            except ValueError:
                return None
    return None


def parse_gro(path: str | Path) -> Structure:
    p = Path(path)
    s = Structure(path=str(p))
    lines = p.read_text(encoding="utf-8", errors="replace").splitlines()
    if len(lines) < 3:
        s.problems.append(StructProblem("The .gro file is too short (needs a title, an atom count, atoms and a box line).", None))
        return s
    s.title = lines[0].strip()
    try:
        s.natoms_declared = int(lines[1].split()[0])
    except (ValueError, IndexError):
        s.problems.append(StructProblem(f"Line 2 should be the number of atoms, found '{lines[1].strip()}'.", 2))
        return s
    n = s.natoms_declared
    atom_lines = lines[2:2 + n]
    if len(atom_lines) < n:
        s.problems.append(
            StructProblem(
                f"The header says {n} atoms but the file only has {max(len(lines) - 3, 0)} atom lines.",
                2,
                hint="Fix the atom count on line 2 (or the file was cut off while copying).",
            )
        )
    bad_shown = 0
    for i, line in enumerate(atom_lines):
        lineno = i + 3
        if len(line) < 20:
            if bad_shown < 3:
                s.problems.append(StructProblem(f"Atom line too short: '{line.strip()}'.", lineno))
            bad_shown += 1
            continue
        try:
            resnr = int(line[0:5])
        except ValueError:
            resnr = 0
        xyz = _gro_fields(line)
        if xyz is None:
            if bad_shown < 3:
                s.problems.append(StructProblem(f"Cannot read coordinates: '{line.strip()}'.", lineno))
            bad_shown += 1
            continue
        s.resnr.append(resnr)
        s.resname.append(line[5:10].strip())
        s.atomname.append(line[10:15].strip())
        s.x.append(xyz[0])
        s.y.append(xyz[1])
        s.z.append(xyz[2])
    box_index = 2 + n
    if box_index < len(lines):
        parts = lines[box_index].split()
        try:
            vals = [float(v) for v in parts]
        except ValueError:
            vals = []
        if len(vals) == 3:
            s.box = ((vals[0], 0.0, 0.0), (0.0, vals[1], 0.0), (0.0, 0.0, vals[2]))
        elif len(vals) == 9:
            s.box = ((vals[0], vals[3], vals[4]), (vals[5], vals[1], vals[6]), (vals[7], vals[8], vals[2]))
        else:
            s.problems.append(
                StructProblem(
                    f"The last line should be the box (3 or 9 numbers), found '{lines[box_index].strip()}'.",
                    box_index + 1,
                    hint="Check the atom count on line 2: if it is too small, an atom line is read as the box.",
                )
            )
        extra = [ln for ln in lines[box_index + 1:] if ln.strip()]
        if extra:
            s.problems.append(
                StructProblem(
                    f"There are {len(extra)} non-empty line(s) after the box line.",
                    box_index + 2,
                    hint="The atom count on line 2 is probably too small.",
                )
            )
    else:
        s.problems.append(StructProblem("No box line at the end of the .gro file.", None))
    if s.box and any(s.box[i][i] <= 0 for i in range(3)):
        s.problems.append(StructProblem("The box has a zero or negative length.", len(lines)))
    return s


def parse_pdb(path: str | Path) -> Structure:
    p = Path(path)
    s = Structure(path=str(p))
    first = True
    for lineno, line in enumerate(p.read_text(encoding="utf-8", errors="replace").splitlines(), start=1):
        rec = line[:6].strip().upper()
        if rec == "CRYST1":
            try:
                a, b, c = (float(line[6:15]) / 10, float(line[15:24]) / 10, float(line[24:33]) / 10)
                al, be, ga = (math.radians(float(line[33:40])), math.radians(float(line[40:47])), math.radians(float(line[47:54])))
            except ValueError:
                continue
            bx = (b * math.cos(ga), b * math.sin(ga), 0.0)
            cx = c * math.cos(be)
            cy = c * (math.cos(al) - math.cos(be) * math.cos(ga)) / math.sin(ga)
            cz = math.sqrt(max(c * c - cx * cx - cy * cy, 0.0))
            s.box = ((a, 0.0, 0.0), bx, (cx, cy, cz))
        elif rec in ("ATOM", "HETATM"):
            if first:
                s.line_of_first_atom = lineno
                first = False
            try:
                x, y, z = float(line[30:38]) / 10, float(line[38:46]) / 10, float(line[46:54]) / 10
            except ValueError:
                s.problems.append(StructProblem(f"Cannot read coordinates: '{line.strip()}'.", lineno))
                continue
            s.atomname.append(line[12:16].strip())
            s.resname.append(line[17:21].strip())
            try:
                s.resnr.append(int(line[22:26]))
            except ValueError:
                s.resnr.append(0)
            s.x.append(x)
            s.y.append(y)
            s.z.append(z)
        elif rec in ("ENDMDL",):
            break
    s.natoms_declared = s.natoms
    return s


def parse_structure(path: str | Path) -> Structure:
    suffix = Path(path).suffix.lower()
    if suffix == ".pdb":
        return parse_pdb(path)
    return parse_gro(path)
