# SPDX-License-Identifier: GPL-3.0-or-later
"""Finding the local GROMACS installation (version and share/top directory)."""

from __future__ import annotations

import functools
import os
import re
import shutil
import subprocess
from pathlib import Path

LATEST = (2025, 0)
_EXES = ("gmx", "gmx_mpi", "gmx_d", "gmx_mpi_d")


def parse_version(text: str) -> tuple[int, int] | None:
    m = re.search(r"(\d{4}|\d+)(?:\.(\d+))?", text)
    if not m:
        return None
    return (int(m.group(1)), int(m.group(2) or 0))


def format_version(v: tuple[int, int]) -> str:
    return f"{v[0]}.{v[1]}" if v[1] else f"{v[0]}"


@functools.lru_cache(maxsize=1)
def detect_version() -> tuple[tuple[int, int], str] | None:
    """(version, executable) of the first gmx found on PATH, or None."""
    for exe in _EXES:
        path = shutil.which(exe)
        if not path:
            continue
        try:
            out = subprocess.run(
                [path, "-quiet", "--version"],
                capture_output=True,
                text=True,
                timeout=10,
            )
        except (OSError, subprocess.SubprocessError):
            continue
        m = re.search(r"GROMACS version:\s*(\S+)", out.stdout + out.stderr)
        if m:
            v = parse_version(m.group(1))
            if v:
                return v, exe
    return None


@functools.lru_cache(maxsize=1)
def top_dirs() -> tuple[str, ...]:
    """Directories where grompp looks for force fields (share/gromacs/top)."""
    candidates: list[Path] = []
    for item in os.environ.get("GMXLIB", "").split(os.pathsep):
        if item:
            candidates.append(Path(item))
    gmxdata = os.environ.get("GMXDATA")
    if gmxdata:
        candidates.append(Path(gmxdata) / "top")
    for exe in _EXES:
        found = shutil.which(exe)
        if found:
            root = Path(found).resolve().parent.parent
            candidates.append(root / "share" / "gromacs" / "top")
    conda = os.environ.get("CONDA_PREFIX")
    if conda:
        candidates.append(Path(conda) / "share" / "gromacs" / "top")
    candidates += [
        Path("/usr/share/gromacs/top"),
        Path("/usr/local/gromacs/share/gromacs/top"),
        Path("/usr/local/share/gromacs/top"),
        Path("/opt/gromacs/share/gromacs/top"),
    ]
    seen: list[str] = []
    for c in candidates:
        try:
            if c.is_dir() and str(c) not in seen:
                seen.append(str(c))
        except OSError:
            continue
    return tuple(seen)
