# SPDX-License-Identifier: GPL-3.0-or-later
from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from cactuslint.lint import Options, run_lint

DATA = Path(__file__).parent / "data"

GOOD_CHARMM = """
integrator = md
dt = 0.002
nsteps = 500000
nstxout-compressed = 5000
cutoff-scheme = Verlet
coulombtype = PME
rcoulomb = 1.2
vdwtype = cut-off
vdw-modifier = force-switch
rvdw-switch = 1.0
rvdw = 1.2
DispCorr = no
tcoupl = v-rescale
tc-grps = System
tau-t = 1.0
ref-t = 300
pcoupl = C-rescale
tau-p = 5.0
ref-p = 1.0
compressibility = 4.5e-5
constraints = h-bonds
continuation = yes
"""


@pytest.fixture
def system(tmp_path):
    """A copy of the small test system in a temporary folder."""
    dest = tmp_path / "system"
    shutil.copytree(DATA / "system", dest)
    return dest


@pytest.fixture
def lint(tmp_path):
    """lint(mdp_text, name='md.mdp', **options) -> (run, findings)"""

    def _lint(text: str | None = None, name: str = "md.mdp", extra: dict[str, str] | None = None, **kw):
        mdps = []
        if text is not None:
            path = tmp_path / name
            path.write_text(text)
            mdps.append(str(path))
        for fname, content in (extra or {}).items():
            p = tmp_path / fname
            p.write_text(content)
            if fname.endswith(".mdp"):
                mdps.append(str(p))
        kw.setdefault("no_config", "config_paths" not in kw)
        kw.setdefault("detect_gromacs", False)
        opts = Options(mdps=kw.pop("mdps", mdps), **kw)
        return run_lint(opts)

    return _lint


def rules(findings):
    return {f.rule for f in findings}


def by_rule(findings, rule):
    return [f for f in findings if f.rule == rule]
