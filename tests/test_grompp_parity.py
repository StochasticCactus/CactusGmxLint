# SPDX-License-Identifier: GPL-3.0-or-later
"""Behaviour pinned to what grompp/mdrun (GROMACS 2022.6) actually do.

Each case was checked against a real grompp run with -maxwarn 0 on a solvated
protein: ERROR means grompp refused the input (error, fatal error or a warning
that needs -maxwarn); no ERROR means grompp accepted it.
"""

from __future__ import annotations

import shutil

from conftest import DATA, GOOD_CHARMM, by_rule, rules

from cactuslint import residues
from cactuslint.findings import Severity
from cactuslint.groups import default_groups

N, W, E = Severity.NOTE, Severity.WARNING, Severity.ERROR
GMX = "2022.6"


def mdp(**changes):
    """GOOD_CHARMM with keys replaced (value None removes the key); extra keys are appended."""
    lines = []
    seen = set()
    for line in GOOD_CHARMM.strip().splitlines():
        key = line.split("=")[0].strip()
        if key in changes:
            seen.add(key)
            if changes[key] is not None:
                lines.append(f"{key} = {changes[key]}")
        else:
            lines.append(line)
    lines += [f"{k} = {v}" for k, v in changes.items() if k not in seen and v is not None]
    return "\n".join(lines) + "\n"


def levels(findings, rule):
    return [f.severity for f in by_rule(findings, rule)]


# ---- options grompp 2022 accepts -----------------------------------------------------------

def test_qmmm_no_is_fine_yes_is_an_error(lint):
    _, f = lint(mdp(QMMM="no"), forcefield="charmm36m", gmx_version=GMX)
    assert not {"CL001", "CL008"} & rules(f)
    _, f = lint(mdp(QMMM="yes"), forcefield="charmm36m", gmx_version=GMX)
    assert levels(f, "CL008") == [E]


def test_acceleration_groups_are_valid(lint):
    # grompp 2022.6 accepts them and mdrun applies the acceleration
    _, f = lint(mdp(**{"acc-grps": "Protein", "accelerate": "0.1 0 0"}), forcefield="charmm36m", gmx_version=GMX)
    assert not {"CL001", "CL008", "CL005"} & rules(f)
    _, f = lint(mdp(**{"acc-grps": "Protein", "accelerate": "0.1 0"}), forcefield="charmm36m", gmx_version=GMX)
    assert levels(f, "CL005") == [E]


def test_shake_sor_is_obsolete_not_unknown(lint):
    _, f = lint(mdp(**{"Shake-SOR": "no"}), forcefield="charmm36m", gmx_version=GMX)
    assert "CL001" not in rules(f)
    assert levels(f, "CL006") == [N]


def test_removed_options_depend_on_version(lint):
    _, f = lint(mdp(QMmethod="B3LYP"), forcefield="charmm36m", gmx_version="2021")
    assert "CL008" not in rules(f)
    _, f = lint(mdp(QMmethod="B3LYP"), forcefield="charmm36m", gmx_version=GMX)
    assert "CL008" in rules(f)


def test_vdwtype_switch_is_converted_not_refused(lint):
    _, f = lint(mdp(vdwtype="switch", **{"vdw-modifier": None}), forcefield="charmm36m", gmx_version=GMX)
    assert levels(f, "CL205") == [N]


def test_ref_t_zero_is_accepted_negative_is_not(lint):
    _, f = lint(mdp(**{"ref-t": "0"}), forcefield="charmm36m", gmx_version=GMX)
    assert levels(f, "CL316") == [W]
    _, f = lint(mdp(**{"ref-t": "-5"}), forcefield="charmm36m", gmx_version=GMX)
    assert levels(f, "CL316") == [E]


# ---- coupling integration steps (grompp: "For proper integration of ...") ------------------

def test_nose_hoover_tau_t_integration(lint):
    nh = {"tcoupl": "nose-hoover"}
    _, f = lint(mdp(**nh, **{"tau-t": "0.3"}), forcefield="charmm36m", gmx_version=GMX)
    assert levels(f, "CL305") == [E]  # 0.3 < 20 * 10 * 0.002
    _, f = lint(mdp(**nh, **{"tau-t": "0.4"}), forcefield="charmm36m", gmx_version=GMX)
    assert "CL305" not in rules(f)
    _, f = lint(mdp(**nh, **{"tau-t": "0.3", "nsttcouple": "1"}), forcefield="charmm36m", gmx_version=GMX)
    assert "CL305" not in rules(f)
    _, f = lint(mdp(**nh, **{"tau-t": "0.15", "dt": "0.001"}), forcefield="charmm36m", gmx_version=GMX)
    assert levels(f, "CL305") == [E]


def test_v_rescale_has_no_integration_limit(lint):
    _, f = lint(mdp(**{"tau-t": "0.01"}), forcefield="charmm36m", gmx_version=GMX)
    assert "CL305" not in rules(f)


def test_barostat_tau_p_integration(lint):
    _, f = lint(mdp(pcoupl="Parrinello-Rahman", **{"tau-p": "0.3"}), forcefield="charmm36m", gmx_version=GMX)
    assert levels(f, "CL305") == [E]
    _, f = lint(mdp(pcoupl="Parrinello-Rahman", **{"tau-p": "0.4"}), forcefield="charmm36m", gmx_version=GMX)
    assert "CL305" not in rules(f)
    _, f = lint(mdp(pcoupl="Parrinello-Rahman", **{"tau-p": "1", "nstpcouple": "50"}), forcefield="charmm36m", gmx_version=GMX)
    assert levels(f, "CL305") == [E]
    _, f = lint(mdp(**{"tau-p": "0.15"}), forcefield="charmm36m", gmx_version=GMX)  # C-rescale: 10 steps
    assert levels(f, "CL305") == [E]
    _, f = lint(mdp(**{"tau-p": "0.2"}), forcefield="charmm36m", gmx_version=GMX)
    assert "CL305" not in rules(f)
    _, f = lint(mdp(pcoupl="Parrinello-Rahman", **{"tau-p": None}), forcefield="charmm36m", gmx_version=GMX)
    assert "CL305" not in rules(f)  # 2022 default tau-p = 1


def test_negative_tau_t_uncouples_a_group(lint):
    _, f = lint(mdp(**{"tau-t": "-1"}), forcefield="charmm36m", gmx_version=GMX)
    assert levels(f, "CL319") == [E]


def test_berendsen_barostat_needs_maxwarn(lint):
    _, f = lint(mdp(pcoupl="berendsen"), name="npt.mdp", forcefield="charmm36m", gmx_version=GMX)
    assert levels(f, "CL302") == [E]


# ---- energy output intervals ------------------------------------------------------------

def test_nstenergy_multiple_of_nstcalcenergy(lint):
    _, f = lint(mdp(nstenergy="5000", nstcalcenergy="300"), forcefield="charmm36m", gmx_version=GMX)
    assert levels(f, "CL118") == [E]
    _, f = lint(mdp(nstenergy="50"), forcefield="charmm36m", gmx_version=GMX)  # nstcalcenergy lowered to 50
    assert "CL118" not in rules(f)
    _, f = lint(mdp(nstenergy="150"), forcefield="charmm36m", gmx_version=GMX)
    assert levels(f, "CL118") == [E]
    fep = {"free-energy": "yes", "init-lambda-state": "0", "fep-lambdas": "0 1", "nstenergy": "5000"}
    _, f = lint(mdp(**fep, nstdhdl="75"), forcefield="charmm36m", gmx_version=GMX)
    assert levels(f, "CL118") == [E]
    _, f = lint(mdp(**fep), forcefield="charmm36m", gmx_version=GMX)
    assert "CL118" not in rules(f)


# ---- center-of-mass motion -------------------------------------------------------------

def test_comm_mode_none(lint):
    _, f = lint(mdp(**{"comm-mode": "none"}), forcefield="charmm36m", gmx_version=GMX)
    assert levels(f, "CL117") == [E]
    _, f = lint(mdp(**{"comm-mode": "none", "nsteps": "10"}), forcefield="charmm36m", gmx_version=GMX)
    assert "CL117" not in rules(f)
    _, f = lint(mdp(**{"comm-mode": "none", "integrator": "sd"}), forcefield="charmm36m", gmx_version=GMX)
    assert "CL117" not in rules(f)
    _, f = lint(mdp(**{"comm-mode": "none", "define": "-DPOSRES", "refcoord-scaling": "com"}), name="npt.mdp",
                forcefield="charmm36m", gmx_version=GMX)
    assert "CL117" not in rules(f)


def test_comm_mode_angular_needs_maxwarn(lint):
    _, f = lint(mdp(**{"comm-mode": "angular"}), forcefield="charmm36m", gmx_version=GMX)
    assert levels(f, "CL113") == [E]


# ---- Verlet scheme: pbc and nstlist -------------------------------------------------------

def test_pbc_with_verlet(lint):
    _, f = lint(mdp(pbc="no", pcoupl="no"), forcefield="charmm36m", gmx_version=GMX)
    assert levels(f, "CL224") == [E]
    _, f = lint(mdp(pbc="xy", pcoupl="no"), forcefield="charmm36m", gmx_version=GMX)
    assert levels(f, "CL224") == [E]
    _, f = lint(mdp(pbc="xy", nwall="2", pcoupl="no"), forcefield="charmm36m", gmx_version=GMX)
    assert "CL224" not in rules(f)


def test_nstlist_must_be_positive(lint):
    _, f = lint(mdp(nstlist="0"), forcefield="charmm36m", gmx_version=GMX)
    assert levels(f, "CL225") == [E]
    _, f = lint("integrator = steep\nnstlist = 0\n", name="em.mdp", forcefield="charmm36m", gmx_version=GMX)
    assert levels(f, "CL225") == [E]


def test_freeze_dimensions_count(lint):
    _, f = lint(mdp(freezegrps="Protein"), forcefield="charmm36m", gmx_version=GMX)
    assert levels(f, "CL005") == [E]
    _, f = lint(mdp(freezegrps="Protein", freezedim="Y Y Y"), forcefield="charmm36m", gmx_version=GMX)
    assert "CL005" not in rules(f)


def test_gen_vel_with_continuation_is_an_error(lint):
    _, f = lint(mdp(**{"gen-vel": "yes"}), forcefield="charmm36m", gmx_version=GMX)
    assert levels(f, "CL108") == [E]


# ---- default groups (what grompp builds without -n) -----------------------------------------

RESTYPES_2022 = {"SOL": "Water", "TIP": "Water", "NA": "Ion", "CL": "Ion", "ALA": "Protein", "LYS": "Protein"}


def test_default_groups_charmm_ions_are_other():
    # CHARMM's SOD/CLA are not in residuetypes.dat: grompp makes 'Other', 'SOD', 'CLA' but no 'Ion'/'Water_and_ions'
    g = default_groups(["ALA", "SOL", "SOL", "SOD", "CLA"], ["CA", "OW", "OW", "SOD", "CLA"], RESTYPES_2022)
    assert {"Protein", "non-Protein", "Water", "SOL", "non-Water", "Other", "SOD", "CLA"} <= set(g.groups)
    assert "Ion" not in g.groups and "Water_and_ions" not in g.groups


def test_default_groups_amber_ions_have_no_per_name_groups():
    g = default_groups(["ALA", "SOL", "NA", "CL"], ["CA", "OW", "NA", "CL"], RESTYPES_2022)
    assert {"Ion", "Water_and_ions"} <= set(g.groups)
    assert "NA" not in g.groups and "CL" not in g.groups


def test_default_groups_water_is_always_sol():
    g = default_groups(["TIP", "TIP"], ["OW", "OW"], RESTYPES_2022)
    assert set(g.groups) == {"System", "Water", "SOL"}


def test_unknown_group_is_an_error_with_residuetypes(lint, system, monkeypatch):
    monkeypatch.setattr(residues, "installed_residuetypes", lambda: RESTYPES_2022)
    text = mdp(**{"tc-grps": "LIG Water_and_ions Solvent", "tau-t": "1 1 1", "ref-t": "300 300 300"})
    _, f = lint(text, forcefield="charmm36m", topology=str(system / "topol.top"), structure=str(system / "conf.gro"),
                detect_gromacs=True, gmx_version=GMX)
    assert levels(f, "CL815") == [E]  # only 'Solvent' is unknown


# ---- topology ------------------------------------------------------------------------------

def test_net_charge_with_pme(lint, system):
    top = system / "topol.top"
    top.write_text(top.read_text().replace("CL   1\n", ""))
    _, f = lint(GOOD_CHARMM, forcefield="charmm36m", topology=str(top), gmx_version=GMX)
    assert levels(f, "CL823") == [E]
    _, f = lint(mdp(coulombtype="reaction-field", rcoulomb="1.2"), forcefield="charmm36m", topology=str(top), gmx_version=GMX)
    assert "CL823" not in rules(f)


def test_banner_before_first_directive(lint, system, tmp_path):
    top = system / "topol.top"
    top.write_text("* my banner\n* second line\n" + top.read_text())
    _, f = lint(GOOD_CHARMM, forcefield="charmm36m", topology=str(top))
    assert levels(f, "CL821") == [N]  # once per file, only a note
    ff = tmp_path / "mine.ff"
    ff.mkdir()
    shutil.copy(DATA / "system" / "forcefield.itp", ff / "forcefield.itp")
    (ff / "forcefield.itp").write_text("****\n* shipped banner\n****\n" + (ff / "forcefield.itp").read_text())
    top2 = system / "topol_ff.top"  # a new path: topology files are cached by path within a process
    top2.write_text(top.read_text().replace('#include "forcefield.itp"', f'#include "{ff}/forcefield.itp"')
                    .replace("* my banner\n* second line\n", ""))
    _, f = lint(GOOD_CHARMM, forcefield="charmm36m", topology=str(top2))
    assert "CL821" not in rules(f)


def test_posres_macros(lint, system):
    files = dict(topology=str(system / "topol.top"), structure=str(system / "conf.gro"))
    base = GOOD_CHARMM + "refcoord-scaling = com\n"
    _, f = lint("define = -DPOSRES -DPOSRES_FC_BB=400\n" + base, name="npt.mdp", forcefield="charmm36m",
                gmx_version=GMX, **files)
    assert "CL810" not in rules(f)  # value macro: used by substitution (CHARMM-GUI style)
    _, f = lint("define = -DPOSRES -DPOSRE\n" + base, name="npt.mdp", forcefield="charmm36m", gmx_version=GMX, **files)
    assert levels(f, "CL810") == [E]
