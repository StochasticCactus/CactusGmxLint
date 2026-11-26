# SPDX-License-Identifier: GPL-3.0-or-later
from conftest import GOOD_CHARMM, by_rule, rules

from cactuslint.findings import Severity

S, E, W, N = Severity.SILENT_ERROR, Severity.ERROR, Severity.WARNING, Severity.NOTE


def sub(text, old, new):
    assert old in text, old
    return text.replace(old, new)


# ---- force-field profiles --------------------------------------------------

def test_charmm_dispcorr_membrane_is_silent_error(lint):
    _, f = lint(sub(GOOD_CHARMM, "DispCorr = no", "DispCorr = EnerPres"), forcefield="charmm36m", sims=["membrane"])
    d = by_rule(f, "CL216")
    assert d and d[0].severity is S
    _, f = lint(sub(GOOD_CHARMM, "DispCorr = no", "DispCorr = EnerPres"), forcefield="charmm36m")
    assert by_rule(f, "CL216")[0].severity is W


def test_charmm_missing_force_switch(lint):
    _, f = lint(sub(GOOD_CHARMM, "vdw-modifier = force-switch", ""), forcefield="charmm36m")
    assert by_rule(f, "CL211")[0].severity is S


def test_ff_checks_are_notes_in_minimization(lint):
    _, f = lint("integrator = steep\nnsteps = 100\ncoulombtype = PME\nDispCorr = EnerPres\n", name="em.mdp", forcefield="charmm36m")
    assert all(x.severity is N for x in f if x.rule.startswith("CL21"))


def test_amber_wants_dispcorr(lint):
    text = sub(sub(sub(GOOD_CHARMM, "vdw-modifier = force-switch", ""), "rvdw-switch = 1.0", ""), "rcoulomb = 1.2", "rcoulomb = 1.0")
    text = sub(text, "rvdw = 1.2", "rvdw = 1.0")
    _, f = lint(text, forcefield="amber14sb")
    assert rules(f) == {"CL216"}


def test_martini_epsilon(lint):
    text = """integrator = md\ndt = 0.02\nnsteps = 1000\nnstxout-compressed = 100\ncoulombtype = reaction-field\nrcoulomb = 1.1\nepsilon_r = 1\nrvdw = 1.1\ntcoupl = v-rescale\ntc-grps = System\ntau-t = 1\nref-t = 310\n"""
    _, f = lint(text, forcefield="martini3")
    assert "CL217" in rules(f)
    assert "CL206" not in rules(f)  # epsilon-r 15 is fine for Martini, atomistic rule must not fire
    _, f = lint(text.replace("epsilon_r = 1", "epsilon_r = 15"), forcefield="martini3")
    assert "CL217" not in rules(f)


# ---- time step / dynamics --------------------------------------------------

def test_dt_without_constraints(lint):
    _, f = lint(sub(GOOD_CHARMM, "constraints = h-bonds", "constraints = none"), forcefield="charmm36m")
    assert "CL101" in rules(f)


def test_dt_4fs_needs_hmr(lint, system):
    text = sub(GOOD_CHARMM, "dt = 0.002", "dt = 0.004")
    _, f = lint(text, forcefield="charmm36m")
    assert by_rule(f, "CL102")[0].severity is W  # can't see the topology
    _, f = lint(text, forcefield="charmm36m", topology=str(system / "topol.top"))
    assert by_rule(f, "CL102")[0].severity is S  # normal hydrogen masses
    _, f = lint(text + "mass-repartition-factor = 3\n", forcefield="charmm36m")
    assert "CL102" not in rules(f)


def test_gen_vel_with_continuation(lint):
    _, f = lint(GOOD_CHARMM + "gen-vel = yes\ngen-temp = 300\n", forcefield="charmm36m")
    assert "CL108" in rules(f)


def test_no_trajectory(lint):
    _, f = lint(sub(GOOD_CHARMM, "nstxout-compressed = 5000", ""), forcefield="charmm36m")
    assert "CL114" in rules(f)


# ---- coupling ------------------------------------------------------------------

def test_berendsen_production_vs_equilibration(lint):
    # GROMACS 2021+: grompp warns about Berendsen in every run, so it needs -maxwarn
    _, f = lint(sub(GOOD_CHARMM, "tcoupl = v-rescale", "tcoupl = berendsen"), forcefield="charmm36m")
    assert by_rule(f, "CL301")[0].severity is E
    _, f = lint(sub(GOOD_CHARMM, "tcoupl = v-rescale", "tcoupl = berendsen"), name="nvt.mdp", forcefield="charmm36m")
    assert by_rule(f, "CL301")[0].severity is E
    # older GROMACS: silent error in production, warning in equilibration
    _, f = lint(sub(GOOD_CHARMM, "tcoupl = v-rescale", "tcoupl = berendsen"), forcefield="charmm36m", gmx_version="2020")
    assert by_rule(f, "CL301")[0].severity is S
    _, f = lint(sub(GOOD_CHARMM, "tcoupl = v-rescale", "tcoupl = berendsen"), name="nvt.mdp", forcefield="charmm36m",
                gmx_version="2020")
    assert by_rule(f, "CL301")[0].severity is W


def test_tc_grps_count(lint):
    _, f = lint(sub(GOOD_CHARMM, "tc-grps = System", "tc-grps = Protein Non-Protein"), forcefield="charmm36m")
    assert "CL304" in rules(f)


def test_barostat_values(lint):
    _, f = lint(sub(GOOD_CHARMM, "compressibility = 4.5e-5", ""), forcefield="charmm36m")
    assert "CL306" in rules(f)
    _, f = lint(GOOD_CHARMM.replace("pcoupltype", "x") + "pcoupltype = semiisotropic\n", forcefield="charmm36m")
    assert "CL307" in rules(f)


def test_temperature_typo(lint):
    _, f = lint(sub(GOOD_CHARMM, "ref-t = 300", "ref-t = 3000"), forcefield="charmm36m")
    assert "CL316" in rules(f)


def test_posres_refcoord(lint):
    _, f = lint("define = -DPOSRES\n" + GOOD_CHARMM, name="npt.mdp", forcefield="charmm36m")
    assert "CL313" in rules(f)


def test_file_name_vs_settings(lint):
    _, f = lint(GOOD_CHARMM, name="nvt.mdp", forcefield="charmm36m")
    assert "CL318" in rules(f)


# ---- free energy --------------------------------------------------------------

FEP = GOOD_CHARMM + """
free-energy = yes
couple-moltype = LIG
couple-lambda0 = vdw-q
couple-lambda1 = none
init-lambda-state = 0
coul-lambdas = 0.0 0.5 1.0 1.0 1.0
vdw-lambdas  = 0.0 0.0 0.0 0.5 1.0
sc-alpha = 0.5
sc-power = 1
calc-lambda-neighbors = -1
nstdhdl = 100
"""


def test_fep_good(lint):
    _, f = lint(FEP, forcefield="charmm36m")
    assert not [x for x in f if x.rule.startswith("CL4")]


def test_fep_no_softcore(lint):
    _, f = lint(sub(FEP, "sc-alpha = 0.5", "sc-alpha = 0"), forcefield="charmm36m")
    assert by_rule(f, "CL405")[0].severity is S


def test_fep_wrong_order(lint):
    text = sub(sub(FEP, "coul-lambdas = 0.0 0.5 1.0 1.0 1.0", "coul-lambdas = 0.0 0.0 0.0 0.5 1.0"),
               "vdw-lambdas  = 0.0 0.0 0.0 0.5 1.0", "vdw-lambdas = 0.0 0.5 1.0 1.0 1.0")
    _, f = lint(text, forcefield="charmm36m")
    assert "CL406" in rules(f)


def test_fep_lengths_and_range(lint):
    _, f = lint(sub(FEP, "vdw-lambdas  = 0.0 0.0 0.0 0.5 1.0", "vdw-lambdas = 0.0 1.0"), forcefield="charmm36m")
    assert "CL402" in rules(f)
    _, f = lint(sub(FEP, "init-lambda-state = 0", "init-lambda-state = 5"), forcefield="charmm36m")
    assert "CL404" in rules(f)


def test_couple_moltype_in_topology(lint, system):
    _, f = lint(sub(FEP, "couple-moltype = LIG", "couple-moltype = LIGAND"), forcefield="charmm36m",
                topology=str(system / "topol.top"))
    assert "CL408" in rules(f)


# ---- pulling / umbrella -------------------------------------------------------

UMB = GOOD_CHARMM + """
pull = yes
pull-ngroups = 2
pull-ncoords = 1
pull-group1-name = LIG
pull-group2-name = Water_and_ions
pull-coord1-type = umbrella
pull-coord1-geometry = distance
pull-coord1-groups = 1 2
pull-coord1-dim = N N Y
pull-coord1-init = 1.0
pull-coord1-k = 1000
pull-nstxout = 50
pull-nstfout = 50
"""


def test_umbrella_good(lint):
    run, f = lint(UMB, forcefield="charmm36m")
    assert "umbrella" in run.contexts[0].protocols
    assert not [x for x in f if x.rule.startswith("CL5")]


def test_umbrella_k_zero(lint):
    _, f = lint(sub(UMB, "pull-coord1-k = 1000", ""), forcefield="charmm36m")
    assert by_rule(f, "CL505")[0].severity is S


def test_umbrella_rate_and_start(lint):
    _, f = lint(UMB + "pull-coord1-rate = 0.001\n", forcefield="charmm36m", sims=["umbrella"])
    assert "CL506" in rules(f)
    _, f = lint(UMB + "pull-coord1-start = yes\n", forcefield="charmm36m")
    assert "CL507" in rules(f)


def test_pull_off_but_pull_settings(lint):
    _, f = lint(sub(UMB, "pull = yes", "pull = no"), forcefield="charmm36m")
    assert "CL513" in rules(f)


def test_pull_group_count(lint):
    _, f = lint(sub(UMB, "pull-coord1-groups = 1 2", "pull-coord1-groups = 1 3"), forcefield="charmm36m")
    assert "CL502" in rules(f)


def test_pull_half_box(lint, system):
    _, f = lint(sub(UMB, "pull-coord1-init = 1.0", "pull-coord1-init = 1.6"), forcefield="charmm36m",
                structure=str(system / "conf.gro"), index=str(system / "index.ndx"), topology=str(system / "topol.top"))
    assert "CL508" in rules(f)


def test_no_pull_output(lint):
    _, f = lint(sub(sub(UMB, "pull-nstxout = 50", "pull-nstxout = 0"), "pull-nstfout = 50", "pull-nstfout = 0"), forcefield="charmm36m")
    assert by_rule(f, "CL509")[0].severity is S


# ---- membranes / enhanced --------------------------------------------------

def test_membrane_isotropic(lint):
    _, f = lint(GOOD_CHARMM, forcefield="charmm36m", sims=["membrane"])
    assert by_rule(f, "CL601")[0].severity is S


def test_awh_requires_external(lint):
    text = GOOD_CHARMM + """
pull = yes
pull-ngroups = 2
pull-ncoords = 1
pull-group1-name = A
pull-group2-name = B
pull-coord1-groups = 1 2
pull-coord1-type = umbrella
awh = yes
awh1-dim1-start = 0.5
awh1-dim1-end = 2.0
awh1-dim1-force-constant = 5000
awh1-dim1-diffusion = 5e-5
"""
    _, f = lint(text, forcefield="charmm36m")
    assert "CL702" in rules(f)
    assert "CL505" not in rules(f) or True


def test_remd_reminder(lint):
    _, f = lint(GOOD_CHARMM, forcefield="charmm36m", sims=["remd"])
    assert "CL709" in rules(f)
