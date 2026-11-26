# SPDX-License-Identifier: GPL-3.0-or-later
from conftest import GOOD_CHARMM, by_rule, rules

from cactuslint.findings import Severity


def files(system):
    return dict(topology=str(system / "topol.top"), structure=str(system / "conf.gro"))


def test_clean_system(lint, system):
    _, f = lint(GOOD_CHARMM, forcefield="charmm36m", **files(system))
    assert f == []


def test_forcefield_detected_from_defaults(lint, system):
    run, _ = lint(GOOD_CHARMM, **files(system))
    # The test force field has CHARMM-style [ defaults ] (comb-rule 2, fudge 1.0/1.0).
    assert run.ff is not None and run.ff.id == "charmm36m"


def test_forcefield_mismatch(lint, system):
    _, f = lint(GOOD_CHARMM, forcefield="amber", **files(system))
    assert by_rule(f, "CL809")[0].severity is Severity.SILENT_ERROR


def test_atom_count_mismatch(lint, system):
    top = system / "topol.top"
    top.write_text(top.read_text().replace("SOL  3", "SOL  4"))
    _, f = lint(GOOD_CHARMM, forcefield="charmm36m", **files(system))
    c = by_rule(f, "CL802")
    assert c and "SOL 3" in (c[0].hint or "")


def test_molecule_order(lint, system):
    top = system / "topol.top"
    top.write_text(top.read_text().replace("NA   1\nCL   1", "CL   1\nNA   1"))
    _, f = lint(GOOD_CHARMM, forcefield="charmm36m", **files(system))
    assert "CL803" in rules(f)


def test_missing_include_and_undefined_molecule(lint, system):
    top = system / "topol.top"
    top.write_text(top.read_text().replace('#include "lig.itp"', '#include "ligand.itp"'))
    _, f = lint(GOOD_CHARMM, forcefield="charmm36m", **files(system))
    assert {"CL801", "CL805"} <= rules(f)


def test_second_defaults_and_atomtypes_order(lint, system):
    lig = system / "lig.itp"
    lig.write_text("[ defaults ]\n1 2 yes 0.5 0.8333\n\n" + lig.read_text())
    top = system / "topol.top"
    top.write_text(top.read_text() + "")
    _, f = lint(GOOD_CHARMM, forcefield="charmm36m", **files(system))
    assert "CL813" in rules(f)


def test_atomtype_after_moleculetype(lint, system):
    top = system / "topol.top"
    top.write_text(top.read_text().replace("[ system ]", "[ atomtypes ]\n XX 6 12.0 0.0 A 0.3 0.4\n\n[ system ]"))
    _, f = lint(GOOD_CHARMM, forcefield="charmm36m", **files(system))
    assert "CL813" in rules(f)


def test_non_integer_charge(lint, system):
    lig = system / "lig.itp"
    lig.write_text(lig.read_text().replace("-0.27", "-0.20"))
    _, f = lint(GOOD_CHARMM, forcefield="charmm36m", **files(system))
    assert "CL807" in rules(f)


def test_posres_out_of_bounds(lint, system):
    (system / "posre_lig.itp").write_text("[ position_restraints ]\n  1 1 1000 1000 1000\n  9 1 1000 1000 1000\n")
    _, f = lint("define = -DPOSRES\n" + GOOD_CHARMM + "refcoord-scaling = com\n", name="npt.mdp", forcefield="charmm36m", **files(system))
    assert "CL812" in rules(f)
    # Without -DPOSRES the file is not included, so no error.
    _, f = lint(GOOD_CHARMM, forcefield="charmm36m", **files(system))
    assert "CL812" not in rules(f)


def test_posres_in_production(lint, system):
    _, f = lint("define = -DPOSRES\n" + GOOD_CHARMM + "refcoord-scaling = com\n", forcefield="charmm36m", **files(system))
    assert "CL811" in rules(f)


def test_posres_macro_unused(lint, system):
    _, f = lint("define = -DPOSRES_FC_BB=400\n" + GOOD_CHARMM + "refcoord-scaling = com\n", name="npt.mdp",
                forcefield="charmm36m", **files(system))
    assert "CL810" in rules(f)


def test_groups_default_and_index(lint, system):
    text = GOOD_CHARMM.replace("tc-grps = System", "tc-grps = Protein Non-Protein").replace("tau-t = 1.0", "tau-t = 1.0 1.0").replace("ref-t = 300", "ref-t = 300 300")
    _, f = lint(text, forcefield="charmm36m", **files(system))
    g = by_rule(f, "CL815")
    assert g and g[0].severity is Severity.WARNING  # default groups guessed without residuetypes.dat: a warning
    _, f = lint(text, forcefield="charmm36m", index=str(system / "index.ndx"), **files(system))
    assert by_rule(f, "CL815")[0].severity is Severity.ERROR


def test_tc_coverage(lint, system):
    text = GOOD_CHARMM.replace("tc-grps = System", "tc-grps = LIG SOL").replace("tau-t = 1.0", "tau-t = 1.0 1.0").replace("ref-t = 300", "ref-t = 300 300")
    _, f = lint(text, forcefield="charmm36m", **files(system))
    assert "CL816" in rules(f)


def test_box_too_small(lint, system):
    gro = system / "conf.gro"
    gro.write_text(gro.read_text().replace("   3.00000   3.00000   3.00000", "   2.00000   2.00000   2.00000"))
    _, f = lint(GOOD_CHARMM, forcefield="charmm36m", **files(system))
    assert "CL222" in rules(f)


def test_gro_atom_count_line(lint, system):
    gro = system / "conf.gro"
    lines = gro.read_text().splitlines()
    lines[1] = "   14"
    gro.write_text("\n".join(lines) + "\n")
    _, f = lint(GOOD_CHARMM, forcefield="charmm36m", **files(system))
    assert "CL819" in rules(f)


def test_topology_only(lint, system):
    run, f = lint(None, forcefield="charmm36m", **files(system))
    assert f == []
