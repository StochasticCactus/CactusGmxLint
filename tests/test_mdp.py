# SPDX-License-Identifier: GPL-3.0-or-later
from conftest import GOOD_CHARMM, by_rule, rules

from cactuslint.findings import Severity
from cactuslint.mdp import parse_mdp_text, schema


def test_parser_normalizes_keys_and_defaults():
    m = parse_mdp_text("TC_GRPS = Protein SOL\nref_t = 300 300 ; comment\ntcoupl = V_rescale\n")
    assert m.words("tc-grps") == ["Protein", "SOL"]
    assert m.reals("ref-t") == [300.0, 300.0]
    assert m.enum("tcoupl") == "v-rescale"
    assert m.real("rvdw") == 1.0  # GROMACS default
    assert m.enum("DispCorr") == "no"
    assert m.entry("ref-t").comment == "comment"


def test_inline_suppression():
    m = parse_mdp_text("tcoupl = berendsen ; cactuslint: disable=CL301\n; cactuslint: disable-file=CL216\n")
    assert m.is_suppressed("CL301", 1)
    assert not m.is_suppressed("CL301", 2)
    assert m.is_suppressed("CL216", None)


def test_suggestions():
    assert schema.suggest("vdw-modifer") == "vdw-modifier"
    assert schema.suggest("pull-coord2-geometr") == "pull-coord2-geometry"
    assert schema.lookup("pull-coord12-kB").name == "pull-coord12-kB"
    assert schema.lookup("vdw_type").name == "vdwtype"


def test_good_charmm_is_clean(lint):
    _, findings = lint(GOOD_CHARMM, forcefield="charmm36m")
    assert findings == []


def test_unknown_key_typo(lint):
    _, f = lint(GOOD_CHARMM + "tcoupl_typ = no\n", forcefield="charmm36m")
    found = by_rule(f, "CL001")
    assert found and "tcoupl_typ" in found[0].message


def test_duplicate_key(lint):
    _, f = lint(GOOD_CHARMM + "ref_t = 310\n", forcefield="charmm36m")
    assert "CL002" in rules(f)


def test_invalid_choice_and_numbers(lint):
    _, f = lint("integrator = md\ntcoupl = v-rescaling\nnsteps = 5e6\ndt = 0,002\n")
    assert "CL003" in rules(f)
    numbers = by_rule(f, "CL004")
    assert len(numbers) == 2
    assert any(fx.value == "5000000" for x in numbers for fx in x.fixes)


def test_obsolete_and_renamed(lint):
    _, f = lint("title = x\nnstxtcout = 1000\n")
    assert {"CL006", "CL007"} <= rules(f)


def test_removed_group_scheme(lint):
    _, f = lint("cutoff-scheme = group\n")
    assert "CL201" in rules(f)


def test_version_gate(lint):
    _, f = lint("pcoupl = C-rescale\n", gmx_version="2020.6")
    assert "CL009" in rules(f)
    _, f = lint("pcoupl = C-rescale\n", gmx_version="2021")
    assert "CL009" not in rules(f)


def test_malformed_line(lint):
    _, f = lint("integrator md\n")
    assert "CL010" in rules(f)


def test_suppression_applies(lint):
    _, f = lint(GOOD_CHARMM.replace("DispCorr = no", "DispCorr = EnerPres ; cactuslint: disable=CL216"), forcefield="charmm36m")
    assert "CL216" not in rules(f)


def test_levels_parse():
    assert Severity.parse("silent") is Severity.SILENT_ERROR
    assert Severity.parse("Warning") is Severity.WARNING
