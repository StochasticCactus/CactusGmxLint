# SPDX-License-Identifier: GPL-3.0-or-later
from pathlib import Path

from conftest import DATA, GOOD_CHARMM, by_rule, rules

from cactuslint.cli import main
from cactuslint.config import load_config
from cactuslint.findings import Severity
from cactuslint.rules.registry import find_rule

GOOD = DATA / "good"


def test_good_pipeline(lint):
    mdps = [str(GOOD / n) for n in ("em.mdp", "nvt.mdp", "npt.mdp", "charmm_md.mdp")]
    run, f = lint(None, mdps=mdps, forcefield="charmm36m")
    assert [c.stage for c in run.contexts] == ["em", "nvt", "npt", "production"]
    assert f == []


def test_pipeline_regenerated_velocities_and_ff_change(lint, tmp_path):
    md = GOOD_CHARMM.replace("continuation = yes", "gen-vel = yes\ngen-temp = 300").replace("rvdw = 1.2", "rvdw = 1.0")
    (tmp_path / "md.mdp").write_text(md)
    run, f = lint(None, mdps=[str(GOOD / "nvt.mdp"), str(tmp_path / "md.mdp")], forcefield="charmm36m")
    assert {"CL851", "CL854", "CL853"} <= rules(f)


def test_pipeline_order(lint, tmp_path):
    run, f = lint(None, mdps=[str(GOOD / "charmm_md.mdp"), str(GOOD / "nvt.mdp")], forcefield="charmm36m")
    assert "CL858" in rules(f)


def _windows(tmp_path, inits, k=1000, extra=""):
    paths = []
    for i, x in enumerate(inits):
        p = tmp_path / f"us_{i:02d}.mdp"
        p.write_text(GOOD_CHARMM + f"""
pull = yes
pull-ngroups = 2
pull-ncoords = 1
pull-group1-name = A
pull-group2-name = B
pull-coord1-type = umbrella
pull-coord1-geometry = distance
pull-coord1-groups = 1 2
pull-coord1-init = {x}
pull-coord1-k = {k}
""" + (extra if i == 3 else ""))
        paths.append(str(p))
    return paths


def test_umbrella_window_set(lint, tmp_path):
    paths = _windows(tmp_path, [0.5, 0.6, 0.7, 0.8, 1.2, 1.3], extra="nsteps = 100\n")
    _, f = lint(None, mdps=paths, forcefield="charmm36m", windows=True)
    assert "CL863" in rules(f)  # gap between 0.8 and 1.2
    assert "CL861" in rules(f)  # nsteps differs in one window
    assert "CL002" in rules(f)  # nsteps duplicated in that file


def test_umbrella_overlap_too_stiff(lint, tmp_path):
    paths = _windows(tmp_path, [0.5, 0.7, 0.9, 1.1], k=50000)
    _, f = lint(None, mdps=paths, forcefield="charmm36m", windows=True)
    assert any("overlap" in x.message for x in by_rule(f, "CL863"))


def test_rest2_temperatures(lint, tmp_path):
    a, b = tmp_path / "r0.mdp", tmp_path / "r1.mdp"
    a.write_text(GOOD_CHARMM)
    b.write_text(GOOD_CHARMM.replace("ref-t = 300", "ref-t = 310"))
    _, f = lint(None, mdps=[str(a), str(b)], forcefield="charmm36m", windows=True, sims=["rest2"])
    assert by_rule(f, "CL866")[0].severity is Severity.SILENT_ERROR


CFG = """
[ defaults ]
forcefield = charmm36m
sim = membrane

[ expect ]
ref-t = 310            ; body temperature
dt <= 0.002
pcoupl = c-rescale | parrinello-rahman
nstxout-compressed <= 2500 @warning

[ expect md*.mdp ]
gen-vel = no

[ allow ]
my-plugin-mode = fast | slow

[ rules ]
CL602 = off
berendsen-thermostat = error

[ stages ]
run_*.mdp = production
"""


def test_config_file(lint, tmp_path):
    cfg = tmp_path / "cactuslint.cfg"
    cfg.write_text(CFG)
    c = load_config(cfg, find_rule)
    assert c.forcefield == "charmm36m" and c.sims == ["membrane"]
    assert len(c.expectations) == 5 and not c.problems
    text = GOOD_CHARMM.replace("pcoupltype", "").replace("compressibility = 4.5e-5", "pcoupltype = semiisotropic\ncompressibility = 4.5e-5 4.5e-5").replace("ref-p = 1.0", "ref-p = 1.0 1.0")
    run, f = lint(text + "my-plugin-mode = fast\ntcoupl = berendsen\n", config_paths=[str(cfg)])
    exp = by_rule(f, "CL901")
    msgs = " ".join(x.message for x in exp)
    assert "ref-t" in msgs and "nstxout-compressed" in msgs
    assert any(x.severity is Severity.WARNING for x in exp)
    assert "CL001" not in rules(f)  # allowed key
    assert "CL602" not in rules(f)  # switched off
    assert by_rule(f, "CL301")[0].severity is Severity.ERROR
    assert by_rule(f, "CL901")[0].why == "body temperature" or any(x.why == "body temperature" for x in exp)


def test_config_discovery_and_bad_lines(tmp_path, capsys):
    (tmp_path / "cactuslint.cfg").write_text("[ expect ]\nref-t ~ 3\n[ rules ]\nCL999 = off\n")
    (tmp_path / "md.mdp").write_text(GOOD_CHARMM)
    code = main([str(tmp_path / "md.mdp"), "--ff", "charmm36m", "--color", "never"])
    out = capsys.readouterr().out
    assert "CL902" in out and code == 0


def test_cli_exit_codes_and_json(tmp_path, capsys):
    p = tmp_path / "md.mdp"
    p.write_text(GOOD_CHARMM)
    assert main(["-f", str(p), "--ff", "Charmm36M", "--no-config", "--color", "never"]) == 0
    p.write_text(GOOD_CHARMM + "nsteps = 10\n")
    assert main(["-f", str(p), "--ff", "charmm36m", "--no-config", "--format", "json"]) == 1
    out = capsys.readouterr().out
    assert '"CL002"' in out
    assert main(["-f", str(p), "--ff", "charmmXX", "--no-config"]) == 2
    assert main(["-f", str(tmp_path / "missing.mdp")]) == 2


def test_cli_fix(tmp_path, capsys):
    p = tmp_path / "md.mdp"
    p.write_text(GOOD_CHARMM.replace("DispCorr = no", "DispCorr = EnerPres").replace("vdw-modifier", "vdw-modifer"))
    main(["-f", str(p), "--ff", "charmm36m", "--no-config", "--fix", "--color", "never"])
    fixed = (tmp_path / "md.fixed.mdp").read_text()
    assert "DispCorr                = no" in fixed
    assert fixed.count("vdw-modifier") == 1
    assert "EnerPres" in p.read_text()  # original untouched
    out = capsys.readouterr().out
    assert "Still in md.fixed.mdp: nothing" in out


def test_cli_info_commands(capsys, tmp_path, monkeypatch):
    assert main(["--list-rules", "--color", "never"]) == 0
    assert main(["--list-ff", "--color", "never"]) == 0
    assert main(["--explain", "CL216", "--color", "never"]) == 0
    out = capsys.readouterr().out
    assert "CHARMM36m: expects DispCorr = no" in out
    monkeypatch.chdir(tmp_path)
    assert main(["--init"]) == 0
    assert Path(tmp_path / "cactuslint.cfg").read_text().startswith("; cactuslint.cfg")


def test_every_finding_has_registered_rule(lint, tmp_path):
    from cactuslint.rules.registry import RULES

    bad = (DATA.parent.parent / "examples" / "bad_md.mdp")
    _, f = lint(bad.read_text(), forcefield="charmm36m", sims=["membrane"])
    assert f and all(x.rule in RULES for x in f)
