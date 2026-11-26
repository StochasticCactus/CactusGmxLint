# CactusLint roadmap 🌵

The plan is to **go deep on GROMACS first, then add more engines.** Everything
built for `.mdp` files (the data model, rules, force-field profiles, CLI and CI)
gets reused when AMBER and NAMD are added, so those become "just another parser
plus rules."

> **Status (v0.1.0):** GROMACS `.mdp`, `.top`, `.gro`/`.pdb` and `.ndx` checks are implemented: 152 rules, 5 force-field profiles, four colored levels, pipelines and window sets, a `cactuslint.cfg` project file and `--fix`. See the [README](README.md) and [docs/rules.md](docs/rules.md). Text output is the default; `--format json` and `--format github` exist, SARIF does not yet. The CLI uses grompp-style flags (`CactusLint -f md.mdp --ff charmm36m`) instead of a `check` subcommand, and the four levels are note / warning / error / silent error.

**MVP (v0.1) = GROMACS only, about 10 rules, 2–3 force-field profiles, a working
CLI.** Ship that before adding anything else.

---

## Phase 0: Project skeleton

- [x] Create a `src/` layout: `src/cactuslint/`, `tests/`, `pyproject.toml`
- [x] Use a standard build backend in `pyproject.toml` (**hatchling** or setuptools)
- [x] Add an `environment.yml` using the conda-forge channel, with Python, pytest, ruff and pre-commit
- [ ] Optionally, add an `environment-integration.yml` that also installs `gromacs` and `ambertools` for the real-program checks
- [x] Install into the env in editable mode: `pip install -e . --no-deps`
- [x] Set up `pytest`, with a first test that just imports the package
- [ ] Set up `ruff` (linting and formatting) and `pre-commit`
- [x] Add a GitHub Actions workflow using `conda-incubator/setup-miniconda` or `mamba-org/setup-micromamba` to test Python 3.10–3.13
- [x] Add an SPDX license header convention (`# SPDX-License-Identifier: GPL-3.0-or-later`) and a short `CONTRIBUTING.md`

> You'll learn: modern Python packaging. This phase looks boring, but it pays off for the rest of the project.

## Phase 1: Parse `.mdp` files

- [x] Read `key = value` lines and strip `;` comments
- [x] Normalize keys: `-` and `_` are equivalent, and keys are case-insensitive (`tau-t` == `tau_t`)
- [x] Handle values that hold several numbers (`tau_t = 0.1 0.1`, `ref_t = 300 300`)
- [x] Record the **line number** of each key so error messages can point to it
- [x] Detect duplicate keys, which GROMACS treats as an error
- [ ] Collect a set of real `.mdp` test files (your own, tutorials, published SI files) in `tests/data/good/` and `tests/data/bad/`

> You'll learn: parsing, test fixtures and edge cases. Keep it small: one function that returns a dict-like object.

## Phase 2: Core design (the most important phase)

- [x] A **`Finding`** class (dataclass): rule ID, severity (error / warning / info), message, file, line, suggested fix
- [x] A **`Rule`** interface: something that takes the parsed input and returns a list of `Finding`s
- [x] A **rule registry**, so new rules are picked up automatically (a decorator works well)
- [x] A rule ID scheme:
  - `CL1xx`: timestep and constraints
  - `CL2xx`: cutoffs and long-range interactions
  - `CL3xx`: thermostat and barostat
  - `CL4xx`: free energy / alchemical
- [ ] Decide whether rules read the raw engine keys or a **normalized, engine-independent model** (`dt_fs`, `rvdw_nm`, `thermostat="v-rescale"`, …). Recommended: the normalized model. It's more work now, but it saves rewriting every rule for AMBER and NAMD.
- [ ] Handle units in the normalized model: GROMACS uses nm/ps, AMBER and NAMD use Å, and AMBER uses ps while NAMD uses fs

> Sketch this on paper before you code. The rest of the project depends on it.

## Phase 3: Force-field profiles as data, not code

- [x] Define the profile format in YAML or TOML. Each requirement should carry a **literature/documentation citation**, because that citation is your credibility.
- [x] Write the first profiles:
  - [x] **CHARMM36(m):** rvdw 1.2, force-switch from 1.0, `DispCorr = no`, PME, h-bond constraints
  - [x] **AMBER ff14SB/ff19SB:** cutoff ≥ 0.8–1.0 nm, `DispCorr = EnerPres`, PME
  - [x] **OPLS-AA:** DispCorr, cutoffs
  - [x] **Martini 3:** reaction-field with ε_r = 15, cutoff 1.1, potential-shift, 20 fs timestep
  - [x] GROMOS (tricky: history of twin-range cutoffs and reaction-field), possibly later
- [x] The user chooses a profile with `--forcefield`. Auto-detection comes in Phase 9.

## Phase 4: First GROMACS rules (aim for about 10)

- [x] `dt > 1 fs` without `constraints = h-bonds`
- [x] `dt > 2 fs` without hydrogen mass repartitioning
- [x] Cutoffs and modifiers that don't match the chosen force field's profile
- [x] Wrong DispCorr for the chosen force field
- [x] Berendsen thermostat or barostat used in production
- [x] Parrinello-Rahman barostat without prior equilibration (suggest C-rescale)
- [x] `tc-grps` count not matching `tau_t` / `ref_t` counts
- [x] `tau_p` too small for the barostat
- [x] `gen_vel = yes` together with `continuation = yes`
- [x] Barostat present but `compressibility` missing
- [ ] Integration test: run `gmx grompp` on every file in `tests/data/good/` and check that it passes, and that CactusLint reports no findings for them

> Write the tests first: one input that triggers the rule and one that doesn't.

## Phase 5: CLI and CI integration → **v0.1 release (MVP)**

- [x] `cactuslint check FILE... --forcefield NAME`, using `argparse` or `typer`
- [x] Exit codes: 0 = clean, 1 = errors found, 2 = usage error
- [ ] Output formats: readable text, `--format json`, and `--format sarif` (SARIF makes findings appear inline in GitHub pull requests)
- [x] Inline suppression comments, e.g. `; cactuslint: disable=CL301`
- [x] Configuration in `pyproject.toml` / `cactuslint.toml` (default force field, ignored rules)
- [x] `cactuslint rules`, which lists all rules with explanations
- [ ] Publish to PyPI and tag v0.1.0

## Phase 6: Alchemical / free-energy checks (GROMACS)

- [x] All lambda vectors have the same length
- [x] `sc-alpha = 0` while decoupling van der Waals interactions (endpoint catastrophe)
- [x] Unusual `sc-power` / `sc-r-power` / `sc-sigma` values
- [x] `couple-moltype` set but `couple-lambda0/1` or `couple-intramol` inconsistent
- [x] `calc-lambda-neighbors` not set to -1 when MBAR is intended
- [ ] `nstdhdl` vs `nstcalcenergy` consistency
- [x] Electrostatics turned off before van der Waals in the lambda schedule

## Phase 7: AMBER (`mdin`)

- [ ] Parse with `f90nml`, since `mdin` uses Fortran namelist format
- [ ] Map AMBER keys onto the normalized model from Phase 2
- [ ] Rules: `dt` vs `ntc`/`ntf` (SHAKE), `cut`, `ntt`/`gamma_ln`, `barostat` choices
- [ ] TI/FEP rules: `icfe`, `ifsc`, `scalpha`/`scbeta`, `timask`/`scmask` consistency, `gti_*` options
- [ ] Note: hydrogen mass repartitioning is stored in the `prmtop`, not the `mdin`, so warn when `dt = 0.004` and it can't be verified

## Phase 8: NAMD config files

- [ ] Parse the Tcl-like `key value` syntax: `#` comments, case-insensitive keys, `set` variables
- [ ] Rules for CHARMM: `cutoff`/`switchdist`/`pairlistdist` ordering, `vdwForceSwitching on`, `rigidBonds all`
- [ ] Langevin settings and `LangevinPiston` settings
- [ ] Alchemical rules: `alchVdwShiftCoeff`, `alchElecLambdaStart`, `alchDecouple`

## Phase 9: Smarter checks

- [x] Auto-detect the force field from the `.top` file (`#include "charmm36.ff/forcefield.itp"`)
- [x] Rules that look at several files together (`.mdp` + `.top` + `.gro`/`.pdb`)
- [x] Recognize protocol stages (minimization / NVT / NPT / production) and relax rules per stage
- [x] Version awareness: a warning about something deprecated only applies from the version that deprecated it

## Phase 10: Documentation and adoption

- [ ] A documentation site with MkDocs, including **one page per rule** (why it matters, a citation, how to fix it)
- [ ] A ready-made `pre-commit` hook
- [ ] A reusable GitHub Action (`uses: StochasticCactus/cactuslint-action@v1`)
- [ ] A test corpus of published, known-good inputs, to catch false positives
- [ ] Publish on **conda-forge** by submitting a recipe to `conda-forge/staged-recipes` after the PyPI release
- [ ] A short paper (JOSS fits this kind of tool well)

## Future

- [ ] ORCA MM / QM/MM inputs (the `%mm` and `%qmmm` blocks)
- [ ] OpenMM Python scripts, which are harder because the settings are code
- [ ] An editor integration (Language Server Protocol)

---

## Where to start

1. Phase 0: get `pytest` running in CI with a green check mark.
2. Collect 5–10 `.mdp` files you trust, plus a few broken ones.
3. Write the `.mdp` parser using tests first.
4. Then stop and design Phase 2 on paper before writing any rules.

## Suggested repository layout

```
environment.yml
pyproject.toml
src/cactuslint/
    parsers/      mdp.py, amber.py, namd.py
    model.py      the normalized settings model
    findings.py   Finding, Severity
    rules/        timestep.py, cutoffs.py, thermostat.py, fep.py
    profiles/     charmm36.toml, amber_ff14sb.toml, ...
    cli.py
tests/
    data/         good/ and bad/ example inputs
```
