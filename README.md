# CactusLint 🌵

A prickly linter for GROMACS simulation inputs: `.mdp` files, topologies, structures and index files.

CactusLint checks your inputs **before** you burn CPU hours on them: cut-offs and
dispersion correction against the force field, time step versus constraints,
thermostats and barostats, free-energy soft-core settings, umbrella windows,
membranes, and whether your topology really matches your structure. Tools like
[physical_validation](https://github.com/shirtsgroup/physical_validation)
check simulation *outputs*; CactusLint checks the *inputs*.

It is built to make mistakes hard to miss: every level has its own color **and**
symbol, each finding is its own well-spaced block, the most dangerous ones come
first, and the same problem repeated 63 times is shown once with `×63`.

```text
  ▌  ◆ SILENT ERROR   CL216  line 23
  ▌ DispCorr = EnerPres, but CHARMM36m expects DispCorr = no.
  ▌ Fix  DispCorr = no
  ▌ Why  CHARMM36 lipids were fitted without a long-range dispersion correction ...
```

## The four levels

| Level | Color | Meaning |
|---|---|---|
| ● **NOTE** | cyan | Something to pay attention to. |
| ▲ **WARNING** | yellow | A potential error: it may or may not cause artifacts (like grompp warnings). |
| ✖ **ERROR** | white on red | grompp will refuse this (or needs `-maxwarn`). |
| ◆ **SILENT ERROR** | white on magenta | grompp accepts this, but the results will be wrong (or the run fails later). |

Green only ever means "all clear". Colors turn off automatically when the output
is not a terminal, or with `--color never` / `NO_COLOR=1`.

## Install

```bash
pip install git+https://github.com/StochasticCactus/CactusLint.git
```

or, from a clone, for development:

```bash
pip install -e ".[dev]"
```

Python 3.10 or newer, no other dependencies. Both `CactusLint` and `cactuslint` work as the command.

## Use

The flags are the same as grompp's, so the command reads like the one you already type:

```bash
CactusLint -f md.mdp --ff charmm36m
```

Check a whole system: topology, structure and index file too:

```bash
CactusLint -f md.mdp -p topol.top -c conf.gro -n index.ndx
```

Check a whole pipeline. Files given in run order are compared stage to stage:

```bash
CactusLint -f em.mdp nvt.mdp npt.mdp md.mdp -p topol.top -c conf.gro
```

Check a set of umbrella or lambda windows, or replicas (they should differ only where expected):

```bash
CactusLint -f windows/us_*.mdp --windows
```

Write a fixed copy (`md.fixed.mdp`, every changed line commented; your file is not touched):

```bash
CactusLint -f md.mdp --ff charmm36m --fix
```

Files can also be given without flags; the type comes from the extension:
`CactusLint md.mdp topol.top conf.gro`.

| Option | What it does |
|---|---|
| `--ff NAME` | Force field: `charmm36m`, `amber`, `opls`, `martini3`, `gromos` (spelling is forgiving: `Charmm36M`, `amber99sb-ildn`, `OPLS-AA/M`). Detected from the topology if not given. A path to your own `.toml` profile also works. |
| `--sim TYPE` | Simulation type(s): `umbrella`, `pull`, `fep`, `membrane`, `remd`, `rest2`, `metad`, `awh`. Most are detected automatically (pull code, free-energy, lipids in the topology). |
| `--stage` | `em`, `nvt`, `npt` or `production`. Normally worked out from the file name and the settings (Berendsen is a warning in equilibration but a silent error in production). |
| `--windows` | Treat several `.mdp` files as parallel runs instead of a pipeline. |
| `--gmx-version` | GROMACS version to check against (normally detected from `gmx --version`). |
| `--min-level`, `--fail-on` | Hide lower levels / choose which level makes the exit code 1 (default: error). |
| `--format json\|github` | Machine-readable output, or GitHub Actions annotations. |
| `--all`, `--brief`, `-q` | Show everything / hide the "Why" lines / only the summary. |
| `--list-rules`, `--explain CL216`, `--list-ff` | Learn what is checked and why. |

Exit codes: `0` no errors, `1` errors found, `2` usage problem.

## Your project file: `cactuslint.cfg`

An MDP-like file that **extends what CactusLint expects**. It is found
automatically in the folder of your `.mdp` files (or any parent folder).
`CactusLint --init` writes a commented template.

```ini
[ defaults ]
forcefield = charmm36m
sim        = umbrella membrane
topology   = topol.top          ; now `CactusLint -f md.mdp` is enough
structure  = conf.gro
index      = index.ndx

[ expect ]
ref-t          = 310 310               ; body temperature for this project
pcoupl         = c-rescale | parrinello-rahman
dt            <= 0.002
pull-coord1-k  = 1000                  ; the force constant from the paper
nstxout-compressed <= 5000   @warning

[ expect md*.mdp ]                     ; only for matching files
gen-vel = no
define  != -DPOSRES

[ allow ]                              ; extra keys, e.g. a patched GROMACS
my-plugin-mode = fast | slow

[ rules ]
CL309 = off
CL204 = error

[ stages ]
step6.*_equilibration.mdp = npt
```

On `[ expect ]` lines the comment becomes the reason shown in the report, and
`@note`, `@warning`, `@error` or `@silent` sets the level (default: silent error,
because a value you pinned is a project requirement that grompp will not catch).
Operators: `=`, `!=`, `<`, `<=`, `>`, `>=`, alternatives with `|`, and `key = *` /
`key != *` for "must be set" / "must not be set".

To silence one finding on one line of an `.mdp`, add `; cactuslint: disable=CL216`
to that line (or `; cactuslint: disable-file=CL216` anywhere for the whole file).

## What it checks

146 rules; the full list is in [docs/rules.md](docs/rules.md). Highlights:

- **MDP syntax**: typos with suggestions (`vdw-modifer` → `vdw-modifier`), duplicates, invalid values, `nsteps = 5e6`, obsolete, renamed and removed options, options too new for your GROMACS.
- **Force fields** (CHARMM36m, AMBER, OPLS-AA/M, Martini 3, GROMOS), each requirement with a literature citation: cut-offs, force-switch, DispCorr, electrostatics, epsilon-r, constraints, time step.
- **Dynamics**: time step versus constraints and hydrogen mass repartitioning, gen-vel versus continuation, seeds, missing trajectory output, output size estimate.
- **Coupling**: Berendsen in production, Parrinello-Rahman right after gen-vel, tc-grps/tau-t/ref-t counts, barostat values per pcoupltype, position restraints without refcoord-scaling, typos like `ref-t = 3100`, file name says NVT but the barostat is on.
- **Free energy**: lambda arrays, soft-core off while decoupling LJ (endpoint catastrophe), Coulomb removed after LJ, MBAR output, couple-moltype in the topology.
- **Pulling and umbrella sampling**: k = 0, rate ≠ 0 in a window, `start = yes` with `init`, pull distance beyond half the box, missing pullx/pullf output, pull settings while `pull = no`, window spacing versus overlap, missing windows.
- **Membranes**: isotropic coupling for bilayers, COM groups, Martini Verlet-buffer artifacts.
- **AWH / REMD / REST2 / metadynamics**: AWH pull-coordinate setup, replica temperatures, reminders for the mdrun flags.
- **Topology and structure**: missing `#include`s, atom counts (with a hint which `[ molecules ]` count is off), molecule order, atom names, second `[ defaults ]` from ligand `.itp` files, `[ atomtypes ]` after a molecule, redefined atom types, non-integer charges, position restraints on atoms that don't exist, `-DPOSRES` that restrains nothing, force field in the topology different from `--ff`, water model, box smaller than twice the cut-off, protein close to its periodic image.
- **Index groups**: every group named in the `.mdp` exists, and tc-grps cover every atom exactly once.

## Development

```bash
pip install -e ".[dev]"
pytest
ruff check src tests
python scripts/make_rules_doc.py   # regenerate docs/rules.md
```

Force-field profiles live in `src/cactuslint/forcefields/*.toml`; rules live in
`src/cactuslint/rules/`. See the [roadmap](ROADMAP.md) for what's next.

## License

CactusLint is free software, licensed under the
[GNU General Public License v3.0 or later](LICENSE).
