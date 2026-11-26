# SPDX-License-Identifier: GPL-3.0-or-later
"""Every GROMACS .mdp option CactusLint knows about.

GROMACS matches option names case-insensitively and treats '-' and '_' as
optional (``tc-grps`` == ``tc_grps`` == ``TC-GRPS``).  Enumerated values are
matched the same way (``V-rescale`` == ``v_rescale``).  We mirror that with
:func:`norm`.

The table below is a small text format so it stays readable:

    name   kind   default   choices(a|b|c)   flags(key=value)

Kinds: str, int, real, enum, enums (list of enum values), yesno, truefalse,
reals, ints, groups, yn (list of Y/N).  ``{N}`` and ``{M}`` in a name are
numbered placeholders (pull-coord{N}-k).  A default of ``-`` means "none";
commas in a default stand for spaces.
"""

from __future__ import annotations

import difflib
import re
from dataclasses import dataclass, field


def norm(text: str) -> str:
    """Normalize an option name or enum value the way GROMACS compares them."""
    return text.strip().lower().replace("-", "").replace("_", "")


Version = tuple  # (major, minor)


@dataclass(frozen=True)
class Option:
    name: str
    kind: str
    default: str | None = None
    choices: tuple[str, ...] = ()
    count: int | None = None
    since: tuple[int, int] | None = None
    choice_since: tuple[tuple[str, tuple[int, int]], ...] = ()
    section: str = ""
    pattern: bool = False

    @property
    def is_enum(self) -> bool:
        return self.kind in ("enum", "enums", "yesno", "truefalse")

    def canonical_choice(self, value: str) -> str | None:
        n = norm(value)
        for c in self.choices:
            if norm(c) == n:
                return c
        return None


_TABLE = """
@ Preprocessing
include                         str     -
define                          str     -

@ Run control
integrator                      enum    md          md|md-vv|md-vv-avek|sd|bd|steep|cg|l-bfgs|nm|tpi|tpic|mimic
tinit                           real    0
dt                              real    0.001
nsteps                          int     0
init-step                       int     0
simulation-part                 int     1
mts                             yesno   no          -       since=2021
mts-levels                      int     2           -       since=2021
mts-level2-forces               enums   longrange-nonbonded  longrange-nonbonded|nonbonded|pair|dihedral|angle|pull|awh   since=2021
mts-level2-factor               int     2           -       since=2021
comm-mode                       enum    linear      linear|angular|linear-acceleration-correction|none
nstcomm                         int     100
comm-grps                       groups  -

@ Langevin dynamics
bd-fric                         real    0
ld-seed                         int     -1

@ Energy minimization
emtol                           real    10.0
emstep                          real    0.01
niter                           int     20
fcstep                          real    0
nstcgsteep                      int     1000
nbfgscorr                       int     10

@ Test particle insertion
rtpi                            real    0.05

@ Output control
nstxout                         int     0
nstvout                         int     0
nstfout                         int     0
nstlog                          int     1000
nstcalcenergy                   int     100
nstenergy                       int     1000
nstxout-compressed              int     0
compressed-x-precision          real    1000
compressed-x-grps               groups  -
energygrps                      groups  -

@ Neighbor searching
cutoff-scheme                   enum    verlet      verlet|group
nstlist                         int     10
pbc                             enum    xyz         xyz|no|xy|screw
periodic-molecules              yesno   no
verlet-buffer-tolerance         real    0.005
verlet-buffer-pressure-tolerance real   0.5         -       since=2023
rlist                           real    1

@ Electrostatics
coulombtype                     enum    cut-off     cut-off|ewald|pme|p3m-ad|reaction-field|user|pme-switch|pme-user|pme-user-switch|shift|switch|generalized-reaction-field|reaction-field-zero
coulomb-modifier                enum    potential-shift  potential-shift|none|potential-shift-verlet|exact-cutoff|force-switch|potential-switch
rcoulomb-switch                 real    0
rcoulomb                        real    1
epsilon-r                       real    1
epsilon-rf                      real    0

@ Van der Waals
vdwtype                         enum    cut-off     cut-off|pme|shift|switch|user
vdw-modifier                    enum    potential-shift  potential-shift|none|force-switch|potential-switch|potential-shift-verlet|exact-cutoff
rvdw-switch                     real    0
rvdw                            real    1
DispCorr                        enum    no          no|enerpres|ener|allenerpres|allener

@ Tables
table-extension                 real    1
energygrp-table                 groups  -

@ Ewald
fourierspacing                  real    0.12
fourier-nx                      int     0
fourier-ny                      int     0
fourier-nz                      int     0
pme-order                       int     4
ewald-rtol                      real    1e-5
ewald-rtol-lj                   real    1e-3
lj-pme-comb-rule                enum    geometric   geometric|lorentz-berthelot
ewald-geometry                  enum    3d          3d|3dc
epsilon-surface                 real    0

@ Temperature coupling
ensemble-temperature-setting    enum    auto        auto|constant|variable|not-available   since=2024
ensemble-temperature            real    -1          -       since=2024
tcoupl                          enum    no          no|berendsen|nose-hoover|andersen|andersen-massive|v-rescale
nsttcouple                      int     -1
nh-chain-length                 int     10
print-nose-hoover-chain-variables yesno no
tc-grps                         groups  -
tau-t                           reals   -
ref-t                           reals   -

@ Pressure coupling
pcoupl                          enum    no          no|berendsen|c-rescale|parrinello-rahman|mttk   cs=c-rescale:2021
pcoupltype                      enum    isotropic   isotropic|semiisotropic|anisotropic|surface-tension
nstpcouple                      int     -1
tau-p                           real    5
compressibility                 reals   -
ref-p                           reals   -
refcoord-scaling                enum    no          no|all|com

@ Simulated annealing
annealing                       enums   no          no|single|periodic
annealing-npoints               ints    -
annealing-time                  reals   -
annealing-temp                  reals   -

@ Velocity generation
gen-vel                         yesno   no
gen-temp                        real    300
gen-seed                        int     -1

@ Bonds
constraints                     enum    none        none|h-bonds|all-bonds|h-angles|all-angles
constraint-algorithm            enum    lincs       lincs|shake
continuation                    yesno   no
shake-tol                       real    0.0001
lincs-order                     int     4
lincs-iter                      int     1
lincs-warnangle                 real    30
morse                           yesno   no
mass-repartition-factor         real    1           -       since=2024

@ Energy group exclusions
energygrp-excl                  groups  -

@ Walls
nwall                           int     0
wall-atomtype                   str     -
wall-type                       enum    9-3         9-3|10-4|12-6|table
table                           str     -
wall-r-linpot                   real    -1
wall-density                    reals   -
wall-ewald-zfac                 real    3

@ COM pulling
pull                            yesno   no
pull-cylinder-r                 real    1.5
pull-constr-tol                 real    1e-6
pull-print-com                  yesno   no
pull-print-ref-value            yesno   no
pull-print-components           yesno   no
pull-nstxout                    int     50
pull-nstfout                    int     50
pull-pbc-ref-prev-step-com      yesno   no
pull-xout-average               yesno   no
pull-fout-average               yesno   no
pull-ngroups                    int     1
pull-ncoords                    int     1
pull-group{N}-name              str     -
pull-group{N}-weights           reals   -
pull-group{N}-pbcatom           int     0
pull-coord{N}-type              enum    umbrella    umbrella|constraint|constant-force|flat-bottom|flat-bottom-high|external
pull-coord{N}-potential-provider str    -
pull-coord{N}-geometry          enum    distance    distance|direction|direction-periodic|direction-relative|cylinder|angle|angle-axis|dihedral|transformation
pull-coord{N}-expression        str     -
pull-coord{N}-dx                real    1e-9
pull-coord{N}-groups            ints    -
pull-coord{N}-dim               yn      Y,Y,Y       -       count=3
pull-coord{N}-origin            reals   0,0,0       -       count=3
pull-coord{N}-vec               reals   0,0,0       -       count=3
pull-coord{N}-start             yesno   no
pull-coord{N}-init              real    0
pull-coord{N}-rate              real    0
pull-coord{N}-k                 real    0
pull-coord{N}-kB                real    -

@ AWH adaptive biasing
awh                             yesno   no
awh-potential                   enum    convolved   convolved|umbrella
awh-share-multisim              yesno   no
awh-seed                        int     -1
awh-nstout                      int     100000
awh-nstsample                   int     10
awh-nsamples-update             int     10
awh-nbias                       int     1
awh{N}-error-init               real    10
awh{N}-growth                   enum    exp-linear  exp-linear|linear
awh{N}-growth-factor            real    3
awh{N}-equilibrate-histogram    yesno   no
awh{N}-target                   enum    constant    constant|cutoff|boltzmann|local-boltzmann
awh{N}-target-beta-scaling      real    0
awh{N}-target-cutoff            real    0
awh{N}-target-metric-scaling    yesno   no
awh{N}-target-metric-scaling-limit real 10
awh{N}-user-data                yesno   no
awh{N}-share-group              int     0
awh{N}-ndim                     int     1
awh{N}-dim{M}-coord-provider    enum    pull        pull|fep-lambda
awh{N}-dim{M}-coord-index       int     1
awh{N}-dim{M}-force-constant    real    0
awh{N}-dim{M}-start             real    0
awh{N}-dim{M}-end               real    0
awh{N}-dim{M}-period            real    0
awh{N}-dim{M}-diffusion         real    -
awh{N}-dim{M}-cover-diameter    real    0

@ Enforced rotation
rotation                        yesno   no
rot-nstrout                     int     100
rot-nstsout                     int     1000
rot-ngroups                     int     1
rot-group{N}                    groups  -
rot-type{N}                     enum    iso         iso|iso-pf|pm|pm-pf|rm|rm-pf|rm2|rm2-pf|flex|flex-t|flex2|flex2-t
rot-massw{N}                    yesno   no
rot-vec{N}                      reals   1,0,0       -       count=3
rot-pivot{N}                    reals   0,0,0       -       count=3
rot-rate{N}                     real    0
rot-k{N}                        real    0
rot-slab-dist{N}                real    1.5
rot-min-gauss{N}                real    0.001
rot-eps{N}                      real    0.0001
rot-fit-method{N}               enum    rmsd        rmsd|norm|potential
rot-potfit-nsteps{N}            int     21
rot-potfit-step{N}              real    0.25

@ Interactive MD
IMD-group                       groups  -

@ NMR refinement
disre                           enum    no          no|simple|ensemble
disre-weighting                 enum    conservative  conservative|equal
disre-mixed                     yesno   no
disre-fc                        real    1000
disre-tau                       real    10
nstdisreout                     int     100
orire                           yesno   no
orire-fc                        real    0
orire-tau                       real    10
orire-fitgrp                    groups  -
nstorireout                     int     100

@ Free energy
free-energy                     yesno   no
expanded                        yesno   no
init-lambda                     real    -1
delta-lambda                    real    0
init-lambda-state               int     -1
fep-lambdas                     reals   -
coul-lambdas                    reals   -
vdw-lambdas                     reals   -
bonded-lambdas                  reals   -
restraint-lambdas               reals   -
mass-lambdas                    reals   -
temperature-lambdas             reals   -
calc-lambda-neighbors           int     1
sc-function                     enum    beutler     beutler|gapsys  since=2022
sc-alpha                        real    0
sc-r-power                      real    6
sc-coul                         yesno   no
sc-power                        int     1
sc-sigma                        real    0.3
sc-gapsys-scale-linpoint-lj     real    0.85        -       since=2022
sc-gapsys-scale-linpoint-q      real    0.3         -       since=2022
sc-gapsys-sigma-lj              real    0.3         -       since=2022
couple-moltype                  str     -
couple-lambda0                  enum    vdw-q       vdw-q|vdw|q|none
couple-lambda1                  enum    vdw-q       vdw-q|vdw|q|none
couple-intramol                 yesno   no
nstdhdl                         int     50
dhdl-derivatives                yesno   yes
dhdl-print-energy               enum    no          no|total|potential|yes
separate-dhdl-file              yesno   yes
dh-hist-size                    int     0
dh-hist-spacing                 real    0.1

@ Expanded ensemble
nstexpanded                     int     -1
lmc-stats                       enum    no          no|metropolis-transition|barker-transition|minvar|wang-landau|weighted-wang-landau
lmc-move                        enum    no          no|metropolis|barker|gibbs|metropolized-gibbs
lmc-weights-equil               enum    no          no|yes|wl-delta|number-all-lambda|number-steps|number-samples|count-ratio
weight-equil-number-all-lambda  int     -1
weight-equil-number-samples     int     -1
weight-equil-number-steps       int     -1
weight-equil-wl-delta           real    -1
weight-equil-count-ratio        real    -1
simulated-tempering             yesno   no
sim-temp-low                    real    300
sim-temp-high                   real    300
simulated-tempering-scaling     enum    geometric   geometric|linear|exponential
lmc-seed                        int     -1
mc-temperature                  real    -
wl-ratio                        real    0.8
wl-scale                        real    0.8
init-wl-delta                   real    1
wl-oneovert                     yesno   no
lmc-repeats                     int     1
lmc-gibbsdelta                  int     -1
lmc-forced-nstart               int     0
nst-transition-matrix           int     -1
symmetrized-transition-matrix   yesno   no
mininum-var-min                 int     100
init-lambda-weights             reals   -

@ Non-equilibrium MD
freezegrps                      groups  -
freezedim                       yn      -
cos-acceleration                real    0
deform                          reals   0,0,0,0,0,0  -      count=6

@ Electric fields
electric-field-x                reals   -           -       count=4
electric-field-y                reals   -           -       count=4
electric-field-z                reals   -           -       count=4

@ QM/MM
QMMM-grps                       groups  -
qmmm-cp2k-active                truefalse false     -       since=2022
qmmm-cp2k-qmgroup               groups  -           -       since=2022
qmmm-cp2k-qmmethod              enum    pbe         pbe|blyp|input   since=2022
qmmm-cp2k-qmcharge              int     0           -       since=2022
qmmm-cp2k-qmmultiplicity        int     1           -       since=2022
qmmm-cp2k-qmfilenames           str     -           -       since=2022

@ Computational electrophysiology
swapcoords                      enum    no          no|x|y|z
swap-frequency                  int     1
split-group0                    groups  -
split-group1                    groups  -
massw-split0                    yesno   no
massw-split1                    yesno   no
solvent-group                   groups  -
coupl-steps                     int     10
iontypes                        int     1
iontype{N}-name                 str     -
iontype{N}-in-A                 int     -1
iontype{N}-in-B                 int     -1
bulk-offsetA                    real    0
bulk-offsetB                    real    0
threshold                       real    1
cyl0-r                          real    2
cyl0-up                         real    1
cyl0-down                       real    1
cyl1-r                          real    2
cyl1-up                         real    1
cyl1-down                       real    1

@ Density-guided simulations
density-guided-simulation-active                          truefalse false
density-guided-simulation-group                           groups  protein
density-guided-simulation-similarity-measure              enum    inner-product  inner-product|relative-entropy|cross-correlation
density-guided-simulation-atom-spreading-weight           enum    unity   unity|mass|charge
density-guided-simulation-force-constant                  real    1e9
density-guided-simulation-gaussian-transform-spreading-width real 0.2
density-guided-simulation-gaussian-transform-spreading-range-in-multiples-of-width real 4
density-guided-simulation-reference-density-filename      str     -
density-guided-simulation-nst                             int     1
density-guided-simulation-normalize-densities             truefalse true
density-guided-simulation-adaptive-force-scaling          truefalse false
density-guided-simulation-adaptive-force-scaling-time-constant real 4
density-guided-simulation-shift-vector                    reals   -     -   count=3
density-guided-simulation-transformation-matrix           reals   -     -   count=9

@ User defined
user1-grps                      groups  -
user2-grps                      groups  -
userint1                        int     0
userint2                        int     0
userint3                        int     0
userint4                        int     0
userreal1                       real    0
userreal2                       real    0
userreal3                       real    0
userreal4                       real    0
"""

# Options grompp still recognizes but ignores ("Ignoring obsolete mdp entry").
OBSOLETE: dict[str, str] = {
    "title": "title",
    "cpp": "cpp",
    "domain-decomposition": "domain-decomposition",
    "andersen-seed": "andersen-seed",
    "dihre": "dihre",
    "dihre-fc": "dihre-fc",
    "dihre-tau": "dihre-tau",
    "nstdihreout": "nstdihreout",
    "nstcheckpoint": "nstcheckpoint",
    "optimize-fft": "optimize-fft",
    "adress": "adress",
    "adress-type": "adress-type",
    "adress-const-wf": "adress-const-wf",
    "adress-ex-width": "adress-ex-width",
    "adress-hy-width": "adress-hy-width",
    "adress-ex-forcecap": "adress-ex-forcecap",
    "adress-interface-correction": "adress-interface-correction",
    "adress-site": "adress-site",
    "adress-reference-coords": "adress-reference-coords",
    "adress-tf-grp-names": "adress-tf-grp-names",
    "adress-cg-grp-names": "adress-cg-grp-names",
    "adress-do-hybridpairs": "adress-do-hybridpairs",
    "rlistlong": "rlistlong",
    "nstcalclr": "nstcalclr",
    "pull-print-com2": "pull-print-com2",
    "gb-algorithm": "gb-algorithm",
    "nstgbradii": "nstgbradii",
    "rgbradii": "rgbradii",
    "gb-epsilon-solvent": "gb-epsilon-solvent",
    "gb-saltconc": "gb-saltconc",
    "gb-obc-alpha": "gb-obc-alpha",
    "gb-obc-beta": "gb-obc-beta",
    "gb-obc-gamma": "gb-obc-gamma",
    "gb-dielectric-offset": "gb-dielectric-offset",
    "sa-algorithm": "sa-algorithm",
    "sa-surface-tension": "sa-surface-tension",
    "ns-type": "ns-type",
    "implicit-solvent": "implicit-solvent",
}

# Old names grompp silently translates to the new name.
RENAMED: dict[str, str] = {
    "unconstrained-start": "continuation",
    "foreign-lambda": "fep-lambdas",
    "verlet-buffer-drift": "verlet-buffer-tolerance",
    "nstxtcout": "nstxout-compressed",
    "xtc-grps": "compressed-x-grps",
    "xtc-precision": "compressed-x-precision",
    "pull-print-com1": "pull-print-com",
}

# Options that no longer exist: (display name, removed in, what to do instead).
REMOVED: dict[str, tuple[str, str, str]] = {}


def _removed(names: str, version: str, hint: str) -> None:
    for name in names.split():
        REMOVED[norm(name)] = (name, version, hint)


_removed(
    "acc-grps accelerate",
    "2022",
    "Constant-acceleration groups were removed. For non-equilibrium flow use cos-acceleration "
    "or the pull code.",
)
_removed(
    "QMMM QMMMscheme QMmethod QMbasis QMcharge QMmult CASorbitals CASelectrons SAon SAoff "
    "SAsteps MMChargeScaleFactor bOPT bTS SH",
    "2022",
    "The old QM/MM interface was removed. Use the CP2K interface (qmmm-cp2k-*) instead.",
)
_removed(
    "pull-geometry pull-dim pull-r0 pull-r1 pull-start pull-init1 pull-rate1 pull-k1 pull-kB1 "
    "pull-vec1 pull-group0 pull-group1 pull-weights0 pull-weights1 pull-pbcatom0 pull-pbcatom1 "
    "pull-nstxout1",
    "5.0",
    "This is the pre-5.0 pull syntax. Use pull-ngroups / pull-groupN-name and pull-ncoords / "
    "pull-coordN-geometry, -groups, -dim, -init, -rate, -k.",
)
_removed(
    "pull-group1-pbcatom1",
    "5.0",
    "Use pull-group1-pbcatom.",
)

SECTIONS: list[str] = []
OPTIONS: dict[str, Option] = {}
PATTERNS: list[tuple[re.Pattern, Option, str]] = []


def _parse_version(text: str) -> tuple[int, int]:
    parts = text.split(".")
    major = int(parts[0])
    minor = int(parts[1]) if len(parts) > 1 else 0
    return (major, minor)


def _build() -> None:
    section = ""
    for raw in _TABLE.splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith("@"):
            section = line[1:].strip()
            SECTIONS.append(section)
            continue
        cols = line.split()
        name, kind = cols[0], cols[1]
        default = cols[2] if len(cols) > 2 else "-"
        rest = cols[3:]
        choices: tuple[str, ...] = ()
        flags: dict[str, str] = {}
        for item in rest:
            if "=" in item:
                k, v = item.split("=", 1)
                flags[k] = v
            elif item != "-":
                choices = tuple(item.split("|"))
        if kind == "yesno":
            choices = ("no", "yes")
        elif kind == "truefalse":
            choices = ("false", "true")
        default_value = None if default == "-" else default.replace(",", " ")
        since = _parse_version(flags["since"]) if "since" in flags else None
        cs: tuple = ()
        if "cs" in flags:
            pairs = []
            for spec in flags["cs"].split(";"):
                c, v = spec.split(":")
                pairs.append((c, _parse_version(v)))
            cs = tuple(pairs)
        count = int(flags["count"]) if "count" in flags else None
        is_pattern = "{" in name
        opt = Option(
            name=name,
            kind=kind,
            default=default_value,
            choices=choices,
            count=count,
            since=since,
            choice_since=cs,
            section=section,
            pattern=is_pattern,
        )
        if is_pattern:
            regex = ""
            for piece in re.split(r"(\{[NM]\})", name):
                if piece in ("{N}", "{M}"):
                    regex += r"(\d+)"
                else:
                    regex += re.escape(norm(piece))
            PATTERNS.append((re.compile(regex + "$"), opt, norm(name.replace("{N}", "#").replace("{M}", "#"))))
        else:
            OPTIONS[norm(name)] = opt


_build()


@dataclass
class Lookup:
    option: Option
    indices: tuple[int, ...] = ()
    name: str = ""  # display name with indices filled in


def lookup(key: str) -> Lookup | None:
    """Find the option for a key as written in an MDP file (any spelling)."""
    n = norm(key)
    opt = OPTIONS.get(n)
    if opt is not None:
        return Lookup(opt, (), opt.name)
    for regex, popt, _ in PATTERNS:
        m = regex.match(n)
        if m:
            idx = tuple(int(g) for g in m.groups())
            display = popt.name
            for i in idx:
                display = re.sub(r"\{[NM]\}", str(i), display, count=1)
            return Lookup(popt, idx, display)
    return None


def display_name(key: str) -> str:
    found = lookup(key)
    return found.name if found else key


@dataclass
class _Candidates:
    plain: dict[str, str] = field(default_factory=dict)  # norm -> display


_CANDIDATES = _Candidates()
for _opt in OPTIONS.values():
    _CANDIDATES.plain[norm(_opt.name)] = _opt.name
for _old, _new in RENAMED.items():
    _CANDIDATES.plain.setdefault(norm(_old), _old)


def suggest(key: str) -> str | None:
    """Best guess for a misspelled option name, or None."""
    n = norm(key)
    digits = re.findall(r"\d+", n)
    # Numbered options: compare with digits replaced by '#', then put digits back.
    if digits:
        templ = re.sub(r"\d+", "#", n)
        best = difflib.get_close_matches(templ, [p[2] for p in PATTERNS], n=1, cutoff=0.82)
        if best:
            for _, popt, tnorm in PATTERNS:
                if tnorm == best[0]:
                    name = popt.name
                    for d in digits:
                        name = re.sub(r"\{[NM]\}", d, name, count=1)
                    return name
    best = difflib.get_close_matches(n, list(_CANDIDATES.plain), n=1, cutoff=0.8)
    if best:
        return _CANDIDATES.plain[best[0]]
    return None


def suggest_choice(option: Option, value: str) -> str | None:
    n = norm(value)
    best = difflib.get_close_matches(n, [norm(c) for c in option.choices], n=1, cutoff=0.6)
    if best:
        for c in option.choices:
            if norm(c) == best[0]:
                return c
    return None


def all_options() -> list[Option]:
    return list(OPTIONS.values()) + [p[1] for p in PATTERNS]

OBSOLETE_NORM: dict[str, str] = {norm(k): k for k in OBSOLETE}
RENAMED_NORM: dict[str, tuple[str, str]] = {norm(k): (k, v) for k, v in RENAMED.items()}
