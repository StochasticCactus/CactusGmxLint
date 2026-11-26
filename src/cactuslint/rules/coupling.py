# SPDX-License-Identifier: GPL-3.0-or-later
"""CL3xx: thermostats and barostats."""

from __future__ import annotations

from cactuslint.findings import Severity
from cactuslint.rules.registry import define, rule

N, W, E, S = Severity.NOTE, Severity.WARNING, Severity.ERROR, Severity.SILENT_ERROR

BUSSI = "Bussi G., Donadio D., Parrinello M., J. Chem. Phys. 126, 014101 (2007). Canonical sampling through velocity rescaling."
BERNETTI = "Bernetti M., Bussi G., J. Chem. Phys. 153, 114107 (2020). Pressure control using stochastic cell rescaling."
FLYING_ICE = "Harvey S. C., Tan R. K.-Z., Cheatham T. E., J. Comput. Chem. 19, 726–740 (1998). The flying ice cube."

define("CL301", "berendsen-thermostat", "Berendsen thermostat", E,
       "Berendsen suppresses kinetic-energy fluctuations, so it does not produce a canonical ensemble and "
       "can cause the 'flying ice cube' artifact. V-rescale relaxes just as fast and is correct. "
       "Since GROMACS 2021 grompp warns about it in every run (so it needs -maxwarn): error. "
       "Older GROMACS: silent error in production, warning during equilibration.")
define("CL302", "berendsen-barostat", "Berendsen barostat", E,
       "Berendsen pressure coupling gives wrong volume fluctuations. C-rescale (GROMACS 2021+) is correct and "
       "just as robust. Since GROMACS 2021 grompp warns about it in every run (so it needs -maxwarn): error. "
       "Older GROMACS: silent error in production, note during equilibration.")
define("CL303", "parrinello-rahman-equilibration", "Parrinello-Rahman far from equilibrium", W,
       "Parrinello-Rahman oscillates or crashes when the starting box is far from equilibrium (e.g. right after "
       "generating velocities). Use C-rescale for equilibration (or for everything).")
define("CL304", "tc-grps-count", "tc-grps, tau-t and ref-t don't match", E,
       "There must be one tau-t and one ref-t value per temperature-coupling group; grompp stops otherwise.")
define("CL305", "coupling-steps", "Coupling time too short for the coupling interval", E,
       "grompp warns (so it needs -maxwarn) when tau-t or tau-p is shorter than N × nsttcouple/nstpcouple × dt, "
       "with N = 5 for the Berendsen thermostat, 10 for the Berendsen and C-rescale barostats and 20 for "
       "Nose-Hoover, Parrinello-Rahman and MTTK (v-rescale has no limit). Up to GROMACS 2022 an unset "
       "nsttcouple/nstpcouple means 10; newer versions choose it from tau. tau-p must also be > 0.")
define("CL306", "barostat-values", "Barostat values missing", E,
       "Pressure coupling needs ref-p and compressibility; grompp stops without them.")
define("CL307", "barostat-value-count", "Wrong number of ref-p / compressibility values", E,
       "isotropic: 1 value; semiisotropic: 2 (xy, z); anisotropic: 6; surface-tension: 2.")
define("CL308", "tau-p-small", "tau-p is short for Parrinello-Rahman", W,
       "Parrinello-Rahman with tau-p below about 1 ps tends to oscillate and can crash; 2–5 ps is common (GROMACS default 5).")
define("CL309", "compressibility", "Unusual compressibility", N,
       "The compressibility of water is 4.5e-5 bar⁻¹ (Martini: 3e-4). It only sets how fast the box responds, "
       "but a typo such as 4.5e-3 makes the box unstable.")
define("CL310", "ref-t-differs", "Groups coupled to different temperatures", N,
       "Your tc-grps have different ref-t values. Usually all groups should share one temperature.")
define("CL311", "small-tc-group", "Small temperature-coupling group", W,
       "Coupling a small group (ions, a ligand) separately gives large temperature fluctuations and poor "
       "statistics. Couple it together with the solvent or the solute.")
define("CL312", "no-thermostat", "No thermostat", N,
       "Without a thermostat the run is NVE (or NPH with a barostat).")
define("CL313", "posres-refcoord", "Position restraints with pressure coupling need refcoord-scaling", E,
       "With absolute position restraints and a barostat, the restraint reference does not scale with the "
       "box, which gives artifacts (grompp warns). Set refcoord-scaling = com.")
define("CL314", "nose-hoover-equilibration", "Nose-Hoover far from equilibrium", N,
       "Nose-Hoover produces slow, large temperature oscillations when the system starts far from the target. "
       "Use v-rescale for equilibration.")
define("CL315", "annealing-counts", "Simulated annealing values don't match", E,
       "annealing needs one entry per tc-grps group, and annealing-time / annealing-temp need sum(annealing-npoints) values.")
define("CL316", "temperature-pressure-typo", "Unusual temperature or pressure", W,
       "A ref-t far outside 250–400 K or a ref-p far from 1 bar is often a typo (e.g. 3100 instead of 310). "
       "A negative ref-t is an error (grompp stops); ref-t = 0 is accepted but cools the system to 0 K.")
define("CL317", "tau-t-small", "Very short tau-t", W,
       "tau-t below 0.01 ps couples the temperature almost instantly and disturbs the dynamics.")
define("CL319", "uncoupled-tc-group", "A temperature-coupling group is not coupled", E,
       "A negative tau-t switches temperature coupling off for that group. grompp warns that it assumes such groups "
       "are at 0 K when sizing the Verlet buffer, so it needs -maxwarn, and the buffer may be too small.")
define("CL318", "stage-name-mismatch", "File name and settings disagree", W,
       "The file name says one thing (nvt, npt, em) and the settings say another. Did you edit the wrong copy?")

# grompp's minimum number of integration steps per coupling time (tcouple/pcouple_min_integration_steps).
_TC_MIN_STEPS = {"berendsen": 5, "nose-hoover": 20}  # v-rescale: no limit; Andersen: see CL112
_PC_MIN_STEPS = {"berendsen": 10, "c-rescale": 10, "parrinello-rahman": 20, "mttk": 20}
_TC_LABEL = {"berendsen": "Berendsen", "nose-hoover": "Nose-Hoover"}
_PC_LABEL = {"berendsen": "Berendsen", "c-rescale": "C-rescale", "parrinello-rahman": "Parrinello-Rahman", "mttk": "MTTK"}
_ION_GROUPS = {"ion", "ions", "na", "cl", "k", "sod", "cla", "pot", "na+", "cl-", "mg", "ca", "zn", "cal", "nacl", "kcl"}


@rule("CL301", "berendsen-thermostat", "Berendsen thermostat", W)
def check_coupling(ctx):
    m = ctx.mdp
    out = []
    if not ctx.dynamics:
        return out
    tc = m.enum("tcoupl")
    pc = m.enum("pcoupl")
    integ = ctx.integrator
    dt = m.real("dt") or 0.001
    stage_word = "production" if ctx.production else "equilibration"

    warns = ctx.gmx >= (2021, 0)  # grompp warns about Berendsen coupling in every run since 2021
    if tc == "berendsen":
        msg = f"tcoupl = Berendsen in a {stage_word} run."
        if warns:
            msg += " grompp warns about it, so it needs -maxwarn."
        out.append(ctx.finding("CL301", msg, key="tcoupl",
                               severity=E if warns else (S if ctx.production else W),
                               fixes=(ctx.fix("tcoupl", "V-rescale"),), cite=(BUSSI, FLYING_ICE)))
    if pc == "berendsen":
        fix = (ctx.fix("pcoupl", "C-rescale"),) if warns else ()
        msg = f"pcoupl = Berendsen in a {stage_word} run."
        if warns:
            msg += " grompp warns about it, so it needs -maxwarn."
        out.append(ctx.finding("CL302", msg, key="pcoupl",
                               severity=E if warns else (S if ctx.production else N), fixes=fix,
                               hint=None if fix else "Use Parrinello-Rahman for production (C-rescale needs GROMACS 2021+).",
                               cite=(BERNETTI,)))
    if pc == "parrinello-rahman":
        if m.yes("gen-vel"):
            out.append(ctx.finding("CL303", "pcoupl = Parrinello-Rahman right after generating velocities (gen-vel = yes).",
                                   key="pcoupl", fixes=(ctx.fix("pcoupl", "C-rescale"),) if ctx.gmx >= (2021, 0) else (),
                                   cite=(BERNETTI,)))
        elif ctx.stage == "npt" and (ctx.position == 0 or _previous_stage(ctx) in ("em", "nvt")):
            out.append(ctx.finding("CL303", "pcoupl = Parrinello-Rahman in the first NPT equilibration.", key="pcoupl",
                                   severity=N, fixes=(ctx.fix("pcoupl", "C-rescale"),) if ctx.gmx >= (2021, 0) else (),
                                   cite=(BERNETTI,)))
        taup = _tau_p(ctx)
        if taup < 1.0:
            out.append(ctx.finding("CL308", f"tau-p = {taup:g} ps with Parrinello-Rahman.", key="tau-p",
                                   fixes=(ctx.fix("tau-p", "5.0"),)))

    coupled_t = tc not in ("", "no") or integ in ("sd", "bd")
    if coupled_t:
        out.extend(_tc_groups(ctx, tc, dt))
    elif integ in ("md", "md-vv", "md-vv-avek") and ctx.stage != "em":
        msg = "tcoupl = no: this is an NVE run." if pc in ("", "no") else f"tcoupl = no but pcoupl = {m.raw('pcoupl')}: pressure coupling without a thermostat (NPH)."
        out.append(ctx.finding("CL312", msg, key="tcoupl", severity=N if pc in ("", "no") else W))

    if tc == "nose-hoover" and (m.yes("gen-vel") or ctx.stage in ("nvt", "npt")):
        out.append(ctx.finding("CL314", "tcoupl = Nose-Hoover during equilibration.", key="tcoupl",
                               fixes=(ctx.fix("tcoupl", "V-rescale"),)))

    if pc not in ("", "no"):
        out.extend(_barostat(ctx, pc, dt))
    out.extend(_coupling_steps(ctx, tc, pc, dt))
    out.extend(_annealing(ctx))
    out.extend(_name_mismatch(ctx))
    return out


def _previous_stage(ctx):
    if ctx.position == 0:
        return None
    return ctx.run.contexts[ctx.position - 1].stage


def _tc_groups(ctx, tc, dt):
    m = ctx.mdp
    out = []
    groups = m.words("tc-grps")
    taus = m.reals("tau-t")
    refs = m.reals("ref-t")
    if not groups:
        out.append(ctx.finding("CL304", f"Temperature coupling is on ({'integrator ' + ctx.integrator if tc in ('', 'no') else 'tcoupl = ' + m.raw('tcoupl')}) but tc-grps is empty.",
                               key="tc-grps", fixes=(ctx.fix("tc-grps", "System"),)))
        return out
    if taus is None or refs is None:
        return out  # CL004 already reports non-numbers
    if len(taus) != len(groups) or len(refs) != len(groups):
        out.append(ctx.finding("CL304", f"tc-grps has {len(groups)} group(s) ({' '.join(groups)}) but tau-t has {len(taus)} and ref-t has {len(refs)} value(s).",
                               key="ref-t" if len(refs) != len(groups) else "tau-t"))
    for t in refs:
        if t < 0:
            out.append(ctx.finding("CL316", f"ref-t = {m.raw('ref-t')}: a negative temperature (grompp stops).", key="ref-t", severity=E))
            break
        if t == 0:
            out.append(ctx.finding("CL316", f"ref-t = {m.raw('ref-t')}: the thermostat will cool the system to 0 K.", key="ref-t",
                                   hint="Fine for a deliberate quench; otherwise set the real temperature."))
            break
        if (t > 450 or t < 200) and "remd" not in ctx.protocols:
            out.append(ctx.finding("CL316", f"ref-t = {t:g} K is unusual. Typo?", key="ref-t"))
            break
    if len(set(round(t, 3) for t in refs)) > 1 and "remd" not in ctx.protocols:
        out.append(ctx.finding("CL310", f"tc-grps are coupled to different temperatures: ref-t = {m.raw('ref-t')}.", key="ref-t"))
    uncoupled = [g for g, t in zip(groups, taus) if t < 0]
    if uncoupled and tc not in ("", "no") and ctx.integrator not in ("sd", "bd"):
        out.append(ctx.finding("CL319", f"tau-t = {m.raw('tau-t')}: group(s) {' '.join(uncoupled)} are not temperature-coupled "
                                        "(negative tau-t). grompp warns, so it needs -maxwarn.", key="tau-t"))
    for t in taus:
        if 0 < t < 0.01:
            out.append(ctx.finding("CL317", f"tau-t = {t:g} ps is very short.", key="tau-t"))
            break
    # small groups
    g = ctx.groups()
    flagged = False
    for name in groups:
        size = None
        if g is not None:
            atoms = g.atoms(name)
            size = len(atoms) if atoms is not None else None
        if (size is not None and size < 100 and (g.natoms or 10**9) > 1000) or (size is None and name.lower() in _ION_GROUPS):
            out.append(ctx.finding("CL311", f"tc-grps couples '{name}'" + (f" ({size} atoms)" if size else "") + " as its own group.",
                                   key="tc-grps", hint="Merge it, e.g. tc-grps = Protein Non-Protein (or just System)."))
            flagged = True
            break
    if not flagged and len(groups) > 3:
        out.append(ctx.finding("CL311", f"{len(groups)} temperature-coupling groups: each extra group means poorer temperature statistics.",
                               key="tc-grps", severity=N))
    return out


def _barostat(ctx, pc, dt):
    m = ctx.mdp
    out = []
    ptype = m.enum("pcoupltype")
    need = {"isotropic": 1, "semiisotropic": 2, "anisotropic": 6, "surface-tension": 2}.get(ptype, 1)
    for key in ("ref-p", "compressibility"):
        vals = m.reals(key)
        if vals is None:
            continue
        if not vals:
            out.append(ctx.finding("CL306", f"pcoupl = {m.raw('pcoupl')} but {key} is not set.", key="pcoupl",
                                   fixes=(ctx.fix(key, " ".join(["1.0" if key == "ref-p" else _comp(ctx)] * need)),)))
        elif len(vals) != need:
            out.append(ctx.finding("CL307", f"pcoupltype = {ptype} needs {need} {key} value(s), found {len(vals)}.", key=key))
    comps = m.reals("compressibility") or []
    typical = ctx.ff.typical_compressibility if ctx.ff else (3e-4 if not ctx.atomistic else 4.5e-5)
    for c in comps:
        if c == 0:
            continue
        if c > 10 * typical or c < typical / 10:
            sev = W if c > 10 * typical else N
            out.append(ctx.finding("CL309", f"compressibility = {m.raw('compressibility')} (typical: {typical:g} bar⁻¹).",
                                   key="compressibility", severity=sev))
            break
    for p in m.reals("ref-p") or []:
        if ptype == "surface-tension":
            break
        if abs(p) > 100:
            out.append(ctx.finding("CL316", f"ref-p = {p:g} bar is unusual (units are bar). Typo?", key="ref-p"))
            break
    if ctx.posres_defined and m.enum("refcoord-scaling") == "no":
        has_posres = True
        top = ctx.topology
        if top is not None:
            has_posres = any(mt.posres for mt in top.moleculetypes.values())
        if has_posres:
            out.append(ctx.finding("CL313", f"Position restraints (define = {m.raw('define')}) with pcoupl = {m.raw('pcoupl')} and refcoord-scaling = no: "
                                   "grompp warns ('this will give artifacts'), so it needs -maxwarn.",
                                   key="refcoord-scaling" if m.is_set("refcoord-scaling") else "pcoupl",
                                   fixes=(ctx.fix("refcoord-scaling", "com"),)))
    return out


def _comp(ctx):
    return f"{ctx.ff.typical_compressibility:g}" if ctx.ff else "4.5e-5"


def _annealing(ctx):
    m = ctx.mdp
    modes = m.enums("annealing")
    if not m.is_set("annealing") or all(x == "no" for x in modes):
        return []
    out = []
    groups = m.words("tc-grps")
    if len(modes) != len(groups):
        out.append(ctx.finding("CL315", f"annealing has {len(modes)} value(s) but tc-grps has {len(groups)} group(s).", key="annealing"))
        return out
    npoints = m.ints("annealing-npoints") or []
    active = [i for i, x in enumerate(modes) if x != "no"]
    if len(npoints) != len(groups):
        out.append(ctx.finding("CL315", f"annealing-npoints needs {len(groups)} value(s) (one per group), found {len(npoints)}.", key="annealing-npoints"))
        return out
    total = sum(npoints[i] for i in range(len(groups)))
    for key in ("annealing-time", "annealing-temp"):
        vals = m.reals(key) or []
        if len(vals) != total:
            out.append(ctx.finding("CL315", f"{key} needs {total} value(s) (the sum of annealing-npoints), found {len(vals)}.", key=key))
    del active
    return out


def _name_mismatch(ctx):
    m = ctx.mdp
    ns = ctx.name_stage
    out = []
    pc = m.enum("pcoupl")
    if ns == "nvt" and pc not in ("", "no"):
        out.append(ctx.finding("CL318", f"The file name says NVT, but pcoupl = {m.raw('pcoupl')} (that makes it NPT).", key="pcoupl"))
    elif ns == "npt" and pc in ("", "no"):
        out.append(ctx.finding("CL318", "The file name says NPT, but pressure coupling is off (pcoupl = no).", key="pcoupl"))
    elif ns == "em" and ctx.dynamics:
        out.append(ctx.finding("CL318", f"The file name says minimization, but integrator = {ctx.integrator}.", key="integrator"))
    return out


def _tau_p(ctx) -> float:
    """tau-p as grompp will use it (the default changed from 1 to 5 ps in GROMACS 2023)."""
    m = ctx.mdp
    if m.is_set("tau-p"):
        value = m.real("tau-p")
        if value is not None:
            return value
    return 1.0 if ctx.gmx < (2023, 0) else 5.0


def _interval(ctx, key: str, tau: float, nmin: int, dt: float) -> tuple[int, bool]:
    """(nsttcouple/nstpcouple grompp will use, whether the user set it)."""
    n = ctx.mdp.int(key) if ctx.mdp.is_set(key) else None
    if n is not None and n > 0:
        return n, True
    if ctx.gmx < (2023, 0):
        return 10, False  # GROMACS <= 2022: an unset interval means 10 steps
    # GROMACS 2023+ picks the interval from tau, so only a tau below nmin steps can still trigger the warning.
    return max(1, min(100, int(tau / (nmin * dt)) if dt > 0 else 1)), False


def _coupling_steps(ctx, tc, pc, dt):
    """grompp: 'For proper integration of the X thermostat/barostat, tau should be at least N times larger than nst*couple*dt'."""
    m = ctx.mdp
    out = []
    if not ctx.dynamics or dt <= 0:
        return out
    nmin = _TC_MIN_STEPS.get(tc)
    if nmin and ctx.integrator not in ("sd", "bd"):
        for tau in m.reals("tau-t") or []:
            if tau < 0:
                continue  # a negative tau-t switches coupling off for that group
            n, explicit = _interval(ctx, "nsttcouple", max(tau, dt), nmin, dt)
            if tau < nmin * n * dt - 1e-9:
                good = int(tau / (nmin * dt)) if tau > 0 else 0
                out.append(ctx.finding(
                    "CL305",
                    f"tau-t = {tau:g} ps is shorter than {nmin} × nsttcouple ({n}{'' if explicit else ', default'}) × dt ({dt:g}) "
                    f"= {nmin * n * dt:g} ps: grompp warns ('For proper integration of the {_TC_LABEL[tc]} thermostat ...').",
                    key="tau-t",
                    fixes=(ctx.fix("nsttcouple", str(good)),) if good >= 1 else (),
                    hint=None if good >= 1 else f"Increase tau-t to at least {nmin * dt:g} ps."))
                break
    nmin = _PC_MIN_STEPS.get(pc)
    if nmin:
        taup = _tau_p(ctx)
        if taup <= 0:
            out.append(ctx.finding("CL305", f"tau-p = {taup:g}: tau-p must be > 0 (grompp stops).", key="tau-p",
                                   fixes=(ctx.fix("tau-p", "5.0"),)))
            return out
        n, explicit = _interval(ctx, "nstpcouple", taup, nmin, dt)
        if taup < nmin * n * dt - 1e-9:
            good = int(taup / (nmin * dt))
            out.append(ctx.finding(
                "CL305",
                f"tau-p = {taup:g} ps is shorter than {nmin} × nstpcouple ({n}{'' if explicit else ', default'}) × dt ({dt:g}) "
                f"= {nmin * n * dt:g} ps: grompp warns ('For proper integration of the {_PC_LABEL[pc]} barostat ...').",
                key="tau-p" if m.is_set("tau-p") else "pcoupl",
                fixes=(ctx.fix("nstpcouple", str(good)),) if good >= 1 else (),
                hint=None if good >= 1 else f"Increase tau-p to at least {nmin * dt:g} ps."))
    return out
