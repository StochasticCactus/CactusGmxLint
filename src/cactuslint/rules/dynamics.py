# SPDX-License-Identifier: GPL-3.0-or-later
"""CL1xx: integrator, time step, constraints, velocities, output."""

from __future__ import annotations

from cactuslint.findings import Severity
from cactuslint.rules.registry import define, rule

N, W, E, S = Severity.NOTE, Severity.WARNING, Severity.ERROR, Severity.SILENT_ERROR

HMR_CITE = ("Hopkins C. W. et al., J. Chem. Theory Comput. 11, 1864–1874 (2015). Long-time-step molecular dynamics through hydrogen mass repartitioning.",)

define("CL101", "dt-without-constraints", "Time step > 1 fs without constraints", E,
       "Bonds to hydrogen vibrate with a period of about 10 fs. Without constraints, a 2 fs step "
       "cannot integrate them: grompp warns that bonds oscillate faster than 10× the time step "
       "('Maybe you forgot to change the constraints mdp option'), and if forced the run is inaccurate or crashes.")
define("CL102", "dt-needs-hmr", "Time step > 2 fs without hydrogen mass repartitioning", S,
       "4 fs steps are only stable when hydrogen masses are increased (HMR) and X–H bonds are constrained. "
       "With normal hydrogen masses the integration is inaccurate and often crashes later.")
define("CL103", "dt-too-large", "Time step too large", S,
       "Even with hydrogen mass repartitioning, atomistic time steps above about 4 fs are unstable. "
       "A coarse-grained-sized step with an atomistic force field is almost always a mistake.")
define("CL104", "sd-ignores-tcoupl", "sd integrator ignores tcoupl", N,
       "The sd (stochastic dynamics) integrator is itself a thermostat; grompp sets tcoupl to no.")
define("CL105", "sd-friction", "Strong friction with the sd integrator", W,
       "For sd, tau-t is the inverse friction. A small tau-t means strong friction, which slows down "
       "diffusion and conformational changes (kinetics become wrong). The GROMACS manual suggests about 2 ps.")
define("CL106", "minimizer-settings", "Settings ignored or not allowed during minimization", N,
       "Energy minimization ignores thermostats, barostats and velocity generation. "
       "Conjugate gradients and L-BFGS cannot handle constraints.")
define("CL107", "nsteps", "Number of steps looks wrong", W,
       "nsteps = 0 does nothing; nsteps = -1 runs until you stop it.")
define("CL108", "gen-vel-continuation", "gen-vel = yes together with continuation = yes", E,
       "Generating new velocities contradicts continuing a previous run; grompp (2022 and later) stops with an error. "
       "Use gen-vel = yes, continuation = no for the first run after minimization, "
       "and gen-vel = no, continuation = yes when continuing.")
define("CL109", "gen-temp", "gen-temp differs from ref-t", W,
       "New velocities are drawn at gen-temp. If that differs from the thermostat temperature the "
       "system starts too hot or too cold.")
define("CL110", "fixed-seed", "Fixed random seed", N,
       "With a fixed gen-seed or ld-seed every copy of this run gets identical random numbers. "
       "Use -1 for independent replicas (GROMACS picks a random seed).")
define("CL111", "mttk", "MTTK barostat restrictions", E,
       "MTTK pressure coupling only works with the md-vv / md-vv-avek integrators and without constraints.")
define("CL112", "andersen", "Andersen thermostat restrictions", E,
       "Andersen thermostats only work with md-vv / md-vv-avek; plain andersen cannot be used with constraints "
       "(use andersen-massive).")
define("CL113", "angular-comm", "Removing rotation in a periodic system", E,
       "comm-mode = angular removes overall rotation, which is not meaningful with periodic boundary "
       "conditions and can cause artifacts. grompp warns, so it needs -maxwarn.")
define("CL114", "no-trajectory", "Production run saves no trajectory", W,
       "Neither nstxout-compressed nor nstxout is set, so the run writes no coordinates you can analyze.")
define("CL115", "output-size", "Trajectory output will be very large", W,
       "Estimated from the number of atoms, the output frequency and the run length.")
define("CL116", "no-energy-output", "No energy output", N,
       "nstenergy = 0 means no .edr energies; you cannot check temperature, pressure or density afterwards.")
define("CL117", "no-comm-removal", "No center-of-mass motion removal", E,
       "With comm-mode = none, rounding errors build up kinetic energy in the center-of-mass motion. grompp warns "
       "(so it needs -maxwarn) for md runs longer than 10 steps, unless something fixes the absolute position "
       "(position restraints, freeze groups) or the integrator is sd/bd.")
define("CL118", "energy-intervals", "Energy output intervals are not multiples of nstcalcenergy", E,
       "grompp first lowers nstcalcenergy to nstenergy (and nstdhdl) when those are smaller, then requires "
       "nstenergy and nstdhdl to be multiples of it. Otherwise it warns and changes them (so it needs -maxwarn).")


@rule("CL101", "dt-without-constraints", "Time step > 1 fs without constraints", E)
def check_dynamics(ctx):
    m = ctx.mdp
    out = []
    integ = ctx.integrator
    dt = m.real("dt") or 0.001
    constraints = m.enum("constraints")
    dt_fs = dt * 1000

    if ctx.dynamics and ctx.atomistic and not ctx.martini:
        if dt > 0.00101 and constraints == "none":
            out.append(ctx.finding(
                "CL101",
                f"dt = {m.raw('dt')} ps ({dt_fs:g} fs) with constraints = none.",
                key="constraints" if m.is_set("constraints") else "dt",
                fixes=(ctx.fix("constraints", "all-bonds" if (ctx.ff and ctx.ff.family == "gromos") else "h-bonds"),),
                hint=f"Set constraints = {'all-bonds' if (ctx.ff and ctx.ff.family == 'gromos') else 'h-bonds'} (or use dt = 0.001)."))
        if dt > 0.0041:
            out.append(ctx.finding(
                "CL103",
                f"dt = {m.raw('dt')} ps ({dt_fs:g} fs) is too large for an atomistic simulation"
                + (f" with {ctx.ff.name}." if ctx.ff else "."),
                key="dt", fixes=(ctx.fix("dt", "0.002"),),
                hint="Use 0.002 (or 0.004 with hydrogen mass repartitioning)."))
        elif dt > 0.00201:
            hmr = _hmr_state(ctx)
            if hmr is False:
                out.append(ctx.finding(
                    "CL102",
                    f"dt = {m.raw('dt')} ps ({dt_fs:g} fs), but the hydrogens in your topology have normal masses (no HMR).",
                    key="dt", fixes=(ctx.fix("dt", "0.002"),),
                    hint="Use dt = 0.002, or repartition hydrogen masses"
                         + (" (mass-repartition-factor = 3)." if ctx.gmx >= (2024, 0) else " (e.g. with ParmEd's HMassRepartition)."),
                    cite=HMR_CITE))
            elif hmr is None:
                out.append(ctx.finding(
                    "CL102",
                    f"dt = {m.raw('dt')} ps ({dt_fs:g} fs) needs hydrogen mass repartitioning, and I can't see your topology to check it.",
                    key="dt", severity=W,
                    hint="Pass the topology with -p so I can check the hydrogen masses"
                         + (", or set mass-repartition-factor = 3." if ctx.gmx >= (2024, 0) else "."),
                    cite=HMR_CITE))
    if not ctx.atomistic and ctx.ff is None and ctx.dynamics and dt > 0.04:
        out.append(ctx.finding("CL103", f"dt = {m.raw('dt')} ps is large even for a coarse-grained model.", key="dt"))

    # sd integrator
    if integ == "sd":
        if m.is_set("tcoupl") and m.enum("tcoupl") != "no":
            out.append(ctx.finding("CL104", f"integrator = sd already controls temperature; {ctx.show('tcoupl')} is ignored.",
                                   key="tcoupl", fixes=(ctx.fix("tcoupl", "no"),)))
        taus = m.reals("tau-t") or []
        small = [t for t in taus if 0 < t < 0.5]
        if small:
            out.append(ctx.finding("CL105", f"tau-t = {m.raw('tau-t')} with the sd integrator means strong friction.",
                                   key="tau-t", hint="Use tau-t = 2 (ps) unless you want Langevin-like damping on purpose."))

    # minimization
    if ctx.minimization:
        ignored = []
        for key in ("tcoupl", "pcoupl"):
            if m.is_set(key) and m.enum(key) != "no":
                ignored.append(ctx.show(key))
        if m.yes("gen-vel"):
            ignored.append(ctx.show("gen-vel"))
        if ignored:
            lines = [m.line(k) for k in ("tcoupl", "pcoupl", "gen-vel") if m.line(k)]
            out.append(ctx.finding("CL106", f"Minimization ignores: {', '.join(ignored)}.",
                                   line=min(lines) if lines else None))
        if integ in ("cg", "l-bfgs") and constraints != "none":
            out.append(ctx.finding("CL106", f"integrator = {integ} cannot handle {ctx.show('constraints')}.",
                                   key="constraints", severity=E, fixes=(ctx.fix("constraints", "none"),),
                                   hint="Use constraints = none (and define = -DFLEXIBLE for flexible water), or integrator = steep."))

    # nsteps
    nsteps = m.int("nsteps")
    if nsteps is not None and (ctx.dynamics or ctx.minimization):
        if nsteps == 0:
            out.append(ctx.finding("CL107", "nsteps = 0: this run will not do anything." if m.is_set("nsteps")
                                   else "nsteps is not set (default 0): this run will not do anything.", key="nsteps"))
        elif nsteps < 0:
            out.append(ctx.finding("CL107", f"nsteps = {nsteps}: the run never ends on its own.", key="nsteps", severity=N,
                                   hint="Fine with mdrun -maxh or when you stop it yourself."))

    # velocities
    if ctx.dynamics:
        if m.yes("gen-vel") and m.yes("continuation"):
            out.append(ctx.finding("CL108", "gen-vel = yes and continuation = yes contradict each other"
                                   + (" (grompp stops)." if ctx.gmx >= (2022, 0) else "."), key="continuation",
                                   severity=E if ctx.gmx >= (2022, 0) else W,
                                   hint="First run after minimization: gen-vel = yes, continuation = no. Continuing: gen-vel = no, continuation = yes."))
        if m.yes("gen-vel") and (m.enum("tcoupl") != "no" or integ in ("sd", "bd")):
            ref = m.reals("ref-t") or []
            gen = m.real("gen-temp")
            if ref and gen is not None and abs(gen - max(ref)) > 1.0:
                out.append(ctx.finding("CL109", f"gen-temp = {gen:g} K but ref-t = {m.raw('ref-t')} K.",
                                       key="gen-temp" if m.is_set("gen-temp") else "gen-vel",
                                       fixes=(ctx.fix("gen-temp", f"{max(ref):g}"),)))
        if m.yes("gen-vel") and (m.int("gen-seed") or -1) != -1:
            out.append(ctx.finding("CL110", f"gen-seed = {m.raw('gen-seed')}: every copy of this run gets identical starting velocities.",
                                   key="gen-seed", fixes=(ctx.fix("gen-seed", "-1"),)))
        if integ in ("sd", "bd") and (m.int("ld-seed") or -1) != -1:
            out.append(ctx.finding("CL110", f"ld-seed = {m.raw('ld-seed')}: every copy of this run gets identical random forces.",
                                   key="ld-seed", fixes=(ctx.fix("ld-seed", "-1"),)))

    # MTTK / Andersen
    if m.enum("pcoupl") == "mttk":
        if integ not in ("md-vv", "md-vv-avek"):
            out.append(ctx.finding("CL111", f"pcoupl = MTTK needs integrator = md-vv (you have {integ}).", key="pcoupl",
                                   hint="Use pcoupl = C-rescale with integrator = md."))
        if constraints != "none":
            out.append(ctx.finding("CL111", f"pcoupl = MTTK does not work with {ctx.show('constraints')}.", key="pcoupl",
                                   hint="Use pcoupl = C-rescale."))
    tc = m.enum("tcoupl")
    if tc in ("andersen", "andersen-massive"):
        if integ not in ("md-vv", "md-vv-avek"):
            out.append(ctx.finding("CL112", f"tcoupl = {tc} needs integrator = md-vv (you have {integ}).", key="tcoupl",
                                   fixes=(ctx.fix("tcoupl", "v-rescale"),)))
        if tc == "andersen" and constraints != "none":
            out.append(ctx.finding("CL112", "tcoupl = andersen cannot be used with constraints.", key="tcoupl",
                                   fixes=(ctx.fix("tcoupl", "andersen-massive"),)))

    if m.enum("comm-mode") == "angular" and m.enum("pbc") != "no":
        out.append(ctx.finding("CL113", f"comm-mode = angular with pbc = {m.enum('pbc')}: grompp warns, so it needs -maxwarn.",
                               key="comm-mode", fixes=(ctx.fix("comm-mode", "linear"),)))
    out.extend(_comm_none(ctx))
    out.extend(_energy_intervals(ctx))
    out.extend(_dimension_counts(ctx))

    # Output
    if ctx.dynamics and ctx.production:
        if (m.int("nstxout-compressed") or 0) == 0 and (m.int("nstxout") or 0) == 0:
            sev = N if ("umbrella" in ctx.protocols or "fep" in ctx.protocols) else W
            out.append(ctx.finding("CL114", "This run saves no trajectory (nstxout-compressed and nstxout are both 0).",
                                   key="nstxout-compressed", severity=sev,
                                   hint="Set e.g. nstxout-compressed = 5000 (every 10 ps with dt = 2 fs)."))
        if m.is_set("nstenergy") and (m.int("nstenergy") or 0) == 0:
            out.append(ctx.finding("CL116", "nstenergy = 0: no energies are written.", key="nstenergy"))
    if ctx.dynamics:
        est = output_estimate(ctx)
        if est and est["total_gb"] > 50:
            out.append(ctx.finding("CL115", f"Estimated trajectory output is about {est['total_gb']:.0f} GB ({est['detail']}).",
                                   key="nstxout" if est["trr_gb"] > est["xtc_gb"] else "nstxout-compressed",
                                   hint="Write full-precision frames (nstxout/nstvout/nstfout) rarely; use nstxout-compressed for analysis."))
    return out


def _hmr_state(ctx) -> bool | None:
    """True = HMR in use, False = normal H masses, None = can't tell."""
    m = ctx.mdp
    if (m.real("mass-repartition-factor") or 1.0) > 1.5:
        return True
    top = ctx.topology
    if top is None:
        return None
    hmax = None
    for name, _, _, _ in top.molecules:
        mt = top.moltype(name)
        if mt is None or mt.has_settles:
            continue
        for atom in mt.atoms:
            mass = top.atom_mass(atom)
            if mass is None:
                continue
            from cactuslint.residues import is_hydrogen

            if is_hydrogen(atom.name, mass) and mass > 0.5:
                hmax = mass if hmax is None else max(hmax, mass)
    if hmax is None:
        return None
    return hmax > 2.0


def output_estimate(ctx) -> dict | None:
    """Rough output size: xtc ~ 4 bytes/atom/frame, trr ~ 12 bytes/atom/frame per x, v, f."""
    natoms = None
    if ctx.structure is not None and ctx.structure.natoms:
        natoms = ctx.structure.natoms
    elif ctx.topology is not None:
        natoms = ctx.topology.natoms
    m = ctx.mdp
    nsteps = m.int("nsteps") or 0
    if not natoms or nsteps <= 0:
        return None
    xtc_atoms = natoms
    grps = m.words("compressed-x-grps")
    if grps:
        groups = ctx.groups()
        if groups is not None:
            sizes = [len(groups.atoms(g) or []) for g in grps]
            if all(sizes):
                xtc_atoms = sum(sizes)
    nxtc = m.int("nstxout-compressed") or 0
    xtc_frames = nsteps // nxtc + 1 if nxtc > 0 else 0
    xtc_gb = xtc_frames * xtc_atoms * 4 / 1e9
    trr_gb = 0.0
    parts = []
    for key in ("nstxout", "nstvout", "nstfout"):
        n = m.int(key) or 0
        if n > 0:
            frames = nsteps // n + 1
            trr_gb += frames * natoms * 12 / 1e9
            parts.append(f"{key}: {frames:,} frames")
    if nxtc > 0:
        parts.insert(0, f"xtc: {xtc_frames:,} frames")
    return {
        "xtc_gb": xtc_gb,
        "trr_gb": trr_gb,
        "total_gb": xtc_gb + trr_gb,
        "xtc_frames": xtc_frames,
        "detail": ", ".join(parts) + f", {natoms:,} atoms",
    }


def _comm_none(ctx):
    """grompp warns about comm-mode = none unless there is an absolute reference."""
    m = ctx.mdp
    if m.enum("comm-mode") != "none" or ctx.integrator not in ("md", "md-vv", "md-vv-avek"):
        return []
    nsteps = m.int("nsteps")
    if nsteps is None or nsteps <= 10:
        return []
    if ctx.posres_defined or m.is_set("freezegrps"):
        return []
    return [ctx.finding("CL117", "comm-mode = none: center-of-mass motion is never removed. grompp warns, so it needs -maxwarn.",
                        key="comm-mode", fixes=(ctx.fix("comm-mode", "linear"),))]


def _energy_intervals(ctx):
    """Mirror grompp's nstcalcenergy / nstenergy / nstdhdl adjustment."""
    m = ctx.mdp
    if not ctx.dynamics:
        return []
    calc = m.int("nstcalcenergy")
    if calc is None or calc <= 0:
        return []
    nstenergy = m.int("nstenergy") or 0
    fep = m.enum("free-energy") not in ("", "no")
    nstdhdl = (m.int("nstdhdl") or 0) if fep else 0
    smaller = [n for n in (nstenergy, nstdhdl) if 0 < n < calc]
    if smaller:
        calc = min(n for n in (nstenergy, nstdhdl) if n > 0)  # grompp: "Setting nstcalcenergy equal to ..."
    out = []
    for key, value in (("nstdhdl", nstdhdl), ("nstenergy", nstenergy)):
        if value > 0 and value % calc != 0:
            fixed = (value // calc + 1) * calc
            out.append(ctx.finding(
                "CL118",
                f"{ctx.k(key)} = {value} is not a multiple of nstcalcenergy ({calc}): grompp warns and changes it to {fixed}.",
                key=key if m.is_set(key) else "nstcalcenergy", fixes=(ctx.fix(key, str(fixed)),)))
    return out


def _dimension_counts(ctx):
    """freezedim needs 3 Y/N per freeze group, accelerate 3 numbers per acceleration group (grompp stops otherwise)."""
    m = ctx.mdp
    out = []
    for groups_key, values_key in (("freezegrps", "freezedim"), ("acc-grps", "accelerate")):
        groups = m.words(groups_key) if m.is_set(groups_key) else []
        values = m.words(values_key) if m.is_set(values_key) else []
        if not groups and not values:
            continue
        if len(values) != 3 * len(groups):
            out.append(ctx.finding(
                "CL005",
                f"{ctx.k(values_key)} needs 3 values per group in {ctx.k(groups_key)} ({len(groups)} group(s) → "
                f"{3 * len(groups)} values), found {len(values)}.",
                key=values_key if m.is_set(values_key) else groups_key))
    return out
