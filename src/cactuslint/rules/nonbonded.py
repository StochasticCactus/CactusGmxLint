# SPDX-License-Identifier: GPL-3.0-or-later
"""CL2xx: cut-offs, electrostatics, van der Waals, force-field profiles, box size."""

from __future__ import annotations

from cactuslint.findings import Severity
from cactuslint.rules.registry import check, define, rule

N, W, E, S = Severity.NOTE, Severity.WARNING, Severity.ERROR, Severity.SILENT_ERROR

define("CL201", "group-scheme", "cutoff-scheme = group was removed", E,
       "The group cut-off scheme was removed in GROMACS 2020; grompp refuses it. Use Verlet.")
define("CL202", "rcoulomb-rvdw", "rcoulomb and rvdw not allowed together", E,
       "With the Verlet scheme rcoulomb must equal rvdw, except that rcoulomb may be larger with PME/Ewald. grompp stops otherwise.")
define("CL203", "switch-range", "Switching range is wrong", E,
       "With force-switch or potential-switch, the switch must start (rvdw-switch) before the cut-off (rvdw).")
define("CL204", "plain-cutoff-coulomb", "Plain cut-off electrostatics", W,
       "Truncating electrostatics without a long-range method causes artifacts (ordering of water, "
       "wrong ion distributions). Use PME for atomistic systems.")
define("CL205", "unsupported-verlet", "Interaction type not supported by the Verlet scheme", E,
       "The Verlet cut-off scheme only supports Cut-off, Reaction-field, PME and Ewald electrostatics, "
       "Cut-off and PME van der Waals, and modifiers set with coulomb-modifier / vdw-modifier. "
       "vdwtype = switch / shift are the exception: grompp quietly replaces them with vdwtype = cut-off and "
       "vdw-modifier = potential-switch / force-switch, so they are only a note.")
define("CL224", "pbc-verlet", "Periodic boundary conditions not supported by the Verlet scheme", E,
       "The Verlet scheme needs full periodic boundary conditions (pbc = xyz), or pbc = xy with two walls "
       "(nwall = 2). grompp stops otherwise. For a non-periodic system use a large box with pbc = xyz.")
define("CL225", "nstlist-verlet", "nstlist must be positive with the Verlet scheme", E,
       "With the Verlet scheme the pair list is rebuilt every nstlist steps; nstlist = 0 or negative is refused "
       "by grompp. The value has no effect on accuracy (the buffer is set automatically), so 10 is a safe choice.")
define("CL206", "epsilon-r", "Screened electrostatics in an atomistic simulation", S,
       "epsilon-r scales down every Coulomb interaction. Atomistic force fields with explicit water need epsilon-r = 1.")
define("CL207", "fourier-spacing", "PME grid is coarse", W,
       "fourierspacing above ~0.16 nm makes PME electrostatics noticeably less accurate (default 0.12 nm).")
define("CL208", "verlet-buffer", "Manual Verlet buffer is too small", E,
       "With verlet-buffer-tolerance = -1, rlist must be at least the largest cut-off.")
define("CL209", "ewald-rtol", "Loose Ewald tolerance", W,
       "ewald-rtol controls the real-space/reciprocal split accuracy; the default is 1e-5.")
define("CL211", "ff-vdw-modifier", "vdw-modifier does not match the force field", S, "See the force-field profile (CactusLint --list-ff).")
define("CL212", "ff-rvdw", "rvdw does not match the force field", S, "See the force-field profile.")
define("CL213", "ff-rvdw-switch", "rvdw-switch does not match the force field", S, "See the force-field profile.")
define("CL214", "ff-rcoulomb", "rcoulomb does not match the force field", W, "See the force-field profile.")
define("CL215", "ff-coulombtype", "Electrostatics method does not match the force field", S, "See the force-field profile.")
define("CL216", "ff-dispcorr", "DispCorr does not match the force field", W, "See the force-field profile.")
define("CL217", "ff-epsilon", "Dielectric settings do not match the force field", S, "See the force-field profile.")
define("CL218", "ff-constraints", "Constraints do not match the force field", N, "See the force-field profile.")
define("CL219", "ff-vdwtype", "vdwtype does not match the force field", W, "See the force-field profile.")
define("CL221", "ff-timestep", "Time step unusual for the force field", W, "See the force-field profile.")
define("CL222", "box-too-small", "Box is too small for the cut-off", E,
       "The cut-off must be shorter than half the shortest box vector (and the smallest box height); "
       "otherwise an atom interacts with two copies of the same neighbour. grompp stops.")
define("CL223", "periodic-image", "Protein is close to its own periodic image", W,
       "If the protein comes within one cut-off of its periodic copy it interacts with itself, which is an artifact. "
       "Measured on the starting structure; the protein can rotate later, so leave margin.")

_VERLET_COUL = {"cut-off", "reaction-field", "pme", "ewald"}
_VERLET_VDW = {"cut-off", "pme"}
# grompp: "Replacing vdwtype=Switch by the equivalent combination of vdwtype=Cut-off and vdw_modifier=Potential-switch"
_VDW_REPLACED = {"switch": "potential-switch", "shift": "force-switch"}


@rule("CL201", "group-scheme", "cutoff-scheme = group was removed", E)
def check_nonbonded(ctx):
    m = ctx.mdp
    out = []
    if m.enum("cutoff-scheme") == "group":
        out.append(ctx.finding("CL201", "cutoff-scheme = group no longer exists (removed in GROMACS 2020).",
                               key="cutoff-scheme", fixes=(ctx.fix("cutoff-scheme", "Verlet"),),
                               hint="Use cutoff-scheme = Verlet. Group-scheme settings such as vdwtype = switch become vdw-modifier."))
        return out
    coul = m.enum("coulombtype")
    vdw = m.enum("vdwtype")
    rc = m.real("rcoulomb") or 1.0
    rv = m.real("rvdw") or 1.0

    if coul and coul not in _VERLET_COUL:
        fixes = ()
        if coul in ("pme-switch", "pme-user", "pme-user-switch"):
            fixes = (ctx.fix("coulombtype", "PME"),)
        out.append(ctx.finding("CL205", f"coulombtype = {m.raw('coulombtype')} is not supported with the Verlet scheme.",
                               key="coulombtype", fixes=fixes, hint=None if fixes else "Use PME (atomistic) or reaction-field (Martini)."))
    if vdw in _VDW_REPLACED:
        modifier = _VDW_REPLACED[vdw]
        out.append(ctx.finding("CL205", f"vdwtype = {m.raw('vdwtype')} is an old spelling: grompp replaces it with "
                                        f"vdwtype = cut-off and vdw-modifier = {modifier}.",
                               key="vdwtype", severity=N,
                               fixes=(ctx.fix("vdwtype", "cut-off"), ctx.fix("vdw-modifier", modifier))))
    elif vdw and vdw not in _VERLET_VDW:
        out.append(ctx.finding("CL205", f"vdwtype = {m.raw('vdwtype')} is not supported with the Verlet scheme.",
                               key="vdwtype", hint="Use vdwtype = cut-off with vdw-modifier."))
    cm = m.enum("coulomb-modifier")
    if cm in ("force-switch", "potential-switch", "exact-cutoff"):
        out.append(ctx.finding("CL205", f"coulomb-modifier = {m.raw('coulomb-modifier')} is not supported (only Potential-shift or None).",
                               key="coulomb-modifier", fixes=(ctx.fix("coulomb-modifier", "Potential-shift"),)))
    if m.enum("vdw-modifier") == "exact-cutoff":
        out.append(ctx.finding("CL205", "vdw-modifier = exact-cutoff is not supported with the Verlet scheme.",
                               key="vdw-modifier", fixes=(ctx.fix("vdw-modifier", "Potential-shift"),)))

    # rcoulomb vs rvdw
    if coul in ("pme", "ewald"):
        if rc < rv - 1e-9:
            out.append(ctx.finding("CL202", f"rcoulomb = {rc:g} is shorter than rvdw = {rv:g}.",
                                   key="rcoulomb" if m.is_set("rcoulomb") else "rvdw",
                                   fixes=(ctx.fix("rcoulomb", f"{rv:g}"),)))
    elif coul in ("cut-off", "reaction-field") and abs(rc - rv) > 1e-9:
        out.append(ctx.finding("CL202", f"rcoulomb = {rc:g} and rvdw = {rv:g} must be equal with coulombtype = {m.raw('coulombtype')}.",
                               key="rcoulomb" if m.is_set("rcoulomb") else "rvdw",
                               fixes=(ctx.fix("rcoulomb", f"{rv:g}"),)))

    vm = m.enum("vdw-modifier")
    if vm in ("force-switch", "potential-switch"):
        rsw = m.real("rvdw-switch") or 0.0
        if rsw >= rv - 1e-9:
            out.append(ctx.finding("CL203", f"rvdw-switch = {rsw:g} must be smaller than rvdw = {rv:g}.", key="rvdw-switch"))
        elif rsw == 0.0:
            out.append(ctx.finding("CL203", f"vdw-modifier = {m.raw('vdw-modifier')} with rvdw-switch = 0: the switch starts at 0 nm.",
                                   key="rvdw-switch" if m.is_set("rvdw-switch") else "vdw-modifier", severity=S,
                                   hint="Set rvdw-switch (CHARMM: 1.0 with rvdw = 1.2).",
                                   why="Switching from 0 nm scales down every Lennard-Jones interaction, not just those near the cut-off."))

    if coul == "cut-off" and ctx.atomistic and ctx.dynamics:
        out.append(ctx.finding("CL204", "coulombtype = cut-off (plain truncation) in an atomistic simulation."
                               if m.is_set("coulombtype") else
                               "coulombtype is not set, so GROMACS uses a plain cut-off for electrostatics.",
                               key="coulombtype", fixes=(ctx.fix("coulombtype", "PME"),)))

    eps = m.real("epsilon-r")
    if eps is not None and abs(eps - 1.0) > 1e-9 and ctx.atomistic and not ctx.martini:
        out.append(ctx.finding("CL206", f"epsilon-r = {eps:g}: all electrostatics are scaled down {eps:g}×.",
                               key="epsilon-r", fixes=(ctx.fix("epsilon-r", "1"),)))

    if coul in ("pme", "ewald", "p3m-ad"):
        fs = m.real("fourierspacing")
        if fs is not None and fs > 0.16 and not any(m.int(k) for k in ("fourier-nx", "fourier-ny", "fourier-nz")):
            out.append(ctx.finding("CL207", f"fourierspacing = {fs:g} nm is coarse.", key="fourierspacing",
                                   fixes=(ctx.fix("fourierspacing", "0.12"),)))
        rtol = m.real("ewald-rtol")
        if rtol is not None and rtol > 1e-4:
            out.append(ctx.finding("CL209", f"ewald-rtol = {rtol:g} is loose.", key="ewald-rtol",
                                   fixes=(ctx.fix("ewald-rtol", "1e-5"),)))

    if (m.real("verlet-buffer-tolerance") or 0) < 0:
        rlist = m.real("rlist") or 1.0
        if rlist < max(rc, rv) - 1e-9:
            out.append(ctx.finding("CL208", f"verlet-buffer-tolerance = -1 and rlist = {rlist:g} is smaller than the cut-off {max(rc, rv):g}.",
                                   key="rlist", fixes=(ctx.fix("rlist", f"{max(rc, rv) + 0.1:g}"),)))

    out.extend(_pbc_and_nstlist(ctx))
    out.extend(_box_checks(ctx, max(rc, rv)))
    return out


def _pbc_and_nstlist(ctx):
    """Mirror grompp's Verlet-scheme checks on pbc and nstlist."""
    m = ctx.mdp
    out = []
    pbc = m.enum("pbc")
    nwall = m.int("nwall") or 0
    if pbc == "no":
        out.append(ctx.finding("CL224", "pbc = no is not supported with the Verlet scheme (grompp: 'only full pbc "
                                        "or pbc=xy with walls is supported').", key="pbc",
                               hint="Use pbc = xyz with a box large enough that the molecule never sees its image."))
    elif pbc == "xy" and nwall < 2:
        out.append(ctx.finding("CL224", f"pbc = xy needs two walls (nwall = 2) with the Verlet scheme; nwall = {nwall}.",
                               key="pbc", hint="Use pbc = xyz, or set nwall = 2 with wall-type and wall-atomtype."))
    nstlist = m.int("nstlist")
    if nstlist is not None and nstlist <= 0 and (ctx.dynamics or ctx.minimization):
        out.append(ctx.finding("CL225", f"nstlist = {nstlist}: the Verlet scheme needs nstlist > 0.", key="nstlist",
                               fixes=(ctx.fix("nstlist", "10"),)))
    return out


@check("mdp")
def check_forcefield(ctx):
    ff = ctx.ff
    if ff is None:
        return []
    out = []
    for exp in ff.expectations:
        if not exp.applies(ctx.mdp, ctx.protocols, ctx.stage):
            continue
        f = exp.evaluate(ctx.mdp)
        if f is None:
            continue
        if ctx.stage == "em" and f.severity > N:
            f.severity = N
            f.message += " (minimization only, so this matters little, but keep it consistent with your MD runs)"
        out.append(f)
    return out


def _box_checks(ctx, rc):
    s = ctx.structure
    out = []
    if s is None or not s.box:
        return out
    pbc = ctx.mdp.enum("pbc")
    if pbc == "no":
        return out
    rlist = ctx.mdp.real("rlist") or 0.0
    needed = max(rc, rlist if (ctx.mdp.real("verlet-buffer-tolerance") or 0) < 0 else 0.0)
    limit = s.max_cutoff(pbc)
    if limit is not None and needed >= limit - 1e-9:
        out.append(ctx.finding("CL222",
                               f"The cut-off ({needed:g} nm) is not shorter than half the box in {s.name} (max allowed {limit:.3f} nm).",
                               key="rvdw", hint="Make the box larger (gmx editconf -d) or, for tiny test systems, shorten the cut-off."))
    # Protein vs its periodic image (rectangular boxes only)
    if ctx.dynamics and s.box and all(abs(s.box[i][j]) < 1e-9 for i in range(3) for j in range(3) if i != j):
        prot = _protein_indices(s)
        if len(prot) > 50:
            gaps = []
            for axis, coords in enumerate((s.x, s.y, s.z)):
                vals = [coords[i] for i in prot]
                extent = max(vals) - min(vals)
                L = s.box[axis][axis]
                if extent < L - 0.2:  # not broken over the boundary
                    gaps.append((L - extent, "xyz"[axis]))
            if gaps:
                gap, axis = min(gaps)
                if gap < rc:
                    out.append(ctx.finding("CL223",
                                           f"In {s.name}, the protein is only {gap:.2f} nm from its periodic image along {axis} (cut-off {rc:g} nm).",
                                           key="rvdw", hint="Rebuild the box with more space (gmx editconf -d 1.0 or more)."))
    return out


def _protein_indices(s):
    from cactuslint.residues import PROTEIN

    return [i for i, r in enumerate(s.resname) if r.upper() in PROTEIN]

