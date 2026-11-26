# SPDX-License-Identifier: GPL-3.0-or-later
"""CL5xx: the pull code (umbrella sampling, steered MD) and module switches."""

from __future__ import annotations

import re

from cactuslint.findings import Fix, Severity
from cactuslint.rules.registry import define, rule

N, W, E, S = Severity.NOTE, Severity.WARNING, Severity.ERROR, Severity.SILENT_ERROR

HUB = "Hub J. S., de Groot B. L., van der Spoel D., J. Chem. Theory Comput. 6, 3713–3720 (2010). g_wham: a free weighted histogram analysis implementation."

GEOMETRY_GROUPS = {
    "distance": 2, "direction": 2, "direction-periodic": 2, "cylinder": 2, "direction-relative": 4,
    "angle": 4, "angle-axis": 2, "dihedral": 6, "transformation": 0,
}
NEEDS_VEC = {"direction", "direction-periodic", "cylinder", "angle-axis"}
POTENTIAL_TYPES = {"umbrella", "flat-bottom", "flat-bottom-high"}

define("CL501", "pull-counts", "pull-ngroups / pull-ncoords missing", E,
       "With pull = yes you need pull-ngroups ≥ 1 and pull-ncoords ≥ 1.")
define("CL502", "pull-coord-groups", "pull-coordN-groups is wrong", E,
       "Each geometry needs a fixed number of group indices (distance: 2, angle: 4, dihedral: 6, ...), and "
       "each index must be between 0 (absolute reference) and pull-ngroups.")
define("CL503", "pull-group-name", "Pull group has no name", E,
       "Every pull group used by a coordinate needs pull-groupN-name (an index group).")
define("CL504", "pull-vec", "Pull geometry needs a vector", E,
       "direction, direction-periodic, cylinder and angle-axis geometries need a non-zero pull-coordN-vec.")
define("CL505", "pull-k-zero", "Umbrella force constant is zero", S,
       "pull-coordN-k defaults to 0. An umbrella potential with k = 0 applies no force: the window samples "
       "freely and the whole umbrella-sampling run is useless.")
define("CL506", "pull-rate", "Pull rate does not fit the simulation type", W,
       "Umbrella windows restrain at a fixed reference (rate = 0). A non-zero rate moves the reference: that is steered MD.")
define("CL507", "pull-start-init", "pull-coordN-start = yes together with a non-zero init", W,
       "With start = yes the initial value of the coordinate is ADDED to init, so the reference becomes "
       "(starting value + init). For a window centred on a chosen value use start = no and init = value; "
       "to restrain at the starting value use start = yes and init = 0.")
define("CL508", "pull-half-box", "Pull distance will exceed half the box", S,
       "For distance/direction geometries the pull distance must stay below half the box. If the reference "
       "grows beyond that, mdrun stops partway through the run (or uses the wrong periodic image).")
define("CL509", "pull-output", "Pull output missing", S,
       "Umbrella sampling is analysed (WHAM) from pullx/pullf files. pull-nstxout = pull-nstfout = 0 writes nothing.")
define("CL510", "pull-k-unusual", "Unusual umbrella force constant", N,
       "Umbrella force constants are typically 500–5000 kJ mol⁻¹ nm⁻². Too weak: windows drift; too strong: windows don't overlap.")
define("CL511", "pull-negative-distance", "Negative pull distance", E,
       "A distance can't be negative: grompp refuses a negative init, and mdrun stops if rate drives the reference below 0.")
define("CL512", "pull-angle-range", "Angle reference out of range", E,
       "Angles must be between 0 and 180 degrees, dihedrals between -180 and 180.")
define("CL513", "module-off", "Settings for a module that is switched off", E,
       "pull-*, awh* and rot-* options are only read when pull / awh / rotation = yes, and only for "
       "groups/coordinates up to the declared count. grompp reports the rest as unknown, and they have no effect.")
define("CL515", "pull-pbc-group", "Pull group spans more than half the box", N,
       "The centre of mass of a group wider than half the box is ill-defined with periodic boundaries "
       "(typical for a membrane as reference group). Set pull-pbc-ref-prev-step-com = yes and a central pull-groupN-pbcatom.")


@rule("CL513", "module-off", "Settings for a module that is switched off", E)
def check_modules(ctx):
    m = ctx.mdp
    out = []
    pull_on, awh_on, rot_on = m.yes("pull"), m.yes("awh"), m.yes("rotation")
    ngroups = m.int("pull-ngroups") or 0
    ncoords = m.int("pull-ncoords") or 0
    nbias = m.int("awh-nbias") or 0
    off_reported = set()
    for e in m.entries:
        n = e.norm
        if n.startswith("pull") and n != "pull":
            if not pull_on:
                if "pull" not in off_reported:
                    off_reported.add("pull")
                    out.append(ctx.finding("CL513", f"'{e.key}' (and other pull settings) are set, but pull = {m.raw('pull') or 'no'}: the pull code is OFF.",
                                           line=e.line, fixes=(ctx.fix("pull", "yes"),) if "umbrella" in ctx.protocols or "pull" in ctx.protocols else (),
                                           hint=None if ("umbrella" in ctx.protocols or "pull" in ctx.protocols) else "Set pull = yes, or delete the pull-* lines."))
                continue
            mg = re.match(r"pullgroup(\d+)", n)
            mc = re.match(r"pullcoord(\d+)", n)
            if mg and int(mg.group(1)) > ngroups and n != "pullgroup" + mg.group(1):
                out.append(ctx.finding("CL513", f"'{e.key}' refers to pull group {mg.group(1)}, but pull-ngroups = {ngroups}.", line=e.line))
            elif mc and int(mc.group(1)) > ncoords:
                out.append(ctx.finding("CL513", f"'{e.key}' refers to pull coordinate {mc.group(1)}, but pull-ncoords = {ncoords}.", line=e.line))
        elif n.startswith("awh") and n != "awh":
            if not awh_on:
                if "awh" not in off_reported:
                    off_reported.add("awh")
                    out.append(ctx.finding("CL513", f"'{e.key}' (and other AWH settings) are set, but awh = {m.raw('awh') or 'no'}: AWH is OFF.", line=e.line,
                                           hint="Set awh = yes, or delete the awh lines."))
                continue
            mb = re.match(r"awh(\d+)", n)
            if mb and int(mb.group(1)) > nbias:
                out.append(ctx.finding("CL513", f"'{e.key}' refers to AWH bias {mb.group(1)}, but awh-nbias = {nbias}.", line=e.line))
        elif n.startswith("rot") and n != "rotation" and not rot_on:
            if "rot" not in off_reported:
                off_reported.add("rot")
                out.append(ctx.finding("CL513", f"'{e.key}' (and other rotation settings) are set, but rotation = no.", line=e.line))
    return out


@rule("CL501", "pull-counts", "pull-ngroups / pull-ncoords missing", E)
def check_pull(ctx):
    m = ctx.mdp
    if not m.yes("pull"):
        return []
    out = []
    ngroups = m.int("pull-ngroups") or 0
    ncoords = m.int("pull-ncoords") or 0
    if ncoords < 1:
        out.append(ctx.finding("CL501", f"pull = yes but pull-ncoords = {ncoords}.", key="pull-ncoords"))
    umbrella = "umbrella" in ctx.protocols
    smd = "pull" in ctx.protocols
    nsteps = m.int("nsteps") or 0
    dt = m.real("dt") or 0.001
    T = nsteps * dt if nsteps > 0 else 0.0
    box = ctx.structure.box_lengths() if ctx.structure and ctx.structure.box else None
    used_groups = set()
    for i in range(1, ncoords + 1):
        p = f"pull-coord{i}-"
        ctype = m.enum(p + "type")
        geom = m.enum(p + "geometry")
        groups = m.ints(p + "groups")
        if groups is None:
            continue
        need = GEOMETRY_GROUPS.get(geom, 2)
        if geom == "transformation":
            pass
        elif len(groups) != need:
            out.append(ctx.finding("CL502", f"{p}geometry = {geom} needs {need} group indices in {p}groups, found {len(groups)}"
                                   + (" (not set)." if not groups else f": {m.raw(p + 'groups')}."),
                                   key=p + "groups" if m.is_set(p + "groups") else p + "geometry"))
        for g in groups:
            if g < 0 or g > ngroups:
                out.append(ctx.finding("CL502", f"{p}groups uses group {g}, but pull-ngroups = {ngroups}.", key=p + "groups"))
            elif g > 0:
                used_groups.add(g)
        if geom in NEEDS_VEC:
            vec = m.reals(p + "vec") or []
            if not vec or all(abs(v) < 1e-12 for v in vec):
                out.append(ctx.finding("CL504", f"{p}geometry = {geom} needs {p}vec (it is {'zero' if vec else 'not set'}).",
                                       key=p + "vec" if m.is_set(p + "vec") else p + "geometry"))
        k = m.real(p + "k") or 0.0
        if ctype in POTENTIAL_TYPES and k == 0.0:
            out.append(ctx.finding("CL505", f"{p}type = {ctype} but {p}k = 0" + ("" if m.is_set(p + "k") else " (not set; default 0)") + ": no force is applied.",
                                   key=p + "k" if m.is_set(p + "k") else p + "type",
                                   severity=S if (umbrella or smd) else W,
                                   hint=f"Set {p}k, e.g. 1000 (kJ mol⁻¹ nm⁻² for distances)."))
        elif ctype == "umbrella" and umbrella and geom in ("distance", "direction", "direction-periodic", "cylinder") and (k < 100 or k > 50000):
            out.append(ctx.finding("CL510", f"{p}k = {k:g} kJ mol⁻¹ nm⁻².", key=p + "k"))
        rate = m.real(p + "rate") or 0.0
        if umbrella and rate != 0.0:
            out.append(ctx.finding("CL506", f"{p}rate = {rate:g} in an umbrella-sampling window: the reference moves during the run (that's steered MD).",
                                   key=p + "rate", fixes=(ctx.fix(p + "rate", "0"),)))
        elif smd and rate == 0.0 and ctype != "constant-force" and ncoords == 1:
            out.append(ctx.finding("CL506", f"{p}rate = 0 in a pulling (SMD) run: nothing is pulled.", key=p + "rate", severity=N))
        init = m.real(p + "init") or 0.0
        start = m.yes(p + "start")
        if start and init != 0.0 and ctype in POTENTIAL_TYPES | {"constraint"}:
            out.append(ctx.finding("CL507", f"{p}start = yes and {p}init = {init:g}: the reference is (starting value + {init:g}), not {init:g}.",
                                   key=p + "init"))
        if geom == "distance":
            if init < 0:
                out.append(ctx.finding("CL511", f"{p}init = {init:g}: a distance can't be negative.", key=p + "init"))
            elif not start and T > 0 and init + rate * T < 0:
                out.append(ctx.finding("CL511", f"With {p}rate = {rate:g} nm/ps the reference distance reaches {init + rate * T:.2f} nm (negative) by the end of the run.",
                                       key=p + "rate", severity=S))
        if geom in ("angle", "angle-axis") and not start and not (0 <= init <= 180):
            out.append(ctx.finding("CL512", f"{p}init = {init:g}° is outside 0–180°.", key=p + "init"))
        if geom == "dihedral" and not (-180 <= init <= 180):
            out.append(ctx.finding("CL512", f"{p}init = {init:g}° is outside -180–180°.", key=p + "init"))
        # half box
        if box and geom in ("distance", "direction", "cylinder") and ctype != "external":
            dims = [w.upper().startswith("Y") for w in (m.words(p + "dim") or ["Y", "Y", "Y"])]
            lengths = [b for b, d in zip(box, dims) if d] or list(box)
            limit = 0.49 * min(lengths)
            final = init + rate * T
            peak = max(abs(init), abs(final))
            if peak >= limit:
                extra = " plus the starting distance" if start else ""
                out.append(ctx.finding("CL508",
                                       f"Pull coordinate {i} reaches {peak:.2f} nm{extra}, but must stay below 0.49 × box = {limit:.2f} nm.",
                                       key=p + "rate" if rate else p + "init",
                                       hint="Use a bigger box along the pull direction, or geometry = direction-periodic."))
            elif start and rate != 0:
                out.append(ctx.finding("CL508",
                                       f"Pull coordinate {i} moves {rate * T:+.2f} nm from its starting value; check that starting value + {rate * T:.2f} nm stays below {limit:.2f} nm (0.49 × box).",
                                       key=p + "rate", severity=N))
    for g in sorted(used_groups):
        if not m.is_set(f"pull-group{g}-name"):
            out.append(ctx.finding("CL503", f"pull group {g} is used but pull-group{g}-name is not set.",
                                   key="pull-ngroups", fixes=()))
    if ngroups < 1 and used_groups:
        out.append(ctx.finding("CL501", f"pull = yes but pull-ngroups = {ngroups}.", key="pull-ngroups"))

    # output
    nx = m.int("pull-nstxout") or 0
    nf = m.int("pull-nstfout") or 0
    if nx == 0 and nf == 0:
        out.append(ctx.finding("CL509", "pull-nstxout = 0 and pull-nstfout = 0: no pull output is written.",
                               key="pull-nstxout", severity=S if umbrella else N,
                               fixes=(Fix(m.written_key("pull-nstxout"), "50"), Fix(m.written_key("pull-nstfout"), "50")),
                               cite=(HUB,)))
    elif umbrella and nx > 1000 and nf > 1000:
        out.append(ctx.finding("CL509", f"pull-nstxout = {nx}: the pull coordinate is saved only every {nx * dt:g} ps.",
                               key="pull-nstxout", severity=N))
    out.extend(_pbc_groups(ctx, used_groups))
    return out


def _pbc_groups(ctx, used_groups):
    m = ctx.mdp
    s = ctx.structure
    out = []
    if s is None or not s.box or ctx.run.index is None:
        return out
    if m.yes("pull-pbc-ref-prev-step-com"):
        return out
    box = s.box_lengths()
    for g in sorted(used_groups):
        name = m.raw(f"pull-group{g}-name")
        atoms = ctx.run.index.atoms(name) if name else None
        if not atoms or len(atoms) < 2 or max(atoms) >= s.natoms:
            continue
        for axis, coords in enumerate((s.x, s.y, s.z)):
            vals = [coords[i] for i in atoms]
            if max(vals) - min(vals) > 0.5 * box[axis]:
                out.append(ctx.finding("CL515", f"Pull group {g} ({name}) spans more than half the box along {'xyz'[axis]}.",
                                       key=f"pull-group{g}-name",
                                       fixes=(ctx.fix("pull-pbc-ref-prev-step-com", "yes"),),
                                       hint=f"Also set pull-group{g}-pbcatom to an atom near the group's centre."))
                break
    return out
