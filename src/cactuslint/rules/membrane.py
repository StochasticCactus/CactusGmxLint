# SPDX-License-Identifier: GPL-3.0-or-later
"""CL6xx: membrane / bilayer simulations."""

from __future__ import annotations

from cactuslint.findings import Severity
from cactuslint.rules.registry import define, rule

N, W, E, S = Severity.NOTE, Severity.WARNING, Severity.ERROR, Severity.SILENT_ERROR

KIM = "Kim H., Fábián B., Hummer G., J. Chem. Theory Comput. 19, 8919–8929 (2023). Neighbor list artifacts in molecular dynamics simulations."

define("CL601", "membrane-isotropic", "Bilayer with isotropic pressure coupling", S,
       "A bilayer's area (xy) and thickness (z) must relax independently. Isotropic coupling scales all three "
       "directions together, which puts the membrane under tension and gives the wrong area per lipid.")
define("CL602", "membrane-comm", "Membrane and solvent share one centre-of-mass group", N,
       "With a single COM-removal group, the membrane and the water can drift relative to each other. "
       "CHARMM-GUI removes COM motion separately (e.g. comm-grps = Membrane Water_and_ions).")
define("CL603", "membrane-fixed-area", "Membrane area is fixed", N,
       "A zero xy compressibility keeps the box area constant (NPAT / constant area). Make sure that is intended.")
define("CL604", "membrane-anisotropic", "Anisotropic pressure coupling for a bilayer", N,
       "Fully anisotropic coupling lets the box shear and deform; bilayers normally use semiisotropic.")
define("CL605", "martini-buffer", "Martini membranes and the Verlet buffer", N,
       "Kim, Fábián & Hummer (2023) showed that GROMACS' default Verlet buffer can cause artifacts (pressure "
       "imbalance, membrane undulations) in coarse-grained membranes. GROMACS 2023 added "
       "verlet-buffer-pressure-tolerance to fix this; with older versions use a smaller nstlist or a larger rlist.")
define("CL606", "membrane-net-charge", "Charged membrane system", W,
       "With PME, a net charge is neutralized by a uniform background charge, which causes artifacts in "
       "heterogeneous systems like membranes. Add counter-ions.")


@rule("CL601", "membrane-isotropic", "Bilayer with isotropic pressure coupling", S)
def check_membrane(ctx):
    if "membrane" not in ctx.protocols or not ctx.dynamics:
        return []
    m = ctx.mdp
    out = []
    pc = m.enum("pcoupl")
    ptype = m.enum("pcoupltype")
    if pc not in ("", "no"):
        if ptype == "isotropic":
            comp = (m.reals("compressibility") or [None])[0]
            refp = (m.reals("ref-p") or [None])[0]
            comp_s = m.words("compressibility")[0] if comp is not None else (f"{ctx.ff.typical_compressibility:g}" if ctx.ff else "4.5e-5")
            refp_s = m.words("ref-p")[0] if refp is not None else "1.0"
            out.append(ctx.finding("CL601", "Membrane system with pcoupltype = isotropic.",
                                   key="pcoupltype" if m.is_set("pcoupltype") else "pcoupl",
                                   fixes=(ctx.fix("pcoupltype", "semiisotropic"),
                                          ctx.fix("ref-p", f"{refp_s} {refp_s}"),
                                          ctx.fix("compressibility", f"{comp_s} {comp_s}"))))
        elif ptype == "anisotropic":
            out.append(ctx.finding("CL604", "Membrane system with pcoupltype = anisotropic.", key="pcoupltype"))
        elif ptype == "semiisotropic":
            comps = m.reals("compressibility") or []
            if len(comps) == 2 and comps[0] == 0:
                out.append(ctx.finding("CL603", "compressibility in xy is 0: the membrane area cannot change.", key="compressibility"))
    comm = m.words("comm-grps")
    if ctx.stage != "em" and (not comm or (len(comm) == 1 and comm[0].lower() == "system")) and m.enum("comm-mode") != "none":
        out.append(ctx.finding("CL602", "comm-grps = " + (" ".join(comm) if comm else "System (default)") + " in a membrane system.",
                               key="comm-grps" if m.is_set("comm-grps") else None))
    if ctx.martini:
        vbpt = m.real("verlet-buffer-pressure-tolerance")
        if ctx.gmx < (2023, 0) or (vbpt is not None and vbpt < 0 and m.is_set("verlet-buffer-pressure-tolerance")):
            out.append(ctx.finding("CL605", "Martini membrane: check the Verlet buffer settings.",
                                   key="verlet-buffer-pressure-tolerance" if m.is_set("verlet-buffer-pressure-tolerance") else "nstlist",
                                   hint="Use GROMACS 2023 or newer (verlet-buffer-pressure-tolerance), or set nstlist = 10 with a larger rlist.",
                                   cite=(KIM,)))
    top = ctx.topology
    if top is not None and m.enum("coulombtype") in ("pme", "ewald"):
        q = top.total_charge()
        if q is not None and abs(q) > 0.5 and abs(q - round(q)) < 0.01:
            out.append(ctx.finding("CL606", f"The membrane system has a net charge of {q:+.0f} e.", key=None,
                                   hint="Neutralize with gmx genion -neutral."))
    return out
