# SPDX-License-Identifier: GPL-3.0-or-later
"""CL7xx: AWH, and reminders for replica exchange / REST2 / metadynamics."""

from __future__ import annotations

from cactuslint.findings import Finding, Severity
from cactuslint.rules.registry import define, rule

N, W, E, S = Severity.NOTE, Severity.WARNING, Severity.ERROR, Severity.SILENT_ERROR

define("CL701", "awh-needs-pull", "AWH without the pull code", E,
       "AWH biases pull coordinates, so it needs pull = yes (unless it only biases the free-energy lambda).")
define("CL702", "awh-pull-provider", "Pull coordinate not handed to AWH", E,
       "A pull coordinate used by AWH must have pull-coordN-type = external and pull-coordN-potential-provider = AWH.")
define("CL703", "awh-range", "AWH interval is wrong", E,
       "awhN-dimM-start must be smaller than awhN-dimM-end, and pull-based dimensions need a force constant.")
define("CL704", "awh-diffusion", "AWH diffusion constant not set", N,
       "awhN-dimM-diffusion sets how fast AWH initially explores the coordinate; a value far off makes convergence slow.")
define("CL709", "mdrun-reminder", "Reminder: settings that are not in the .mdp", N,
       "Replica exchange, REST2 and PLUMED are switched on with mdrun flags and extra files, so they "
       "can't be checked from the .mdp. This note lists what to double-check.")


@rule("CL701", "awh-needs-pull", "AWH without the pull code", E)
def check_awh(ctx):
    m = ctx.mdp
    if not m.yes("awh"):
        return []
    out = []
    nbias = m.int("awh-nbias") or 1
    for b in range(1, nbias + 1):
        ndim = m.int(f"awh{b}-ndim") or 1
        for d in range(1, ndim + 1):
            p = f"awh{b}-dim{d}-"
            provider = m.enum(p + "coord-provider")
            if provider == "pull":
                if not m.yes("pull"):
                    out.append(ctx.finding("CL701", f"{p}coord-provider = pull but pull = no.", key="awh", fixes=(ctx.fix("pull", "yes"),)))
                idx = m.int(p + "coord-index") or 1
                c = f"pull-coord{idx}-"
                if m.enum(c + "type") != "external" or (m.raw(c + "potential-provider") or "").lower() != "awh":
                    out.append(ctx.finding("CL702", f"AWH bias {b} uses pull coordinate {idx}, which needs {c}type = external and {c}potential-provider = AWH.",
                                           key=c + "type" if m.is_set(c + "type") else p + "coord-index",
                                           fixes=(ctx.fix(c + "type", "external"), ctx.fix(c + "potential-provider", "AWH"))))
                if (m.real(p + "force-constant") or 0) <= 0:
                    out.append(ctx.finding("CL703", f"{p}force-constant is not set (or 0).", key=p + "force-constant" if m.is_set(p + "force-constant") else "awh"))
            start, end = m.real(p + "start") or 0.0, m.real(p + "end") or 0.0
            if start >= end:
                out.append(ctx.finding("CL703", f"{p}start = {start:g} is not smaller than {p}end = {end:g}.",
                                       key=p + "end" if m.is_set(p + "end") else "awh"))
            if not m.is_set(p + "diffusion"):
                out.append(ctx.finding("CL704", f"{p}diffusion is not set.", key="awh"))
    return out


@rule("CL709", "mdrun-reminder", "Reminder: settings that are not in the .mdp", N, scope="run")
def reminders(run):
    sims = set(run.cli_sims)
    for ctx in run.contexts:
        sims |= ctx.protocols
    items = []
    calc = None
    if run.contexts:
        calc = run.contexts[0].mdp.int("nstcalcenergy")
    if "remd" in sims:
        items.append(f"T-REMD: run with 'gmx mdrun -multidir ... -replex N' where N is a multiple of nstcalcenergy ({calc}).")
    if "rest2" in sims:
        items.append("REST2: every replica needs its own scaled topology (plumed partial_tempering) and "
                     "'gmx mdrun -multidir ... -plumed plumed.dat -hrex -replex N'.")
    if "metad" in sims:
        items.append("Metadynamics: remember 'gmx mdrun -plumed plumed.dat' with a PLUMED-patched GROMACS; the bias settings live in plumed.dat.")
    if not items:
        return []
    return [Finding(rule="CL709", severity=N, message=" ".join(items))]
