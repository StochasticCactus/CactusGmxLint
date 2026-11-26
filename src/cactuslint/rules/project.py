# SPDX-License-Identifier: GPL-3.0-or-later
"""CL9xx: your own expectations from cactuslint.cfg, plus force-field notices."""

from __future__ import annotations

from cactuslint.findings import Finding, Severity
from cactuslint.rules.registry import check, define, rule

define("CL901", "project-expect", "Value differs from your project file", Severity.SILENT_ERROR,
       "A value pinned in the [ expect ] section of your cactuslint.cfg does not match. The level is "
       "silent-error unless you add @note, @warning or @error to the line.")
define("CL902", "project-file", "Problem in cactuslint.cfg", Severity.WARNING,
       "A line in your project file could not be understood and was ignored.")
define("CL220", "ff-notice", "Force-field note", Severity.NOTE,
       "General remarks about the force field that apply to every run.")


@rule("CL901", "project-expect", "Value differs from your project file", Severity.SILENT_ERROR)
def check_project(ctx):
    out = []
    for exp in ctx.run.config.expectations:
        if not exp.applies(ctx.mdp, ctx.protocols, ctx.stage):
            continue
        f = exp.evaluate(ctx.mdp)
        if f is not None:
            out.append(f)
    return out


@check("run")
def forcefield_notices(run):
    ff = run.ff
    if ff is None or not ff.notices:
        return []
    if run.contexts and not any(c.dynamics for c in run.contexts):
        return []
    return [Finding(rule="CL220", severity=Severity.NOTE, message=f"{ff.name}: {n}") for n in ff.notices]
