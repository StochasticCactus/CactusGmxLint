# SPDX-License-Identifier: GPL-3.0-or-later
"""Turning findings into output: readable colored text, JSON, or GitHub annotations.

Text layout rules (made to be hard to miss things):
* one block per finding, blank line between blocks, a colored bar down the left;
* most dangerous first inside each file;
* identical findings are folded into one block with a count (×63);
* a colored summary with counts per level at the end.
"""

from __future__ import annotations

import json
import shutil
import textwrap
from collections import OrderedDict
from pathlib import Path

from cactuslint import __version__
from cactuslint.findings import Finding, Severity
from cactuslint.style import Painter

ORDER = [Severity.SILENT_ERROR, Severity.ERROR, Severity.WARNING, Severity.NOTE]
PLURAL = {
    Severity.SILENT_ERROR: ("silent error", "silent errors"),
    Severity.ERROR: ("error", "errors"),
    Severity.WARNING: ("warning", "warnings"),
    Severity.NOTE: ("note", "notes"),
}


def counts(findings: list[Finding]) -> dict[Severity, int]:
    out = {s: 0 for s in ORDER}
    for f in findings:
        out[f.severity] += 1
    return out


def _width() -> int:
    return max(60, min(shutil.get_terminal_size((100, 24)).columns, 110))


def run_summary(ctx) -> list[str]:
    """Two or three plain-language lines describing what this MDP will do."""
    from cactuslint.rules.dynamics import output_estimate

    m = ctx.mdp
    lines = []
    integ = ctx.integrator
    stage = {"em": "energy minimization", "nvt": "NVT equilibration", "npt": "NPT equilibration", "production": "production"}[ctx.stage]
    lines.append(f"Stage: {stage} (from {ctx.stage_source})")
    if ctx.minimization:
        lines.append(f"{integ} · up to {m.int('nsteps') or 0:,} steps · emtol {m.raw('emtol')}")
        return lines
    if not ctx.dynamics:
        lines.append(f"integrator {integ}")
        return lines
    dt = m.real("dt") or 0.001
    nsteps = m.int("nsteps") or 0
    if nsteps > 0:
        ps = nsteps * dt
        length = f"{ps / 1000:g} ns" if ps >= 1000 else f"{ps:g} ps"
        steps = f"{nsteps:,} steps = {length}"
    elif nsteps < 0:
        steps = "runs until stopped"
    else:
        steps = "0 steps"
    lines.append(f"{integ} · dt {dt * 1000:g} fs · {steps}")
    tc = m.enum("tcoupl")
    parts = []
    if integ in ("sd", "bd"):
        parts.append(f"{integ} thermostat {m.raw('ref-t') or '?'} K")
    elif tc and tc != "no":
        parts.append(f"{m.raw('tcoupl')} {m.raw('ref-t') or '?'} K")
    else:
        parts.append("no thermostat")
    pc = m.enum("pcoupl")
    if pc and pc != "no":
        parts.append(f"{m.raw('pcoupl')} {m.raw('ref-p') or '?'} bar ({m.enum('pcoupltype')})")
    else:
        parts.append("constant volume")
    if ctx.posres_defined:
        parts.append(f"restraints: {m.raw('define')}")
    lines.append(" · ".join(parts))
    est = output_estimate(ctx)
    nx = m.int("nstxout-compressed") or 0
    if nx > 0:
        txt = f"Trajectory: every {nx * dt:g} ps"
        if est:
            txt += f" → {est['xtc_frames']:,} frames, about {_size(est['xtc_gb'])}"
        if est and est["trr_gb"] > 0.01:
            txt += f" (+ {_size(est['trr_gb'])} full-precision .trr)"
        lines.append(txt)
    return lines


def _size(gb: float) -> str:
    if gb >= 1:
        return f"{gb:.1f} GB"
    if gb >= 0.001:
        return f"{gb * 1000:.0f} MB"
    return "< 1 MB"


def render_text(run, findings: list[Finding], painter: Painter, *, show_all: bool = False, brief: bool = False,
                quiet: bool = False, max_per_rule: int = 8) -> str:
    p = painter
    width = _width()
    out: list[str] = []
    h = run.header
    if not quiet:
        out.append(p.bold(f"CactusLint {__version__}") + p.dim("  ·  a prickly linter for GROMACS inputs"))
        out.append(f"  Force field   {h.forcefield}")
        out.append(f"  Simulation    {h.sims}")
        out.append(f"  GROMACS       {h.gromacs}")
        if h.config:
            out.append(f"  Project file  {h.config}")
        out.append("")

    sections: OrderedDict[str | None, list[Finding]] = OrderedDict()
    for path in h.files:
        sections[path] = []
    for f in findings:
        sections.setdefault(f.file, []).append(f)
    ctx_by_path = {c.mdp.path: c for c in run.contexts}

    if not quiet:
        for path, items in sections.items():
            title = Path(path).name if path else "Across files"
            if path is None and not items:
                continue
            out.append(p.header(f"━━ {title} " + "━" * max(3, width - len(title) - 4)) if p.unicode
                       else p.header(f"== {title} " + "=" * max(3, width - len(title) - 4)))
            ctx = ctx_by_path.get(path or "")
            if ctx is not None:
                for line in run_summary(ctx):
                    out.append("  " + p.dim(line))
            if not items:
                out.append("  " + p.good(("✔ " if p.unicode else "") + "Nothing found."))
                out.append("")
                continue
            out.append("")
            out.extend(_render_items(items, p, width, show_all, brief, max_per_rule))
    out.extend(_summary(findings, p, width))
    return "\n".join(out) + "\n"


def _fold(items: list[Finding]) -> list[tuple[Finding, list[int | None]]]:
    folded: OrderedDict[tuple, tuple[Finding, list]] = OrderedDict()
    for f in items:
        key = (f.rule, f.severity, f.message, f.fix_text())
        if key in folded:
            folded[key][1].append(f.line)
        else:
            folded[key] = (f, [f.line])
    return list(folded.values())


def _render_items(items, p: Painter, width, show_all, brief, max_per_rule):
    out = []
    items = sorted(items, key=lambda f: (-int(f.severity), f.line or 0, f.rule))
    folded = _fold(items)
    per_rule: dict[str, int] = {}
    hidden: dict[str, int] = {}
    for f, lines in folded:
        per_rule[f.rule] = per_rule.get(f.rule, 0) + 1
        if not show_all and per_rule[f.rule] > max_per_rule:
            hidden[f.rule] = hidden.get(f.rule, 0) + len(lines)
            continue
        bar = p.bar(f.severity)
        where = _where(lines)
        head = f"{p.badge(f.severity)}  {p.bold(f.rule)}"
        if where:
            head += p.dim(f"  {where}")
        if len(lines) > 1:
            head += "  " + p.fg(f"×{len(lines)}", f.severity)
        out.append(f"  {bar} {head}")
        for line in _wrap(f.message, width - 6):
            out.append(f"  {bar} {line}")
        fix = f.fix_text()
        if fix:
            first, *rest = _wrap(fix, width - 13)
            out.append(f"  {bar} {p.fg('Fix', f.severity)}  {p.bold(first)}")
            for line in rest:
                out.append(f"  {bar}      {p.bold(line)}")
        if f.why and not brief:
            first, *rest = _wrap(f.why, width - 13)
            out.append(f"  {bar} {p.dim('Why')}  {p.dim(first)}")
            for line in rest:
                out.append(f"  {bar}      {p.dim(line)}")
        if f.cite and not brief:
            for c in f.cite[:2]:
                first, *rest = _wrap(c, width - 13)
                out.append(f"  {bar} {p.dim('Ref')}  {p.dim(first)}")
                for line in rest:
                    out.append(f"  {bar}      {p.dim(line)}")
        out.append("")
    for rule, n in hidden.items():
        out.append("  " + p.dim(f"… and {n} more {rule} finding(s) here (use --all to see them)"))
        out.append("")
    return out


def _where(lines: list[int | None]) -> str:
    real = sorted({ln for ln in lines if ln is not None})
    if not real:
        return ""
    if len(real) == 1:
        return f"line {real[0]}"
    shown = ", ".join(str(x) for x in real[:6])
    return f"lines {shown}" + (", …" if len(real) > 6 else "")


def _wrap(text: str, width: int) -> list[str]:
    lines = textwrap.wrap(text, width=max(30, width), break_long_words=False, break_on_hyphens=False)
    return lines or [""]


def _summary(findings, p: Painter, width):
    c = counts(findings)
    out = [p.rule_line(width)]
    parts = []
    for sev in ORDER:
        n = c[sev]
        word = PLURAL[sev][0 if n == 1 else 1]
        txt = f"{p.symbol(sev)} {n} {word}"
        parts.append(p.fg(txt, sev) if n else p.dim(txt))
    out.append("  " + "    ".join(parts))
    bad = c[Severity.SILENT_ERROR] + c[Severity.ERROR]
    if c[Severity.SILENT_ERROR]:
        out.append("  " + p.fg(f"{p.symbol(Severity.SILENT_ERROR)} Not ready: grompp would accept this, but the results would be wrong. Fix the silent errors first.", Severity.SILENT_ERROR))
    elif c[Severity.ERROR]:
        out.append("  " + p.fg(f"{p.symbol(Severity.ERROR)} Not ready: grompp will refuse this. Fix the {bad} error(s).", Severity.ERROR))
    elif c[Severity.WARNING]:
        out.append("  " + p.fg(f"{p.symbol(Severity.WARNING)} Runnable, but read the warnings before you start.", Severity.WARNING))
    else:
        out.append("  " + p.good(("✔ " if p.unicode else "") + "All clear." + (" Only notes to read." if c[Severity.NOTE] else "")))
    out.append(p.rule_line(width))
    return out


def render_json(run, findings: list[Finding]) -> str:
    c = counts(findings)
    data = {
        "tool": "cactuslint",
        "version": __version__,
        "forcefield": run.ff.id if run.ff else None,
        "forcefield_info": run.header.forcefield,
        "gromacs": run.header.gromacs,
        "simulation_types": run.header.sims,
        "project_file": run.header.config or None,
        "files": run.header.files,
        "stages": {c_.mdp.path: c_.stage for c_ in run.contexts},
        "summary": {s.slug: c[s] for s in ORDER},
        "findings": [f.to_dict() for f in sorted(findings, key=lambda f: (f.file or "", -int(f.severity), f.line or 0))],
    }
    return json.dumps(data, indent=2, ensure_ascii=False) + "\n"


def render_github(run, findings: list[Finding]) -> str:
    level = {Severity.NOTE: "notice", Severity.WARNING: "warning", Severity.ERROR: "error", Severity.SILENT_ERROR: "error"}
    out = []
    for f in findings:
        props = []
        if f.file:
            props.append(f"file={f.file}")
        if f.line:
            props.append(f"line={f.line}")
        props.append(f"title={f.rule} {f.severity.label}")
        msg = f.message + (f" Fix: {f.fix_text()}" if f.fix_text() else "")
        msg = msg.replace("%", "%25").replace("\r", "%0D").replace("\n", "%0A")
        out.append(f"::{level[f.severity]} {','.join(props)}::{msg}")
    return "\n".join(out) + ("\n" if out else "")
