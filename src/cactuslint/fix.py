# SPDX-License-Identifier: GPL-3.0-or-later
"""--fix: write a corrected copy of each .mdp, with a comment on every changed line.

The original file is never touched unless --fix-in-place is used (then a .bak
copy is kept). Only findings with a concrete, machine-applicable fix are applied.
"""

from __future__ import annotations

import shutil
from dataclasses import dataclass, field
from pathlib import Path

from cactuslint.findings import Finding, Fix
from cactuslint.mdp import MdpFile
from cactuslint.mdp.schema import norm


@dataclass
class FixResult:
    source: str
    target: str
    changes: list[str] = field(default_factory=list)
    skipped: list[str] = field(default_factory=list)


def plan(findings: list[Finding], mdp: MdpFile) -> list[tuple[Fix, Finding]]:
    """Choose one fix per key: the one from the most severe finding."""
    chosen: dict[str, tuple[Fix, Finding]] = {}
    for f in sorted(findings, key=lambda f: -int(f.severity)):
        if f.file != mdp.path:
            continue
        for fx in f.fixes:
            k = norm(fx.key)
            if k not in chosen:
                chosen[k] = (fx, f)
    return list(chosen.values())


def apply_fixes(mdp: MdpFile, findings: list[Finding], target: Path) -> FixResult:
    result = FixResult(mdp.path, str(target))
    lines = list(mdp.lines)
    # line -> [key, value, comment, note]; note is set when the line changes
    state: dict[int, list] = {e.line: [e.key, e.value, e.comment, None] for e in mdp.entries}
    removed: set[int] = set()
    appended: list[tuple[str, str, str]] = []
    fixes = plan(findings, mdp)
    order = {"remove": 0, "rename": 1, "set": 2}
    fixes.sort(key=lambda pair: order["remove" if pair[0].remove else "rename" if pair[0].rename else "set"])

    def lines_for(key: str) -> list[int]:
        k = norm(key)
        return sorted(ln for ln, st in state.items() if norm(st[0]) == k and ln not in removed)

    for fx, f in fixes:
        tag = f"CactusLint {f.rule}"
        if fx.remove:
            targets = [f.line] if f.rule == "CL002" and f.line else lines_for(fx.key)
            for ln in targets:
                if ln in removed or ln not in state:
                    continue
                removed.add(ln)
                k, v = state[ln][0], state[ln][1]
                lines[ln - 1] = f"; {lines[ln - 1].strip()}   ; removed by {tag}"
                result.changes.append(f"line {ln}: removed '{k} = {v}' ({f.rule})")
            continue
        if fx.rename:
            for ln in lines_for(fx.key):
                old = state[ln][0]
                state[ln][0] = fx.rename
                if fx.value is not None:
                    state[ln][1] = fx.value
                state[ln][3] = f"was '{old}' ({tag})"
                result.changes.append(f"line {ln}: '{old}' → '{fx.rename}' ({f.rule})")
            continue
        found = lines_for(fx.key)
        if found:
            ln = found[-1]
            if state[ln][1].split() == (fx.value or "").split():
                continue
            old_value = state[ln][1]
            state[ln][1] = fx.value
            note = f"was '{old_value}' ({tag})"
            state[ln][3] = note if state[ln][3] is None else state[ln][3] + f"; {note}"
            result.changes.append(f"line {ln}: {state[ln][0]} = {old_value} → {fx.value} ({f.rule})")
            for older in found[:-1]:
                removed.add(older)
                lines[older - 1] = f"; {lines[older - 1].strip()}   ; duplicate removed by {tag}"
        else:
            appended.append((fx.key, fx.value or "", f"added ({tag})"))
            result.changes.append(f"added: {fx.key} = {fx.value} ({f.rule})")
    for ln, (key, value, comment, note) in state.items():
        if note is not None and ln not in removed:
            lines[ln - 1] = _line(key, value, note, comment)
    if appended:
        lines += ["", "; ---- added by CactusLint --fix ----"] + [_line(k, v, n, "") for k, v, n in appended]
    if result.changes:
        target.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return result


def _line(key: str, value: str | None, note: str, old_comment: str) -> str:
    text = f"{key:<24s}= {value}"
    comment = f"; {note}"
    if old_comment and "cactuslint" not in old_comment.lower():
        comment += f" | {old_comment}"
    return f"{text:<44s}{comment}"


def fixed_path(path: str, in_place: bool) -> Path:
    p = Path(path)
    if in_place:
        shutil.copy2(p, p.with_suffix(p.suffix + ".bak"))
        return p
    return p.with_name(p.stem + ".fixed" + p.suffix)
