# SPDX-License-Identifier: GPL-3.0-or-later
"""The project file, cactuslint.cfg: MDP-like syntax that extends what
CactusLint expects.

    [ defaults ]          force field, simulation types, files, GROMACS version
    [ expect ]            pin values:  ref-t = 310 310   dt <= 0.002   tcoupl != berendsen
    [ expect md*.mdp ]    the same, only for matching MDP files
    [ allow ]             extra keys that are not standard GROMACS options
    [ rules ]             switch rules off or change their level
    [ stages ]            tell CactusLint which stage a file is (glob = stage)

';' starts a comment.  On an [ expect ] line the comment becomes the reason
shown in the report, and '@note' / '@warning' / '@error' / '@silent' sets the
level (default: silent-error, because a value you pinned is a project
requirement and grompp will not catch it).
"""

from __future__ import annotations

import fnmatch
import re
from dataclasses import dataclass, field
from pathlib import Path

from cactuslint.expectations import Expectation
from cactuslint.findings import Finding, Severity
from cactuslint.mdp.parser import to_float
from cactuslint.mdp.schema import norm

CONFIG_NAME = "cactuslint.cfg"
STAGES = ("em", "nvt", "npt", "production")

_LINE = re.compile(r"^\s*([A-Za-z0-9_\-\.\*\?]+)\s*(==|!=|<=|>=|=|<|>)\s*(.*?)\s*$")


@dataclass
class ProjectConfig:
    path: str | None = None
    forcefield: str | None = None
    sims: list[str] = field(default_factory=list)
    gromacs: str | None = None
    topology: str | None = None
    structure: str | None = None
    index: str | None = None
    fail_on: str | None = None
    min_level: str | None = None
    expectations: list[Expectation] = field(default_factory=list)
    allowed: dict[str, list[str] | None] = field(default_factory=dict)  # norm or glob -> values
    rule_levels: dict[str, Severity | None] = field(default_factory=dict)  # None = off
    stages: list[tuple[str, str]] = field(default_factory=list)
    problems: list[Finding] = field(default_factory=list)

    def allows(self, key: str) -> bool:
        n = norm(key)
        if n in self.allowed:
            return True
        return any(("*" in pat or "?" in pat) and fnmatch.fnmatch(n, pat) for pat in self.allowed)

    def allowed_values(self, key: str) -> list[str] | None:
        n = norm(key)
        if n in self.allowed:
            return self.allowed[n]
        for pat, vals in self.allowed.items():
            if fnmatch.fnmatch(n, pat):
                return vals
        return None

    def stage_for(self, mdp_path: str) -> str | None:
        name = Path(mdp_path).name
        for pattern, stage in self.stages:
            if fnmatch.fnmatch(name, pattern) or fnmatch.fnmatch(mdp_path, pattern):
                return stage
        return None

    def merge(self, other: ProjectConfig) -> None:
        for attr in ("forcefield", "gromacs", "topology", "structure", "index", "fail_on", "min_level"):
            if getattr(other, attr):
                setattr(self, attr, getattr(other, attr))
        self.sims += [s for s in other.sims if s not in self.sims]
        self.expectations += other.expectations
        self.allowed.update(other.allowed)
        self.rule_levels.update(other.rule_levels)
        self.stages = other.stages + self.stages
        self.problems += other.problems
        self.path = other.path if self.path is None else f"{self.path}, {other.path}"


def find_config(start_dirs: list[Path]) -> Path | None:
    """Look for cactuslint.cfg in each start dir and its parents."""
    for start in start_dirs:
        d = start.resolve()
        for folder in [d, *d.parents]:
            cand = folder / CONFIG_NAME
            if cand.is_file():
                return cand
            if (folder / ".git").exists():
                break
    return None


def load_config(path: str | Path, rule_lookup=None) -> ProjectConfig:
    p = Path(path)
    cfg = ProjectConfig(path=str(p))
    base = p.parent
    section = None
    section_arg = ""
    for lineno, raw in enumerate(p.read_text(encoding="utf-8", errors="replace").splitlines(), start=1):
        content, sep, comment = raw.partition(";")
        comment = comment.strip()
        text = content.strip()
        if not text:
            continue
        if text.startswith("["):
            inner = text.strip("[] \t")
            bits = inner.split(None, 1)
            section = bits[0].lower() if bits else ""
            section_arg = bits[1].strip() if len(bits) > 1 else ""
            if section not in ("defaults", "expect", "allow", "rules", "stages"):
                _problem(cfg, p, lineno, f"Unknown section [ {inner} ] (use defaults, expect, allow, rules or stages).")
            continue
        if section is None:
            _problem(cfg, p, lineno, "This line is not inside a [ section ].")
            continue
        if section == "defaults":
            _defaults_line(cfg, p, base, lineno, text)
        elif section == "expect":
            _expect_line(cfg, p, lineno, text, comment, section_arg or None)
        elif section == "allow":
            key, _, values = text.partition("=")
            key = key.strip()
            vals = [v.strip() for v in values.split("|") if v.strip()] if values.strip() else None
            cfg.allowed[norm(key)] = vals
        elif section == "rules":
            key, eq, value = text.partition("=")
            if not eq:
                _problem(cfg, p, lineno, f"Expected 'CL301 = off' (or a level), found '{text}'.")
                continue
            info = rule_lookup(key.strip()) if rule_lookup else None
            rid = info.id if info else key.strip().upper()
            if rule_lookup and info is None:
                _problem(cfg, p, lineno, f"Unknown rule '{key.strip()}'. Run 'CactusLint --list-rules' to see them.")
                continue
            v = value.strip().lower()
            if v in ("off", "no", "disable", "disabled", "ignore"):
                cfg.rule_levels[rid] = None
            elif v in ("on", "default"):
                cfg.rule_levels.pop(rid, None)
            else:
                try:
                    cfg.rule_levels[rid] = Severity.parse(v)
                except ValueError as exc:
                    _problem(cfg, p, lineno, str(exc))
        elif section == "stages":
            key, eq, value = text.partition("=")
            stage = _stage_name(value.strip())
            if not eq or stage is None:
                _problem(cfg, p, lineno, f"Expected 'file-pattern = em|nvt|npt|production', found '{text}'.")
                continue
            cfg.stages.append((key.strip(), stage))
    return cfg


def _stage_name(text: str) -> str | None:
    t = text.lower()
    aliases = {"minimization": "em", "min": "em", "prod": "production", "md": "production"}
    t = aliases.get(t, t)
    return t if t in STAGES else None


def _problem(cfg: ProjectConfig, path: Path, line: int, message: str) -> None:
    cfg.problems.append(
        Finding(rule="CL902", severity=Severity.WARNING, message=message + " The line is ignored.", file=str(path), line=line)
    )


def _defaults_line(cfg: ProjectConfig, path: Path, base: Path, lineno: int, text: str) -> None:
    key, eq, value = text.partition("=")
    k = norm(key)
    v = value.strip()
    if not eq or not v:
        _problem(cfg, path, lineno, f"Expected 'key = value', found '{text}'.")
        return
    if k in ("forcefield", "ff"):
        cfg.forcefield = v
    elif k in ("sim", "sims", "simulation", "simulations", "protocol", "protocols", "type", "types"):
        cfg.sims += [s for s in re.split(r"[\s,]+", v) if s]
    elif k in ("gromacs", "gmx", "gromacsversion", "version"):
        cfg.gromacs = v
    elif k in ("topology", "top", "p"):
        cfg.topology = str(base / v)
    elif k in ("structure", "coordinates", "gro", "c"):
        cfg.structure = str(base / v)
    elif k in ("index", "ndx", "n"):
        cfg.index = str(base / v)
    elif k == "failon":
        cfg.fail_on = v
    elif k == "minlevel":
        cfg.min_level = v
    else:
        _problem(cfg, path, lineno, f"Unknown default '{key.strip()}' (use forcefield, sim, gromacs, topology, structure, index, fail-on, min-level).")


def _expect_line(cfg: ProjectConfig, path: Path, lineno: int, text: str, comment: str, files: str | None) -> None:
    severity = Severity.SILENT_ERROR
    m_sev = re.search(r"@\s*([A-Za-z\-_]+)\s*$", text)
    if m_sev:
        try:
            severity = Severity.parse(m_sev.group(1))
        except ValueError as exc:
            _problem(cfg, path, lineno, str(exc))
            return
        text = text[: m_sev.start()].strip()
    m = _LINE.match(text)
    if not m:
        _problem(cfg, path, lineno, f"Could not read '{text}'. Expected e.g. 'ref-t = 310', 'dt <= 0.002', 'tcoupl != berendsen'.")
        return
    key, op, rest = m.group(1), m.group(2), m.group(3)
    if op == "==":
        op = "="
    exp = Expectation(
        rule="CL901",
        key=key,
        op=op,
        severity=severity,
        why=comment or None,
        files=files,
        owner=f"your {CONFIG_NAME} (line {lineno})",
        origin="project",
        source_file=str(path),
        source_line=lineno,
    )
    if rest == "*":
        exp.op = "set" if op == "=" else "unset"
        if op not in ("=", "!="):
            _problem(cfg, path, lineno, "'*' only works with = (must be set) or != (must not be set).")
            return
    elif op in ("=", "!="):
        alts = [a.split() for a in rest.split("|") if a.strip()]
        if not alts:
            _problem(cfg, path, lineno, f"No value after '{op}'.")
            return
        exp.alternatives = alts
    else:
        number = to_float(rest)
        if number is None:
            _problem(cfg, path, lineno, f"'{op}' needs a number, found '{rest}'.")
            return
        exp.number = number
    cfg.expectations.append(exp)


TEMPLATE = """\
; cactuslint.cfg — project settings for CactusLint (MDP-like syntax).
; CactusLint finds this file in the folder of your .mdp files or any parent folder.
; ';' starts a comment. Lines starting with ';' below are examples: remove the ';' to use them.

[ defaults ]
; forcefield = charmm36m          ; charmm36m, amber, opls, martini3, gromos
; sim        = umbrella membrane  ; umbrella pull fep membrane remd rest2 metad awh
; topology   = topol.top          ; so you only need: CactusLint -f md.mdp
; structure  = conf.gro
; index      = index.ndx
; gromacs    = 2024.2             ; normally detected from 'gmx --version'

[ expect ]
; Pin values for every MDP file. The comment becomes the reason in the report.
; Add @note, @warning, @error or @silent to choose the level (default: silent error).
; ref-t          = 310 310               ; this project runs at body temperature
; tcoupl         = v-rescale
; pcoupl         = c-rescale | parrinello-rahman
; dt            <= 0.002
; pull-coord1-k  = 1000                  ; umbrella force constant used in the paper
; nstxout-compressed <= 5000   @warning  ; save frames at least every 10 ps

[ expect md*.mdp ]
; Only for files matching the pattern:
; gen-vel = no
; define  != -DPOSRES                    ; no position restraints in production

[ allow ]
; Extra keys that are not standard GROMACS options (e.g. a patched GROMACS):
; my-plugin-strength
; my-plugin-mode = fast | slow

[ rules ]
; Switch a rule off or change its level (see: CactusLint --list-rules):
; CL309 = off
; CL204 = error

[ stages ]
; Tell CactusLint which stage a file is when the file name doesn't say it:
; step6.*_equilibration.mdp = npt
; run_*.mdp = production
"""
