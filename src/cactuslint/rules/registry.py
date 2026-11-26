# SPDX-License-Identifier: GPL-3.0-or-later
"""Rule metadata and the list of check functions.

A *rule* is an ID (CL216) with a name, title, default level and an
explanation.  A *check* is a function that produces findings; one check can
emit several rule IDs.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

from cactuslint.findings import Severity


@dataclass(frozen=True)
class RuleInfo:
    id: str
    name: str
    title: str
    severity: Severity
    explain: str

    @property
    def category(self) -> str:
        return category_of(self.id)


RULES: dict[str, RuleInfo] = {}
CHECKS: dict[str, list[Callable]] = {"mdp": [], "system": [], "pipeline": [], "set": [], "run": []}

CATEGORIES = [
    ("CL0", "MDP syntax and option names"),
    ("CL1", "Run control, time step, output"),
    ("CL2", "Cut-offs, electrostatics, force-field settings"),
    ("CL3", "Temperature and pressure coupling"),
    ("CL4", "Free energy (FEP/TI)"),
    ("CL5", "Pulling and umbrella sampling"),
    ("CL6", "Membranes"),
    ("CL7", "Enhanced sampling (AWH, REMD, REST2, metadynamics)"),
    ("CL80", "Topology, structure and index files"),
    ("CL81", "Topology, structure and index files"),
    ("CL82", "Topology, structure and index files"),
    ("CL85", "Pipelines (em → nvt → npt → md)"),
    ("CL86", "Window and replica sets"),
    ("CL9", "Your project rules (cactuslint.cfg)"),
]


def category_of(rule_id: str) -> str:
    best = ""
    label = "Other"
    for prefix, name in CATEGORIES:
        if rule_id.startswith(prefix) and len(prefix) > len(best):
            best, label = prefix, name
    return label


def define(rule_id: str, name: str, title: str, severity: Severity, explain: str = "") -> None:
    RULES[rule_id] = RuleInfo(rule_id, name, title, severity, explain.strip())


def check(scope: str) -> Callable:
    def deco(fn: Callable) -> Callable:
        CHECKS[scope].append(fn)
        return fn

    return deco


def rule(rule_id: str, name: str, title: str, severity: Severity, explain: str = "", scope: str = "mdp") -> Callable:
    """Define a rule and register the decorated function as a check."""
    define(rule_id, name, title, severity, explain)
    return check(scope)


def find_rule(text: str) -> RuleInfo | None:
    t = text.strip()
    if t.upper() in RULES:
        return RULES[t.upper()]
    low = t.lower()
    for r in RULES.values():
        if r.name == low:
            return r
    return None
