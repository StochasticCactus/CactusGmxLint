# SPDX-License-Identifier: GPL-3.0-or-later
"""Importing this package registers every rule."""

from cactuslint.rules import (  # noqa: F401
    coupling,
    dynamics,
    enhanced,
    freeenergy,
    membrane,
    nonbonded,
    pipeline,
    project,
    pulling,
    syntax,
    system,
)
from cactuslint.rules.registry import CHECKS, RULES, find_rule

__all__ = ["CHECKS", "RULES", "find_rule"]
