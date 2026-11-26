# SPDX-License-Identifier: GPL-3.0-or-later
"""CL0xx: is this a valid .mdp file at all?"""

from __future__ import annotations

from cactuslint import gromacs
from cactuslint.findings import Fix, Severity
from cactuslint.mdp import schema
from cactuslint.mdp.parser import to_float, to_int
from cactuslint.mdp.schema import norm
from cactuslint.rules.registry import define, rule

E, W, N = Severity.ERROR, Severity.WARNING, Severity.NOTE

define("CL001", "unknown-option", "Unknown MDP option", E,
       "The key is not a GROMACS option. grompp stops with \"Unknown left-hand '...' in parameter file\" "
       "(a warning that needs -maxwarn), and if you force it through the line is ignored, so the setting "
       "you think you made does nothing. Usually a typo.")
define("CL002", "duplicate-option", "Option set more than once", E,
       "grompp refuses MDP files that set the same option twice. Spellings that differ only in '-'/'_' "
       "or case count as the same option (tc-grps == tc_grps).")
define("CL003", "invalid-value", "Value not allowed for this option", E,
       "The value is not one of the choices GROMACS accepts for this option; grompp stops.")
define("CL004", "not-a-number", "Value is not a number (or not an integer)", E,
       "grompp stops when a number is expected but something else is given. Integers such as nsteps "
       "must be written without a decimal point or exponent (5000000, not 5e6).")
define("CL005", "value-count", "Wrong number of values", E,
       "Some options need an exact number of values (pull-coord1-dim needs 3, deform needs 6, ...).")
define("CL006", "obsolete-option", "Obsolete option that grompp ignores", N,
       "GROMACS still recognizes the name but ignores it, so it has no effect. Remove it to avoid confusion.")
define("CL007", "renamed-option", "Old name of an option", N,
       "grompp silently translates this old name to the new one. It works, but the new name is clearer.")
define("CL008", "removed-option", "Option removed from GROMACS", E,
       "This option no longer exists in your GROMACS version: grompp complains and it has no effect. "
       "Only reported when the GROMACS version you check against is at least the version that removed it.")
define("CL009", "too-new", "Option or value needs a newer GROMACS", E,
       "The option or value was added in a later GROMACS release than the one you are using.")
define("CL010", "malformed-line", "Line is not 'key = value'", E,
       "Every non-comment line in an .mdp file must look like 'key = value'.")


@rule("CL001", "unknown-option", "Unknown MDP option", E)
def check_syntax(ctx):
    mdp = ctx.mdp
    cfg = ctx.run.config
    out = []
    for p in mdp.problems:
        out.append(ctx.finding("CL010", f"'{p.text}' is not a 'key = value' line.", line=p.line,
                               hint="Add '=' between key and value, or start the line with ';' to make it a comment."))

    # Duplicates
    groups: dict[str, list] = {}
    for e in mdp.entries:
        groups.setdefault(e.norm, []).append(e)
    for entries in groups.values():
        if len(entries) < 2:
            continue
        first = entries[0]
        for dup in entries[1:]:
            same = dup.value.split() == first.value.split()
            fixes = (Fix(dup.key, None, remove=True),) if same else ()
            msg = (f"'{dup.key}' is set again (first on line {first.line})"
                   + (" with the same value." if same else f": '{first.value}' on line {first.line} vs '{dup.value}' here."))
            out.append(ctx.finding("CL002", msg, line=dup.line, fixes=fixes,
                                   hint=None if same else "Delete the line you don't want."))

    for e in mdp.entries:
        if e.norm in schema.RENAMED_NORM:
            old, new = schema.RENAMED_NORM[e.norm]
            out.append(ctx.finding("CL007", f"'{e.key}' is the old name of '{new}'.", line=e.line,
                                   fixes=(Fix(e.key, None, rename=new),)))
            continue
        if e.norm in schema.OBSOLETE_NORM:
            if e.norm == "implicitsolvent" and norm(e.value) not in ("", "no"):
                out.append(ctx.finding("CL008", f"implicit-solvent = {e.value}: implicit solvent was removed in GROMACS 2019.",
                                       line=e.line, hint="Use explicit solvent, or an older GROMACS for implicit solvent."))
                continue
            out.append(ctx.finding("CL006", f"'{e.key}' is obsolete; grompp ignores it, so this line has no effect.",
                                   line=e.line, fixes=(Fix(e.key, None, remove=True),)))
            continue
        if e.norm in schema.REMOVED:
            name, version, hint = schema.REMOVED[e.norm]
            removed_in = gromacs.parse_version(version)
            if ctx.run.gmx_known and removed_in and ctx.gmx < removed_in:
                continue  # still valid in the GROMACS version being checked
            out.append(ctx.finding("CL008", f"'{e.key}' was removed in GROMACS {version}.", line=e.line, hint=hint))
            continue
        if e.norm == "qmmm" and norm(e.value) not in ("", "no") and ctx.gmx >= (2022, 0):
            out.append(ctx.finding("CL008", f"{e.key} = {e.value}: the old QM/MM interface was removed in GROMACS 2022 "
                                   "(grompp: 'no longer supported').", line=e.line,
                                   hint="Use the CP2K interface (qmmm-cp2k-active = true) instead. QMMM = no is fine."))
            continue
        found = schema.lookup(e.key)
        if found is None:
            if cfg.allows(e.key):
                allowed = cfg.allowed_values(e.key)
                if allowed and not any(norm(v) == norm(e.value) for v in allowed):
                    out.append(ctx.finding("CL003", f"{e.key} = {e.value}, but your cactuslint.cfg [ allow ] lists only: {' | '.join(allowed)}.",
                                           line=e.line))
                continue
            sug = schema.suggest(e.key)
            if sug:
                out.append(ctx.finding("CL001", f"'{e.key}' is not a GROMACS option. Did you mean '{sug}'?",
                                       line=e.line, fixes=(Fix(e.key, None, rename=sug),)))
            else:
                out.append(ctx.finding("CL001", f"'{e.key}' is not a GROMACS option.", line=e.line,
                                       hint="Check the spelling. If it is valid for your (patched or newer) GROMACS, "
                                            "list it under [ allow ] in cactuslint.cfg."))
            continue
        out.extend(_check_value(ctx, e, found))
    return out


def _check_value(ctx, e, found):
    opt = found.option
    out = []
    if opt.since and ctx.run.gmx_known and ctx.gmx < opt.since:
        out.append(ctx.finding(
            "CL009",
            f"'{e.key}' needs GROMACS {gromacs.format_version(opt.since)} or newer; you are using {gromacs.format_version(ctx.gmx)}.",
            line=e.line))
    words = e.value.split()
    if not words:
        return out
    if opt.is_enum:
        values = words if opt.kind == "enums" else words[:1]
        if opt.kind != "enums" and len(words) > 1:
            out.append(ctx.finding("CL005", f"{e.key} takes one value, found {len(words)}: '{e.value}'.", line=e.line))
        for w in values:
            canon = opt.canonical_choice(w)
            if canon is None:
                out.append(_bad_choice(ctx, e, opt, w))
                continue
            for c, since in opt.choice_since:
                if canon == c and ctx.run.gmx_known and ctx.gmx < since:
                    out.append(ctx.finding(
                        "CL009",
                        f"{e.key} = {w} needs GROMACS {gromacs.format_version(since)} or newer; you are using {gromacs.format_version(ctx.gmx)}.",
                        line=e.line))
    elif opt.kind in ("int", "ints"):
        values = words if opt.kind == "ints" else words[:1]
        for w in values:
            if to_int(w) is None:
                f = to_float(w)
                fixes = ()
                if f is not None and f == int(f) and opt.kind == "int":
                    fixes = (Fix(e.key, str(int(f))),)
                out.append(ctx.finding("CL004", f"{e.key} = {e.value}: '{w}' is not a whole number.", line=e.line,
                                       fixes=fixes,
                                       why="grompp reads integers without exponents: write 5000000, not 5e6 or 5000000.0."))
                break
        if opt.kind == "int" and len(words) > 1:
            out.append(ctx.finding("CL005", f"{e.key} takes one value, found {len(words)}: '{e.value}'.", line=e.line))
    elif opt.kind in ("real", "reals"):
        values = words if opt.kind == "reals" else words[:1]
        for w in values:
            if to_float(w) is None:
                hint = None
                if "," in w:
                    hint = "Separate values with spaces, not commas."
                out.append(ctx.finding("CL004", f"{e.key} = {e.value}: '{w}' is not a number.", line=e.line, hint=hint))
                break
        if opt.kind == "real" and len(words) > 1:
            out.append(ctx.finding("CL005", f"{e.key} takes one value, found {len(words)}: '{e.value}'.", line=e.line))
    elif opt.kind == "yn":
        for w in words:
            if w.upper() not in ("Y", "N", "YES", "NO"):
                out.append(ctx.finding("CL003", f"{e.key} = {e.value}: use Y or N for each value.", line=e.line))
                break
    if opt.count and opt.kind in ("reals", "ints", "yn") and len(words) != opt.count:
        out.append(ctx.finding("CL005", f"{e.key} needs exactly {opt.count} values, found {len(words)}.", line=e.line))
    return out


def _bad_choice(ctx, e, opt, w):
    sug = schema.suggest_choice(opt, w)
    choices = ", ".join(opt.choices)
    hint = None
    if norm(e.key) == "pull" and norm(w) in ("umbrella", "constraint", "constantforce"):
        hint = f"Since GROMACS 5.0: pull = yes and pull-coord1-type = {w.lower()}."
        return ctx.finding("CL003", f"pull = {w} is the pre-5.0 syntax.", line=e.line,
                           fixes=(Fix(e.key, "yes"), Fix("pull-coord1-type", w.lower())), hint=hint)
    if norm(e.key) == "cutoffscheme":
        return ctx.finding("CL003", f"cutoff-scheme = {w} is not valid.", line=e.line, fixes=(Fix(e.key, "Verlet"),))
    msg = f"{e.key} = {w} is not a valid choice."
    fixes = ()
    if sug:
        msg += f" Did you mean '{sug}'?"
        fixes = (Fix(e.key, e.value.replace(w, sug)),)
    return ctx.finding("CL003", msg, line=e.line, fixes=fixes, hint=None if sug else f"Choose one of: {choices}.")
