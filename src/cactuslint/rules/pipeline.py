# SPDX-License-Identifier: GPL-3.0-or-later
"""CL85x: a pipeline of stages (em → nvt → npt → md) passed in run order.
CL86x: a set of parallel runs (umbrella windows, lambda windows, replicas)."""

from __future__ import annotations

import math
import re
from collections import Counter
from pathlib import Path

from cactuslint.findings import Finding, Severity
from cactuslint.rules.registry import define, rule

N, W, E, S = Severity.NOTE, Severity.WARNING, Severity.ERROR, Severity.SILENT_ERROR

KB = 0.0083144626  # kJ/mol/K

define("CL851", "pipeline-gen-vel", "A later stage regenerates velocities", W,
       "gen-vel = yes after a previous MD stage throws away the velocities you just equilibrated.")
define("CL852", "pipeline-continuation", "continuation does not fit the stage order", W,
       "The first MD run after minimization should use continuation = no (constraints are applied to the "
       "minimized structure). Runs that continue from a previous stage's checkpoint (-t state.cpt) use continuation = yes.")
define("CL853", "pipeline-temperature", "Temperature changes between stages", W,
       "Consecutive stages couple to different ref-t values.")
define("CL854", "pipeline-ff-settings", "Force-field settings change between stages", W,
       "Cut-offs, modifiers, electrostatics, DispCorr or constraints differ between MD stages, so you "
       "equilibrate one model and run another.")
define("CL855", "pipeline-pressure", "Pressure settings change between NPT stages", W,
       "ref-p or pcoupltype differ between NPT stages.")
define("CL856", "pipeline-tc-grps", "Temperature-coupling groups change between stages", N,
       "tc-grps differ between stages.")
define("CL857", "pipeline-timestep", "Time step changes between stages", N,
       "dt differs between stages. Common (a short 1 fs equilibration first), just make sure it's intended.")
define("CL858", "pipeline-order", "Stages are not in the usual order", W,
       "Pass the files in the order you run them: em → nvt → npt → production.")
define("CL861", "set-differences", "Windows/replicas differ in unexpected settings", W,
       "In a set of parallel runs only the window-specific settings should differ (pull-coord init for umbrella "
       "windows, init-lambda-state for FEP, ref-t for T-REMD). Anything else is usually a copy-paste mistake.")
define("CL862", "set-duplicates", "Two windows are identical", W,
       "Two files in the set sample the same window.")
define("CL863", "umbrella-overlap", "Umbrella windows may not overlap", W,
       "With force constant k a window samples about ±σ = √(kT/k) around its centre. Neighbouring histograms "
       "only overlap well if the spacing is below about 2σ; larger gaps break WHAM.")
define("CL864", "set-same-seed", "All replicas use the same random seed", N,
       "Identical fixed gen-seed/ld-seed values make the replicas statistically correlated.")
define("CL865", "lambda-coverage", "Lambda windows missing or out of range", W,
       "Every lambda state from 0 to N-1 should have exactly one window for BAR/MBAR.")
define("CL866", "replica-temperatures", "Replica temperatures don't fit the method", S,
       "REST2 keeps every replica at the same ref-t (it scales the Hamiltonian instead). T-REMD needs different temperatures.")

FF_KEYS = ["cutoff-scheme", "coulombtype", "rcoulomb", "vdwtype", "vdw-modifier", "rvdw", "rvdw-switch",
           "DispCorr", "constraints", "epsilon-r", "epsilon-rf"]
RANK = {"em": 0, "nvt": 1, "npt": 2, "production": 3}


def _val(ctx, key):
    m = ctx.mdp
    found = m.enums(key) if m.enum(key) and _is_enum(key) else m.words(key)
    return " ".join(found)


def _is_enum(key):
    from cactuslint.mdp import schema

    f = schema.lookup(key)
    return bool(f and f.option.is_enum)


@rule("CL851", "pipeline-gen-vel", "A later stage regenerates velocities", W, scope="pipeline")
def check_pipeline(run, contexts):
    out: list[Finding] = []
    prev_md = None
    seen_md = False
    for i, ctx in enumerate(contexts):
        m = ctx.mdp
        if i > 0:
            prev = contexts[i - 1]
            if RANK.get(ctx.stage, 3) < RANK.get(prev.stage, 3) and not (ctx.stage == prev.stage):
                out.append(ctx.finding("CL858", f"{ctx.mdp.name} ({ctx.stage}) comes after {prev.mdp.name} ({prev.stage}).", line=None))
        if not ctx.dynamics:
            continue
        if seen_md:
            if m.yes("gen-vel"):
                out.append(ctx.finding("CL851", f"gen-vel = yes in {m.name}, after {prev_md.mdp.name} already equilibrated the velocities.",
                                       key="gen-vel", fixes=(ctx.fix("gen-vel", "no"), ctx.fix("continuation", "yes"))))
            elif not m.yes("continuation"):
                out.append(ctx.finding("CL852", f"continuation = no in {m.name}: if you start from {prev_md.mdp.name}'s checkpoint (-t), use continuation = yes.",
                                       key="continuation" if m.is_set("continuation") else "gen-vel", severity=N,
                                       fixes=(ctx.fix("continuation", "yes"),)))
        else:
            if m.yes("continuation") and i > 0:
                out.append(ctx.finding("CL852", f"continuation = yes in {m.name}, the first MD stage after minimization.",
                                       key="continuation", fixes=(ctx.fix("continuation", "no"),)))
        if prev_md is not None:
            a, b = prev_md, ctx
            ta = a.mdp.reals("ref-t") or []
            tb = b.mdp.reals("ref-t") or []
            if ta and tb and max(ta) != max(tb) and not b.mdp.is_set("annealing"):
                out.append(ctx.finding("CL853", f"ref-t goes from {a.mdp.raw('ref-t')} ({a.mdp.name}) to {b.mdp.raw('ref-t')} ({b.mdp.name}).", key="ref-t"))
            diffs = []
            for key in FF_KEYS:
                va, vb = _val(a, key), _val(b, key)
                if _norm_vals(va) != _norm_vals(vb):
                    diffs.append(f"{key}: {va or '-'} → {vb or '-'}")
            if diffs:
                out.append(ctx.finding("CL854", f"Between {a.mdp.name} and {b.mdp.name}: " + "; ".join(diffs) + ".",
                                       key=None))
            if a.mdp.enum("pcoupl") not in ("", "no") and b.mdp.enum("pcoupl") not in ("", "no"):
                for key in ("ref-p", "pcoupltype"):
                    va, vb = _val(a, key), _val(b, key)
                    if _norm_vals(va) != _norm_vals(vb):
                        out.append(ctx.finding("CL855", f"{key} changes from {va} ({a.mdp.name}) to {vb} ({b.mdp.name}).", key=key))
            if [g.lower() for g in a.mdp.words("tc-grps")] != [g.lower() for g in b.mdp.words("tc-grps")]:
                out.append(ctx.finding("CL856", f"tc-grps changes from '{a.mdp.raw('tc-grps')}' to '{b.mdp.raw('tc-grps')}'.", key="tc-grps"))
            if (a.mdp.real("dt") or 0.001) != (b.mdp.real("dt") or 0.001):
                out.append(ctx.finding("CL857", f"dt changes from {a.mdp.raw('dt')} ({a.mdp.name}) to {b.mdp.raw('dt')} ({b.mdp.name}).", key="dt"))
        prev_md = ctx
        seen_md = True
    return out


def _norm_vals(text):
    out = []
    for w in text.split():
        try:
            out.append(f"{float(w):g}")
        except ValueError:
            out.append(re.sub(r"[-_]", "", w.lower()).replace("potentialshiftverlet", "potentialshift"))
    return out


# ---- parallel sets ----------------------------------------------------------

_SEEDS = {"gen-seed", "ld-seed", "awh-seed", "lmc-seed"}


def _allowed_to_differ(key_norm, sims):
    if key_norm in {"genseed", "ldseed", "awhseed", "lmcseed", "tinit", "initstep", "simulationpart"}:
        return True
    if "umbrella" in sims or "pull" in sims:
        if re.fullmatch(r"pullcoord\d+(init|k|start|rate)", key_norm):
            return True
    if "fep" in sims and key_norm in {"initlambdastate", "initlambda"}:
        return True
    if "remd" in sims and key_norm in {"reft", "gentemp"}:
        return True
    if "rest2" in sims and key_norm == "gentemp":
        return False
    return False


@rule("CL861", "set-differences", "Windows/replicas differ in unexpected settings", W, scope="set")
def check_set(run, contexts):
    out: list[Finding] = []
    sims = set(run.cli_sims)
    for c in contexts:
        sims |= c.protocols
    n = len(contexts)
    # Compare every key across files
    keys = {}
    for c in contexts:
        for e in c.mdp.entries:
            keys.setdefault(e.norm, e.key)
    for kn, display in sorted(keys.items()):
        if _allowed_to_differ(kn, sims):
            continue
        values = []
        for c in contexts:
            raw = c.mdp.raw(display)
            values.append(" ".join(_norm_vals(raw or "")))
        counter = Counter(values)
        if len(counter) <= 1:
            continue
        common, count = counter.most_common(1)[0]
        odd = [Path(c.mdp.path).name + f" ({c.mdp.raw(display) or 'not set'})" for c, v in zip(contexts, values) if v != common]
        shown = ", ".join(odd[:4]) + (f", … {len(odd) - 4} more" if len(odd) > 4 else "")
        out.append(Finding(rule="CL861", severity=W, file=None, line=None,
                           message=f"{display} differs: {count} of {n} files have '{contexts[values.index(common)].mdp.raw(display) or 'not set'}', but {shown}."))
    # seeds
    for seed in ("gen-seed", "ld-seed"):
        vals = [c.mdp.int(seed) for c in contexts]
        if all(v is not None and v != -1 for v in vals) and len(set(vals)) == 1:
            if seed == "gen-seed" and not all(c.mdp.yes("gen-vel") for c in contexts):
                continue
            if seed == "ld-seed" and not all(c.integrator in ("sd", "bd") for c in contexts):
                continue
            out.append(Finding(rule="CL864", severity=N, message=f"All {n} files use {seed} = {vals[0]}."))
    if "umbrella" in sims:
        out.extend(_umbrella_windows(contexts))
    if "fep" in sims:
        out.extend(_lambda_windows(contexts))
    out.extend(_replica_temperatures(contexts, sims))
    return out


def _umbrella_windows(contexts):
    out = []
    ncoords = max((c.mdp.int("pull-ncoords") or 0) for c in contexts)
    for i in range(1, ncoords + 1):
        p = f"pull-coord{i}-"
        centres = []
        for c in contexts:
            if c.mdp.yes(p + "start"):
                return out  # centres depend on the starting structures; can't compare
            centres.append((c.mdp.real(p + "init") or 0.0, c))
        counts = Counter(round(x, 6) for x, _ in centres)
        dups = [x for x, k in counts.items() if k > 1]
        for x in dups:
            files = [c.mdp.name for v, c in centres if round(v, 6) == x]
            out.append(Finding(rule="CL862", severity=W, message=f"{p}init = {x:g} appears in {len(files)} files: {', '.join(files[:5])}."))
        xs = sorted(set(round(x, 6) for x, _ in centres))
        if len(xs) < 3:
            continue
        gaps = [b - a for a, b in zip(xs, xs[1:])]
        med = sorted(gaps)[len(gaps) // 2]
        for a, b in zip(xs, xs[1:]):
            if b - a > 1.6 * med:
                out.append(Finding(rule="CL863", severity=W,
                                   message=f"Gap in coordinate {i} between windows at {a:g} and {b:g} (spacing {b - a:g}, usual {med:g}). Missing window?"))
        ks = [c.mdp.real(p + "k") or 0.0 for _, c in centres]
        temps = [max(c.mdp.reals("ref-t") or [300.0]) for _, c in centres]
        geom = contexts[0].mdp.enum(p + "geometry")
        if min(ks) > 0 and geom in ("distance", "direction", "direction-periodic", "cylinder"):
            sigma = math.sqrt(KB * max(temps) / min(ks))
            if med > 2.5 * sigma:
                out.append(Finding(rule="CL863", severity=W,
                                   message=(f"Coordinate {i}: windows are {med:g} nm apart, but with k = {min(ks):g} each samples only about "
                                            f"±{sigma:.3f} nm. Histograms may not overlap (aim for spacing ≲ {2 * sigma:.3f} nm)."),
                                   hint="Add windows in between, or lower k."))
    return out


def _lambda_windows(contexts):
    out = []
    states = [c.mdp.int("init-lambda-state") for c in contexts]
    if any(s is None or s < 0 for s in states):
        return out
    from cactuslint.rules.freeenergy import lambda_arrays

    arrays = lambda_arrays(contexts[0].mdp)
    n = max((len(v) for v in arrays.values()), default=0)
    counts = Counter(states)
    for s, k in counts.items():
        if k > 1:
            files = [c.mdp.name for c, st in zip(contexts, states) if st == s]
            out.append(Finding(rule="CL862", severity=W, message=f"init-lambda-state = {s} appears in {k} files: {', '.join(files[:5])}."))
    if n:
        missing = [s for s in range(n) if s not in counts]
        if missing:
            out.append(Finding(rule="CL865", severity=W,
                               message=f"{n} lambda states are defined but no window runs state(s) {', '.join(map(str, missing[:20]))}."))
        beyond = sorted(s for s in counts if s >= n)
        if beyond:
            out.append(Finding(rule="CL865", severity=E, message=f"init-lambda-state {beyond} is beyond the {n} defined states."))
    return out


def _replica_temperatures(contexts, sims):
    out = []
    temps = [tuple(c.mdp.reals("ref-t") or []) for c in contexts]
    distinct = set(temps)
    if "rest2" in sims and len(distinct) > 1:
        out.append(Finding(rule="CL866", severity=S,
                           message="REST2 replicas have different ref-t values; REST2 keeps one temperature and scales the solute Hamiltonian instead."))
    if "remd" in sims:
        if len(distinct) == 1:
            out.append(Finding(rule="CL866", severity=S, message=f"All {len(contexts)} T-REMD replicas use the same ref-t ({' '.join(f'{t:g}' for t in temps[0])})."))
        else:
            firsts = [t[0] for t in temps if t]
            if firsts != sorted(firsts):
                out.append(Finding(rule="CL866", severity=N,
                                   message="Replica temperatures are not in increasing order of the files; mdrun -multidir orders replicas by directory, so check they increase."))
    return out
