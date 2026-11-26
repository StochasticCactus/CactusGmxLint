# SPDX-License-Identifier: GPL-3.0-or-later
"""CL4xx: alchemical free-energy (FEP/TI) settings."""

from __future__ import annotations

from cactuslint.findings import Severity
from cactuslint.rules.registry import define, rule

N, W, E, S = Severity.NOTE, Severity.WARNING, Severity.ERROR, Severity.SILENT_ERROR

BEUTLER = "Beutler T. C. et al., Chem. Phys. Lett. 222, 529–539 (1994). Avoiding singularities and numerical instabilities in free energy calculations."
GAPSYS = "Gapsys V., Seeliger D., de Groot B. L., J. Chem. Theory Comput. 8, 2373–2382 (2012). New soft-core potential function for molecular dynamics based alchemical free energy calculations."
SHIRTS = "Shirts M. R., Chodera J. D., J. Chem. Phys. 129, 124105 (2008). Statistically optimal analysis of samples from multiple equilibrium states (MBAR)."

LAMBDA_KEYS = ["fep-lambdas", "coul-lambdas", "vdw-lambdas", "bonded-lambdas", "restraint-lambdas", "mass-lambdas", "temperature-lambdas"]

define("CL401", "fep-no-lambda", "Free energy on, but no lambda state chosen", E,
       "With free-energy = yes you must choose the lambda state with init-lambda-state (or init-lambda).")
define("CL402", "lambda-lengths", "Lambda arrays have different lengths", E,
       "Every *-lambdas array must have the same number of entries (one per lambda state); grompp stops otherwise.")
define("CL403", "init-lambda-both", "init-lambda and init-lambda-state both set", E,
       "Use only one: init-lambda-state picks a window from the arrays; init-lambda is for slow growth.")
define("CL404", "lambda-state-range", "init-lambda-state is out of range", E,
       "init-lambda-state counts from 0, so it must be smaller than the number of lambda states.")
define("CL405", "softcore-off", "Lennard-Jones is decoupled without soft-core", S,
       "Removing Lennard-Jones interactions with sc-alpha = 0 (Beutler soft-core) lets atoms overlap near the "
       "end state: the 'endpoint catastrophe'. dH/dλ diverges and the free energy is wrong or the run crashes.")
define("CL406", "coulomb-vdw-order", "Charges are on while Lennard-Jones is being removed", S,
       "If van der Waals is turned off while charges are still on, opposite charges collapse onto each other. "
       "Turn Coulomb off first (decoupling), or on last (coupling), unless sc-coul = yes.")
define("CL407", "couple-identical", "couple-lambda0 equals couple-lambda1", E,
       "Both end states are identical, so nothing is coupled or decoupled; grompp stops.")
define("CL408", "couple-moltype-missing", "couple-moltype is not in the topology", E,
       "couple-moltype must name a [ moleculetype ] in the topology.")
define("CL409", "lambda-neighbors", "Only neighbouring lambda energies are written", N,
       "With calc-lambda-neighbors = 1 you can use BAR, but MBAR needs the energies at all states (-1).")
define("CL410", "no-dhdl", "No free-energy output", W,
       "nstdhdl = 0 writes no dH/dλ or ΔH data: there is nothing to analyze afterwards.")
define("CL411", "sc-r-power", "sc-r-power must be 6", E,
       "sc-r-power = 48 was removed in GROMACS 2021; only 6 is allowed.")
define("CL412", "sc-power", "sc-power must be 1 or 2", E, "Only sc-power = 1 or 2 are supported.")
define("CL413", "sc-sigma", "Unusual sc-sigma", N, "The standard value is 0.3 nm.")
define("CL414", "couple-without-fep", "couple-moltype set but free-energy = no", W,
       "Coupling settings are ignored unless free-energy = yes.")
define("CL415", "lambda-values", "Unusual lambda values", W,
       "Lambda values are normally between 0 and 1 and change monotonically from state to state.")
define("CL416", "couple-intramol", "couple-intramol = yes", N,
       "With couple-intramol = yes the intramolecular non-bonded interactions are also decoupled; usually you want no.")
define("CL417", "init-lambda-continuous", "Using init-lambda for a fixed window", N,
       "init-lambda with delta-lambda = 0 works, but init-lambda-state is clearer and makes all states available for BAR/MBAR.")


def lambda_arrays(m) -> dict[str, list[float]]:
    out = {}
    for k in LAMBDA_KEYS:
        if m.is_set(k):
            vals = m.reals(k)
            if vals is not None:
                out[k] = vals
    return out


def effective(m, arrays, key, n):
    if key in arrays:
        return arrays[key]
    if "fep-lambdas" in arrays:
        return arrays["fep-lambdas"]
    return [0.0] * n


_ON = {"vdw-q": {"vdw", "q"}, "vdw": {"vdw"}, "q": {"q"}, "none": set()}


@rule("CL401", "fep-no-lambda", "Free energy on, but no lambda state chosen", E)
def check_free_energy(ctx):
    m = ctx.mdp
    out = []
    fe = m.yes("free-energy")
    moltype = m.raw("couple-moltype")
    if not fe:
        if m.is_set("couple-moltype"):
            out.append(ctx.finding("CL414", f"couple-moltype = {moltype} is ignored because free-energy = no.",
                                   key="couple-moltype", fixes=(ctx.fix("free-energy", "yes"),)))
        return out
    arrays = lambda_arrays(m)
    lengths = {k: len(v) for k, v in arrays.items()}
    n = max(lengths.values()) if lengths else 0
    if len(set(lengths.values())) > 1:
        detail = ", ".join(f"{k}: {v}" for k, v in lengths.items())
        out.append(ctx.finding("CL402", f"Lambda arrays have different lengths ({detail}).",
                               key=max(lengths, key=lambda k: m.line(k) or 0)))
    state = m.int("init-lambda-state")
    lam = m.real("init-lambda")
    if (state is None or state < 0) and (lam is None or lam < 0):
        out.append(ctx.finding("CL401", "free-energy = yes but neither init-lambda-state nor init-lambda is set.",
                               key="free-energy", hint="Set init-lambda-state = 0 (and change it per window)."))
    if state is not None and state >= 0 and lam is not None and lam >= 0:
        out.append(ctx.finding("CL403", "Both init-lambda and init-lambda-state are set.", key="init-lambda",
                               fixes=(ctx.fix("init-lambda", "-1"),)))
    if state is not None and state >= 0:
        if n == 0:
            out.append(ctx.finding("CL404", f"init-lambda-state = {state} but no lambda arrays (fep-lambdas, vdw-lambdas, ...) are set.",
                                   key="init-lambda-state"))
        elif state >= n:
            out.append(ctx.finding("CL404", f"init-lambda-state = {state}, but there are only {n} states (0 to {n - 1}).",
                                   key="init-lambda-state"))
    if lam is not None and lam >= 0 and (m.real("delta-lambda") or 0) == 0 and arrays and not (state is not None and state >= 0):
        out.append(ctx.finding("CL417", f"init-lambda = {lam:g} with delta-lambda = 0.", key="init-lambda"))

    for k, vals in arrays.items():
        if any(v < -1e-9 or v > 1 + 1e-9 for v in vals):
            out.append(ctx.finding("CL415", f"{k} has values outside 0–1: {m.raw(k)}.", key=k))
        elif len(vals) > 2:
            diffs = [b - a for a, b in zip(vals, vals[1:])]
            if any(d > 1e-9 for d in diffs) and any(d < -1e-9 for d in diffs):
                out.append(ctx.finding("CL415", f"{k} goes up and down: {m.raw(k)}.", key=k))

    # couple-moltype
    l0, l1 = m.enum("couple-lambda0"), m.enum("couple-lambda1")
    if m.is_set("couple-moltype"):
        if l0 == l1:
            out.append(ctx.finding("CL407", f"couple-lambda0 and couple-lambda1 are both '{l0}'.", key="couple-lambda1",
                                   fixes=(ctx.fix("couple-lambda1", "none"),) if l0 == "vdw-q" else ()))
        top = ctx.topology
        if top is not None and top.moltype(moltype) is None:
            names = ", ".join(list(top.moleculetypes)[:12])
            out.append(ctx.finding("CL408", f"couple-moltype = {moltype} is not a molecule type in the topology (found: {names}).",
                                   key="couple-moltype"))
        if m.yes("couple-intramol"):
            out.append(ctx.finding("CL416", "couple-intramol = yes.", key="couple-intramol"))

    # soft-core
    sc_func = m.enum("sc-function") or "beutler"
    vdw = effective(m, arrays, "vdw-lambdas", n) if n else []
    coul = effective(m, arrays, "coul-lambdas", n) if n else []
    vdw_changes_couple = m.is_set("couple-moltype") and (("vdw" in _ON.get(l0, set())) != ("vdw" in _ON.get(l1, set())))
    vdw_changes_arrays = bool(vdw) and (max(vdw) - min(vdw) > 1e-9)
    if sc_func == "beutler" and (m.real("sc-alpha") or 0.0) == 0.0 and vdw_changes_arrays:
        if vdw_changes_couple:
            out.append(ctx.finding("CL405", f"Lennard-Jones of {moltype} is switched off along lambda, but sc-alpha = 0 (no soft-core).",
                                   key="sc-alpha" if m.is_set("sc-alpha") else "couple-moltype",
                                   fixes=(ctx.fix("sc-alpha", "0.5"), ctx.fix("sc-power", "1"), ctx.fix("sc-sigma", "0.3")),
                                   cite=(BEUTLER, GAPSYS)))
        else:
            out.append(ctx.finding("CL405", "vdw-lambdas change along lambda but sc-alpha = 0 (no soft-core). If atoms appear or disappear, this diverges.",
                                   key="sc-alpha" if m.is_set("sc-alpha") else "vdw-lambdas", severity=W,
                                   fixes=(ctx.fix("sc-alpha", "0.5"),), cite=(BEUTLER,)))
    # order of coulomb vs vdw
    if m.is_set("couple-moltype") and n and not m.yes("sc-coul"):
        on0, on1 = _ON.get(l0, set()), _ON.get(l1, set())
        bad = None
        if {"vdw", "q"} <= on0 and not (on1 & {"vdw", "q"}):  # decoupling as lambda goes 0 -> 1
            for i, (c, v) in enumerate(zip(coul, vdw)):
                if v > c + 1e-9:
                    bad = (i, c, v)
                    break
        elif {"vdw", "q"} <= on1 and not (on0 & {"vdw", "q"}):  # coupling as lambda goes 0 -> 1
            for i, (c, v) in enumerate(zip(coul, vdw)):
                if c > v + 1e-9:
                    bad = (i, c, v)
                    break
        if bad:
            i, c, v = bad
            out.append(ctx.finding("CL406", f"At lambda state {i}, vdw-lambda = {v:g} but coul-lambda = {c:g}: Lennard-Jones is removed while charges are still (partly) on.",
                                   key="vdw-lambdas" if "vdw-lambdas" in arrays else "fep-lambdas",
                                   hint="Change coul-lambdas first (0 → 1 while vdw-lambdas stay 0), then vdw-lambdas.",
                                   cite=(BEUTLER,)))
    if m.is_set("sc-r-power") and abs((m.real("sc-r-power") or 6) - 6) > 1e-9:
        out.append(ctx.finding("CL411", f"sc-r-power = {m.raw('sc-r-power')}.", key="sc-r-power", fixes=(ctx.fix("sc-r-power", "6"),)))
    if m.is_set("sc-power") and (m.int("sc-power") not in (1, 2)):
        out.append(ctx.finding("CL412", f"sc-power = {m.raw('sc-power')}.", key="sc-power", fixes=(ctx.fix("sc-power", "1"),)))
    if m.is_set("sc-sigma") and abs((m.real("sc-sigma") or 0.3) - 0.3) > 1e-6:
        out.append(ctx.finding("CL413", f"sc-sigma = {m.raw('sc-sigma')} (standard 0.3).", key="sc-sigma"))

    if n > 2 and (m.int("calc-lambda-neighbors") or 1) != -1:
        out.append(ctx.finding("CL409", f"calc-lambda-neighbors = {m.raw('calc-lambda-neighbors')}: MBAR needs -1.",
                               key="calc-lambda-neighbors" if m.is_set("calc-lambda-neighbors") else "free-energy",
                               fixes=(ctx.fix("calc-lambda-neighbors", "-1"),), cite=(SHIRTS,)))
    if ctx.dynamics and (m.int("nstdhdl") or 0) == 0:
        out.append(ctx.finding("CL410", "nstdhdl = 0: no free-energy data will be written.", key="nstdhdl",
                               fixes=(ctx.fix("nstdhdl", "100"),)))
    return out
