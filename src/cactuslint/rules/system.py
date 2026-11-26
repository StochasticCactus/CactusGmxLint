# SPDX-License-Identifier: GPL-3.0-or-later
"""CL8xx: topology, structure and index files, and how they fit the .mdp."""

from __future__ import annotations

from pathlib import Path

from cactuslint import forcefields, residues
from cactuslint.findings import Finding, Severity
from cactuslint.rules.registry import define, rule

N, W, E, S = Severity.NOTE, Severity.WARNING, Severity.ERROR, Severity.SILENT_ERROR

define("CL801", "include-missing", "#include file not found", E,
       "grompp stops when an #include file cannot be found.")
define("CL802", "atom-count", "Topology and structure have different numbers of atoms", E,
       "grompp stops: 'number of coordinates in coordinate file does not match topology'. Usually a [ molecules ] count is off.")
define("CL803", "molecule-order", "Molecules are in a different order than in the structure", E,
       "The order of [ molecules ] must match the order of the atoms in the structure. grompp only warns about "
       "the atom names (needs -maxwarn), and if you force it, coordinates are given to the wrong atoms.")
define("CL804", "atom-names", "Atom names differ between topology and structure", W,
       "grompp warns and uses the topology names. A few differences (e.g. terminal oxygens) can be harmless; "
       "many usually mean a wrong atom order or a different residue variant.")
define("CL805", "undefined-moleculetype", "[ molecules ] names an undefined molecule type", E,
       "Every name in [ molecules ] needs a [ moleculetype ] (often from an #include that is missing).")
define("CL806", "duplicate-moleculetype", "Molecule type defined twice", E,
       "Two [ moleculetype ] sections with the same name; grompp stops.")
define("CL807", "non-integer-charge", "Non-integer charge", W,
       "A molecule's charges should add up to a whole number. A fractional total usually means broken or "
       "mismatched parameters (wrong ligand file, a deleted atom, a renamed residue).")
define("CL808", "net-charge", "System is not neutral", N,
       "With PME a net charge is compensated by a uniform background charge. That's often fine, but it "
       "can cause artifacts; most protocols add counter-ions.")
define("CL809", "forcefield-mismatch", "The force field you named doesn't match the topology", S,
       "CactusLint checked your .mdp against one force field, but the topology was built with another. "
       "Either --ff is wrong or the topology includes the wrong force field.")
define("CL810", "posres-no-effect", "define -DPOSRES has no effect", E,
       "The .mdp defines a position-restraint macro, but no #ifdef in the topology uses it, so nothing is restrained. "
       "Since GROMACS 2022 grompp warns about unused -D macros, so it needs -maxwarn.")
define("CL811", "posres-production", "Position restraints in production", W,
       "Production runs normally have no position restraints. Check the define line.")
define("CL812", "posres-index", "Position restraint refers to a non-existent atom", E,
       "[ position_restraints ] atom numbers count from 1 inside each molecule type. A number larger than the "
       "molecule usually means the restraint file was made for the whole system or another molecule.")
define("CL813", "directive-order", "Topology sections are in the wrong order", E,
       "[ defaults ] comes first, then all parameter sections ([ atomtypes ] ...), then molecule types, then [ system ] and [ molecules ].")
define("CL814", "atomtype-redefined", "Atom type defined twice", W,
       "Usually a ligand .itp that repeats force-field atom types.")
define("CL815", "group-not-found", "Index group not found", E,
       "Every group named in the .mdp (tc-grps, comm-grps, energygrps, pull groups, freezegrps, ...) must exist "
       "in the index file (-n), or among the default groups if you don't use one. grompp stops otherwise.")
define("CL816", "tc-grps-coverage", "tc-grps don't cover every atom exactly once", E,
       "Each atom must belong to exactly one temperature-coupling group; grompp stops otherwise.")
define("CL817", "missing-section", "Topology section missing", E, "A topology needs [ system ] and [ molecules ].")
define("CL818", "water-model", "Water model does not fit the force field", W,
       "Force fields are developed with a specific water model (ff19SB: OPC; CHARMM: CHARMM TIP3P; GROMOS: SPC).")
define("CL819", "structure-file", "Problem in the structure file", E, "The coordinate file could not be read cleanly.")
define("CL820", "energygrps", "energygrps set", N,
       "Energy groups are not supported on GPUs: mdrun computes the non-bonded interactions on the CPU, "
       "which is much slower. Remove energygrps for production; compute group energies later with gmx mdrun -rerun.")
define("CL821", "topology-syntax", "Topology could not be read cleanly", W,
       "A line or directive in the topology is malformed. Text before the first [ directive ] of a file is ignored "
       "by grompp (force fields shipped with GROMACS start with a '*' banner), so that is only a note, and only for "
       "your own files.")
define("CL823", "net-charge-ewald", "Net charge with Ewald electrostatics", E,
       "grompp warns (so it needs -maxwarn) when a system with a net charge (above 1e-4 e) uses PME or Ewald: the "
       "uniform neutralizing background can cause artifacts, e.g. ions moving into low-dielectric regions. "
       "Add counter-ions (gmx genion -neutral).")
define("CL822", "index-file", "Problem in the index file", W, "The index file could not be read cleanly.")

GROUP_KEYS = ["tc-grps", "comm-grps", "energygrps", "freezegrps", "compressed-x-grps", "energygrp-excl",
              "energygrp-table", "user1-grps", "user2-grps", "orire-fitgrp", "QMMM-grps", "IMD-group"]

_HIS = {"HIS", "HSD", "HSE", "HSP", "HID", "HIE", "HIP", "HISD", "HISE", "HISH", "HIS1", "HISA", "HISB"}
_TERMINAL_O = {"O", "OT1", "OT2", "OC1", "OC2", "OXT", "O1", "O2"}


def _same_res(a: str, b: str) -> bool:
    a, b = a.upper()[:5], b.upper()[:5]
    if a == b:
        return True
    if a in _HIS and b in _HIS:
        return True
    return residues.classify(a) == "water" and residues.classify(b) == "water"


@rule("CL801", "include-missing", "#include file not found", E, scope="system")
def check_system(sctx):
    top = sctx.topology
    out: list[Finding] = []
    if top is not None:
        for p in top.problems:
            out.append(Finding(rule=p.rule, severity=p.severity, message=p.message, file=p.file, line=p.line,
                               hint=p.hint, why=p.why))
        out.extend(_molecules(sctx, top))
        out.extend(_charges(sctx, top))
        out.extend(_posres_bounds(top))
        out.extend(_ff_consistency(sctx, top))
    s = sctx.structure
    if s is not None:
        for p in s.problems:
            out.append(Finding(rule="CL819", severity=E, message=p.message, file=s.path, line=p.line, hint=p.hint))
        if top is not None:
            out.extend(_compare(top, s))
    idx = sctx.run.index
    if idx is not None:
        for p in idx.problems:
            out.append(Finding(rule="CL822", severity=W, message=p.message, file=idx.path, line=p.line))
        natoms = s.natoms if s is not None else (top.natoms if top is not None else None)
        if natoms:
            for name, atoms in idx.groups.items():
                if atoms and (atoms[-1] >= natoms or atoms[0] < 0):
                    out.append(Finding(rule="CL822", severity=E, file=idx.path, line=None,
                                       message=f"Group '{name}' contains atom {atoms[-1] + 1}, but the system has only {natoms} atoms.",
                                       hint="The index file was made for a different structure; rebuild it with gmx make_ndx."))
    return out


def _molecules(sctx, top):
    out = []
    for name, _count, file, line in top.molecules:
        if top.moltype(name) is None:
            known = ", ".join(list(top.moleculetypes)[:15]) or "none"
            out.append(Finding(rule="CL805", severity=E, file=file, line=line,
                               message=f"[ molecules ] lists '{name}', but no [ moleculetype ] with that name exists (defined: {known}).",
                               hint="Add the #include for its .itp file, or fix the name."))
    return out


def _charges(sctx, top):
    out = []
    reported = set()
    for name, _count, _file, _line in top.molecules:
        mt = top.moltype(name)
        if mt is None or name in reported:
            continue
        reported.add(name)
        q = mt.charge
        if abs(q - round(q)) > 0.01:
            out.append(Finding(rule="CL807", severity=W, file=mt.file, line=mt.line,
                               message=f"Molecule type '{name}' has a total charge of {q:+.4f} (not a whole number)."))
    total = top.total_charge()
    if total is not None and top.molecules:
        if abs(total - round(total)) > 0.01:
            out.append(Finding(rule="CL807", severity=W, file=top.path, line=None,
                               message=f"The whole system has a non-integer charge of {total:+.4f}."))
        elif abs(total) > 0.5 and "membrane" not in sctx.protocols:
            out.append(Finding(rule="CL808", severity=N, file=top.path, line=top.molecules[-1][3],
                               message=f"The system has a net charge of {total:+.0f} e.", hint="Add counter-ions with gmx genion -neutral."))
    return out


def _posres_bounds(top):
    out = []
    for mt in top.moleculetypes.values():
        n = len(mt.atoms)
        bad = [(i, f, ln) for i, f, ln in mt.posres if i > n or i < 1]
        if bad and n:
            i, f, ln = bad[0]
            out.append(Finding(rule="CL812", severity=E, file=f, line=ln,
                               message=f"Position restraint on atom {i}, but molecule type '{mt.name}' has only {n} atoms"
                                       + (f" ({len(bad)} such lines)." if len(bad) > 1 else "."),
                               hint="Regenerate the restraint file for this molecule only (gmx genrestr on that molecule), "
                                    "and include it right after that molecule's [ moleculetype ]."))
    return out


def _ff_consistency(sctx, top):
    out = []
    ff = sctx.ff
    if ff is None:
        return out
    det = forcefields.detect_from_includes(top.include_targets())
    if det and det[0].id != ff.id:
        out.append(Finding(rule="CL809", severity=S, file=top.path, line=None,
                           message=f"You chose {ff.name}, but the topology includes '{det[1]}' ({det[0].name}).",
                           hint=f"Use --ff {det[0].id}, or fix the topology."))
    elif top.defaults:
        ok = forcefields.matches_defaults(ff, top.defaults)
        if ok is False:
            d = top.defaults
            where = top.defaults_where
            others = [x.name for x in forcefields.detect_from_defaults(d)]
            out.append(Finding(rule="CL809", severity=S, file=where[0] if where else top.path, line=where[1] if where else None,
                               message=(f"The topology's [ defaults ] (comb-rule {d.get('comb_rule')}, fudgeLJ {d.get('fudge_lj')}, "
                                        f"fudgeQQ {d.get('fudge_qq')}) don't match {ff.name}"
                                        + (f"; they look like {' or '.join(others)}." if others else "."))))
    waters = top.water_models()
    if waters and ff.water_models:
        incl = " ".join(top.include_targets()).lower()
        if ff.id == "amber" and ("19sb" in incl) and waters & {"tip3p", "spc", "spce"}:
            out.append(Finding(rule="CL818", severity=W, file=top.path, line=None,
                               message=f"ff19SB with {', '.join(sorted(waters))} water: ff19SB was developed for OPC water.",
                               cite=("Tian C. et al., J. Chem. Theory Comput. 16, 528–552 (2020).",)))
        elif not waters & set(ff.water_models):
            out.append(Finding(rule="CL818", severity=N, file=top.path, line=None,
                               message=f"Water model {', '.join(sorted(waters))} is unusual with {ff.name} (usual: {', '.join(ff.water_models)})."))
    return out


def _compare(top, s):
    out = []
    n_top = top.natoms
    if n_top is None:
        return out
    n_s = s.natoms
    if n_top != n_s:
        diff = n_s - n_top
        hints = []
        for name, count, _, _ in top.molecules:
            mt = top.moltype(name)
            if mt and mt.atoms and abs(diff) % len(mt.atoms) == 0:
                k = diff // len(mt.atoms)
                hints.append(f"{name} {count + k} (instead of {count})")
        hint = ("If one count is off, it may be: " + "; ".join(hints[:3]) + ".") if hints else None
        out.append(Finding(rule="CL802", severity=E, file=top.path, line=top.molecules[-1][3] if top.molecules else None,
                           message=f"The topology has {n_top:,} atoms but {s.name} has {n_s:,} ({diff:+,}).", hint=hint))
    # Walk the atoms in order
    res_bad = None
    res_mismatch = 0
    name_mismatch = 0
    examples = []
    i = 0
    for mol, atom in top.iter_atoms():
        if i >= n_s:
            break
        sres, sname = s.resname[i], s.atomname[i]
        if not _same_res(atom.resname, sres):
            res_mismatch += 1
            if res_bad is None:
                res_bad = (i, mol, atom.resname, atom.name, sres, sname)
        elif atom.name[:5].upper() != sname.upper():
            if not (atom.name.upper() in _TERMINAL_O and sname.upper() in _TERMINAL_O):
                name_mismatch += 1
                if len(examples) < 4:
                    examples.append(f"atom {i + 1} ({sres}): topology '{atom.name}', structure '{sname}'")
        i += 1
    if res_bad:
        idx, mol, tres, tname, sres, sname = res_bad
        out.append(Finding(rule="CL803", severity=E, file=s.path, line=s.file_line(idx),
                           message=(f"Atom {idx + 1}: the topology expects residue {tres} (molecule {mol}, atom {tname}) "
                                    f"but {s.name} has residue {sres} (atom {sname}). {res_mismatch:,} atoms have a different residue name in total."),
                           hint="Put the [ molecules ] lines in the same order as the molecules in the structure file."))
    if name_mismatch:
        out.append(Finding(rule="CL804", severity=W if name_mismatch < 100 or res_bad else E, file=s.path, line=None,
                           message=f"{name_mismatch:,} atom name(s) differ between topology and {s.name}: " + "; ".join(examples)
                                   + ("; …" if name_mismatch > len(examples) else "") + "."))
    return out


# ---- checks that need both the .mdp and the system ------------------------

@rule("CL815", "group-not-found", "Index group not found", E)
def check_groups(ctx):
    m = ctx.mdp
    out = []
    groups = ctx.groups()
    names: list[tuple[str, str]] = []
    for key in GROUP_KEYS:
        if m.is_set(key):
            names += [(key, g) for g in m.words(key)]
    if m.yes("pull"):
        for i in range(1, (m.int("pull-ngroups") or 0) + 1):
            if m.is_set(f"pull-group{i}-name"):
                names.append((f"pull-group{i}-name", m.raw(f"pull-group{i}-name")))
    if m.yes("rotation"):
        for i in range(0, (m.int("rot-ngroups") or 0)):
            if m.is_set(f"rot-group{i}"):
                names.append((f"rot-group{i}", m.raw(f"rot-group{i}")))
    if groups is not None:
        for key, name in names:
            if key == "energygrp-excl" or key == "energygrp-table":
                continue
            if groups.find(name) is None:
                available = ", ".join(list(groups.groups)[:14]) + (" …" if len(groups.groups) > 14 else "")
                if groups.is_default:
                    exact = groups.authoritative
                    out.append(ctx.finding("CL815", f"{m.written_key(key)} uses group '{name}', which is not one of the default groups ({available})"
                                           + (": without an index file (-n) grompp stops." if exact else "."),
                                           key=key, severity=E if exact else W,
                                           hint="If you made it with gmx make_ndx, pass the index file with -n. Group names are case-insensitive."
                                                + ("" if exact else " (Default groups guessed without GROMACS' residuetypes.dat.)")))
                else:
                    out.append(ctx.finding("CL815", f"{m.written_key(key)} uses group '{name}', which is not in {Path(groups.path).name} ({available}).",
                                           key=key))
        out.extend(_tc_coverage(ctx, groups))
    if m.is_set("energygrps") and ctx.dynamics and ctx.production:
        out.append(ctx.finding("CL820", f"energygrps = {m.raw('energygrps')} in a production run.", key="energygrps"))
    out.extend(_net_charge_ewald(ctx))
    # posres macro usage
    top = ctx.topology
    if top is not None and ctx.posres_defined:
        used = {n.upper() for n in top.ifdef_names}
        values = ctx.mdp.define_values()
        nothing = not any(mt.posres for mt in top.moleculetypes.values())
        # A macro with a value (-DPOSRES_FC_BB=400, CHARMM-GUI) is used by substitution inside the restraint
        # files, which we don't track: only flag it when nothing is restrained at all.
        missing = [d for d in ctx.mdp.defines() if d.upper().startswith("POSRE") and d.upper() not in used
                   and (nothing or not values.get(d))]
        if missing:
            warns = ctx.gmx >= (2022, 0)
            out.append(ctx.finding("CL810", f"define = {m.raw('define')}, but the topology never checks #ifdef {missing[0]}"
                                   + (": nothing is restrained." if nothing else ".")
                                   + (" grompp warns about the unused macro, so it needs -maxwarn." if warns else ""),
                                   key="define", severity=E if warns else W))
    if ctx.posres_defined and ctx.production and ctx.dynamics and "umbrella" not in ctx.protocols:
        active = True
        if top is not None:
            active = any(mt.posres for mt in top.moleculetypes.values())
        if active:
            out.append(ctx.finding("CL811", f"Position restraints are on (define = {m.raw('define')}) in what looks like a production run ({ctx.stage_source}).",
                                   key="define", hint="Remove -DPOSRES for production, or tell me the stage with --stage / [ stages ]."))
    return out


def _tc_coverage(ctx, groups):
    m = ctx.mdp
    if not ctx.dynamics:
        return []
    tc = m.words("tc-grps")
    if not tc or not (m.enum("tcoupl") not in ("", "no") or ctx.integrator in ("sd", "bd")):
        return []
    natoms = groups.natoms
    if natoms is None:
        if ctx.structure is not None:
            natoms = ctx.structure.natoms
        elif ctx.topology is not None:
            natoms = ctx.topology.natoms
    if not natoms:
        return []
    counts = bytearray(natoms)
    for name in tc:
        atoms = groups.atoms(name)
        if atoms is None:
            return []  # unknown group already reported
        for a in atoms:
            if 0 <= a < natoms and counts[a] < 255:
                counts[a] += 1
    missing = counts.count(0)
    double = sum(1 for c in counts if c > 1)
    out = []
    if missing:
        first = counts.index(0)
        out.append(ctx.finding("CL816", f"{missing:,} atom(s) are in none of the tc-grps ({' '.join(tc)}); the first is atom {first + 1}.",
                               key="tc-grps", hint="Use groups that together make up the whole system, e.g. Protein Non-Protein, or System."))
    if double:
        out.append(ctx.finding("CL816", f"{double:,} atom(s) are in more than one of the tc-grps ({' '.join(tc)}).", key="tc-grps"))
    return out


def _net_charge_ewald(ctx):
    top = ctx.topology
    if top is None or not top.molecules or ctx.mdp.enum("coulombtype") not in ("pme", "ewald", "p3m-ad"):
        return []
    total = top.total_charge()
    if total is None or abs(total) <= 1e-4:
        return []
    return [ctx.finding("CL823", f"The system has a net charge of {total:+.4g} e and coulombtype = {ctx.mdp.raw('coulombtype')}: "
                                 "grompp warns, so it needs -maxwarn.", key="coulombtype",
                        hint="Neutralize with gmx genion -neutral (or fix the charges if the total is not a whole number).")]
