# SPDX-License-Identifier: GPL-3.0-or-later
"""Command line: CactusLint -f md.mdp --ff charmm36m

Flags follow grompp (-f, -p, -c, -n) so the command reads like the one you
already type. Files can also be given without flags; their type is taken
from the extension (.mdp, .top, .gro/.pdb, .ndx).
"""

from __future__ import annotations

import argparse
import glob
import sys
import textwrap
from pathlib import Path

from cactuslint import __version__, forcefields
from cactuslint.config import CONFIG_NAME, TEMPLATE
from cactuslint.findings import Severity
from cactuslint.lint import SIMS, Options, UsageError, run_lint
from cactuslint.style import Painter, stdout_painter

EPILOG = """\
levels (each has its own color and symbol):
  NOTE          something to pay attention to
  WARNING       a potential error: it may or may not cause artifacts
  ERROR         grompp will refuse this (or needs -maxwarn)
  SILENT ERROR  grompp accepts this, but the results will be wrong

examples:
  CactusLint -f md.mdp --ff charmm36m
  CactusLint -f em.mdp nvt.mdp npt.mdp md.mdp -p topol.top -c conf.gro -n index.ndx
  CactusLint -f windows/us_*.mdp --windows --sim umbrella
  CactusLint -f md.mdp --fix             (writes md.fixed.mdp)
  CactusLint --init                      (writes a commented cactuslint.cfg)
  CactusLint --explain CL216

exit codes: 0 = no errors, 1 = errors (or --fail-on level reached), 2 = usage problem
"""


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        prog="CactusLint",
        description="A prickly linter for GROMACS inputs: .mdp files, topologies, structures and index files.",
        epilog=EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument("files", nargs="*", help="files to check; type taken from the extension")
    g = ap.add_argument_group("input files (like grompp)")
    g.add_argument("-f", "--mdp", nargs="+", default=[], metavar="MDP",
                   help="one or more .mdp files. Several files = a pipeline in run order (em nvt npt md)")
    g.add_argument("-p", "--top", metavar="TOP", help="topology (.top)")
    g.add_argument("-c", "--structure", metavar="GRO", help="structure (.gro or .pdb)")
    g.add_argument("-n", "--index", metavar="NDX", help="index file (.ndx)")
    s = ap.add_argument_group("what you are simulating")
    s.add_argument("--ff", "--forcefield", dest="ff", metavar="NAME",
                   help="force field: charmm36m, amber, opls, martini3, gromos (or a .toml profile). "
                        "Detected from the topology if not given")
    s.add_argument("--sim", "--protocol", dest="sim", action="append", default=[], metavar="TYPE[,TYPE]",
                   help="simulation type(s): " + ", ".join(SIMS))
    s.add_argument("--stage", choices=["em", "nvt", "npt", "production"],
                   help="force the stage for every file (normally from the file name and settings)")
    s.add_argument("--windows", "--replicas", dest="windows", action="store_true",
                   help="the .mdp files are parallel runs (umbrella/lambda windows, replicas), not a pipeline")
    s.add_argument("--gmx-version", metavar="VERSION", help="GROMACS version to check against (default: detected from gmx)")
    c = ap.add_argument_group("project file")
    c.add_argument("-x", "--extend", dest="extend", action="append", default=[], metavar="CFG",
                   help=f"project file with extra expectations (default: find {CONFIG_NAME} near the .mdp)")
    c.add_argument("--no-config", action="store_true", help=f"ignore any {CONFIG_NAME}")
    c.add_argument("--init", action="store_true", help=f"write a commented {CONFIG_NAME} template here and exit")
    o = ap.add_argument_group("output")
    o.add_argument("--format", choices=["text", "json", "github"], default="text", help="output format (default: text)")
    o.add_argument("--color", choices=["auto", "always", "never"], default="auto", help="colors (default: auto; NO_COLOR is respected)")
    o.add_argument("--min-level", choices=["note", "warning", "error", "silent-error"], help="hide findings below this level")
    o.add_argument("--fail-on", choices=["note", "warning", "error", "silent-error"],
                   help="exit with 1 if a finding at this level or above exists (default: error)")
    o.add_argument("--all", action="store_true", help="show every finding (no '… and N more')")
    o.add_argument("--brief", action="store_true", help="hide the 'Why' and 'Ref' lines")
    o.add_argument("-q", "--quiet", action="store_true", help="only print the summary")
    x = ap.add_argument_group("fixing")
    x.add_argument("--fix", action="store_true", help="write NAME.fixed.mdp with the suggested fixes applied")
    x.add_argument("--fix-in-place", action="store_true", help="apply fixes to the .mdp itself (keeps NAME.mdp.bak)")
    i = ap.add_argument_group("information")
    i.add_argument("--list-rules", action="store_true", help="list every rule")
    i.add_argument("--list-ff", action="store_true", help="list the force-field profiles")
    i.add_argument("--explain", metavar="RULE", help="explain one rule, e.g. CL216 or berendsen-thermostat")
    i.add_argument("--version", action="version", version=f"CactusLint {__version__}")
    return ap


def _expand(items: list[str]) -> list[str]:
    out = []
    for it in items:
        if any(ch in it for ch in "*?[") and not Path(it).exists():
            matches = sorted(glob.glob(it))
            out.extend(matches if matches else [it])
        else:
            out.append(it)
    return out


def classify_files(args) -> tuple[list[str], str | None, str | None, str | None]:
    mdps: list[str] = []
    top, gro, ndx = args.top, args.structure, args.index
    for f in _expand(list(args.mdp) + list(args.files)):
        suffix = Path(f).suffix.lower()
        if suffix == ".mdp":
            mdps.append(f)
        elif suffix == ".top":
            if top and top != f:
                raise UsageError(f"two topologies given: {top} and {f}")
            top = f
        elif suffix in (".gro", ".pdb", ".g96"):
            if gro and gro != f:
                raise UsageError(f"two structures given: {gro} and {f}")
            gro = f
        elif suffix == ".ndx":
            ndx = f
        elif suffix == ".cfg":
            args.extend.append(f)
        else:
            raise UsageError(f"don't know what kind of file '{f}' is (expected .mdp, .top, .gro, .pdb, .ndx)")
    return mdps, top, gro, ndx


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    p = stdout_painter(args.color)
    try:
        if args.init:
            return _init()
        if args.list_rules:
            print(list_rules(p))
            return 0
        if args.list_ff:
            print(list_ff(p))
            return 0
        if args.explain:
            return explain(args.explain, p)
        mdps, top, gro, ndx = classify_files(args)
        opts = Options(
            mdps=mdps, topology=top, structure=gro, index=ndx, forcefield=args.ff, sims=args.sim,
            stage=args.stage, windows=args.windows, config_paths=args.extend, no_config=args.no_config,
            gmx_version=args.gmx_version,
        )
        run, findings = run_lint(opts)
    except UsageError as exc:
        print(f"CactusLint: {exc}", file=sys.stderr)
        return 2

    min_level = args.min_level or run.config.min_level
    shown = findings
    if min_level:
        floor = Severity.parse(min_level)
        shown = [f for f in findings if f.severity >= floor]

    if args.format == "json":
        from cactuslint.report import render_json

        sys.stdout.write(render_json(run, shown))
    elif args.format == "github":
        from cactuslint.report import render_github

        sys.stdout.write(render_github(run, shown))
    else:
        from cactuslint.report import render_text

        sys.stdout.write(render_text(run, shown, p, show_all=args.all, brief=args.brief, quiet=args.quiet))

    if args.fix or args.fix_in_place:
        _do_fix(run, findings, p, args)

    fail_on = Severity.parse(args.fail_on or run.config.fail_on or "error")
    return 1 if any(f.severity >= fail_on for f in findings) else 0


def _do_fix(run, findings, p: Painter, args) -> None:
    from cactuslint.fix import apply_fixes, fixed_path

    stream = sys.stdout if args.format == "text" else sys.stderr
    for mdp in run.mdps:
        target = fixed_path(mdp.path, args.fix_in_place)
        res = apply_fixes(mdp, findings, target)
        if not res.changes:
            print(f"  Auto-fix: nothing to fix automatically in {mdp.name}.", file=stream)
            continue
        print(p.bold(f"  Auto-fix: wrote {target} ({len(res.changes)} change(s))"), file=stream)
        for ch in res.changes:
            print("    " + p.dim("• " + ch), file=stream)
        # Re-check the fixed file so you see what is left.
        try:
            opts = Options(mdps=[str(target)], topology=run.topology_path, structure=run.structure.path if run.structure else None,
                           index=run.index_path, forcefield=run.ff.source if run.ff and run.ff.source.endswith(".toml") and Path(run.ff.source).is_file() else (run.ff.id if run.ff else None),
                           sims=sorted(run.cli_sims), stage=run.contexts[run.mdps.index(mdp)].stage,
                           config_paths=[x.strip() for x in run.config.path.split(",")] if run.config.path else [],
                           no_config=not run.config.path, gmx_version=f"{run.gmx[0]}.{run.gmx[1]}" if run.gmx_known else None)
            _, after = run_lint(opts)
            mine = [f for f in after if f.file == str(target)]
            from cactuslint.report import ORDER, PLURAL, counts

            c = counts(mine)
            left = ", ".join(f"{c[s]} {PLURAL[s][0 if c[s] == 1 else 1]}" for s in ORDER if c[s]) or "nothing"
            print("    " + f"Still in {Path(target).name}: {left} (these need your decision).", file=stream)
        except UsageError:
            pass
        print("", file=stream)


def _init() -> int:
    target = Path.cwd() / CONFIG_NAME
    if target.exists():
        print(f"CactusLint: {target} already exists; not overwriting it.", file=sys.stderr)
        return 2
    target.write_text(TEMPLATE, encoding="utf-8")
    print(f"Wrote {target}. Open it and remove the ';' in front of the lines you want.")
    return 0


def list_rules(p: Painter) -> str:
    import cactuslint.rules  # noqa: F401
    from cactuslint.rules.registry import RULES

    out = []
    current = None
    for rid in sorted(RULES):
        r = RULES[rid]
        if r.category != current:
            current = r.category
            out.append("")
            out.append(p.header(current))
        level = p.fg(f"{r.severity.label:<12s}", r.severity)
        out.append(f"  {p.bold(rid)}  {level}  {r.title}  {p.dim('(' + r.name + ')')}")
    out.append("")
    out.append(p.dim("The level shown is the usual one; some rules raise or lower it depending on the situation."))
    out.append(p.dim("Explain one rule: CactusLint --explain CL216.  Silence one: '; cactuslint: disable=CL216' on the line, or [ rules ] in cactuslint.cfg."))
    return "\n".join(out)


def list_ff(p: Painter) -> str:
    out = []
    for ff in forcefields.builtin().values():
        out.append(p.header(f"{ff.name}") + p.dim(f"   --ff {ff.id}"))
        out.append(f"  {ff.summary}")
        out.append(p.dim("  also accepted: " + ", ".join(sorted(set(ff.aliases))[:12])))
        out.append("")
    out.append(p.dim("You can also pass your own profile: --ff myff.toml (same format as the built-in files)."))
    return "\n".join(out)


def explain(text: str, p: Painter) -> int:
    import cactuslint.rules  # noqa: F401
    from cactuslint.rules.registry import find_rule

    r = find_rule(text)
    if r is None:
        print(f"CactusLint: unknown rule '{text}'. See --list-rules.", file=sys.stderr)
        return 2
    print(f"{p.bold(r.id)}  {r.title}  {p.dim('(' + r.name + ')')}")
    print(f"Usual level: {p.fg(r.severity.label, r.severity)}  ({r.severity.meaning})")
    print(f"Category:    {r.category}")
    print()
    for para in r.explain.split("\n\n"):
        print(textwrap.fill(para, 90))
    if r.id.startswith("CL21") or r.id == "CL221":
        print()
        for ff in forcefields.builtin().values():
            for exp in ff.expectations:
                if exp.rule == r.id:
                    print(p.header(ff.name) + f": expects {exp.describe_expected()}  [{exp.severity.label}]")
                    if exp.why:
                        print(textwrap.indent(textwrap.fill(exp.why, 86), "    "))
    print()
    print(p.dim(f"Silence it on one line: '; cactuslint: disable={r.id}'.  In cactuslint.cfg: [ rules ]  {r.id} = off"))
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
