# SPDX-License-Identifier: GPL-3.0-or-later
"""The engine: load everything, work out stage / simulation type / force
field, run every check, then apply your project settings and suppressions."""

from __future__ import annotations

import os
import re
from dataclasses import dataclass, field
from pathlib import Path

from cactuslint import forcefields, gromacs, residues
from cactuslint.config import STAGES, ProjectConfig, find_config, load_config
from cactuslint.findings import Finding, Fix, Severity
from cactuslint.forcefields import ForceField
from cactuslint.groups import Groups, default_groups, parse_ndx
from cactuslint.mdp import MdpFile, parse_mdp
from cactuslint.rules import registry
from cactuslint.structure import Structure, parse_structure
from cactuslint.topology import Topology, parse_topology

DYNAMICS = {"md", "md-vv", "md-vv-avek", "sd", "bd"}
MINIMIZERS = {"steep", "cg", "l-bfgs"}

SIMS = {
    "umbrella": "umbrella sampling windows",
    "pull": "steered MD / pulling",
    "fep": "free energy (FEP/TI)",
    "membrane": "membrane / bilayer",
    "remd": "temperature replica exchange",
    "rest2": "REST2 / Hamiltonian replica exchange",
    "metad": "metadynamics (PLUMED)",
    "awh": "AWH adaptive biasing",
}
SIM_ALIASES = {
    "us": "umbrella", "umbrellasampling": "umbrella", "wham": "umbrella", "windows": "umbrella",
    "smd": "pull", "steered": "pull", "pulling": "pull",
    "ti": "fep", "freeenergy": "fep", "alchemical": "fep", "fe": "fep", "abfe": "fep", "rbfe": "fep",
    "bilayer": "membrane", "lipid": "membrane", "lipids": "membrane", "mem": "membrane",
    "tremd": "remd", "replica": "remd", "replicaexchange": "remd",
    "hrex": "rest2", "rest": "rest2", "hremd": "rest2",
    "plumed": "metad", "metadynamics": "metad", "opes": "metad", "wtmetad": "metad",
}


class UsageError(Exception):
    """Bad command-line input; reported without a traceback (exit code 2)."""


def normalize_sim(text: str) -> str | None:
    t = re.sub(r"[^a-z0-9]", "", text.lower())
    if t in SIMS:
        return t
    return SIM_ALIASES.get(t)


@dataclass
class Options:
    mdps: list[str] = field(default_factory=list)
    topology: str | None = None
    structure: str | None = None
    index: str | None = None
    forcefield: str | None = None
    sims: list[str] = field(default_factory=list)
    stage: str | None = None
    windows: bool = False
    config_paths: list[str] = field(default_factory=list)
    no_config: bool = False
    gmx_version: str | None = None
    detect_gromacs: bool = True


@dataclass
class HeaderInfo:
    forcefield: str = ""
    gromacs: str = ""
    sims: str = ""
    config: str = ""
    files: list[str] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)


class Run:
    def __init__(self, options: Options):
        self.options = options
        self.header = HeaderInfo()
        self.findings: list[Finding] = []
        self.config = ProjectConfig()
        self.ff: ForceField | None = None
        self.gmx: tuple[int, int] = gromacs.LATEST
        self.gmx_known = False
        self.cli_sims: set[str] = set()
        self.mdps: list[MdpFile] = []
        self.contexts: list[MdpContext] = []
        self.structure: Structure | None = None
        self.index: Groups | None = None
        self.topology_path: str | None = None
        self.index_path: str | None = None
        self._top_cache: dict[tuple, Topology] = {}
        self._default_groups: Groups | None = None
        self._default_groups_done = False

    # ------------------------------------------------------------------
    def load(self) -> None:
        o = self.options
        # Project file
        if o.config_paths:
            for cp in o.config_paths:
                if not Path(cp).is_file():
                    raise UsageError(f"project file not found: {cp}")
                self.config.merge(load_config(cp, registry.find_rule))
        elif not o.no_config:
            starts = [Path(m).parent for m in o.mdps] + [Path.cwd()]
            found = find_config(starts)
            if found:
                self.config.merge(load_config(found, registry.find_rule))
        if self.config.path:
            self.header.config = self.config.path

        # Files
        self.topology_path = o.topology or self.config.topology
        structure_path = o.structure or self.config.structure
        self.index_path = o.index or self.config.index
        for label, p in (("topology", self.topology_path), ("structure", structure_path), ("index", self.index_path)):
            if p and not Path(p).is_file():
                raise UsageError(f"{label} file not found: {p}")
        for m in o.mdps:
            if not Path(m).is_file():
                raise UsageError(f"MDP file not found: {m}")
            self.mdps.append(parse_mdp(m))
        if not self.mdps and not self.topology_path and not structure_path:
            raise UsageError("nothing to check: give an .mdp file (-f), a topology (-p) or a structure (-c)")
        if structure_path:
            self.structure = parse_structure(structure_path)
        if self.index_path:
            self.index = parse_ndx(self.index_path)

        # GROMACS version
        version_text = o.gmx_version or self.config.gromacs
        if version_text:
            v = gromacs.parse_version(version_text)
            if v is None:
                raise UsageError(f"cannot read GROMACS version '{version_text}' (use e.g. 2024.2)")
            self.gmx, self.gmx_known = v, True
            self.header.gromacs = f"GROMACS {gromacs.format_version(v)} (as you set)"
        else:
            detected = gromacs.detect_version() if o.detect_gromacs else None
            if detected:
                self.gmx, self.gmx_known = detected[0], True
                self.header.gromacs = f"GROMACS {gromacs.format_version(detected[0])} (detected: {detected[1]})"
            else:
                self.header.gromacs = (
                    f"GROMACS {gromacs.format_version(gromacs.LATEST)} (assumed; set --gmx-version to check version-specific options)"
                )

        # Simulation types
        for s in list(o.sims) + list(self.config.sims):
            for part in re.split(r"[\s,]+", s):
                if not part:
                    continue
                n = normalize_sim(part)
                if n is None:
                    raise UsageError(f"unknown simulation type '{part}' (use: {', '.join(SIMS)})")
                self.cli_sims.add(n)
        if o.stage and o.stage not in STAGES:
            raise UsageError(f"unknown stage '{o.stage}' (use: {', '.join(STAGES)})")

        # Force field
        ff_name = o.forcefield or self.config.forcefield
        if ff_name:
            ff = forcefields.resolve(ff_name)
            if ff is None:
                sug = forcefields.suggest(ff_name)
                hint = f" Did you mean '{sug}'?" if sug else ""
                raise UsageError(
                    f"unknown force field '{ff_name}'.{hint} Run 'CactusLint --list-ff' to see the profiles."
                )
            self.ff = ff
            self.header.forcefield = f"{ff.name} (from {'--ff' if o.forcefield else 'cactuslint.cfg'})"
        elif self.topology_path:
            top = self.topology_for(self.mdps[0] if self.mdps else None)
            det = forcefields.detect_from_includes(top.include_targets())
            if det:
                self.ff = det[0]
                self.header.forcefield = f"{det[0].name} (detected from #include \"{det[1]}\")"
            else:
                matches = forcefields.detect_from_defaults(top.defaults or {})
                if len(matches) == 1:
                    self.ff = matches[0]
                    self.header.forcefield = f"{matches[0].name} (guessed from the topology's [ defaults ])"
        if self.ff is None:
            self.header.forcefield = "not set — force-field checks skipped (add --ff NAME)"

        self.header.files = [m.path for m in self.mdps]
        for p in (self.topology_path, structure_path, self.index_path):
            if p:
                self.header.files.append(p)

        for i, mdp in enumerate(self.mdps):
            self.contexts.append(MdpContext(self, mdp, i))

        sims = set(self.cli_sims)
        for ctx in self.contexts:
            sims |= ctx.protocols
        if not self.contexts:
            sims |= self.system_sims(self.topology_for(None)) if self.topology_path else set()
        if sims:
            parts = []
            for s in sorted(sims):
                src = "" if s in self.cli_sims else " (detected)"
                parts.append(f"{s}{src}")
            self.header.sims = ", ".join(parts)
        else:
            self.header.sims = "standard (no special simulation type)"

    # ------------------------------------------------------------------
    def topology_for(self, mdp: MdpFile | None) -> Topology | None:
        if not self.topology_path:
            return None
        defines = mdp.define_values() if mdp else {}
        inc: list[str] = []
        if mdp:
            for d in mdp.include_dirs():
                inc.append(d if os.path.isabs(d) else str(Path(mdp.path).parent / d))
                inc.append(d)
        key = (tuple(sorted(defines.items())), tuple(inc))
        if key not in self._top_cache:
            self._top_cache[key] = parse_topology(self.topology_path, defines, inc)
        return self._top_cache[key]

    def all_topologies(self) -> list[Topology]:
        if not self.topology_path:
            return []
        if not self._top_cache:
            self.topology_for(None)
        return list(self._top_cache.values())

    def groups(self, mdp: MdpFile | None = None) -> Groups | None:
        if self.index is not None:
            return self.index
        if not self._default_groups_done:
            self._default_groups_done = True
            restypes = residues.installed_residuetypes() if self.options.detect_gromacs else None
            if self.structure and self.structure.natoms:
                self._default_groups = default_groups(self.structure.resname, self.structure.atomname, restypes)
            else:
                top = self.topology_for(mdp)
                if top is not None and top.natoms:
                    names = [(a.resname, a.name) for _, a in top.iter_atoms()]
                    self._default_groups = default_groups([r for r, _ in names], [a for _, a in names], restypes)
        return self._default_groups

    def system_sims(self, top: Topology | None) -> set[str]:
        out = set()
        if top is not None and lipids_in(top, self.structure):
            out.add("membrane")
        elif top is None and self.structure is not None:
            if residues.lipid_names(set(self.structure.resname)):
                out.add("membrane")
        return out

    # ------------------------------------------------------------------
    def check(self) -> list[Finding]:
        out: list[Finding] = []
        for ctx in self.contexts:
            for fn in registry.CHECKS["mdp"]:
                out.extend(fn(ctx) or [])
        if self.topology_path or self.structure or self.index:
            tops = self.all_topologies() or [None]
            for top in tops:
                sctx = SystemContext(self, top)
                for fn in registry.CHECKS["system"]:
                    out.extend(fn(sctx) or [])
        if len(self.contexts) > 1:
            scope = "set" if self.options.windows else "pipeline"
            for fn in registry.CHECKS[scope]:
                out.extend(fn(self, self.contexts) or [])
        for fn in registry.CHECKS["run"]:
            out.extend(fn(self) or [])
        out.extend(self.config.problems)
        return self.postprocess(out)

    def postprocess(self, findings: list[Finding]) -> list[Finding]:
        by_path = {m.path: m for m in self.mdps}
        seen = set()
        out = []
        for f in findings:
            ident = f.identity()
            if ident in seen:
                continue
            seen.add(ident)
            if f.rule in self.config.rule_levels:
                level = self.config.rule_levels[f.rule]
                if level is None:
                    continue
                f.severity = level
            mdp = by_path.get(f.file or "")
            if mdp is not None and mdp.is_suppressed(f.rule, f.line):
                continue
            out.append(f)
        return out


def lipids_in(top: Topology, structure: Structure | None) -> set[str]:
    names = {name for name, _, _, _ in top.molecules}
    for name, _, _, _ in top.molecules:
        mt = top.moltype(name)
        if mt and mt.atoms:
            names |= {a.resname for a in mt.atoms[:50]}
    return residues.lipid_names(names)


class _BaseContext:
    run: Run

    @property
    def ff(self) -> ForceField | None:
        return self.run.ff

    @property
    def gmx(self) -> tuple[int, int]:
        return self.run.gmx

    @property
    def structure(self) -> Structure | None:
        return self.run.structure


class SystemContext(_BaseContext):
    def __init__(self, run: Run, top: Topology | None):
        self.run = run
        self.topology = top

    @property
    def protocols(self) -> set[str]:
        return self.run.cli_sims | self.run.system_sims(self.topology)

    def finding(self, rule: str, message: str, file: str | None = None, line: int | None = None, **kw) -> Finding:
        info = registry.RULES[rule]
        sev = kw.pop("severity", None) or info.severity
        return Finding(rule=rule, severity=sev, message=message, file=file, line=line, **kw)


class MdpContext(_BaseContext):
    def __init__(self, run: Run, mdp: MdpFile, position: int):
        self.run = run
        self.mdp = mdp
        self.position = position
        self.topology = run.topology_for(mdp)
        self.stage, self.stage_source, self.name_stage = detect_stage(mdp, run.config, run.options.stage)
        self.protocols = self._protocols()

    # ---- derived facts ---------------------------------------------------
    @property
    def integrator(self) -> str:
        return self.mdp.enum("integrator")

    @property
    def dynamics(self) -> bool:
        return self.integrator in DYNAMICS

    @property
    def minimization(self) -> bool:
        return self.integrator in MINIMIZERS

    @property
    def atomistic(self) -> bool:
        if self.ff is not None:
            return self.ff.atomistic
        dt = self.mdp.real("dt") or 0.001
        return not (self.dynamics and dt >= 0.01)

    @property
    def martini(self) -> bool:
        return self.ff is not None and self.ff.family == "martini"

    @property
    def posres_defined(self) -> bool:
        return any(d.upper().startswith("POSRES") or d.upper().startswith("POSRE") for d in self.mdp.defines())

    @property
    def production(self) -> bool:
        return self.stage == "production"

    def groups(self) -> Groups | None:
        return self.run.groups(self.mdp)

    def _protocols(self) -> set[str]:
        p = set(self.run.cli_sims)
        m = self.mdp
        if m.yes("pull"):
            ncoords = m.int("pull-ncoords") or 0
            rates = [m.real(f"pull-coord{i}-rate") or 0.0 for i in range(1, ncoords + 1)]
            types = [m.enum(f"pull-coord{i}-type") for i in range(1, ncoords + 1)]
            if "umbrella" not in p and "pull" not in p:
                if rates and all(r == 0 for r in rates) and all(t in ("umbrella", "flat-bottom", "flat-bottom-high") for t in types):
                    if not m.yes("awh"):
                        p.add("umbrella")
                elif any(r != 0 for r in rates):
                    p.add("pull")
        if m.yes("free-energy"):
            p.add("fep")
        if m.yes("awh"):
            p.add("awh")
        p |= self.run.system_sims(self.topology)
        return p

    # ---- creating findings ---------------------------------------------
    def finding(
        self,
        rule: str,
        message: str,
        key: str | None = None,
        line: int | None = None,
        severity: Severity | None = None,
        fixes: tuple[Fix, ...] | list[Fix] = (),
        hint: str | None = None,
        why: str | None = None,
        cite: tuple[str, ...] = (),
    ) -> Finding:
        info = registry.RULES[rule]
        if line is None and key is not None:
            line = self.mdp.line(key)
        return Finding(
            rule=rule,
            severity=severity or info.severity,
            message=message,
            file=self.mdp.path,
            line=line,
            fixes=tuple(fixes),
            hint=hint,
            why=why,
            cite=tuple(cite),
            key=key,
        )

    def fix(self, key: str, value: str) -> Fix:
        return Fix(self.mdp.written_key(key), value)

    def k(self, key: str) -> str:
        """How the user wrote the key (for messages)."""
        return self.mdp.written_key(key)

    def show(self, key: str) -> str:
        """'key = value' as in the file, or 'key (not set, default X)'."""
        e = self.mdp.entry(key)
        if e is not None and e.value != "":
            return f"{e.key} = {e.value}"
        default = self.mdp.raw(key)
        if default:
            return f"{self.k(key)} (not set; default {default})"
        return f"{self.k(key)} (not set)"


_STAGE_WORDS = {
    "em": "em", "min": "em", "mini": "em", "minim": "em", "minimization": "em", "minimisation": "em",
    "emin": "em", "steep": "em", "minimize": "em", "minimise": "em",
    "nvt": "nvt", "npt": "npt",
    "md": "production", "prod": "production", "production": "production", "run": "production",
    "window": "production", "win": "production", "umbrella": "production", "us": "production",
    "smd": "production", "pull": "production", "pulling": "production",
}
_EQ_WORDS = {"eq", "equil", "equilibration", "equilibrate", "equilibrium", "relax"}


def stage_from_name(path: str) -> str | None:
    tokens = [t for t in re.split(r"[^a-z]+", Path(path).stem.lower()) if t]
    found = None
    for t in tokens:
        if t in _STAGE_WORDS:
            s = _STAGE_WORDS[t]
            if s in ("em", "nvt", "npt"):
                return s
            found = found or s
        elif t in _EQ_WORDS:
            return "eq"
    return found


def detect_stage(mdp: MdpFile, config: ProjectConfig, forced: str | None) -> tuple[str, str, str | None]:
    """Return (stage, how we know, stage implied by the file name)."""
    name_stage = stage_from_name(mdp.path)
    if forced:
        return forced, "--stage", name_stage
    cfg = config.stage_for(mdp.path)
    if cfg:
        return cfg, "cactuslint.cfg", name_stage
    integrator = mdp.enum("integrator")
    if integrator in MINIMIZERS:
        return "em", "integrator", name_stage
    coupled_p = mdp.enum("pcoupl") not in ("", "no")
    posres = any(d.upper().startswith("POSRE") for d in mdp.defines())
    if name_stage in ("nvt", "npt", "production"):
        return name_stage, "file name", name_stage
    if name_stage == "eq":
        return ("npt" if coupled_p else "nvt"), "file name", name_stage
    if name_stage == "em" and integrator not in DYNAMICS:
        return "em", "file name", name_stage
    if mdp.yes("gen-vel") or posres:
        return ("npt" if coupled_p else "nvt"), "settings", name_stage
    return "production", "settings", name_stage


def run_lint(options: Options) -> tuple[Run, list[Finding]]:
    # Import rule modules so their checks register.
    import cactuslint.rules  # noqa: F401

    run = Run(options)
    run.load()
    findings = run.check()
    return run, findings
