# CactusLint 🌵

A prickly linter for molecular dynamics inputs (GROMACS, AMBER, NAMD).

CactusLint checks simulation input files against force-field requirements
**before** you burn CPU hours on them: cutoffs, dispersion correction,
constraints versus timestep, thermostat and barostat choices, and alchemical
soft-core settings. Tools like
[physical_validation](https://github.com/shirtsgroup/physical_validation)
check simulation *outputs*; CactusLint checks the *inputs*.

> **Status:** early development, not usable yet. See the [roadmap](ROADMAP.md).

## Planned scope

- **Engines:** GROMACS (`.mdp`), AMBER (`mdin`), NAMD (`.conf`), with ORCA MM inputs planned for later
- **Checks:**
  - Cutoffs and long-range electrostatics consistent with the force field
  - Dispersion correction / LJ treatment
  - Constraints versus timestep (e.g. 2 fs without H-bond constraints)
  - Thermostat and barostat choices (e.g. Berendsen in production)
  - Alchemical / free-energy soft-core settings
- **Built for CI:** non-zero exit code on errors, machine-readable output

## Planned usage

```bash
cactuslint check md.mdp --forcefield charmm36m
```

## License

CactusLint is free software, licensed under the
[GNU General Public License v3.0 or later](LICENSE).
