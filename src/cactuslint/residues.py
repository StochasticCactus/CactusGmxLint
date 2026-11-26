# SPDX-License-Identifier: GPL-3.0-or-later
"""Residue classification (protein / nucleic / water / ion / lipid / other).

A compact version of GROMACS' residuetypes.dat, plus lipid names for
detecting membrane systems.
"""

from __future__ import annotations

import functools
from pathlib import Path

PROTEIN = set(
    """
ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL
HID HIE HIP HSD HSE HSP HISD HISE HISH HIS1 HISA HISB HISP ASH ASPH ASPP GLH GLUH GLUP
LYN LYSH LSN CYX CYM CYS2 CYSH CYN CYSD ACE NME NAC NH2 CT3 NHE NMA ORN DAB
NALA NARG NASN NASP NCYS NGLN NGLU NGLY NHIS NILE NLEU NLYS NMET NPHE NPRO NSER NTHR NTRP NTYR NVAL
CALA CARG CASN CASP CCYS CGLN CGLU CGLY CHIS CILE CLEU CLYS CMET CPHE CPRO CSER CTHR CTRP CTYR CVAL
MSE SEP TPO PTR HYP AIB ABU NLE
""".split()
)

DNA = set("DA DC DG DT DA5 DC5 DG5 DT5 DA3 DC3 DG3 DT3 DAN DCN DGN DTN ADE CYT GUA THY".split())
RNA = set("A C G U RA RC RG RU RA5 RC5 RG5 RU5 RA3 RC3 RG3 RU3 RAN RCN RGN RUN URA".split())

WATER = set(
    "SOL WAT HOH H2O TIP3 TIP3P TIP4 TIP4P TIP5 TIP5P SPC SPCE OPC OPC3 T3P T4P T5P T4E SWM4 SWM6 TIP4P2005 TP3".split()
)

ION = set(
    """
NA CL K MG CA ZN NA+ CL- K+ MG2+ CA2+ ZN2+ SOD CLA POT CAL LIT LI CS CES RB F BR I IOD
MN FE FE2 FE3 CU CU1 CU2 CD BA SR NI CO HG AL ION TMA NIO CIO
""".split()
)

LIPID = set(
    """
POPC POPE POPG POPS POPA POPI DPPC DPPE DPPG DPPS DMPC DMPE DMPG DMPS DOPC DOPE DOPG DOPS DOPA
DLPC DLPE DLPG DSPC DSPE DSPG DLiPC DLIPC DYPC DYPE DAPC DBPC DEPC DGPC DNPC DTPC DXPC
PLPC PLPE PSPC SOPC SDPC SAPC SAPE SAPI SDPE PDPC PAPC PAPE PIPC PUPC PUPE PGPC
CHL1 CHOL CHL ERG LANO SITO STIG CAMP
PSM SSM DPSM NSM LSM CER CER1 CERA DPCE DXCE GM1 GM3
PIP2 POP2 PIP PI PI2 PIP3 POPI2 SAPI24 SAPI25 SAP6
CDL CDL1 CDL2 TOCL TOCL1 TOCL2 PVCL2
LPC LPPC LYPC OPPC PMPC DDPC
PA PC PE PS PGR PGS OL ST MY LA AR DHA PH- SPM
DIPC DFPC DPGG DGDG MGDG SQDG
""".split()
)
# Lipid21 splits a lipid into head and tail residues (PC + PA + OL ...).  Short
# names like PA/PC/OL are only treated as lipids when they appear together.
LIPID21_PARTS = {"PA", "PC", "PE", "PS", "PGR", "PGS", "OL", "ST", "MY", "LA", "AR", "DHA", "PH-", "SPM"}


def classify(resname: str) -> str:
    r = resname.strip().upper()
    if r in PROTEIN:
        return "protein"
    if r in WATER:
        return "water"
    if r in ION:
        return "ion"
    if r in DNA:
        return "dna"
    if r in RNA:
        return "rna"
    return "other"


def lipid_names(names: set[str]) -> set[str]:
    """Which of these molecule/residue names are lipids."""
    upper = {n.upper() for n in names}
    found = {n for n in upper if n in LIPID and n not in LIPID21_PARTS}
    parts = upper & LIPID21_PARTS
    if len(parts) >= 2 and ({"PA", "OL", "ST", "MY", "LA"} & parts) and ({"PC", "PE", "PS", "PGR"} & parts):
        found |= parts
    return found


def is_hydrogen(atom_name: str, mass: float | None) -> bool:
    name = atom_name.lstrip("0123456789").upper()
    if not name.startswith("H"):
        return False
    if mass is None:
        return True
    # Exclude heavy atoms whose names start with H (e.g. Hg) by mass.
    return mass < 5.0


@functools.lru_cache(maxsize=1)
def installed_residuetypes() -> dict[str, str] | None:
    """residuetypes.dat as grompp reads it (current folder first, then GMXLIB and the GROMACS share folder).

    Returns upper-case residue name -> type ('Protein', 'DNA', 'RNA', 'Water', 'Ion', ...), or None if
    no GROMACS installation is found.
    """
    from cactuslint import gromacs

    for folder in [str(Path.cwd()), *gromacs.top_dirs()]:
        path = Path(folder) / "residuetypes.dat"
        try:
            text = path.read_text(encoding="utf-8", errors="replace")
        except OSError:
            continue
        table: dict[str, str] = {}
        for line in text.splitlines():
            cols = line.split()
            if len(cols) >= 2 and not cols[0].startswith(("#", ";")):
                table.setdefault(cols[0].upper(), cols[1])
        if table:
            return table
    return None
