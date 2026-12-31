"""Read and write FreeSolv's semicolon-delimited database.txt without changing its formatting."""
from __future__ import annotations

import csv
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
FIELDS = ["id", "smiles", "iupac", "expt", "d_expt", "calc", "d_calc", "expt_reference", "calc_reference", "notes"]


CURATION = REPO / "curation"
BASELINE_TXT = CURATION / "baseline/database_v0.52.txt"  # the values the audit starts from; never edited
BASELINE_JSON = CURATION / "baseline/database_v0.52.json"
NAMES_CSV = CURATION / "extractions/name_corrections.csv"  # names that disagreed with the SMILES, which is authoritative
PLACEHOLDER_SIGMA = 0.60  # FreeSolv's default when it had no experimental uncertainty


def corrected_names() -> dict[str, dict]:
    """{mobley_id: row of name_corrections.csv}. The SMILES says which compound an entry is; the name has to follow it."""
    with open(NAMES_CSV, newline="") as f:
        return {r["mobley_id"]: r for r in csv.DictReader(f)}


def sigma_stated(d_expt: float) -> bool:
    """False if FreeSolv's uncertainty is the 0.60 kcal/mol placeholder, which carries no information."""
    return abs(float(d_expt) - PLACEHOLDER_SIGMA) > 1e-6


def read_database(path: Path = BASELINE_TXT) -> tuple[list[str], dict[str, dict]]:
    """Return (header lines, {mobley_id: entry}). Entry values are stripped strings; `_raw` keeps the original line."""
    header, entries = [], {}
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            header.append(line)
            continue
        if not line.strip():
            continue
        parts = line.split(";")
        assert len(parts) == len(FIELDS), (len(parts), line)
        e = {k: v.strip() for k, v in zip(FIELDS, parts)}
        e["_raw"] = line
        entries[e["id"]] = e
    return header, entries


def canonical(smiles: str, stereo: bool = True) -> str:
    from rdkit import Chem

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"RDKit cannot parse {smiles!r}")
    return Chem.MolToSmiles(mol, isomericSmiles=stereo)
