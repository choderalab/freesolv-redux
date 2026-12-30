"""Compile curation/molecules/*.yaml and sources.csv into one file, curation/experimental_evidence.json.

The YAML records are the source of truth; never edit the JSON by hand. Run validate.py first.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
from freesolv_io import CURATION, read_database  # noqa: E402

ABOUT = {
    "description": "Experimental evidence behind each FreeSolv hydration free energy, with the decision and reason for every measurement.",
    "quantity": "Gas-to-water transfer free energy of the neutral compound, kcal/mol, 298.15 K, 1 M ideal gas to 1 M ideal dilute solution.",
    "baseline": "FreeSolv v0.52",
    "status_note": "Values follow from the rules in CURATION.md. Records with status 'draft' have not been written to the database files.",
    "determination_fields": {
        "source": "key into 'sources'", "via": "compilation the number was taken from, if the paper itself was not read",
        "reported": "value as printed", "inputs": "conversion inputs", "dg": "converted value", "sigma": "standard uncertainty",
        "used": "whether it enters the combined value", "reason": "why it was used or not",
        "exclusion": "category of the reason when not used", "verification": "what the number was checked against, by whom and when",
    },
}


def main() -> None:
    loader = getattr(yaml, "CSafeLoader", yaml.SafeLoader)
    _, db = read_database()
    records = {m: yaml.load((CURATION / "molecules" / f"{m}.yaml").read_text(), Loader=loader) for m in db}
    with open(CURATION / "sources.csv", newline="") as f:
        sources = {s.pop("key"): s for s in csv.DictReader(f)}
    dets = [d for r in records.values() for d in r["determinations"]]
    gaps = [r["mobley_id"] for r in records.values() if not (r["rationale"] or "").strip() or any(not (d["reason"] or "").strip() for d in r["determinations"])]
    if gaps:
        raise SystemExit(f"records without a reason or rationale: {gaps}")
    out = CURATION / "experimental_evidence.json"
    out.write_text(json.dumps(dict(about=ABOUT, molecules=records, sources=sources), indent=1, ensure_ascii=False, default=str) + "\n")
    print(f"{len(records)} molecules, {len(dets)} measurements ({sum(d['used'] for d in dets)} used), {len(sources)} sources")


if __name__ == "__main__":
    main()
