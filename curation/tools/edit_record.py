"""Small helpers for scripted, reviewable record edits: load, modify, recompute dg/sigma, consensus and suggested
decision, and save in the house YAML style. Used for scripted, reviewable fixes."""
from __future__ import annotations

import sys
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
from completeness import apply_paper_rules  # noqa: E402
from consensus import consensus, suggest_decision  # noqa: E402
from convert import dg_from_inputs  # noqa: E402
from freesolv_io import REPO  # noqa: E402


class Dumper(yaml.SafeDumper):
    pass


def _str(dumper, s):
    return dumper.represent_scalar("tag:yaml.org,2002:str", s, style="|" if "\n" in s else None)


Dumper.add_representer(str, _str)


def load(mid: str) -> dict:
    return yaml.safe_load((REPO / "curation/molecules" / f"{mid}.yaml").read_text())


def det(rec: dict, did: str) -> dict:
    return next(d for d in rec["determinations"] if d["id"] == did)


def refresh(rec: dict) -> str:
    """Recompute every determination's dg/sigma from inputs, then consensus; return the rule-based decision."""
    apply_paper_rules(rec["determinations"], rec["mobley_id"])
    for d in rec["determinations"]:
        if d.get("inputs"):
            v, s = dg_from_inputs(d["inputs"], d["tier"] if d["tier"] in "ABCD" else "D")
            d["dg"], d["sigma"] = round(v, 3), max(round(s, 3), 0.001)  # sigma must stay positive
    c = consensus(rec["determinations"], rec.get("systematic"))
    decision = suggest_decision(rec["freesolv"]["expt"], rec["freesolv"]["d_expt"], c, rec["determinations"])
    if c:
        c = {k: (round(v, 3) if isinstance(v, float) else v) for k, v in c.items()}
    rec["consensus"] = c
    return decision


def save(rec: dict) -> None:
    p = REPO / "curation/molecules" / f"{rec['mobley_id']}.yaml"
    p.write_text(yaml.dump(rec, Dumper=Dumper, sort_keys=False, allow_unicode=True, width=110))
