"""Validate every audit record. Exit 1 with a list of problems if any check fails.

Checks: JSON Schema; file name = mobley_id; the FreeSolv block matches the v0.52 baseline;
every source key is in sources.csv; each determination with `inputs` reproduces its recorded dg and sigma within
0.01 kcal/mol; every used determination is verified (unless --allow-unverified); the consensus block equals what
consensus.py computes; the explanation is current, and every proposed change says why FreeSolv is wrong; the decision equals the rule-based suggestion unless `decision_override` gives a reason.

Usage: python -I curation/tools/validate.py [--allow-unverified] [record.yaml ...]
"""
from __future__ import annotations

import re
import csv
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

import jsonschema
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
from consensus import consensus, low_trust_conflicts, suggest_decision  # noqa: E402
from convert import dg_from_inputs  # noqa: E402
from explain import STYLED, PROPOSED, explain, restyle, unresolved  # noqa: E402
from freesolv_io import REPO, read_database  # noqa: E402
from readings import TEXT, check_log, scripted, worst  # noqa: E402

AUDIT = REPO / "curation"
TOL = 0.01


def load_sources() -> dict[str, dict]:
    with open(AUDIT / "sources.csv", newline="") as f:
        return {r["key"]: r for r in csv.DictReader(f)}


def check(path: Path, schema, db, sources, allow_unverified: bool) -> list[str]:
    errs: list[str] = []
    rec = yaml.load(path.read_text(), Loader=getattr(yaml, "CSafeLoader", yaml.SafeLoader))
    try:
        jsonschema.validate(rec, schema)
    except jsonschema.ValidationError as e:
        return [f"schema: {e.message} at {list(e.absolute_path)}"]
    mid = rec["mobley_id"]
    if path.stem != mid:
        errs.append(f"file name {path.name} != {mid}")
    e = db.get(mid)
    if e is None:
        return errs + ["not in the baseline"]
    fs = rec["freesolv"]
    if abs(fs["expt"] - float(e["expt"])) > 1e-9 or abs(fs["d_expt"] - float(e["d_expt"])) > 1e-9:
        errs.append("freesolv expt/d_expt do not match the baseline")
    if fs["expt_reference"] != e["expt_reference"]:
        errs.append("freesolv expt_reference does not match the baseline")
    ids = [d["id"] for d in rec["determinations"]]
    if len(ids) != len(set(ids)):
        errs.append("duplicate determination ids")
    for d in rec["determinations"]:
        tag = f"{d['id']}"
        for key in (d["source"], d.get("via")):
            if key and key not in sources:
                errs.append(f"{tag}: source {key!r} not in sources.csv")
        if d.get("inputs"):
            try:
                v, s = dg_from_inputs(d["inputs"], d["tier"] if d["tier"] in "ABCD" else "D")
            except Exception as ex:  # noqa: BLE001
                errs.append(f"{tag}: inputs fail: {ex}")
                continue
            if abs(v - d["dg"]) > TOL:
                errs.append(f"{tag}: dg {d['dg']} but inputs give {v:.3f}")
            if abs(s - d["sigma"]) > TOL:
                errs.append(f"{tag}: sigma {d['sigma']} but inputs give {s:.3f}")
        elif d["tier"] in ("A", "B", "C") and d["method"] != "dg_solution":
            errs.append(f"{tag}: tier {d['tier']} needs inputs")
        kind = (d.get("inputs") or {}).get("kind")
        want = {"direct_partition": "gamma_inf" if kind == "gamma_inf" else "henry", "vp_solubility": "vp_solubility", "dg_solution": "dg"}.get(d["method"])
        listed = d["method"] == "vp_solubility" and (d.get("via") or "solubilit" in d["location"] + d["reason"] + str(d["reported"]).lower())  # source gives only the resulting constant
        if kind and want and kind != want and not listed and not (kind == "gamma_inf" and d["method"] == "vp_solubility"):
            errs.append(f"{tag}: method {d['method']} but inputs.kind {kind} (enter the measurement itself)")
        st = (sources.get(d["source"]) or {}).get("tier", "")
        if st and d["method"] == "direct_partition" and d["tier"] != st:
            errs.append(f"{tag}: source {d['source']} is tier {st} in sources.csv but tier {d['tier']} here")
        if d.get("exclusion") == "duplicate" and not d.get("duplicate_of"):
            errs.append(f"{tag}: exclusion duplicate needs duplicate_of (use superseded for an untraced compilation)")
        if not d["used"] and not d.get("exclusion"):
            errs.append(f"{tag}: unused determination needs an exclusion category")
        if d["used"] and d.get("exclusion"):
            errs.append(f"{tag}: used determination cannot have an exclusion category")
        v = d["verification"]
        if v["status"] == "verified" and not v.get("level"):
            errs.append(f"{tag}: verified needs verification.level (primary | transcription | abstract | compilation)")
        if d["tier"] == "E" and d["used"]:
            errs.append(f"{tag}: estimates (tier E) are never used")
        if v.get("level") == "primary" and sources.get(d["source"], {}).get("full_text_read") != "y":
            errs.append(f"{tag}: says the paper {d['source']} was read, but sources.csv says it was not")
        if d["used"] and d["verification"]["status"] != "verified" and not allow_unverified:
            errs.append(f"{tag}: used but {d['verification']['status']}")
        who = worst(d, mid)
        if who and not scripted(d) and v.get("by") != TEXT[who]:
            errs.append(f"{tag}: verification.by must say who read the numbers: {TEXT[who]!r}")
        if who == "missing" and rec["explanation"]["evidence_class"] == "supported":
            errs.append(f"{tag}: a molecule in redux uses a number that no separate second agent has read")
        if d["used"] and d.get("duplicate_of"):
            errs.append(f"{tag}: a duplicate of {d['duplicate_of']} cannot be used")
    errs.extend(f"{d['id']}: low trust and in conflict with better measurements; set used: false, exclusion: low_trust" for d in low_trust_conflicts(rec["determinations"]))
    cons = consensus(rec["determinations"], rec.get("systematic"))
    rc = rec["consensus"]
    if (cons is None) != (rc is None):
        errs.append("consensus block present/absent mismatch")
    elif cons is not None:
        if abs(cons["value"] - rc["value"]) > TOL or abs(cons["sigma"] - rc["sigma"]) > TOL:
            errs.append(f"consensus {rc['value']}±{rc['sigma']} but rules give {cons['value']:.3f}±{cons['sigma']:.3f}")
        if sorted(rc.get("floors_applied") or []) != sorted(cons["floors_applied"]):
            errs.append(f"consensus floors_applied {rc.get('floors_applied')} but rules give {cons['floors_applied']}")
    for word in re.findall(r"\b(?:revised_\w+|pending_primary|insufficient_data)\b", rec.get("rationale") or ""):
        if word != rec["decision"]:  # stale text left over from an earlier rule or value
            errs.append(f"rationale names the decision {word} but the record says {rec['decision']}")
    if cons is not None:  # numbers in the rationale that look like the consensus must match it (stale text)
        for m in re.finditer(r"(-?\d+\.\d+)\s*(?:±|\+/-)\s*(\d+\.\d+)", rec["rationale"]):
            v, s_ = float(m.group(1)), float(m.group(2))
            if abs(v - cons["value"]) < 0.3 and (abs(v - cons["value"]) > 0.015 or abs(s_ - cons["sigma"]) > 0.015):
                if not any(abs(v - float(d["dg"])) < 0.015 for d in rec["determinations"]):
                    errs.append(f"rationale quotes {m.group(0)} but the consensus is {cons['value']:.2f} ± {cons['sigma']:.2f}")
    sugg = suggest_decision(fs["expt"], fs["d_expt"], cons, rec["determinations"])
    if rec["decision"] != sugg and not rec.get("decision_override"):
        errs.append(f"decision {rec['decision']} != rule-based {sugg}; add decision_override with the reason")
    styled = restyle(rec)
    refs = styled.pop("_refs")
    if rec["explanation"] != explain(styled, refs) or any(styled.get(k) != rec.get(k) for k in STYLED):
        errs.append("explanation is out of date; run explain.py")
    errs.extend(f"{x}: name the paper as author and year, with an entry in sources.csv" for x in unresolved(rec))
    if rec["decision"] in PROPOSED and not rec["explanation"].get("cause"):
        errs.append("a proposed change needs an entry in extractions/freesolv_diagnosis.csv saying why and how FreeSolv went wrong")
    trail = rec["explanation"]["genealogy"]
    for i in range(len(trail)):  # every step must lead to FreeSolv, never back to itself
        seen, todo = set(), [x["step"] for x in trail[i].get("feeds", [])]
        while todo:
            k = todo.pop()
            if k not in seen and k < len(trail):
                seen.add(k)
                todo += [x["step"] for x in trail[k].get("feeds", [])]
        if i in seen:
            errs.append(f"trail step {i} ({trail[i]['work']}) feeds itself in a circle")
        if i and 0 not in seen:
            errs.append(f"trail step {i} ({trail[i]['work']}) does not lead to FreeSolv")
    for i, g in enumerate(trail):
        if i and not g.get("feeds"):
            errs.append(f"trail step {i} ({g['work']}) does not say which later work took something from it")
        for x in g.get("feeds", []):
            if x["step"] >= len(trail):
                errs.append(f"trail step {i} feeds step {x['step']}, which does not exist")
            elif g["quantity"] != "hydration free energy" and trail[x["step"]]["kind"] in ("freesolv", "reuse") and any(t["kind"] != "inputs" for t in trail[1:]):  # FreeSolv combined published data itself only where the trail holds nothing else
                errs.append(f"trail step {i}: a {g['quantity']} cannot feed {trail[x['step']]['work']}, which calculated nothing")
    from completeness import ESTIMATED, PART, evidence_class, paper_rules
    for d in rec["determinations"]:
        if {k: d[k] for k in ("rating", "adsorption_sigma") if k in d} != paper_rules(d, rec["mobley_id"]):
            errs.append(f"{d['id']}: rating or adsorption_sigma does not follow from part_ratings.csv and bubble_stripping*.csv")
    for m, k in PART:
        if m == rec["mobley_id"] and k not in {d["source"] for d in rec["determinations"]}:
            errs.append(f"part_ratings.csv names {k}, which the record does not have")
    for m, k in ESTIMATED:
        if m == rec["mobley_id"] and k not in {d["source"] for d in rec["determinations"]}:
            errs.append(f"estimated_inputs.csv names {k}, which the record does not have")
    if (rec.get("explanation") or {}).get("evidence_class") != evidence_class(rec):
        errs.append("explanation.evidence_class does not follow the rule in completeness.py; run explain.py")
    if rec["status"] == "complete":
        for r in rec.get("resolution_log") or []:
            if not r["resolution"].strip():
                errs.append(f"open finding in a complete record: {r['finding'][:60]}")
        for d in rec["determinations"]:
            if d["verification"]["status"] == "disputed" and d["used"]:
                errs.append(f"{d['id']}: disputed but used in a complete record")
    return errs


def main(argv: list[str]) -> int:
    allow = "--allow-unverified" in argv
    paths = [Path(a) for a in argv if not a.startswith("--")] or sorted((AUDIT / "molecules").glob("*.yaml"))
    schema = json.loads((AUDIT / "schema/molecule.schema.json").read_text())
    _, db = read_database()
    sources = load_sources()
    bad = 0
    with ProcessPoolExecutor(max_workers=4) as pool:  # each record is checked on its own
        results = list(pool.map(partial(check, schema=schema, db=db, sources=sources, allow_unverified=allow), paths, chunksize=40))
    for p, errs in zip(paths, results):
        for e in errs:
            print(f"{p.name}: {e}")
        bad += bool(errs)
    for key, s in sources.items():
        if s["doi"] and s["crossref_verified"] not in ("y", "n"):
            print(f"sources.csv {key}: crossref_verified must be y or n")
            bad += 1
    for e in check_log():
        print(e)
        bad += 1
    print(f"{len(paths)} records checked, {bad} with problems")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
