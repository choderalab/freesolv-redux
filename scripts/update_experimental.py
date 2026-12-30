#!/usr/bin/env python
"""Write the re-curated experimental values into FreeSolv's data files.

    python scripts/update_experimental.py           # preview: changes nothing
    python scripts/update_experimental.py --apply   # update the files and log every change

Values come only from the records in curation/molecules. A record is used when it is settled, every paper behind a new value
was read, and every number used was read twice. Calculated values, structures, compound IDs and field names never change.
expt_h and expt_s are left alone: they come from their own source, and expt_s uses a 1 atm gas standard state.
A molecule whose value rests on no identifiable measurement moves to withdrawn.txt and withdrawn.json (rule in completeness.py).
Each run starts from the v0.52 values in curation/baseline, so running it again gives the same result.
"""
import argparse
import collections
import copy
import csv
import datetime
import json
import pickle
import sys
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parents[1]
CUR = REPO / "curation"
sys.path.insert(0, str(CUR / "tools"))
from completeness import VALUE, origin_class, waiting_for  # noqa: E402
from freesolv_io import BASELINE_JSON, BASELINE_TXT, FIELDS  # noqa: E402

LOG, REPORT = CUR / "REVISIONS.jsonl", CUR / "REVISIONS.md"
PLACEHOLDER = "Experimental uncertainty not presently available"
LOW = "Low confidence: the source of the experimental value is known but could not be obtained, see curation/molecules."
CHANGED = ("expt", "d_expt", "expt_reference", "notes")


def plain(text):
    return str(text).replace(";", ",").replace("\n", " ").strip()


def revised(entry, rec, src):
    """The new expt, d_expt, expt_reference and notes for one molecule."""
    used = list(dict.fromkeys(d["source"] for d in rec["determinations"] if d["used"]))
    refs = [src[k]["doi"] or plain(src[k]["citation"]) for k in used]
    new = {k: entry[k] for k in CHANGED}
    if rec["decision"] == "confirmed":
        return new, refs
    new["d_expt"] = round(rec["consensus"]["sigma"], 2)
    notes = [n for n in entry["notes"] if not n.startswith(PLACEHOLDER)]
    if rec["decision"] in VALUE:
        new["expt"] = round(rec["consensus"]["value"], 2)
        new["expt_reference"] = ", ".join(refs)
        notes.append(f"Experimental value and uncertainty revised from {entry['expt']:.2f} +/- {entry['d_expt']:.2f} kcal/mol, see curation/REVISIONS.md.")
    else:
        notes.append(f"Experimental uncertainty revised from {entry['d_expt']:.2f} kcal/mol using {', '.join(refs)}, see curation/REVISIONS.md.")
    new["notes"] = notes
    return new, refs


def text_line(line, new):
    """The same database.txt line with only the experimental fields replaced."""
    parts = line.split(";")
    for k, v in (("expt", f"{new['expt']:.2f}"), ("d_expt", f"{new['d_expt']:.2f}"), ("expt_reference", new["expt_reference"])):
        parts[FIELDS.index(k)] = " " + v
    parts[FIELDS.index("notes")] = " " + "".join(plain(n) + "  " for n in new["notes"])
    assert len(parts) == len(FIELDS), line
    return ";".join(parts)


def main():
    a = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    a.add_argument("--apply", action="store_true")
    apply = a.parse_args().apply
    base = json.loads(BASELINE_JSON.read_text())
    with open(CUR / "sources.csv", newline="") as f:
        src = {r["key"]: r for r in csv.DictReader(f)}
    changes, withdrawn, count = {}, {}, collections.Counter()
    for mid in base:
        rec = yaml.load((CUR / f"molecules/{mid}.yaml").read_text(), Loader=getattr(yaml, "CSafeLoader", yaml.SafeLoader))
        kind = origin_class(rec)
        if kind == "no_measurement":
            withdrawn[mid] = rec
            count["withdrawn: no measurement identified"] += 1
            continue
        if kind == "not_obtainable":
            new = {k: base[mid][k] for k in CHANGED}
            new["notes"] = new["notes"] + [LOW]
            changes[mid] = (new, [], rec)
            count["value kept, source not obtainable"] += 1
            continue
        why = waiting_for(rec)
        if why:
            count["waiting: " + why] += 1
            continue
        new, refs = revised(base[mid], rec, src)
        if any(new[k] != base[mid][k] for k in CHANGED):
            changes[mid] = (new, refs, rec)
        count["value and uncertainty" if new["expt"] != base[mid]["expt"] else "uncertainty only" if mid in changes else "unchanged"] += 1
    for k, n in sorted(count.items()):
        print(f"{n:4d}  {k}")
    if not apply:
        print("Preview only. Nothing was written; use --apply to update the files.")
        return

    db = json.loads(BASELINE_JSON.read_text())
    pickles = {}
    for path, protocol in ((REPO / "database.pickle", 3), (REPO / "primary-data/primary-data.pickle", 0)):
        with open(path, "rb") as f:
            pickles[path] = (pickle.load(f, encoding="latin1"), protocol)
    for data in [db] + [d for d, _ in pickles.values()]:
        for mid in base:
            data.setdefault(mid, copy.deepcopy(base[mid]))  # one that was withdrawn earlier
        for mid, e in data.items():
            e.update({k: base[mid][k] for k in CHANGED})
            if mid in changes:
                e.update(changes[mid][0])
    reason = {m: " ".join(p["text"] for p in r["explanation"]["shortcomings"]) for m, r in withdrawn.items()}
    out = {m: dict(db[m], withdrawn_reason=reason[m]) for m in withdrawn}
    (REPO / "withdrawn.json").write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n")
    for data in [db] + [d for p, (d, _) in pickles.items() if p.name == "database.pickle"]:  # primary-data.pickle keeps every compound
        for mid in withdrawn:
            del data[mid]
    (REPO / "database.json").write_text(json.dumps(db))
    for path, (data, protocol) in pickles.items():
        with open(path, "wb") as f:
            pickle.dump(data, f, protocol=protocol)
    lines, gone = [], []
    for line in BASELINE_TXT.read_text().splitlines():
        mid = line.split(";")[0].strip()
        if mid in withdrawn:
            gone.append(text_line(line, {k: base[mid][k] for k in CHANGED} | {"notes": base[mid]["notes"] + [reason[mid]]}))
        else:
            lines.append(text_line(line, changes[mid][0]) if mid in changes else line)
    head = ["# Compounds taken out of database.txt because no measurement could be identified behind the experimental value.",
            "# Same fields as database.txt. The experimental values below are the v0.52 ones and should not be used as measurements; the reason is in the notes."]
    (REPO / "withdrawn.txt").write_text("\n".join(head + gone) + "\n")
    (REPO / "database.txt").write_text("\n".join(lines) + "\n")

    # log: one entry each time what is written for a molecule changes
    log = [json.loads(x) for x in LOG.read_text().splitlines()] if LOG.exists() else []
    last = {e["mobley_id"]: e for e in log}
    now = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    state = lambda e: {k: e[k] for k in ("expt", "d_expt", "expt_reference")}  # noqa: E731
    for mid in base:
        old = last[mid]["new"] if mid in last else state(base[mid])
        new = dict.fromkeys(("expt", "d_expt", "expt_reference")) if mid in withdrawn else state(changes[mid][0]) if mid in changes else state(base[mid])
        if new != old:
            rec = withdrawn.get(mid) or (changes[mid][2] if mid in changes else None)
            log.append(dict(time_utc=now, mobley_id=mid, iupac=base[mid]["iupac"], old=old, new=new,
                            decision="withdrawn" if mid in withdrawn else rec["decision"] if rec else "restored", rationale=reason[mid] if mid in withdrawn else rec["rationale"] if rec else "The record is no longer settled, so the v0.52 value was restored.",
                            citations=[src[k]["citation"] for k in dict.fromkeys(d["source"] for d in rec["determinations"] if d["used"])] if rec else []))
    LOG.write_text("".join(json.dumps(e, ensure_ascii=False) + "\n" for e in log))
    out = ["# Revisions to the experimental values", "", "Generated by `scripts/update_experimental.py` from `REVISIONS.jsonl`. Values in kcal/mol, times in UTC.", "",
           "| Time | Compound | ID | Old | New | Rationale |", "|---|---|---|---|---|---|"]
    val = lambda x: "withdrawn" if x["expt"] is None else f"{x['expt']:.2f} ± {x['d_expt']:.2f}"  # noqa: E731
    for e in reversed(log):
        o, n = e["old"], e["new"]
        text = e["rationale"].replace("|", "/").replace("\n", " ")
        out.append(f"| {e['time_utc']} | {e['iupac']} | {e['mobley_id']} | {val(o)} | {val(n)} | {text} Sources: {' / '.join(e['citations']) or 'none'} |")
    REPORT.write_text("\n".join(out) + "\n")
    print(f"Files updated. {len(changes)} molecules differ from v0.52, {len(withdrawn)} withdrawn.")


if __name__ == "__main__":
    main()
