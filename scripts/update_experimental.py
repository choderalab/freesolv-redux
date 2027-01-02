#!/usr/bin/env python
"""Write the re-curated experimental values into FreeSolv's data files.

    python scripts/update_experimental.py           # preview: changes nothing
    python scripts/update_experimental.py --apply   # update the files and log every change

Two sets of files are written:
  database.*         FreeSolv redux: only the molecules for which we tracked down and reviewed a publication with a primary measurement that supports the value
  database_unsafe.*  every molecule. Those in redux have the same values there; all others keep their v0.52 values and are marked
Values come only from the records in curation/molecules; evidence_class in completeness.py decides who is in redux. Calculated values, structures, compound IDs and field names never change.
A name that disagrees with its SMILES is corrected (curation/extractions/name_corrections.csv), here and in groups.txt and iupac_to_cid.*.
expt_h and expt_s are left alone: they come from their own source, and expt_s uses a 1 atm gas standard state.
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
from completeness import CLASSES, VALUE, evidence_class  # noqa: E402
from freesolv_io import BASELINE_JSON, BASELINE_TXT, FIELDS, corrected_names  # noqa: E402

LOG, REPORT = CUR / "REVISIONS.jsonl", CUR / "REVISIONS.md"
PLACEHOLDER = "Experimental uncertainty not presently available"
UNSAFE = "UNVERIFIED experimental value, not in FreeSolv redux ({}): {} See curation/molecules/{}.yaml."
UNSAFE_LABEL = {
    "weak_evidence": "Unsafe only: we tracked down and reviewed a publication with a primary measurement, but it is too weak or conflicting to settle the value",
    "compiled_only": "Unsafe only: numbers are known only from compilations, and the original measurement has not been read",
    "source_not_obtained": "Unsafe only: the source is known, but we could not obtain it, for example because of a paywall",
    "no_usable_number": "Unsafe only: no usable measurement found yet",
    "no_measurement": "Unsafe only: the sources were read to the end, and none reports a measurement",
}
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


def rename(names, base):
    """Correct the names in groups.txt and iupac_to_cid.*. The lookup keeps the old names too, so existing code still finds the compound."""
    page = (REPO / "groups.txt").read_text()
    lookup = json.loads((REPO / "iupac_to_cid.json").read_text())
    for mid, r in names.items():
        assert r["name_v0.52"] == base[mid]["iupac"], mid
        page = page.replace(f"{mid}; \t {r['name_v0.52']} \t;", f"{mid}; \t {r['name']} \t;")
        assert f"{mid}; \t {r['name']} \t;" in page, mid
        lookup[r["name"]] = mid
    (REPO / "groups.txt").write_text(page)
    (REPO / "iupac_to_cid.json").write_text(json.dumps(lookup))
    with open(REPO / "iupac_to_cid.pickle", "wb") as f:
        pickle.dump(lookup, f, protocol=3)


def main():
    a = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    a.add_argument("--apply", action="store_true")
    apply = a.parse_args().apply
    base = json.loads(BASELINE_JSON.read_text())
    with open(CUR / "sources.csv", newline="") as f:
        src = {r["key"]: r for r in csv.DictReader(f)}
    changes, left_out, count = {}, {}, collections.Counter()
    for mid in base:
        rec = yaml.load((CUR / f"molecules/{mid}.yaml").read_text(), Loader=getattr(yaml, "CSafeLoader", yaml.SafeLoader))
        kind = evidence_class(rec)
        if kind != "supported":
            left_out[mid] = (kind, rec)
            count["unsafe only: " + kind] += 1
            continue
        new, refs = revised(base[mid], rec, src)
        if any(new[k] != base[mid][k] for k in CHANGED):
            changes[mid] = (new, refs, rec)
        count["redux: " + ("new value and uncertainty" if new["expt"] != base[mid]["expt"] else "new uncertainty" if mid in changes else "unchanged")] += 1
    why = {m: UNSAFE.format(k, CLASSES[k], m) for m, (k, _) in left_out.items()}
    for k, n in sorted(count.items()):
        print(f"{n:4d}  {k}")
    if not apply:
        print("Preview only. Nothing was written; use --apply to update the files.")
        return

    db = json.loads(BASELINE_JSON.read_text())
    with open(REPO / "database_unsafe.pickle" if (REPO / "database_unsafe.pickle").exists() else REPO / "database.pickle", "rb") as f:
        full = pickle.load(f, encoding="latin1")
    with open(REPO / "primary-data/primary-data.pickle", "rb") as f:
        primary = pickle.load(f, encoding="latin1")
    for data in (db, full, primary):  # start every molecule from v0.52, then apply the settled records
        for mid in base:
            data.setdefault(mid, copy.deepcopy(base[mid]))
        for mid, e in data.items():
            e.update({k: base[mid][k] for k in CHANGED})
            if mid in changes:
                e.update(changes[mid][0])
    names = corrected_names()
    said = {m: f"Name corrected from {r['name_v0.52']} to agree with the SMILES." for m, r in names.items()}
    for data in (db, full, primary):
        for mid, r in names.items():
            data[mid]["iupac"] = r["name"]
            data[mid]["notes"] = list(data[mid]["notes"]) + [said[mid]]
    rename(names, base)
    for data in (db, full):
        for mid, e in data.items():
            e["evidence_class"] = left_out[mid][0] if mid in left_out else "supported"
            if mid in left_out:
                e["notes"] = [why[mid]] + list(e["notes"])
    assert set(db) == set(full) == set(base)
    for name, keep in (("database", lambda m: m not in left_out), ("database_unsafe", lambda m: True)):
        (REPO / f"{name}.json").write_text(json.dumps({m: e for m, e in db.items() if keep(m)}))
        with open(REPO / f"{name}.pickle", "wb") as f:
            pickle.dump({m: e for m, e in full.items() if keep(m)}, f, protocol=3)
    with open(REPO / "primary-data/primary-data.pickle", "wb") as f:
        pickle.dump(primary, f, protocol=0)

    head, safe, every = [], [], []
    for line in BASELINE_TXT.read_text().splitlines():
        mid = line.split(";")[0].strip()
        if mid not in base:
            head.append(line)
        elif mid in left_out:
            every.append(text_line(line, {k: base[mid][k] for k in CHANGED} | {"notes": [why[mid]] + base[mid]["notes"]}))
        else:
            every.append(text_line(line, changes[mid][0]) if mid in changes else line)
            safe.append(every[-1])
        if mid in names:
            parts = every[-1].split(";")
            parts[FIELDS.index("iupac")] = " " + names[mid]["name"]
            parts[-1] = parts[-1].rstrip() + "  " + plain(said[mid]) + "  "
            assert len(parts) == len(FIELDS)
            if mid not in left_out:
                safe[-1] = ";".join(parts)
            every[-1] = ";".join(parts)
    assert len(every) == len(base) and len(safe) == len(base) - len(left_out)
    top = [f"#FreeSolv redux, a re-curation of v0.52 in progress: the {len(safe)} of {len(base)} compounds for which we tracked down and reviewed a publication with a primary measurement that supports the experimental value.",
           "#All compounds, including the unverified ones, are in database_unsafe.txt. See README.md."]
    (REPO / "database.txt").write_text("\n".join(head[:1] + top + head[1:] + safe) + "\n")
    top = [f"#UNSAFE: all {len(base)} compounds. {len(left_out)} of them have experimental values that could not be verified; they keep their v0.52 values and their notes begin with UNVERIFIED.",
           "#Use database.txt (FreeSolv redux) unless you need these compounds. See README.md."]
    (REPO / "database_unsafe.txt").write_text("\n".join(head[:1] + top + head[1:] + every) + "\n")

    # the table of counts in README.md
    n = collections.Counter(k for k, _ in left_out.values())
    rows = [f"| In FreeSolv redux: we tracked down and reviewed a publication with a primary measurement, and it supports the value (`supported`) | {len(safe)} |"]
    rows += [f"| {UNSAFE_LABEL[k]} (`{k}`) | {n[k]} |" for k in CLASSES if k != "supported"]
    page = (REPO / "README.md").read_text()
    a, b = "<!-- evidence classes: start -->\n", "<!-- evidence classes: end -->"
    i, j = page.index(a) + len(a), page.index(b)
    (REPO / "README.md").write_text(page[:i] + "| Evidence | Molecules |\n|---|---|\n" + "\n".join(rows) + f"\n| Total, all in the unsafe set | {len(base)} |\n" + page[j:])
    page, c, d = (REPO / "README.md").read_text(), "<!-- changed values: start -->\n", "<!-- changed values: end -->"
    if c in page:
        m = sum(abs(changes[k][0]["expt"] - base[k]["expt"]) > 1e-9 for k in changes if k not in left_out)
        u = sum(abs(changes[k][0]["d_expt"] - base[k]["d_expt"]) > 1e-9 for k in changes if k not in left_out) - sum(abs(changes[k][0]["d_expt"] - base[k]["d_expt"]) > 1e-9 and abs(changes[k][0]["expt"] - base[k]["expt"]) > 1e-9 for k in changes if k not in left_out)
        page = page[:page.index(c) + len(c)] + f"**{m} of the {len(safe)} molecules in FreeSolv redux have a new experimental value.** The other {len(safe) - m} keep their v0.52 value, {u} of them with a revised uncertainty.\n" + page[page.index(d):]
        (REPO / "README.md").write_text(page)

    # log: one entry each time what is written for a molecule changes
    log = [json.loads(x) for x in LOG.read_text().splitlines()] if LOG.exists() else []
    last = {e["mobley_id"]: e for e in log if "field" not in e}
    renamed = {(e["mobley_id"], e["new"]) for e in log if e.get("field") == "iupac"}
    now = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    state = lambda e: {k: e[k] for k in ("expt", "d_expt", "expt_reference")}  # noqa: E731
    for mid in base:
        old = last[mid]["new"] if mid in last else state(base[mid])
        new = dict.fromkeys(("expt", "d_expt", "expt_reference")) if mid in left_out else state(changes[mid][0]) if mid in changes else state(base[mid])
        if new != old:
            kind, rec = left_out[mid] if mid in left_out else ("supported", changes[mid][2] if mid in changes else None)
            text = CLASSES[kind] + " The compound is only in the unsafe database, with its v0.52 value." if mid in left_out else rec["rationale"] if rec else "The v0.52 value and uncertainty are supported."
            log.append(dict(time_utc=now, mobley_id=mid, iupac=names[mid]["name"] if mid in names else base[mid]["iupac"], old=old, new=new, evidence_class=kind,
                            decision="left out of FreeSolv redux" if mid in left_out else rec["decision"] if rec else "confirmed", rationale=text,
                            citations=[src[k]["citation"] for k in dict.fromkeys(d["source"] for d in rec["determinations"] if d["used"])] if rec else []))
    for mid, r in names.items():
        if (mid, r["name"]) not in renamed:
            log.append(dict(time_utc=now, mobley_id=mid, iupac=r["name"], field="iupac", old=r["name_v0.52"], new=r["name"], decision="name corrected",
                            rationale=r["reason"] + " The SMILES is authoritative for the identity of an entry.", citations=[]))
    LOG.write_text("".join(json.dumps(e, ensure_ascii=False) + "\n" for e in log))
    out = ["# Revisions to the experimental values", "", "Changes to `database.*` (FreeSolv redux). Generated by `scripts/update_experimental.py` from `REVISIONS.jsonl`. Values in kcal/mol, times in UTC. \"Not in redux\" means that the compound is only in `database_unsafe.*`, with its v0.52 value; before 2026-12-31 this was called \"withdrawn\".", "",
           "| Time | Compound | ID | Old | New | Rationale |", "|---|---|---|---|---|---|"]
    val = lambda x: f"name: {x}" if isinstance(x, str) else "not in redux" if x["expt"] is None else f"{x['expt']:.2f} ± {x['d_expt']:.2f}"  # noqa: E731
    for e in reversed(log):
        o, n = e["old"], e["new"]
        text = e["rationale"].replace("|", "/").replace("\n", " ")
        out.append(f"| {e['time_utc']} | {e['iupac']} | {e['mobley_id']} | {val(o)} | {val(n)} | {text} Sources: {' / '.join(e['citations']) or 'none'} |")
    REPORT.write_text("\n".join(out) + "\n")
    print(f"Files updated. FreeSolv redux: {len(safe)} molecules, {len(changes)} of them changed from v0.52. Unsafe only: {len(left_out)}.")


if __name__ == "__main__":
    main()
