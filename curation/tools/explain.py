"""Write the plain-language `explanation` of each record: where FreeSolv's value came from, what is wrong with it or why it
is kept, and the evidence.

usage: explain.py   (updates every record; run after build_records.py)

The text is derived from the record and extractions/freesolv_origins.csv. Every proposed change also needs a specific cause
in extractions/freesolv_diagnosis.csv, written by hand: why and how FreeSolv went wrong. validate.py fails without one.
"""
from __future__ import annotations

import csv
import re
import sys
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

import yaml

CUR = Path(__file__).resolve().parents[1]
PROPOSED = ("revised_value", "revised_within_uncertainty")
READ = ("primary", "transcription", "abstract")
ROUTE = {"A": "gas-water partition", "B": "vapor pressure and solubility", "C": "indirect cycle", "D": "compiled", "E": "estimate"}
WHY = {"duplicate": "repeats another value", "superseded": "replaced by later or original work", "physical": "a known problem with the measurement", "pending": "an unresolved question",
       "outlier": "far from the other values", "hydrate": "includes the hydrated form", "temperature": "no reliable correction to 25 °C", "estimate": "an estimate"}
REFS = {
    "10.1021/ct050097l": ("Rizzo et al. (2006)", "a solvation-model paper that reused published values", 2006),
    "10.1039/P29900000291": ("Abraham et al. (1990)", "a table that combines published and new values", 1990),
    "10.1039/P29940001777": ("Abraham et al. (1994)", "a compilation of published values", 1994),
    "10.1021/jp0264477": ("Bordner et al. (2002)", "a solvation-model paper that reused published values", 2002),
    "10.1021/jp0764384": ("Mobley et al. (2008)", "a simulation paper that reused published values", 2008),
    "10.1021/jm070549+": ("Nicholls et al. (2008)", "a blind-prediction paper that collected experimental values", 2008),
    "10.1021/jp806724u": ("Guthrie (2009)", "the SAMPL1 overview, which collected values from the literature", 2009),
    "10.1007/s10822-010-9350-8": ("Geballe et al. (2010)", "the SAMPL2 overview, which collected values from the literature", 2010),
    "10.1007/s10822-012-9568-8": ("Geballe and Guthrie (2012)", "the SAMPL3 overview, which collected values from the literature", 2012),
    "SAMPL4_Guthrie": ("the SAMPL4 set (Guthrie 2014)", "which collected values from the literature", 2014),
}


@lru_cache
def tables():
    o = defaultdict(list)
    for r in csv.DictReader(open(CUR / "extractions/freesolv_origins.csv")):
        o[r["mobley_id"]].append(r)
    d = {r["mobley_id"]: r for r in csv.DictReader(open(CUR / "extractions/freesolv_diagnosis.csv"))}
    s = {r["key"]: r for r in csv.DictReader(open(CUR / "sources.csv"))}
    return o, d, s


def year(key: str) -> int:
    m = re.search(r"(1[89]\d\d|20\d\d)", key)
    return int(m[1]) if m else 9999


def name(key: str) -> str:
    c = tables()[2].get(key, {}).get("citation", key)
    who = re.split(r"[,;]", c)[0].strip()
    y = year(key)
    return who + (f" {y}" if y != 9999 else "")


def num(v: float) -> str:
    return f"{v:.2f}".replace("-", "−")


def join(x: list[str]) -> str:
    return x[0] if len(x) == 1 else ", ".join(x[:-1]) + " and " + x[-1]


def listed(dets: list[dict], limit: int = 8) -> str:
    g = defaultdict(list)
    for d in dets:
        g[d["source"]].append(d)
    how = {"abstract": ", abstract only", "transcription": ", from a published data table"}
    parts = [f"{name(k)} ({'; '.join(num(d['dg']) + ', ' + ROUTE[d['tier']] + how.get(level(d), '') for d in v)})" for k, v in g.items()]
    more = len(parts) - limit
    return "; ".join(parts[:limit]) + (f"; and {more} more" if more > 0 else "")


def level(d: dict) -> str:
    return (d.get("verification") or {}).get("level") or "compilation"


def origin(rec: dict) -> tuple[str, int, list[dict]]:
    fs, (org, _, src) = rec["freesolv"], tables()
    ref, rows = fs["expt_reference"], org.get(rec["mobley_id"], [])
    who, kind, yr = REFS.get(ref, (None, None, None))
    if ref == "10.1039/P29900000291" and "Mobley 2007" in [r["label"] for r in rows]:
        t = ("FreeSolv cites Abraham et al. (1990), but its own note says the paper was used for the uncertainty. The value matches Mobley et al. (2007), "
             "a simulation paper that lists it to one decimal.")
    elif who:
        t = f"FreeSolv cites {who}, {kind}."
    else:
        dois = [x.rstrip(",;") for x in re.findall(r"10\.\d{4,5}/\S+", ref)]
        keys = [next((k for k, s in src.items() if s["doi"].lower() == x.lower()), None) for x in dois]
        yr = max([year(k) for k in keys if k] or [2014])
        t = f"FreeSolv cites {join([name(k) if k else x for k, x in zip(keys, dois)])}." if dois else f"FreeSolv cites {ref}."
        for k in filter(None, keys):
            m = [d for d in rec["determinations"] if d["source"] == k and level(d) in READ and d.get("dg") is not None]
            if m:
                t += f" We read {name(k)}: it gives {num(m[0]['dg'])} ({ROUTE[m[0]['tier']]})."
    comp = [r["label"] for r in rows if r["role"] == "compilation" and r["label"] != "Mobley 2007" and r["label"] not in (who or "").replace(" et al. (", " ").replace(")", "")]
    first = min([yr] + [int(r["label"][-4:]) for r in rows if r["role"] == "compilation" and r["label"] != "Mobley 2007"])  # an origin can't be younger than a table that already has the number
    meas = [r for r in rows if r["role"] == "measurement" and int(r["label"][-4:]) <= first]
    own = [d for d in rec["determinations"] if d.get("dg") is not None and level(d) in READ and d["tier"] in "ABC" and year(d["source"]) <= min(first, 2006) and abs(d["dg"] - fs["expt"]) <= .03]
    if comp:
        t += f" The same number is in {join(comp)}, " + ("an older compilation" if len(comp) == 1 else "older compilations") + " (matched through Guthrie's database)."
    if fs.get("traced_to"):
        t += f" We traced it to {name(fs['traced_to'])}."
    seen = list(dict.fromkeys([name(d["source"]) for d in own] + [r["label"] for r in meas]))
    if fs.get("traced_to") or any(x in t for x in seen):  # already named as the source
        pass
    elif 0 < len(seen) <= 3:
        t += f" The measurement{'s' if len(seen) > 1 else ''} by {join(seen[:3])} gave" + (" nearly the same number" if len(seen) == 1 else " nearly the same number") + ", so FreeSolv's value may go back to " + ("it." if len(seen) == 1 else "one of them.")
    elif seen:
        t += f" {len(seen)} older measurements give nearly the same number, so we cannot tell which one it came from."
    elif who and rec["decision"] not in PROPOSED:
        t += " We have not found the measurement behind it."
    return t, yr, own if len(seen) <= 3 else []


def explain(rec: dict) -> dict:
    fs, c, dec, dets = rec["freesolv"], rec["consensus"], rec["decision"], [d for d in rec["determinations"] if d.get("dg") is not None]
    e = fs["expt"]
    t, yr, own = origin(rec)
    stated = abs(fs["d_expt"] - 0.6) > 1e-6
    t += f" The listed uncertainty, {fs['d_expt']:.2f}, " + ("is " + ("the paper's suggested error for transfer from water to hexadecane, not for hydration." if fs["expt_reference"] == "10.1039/P29900000291" else "a stated value.") if stated else "is FreeSolv's placeholder for a missing one.")
    used = [d for d in dets if d["used"]]
    read, unread = [d for d in used if level(d) in READ], [d for d in used if level(d) not in READ]
    out = dict(freesolv_origin=t)
    hand = tables()[1].get(rec["mobley_id"], {}).get("text", "")
    if dec in PROPOSED:
        gap = e - c["value"]
        a = f"FreeSolv's {num(e)} is {abs(gap):.2f} kcal/mol {'too positive' if gap > 0 else 'too negative'} against the combined evidence, {num(c['value'])} ± {num(c['sigma'])}."
        lo, hi = min(d["dg"] for d in used), max(d["dg"] for d in used)
        if len(used) > 1:
            a += f" The {len(used)} values used run from {num(lo)} to {num(hi)}, " + ("and FreeSolv lies outside that range." if not lo <= e <= hi else "a range that includes FreeSolv's value, but most of the weight lies away from it.")
        a = (hand + " " if hand else "") + a
        out["cause"] = tables()[1].get(rec["mobley_id"], {}).get("cause", "")
        out["cause_confidence"] = tables()[1].get(rec["mobley_id"], {}).get("confidence", "")
        out.update(assessment_heading="What is wrong with it", assessment=a)
        ev = f"Papers we read: {listed(read)}." if read else ""
        if unread:
            ev += f" Also used, but seen only in a compilation: {listed(unread, 4)}."
        near = [d for d in dets if not d["used"] and level(d) in READ and d["tier"] in "ABC" and d.get("exclusion") != "duplicate" and abs(d["dg"] - c["value"]) > .2]
        if near:
            ev += " Read but set aside: " + "; ".join(f"{name(d['source'])} ({num(d['dg'])}, {WHY.get(d.get('exclusion'), 'see its entry')})" for d in near[:5]) + "."
        if len({d["source"] for d in read}) == 1:
            ev += " This is the only paper behind the new value that we have read, so treat the value as provisional."
        out.update(evidence_heading="What supports the new value", evidence=ev.strip())
        return out
    if dec in ("revised_uncertainty", "confirmed"):
        gap = abs(c["value"] - e)
        a = f"The combined evidence, {num(c['value'])} ± {num(c['sigma'])}, " + (f"is {gap:.2f} kcal/mol from FreeSolv's value, so the value is kept" if gap > .005 else "equals FreeSolv's value, so it is kept")
        a += "." if dec == "confirmed" else " and only its uncertainty changes."
        if rec.get("decision_override"):
            a += " " + re.sub(r"^FreeSolv's value is kept: ", "Reason: ", " ".join(rec["decision_override"].split()))
        if hand:
            a += " " + hand
        yes, no = [d for d in read if abs(d["dg"] - e) <= .2], [d for d in read if abs(d["dg"] - e) > .2]
        ev = f"Papers we read, within 0.2 kcal/mol of FreeSolv: {listed(yes)}." if yes else "None of the papers read comes within 0.2 kcal/mol of FreeSolv on its own."
        if no:
            ev += f" Read, but further away: {listed(no)}."
        if unread:
            ev += f" Also used, but seen only in a compilation: {listed(unread, 4)}."
        if own:
            ev += f" {join(list(dict.fromkeys(name(d['source']) for d in own)))} {'may be' if not all(name(d['source']) in t for d in own) else 'is' if len({d['source'] for d in own}) == 1 else 'are'} the original source, so {'it is' if len({d['source'] for d in own}) == 1 else 'they are'} not independent support."
        out.update(assessment_heading="Why the value is kept", assessment=a, evidence_heading="What supports FreeSolv's value", evidence=ev)
        return out
    r = " ".join(rec["rationale"].split())
    m = re.search(r"(This aldehyde partly|FreeSolv's value is kept until).*", r)
    a = m[0] if m else r
    if dec == "insufficient_data":
        a = re.sub(r"^FreeSolv lists.*?(?=No measured value)", "", r)
    if hand:
        a += " " + hand
    if used:
        ev = f"The values found so far give {num(c['value'])} ± {num(c['sigma'])}. " if c else ""
        ev += (f"Papers we read: {listed(read)}. " if read else "") + (f"Seen only in a compilation: {listed(unread, 4)}." if unread else "")
    else:
        seen = [d for d in dets if d["tier"] in "ABC"]
        ev = "No measured value could be used." + (" Set aside: " + "; ".join(f"{name(d['source'])} ({num(d['dg'])}, {WHY.get(d.get('exclusion'), 'see its entry')})" for d in seen[:5]) + "." if seen else "")
    out.update(assessment_heading="Why it is not settled yet", assessment=a, evidence_heading="What we have found so far", evidence=ev.strip())
    return out


def main() -> None:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from edit_record import save
    n = 0
    for p in sorted((CUR / "molecules").glob("*.yaml")):
        rec = yaml.load(p.read_text(), Loader=getattr(yaml, "CSafeLoader", yaml.SafeLoader))
        new = explain(rec)
        if rec.get("explanation") != new:
            out = {}
            for k, v in rec.items():
                if k != "explanation":
                    out[k] = v
                if k == "rationale":
                    out["explanation"] = new
            save(out)
            n += 1
    print(f"{n} explanations updated")


if __name__ == "__main__":
    main()
