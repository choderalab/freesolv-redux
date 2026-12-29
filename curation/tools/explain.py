"""Write the scientific justification (`explanation`) of each record.

usage: explain.py   (updates every record; run after build_records.py)

Parts: genealogy (from FreeSolv back towards the experiment), shortcomings of FreeSolv's value (or why it is kept), every
measurement with an appraisal of its method (newest first), and a synthesis that says how the value was obtained and how
robust it is. Inputs: extractions/genealogy.csv (traced by hand), freesolv_origins.csv, freesolv_diagnosis.csv (why and how
FreeSolv went wrong; required for every proposed change) and source_quality.csv (appraisals).
"""
from __future__ import annotations

import csv
import json
import re
import statistics
import sys
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
from consensus import consensus, effective_sigma  # noqa: E402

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


@lru_cache(None)
def name(key: str) -> str:
    c = tables()[2].get(key, {}).get("citation", key)
    who = re.split(r"[,;]", c)[0].strip()
    y = year(key)
    twin = [k for k in tables()[2] if k != key and re.match(re.escape(re.sub(r"(?<=\d{4}).*", "", key)) + r"\D", k)]
    word = re.sub(r"^.*?\d{4}", "", key)
    return who + (f" {y}" if y != 9999 else "") + (f" ({word})" if twin and word else "")


def num(v: float) -> str:
    return f"{v:.2f}".replace("-", "−")


def join(x: list[str]) -> str:
    return x[0] if len(x) == 1 else ", ".join(x[:-1]) + " and " + x[-1]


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


TRUST = {"1": "high", "2": "good", "3": "limited", "4": "low"}
SOLID = ("high", "good")


@lru_cache
def quality() -> dict:
    return {r["key"]: r for r in csv.DictReader(open(CUR / "source_quality.csv"))}


@lru_cache
def genealogies() -> dict:
    g = defaultdict(list)
    for r in csv.DictReader(open(CUR / "extractions/genealogy.csv")):
        g[r["mobley_id"]].append(r)
    return g


def weights(rec: dict) -> dict:
    """Share of each used determination in the combined value (same weights as consensus.py)."""
    tau = (rec["consensus"] or {}).get("tau") or 0
    w = {d["id"]: 1 / (effective_sigma(d) ** 2 + tau**2) for d in rec["determinations"] if d["used"]}
    t = sum(w.values())
    return {k: round(v / t, 3) for k, v in w.items()}


def appraise(d: dict, iupac: str) -> tuple[str, str]:
    """(trust, appraisal) of one measurement, from the paper's own description of its method, never from its agreement with other values."""
    q, lv = quality().get(d["source"]), level(d)
    if lv == "primary" and q and q.get("appraisal"):
        note = json.loads(q["compound_notes"] or "{}").get(iupac, "")
        return TRUST.get(q["rating"], "not rated"), q["appraisal"] + (f" For this compound: {note}" if note else "")
    if lv == "primary":
        return TRUST.get(q["rating"], "not rated") if q else "not rated", "The value was read in the paper, but its method has not been described here yet."
    if lv == "abstract":
        return "not assessed", "Only the abstract was read. It reports a measurement, but gives too little detail to judge the method."
    if lv == "transcription":
        return "not assessed", "The numbers and their uncertainty come from NIST's published transcription of the paper's data tables. The paper itself was not read, so the method was not judged."
    via = f" in {name(d['via'])}" if d.get("via") else ""
    return "not assessed", f"The original paper was not read. The value is listed as measured{via}, so its method and conditions are unchecked."


def measurements(rec: dict) -> list[dict]:
    """Every value with an experimental root, most recent first."""
    w, out = weights(rec), []
    for d in rec["determinations"]:
        if d.get("dg") is None or d["tier"] not in "ABC":
            continue
        t, a = appraise(d, rec["iupac"])
        y = year(d["source"])
        out.append(dict(id=d["id"], year=None if y == 9999 else y, trust=t, weight=w.get(d["id"]), appraisal=a))
    return sorted(out, key=lambda m: (-(m["year"] or 0), m["id"]))


def lineage(rec: dict) -> tuple[list[dict], str, str]:
    """(steps from FreeSolv back towards the experiment, how the trail ends, the same in words)."""
    fs, rows = rec["freesolv"], genealogies().get(rec["mobley_id"], [])
    steps = [dict(work="FreeSolv", year=2017, kind="freesolv", printed=f"{fs['expt']} ± {fs['d_expt']} kcal/mol", dg=fs["expt"], basis="read", link="", note=f"Cites {REFS[fs['expt_reference']][0] if fs['expt_reference'] in REFS else fs['expt_reference']}")]
    if rows:
        for r in rows:
            steps.append(dict(work=r["work"], year=int(r["year"]), kind=r["kind"], printed=r["printed"], dg=float(r["dg"]) if r["dg"] else None, basis=r["basis"], link=r["link"], note=r["note"]))
        trail, last = rows[0]["trail"], rows[-1]
        who = f"{last['work']} ({last['year']})"
        meas = next((f"{r['work']} ({r['year']})" for r in rows if r["kind"] == "measurement"), who)
        comp = next((f"{r['work']} ({r['year']})" for r in rows if r["kind"] == "compilation" and r["work"].startswith("Hine")), who)
        return steps, trail, {
            "measurement_read": f"The original measurement was found and read: {meas}.",
            "measurement_unread": f"The trail leads to {who}, which we have not read. We can't yet check how the number was obtained.",
            "inputs": f"There is no gas-water measurement behind this number. {comp} calculated it from " + ("a gas solubility" if " at 1 atm" in " ".join(r["note"] for r in rows) else "a vapor pressure and a solubility") + " taken from other publications.",
            "copying": "The compilations disagree on what their common source says: the number changed when it was copied.",
            "not_measured": f"{who} calculated this number. It is not a measurement of gas-water partitioning.",
            "no_experiment": f"The trail ends at {who}. We found no original experiment, method or measurement conditions behind the number.",
        }[trail]
    t, _, own = origin(rec)
    seen = set()
    for r in sorted(tables()[0].get(rec["mobley_id"], []), key=lambda r: -int(r["label"][-4:])):
        k = r["label"]
        if k in seen:
            continue
        seen.add(k)
        steps.append(dict(work=k[:-5] + (" et al." if r["role"] == "compilation" else ""), year=int(k[-4:]), kind="compilation" if r["role"] == "compilation" else "candidate", printed=r["reported"], dg=float(r["dg"]), basis="guthrie_database", link="same_number",
                          note="Lists the same number" if r["role"] == "compilation" else "A measurement that gives nearly the same number; possibly the origin, not proven"))
    return steps, "candidate" if own or any(x["kind"] == "candidate" for x in steps) else "no_experiment", t


AUDIT = {
    "measurement_read": ("The source can be checked", "shown", "The original experiment was found and read, so it is judged on its method, not set aside for being old."),
    "measurement_unread": ("The source has not been checked", "likely", "A source is named, but we could not read it. That is a reason for caution, not evidence that the number is wrong."),
    "inputs": ("Not a gas-water measurement", "shown", "The number is an indirect estimate. Any error in the vapor pressure or the solubility passes straight into it, and no uncertainty was given for either."),
    "copying": ("Copying discrepancy", "shown", "The number FreeSolv carries is not the one printed in the source its predecessor cites."),
    "not_measured": ("Not a gas-water measurement", "shown", "The number was derived from other quantities, so it carries their errors and has no experimental uncertainty of its own."),
    "no_experiment": ("No experiment to check", "shown", "Without a method, conditions or an uncertainty, the number can't be audited. That does not prove it wrong, but repetition in later compilations is not independent support."),
}


def robustness(rec: dict, ms: list[dict]) -> tuple[str, float, float, str]:
    """(grade, lowest and highest value when any one paper is left out, reason)."""
    dets = rec["determinations"]
    used = [d for d in dets if d["used"]]
    papers = sorted({d["source"] for d in used})
    t = {m["id"]: m["trust"] for m in ms}
    solid = {d["source"] for d in used if t.get(d["id"]) in SOLID}
    read = {d["source"] for d in used if level(d) in READ}
    v = rec["consensus"]["value"]
    if len(papers) == 1:
        return "provisional", v, v, "it rests on a single paper"
    loo = [consensus([dict(d, used=d["used"] and d["source"] != p) for d in dets], rec.get("systematic"))["value"] for p in papers]
    lo, hi = min(loo), max(loo)
    authors = {re.match(r"[a-z]+", p)[0] for p in solid}  # two papers by one group are not independent
    shift, tau = max(abs(lo - v), abs(hi - v)), rec["consensus"].get("tau") or 0
    few = f"{len(solid)} of the {len(papers)} papers used {'is' if len(solid) == 1 else 'are'} rated good or better"
    if len(authors) >= 2 and shift <= .1 and tau <= .1:
        return "strong", lo, hi, f"{few}, and no single paper moves the value by {'as much as 0.01' if shift < .01 else f'more than {shift:.2f}'}"
    if len(read) >= 2 and solid and shift <= .2:
        return "moderate", lo, hi, f"{few}, and leaving out one paper moves the value by {'less than 0.01' if shift < .01 else f'up to {shift:.2f}'}"
    why = "none of the papers used has a method we rate good or better" if not solid else "only one of the papers used was read" if len(read) < 2 else f"leaving out one paper moves the value by up to {shift:.2f}"
    return "provisional", lo, hi, why


def synthesis(rec: dict, ms: list[dict]) -> dict:
    c, dets = rec["consensus"], {d["id"]: d for d in rec["determinations"]}
    used = [m for m in ms if m["weight"] is not None]
    n, papers = len(used), len({dets[m["id"]]["source"] for m in used})
    val = f"{num(c['value'])} ± {num(c['sigma'])}"
    if n == 1:
        t = f"One measurement was usable, so its value is taken directly: {val} kcal/mol."
    else:
        top = sorted(used, key=lambda m: -m["weight"])[:3]
        t = (f"We combined {n} measurements from {papers} paper{'s' if papers > 1 else ''} in a random-effects average. Each is weighted by its uncertainty, which is never taken as less than 0.10 kcal/mol, and a value seen only in a compilation counts for less. "
             f"The largest weights are {join([name(dets[m['id']]['source']) + ' (' + format(m['weight'], '.0%') + ')' for m in top])}. ")
        tau = c.get("tau") or 0
        t += (f"The measurements scatter more than their uncertainties explain, so an extra {num(tau)} kcal/mol was allowed for each and the final uncertainty is wider. " if tau > .02 else "They agree within their uncertainties. ") + f"Result: {val} kcal/mol."
    f = c.get("floors_applied") or []
    if "consensus_floor" in f:
        t += " The uncertainty was raised to our minimum of 0.08, because errors shared by several papers can't be ruled out."
    if "single_determination" in f:
        t += " The uncertainty was raised to our minimum for a single measurement."
    if "method_split" in f:
        t += " The uncertainty covers half the gap between direct and indirect methods."
    for x in rec.get("systematic") or []:
        t += f" A further {num(x['sigma'])} was added for an error shared by the measurements ({x['name'].split('(')[0].strip().lower()})."
    away = [d for d in dets.values() if not d["used"] and level(d) in READ and d["tier"] in "ABC" and d.get("dg") is not None and d.get("exclusion") != "duplicate"]
    if away:
        t += " Read but set aside: " + "; ".join(f"{name(d['source'])} ({num(d['dg'])}, {WHY.get(d.get('exclusion'), 'see its entry')})" for d in away[:5]) + "."
    un = sorted(d["dg"] for d in dets.values() if not d["used"] and level(d) not in READ and d["tier"] == "A" and d.get("dg") is not None and d.get("exclusion") in ("pending", None))
    if len(un) >= 3:
        t += f" As a check that played no part in the value, {len(un)} direct measurements that we have seen only in compilations have a median of {num(statistics.median(un))}."
    g, lo, hi, why = robustness(rec, ms)
    t += f" We rate this result {g}, because {why}." if papers > 1 or n == 1 else ""
    return dict(text=t, robustness=g, leave_one_out=[round(lo, 3), round(hi, 3)])


def explain(rec: dict) -> dict:
    fs, c, dec = rec["freesolv"], rec["consensus"], rec["decision"]
    e, ms = fs["expt"], measurements(rec)
    steps, trail, words = lineage(rec)
    stated = abs(fs["d_expt"] - 0.6) > 1e-6
    unc = f"The listed uncertainty, {fs['d_expt']:.2f}, " + ("is " + ("the cited paper's suggested error for transfer from water to hexadecane, not for hydration." if fs["expt_reference"] == "10.1039/P29900000291" else "a stated value.") if stated else "is FreeSolv's placeholder for a missing one, not a measured error.")
    hand = tables()[1].get(rec["mobley_id"], {})
    used = [d for d in rec["determinations"] if d["used"]]
    out = dict(genealogy=steps, trail=trail, genealogy_summary=f"{words} {unc}")
    if dec in PROPOSED:
        out.update(cause=hand.get("cause", ""), cause_confidence=hand.get("confidence", ""), assessment_heading="What is wrong with it")
        k, conf, txt = AUDIT[trail]
        pts = [dict(kind=k, confidence=conf, text=txt)]
        if hand:
            pts.insert(1 if trail in ("no_experiment", "measurement_unread") else 0, dict(kind=hand["cause"], confidence=hand["confidence"], text=hand["text"]))
        side = [d for d in used if (d["dg"] - e) * (c["value"] - e) > 0]
        gap = c["value"] - e
        papers = len({d["source"] for d in used})
        rd = len({d["source"] for d in used if level(d) in READ})
        txt = (f"{len(side)} of the {len(used)} measurements used are" if len(used) > 1 else "The one measurement used is") + f" more {'negative' if gap < 0 else 'positive'} than FreeSolv's {num(e)}. "
        txt += f"They come from {papers} papers. " + ("All" if rd == papers else f"{rd}") + (" was" if rd == 1 and papers > 1 else " were") + " read in the paper, its abstract or its published data table. " if papers > 1 else ""
        txt += f"The combined value differs by {num(gap)} kcal/mol, or {abs(gap) / c['sigma']:.1f} times its uncertainty."
        pts.append(dict(kind="Measurements disagree with it", confidence="shown", text=txt))
        out.update(shortcomings=pts, measurements=ms, synthesis=synthesis(rec, ms))
        return out
    if dec in ("revised_uncertainty", "confirmed"):
        gap = abs(c["value"] - e)
        a = f"The combined evidence, {num(c['value'])} ± {num(c['sigma'])}, " + (f"is {gap:.2f} kcal/mol from FreeSolv's value, so the value is kept" if gap > .005 else "equals FreeSolv's value, so it is kept")
        a += "." if dec == "confirmed" else " and only its uncertainty changes."
        if rec.get("decision_override"):
            a += " " + re.sub(r"^FreeSolv's value is kept: ", "Reason: ", " ".join(rec["decision_override"].split()))
        if hand:
            a += " " + hand["text"]
        _, _, own = origin(rec)
        if own:
            a += f" {join(list(dict.fromkeys(name(d['source']) for d in own)))} may be the original source of FreeSolv's value, so it is not independent support."
        out.update(assessment_heading="Why the value is kept", shortcomings=[dict(kind="Evidence agrees with FreeSolv" if gap <= .1 else "Difference too small or uncertain to act on", confidence="shown", text=a)])
    else:
        r = " ".join(rec["rationale"].split())
        m = re.search(r"(This aldehyde partly|FreeSolv's value is kept until).*", r)
        a = m[0] if m else r
        if dec == "insufficient_data":
            a = re.sub(r"^FreeSolv lists.*?(?=No measured value)", "", r)
        if hand:
            a += " " + hand["text"]
        out.update(assessment_heading="Why it is not settled yet", shortcomings=[dict(kind="Original papers still to be read" if used else "No usable measurement", confidence="shown", text=a)])
    out.update(measurements=ms, synthesis=synthesis(rec, ms) if c and any(m["weight"] is not None for m in ms) else None)
    return out


def main() -> None:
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
