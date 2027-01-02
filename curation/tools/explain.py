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
from freesolv_io import corrected_names  # noqa: E402

OLD_NAME = {r["name"]: r["name_v0.52"] for r in corrected_names().values()}  # reading notes use the v0.52 names

CUR = Path(__file__).resolve().parents[1]
PROPOSED = ("revised_value", "revised_within_uncertainty")
READ = ("primary", "transcription", "abstract")
ROUTE = {"A": "gas-water partition", "B": "vapor pressure and solubility", "C": "indirect cycle", "D": "compiled", "E": "estimate"}
WHY = {"duplicate": "repeats another value", "superseded": "replaced by later or original work", "physical": "a known problem with the measurement", "pending": "an unresolved question",
       "outlier": "far from the other values", "hydrate": "includes the hydrated form", "temperature": "no reliable correction to 25 °C", "estimate": "an estimate",
       "low_trust": "a poorly documented method, and in conflict with at least two better measurements that agree"}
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
    "SAMPL4_Guthrie": ("Guthrie (2014)", "the SAMPL4 overview, which collected values from the literature", 2014),
    "10.1021/je00018a020 and Terres, E., Gebert, F., Hulsemann, H., Petereit, H., Toepsch, H., Ruppert, W., Brennstoff-Chemie 1955, 36, 272-274": ("Varhanickova 1995a and Terres 1955", "two sets of solubilities and vapor pressures", 1995),
    "J. Lu, 1994, Ph.D. Thesis, University of Western Ontario": ("Lu (1994)", "a Ph.D. thesis", 1994),
    "10.1139/v91-2": ("10.1139/v91-2", "a DOI that does not exist", 1991),
}


# Papers known only through the sheets of the IUPAC Solubility Data Series.
SHEETS = {r["key"] for r in csv.DictReader(open(Path(__file__).resolve().parents[1] / "sources.csv")) if r["access"].startswith("data sheets read")}


@lru_cache
def tables():
    o = defaultdict(list)
    for r in csv.DictReader(open(CUR / "extractions/freesolv_origins.csv")):
        o[r["mobley_id"]].append(r)
    d = {}
    for r in csv.DictReader(open(CUR / "extractions/freesolv_diagnosis.csv")):  # the first row is the cause; later rows are further weaknesses
        d.setdefault(r["mobley_id"], dict(r, more=[]))["more"].append(r)
    s = {r["key"]: r for r in csv.DictReader(open(CUR / "sources.csv"))}
    return o, d, s


def year(key: str) -> int:
    m = None if key.startswith("boilingpoints_") else re.search(r"(1[89]\d\d|20\d\d)", key)
    return int(m[1]) if m else 9999


CORPORATE = {"beilstein4iii": "Beilstein", "beilstein1958supplement": "Beilstein", "landolt1962zahlenwerte": "Landolt-Börnstein", "pennsalt1958datasheet": "Pennsalt", "hsdb2015": "HSDB", "hsdb2015hazardous": "HSDB", "hsdb2015substances": "HSDB", "nist2020thermoml": "NIST ThermoML"}


def surname(key: str) -> str:
    if key in CORPORATE:
        return CORPORATE[key]
    if key.startswith("boilingpoints_"):  # one entry for all the boiling points behind an extrapolated vapor pressure
        return re.sub(r"^Boiling points in (\d+) papers.*", r"Boiling points (\1 papers)", tables()[2][key]["citation"])
    return re.split(r"[,;]", tables()[2].get(key, {}).get("citation", key))[0].strip()


@lru_cache
def in_use() -> set:
    """Sources behind a measurement or a step of a genealogy."""
    used = {k for g in genealogies().values() for r in g for k in r["source"].split(";") if k}
    for p in (CUR / "molecules").glob("*.yaml"):
        used |= set(re.findall(r"^  source: (\S+)", p.read_text(), re.M)) | set(re.findall(r"^- .*?\bsource: (\S+)", p.read_text(), re.M))
    return used & set(tables()[2])


@lru_cache
def labels() -> dict:
    """Compact label of every source: first author and year, with a letter where two sources share both."""
    g = defaultdict(list)
    for k in sorted(tables()[2]):
        g[surname(k), year(k)].append(k)
    return {k: f"{a} {y}" + ("abcdefghijklmnopqrstuvwxyz"[n] if len(ks) > 1 and k not in CORPORATE else "") if y != 9999 else a for (a, y), ks in g.items() for n, k in enumerate(ks)}


@lru_cache(None)
def name(key: str) -> str:
    y = year(key)
    return labels().get(key) or surname(key) + (f" {y}" if y != 9999 else "")


AUTH = r"(?:(?:van|de|van der|ter|De) )?[A-Z](?:[\w-]|[’'](?!s\b))*[a-zß-ÿ]"
LONG = re.compile(rf"\b({AUTH})((?:, {AUTH})*,? and {AUTH}| et al\.)?(’s|'s)? \(((?:1[89]|20)\d\d)[a-z]?(?:, ([^)]*))?\)")
VERB = "print|list|give|take|credit|say|note|name|cite|describe|measure|mark|warn|call|report|agree"


def compact(t: str) -> str:
    """'Hine and Mookerjee (1975) print' -> 'Hine 1975 prints'."""
    def f(m):
        many, tail = m[2], m[5]
        x = f"{m[1]} {m[4]}" + ("’s" if m[3] else "") + (f" ({tail})" if tail else "")
        v = re.match(rf" ({VERB})\b", t[m.end():])
        return x + ("\x00" if many and v and not re.search(r"\band $", t[:m.start()]) else "")
    t = LONG.sub(f, t)
    t = re.sub(rf"\x00 ({VERB})\b", r" \1s", t)
    return re.sub(rf"\b({AUTH})(?:(?:, {AUTH})*,? and {AUTH}| et al\.),? ((?:1[89]|20)\d\d)\b", r"\1 \2", t)


DOI = re.compile(r"10\.\d{4,}/[^\s;,|\]]+")
# What a name means where neither the record nor its genealogy settles which paper of that author and year is meant.
MEANS = {("Butler", 1935): "butler1935hydration", ("Abraham", 1988): "abraham1988temperature", ("Abraham", 1994): "abraham1994hydrogen",
         ("Cabani", 1975): "cabani1975thermodynamic", ("Verevkin", 2015): "verevkin2015thermochemistry"}
NO_SUCH_DOI = {"10.1139/v91-2"}  # cited by FreeSolv, but does not exist


@lru_cache
def by_doi() -> dict:
    return {s["doi"].lower(): k for k, s in tables()[2].items() if s["doi"]}


@lru_cache
def spaced() -> dict:
    return {lab: k for k, lab in labels().items() if " " in surname(k)}


def trim(doi: str) -> str:
    """Drop closing brackets and full stops that belong to the sentence, not to the DOI."""
    while doi[-1] in ".:)" and (doi[-1] != ")" or doi.count(")") > doi.count("(")):
        doi = doi[:-1]
    return doi


def undoi(t: str, refs: dict) -> str:
    """Replace every DOI in running text by the label of the paper."""
    def f(m):
        d = trim(m[0])
        k = by_doi().get(d.lower())
        if not k:
            return m[0]
        refs[name(k)] = k
        return name(k) + m[0][len(d):]
    t = re.sub(r"https?://doi\.org/(?=10\.)|\bdoi:\s?(?=10\.)", "", t)
    t = DOI.sub(f, t)
    for lab, k in spaced().items():  # 'NIST ThermoML 2020': names that the author pattern would not match whole
        if re.search(rf"\b{re.escape(lab)}\b", t):
            refs[lab] = k
    return re.sub(r"(\b[^\s()]+ (?:1[89]|20)\d\d[a-z]?) \(\1\)", r"\1", t)  # 'Mackay 2006 (Mackay 2006)'


def unresolved(rec: dict) -> list[str]:
    """DOIs, or papers named in the text, that have no label and link."""
    out, refs = [], rec["explanation"]["references"]

    def walk(o):
        if isinstance(o, dict):
            for k, v in o.items():
                if k not in ("work", "sources", "references"):
                    walk(v)
        elif isinstance(o, list):
            for v in o:
                walk(v)
        elif isinstance(o, str):
            out.extend(d for d in map(trim, DOI.findall(o)) if d not in NO_SUCH_DOI)
            out.extend(m[0] for m in re.finditer(rf"\b({AUTH}) ((?:1[89]|20)\d\d)([a-z])?\b", o) if m[0] not in refs and any(surname(k) == m[1] and year(k) == int(m[2]) for k in tables()[2]))
    walk([rec["rationale"], rec["explanation"], [[d["reason"], d["reported"]] for d in rec["determinations"]]])
    return sorted(set(out))


VERSION = re.compile(r"\bFreeSolv\b(?! (?:v?0\.\d|redux|unsafe|[Dd]atabase|molecules?|compound|files|2006|20\d\d|primary literature)|:)")
_N = r"[−+-]?\d+\.\d+"
_NU = rf"(?<![\w.–/^])({_N}(?: (?:±|\+/-) \d+\.\d+)?)(?!\.?\d|[\w%/°^]| ?(?:±|\+/-|kcal|kJ|to |and [−-]?\d|or [−-]?\d|× ?10|[°%])|, [−-]\d)"
_BARE = rf"(?! (?:M|mM|mol|N|K|Pa|kPa|hPa|mmHg|Torr|torr|atm|g|mg|µg|ng|L|mL|ml|cc|ppm|ppb|cm|h|min|s|days?|per|times|percent|wt|log)\b)"
_SIGNED = re.compile(r"(?<![\w.–/^\[])([−-]\d+\.\d\d(?: (?:±|\+/-) \d+\.\d+)?)(?!\.?\d|[\w%/°^\]]| ?(?:±|\+/-|kcal|kJ|and [−+-]?\d+\.|or [−+-]?\d+\.|to [−+-]?\d+\.|× ?10|[°%])|, [−-]\d|, and [−-]\d)" + _BARE)
_LOG = re.compile(r"(?:\b(?:log\w*|ln|exponent|slope|coefficient|constant)\b[^.;]{0,22}|×|\d )$")
ENERGY = [re.compile(x) for x in (  # phrases in which a number can only be a free energy or its uncertainty
    rf"(?<=uncertainty, ){_NU}", rf"(?<=evidence, ){_NU}", rf"(?<=our minimum of ){_NU}", rf"(?<=A further ){_NU}(?= was added)", rf"(?<=have a median of ){_NU}",
    rf"(?<=the value by up to ){_NU}", rf"(?<=the value by more than ){_NU}", rf"(?<=the value by less than ){_NU}", rf"(?<=the value by as much as ){_NU}",
    rf"(?<=FreeSolv's ){_NU}{_BARE}", rf"(?<=v0\.52's ){_NU}{_BARE}", rf"(?<=this work gives ){_NU}{_BARE}", rf"(?<=the final average, ){_NU}", rf"(?<=SAMPL2 challenge, ){_NU}", rf"(?<=with an error of ){_NU}(?=, which Guthrie)",
    rf"{_NU}(?= from FreeSolv)", rf"(?<=convert\.py gives ){_NU}{_BARE}", rf"(?<=and sigma ){_NU}{_BARE}", rf"(?<=rule-based result is ){_NU}{_BARE}", rf"(?<= \d{{4}} \(){_NU}(?=, )", rf"(?<= \d{{4}}[a-z] \(){_NU}(?=, )")]


def versioned(node, skip: tuple = ()):
    """Text with the version of FreeSolv that is meant, and kcal/mol after every energy that lacked it. Applying it twice changes nothing."""
    if isinstance(node, dict):
        return {k: node[k] if k in skip else versioned(v, skip) for k, v in node.items()}
    if isinstance(node, list):
        return [versioned(v, skip) for v in node]
    if not isinstance(node, str):
        return node
    t = VERSION.sub("FreeSolv v0.52", node)
    for r in ENERGY:
        t = r.sub(lambda m: m[1] + " kcal/mol", t)
    return t


def signed(t: str) -> str:
    """kcal/mol after every negative number with two decimals that has no unit. For running text about free energies only."""
    return _SIGNED.sub(lambda m: m[0] if _LOG.search(t[max(0, m.start() - 34):m.start()]) else m[1] + " kcal/mol", t)


STYLED = ("rationale", "determinations", "decision_override", "open_questions", "resolution_log", "omitted_leads")


@lru_cache(maxsize=None)
def _status() -> tuple[dict, dict]:
    """Access note of every source, and the sources we looked for and could not get."""
    with (CUR / "sources.csv").open(newline="") as fh:
        access = {x["key"]: x["access"] for x in csv.DictReader(fh)}
    with (CUR / "extractions/not_obtained.csv").open(newline="") as fh:
        return access, {x["source"]: x for x in csv.DictReader(fh)}


def unread_why(key: str) -> str:
    """Why a paper was not read. We never hold a paper without reading it, so it is always one we do not have."""
    access, lost = _status()
    a = access.get(key, "")
    if key in lost:
        why = lost[key]["reason"].rstrip(". ")
        why = re.sub(r"\bMSK\b", "Memorial Sloan Kettering", why, count=1)
        if why.lower().startswith("unpublished"):
            return f"The original source was never published, so nobody outside can look it up ({why})."
        return f"We looked for the original paper and could not obtain it ({why})." + (" The search for it is closed." if lost[key]["search_closed"] == "yes" else "")
    if "paywall" in a or "not available through MSK" in a:
        return "We do not have the original paper yet: it is behind a paywall."
    return "We do not have the original paper yet, and have not tried to obtain it."


@lru_cache(maxsize=None)
def _collections() -> dict:
    """Works we read that hold no measurement of their own."""
    with (CUR / "extractions/collections.csv").open(newline="") as fh:
        return {x["source"]: x["kind"] for x in csv.DictReader(fh)}


def have_why(key: str) -> str:
    """What is known about a number that a later work credits to a paper we have read."""
    kind = _collections().get(key)
    if kind == "calculated":
        return "We read that paper. It calculated the value with a model and did not measure it."
    if kind:
        return "We read that paper. It collected values from other works and did not measure them, so the original measurement is not known from it."
    return "We have that paper, but have not yet looked for this number in it."


def dont_have(keys) -> str:
    """The ending of 'X, which we ...' for works that were not read."""
    return "looked for and could not obtain" if keys and set(keys) <= set(_status()[1]) else "have not obtained yet"


_UNREAD = re.compile(r"(?:[;.] )?(?:[Tt]he original paper was not read\.|We (?:looked for the original paper and|do not have the original paper yet)[^(.]*(?:\((?:[^()]|\([^()]*\))*\))?\.(?: The search for it is closed\.)?|The original source was never published, so nobody outside can look it up \((?:[^()]|\([^()]*\))*\)\.)")

_HAVE = re.compile(r"(?:[;.] )?(?:[Ww]e read that paper, but have not matched this number to one in it\.|[Ww]e have that paper, but have not yet looked for this number in it\.|We read that paper\. It (?:calculated the value with a model and did not measure it|collected values from other works and did not measure them, so the original measurement is not known from it)\.)")


def _why_unread(d: dict) -> dict:
    """The reason of a measurement with the present status of its paper in place of 'the original paper was not read'."""
    if d["source"] in read_in_full():
        return dict(d, reason=_HAVE.sub(lambda m: (". " if m.start() else "") + have_why(d["source"]), d["reason"], count=1))
    if not _UNREAD.search(d["reason"]):
        return d
    return dict(d, reason=_UNREAD.sub(lambda m: (". " if m.start() else "") + unread_why(d["source"]), d["reason"], count=1))


def restyle(rec: dict) -> dict:
    """The record with every reference in its rationale, reasons and reported values in the one style; adds what they mean to `_refs`."""
    old, refs = (rec.get("explanation") or {}).get("references") or {}, {}

    def f(t):
        if not isinstance(t, str):
            return t
        for lab, k in old.items():  # letters can shift when a source is added
            if k in tables()[2] and name(k) != lab and lab[-1].isalpha():
                t = re.sub(rf"\b{re.escape(lab)}\b", name(k), t)
        return cite(t, rec, refs)
    rec = dict(rec, rationale=f(rec["rationale"]), determinations=[dict(d, reason=f(d["reason"]), reported=f(d["reported"])) for d in map(_why_unread, rec["determinations"])])
    for k in ("rationale", "decision_override", "open_questions", "resolution_log", "omitted_leads"):
        if rec.get(k):
            rec[k] = signed(versioned(rec[k])) if k in ("rationale", "decision_override") else versioned(rec[k])
    rec["determinations"] = [versioned(d, ("source", "id", "via", "inputs", "location", "reported", "smiles")) for d in rec["determinations"]]
    rec["_refs"] = refs
    return rec


def cite(node, rec: dict, refs: dict):
    """Compact every reference in the text of an explanation, and record which source each label means."""
    if isinstance(node, dict):
        return {k: cite(v, rec, refs) if k not in ("work", "sources", "dead_end", "not_obtained") else v for k, v in node.items()}
    if isinstance(node, list):
        return [cite(v, rec, refs) for v in node]
    if not isinstance(node, str):
        return node
    here = list(dict.fromkeys([k for r in genealogies().get(rec["mobley_id"], []) for k in r["source"].split(";")] + [d["source"] for d in rec["determinations"]]))

    def f(m):
        a, y, letter = m[1], m[2], m[3]
        ks = [k for k in (tables()[2] if letter else in_use()) if surname(k).lower() == a.lower() and year(k) == int(y)] or [k for k in tables()[2] if surname(k).lower() == a.lower() and year(k) == int(y)]
        if letter:
            ks = [k for k in ks if name(k).endswith(letter)]
        if len(ks) > 1:
            ks = [k for k in ks if k in here]
        if len(ks) > 1:  # the one read as a step of the chain, not one named there as a source of inputs
            ks = [k for r in genealogies().get(rec["mobley_id"], []) if r["basis"] == "read" for k in r["source"].split(";") if k in ks][:1] or ks
        if len(ks) > 1:  # the one that was read
            ks = [k for k in ks if any(d["source"] == k and level(d) == "primary" for d in rec["determinations"])] or ks
        if len(ks) != 1 and MEANS.get((a, int(y))) and not letter:
            ks = [MEANS[a, int(y)]]
        if len(ks) != 1:
            return m[0]
        refs[name(ks[0])] = ks[0]
        return name(ks[0])
    return re.sub(rf"\b({AUTH}) ((?:1[89]|20)\d\d)([a-z])?\b", f, compact(undoi(node, refs)))


def method(key: str) -> str:
    """Short description of how a paper measured, from its appraisal."""
    m = re.sub(r"\s*\([^()]*\bp+\.? ?\d[^()]*\)", "", quality().get(key, {}).get("method", ""))
    m = re.sub(r" \((?:own value|dynamic)\)", "", re.split(r";|: (?=[a-z0-9])", m)[0]).strip().rstrip(".")
    m = m.replace("EPICS", "headspace of paired bottles (EPICS)", 1).replace("headspace of paired bottles (EPICS) headspace", "headspace of paired bottles (EPICS)")
    return m[0].lower() + m[1:] if m and not m[:2].isupper() else m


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
def read_in_full() -> set:
    return {r["key"] for r in csv.DictReader(open(CUR / "sources.csv")) if r["full_text_read"] == "y"}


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
        note = json.loads(q["compound_notes"] or "{}").get(OLD_NAME.get(iupac, iupac), "")
        more = f" For this compound: {note}" if note else ""
        if d.get("rating"):
            more += " Only the solubility from this paper is used here, with a vapor pressure measured elsewhere, so the rating is that of the solubility part."
        if d.get("adsorption_sigma"):
            more += (" This compound collects on the surface of the gas bubbles, which makes it look too volatile (Shunthirasingham 2007), so "
                     f"{d['adsorption_sigma']:g} kcal/mol is added to the uncertainty.")
        return TRUST.get(d.get("rating") or q["rating"], "not rated"), q["appraisal"] + more
    if lv == "primary":
        return TRUST.get(q["rating"], "not rated") if q else "not rated", "The value was read in the paper, but its method has not been described here yet."
    if lv == "abstract":
        return "not assessed", "Only the abstract was read. It reports a measurement, but gives too little detail to judge the method."
    if lv == "transcription":
        return "not assessed", "The numbers and their uncertainty come from NIST's published transcription of the paper's data tables. The paper itself was not read, so the method was not judged."
    via = f" in {name(d['via'])}" if d.get("via") else ""
    if d["source"] in read_in_full():
        who = f"{name(d['via']) if d.get('via') else 'A later work'} credits this number to {name(d['source'])}. "
        return "not assessed", who + have_why(d["source"]) + " The method behind the number is therefore unchecked."
    return "not assessed", f"{unread_why(d['source'])} The value is listed as measured{via}, so its method and conditions are unchecked."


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


def guess(rec: dict, label: str) -> list[str]:
    """Source key behind a short label such as 'Hine 1975', when only one source fits."""
    a, y = label.rsplit(" ", 1)
    ks = [k for k in in_use() if surname(k).lower().startswith(a.split()[0].lower()) and year(k) == int(y)]
    return ks if len(ks) == 1 else [d["source"] for d in rec["determinations"] if d["source"] in ks][:1]  # in the order of the record, so every run gives the same answer


def cited_measurement(rec: dict) -> dict | None:
    """The measurement in the very paper that FreeSolv cites, when that paper was read."""
    dois = {x.rstrip(",;").lower() for x in re.findall(r"10\.\d{4,5}/\S+", rec["freesolv"]["expt_reference"])}
    src, own = tables()[2], rec["freesolv"]["expt"]
    ds = [d for d in rec["determinations"] if d.get("dg") is not None and level(d) == "primary" and d["tier"] == "A" and d.get("exclusion") not in ("duplicate", "estimate")
          and src[d["source"]]["doi"].lower() in dois]
    return min(ds, key=lambda d: abs(d["dg"] - own), default=None) if len(dois) == 1 else None


def settle(rec: dict, steps: list[dict]) -> list[dict]:
    """Bring the read status of each step up to date: a paper read since the trail was traced is no longer 'not read'."""
    src = tables()[2]
    for g in steps:
        if g["basis"] == "read" or not g["sources"]:
            continue
        ds = [d for d in rec["determinations"] if d["source"] in g["sources"] and level(d) == "primary" and d.get("dg") is not None]
        if len(g["sources"]) == 1 and ds and g["kind"] in ("measurement", "candidate"):
            g["basis"] = "read"
            if g["dg"] is None:
                g["dg"] = ds[0]["dg"]
        elif all(src.get(k, {}).get("full_text_read") == "y" for k in g["sources"]):
            g["basis"] = "paper_read"
    return steps


def lineage(rec: dict) -> tuple[list[dict], str, str]:
    """(steps from FreeSolv back towards the experiment, how the trail ends, the same in words)."""
    steps, trail, words = trace(rec)
    steps = settle(rec, steps)
    if trail == "measurement_unread" and steps[-1]["kind"] == "measurement" and steps[-1]["basis"] == "read":
        trail, words = "measurement_read", f"The original measurement was found and read: {name(steps[-1]['sources'][0])}."
    return steps, trail, words


def inputs_trail(steps: list[dict]) -> list[dict]:
    """For a number calculated from other data: for each quantity, who measured it, who only collected it, and who is unread or unclear."""
    out = []
    for q in ("solubility", "vapor pressure"):
        xs = [x for x in steps if q in x.get("input_for", "")]
        if xs:
            by = {e: [x for x in xs if x["evidence"] == e] for e in ("measured", "likely", "compiled", "unknown")}
            out.append(dict(quantity=q, reached=bool(by["measured"]), **by))
    return out


def borrowed_words(steps: list[dict], trail: str) -> str:
    """The paper at the end of the trail measured only part of what its number needs: say which part came from elsewhere, and from where."""
    ts = inputs_trail(steps) if trail in ("measurement_read", "copying") or trail == "measurement_unread" and any(x["kind"] == "measurement" and x["basis"] == "read" for x in steps) else []
    if not ts:
        return ""
    m = next((x for x in reversed(steps) if x["kind"] == "measurement"), None)
    own = [q for q in ("solubility", "vapor pressure") if q not in [t["quantity"] for t in ts]]
    who = name(m["sources"][0]) if m else "That paper"
    return (f" {who} measured the {own[0]} and calculated the hydration free energy from it and a {ts[0]['quantity']} taken from an earlier work. " if len(own) == 1 else f" {who} measured neither the solubility nor the vapor pressure itself. ") + inputs_words(steps).replace("It does cite its sources. ", "")


def inputs_words(steps: list[dict]) -> str:
    """Whether the experiments behind a calculated number are cited, and where each trail ends."""
    ts = inputs_trail(steps)
    if not ts:
        return ""
    one = lambda xs: join([name(x["sources"][0]) for x in xs])  # noqa: E731
    say = []
    for t in ts:
        q, m, p, c, u = t["quantity"], t["measured"], t["likely"], t["compiled"], t["unknown"]
        if m:
            read = [x for x in m if x["basis"] != "cited"]
            s = f"The {q} was measured by {one(m)}" + (", whose numbers we read in an IUPAC data sheet" if {k for g in m for k in g["sources"]} <= SHEETS else ", which we read" if len(read) == len(m) else f", which we {dont_have([k for g in m for k in g['sources']])}" if not read else f"; we read {one(read)}") + "."
            if p + c + u:
                s += f" {one(p + c + u)} {'is' if len(p + c + u) == 1 else 'are'} also cited for it."
        elif p and all(x["sources"][0].startswith("boilingpoints_") for x in p):
            s = f"The {q} was not measured near 25 °C. It was extrapolated from boiling points in {re.search('[0-9]+ papers', name(p[0]['sources'][0]))[0]}, which we have not obtained yet."
        elif p:
            s = f"The {q} was probably measured by {one(p)}, which we {dont_have([k for g in p for k in g['sources']])}, so the method is unchecked."
            if c + u:
                s += f" {one(c + u)} {'is' if len(c + u) == 1 else 'are'} also cited for it."
        else:
            s = f"For the {q}, the cited work{'s are' if len(c + u) > 1 else ' is'} {one(c + u)}. "
            if c:
                s += (f"{one(c)} " if u else ("They " if len(c) > 1 else "It ")) + f"collect{'' if len(c) > 1 else 's'} data from other works, so the original measurement has not been identified."
            if u:
                s += (" " if c else "") + f"We have not established whether {one(u)} measured it."
        lost = [x for x in c + u if x.get("not_obtained")]
        if lost and not m:
            s += f" {one(lost)} could not be obtained."
        say.append(s)
    return "It does cite its sources. " + " ".join(say)


def averaged_words(steps: list[dict], e: float) -> str:
    """What the sources behind a value put together by a later author are: measurements, reviews, or unclear."""
    xs = [x for x in steps if x.get("evidence") and " in " not in x["input_for"]]
    deeper = list(dict.fromkeys(name(x["sources"][0]) for x in steps if " in " in x.get("input_for", "")))
    by = {v: list(dict.fromkeys(name(x["sources"][0]) for x in xs if x["evidence"] == v)) for v in ("measured", "compiled", "unknown")}
    sel = next(name(x["sources"][0]) for x in steps if x["kind"] == "selection")
    t = f"{sel} took this number from one other source." if len(xs) == 1 else f"{sel} put this number together from {len(xs)} other sources."
    if by["measured"]:
        t += f" Measurements are reported by {join(by['measured'])}."
    if by["compiled"]:
        t += f" {join(by['compiled'])} {'is a review or collection' if len(by['compiled']) == 1 else 'are reviews or collections'} of data, not measurements."
    if by["unknown"]:
        t += f" We have not been able to check what {join(by['unknown'])} did."
    if deeper:
        likely = [name(x["sources"][0]) for x in steps if x.get("evidence") == "likely"]
        if set(deeper) - set(likely):
            t += f" They took their data from {join([d for d in deeper if d not in likely])}."
        if likely:
            return t + f" The original experiment is probably {join(likely)}, which we have not been able to read."
    return t + ("" if by["measured"] else " No published experiment behind the number has been identified.")


@lru_cache(maxsize=None)
def tried() -> frozenset:
    """Works that we looked for and could not obtain."""
    with (CUR / "extractions/not_obtained.csv").open() as fh:
        return frozenset(r["source"] for r in csv.DictReader(fh))


def mark_ends(steps: list[dict]) -> None:
    """For every step where a branch of the trail stops short of a measurement, say why (`trail_end`), so that a cold trail is
    never confused with work we have not done. Call after `connect`.
    cold: we read the work, and it does not say where the number was measured. not_obtained: we could not get the work.
    to_check: we still have to read the work, or to follow the sources it names."""
    used = {f["step"] for g in steps for f in g.get("feeds", [])}
    for k, g in enumerate(steps):
        if k in used or g["link"] == "parallel" or g["kind"] in ("measurement", "candidate") or g.get("own") or g.get("evidence") in ("measured", "likely"):
            continue
        unread = g["basis"] in ("cited", "guthrie_database")
        g["trail_end"] = "cold" if g.get("dead_end") else "not_obtained" if unread and (g.get("not_obtained") or set(g["sources"]) <= tried()) else "to_check"


def ends_words(steps: list[dict]) -> str:
    """One sentence for each kind of ending in the trail."""
    by = {v: [g for g in steps if g.get("trail_end") == v] for v in ("cold", "not_obtained", "to_check")}
    one = lambda xs: join(list(dict.fromkeys(name(s) for x in xs for s in x["sources"])) or ["the next source"])  # noqa: E731
    say = []
    est = [g for g in by["cold"] if g["dead_end"].startswith("Estimated")]
    rest = [g for g in by["cold"] if g not in est]
    if est:
        say.append(f"Cold trail: {one(est)} estimated the number and did not measure it.")
    if rest:
        say.append(f"Cold trail: we read {one(rest)}, and no published measurement is named there.")
    if by["not_obtained"]:
        say.append(f"Not obtainable so far: we looked for {one(by['not_obtained'])} and could not get {'it' if len({s for g in by['not_obtained'] for s in g['sources']}) == 1 else 'them'}.")
    unread = [g for g in by["to_check"] if g["basis"] in ("cited", "guthrie_database")]
    follow = [g for g in by["to_check"] if g not in unread and g["kind"] != "freesolv"]
    if unread:
        say.append(f"Not checked yet: we still have to read {one(unread)}.")
    if follow:
        say.append(f"Not checked yet: we read {one(follow)}, but still have to look for the measurement behind the number there.")
    if any(g["kind"] == "freesolv" for g in by["to_check"]):
        say.append("Not checked yet: we still have to find this number in the work that FreeSolv cites.")
    return " ".join(say)


def origin_gap(steps: list[dict], trail: str) -> dict | None:
    """What to say at the end of a trail that does not reach an experiment, or None if it reaches (or names) one."""
    if trail in ("measurement_read", "measurement_unread", "candidate") or any(x["kind"] in ("measurement", "candidate") for x in steps):
        return None
    if trail == "averaged":
        likely = [name(x["sources"][0]) for x in steps if x.get("evidence") == "likely"]
        if likely:
            return dict(status="not_confirmed", note=f"The trail leads to {join(likely).replace('Boiling points', 'boiling points')}, which we have not obtained, so the method and conditions are unchecked.")
        return None if any(x.get("evidence") == "measured" for x in steps) else dict(status="not_found", note="Every source named for this number is a review, a handbook or an unpublished communication. As far as we can tell, none is a published measurement, so we have no method or conditions to check.")
    last = [x for x in steps if x["link"] != "parallel"][-1]
    ts = inputs_trail(steps)
    if ts and trail == "inputs":
        lost = [t["quantity"] for t in ts if not t["reached"] and not t["likely"]]
        if not lost:
            likely = [name(x["sources"][0]) for t in ts if not t["reached"] for x in t["likely"]]
            return dict(status="not_confirmed", note=f"The trail leads to {join(likely).replace('Boiling points', 'boiling points')}, which we have not obtained, so the method and conditions are unchecked.") if likely else None
        return dict(status="not_found", note=f"The original measurement of the {join(lost)} has not been identified: the works cited for it are collections of data, or we have not been able to check them.")
    if last["kind"] == "inputs" and not last.get("dead_end"):
        return None  # the sources of the inputs are named
    if last["kind"] == "compilation" and last["basis"] == "cited":
        return dict(status="not_traced", note="The trail stops at a compilation that we have not obtained, so the original experiment has not been identified.")
    if trail == "not_measured":
        return dict(status="no_experiment", note="The number was calculated, not measured.")
    if trail == "inputs":
        return dict(status="not_found", note="The number was calculated from values taken from other publications. We have not found the experiments that those values came from.")
    return dict(status="not_found", note="We have not found where this number was measured, so there is no method or set of conditions to check.")


def trace(rec: dict) -> tuple[list[dict], str, str]:
    fs, rows = rec["freesolv"], genealogies().get(rec["mobley_id"], [])
    steps = [dict(work="FreeSolv v0.52", year=2017, kind="freesolv", printed=f"{fs['expt']} ± {fs['d_expt']} kcal/mol", dg=fs["expt"], basis="read", link="", sources=["duarteramosmatos2017approaches"], note=f"Cites {REFS[fs['expt_reference']][0] if fs['expt_reference'] in REFS else fs['expt_reference']}")]
    if rows:
        for r in rows:
            steps.append(dict(work=r["work"], year=int(r["year"]), kind=r["kind"], printed=re.sub(r"(?<=\d) (?=\.\d)", "", re.sub(r"  +", " ", r["printed"])), dg=float(r["dg"]) if r["dg"] else None, basis=r["basis"], link=r["link"], sources=r["source"].split(";"), note=r["note"], **{q: r[q] for q in ("dead_end", "not_obtained", "input_for", "evidence", "also_for") if r.get(q)}))
        trail, last = rows[0]["trail"], rows[-1]
        if trail == "no_experiment":
            last = next((r for r in reversed(rows) if r["kind"] != "inputs"), last)
        calc = next((r for r in reversed(rows) if r["kind"] != "inputs" and r["dg"]), None) or next((r for r in reversed(rows) if r["dg"]), last)
        who = join([name(k) for k in (calc if trail == "not_measured" else last)["source"].split(";")])
        # the work that reported the number, before one that is only named beside it or where the trail went cold
        found = sorted((r for r in rows if r["kind"] == "measurement"), key=lambda r: (bool(r.get("dead_end")), r["link"] == "parallel", not r["dg"]))
        meas = name(found[0]["source"].split(";")[0]) if found else who
        comp = next((name(r["source"]) for r in rows if r["kind"] == "compilation" and r["work"].startswith("Hine")), name(calc["source"].split(";")[0]))
        direct = any(g.get("input_for", "").strip() == "gas-water partitioning" and g.get("evidence") in ("measured", "likely") for g in steps)
        other = next((g for g in steps if g.get("dead_end", "").startswith("Measured on another compound")), None)
        unread = last["basis"] in ("cited", "guthrie_database")
        if all(r["kind"] == "inputs" for r in rows):
            comp = "FreeSolv"
        return steps, trail, {
            "measurement_read": f"{meas} calculated this number from data in other papers." if len(inputs_trail(steps)) == 2 else f"The original measurement was found and read: {meas}.",
            "measurement_unread": f"The trail ends at {who}, which we read, but we found no measurement of this number there." if last["basis"] == "read" and last["kind"] != "measurement" else f"The trail leads to {who}, which we " + ("tried to get and could not, so this step has low confidence" if last.get("not_obtained") else "have not obtained yet") + ". We can't check how the number was obtained.",
            "averaged": averaged_words(steps, fs["expt"]) if trail == "averaged" else "",
            "inputs": f"{comp} put this number together from published data, which include a direct gas-water measurement." if direct else f"There is no gas-water measurement behind this number. {comp} calculated it from " + ("a gas solubility" if " at 1 atm" in " ".join(r["note"] for r in rows) else "a vapor pressure and a solubility") + " taken from other publications.",
            "copying": "The original source was found and read. FreeSolv's number differs from it because " + (f"another compound's value was copied and converted." if tables()[1].get(rec["mobley_id"], {}).get("cause", "").startswith("Another compound") else "it changed when it was copied."),
            "not_measured": f"{who} calculated this number. It is not a measurement of gas-water partitioning.",
            "no_experiment": f"The trail ends at {name(other['sources'][0])}, which measured another compound. No measurement of this compound is behind the number, so it does not belong to this entry." if other
            else f"The trail leads to {who}, which we " + ("tried to get and could not" if last.get("not_obtained") else "have not obtained yet") + ". We can't check yet where the number was measured." if unread
            else f"The number comes from {who}, a collection that does not say how it was obtained. The likely source is {name(steps[-1]['sources'][0])}, which measured the activity coefficient in water but gives no hydration free energy. The vapor pressure used with it is not stated, so the number can't be checked." if steps[-1].get("input_for") == "activity coefficient" and steps[-1].get("evidence") == "measured"
            else f"The trail ends at {who}. No original experiment, method or measurement conditions behind the number are known to us. The end of the trail below says why.",
        }[trail] + borrowed_words(steps, trail)
    t, _, own = origin(rec)
    d = cited_measurement(rec)
    if d and abs(d["dg"] - fs["expt"]) <= 0.1:
        k = d["source"]
        steps.append(dict(work=surname(k), year=year(k), kind="measurement", printed=d["reported"], dg=d["dg"], basis="read", link="", sources=[k], note="FreeSolv cites this measurement directly, and the paper was read"))
        return steps, "measurement_read", f"The original measurement was found and read: {name(k)}."
    seen = set()
    for r in sorted(tables()[0].get(rec["mobley_id"], []), key=lambda r: -int(r["label"][-4:])):
        k = r["label"]
        if k in seen:
            continue
        seen.add(k)
        steps.append(dict(work=k[:-5] + (" et al." if r["role"] == "compilation" else ""), year=int(k[-4:]), kind="compilation" if r["role"] == "compilation" else "candidate", printed=r["reported"], dg=float(r["dg"]), basis="guthrie_database", link="same_number", sources=guess(rec, r["label"]),
                          note="Lists the same number" if r["role"] == "compilation" else "A measurement that gives nearly the same number; possibly the origin, not proven"))
    return steps, "candidate" if own or any(x["kind"] == "candidate" for x in steps) else "no_experiment", t


AUDIT = {
    "candidate": ("The source is only presumed", "likely", "A published measurement gives nearly the same number, but nothing states that FreeSolv's value came from it."),
    "measurement_read": ("The source can be checked", "shown", "The original experiment was found and read, so it is judged on its method, not set aside for being old."),
    "measurement_unread": ("The source has not been checked", "likely", "A source is named, but we could not read it. That is a reason for caution, not evidence that the number is wrong."),
    "averaged": ("Put together from other works", "shown", "The number was selected or averaged by a later author, so it is only as good as the works it draws on."),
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
        t = (f"We combined {n} measurements from {papers} paper{'s' if papers > 1 else ''} in a random-effects average. Each is weighted by its uncertainty, which is never taken as less than 0.10 kcal/mol, and a paper with a less well documented method, or one we have not read, counts for less. "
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


CONTROLS = {"temperature": "a controlled temperature", "purity": "solute purity", "equilibrium": "a check that equilibrium was reached", "losses": "a check for losses",
            "concentration": "dilute solutions", "replicates_precision": "repeat measurements", "calibration_independence": "a calibration that doesn't rely on other Henry constants"}


def against(rec: dict, steps: list[dict], trail: str, ms: list[dict]) -> dict:
    """How the measurements used differ from FreeSolv, how they were made, and whether being newer makes them better."""
    e, c = rec["freesolv"]["expt"], rec["consensus"]
    det = {d["id"]: d for d in rec["determinations"]}
    used = [(m, det[m["id"]]) for m in ms if m["weight"] is not None]
    up = c["value"] > e
    side = [(m, d) for m, d in used if (d["dg"] > e) == up]
    chain = {k for x in steps for k in x["sources"]}
    old = [x["year"] for x in steps[1:] if x["kind"] != "inputs"] or [x["year"] for x in steps[1:]]  # the step that measured or calculated the number
    oy = min(old) if old else 0
    keys = list(dict.fromkeys(d["source"] for _, d in side))
    new = [k for k in keys if year(k) > oy and k not in chain] if old else []
    small = abs(c["value"] - e) <= .15
    n, word = len(used), "positive" if up else "negative"
    newer = "newer " if len(new) * 2 >= len(keys) and new else ""
    kind = (f"The {newer}measurements shift it slightly" if small else f"{newer or 'the '}measurements disagree with it") if n > 1 else f"{'A newer' if newer else 'The'} measurement disagrees with it"
    kind = kind[0].upper() + kind[1:]
    t = (f"The measurement we use is more {word}" if n == 1 else ("Both measurements used" if n == 2 else f"All {n} measurements used") + f" are more {word}" if len(side) == n else f"{len(side)} of the {n} measurements used are more {word}") + f" than FreeSolv's {num(e)}, and the combined value differs by {num(abs(c['value'] - e))} kcal/mol. "
    if new and n > 1:
        t += ("All of them are" if len(new) == len(keys) else f"{len(new)} of these {len(keys)} papers {'is' if len(new) == 1 else 'are'}") + f" newer than the {oy} source of FreeSolv's number. "
    trust = {d["source"]: m["trust"] for m, d in used}
    shown = [k for k in sorted(new or keys, key=lambda k: (-(trust[k] in SOLID), -year(k))) if method(k)][:4]
    if shown:
        t += ("Method: " if len(shown) == 1 and n == 1 else "Methods: ") + "; ".join(f"{name(k)}, {method(k)}" for k in shown) + ". "
    direct = [k for k in keys if any(d["source"] == k and d["tier"] == "A" for _, d in side)]
    if direct and (trail in ("inputs", "not_measured") or trail == "averaged" and not any(x.get("evidence") == "measured" for x in steps)):
        t += ("It measures" if n == 1 else "These measure" if len(direct) == len(keys) else f"{join([name(k) for k in direct[:4]])} measure{'s' if len(direct) == 1 else ''}") + " the distribution between gas and water itself, while FreeSolv's number was calculated from other quantities. "
    good = [k for k in keys if trust[k] in SOLID]
    if good:
        has = {k: [w for c_, w in CONTROLS.items() if quality()[k][c_].lower().startswith("yes")] for k in good}
        both = [w for w in CONTROLS.values() if all(w in has[k] for k in good)]
        who = join([name(k) for k in good[:5]])
        t += f"We trust {who} most" + (f": {'it reports' if len(good) == 1 else 'each reports'} {join(both)}." if both else ", from the controls the paper" + (" describes." if len(good) == 1 else "s describe."))
        if len(good) < len(keys):
            t += " The others carry more doubt."
    elif all(trust[k] == "not assessed" for k in keys):
        t += "We do not have " + ("the full paper" if len(keys) == 1 else "these papers in full") + ", so we can't judge the method" + ("." if len(keys) == 1 else "s.")
    else:
        t += ("Its method is not" if n == 1 else "None of the methods used is") + " rated good, so being newer does not by itself make " + ("it" if n == 1 else "them") + " right." if newer else ("Its method is not" if n == 1 else "None of the methods used is") + " rated good, so the new value remains provisional."
    return dict(kind=kind, confidence="shown", text=t)


HOW = {"copied": "copied without change", "units_converted": "copied, with the units converted", "standard_state_converted": "copied, with the standard state (and any units) converted",
       "calculated": "used in a calculation", "averaged": "averaged or selected with other values", "same_number": "the same number, but no citation was found", "not_seen": "cited as the source; we have not seen the number there"}


def _unit(printed: str) -> tuple[str, str]:
    """(unit, gas standard state) of a printed free energy or partition value."""
    p = printed.lower()
    u = "kcal" if "kcal" in p else "kJ" if "kj/mol" in p else "log" if re.search(r"\blog\b", p) else "other" if p else ""
    return u, "1 atm" if "1 atm" in p and u in ("kcal", "kJ") else "1 M"


def _names(text: str, g: dict) -> bool:
    """The text names this work: its first author, then its year."""
    who = re.split(r"[ ,;(]", g["work"])[0]
    if any((tables()[2].get(k, {}).get("doi") or "~").lower() in text.lower() for k in g["sources"]) or "v91-2" in text and (g["work"], g["year"]) == ("Guthrie", 1991):
        return True
    return bool(g["year"] and re.search(rf"\b{re.escape(who)}\b(?:(?!\d{{4}})[^;]){{0,60}}?\(?{g['year']}", text))


def _how(g: dict, t: dict, up: int, cited: bool, cause: str) -> str:
    """What the later work t did with what it took from g."""
    whole, tn = g["quantity"] == "hydration free energy", t["note"]
    if whole and not cited:
        return "same_number"
    if not whole and t["quantity"] != "hydration free energy" and "alculated" not in tn:
        return "copied"
    if g.get("input_for") == "air-water value" and t["kind"] == "selection" or whole and up == 0 and cause.startswith("One measurement was averaged") or whole and "observed values" in tn:
        return "averaged"
    if not whole:
        return "calculated"
    if not g["printed"] or not t["printed"] or "not listed" in g["printed"] or "no free energy" in g["printed"]:
        return "not_seen"
    (a, b), (c, d) = _unit(g["printed"]), _unit(t["printed"])
    return "standard_state_converted" if b != d else "copied" if a == c != "other" and "as we converted it" not in g["printed"] else "units_converted"


def connect(steps: list[dict], cause: str = "") -> None:
    """Say for every step which later work took something from it (`feeds`: the position of that work in the trail, and what it did, see HOW)
    and what was taken (`quantity`). `own` lists what a paper measured itself when it borrowed the rest of its calculation.
    The work that took it is the one that names it; only if no step names it is it the nearest earlier step that could have used it.
    """
    for i, g in enumerate(steps):
        q = g.get("input_for", "")
        inside = re.search(r"^(.*) in ([A-Z][^ ]*) (\d{4})$", q)
        note = g["note"]
        g["quantity"] = inside[1] if inside else q or ("partition coefficient" if g["kind"] == "inputs" and g["dg"] is None and re.search("partition coefficient|water to alkane|water and dodecane", note) else
                                                       "partial pressure" if g["kind"] == "inputs" and g["dg"] is None and "partial pressure" in note else
                                                       "solubility" if g["kind"] in ("inputs", "selection") and g["dg"] is None and re.search("[Ss]olubilit|g per 100|g/100 g|two liquid layers|solution with an interferometer", note + g["printed"]) else
                                                       "vapor pressure" if g["kind"] == "inputs" and g["dg"] is None and "vapor pressure" in note else "hydration free energy")
        if not i:
            continue
        before = [k for k in range(i) if steps[k]["link"] != "parallel"]
        if g["quantity"] != "hydration free energy" and any(steps[k]["kind"] != "reuse" for k in before if k):  # who only copied a number took no quantity to calculate with
            before = [k for k in before if steps[k]["kind"] != "reuse"]
        # the work that took it: named inside `input_for`; or named by this step's note as citing it; or an earlier work whose note names it
        ups = [k for k in before if inside and steps[k]["work"].startswith(inside[2]) and str(steps[k]["year"]) == inside[3]]
        if not ups:
            citing = " ".join(re.findall(r"[Nn]amed(?:, with [^,]*,)? by [^,;:]*|[^.;]*\b(?:gives? it as|cites? it|uses? it|name it)\b", note))
            ups = [k for k in before if k and _names(citing, steps[k])]
            ups += [k for k in before if k not in ups and _names(steps[k]["note"], g) and (not ups or k == 0)]
        if not ups:
            whole = [k for k in before if not steps[k].get("input_for")]
            ups = [whole[-1] if q else next(k for k in reversed(before) if steps[k]["kind"] in ("freesolv", "reuse", "selection", "compilation") and not steps[k].get("input_for"))]
        g["feeds"] = [dict(step=k, how=_how(g, steps[k], k, bool(inside) or _names(steps[k]["note"], g) or _names(citing, steps[k]) if not inside else True, cause)) for k in sorted(set(ups))]
    for i, g in enumerate(steps):  # a work that several others took the number from
        for lab in filter(None, g.pop("also_for", "").split(";")):
            for k, t in enumerate(steps):
                if k != i and f"{t['work'].split(' ')[0].rstrip(',')} {t['year']}" == lab and k not in [f["step"] for f in g["feeds"]]:
                    g["feeds"].append(dict(step=k, how=_how(g, t, k, True, cause)))
        if "feeds" in g:
            g["feeds"].sort(key=lambda f: f["step"])
    for k, t in enumerate(steps):
        got = {q for g in steps if k in [f["step"] for f in g.get("feeds", [])] for q in ("solubility", "vapor pressure") if q in g["quantity"]}
        # an `inputs` step counts only if its note says that the paper measured the vapor pressure itself
        if got and (t["kind"] == "measurement" or t["kind"] == "inputs" and t["quantity"] == "hydration free energy" and re.search(r"vapor pressure of the solid measured", t["note"])):
            t["own"] = [q for q in ("solubility", "vapor pressure") if q not in got]


def mark_problems(steps: list, cause: str, confidence: str = "") -> None:
    """Say at which step a number went wrong. The note goes on the cited work: the problem is between it and the work that took
    its number. The rules are the same for every molecule:
    1. A work gives a number that differs by more than 0.06 kcal/mol (more than rounding) from the work it took it from, and we read
       that work. Averages and numbers that we converted ourselves don't count.
       The note opens with the cause we found, if there is one, and otherwise says only that the number changed.
    2. A value measured at 20 C was used as if it were for 25 C.
    3. The cited work was read and doesn't contain the number.
    """
    chain = [g for g in steps if g["link"] != "parallel"]
    for taker, g in zip(chain, chain[1:]):
        if g.get("input_for") or g["basis"] != "read":
            continue
        a, b = taker["dg"], g["dg"]
        if g["kind"] == "measurement" and cause.startswith("Value for 20 °C used") and re.search(r"at (20 °C|293 K)", g["printed"]):
            g["problem"] = "This value is for 20 °C, but it was used as if it were for 25 °C."
        elif taker["kind"] == "freesolv" and cause.startswith("The cited paper does not contain"):
            g["problem"] = "FreeSolv cites this work, but its number is not there."
        elif (a is not None and b is not None and abs(a - b) > 0.06 and g["link"] == "documented" and taker["kind"] != "selection"
              and taker["basis"] == "read" and "as we converted it" not in g["printed"] and not cause.startswith("Average") and "averaged in" not in cause):
            who = "FreeSolv" if taker["kind"] == "freesolv" else f"{taker['work']} ({taker['year']})"
            head = "The number changed at this step" if not cause or confidence == "unknown" or cause.startswith("Number changed") else cause if confidence == "shown" else f"Likely cause: {cause[0].lower()}{cause[1:]}"
            g["problem"] = f"{head}. {who} gives {num(a)} kcal/mol, but this work gives {num(b)} for this compound."


def _explain(rec: dict, refs: dict | None = None) -> dict:
    refs = dict(refs or {})
    out = cite(justify(rec), rec, refs)
    return dict(out, references=dict(sorted(refs.items())))


def justify(rec: dict) -> dict:
    fs, c, dec = rec["freesolv"], rec["consensus"], rec["decision"]
    e, ms = fs["expt"], measurements(rec)
    steps, trail, words = lineage(rec)
    stated = abs(fs["d_expt"] - 0.6) > 1e-6
    unc = f"The listed uncertainty, {fs['d_expt']:.2f}, " + ("is " + ("the cited paper's suggested error for transfer from water to hexadecane, not for hydration." if fs["expt_reference"] == "10.1039/P29900000291" else "a stated value.") if stated else "is FreeSolv's placeholder for a missing one, not a measured error.")
    hand = tables()[1].get(rec["mobley_id"], {})
    used = [d for d in rec["determinations"] if d["used"]]
    connect(steps, hand.get("cause", ""))
    mark_problems(steps, hand.get("cause", ""), hand.get("confidence", ""))
    more = inputs_words(steps) if trail == "inputs" else ""
    out = dict(genealogy=steps, trail=trail, genealogy_summary=" ".join(x for x in (words, more, unc) if x))
    mark_ends(steps)
    gap = origin_gap(steps, trail)
    if gap:
        ends = ends_words(steps)
        if ends:
            gap["note"] = ("The number was calculated, not measured. " if gap["status"] == "no_experiment" else gap["note"] + " " if gap["status"] == "not_confirmed" else "") + ends
        out["origin_gap"] = gap
    if dec in PROPOSED:
        out.update(cause=hand.get("cause", ""), cause_confidence=hand.get("confidence", ""), assessment_heading="What is wrong with it")
        k, conf, txt = AUDIT[trail]
        pts = [dict(kind=r["cause"], confidence=r["confidence"], text=r["text"]) for r in hand.get("more", [])]
        if not hand or trail == "no_experiment":  # the other endings are already the subject of the hand-written cause
            pts.append(dict(kind=k, confidence=conf, text=txt))
        lost = [t for t in inputs_trail(steps) if not t["reached"] and not t["likely"]] if trail == "inputs" else []
        if lost:
            pts.append(dict(kind="Part of it can't be checked at the source", confidence="shown", text=" ".join(f"The {t['quantity']} comes from {join([name(x['sources'][0]) for x in t['compiled'] + t['unknown']])}, not from a paper known to have measured it. Its method, conditions and uncertainty are therefore unknown." for t in lost) + " This is a gap in the evidence, not proof that the number is wrong."))
        pts.append(against(rec, steps, trail, ms))
        out.update(shortcomings=pts, measurements=ms, synthesis=synthesis(rec, ms))
        return out
    if dec in ("revised_uncertainty", "confirmed"):
        gap = abs(c["value"] - e)
        a = f"The combined evidence, {num(c['value'])} ± {num(c['sigma'])}, " + (f"is {gap:.2f} kcal/mol from FreeSolv's value, so the value is kept" if gap > .005 else "equals FreeSolv's value, so it is kept")
        a += "." if dec == "confirmed" else " and only its uncertainty changes."
        if rec.get("decision_override"):
            a += " " + re.sub(r"^FreeSolv(?: v0\.52)?'s value is kept: ", "Reason: ", " ".join(rec["decision_override"].split()))
        if hand:
            a += " " + hand["text"]
        _, _, own = origin(rec)
        if own:
            a += f" {join(list(dict.fromkeys(name(d['source']) for d in own)))} may be the original source of FreeSolv's value, so it is not independent support."
        out.update(assessment_heading="Why the value is kept", shortcomings=[dict(kind="Evidence agrees with FreeSolv" if gap <= .1 else "Difference too small or uncertain to act on", confidence="shown", text=a)])
    else:
        r = " ".join(rec["rationale"].split())
        m = re.search(r"(This aldehyde partly|FreeSolv(?: v0\.52)?'s value is kept until).*", r)
        a = m[0] if m else r
        if dec == "insufficient_data":
            a = re.sub(r"^FreeSolv(?: v0\.52)? lists.*?(?=No measured value)", "", r)
        if hand:
            a += " " + hand["text"]
        out.update(assessment_heading="Why it is not settled yet", shortcomings=[dict(kind="Original papers still to be read" if used else "No usable measurement", confidence="shown", text=a)])
    out.update(measurements=ms, synthesis=synthesis(rec, ms) if c and any(m["weight"] is not None for m in ms) else None)
    return out


def explain(rec: dict, refs: dict | None = None) -> dict:
    """The explanation of one record, with what the end of its trail means (rule in completeness.py)."""
    new = _explain(rec, refs)
    from completeness import TRIED, evidence_class, origin_class
    kind = origin_class({**rec, "explanation": new})
    if kind:
        steps = [g for g in new["genealogy"] if g["kind"] != "freesolv" and g["link"] != "parallel"]
        keys = list(dict.fromkeys(k for g in (steps[-1:] if kind == "no_measurement" else [g for g in steps if g["basis"] in ("cited", "guthrie_database")]) for k in g["sources"] if kind == "no_measurement" or k in TRIED))
        who = join([name(k) for k in keys])
        new["references"].update({name(k): k for k in keys})
        new["origin_class"] = kind
        if kind == "no_measurement":
            new["assessment_heading"] = "Why it is not in FreeSolv redux"
            point = dict(kind="No measurement identified", confidence="shown", text=f"The trail was followed to its end, {who}. " + ("The number is an estimate there, not a measurement." if steps[-1]["dead_end"].startswith("Estimated") else "It does not say where the number was measured.") + " We know of no other measurement of this compound. The compound is therefore only in the unsafe database, with its v0.52 value. It can move to FreeSolv redux if a measurement is found.")
            new["shortcomings"] = [point]
        else:
            new["assessment_heading"] = "Why it is not in FreeSolv redux"
            new["shortcomings"].insert(0, dict(kind="Source known but not obtained", confidence="shown", text=f"The trail leads to {who}, which we looked for and could not obtain. That says nothing against the value, but it leaves it unverified, so the compound is only in the unsafe database, with its v0.52 value. The record will be reopened if the paper turns up."))
    new["evidence_class"] = evidence_class({**rec, "explanation": new})
    if new["evidence_class"] != "supported" and not kind:
        new["assessment_heading"] = "Why it is not in FreeSolv redux"
        new["shortcomings"][-1]["text"] += " The compound is therefore only in the unsafe database, with its v0.52 value."
    new = versioned(new, ("references", "sources", "printed"))
    new["shortcomings"] = [dict(x, text=signed(x["text"])) for x in new["shortcomings"]]
    new["genealogy"] = [dict(g, **{k: signed(g[k]) for k in ("note", "problem") if k in g}) for g in new["genealogy"]]
    return dict(new, genealogy_summary=signed(new["genealogy_summary"]))


def share(keys: set) -> None:
    global in_use
    in_use = lambda: keys  # noqa: E731


def update(p: Path) -> int:
    """Rewrite one record if its explanation, status or references changed."""
    from edit_record import save
    rec = yaml.load(p.read_text(), Loader=getattr(yaml, "CSafeLoader", yaml.SafeLoader))
    old = rec
    rec = restyle(rec)
    refs = rec.pop("_refs")
    new = explain(rec, refs)
    status = "draft"  # until the values are written to the database files
    if rec.get("explanation") == new and rec["status"] == status and all(rec.get(k) == old.get(k) for k in STYLED):
        return 0
    rec["status"] = status
    out = {}
    for k, v in rec.items():
        if k != "explanation":
            out[k] = v
        if k == "rationale":
            out["explanation"] = new
    save(out)
    return 1


def main() -> None:
    from concurrent.futures import ProcessPoolExecutor
    # The list of sources is read once here, so no worker reads a record that another is rewriting.
    with ProcessPoolExecutor(4, initializer=share, initargs=(in_use(),)) as pool:
        print(f"{sum(pool.map(update, sorted((CUR / 'molecules').glob('*.yaml')), chunksize=20))} explanations updated")


if __name__ == "__main__":
    main()
