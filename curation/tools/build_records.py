"""Build a draft record for every FreeSolv molecule that does not already have a hand-curated one.

Evidence, in order:
1. values read in the original papers (curation/extractions/freesolv_matches.csv);
2. entries of type M (measured) in Sander (2023), version 5.0.0, matched by InChIKey: verified against that
   compilation only, because the original papers were not read here;
3. only if fewer than two such measurements exist, Sander's type V entries (vapor pressure / solubility), tier B, with
   a shared 0.20 kcal/mol systematic term because these often reuse the same vapor pressures and solubilities.

Rules applied here (the rest are in convert.py and consensus.py):
- One value per paper: several entries from the same paper are replaced by their geometric mean.
- A compilation entry is dropped when the same paper was read directly.
- Outliers: with four or more values, one further than max(0.6, 3.5 x 1.4826 x MAD) kcal/mol from the median is set
  aside as pending; with three, one that is more than 1.0 from two others that agree within 0.4. Nothing is deleted.
- With two values, one read in its paper and one not, that differ by more than 1.0, the unread one is set aside,
  unless the paper that was read uses a method with a known bias (CALIBRATED); then both stay and the disagreement shows.
- Identical type V numbers are taken to be copies: the first is used and the rest are marked as duplicates.
- A change of value needs support from the papers read here: their mean must differ from FreeSolv in the same direction
  by more than 0.1 kcal/mol. Otherwise FreeSolv's value is kept and the record waits for more papers to be read.
- Hiatt (2013) is calibrated against averages from an earlier version of Sander's compilation, so it cannot be the only
  paper supporting a decision.
- A combined value with an uncertainty above 0.6 kcal/mol (FreeSolv's default) never replaces a value.
- Stereochemistry: exact InChIKey match, or the same skeleton when the FreeSolv entry has at most one stereocenter and
  no stereo double bond (a racemate and its enantiomers have the same hydration free energy).
- When two or more papers with sound methods were read, only papers that were read set the value; numbers known only from
  a compilation are kept as a cross-check. This applies whether or not the result agrees with FreeSolv.
- Papers whose method has a known bias (CALIBRATED) have an uncertainty of at least 0.30 kcal/mol.
- FreeSolv's value is kept as supported when the combined value is within 0.1 kcal/mol of it and a paper that was read is
  within 0.2, when two or more papers read put the difference at about 0.1 (mean or median at or below it), when a difference is smaller than the uncertainty of the combined value, or when the sound papers read agree with it within 0.1 and only unread values differ.
- Numbers tabulated in prediction-model papers (MODELING) are set aside once a paper with a measurement was read. This
  applies whether or not the number agrees with FreeSolv.
- Values from thermodynamic cycles (Sander type T) are listed only when there is no measured or vapor pressure/solubility value.
- Aliphatic aldehydes form hydrates in water. Literature values usually include the hydrate, so no value is changed
  without a measured hydration constant. Where constants have been measured (extractions/hydration_constants.csv), every
  value that counts the hydrate is multiplied by 1 + K_h, with K_h at the temperature of the measurement. Values known only
  from a compilation are then left out, because it is not known whether they count the hydrate.
- FreeSolv's value is kept (pending_primary) unless at least one used value was read in its paper or abstract.
- An abstract that prints the number is enough to keep a value. Only a paper read in full can change one.

Usage: python curation/tools/build_records.py SANDER_DIR   (folder holding HscpSI.f90 and henry.bib)
Records whose provenance does not name this script (24 from an earlier pilot) are never overwritten, because they hold
readings that are not in freesolv_matches.csv. Newer readings are added to them, and `settle` decides for them too.
"""
from __future__ import annotations

import csv
import datetime
import json
import math
import re
import statistics
import sys
from pathlib import Path

from collections import Counter, defaultdict

import yaml
from rdkit import Chem

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sander  # noqa: E402
from completeness import good_enough, measured_inputs  # noqa: E402
from consensus import far_outside, low_trust_conflicts  # noqa: E402
from edit_record import refresh, save  # noqa: E402
from explain import name as label  # noqa: E402
from freesolv_io import REPO, corrected_names, read_database, sigma_stated  # noqa: E402

NAMES = corrected_names()

ME = "build_records.py (scripted by an AI agent)"
CUR = REPO / "curation"
TODAY = datetime.datetime.now(datetime.timezone.utc).date().isoformat()
ALDEHYDE = Chem.MolFromSmarts("[CX4,#1][CX3H1,CX3H2]=O")
HYDRATION_H = {"mobley_1967551": -6.44, "mobley_6632459": -5.80, "mobley_1827204": -7.10}  # kcal/mol; Elrod 2021 (Table 1), Kutsuna 2021 (Table 5)
HYDRATION_H_OTHER = -6.4  # mean of the three
# The constant does not depend on the length of a straight chain (Buschmann 1982, as cited in Li 2014), and the measured ones for
# butanal, pentanal and hexanal agree. Heptanal, octanal and nonanal use their pooled constant, with 1.5 times its scatter.
N_ALKANALS = ("mobley_8573194", "mobley_8492526", "mobley_1827204")
LONGER_ALKANALS = ("mobley_7859387", "mobley_4694328", "mobley_1976156")


def hydration_constants() -> dict:
    """{mobley_id: (geometric mean K_h at 25 C, standard deviation of ln K_h, number of measurements)}"""
    found = {}
    with open(CUR / "extractions" / "hydration_constants.csv", newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r["used"] == "y":
                found.setdefault(r["mobley_id"], []).append(math.log(float(r["K_h"])))
    out = {k: (math.exp(statistics.mean(v)), statistics.stdev(v), len(v)) for k, v in found.items()}
    pool = [x for k in N_ALKANALS for x in found[k]]
    for k in LONGER_ALKANALS:
        out[k] = (math.exp(statistics.mean(pool)), 1.5 * statistics.stdev(pool), len(pool))
    return out


K_HYDRATE = hydration_constants()
IONIZABLE = [Chem.MolFromSmarts(s) for s in ("C(=O)[OH]", "[NX3;H2,H1,H0;!$(N-C=[O,S,N]);!$(N-S=O);!$(N-[#6;a])]([CX4])", "[OH]c")]
# Same group as van Ruth 2001, which measured at 37 C and whose values Sander's bulk file lists unchanged at 298 K.
# Papers that cannot justify a change by themselves. Compared with the median of the other measured values for the same
# compounds (not with FreeSolv), Altschuh runs 0.19 and Hiatt 0.15 kcal/mol too negative, and van Ruth 0.25 too positive
# even after correction from 37 C. Hiatt is also calibrated on compiled values. Chao scatters by more than 0.3.
# Van Ruth 2002 also measured at 37 C; Kim's three evaluations of the same vials disagree and its oxygenated compounds
# are 29-79% from other laboratories by its own comparison; Karl's test compound is off by about half; Hansen's own
# temperature fits fail for several compounds.
READ = ("primary", "transcription")  # the paper itself, or its data table as published by NIST (ThermoML)
CALIBRATED = ("hiatt2013determination", "altschuh1999henry", "chao2017henry", "ruth2001interactions",
              "ruth2002lactoglobulin", "ruth2002influence", "kim2014recent", "karl2003dynamic", "hansen1993determination",
              "ji2008henry", "lee2012determination", "ofarrell2010henry")  # Ji 2008 is relative to a benzaldehyde value taken from another paper


def surnames(citation):
    """Author surnames in a citation, to recognise a group that reports the same number twice."""
    head = re.split(r"\.\s+(?=[A-Z][a-z]{2,}[ -])", citation, maxsplit=1)[0]
    return {a.split(",")[0].strip().lower() for a in head.split(";") if "," in a}


def same_number(a, b):
    """Equal to about two significant figures, the precision of most listed values."""
    return a["dg"] is not None and b["dg"] is not None and abs(a["dg"] - b["dg"]) < 0.0035
TEMPERATURE_SUSPECT = "ruth2002"
SAME_DATA = {  # reports of the same data: keep the second, drop the first
    "10.1016/0021-8502(92)90556-B": "10.1007/BF00696639",
    "10.21236/ADA188571": "10.1016/0304-3894(88)85057-X",
}


def load_sources():
    with open(CUR / "sources.csv", newline="") as f:
        text = f.read()
    rows = list(csv.DictReader(text.splitlines()))
    return rows, ("\r\n" if "\r\n" in text else "\n")


# Compounds whose stereochemistry is drawn differently in FreeSolv and Sander, matched by name. Each gets an open question.
UNRESOLVED = {r["mobley_id"]: r["reason"] for r in csv.DictReader((REPO / "curation/extractions/unresolved.csv").open())}
SECONDARY = {  # handbooks, reviews, databases and correlations: they repeat or derive values, so reading them settles nothing
    "duchowicz2020henry", "mackay2006handbook", "mackay1992illustrated", "mackay1993illustrated", "mackay1995illustrated",
    "hsdb2015substances", "cotham1989degradation", "suntio1988critical", "meylan1991contribution", "eastcott1988environmentally", "cabani1981group",
    "shiu1988physical", "burkhard1985henry", "compernolle2014henry", "lide1995handbook", "abraham1984thermodynamics",
    "abraham1994hydrogen", "paasivirta2009environmentally", "govers1998partition", "yaws2003solubility",
    "plyasunov2001semiempirical", "schuurmann2000prediction", "irmann1965einfache", "sacan2005physico", "guthriesolv",
    "dilling1977interphase", "sanders1983chamber", "siebers1994pesticides", "burkhard1981volatilisation", "chiou1980evaporation", "yoshida1983steady", "wauchope1992pesticide", "siebers1996airborne", "khan1980pesticides", "gunther1968reported", "bailey1965herbicides", "glotfelty1987pesticides", "spencer1976literature", "kidd1991agrochemicals", "merck1996index", "mackay1997handbook", "mclachlan1990conceptual", "mackay1981critical", "hine1975structural", "guthrie1991distant", "guthrie1978oxy", "welke1998sorption",
}

DATABASES = {"hsdb2015substances", "mackay2006handbook", "mackay1993illustrated", "mackay1995illustrated", "eastcott1988environmentally"}  # collections of numbers from elsewhere, not measurements
MODELING = {"duchowicz2020henry"}  # prediction-model papers whose tabulated inputs come from elsewhere

NOT_MEASURED = {  # listed by Sander as measurements or cycles, but read and found to quote others
    "10.1021/ie00007a022": "Hwang et al. (1992), but that paper estimated its values, by its own account only to order-of-magnitude accuracy",
    "10.1021/j100154a063": "Bagno et al. (1991), but that paper took its hydration free energies from earlier compilations and measured none",
    "10.5194/acp-21-12141-2021": "Qin et al. (2021), but that paper studied outdoor air particles, and its values for pure water are predictions",
}

BY_NAME = {
    "mobley_5616693": ("menthone", "Sander gives no stereochemistry, so the entry may include isomenthone."),
    "mobley_1417007": ("captan", "Sander gives no stereochemistry; the commercial compound is the cis isomer drawn in FreeSolv."),
    "mobley_5200358": ("aldicarb", "FreeSolv and Sander draw opposite C=N geometry. Which isomer was measured?"),
    "mobley_468867": ("heptachlor", "Sander gives no stereochemistry."),
    "mobley_8117218": ("endrin", "FreeSolv's drawing matches neither endrin nor dieldrin in Sander exactly. Is the drawn structure right?"),
    "mobley_9571888": ("$\\alpha$-endosulfan", "FreeSolv's drawing does not match alpha- or beta-endosulfan in Sander exactly. Is the drawn structure right?"),
    "mobley_9139060": ("{\\it trans}-1,4-dimethylcyclohexane", "FreeSolv does not say which isomer it means; the listed values are for the trans isomer."),
}


def tagged(entry):
    """Copy of an entry whose rows remember where they came from, so that notes can still be found after merging."""
    return dict(entry, rows=[dict(r, cas=entry.get("cas"), row=i) for i, r in enumerate(entry["rows"])])


def sander_entry(V, skel, mol, mid):
    if mid in BY_NAME:
        name = BY_NAME[mid][0]
        key = next(k for k in skel[Chem.MolToInchiKey(mol)[:14]] if V[k]["name"] == name)
        return tagged(V[key]), f"matched by name ({V[key]['cas']}); stereochemistry differs"
    key = Chem.MolToInchiKey(mol)
    centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
    ez = any(b.GetStereo() > Chem.BondStereo.STEREOANY for b in mol.GetBonds())
    if len(centers) == 1 and not ez:
        # racemate and enantiomers are listed separately; deuterated compounds (another stereo layer without a center) are not merged
        same = [k for k in skel.get(key[:14], []) if k.endswith(key[-1]) and not re.search(r"\bd\d*\b|deuter|H_?\d*D", V[k]["name"])]
        if same:
            out = tagged(V[max(same, key=lambda k: len(V[k]["rows"]))])
            out["rows"] = [r for k in same for r in tagged(V[k])["rows"]]
            exact = same == [key]
            return out, "exact structure" if exact else "same skeleton; racemate and enantiomers have equal hydration free energies"
    if key in V:
        return tagged(V[key]), "exact structure"
    same = [k for k in skel.get(key[:14], []) if k.endswith(key[-1])]
    if not centers and not ez and same:
        k = max(same, key=lambda k: len(V[k]["rows"]))
        return tagged(V[k]), "same skeleton"
    return None, None


RATING = {r["key"]: r["rating"] for r in csv.DictReader(open(Path(__file__).resolve().parents[1] / "source_quality.csv", newline=""))}

TRAIL = {}
with open(REPO / "curation/extractions/genealogy.csv", newline="") as _f:
    for _r in csv.DictReader(_f):
        TRAIL.setdefault(_r["mobley_id"], []).append(_r)


def miscopied(mid, fsv, d):
    """True if FreeSolv's number came from the measurement `d` and does not match it: the copying-error rule.

    The trail of FreeSolv's value must end in the paper of `d`, that paper must have been read and be a measurement (not an
    estimate, a selection or one of several inputs), and the result printed there, correctly converted, must differ from
    FreeSolv's value by more than 0.1 kcal/mol and be the value of `d`. Steps after it that only say where that paper took a
    solubility or vapor pressure from don't count. A number that FreeSolv copied correctly does not
    qualify, even if we would calculate the free energy differently.
    """
    rows = [r for r in TRAIL.get(mid, ()) if r["link"] != "parallel"]
    while rows and rows[-1]["kind"] == "inputs" and rows[-1]["input_for"] and any(r["kind"] == "measurement" for r in rows):
        rows.pop()  # where that paper took a solubility or vapor pressure from, which is not where FreeSolv's number came from
    end = rows[-1] if rows else None
    return bool(end and end["kind"] == "measurement" and end["basis"] == "read" and end["source"] == d["source"] and end["dg"]
                and abs(float(end["dg"]) - fsv) > 0.1 and abs(float(end["dg"]) - d["dg"]) <= 0.1)


def trusted(d):
    """A direct measurement or better-understood route, read in its paper, without a known method bias."""
    return d["verification"]["level"] in READ and d["source"] not in CALIBRATED


def outliers(ds):
    vals = [d["dg"] for d in ds]
    if len(vals) >= 4:
        med = statistics.median(vals)
        lim = max(0.6, 3.5 * 1.4826 * statistics.median(abs(v - med) for v in vals))
        return [d for d in ds if abs(d["dg"] - med) > lim]
    if len(vals) == 3:
        for d in ds:
            a, b = (x["dg"] for x in ds if x is not d)
            if abs(a - b) < 0.4 and min(abs(d["dg"] - a), abs(d["dg"] - b)) > 1.0:
                # a direct measurement read in its paper is not dropped in favor of two unread values
                return [] if trusted(d) and not any(trusted(x) for x in ds if x is not d) else [d]
    if len(vals) == 2 and abs(vals[0] - vals[1]) > 1.0:
        unread = [d for d in ds if d["verification"]["level"] == "compilation"]
        if len(unread) == 1 and any(trusted(d) for d in ds):
            return unread
    return []


def settle(rec: dict, dets: list, mid: str) -> tuple[str, bool]:
    """The final checks on a decision, the same for every molecule. Returns why FreeSolv's value must be kept ("" if the
    decision stands) and whether the change corrects a copying error. Sets `decision_override` when FreeSolv's value is supported."""
    unsupported, copied = "", False
    fsv, cv = rec["freesolv"]["expt"], rec["consensus"]
    pv = [d["dg"] for d in dets if d["used"] and d["verification"]["level"] in READ and d["source"] not in CALIBRATED]
    near = [d["dg"] for d in dets if d["used"] and d["verification"]["level"] in READ and d["source"] not in CALIBRATED
            and abs((d.get("inputs") or {}).get("T_K", 298.15) - 298.15) < 5]
    pv = near or pv  # papers that measured near 25 C decide, if there are any
    changes = abs(cv["value"] - fsv) > 0.1
    # an abstract that prints the number is enough to keep a value, but only a paper read in full can change one
    any_read = [d["dg"] for d in dets if d["used"] and d["verification"]["level"] in (*READ, "abstract")]
    agree = ""
    if not changes and any(abs(v - fsv) <= 0.2 for v in any_read) and cv["sigma"] <= 0.6:
        pass  # no change is proposed, and at least one paper that was read agrees with FreeSolv
    elif changes and pv and abs(sum(pv) / len(pv) - fsv) <= 0.1 and abs(statistics.median(pv) - fsv) <= 0.1 and cv["sigma"] <= 0.6:
        agree = "the papers read agree with it within 0.1 kcal/mol, and only values that were not read differ"
    elif changes and pv and abs(cv["value"] - fsv) < cv["sigma"] <= 0.6:
        agree = "the difference is smaller than the uncertainty of the combined value"
    elif not any(d["used"] and d["verification"]["level"] in READ for d in dets):
        unsupported = "no measurement it rests on was read in full, only an abstract"
    elif not pv:
        unsupported = "the only papers read use methods with a known bias (Altschuh 1999, Chao 2017, Hiatt 2013 or van Ruth 2001), so another source is needed"
    elif rec["decision"].startswith("revised_") and cv["sigma"] > 0.6:
        unsupported = ("the measurements disagree too much (combined uncertainty above 0.6 kcal/mol)" if cv["n"] > 1 else "the one usable measurement is too uncertain (above 0.6 kcal/mol)")
    elif rec["decision"] in ("revised_value", "revised_within_uncertainty"):
        delta, own = cv["value"] - fsv, sum(pv) / len(pv) - fsv
        used_now = [d for d in dets if d["used"]]
        own_read = [d for d in used_now if d["verification"]["level"] in READ]
        if own_read and all("a 30% floor is used" in d["reason"] for d in own_read):
            unsupported = "the only measurement read lies outside the range that its own authors call precise"
        elif len(own_read) == 1 and (own_read[0].get("rating") or RATING.get(own_read[0]["source"])) == "4":
            unsupported = "a change would rest on one measurement whose method has the lowest trust rating"
        elif any("adsorption_sigma" in d for d in own_read) and not any("adsorption_sigma" not in d and (d["dg"] - fsv) * math.copysign(1, delta) > 0.1 for d in own_read):
            unsupported = ("only gas stripping supports a change, and stripping makes this compound look too volatile because it "
                           "collects on the surface of the bubbles (Shunthirasingham 2007)")
        elif len(used_now) == 1 and len(own_read) == 1 and miscopied(mid, fsv, own_read[0]):
            copied = True  # FreeSolv's number is this measurement, copied or converted wrongly
        elif len(pv) == 1 and all(d["tier"] in "BC" for d in used_now):
            unsupported = "a change would rest on one indirect measurement"
        elif own * delta <= 0 or abs(own) <= 0.1 or (statistics.median(pv) - fsv) * math.copysign(1, delta) <= 0.1:
            if len(pv) >= 2 and own * delta > 0:
                agree = ("the difference is close to 0.1 kcal/mol, the smallest change that is proposed, and the mean or median "
                         "of the papers read falls below it")
            else:
                unsupported = "the papers read so far do not support a change"
    for d in dets:  # a limit gives no value, but it can rule one out
        if d["reason"].startswith("Not used: a limit") and d["verification"]["level"] in READ:
            # an upper limit on a solubility puts the free energy above dg; an upper limit on a Henry constant puts it below
            over = (d["dg"] - cv["value"]) * (1 if d["inputs"]["kind"] == "vp_solubility" else -1)
            if over > 1.96 * math.hypot(d["sigma"], cv["sigma"]):
                unsupported, agree = "a limit measured in another paper that was read contradicts it", ""
    if not unsupported and not good_enough(dets, mid):
        unsupported, agree = "the only measurement read for it uses a vapor pressure that was estimated, not measured", ""
        if measured_inputs(dets, mid):
            unsupported = "the only paper read for it has the lowest trust rating, which is not enough to confirm or change a value"
    if agree:
        rec["decision"] = "revised_uncertainty"
        rec["decision_override"] = f"FreeSolv's value is kept: {agree}."
    if not unsupported and rec["decision"] in ("revised_value", "revised_within_uncertainty"):
        # would the change survive if every repeated number were a copy?
        kept = []
        for d in sorted((d for d in dets if d["used"]), key=lambda d: d["verification"]["level"] not in READ):
            # two papers that were both read are two measurements, even if their values nearly match
            if not any(same_number(x, d) and not (x["verification"]["level"] in READ and d["verification"]["level"] in READ) for x in kept):
                kept.append(d)
        if len(kept) < sum(d["used"] for d in dets):
            once = statistics.median(d["dg"] for d in kept) - fsv
            if once * (cv["value"] - fsv) <= 0 or abs(once) <= 0.1:
                unsupported = "the change disappears if repeated numbers are counted once, so it may rest on copied values"
    return unsupported, copied


def main(folder: str) -> None:
    V = sander.read_values(Path(folder) / "HscpSI.f90")
    B = sander.read_bib(Path(folder) / "henry.bib")
    skel = {}
    for k in V:
        skel.setdefault(k[:14], []).append(k)
    src, eol = load_sources()
    full = {s["key"] for s in src if s["full_text_read"] == "y"}
    bydoi = {s["doi"].lower(): s["key"] for s in src if s["doi"]}
    tier = {s["key"]: s["tier"] for s in src}
    cite = {s["key"]: s["citation"] for s in src}
    doi_of = {s["key"]: s["doi"] for s in src}
    bycite, new = {}, []

    def key_for(ref):
        if ref in bycite:
            return bycite[ref]
        b = B[ref]
        doi = b.get("doi", "")
        k = bydoi.get(doi.lower()) if doi else None
        k = k or next((x for x, c in cite.items() if c == sander.citation(b)), None)
        k = k or next((s["key"] for s in src if f"bibliography, reference {ref}." in s["notes"]), None)  # citation corrected since
        if not k:
            k = sander.make_key(b, set(tier))
            row = dict(key=k, citation=sander.citation(b), doi=doi, url=f"https://doi.org/{doi}" if doi else "",
                       crossref_verified="n" if doi else "", full_text_read="n", access="not checked", tier="",
                       notes=f"Citation from Sander (2023) bibliography, reference {ref}. Paper not read.")
            new.append(row)
            tier[k], cite[k] = "", row["citation"]
            doi_of[k] = row["doi"]
            if doi:
                bydoi[doi.lower()] = k
        bycite[ref] = k
        return k

    read = {}
    with open(CUR / "extractions/freesolv_matches.csv", newline="") as f:
        for r in csv.DictReader(f):
            read.setdefault(r["mobley_id"], []).append(r)
    with open(CUR / "extractions/second_readings.csv", newline="") as f:  # papers whose numbers were read a second time, independently
        SECOND = {r["source"]: r["second_reading_date"] for r in csv.DictReader(f)}
    notes = {}
    with open(CUR / "extractions/sander2023_notes.csv", newline="") as f:
        for r in csv.DictReader(f):
            notes[r["cas"], int(r["row"])] = r
    guthrie_t = {}
    with open(CUR / "extractions/guthrie_temperatures.csv", newline="") as f:
        for r in csv.DictReader(f):
            guthrie_t[r["mobley_id"], r["source"]] = float(r["T_K"])
    _, db = read_database()
    n = 0
    for mid, e in db.items():
        path = CUR / "molecules" / f"{mid}.yaml"
        if path.exists() and ME not in yaml.load(path.read_text(), Loader=getattr(yaml, "CSafeLoader", yaml.SafeLoader))["provenance"]["researched_by"]:
            continue
        mol = Chem.MolFromSmiles(e["smiles"])
        dets, flags, questions = [], [], []

        def add(**d):
            d = {"id": f"d{len(dets) + 1}", **d}
            dets.append(d)
            return d

        for r in read.get(mid, []):
            use = r["use"]
            counts_hydrate = use == "hydrate" and mid in K_HYDRATE and r["source"] != "strekowski2005henry"  # its authors report no hydrate
            if counts_hydrate:
                use = "y"
            reason = {"y": ("Data table as published by NIST (ThermoML); the paper was also read." if r["source"] in full else "Data table read as published by NIST (ThermoML); the paper itself was not read.") if r["location"].startswith("ThermoML") else "Read in the paper.", "limit": "Not used: a limit, not a value.", "physical": "Not used.",
                      "hydrate": "Not used without a hydration constant.", "temperature": "Not used until corrected to 25 C.", "estimate": "Not used: an estimate, not a measurement.", "quoted": "Not used: quoted from another paper, not measured in this one.", "pending": "Not used."}[use]
            tml = r["location"].startswith("ThermoML")
            sds = r["location"].startswith("IUPAC data sheet")  # the paper's numbers as reprinted in a Solubility Data Series sheet
            if sds and use == "y" and r["source"] not in full:
                reason = "Read in an IUPAC Solubility Data Series sheet; the paper itself was not read."
            gut = r["source"] == "guthriesolv" or r["location"].startswith("quoted from GuthrieSolv")
            abst = r["location"].startswith("Abstract") and r["source"] not in full
            if abst and use == "y":
                reason = "Read in the abstract; the paper itself was not read."
            if gut and use == "y":
                reason = "Original papers not read; numbers taken from GuthrieSolv."
            cited = r["location"].endswith("(from cited data)")
            if cited and use == "y":
                reason = "Worked out in this paper from a solubility and a vapor pressure measured by others, whose papers were not read."
            quoted = {"Welke 1998": "welke1998sorption", "Solubility by": "rytting1978thermodynamic"}.get(r["location"][:10 if r["location"].startswith("Welke") else 13])
            inputs = json.loads(r["inputs"])
            if counts_hydrate:
                t_h = float(inputs.get("T_K", 298.15))
                k_h = K_HYDRATE[mid][0] * math.exp(HYDRATION_H.get(mid, HYDRATION_H_OTHER) / 0.0019872 * (1 / 298.15 - 1 / t_h))
                inputs["hydrate"] = dict(K_h=float(f"{k_h:.3g}"))
                reason += f" It counts the hydrate, so it was corrected to the free aldehyde with a hydration constant of {k_h:.2g} at {t_h - 273.15:.0f} C."
            if r["source"] in CALIBRATED:  # 0.5 in ln K is 0.30 kcal/mol, the size of the offsets seen for these methods
                inputs["compiler_rel_sigma"] = max(0.5, inputs.get("compiler_rel_sigma", 0))
            d = add(source=r["source"], via=quoted, location=r["location"],
                    method="dg_solution" if inputs["kind"] == "dg" else {"A": "direct_partition", "B": "vp_solubility"}.get(r["tier"], "other_cycle"), tier=r["tier"],
                    reported=r["reported"], inputs=inputs, dg=0.0, sigma=1.0, used=use == "y",
                    reason=f"{reason} {r['note']}".strip(), duplicate_of=None,
                    verification=dict(status="verified", level="compilation" if gut or cited else "transcription" if (tml or sds) and r["source"] not in full else "compilation" if quoted == "welke1998sorption" else "abstract" if abst else "primary",
                                      by="scripted read of the compilation file" if gut else "scripted read of the NIST file, then compared with the tables in the paper" if tml and r["source"] in full else "scripted read of the NIST file" if tml else "read from the text of the data sheet, then compared with the page image" if sds else "read from the page image, then checked by script against the text of the PDF" if r["source"] in ("tabai1997activity", "wolfenden1983affinities") else "copied from the abstract on the publisher's page" if abst else "two independent readings (AI agents)" if r["source"] in SECOND or quoted else "one reading (AI agent); second reading pending", date=SECOND.get(r["source"], "2026-12-29" if r["source"] in ("santl1994experimental",) else "2026-12-28"),
                                      note="See the papers named in the reported value." if gut else "See extractions/thermoml2020.csv." if tml else "See the IUPAC data sheet named in the location." if sds else f"See extractions/{quoted or r['source']}.csv."))
            if use != "y":
                d["exclusion"] = "superseded" if use == "quoted" else use if use in ("physical", "estimate") else "pending"
        have = {d["source"] for d in dets}
        entry, how = sander_entry(V, skel, mol, mid)
        if entry and mid in BY_NAME:
            questions.append(BY_NAME[mid][1])
        groups = {"M": {}, "V": {}, "T": {}}
        for r in (entry or {"rows": []})["rows"]:
            r["note"] = notes.get((r["cas"], r["row"]))
            if r["type"] in groups:
                groups[r["type"]].setdefault(key_for(r["ref"]), []).append(r)
        for doi in NOT_MEASURED:
            for g in groups.values():
                if g.pop(bydoi.get(doi), None):
                    questions.append(f"Sander also lists {NOT_MEASURED[doi]}, so it is not counted.")
        present = {bycite.get(r["ref"]) for r in (entry or {"rows": []})["rows"]}
        for old, keep in SAME_DATA.items():
            o, k = bydoi.get(old.lower()), bydoi.get(keep.lower())
            if o in groups["M"] and k in present:
                groups["M"].pop(o)

        def add_sander(kind, k, rows):
            fresh = [r for r in rows if not (r["note"] and r["note"]["seawater"])]
            sea, rows = not fresh, fresh or rows
            temps = [float(r["note"]["T_K"]) if r["note"] and r["note"]["T_K"] else 298.15 for r in rows]
            t_k = min(temps, key=lambda t: abs(t - 298.15))
            t_k = 298.15 if abs(t_k - 298.15) < 0.5 else t_k
            rows = [r for r, t in zip(rows, temps) if abs(t - t_k) < 0.5]
            says = "Sander's web page"
            if t_k == 298.15 and kind == "M" and (mid, k) in guthrie_t:  # Sander lists the value without its temperature
                t_k, says = guthrie_t[mid, k], "Guthrie's database"
            h = math.exp(sum(math.log(r["H"]) for r in rows) / len(rows))
            inp = dict(kind="henry", form="Hcp_mol_m3_Pa", value=float(f"{h:.3g}"), T_K=t_k)
            all_slopes = [r["slope"] for r in entry["rows"] if r["slope"] is not None and r["type"] in "LMV"]
            how_t = ""
            if t_k != 298.15:
                if all_slopes:
                    inp["dlnH_dinvT_K"] = statistics.median(all_slopes)
                    how_t = f" Measured at {t_k:.0f} K according to {says}; corrected with the median of {len(all_slopes)} listed temperature slopes ({inp['dlnH_dinvT_K']:.0f} K)."
                else:
                    how_t = f" Measured at {t_k:.0f} K according to {says}; corrected with a generic entropy of hydration."
            t = "B" if kind == "V" else "C" if kind == "T" else tier.get(k) if tier.get(k) in ("A", "C") else "A"
            method = "vp_solubility" if kind == "V" else "other_cycle" if t == "C" else "direct_partition"
            slopes = [r["slope"] for r in rows if r["slope"] is not None]
            add(source=k, via="sander2023compilation", location=f"Sander (2023) v5.0.0 bulk file, type {kind}, {how}",
                method=method, tier=t,
                reported="Hscp = " + " and ".join(r["text"] for r in rows) + f" mol/(m3 Pa) at {t_k:g} K"
                         + (f", temperature slope {slopes[0]:.0f} K" if slopes else ""),
                inputs=inp, dg=0.0, sigma=1.0, used=True,
                reason=("Measured value listed by Sander" if kind == "M" else "Free energy of hydration from a thermodynamic cycle, listed by Sander" if kind == "T" else "Vapor pressure divided by solubility, listed by Sander")
                       + ("; we read that paper, but have not matched this number to one in it." if k in full else "; the original paper was not read.")
                       + (" Geometric mean of several entries from the same paper." if len(rows) > 1 else "") + how_t,
                duplicate_of=None,
                verification=dict(status="verified", level="compilation", by="scripted read of the bulk file", date=TODAY))
            far = abs(t_k - 298.15) > 20
            if sea or far:
                dets[-1].update(used=False, exclusion="physical" if sea else "pending",
                                reason=dets[-1]["reason"] + (" Not used: measured in seawater." if sea else " Not used: too far from 25 C."))

        for k, rows in groups["M"].items():
            if k not in have:
                add_sander("M", k, rows)
            if TEMPERATURE_SUSPECT in k and k not in have:
                dets[-1].update(used=False, exclusion="pending",
                                reason=dets[-1]["reason"] + " Not used: the same group's 2001 paper measured at 37 C, not 25 C, so the temperature must be checked first.")
            if tier.get(k) in ("D", "E") and k not in have:
                d = dets[-1]
                d.update(tier="D", method="compiled", used=False, exclusion="superseded",
                         reason="Listed as measured by Sander, but earlier curation found this source reports derived values.")
        sound = {d["source"] for d in dets if d["used"] and trusted(d)}
        read_any = any(d["used"] and d["verification"]["level"] in ("primary", "transcription", "abstract") for d in dets)
        if len(sound) >= 2:
            # applies whether or not the result agrees with FreeSolv
            for d in dets:
                if d["used"] and d["verification"]["level"] == "compilation":
                    d.update(used=False, exclusion="pending", reason=d["reason"] + f" Kept as a cross-check only: {len(sound)} papers with sound methods were read, and they set the value.")
        vp = sum(d["used"] for d in dets) < 2
        if vp:
            for k, rows in groups["V"].items():
                if k not in have:
                    add_sander("V", k, rows)
                    if tier.get(k, "").strip().upper().startswith("E"):  # sources.csv: the paper predicts its values
                        dets[-1].update(used=False, exclusion="estimate", reason=dets[-1]["reason"] + " Not used: this source predicts the value from correlations or a model, so it is an estimate and not a measurement.")
                    if k in MODELING and read_any:
                        dets[-1].update(used=False, exclusion="superseded", reason=dets[-1]["reason"] + " Not used: this paper builds a prediction model on numbers collected from elsewhere, and a paper with a measurement was read.")
                    if k in DATABASES and read_any:
                        dets[-1].update(used=False, exclusion="superseded", reason=dets[-1]["reason"] + " Not used: this is a database, handbook or review that lists or calculates constants from other work, and a paper with a measurement was read.")
            first = {}
            for d in dets:
                if d["tier"] == "B" and d["used"] and "value" in d["inputs"]:
                    v = d["inputs"]["value"]
                    if v in first:
                        d.update(used=False, exclusion="duplicate", duplicate_of=first[v])
                        d["reason"] += " Same number as another entry, so taken to be the same data."
                    else:
                        first[v] = d["id"]
        if read_any:  # a compilation repeats other work, possibly the very paper that was read, so it is not a second measurement
            read_dg = {d["dg"]: d["id"] for d in dets if d["used"] and d["verification"]["level"] in ("primary", "transcription", "abstract")}
            for d in dets:
                if d["used"] and d["verification"]["level"] == "compilation" and d["source"] in SECONDARY:
                    if d["source"] != "guthriesolv":
                        d.update(used=False, exclusion="superseded", reason=d["reason"] + " Not used: this is a compilation or a paper that quotes others, and a paper with a measurement was read. Its number may come from that same measurement.")
                    elif d["dg"] in read_dg:
                        d.update(used=False, exclusion="duplicate", duplicate_of=read_dg[d["dg"]], reason=d["reason"] + " Same data as the paper that was read.")
        if not any(d["used"] for d in dets):
            for k, rows in groups["T"].items():
                if k not in have:
                    add_sander("T", k, rows)
        rec = dict(mobley_id=mid, iupac=NAMES[mid]["name"] if mid in NAMES else e["iupac"], smiles=e["smiles"], status="draft", cas=(entry or {}).get("cas") or None,
                   freesolv=dict(expt=float(e["expt"]), d_expt=float(e["d_expt"]), expt_reference=e["expt_reference"],
                                 traced_to=None),
                   determinations=dets, consensus=None, decision="insufficient_data", flags=flags, rationale="",
                   open_questions=questions, provenance=dict(researched_by=ME, date=TODAY))
        if vp and any(d["tier"] == "B" for d in dets):
            rec["systematic"] = [dict(name="shared vapor pressures and solubilities", sigma=0.2,
                                      reason="Type V values often reuse the same handbook data, so they are not fully independent.")]
        if mid in K_HYDRATE:
            k_h, sd, n_h = K_HYDRATE[mid]
            for d in dets:
                if d["used"] and d["verification"]["level"] not in ("primary", "transcription", "abstract"):
                    d["used"], d["exclusion"] = False, "pending"
                    d["reason"] += " Left out: the paper was not read, so it is not known whether the value counts the hydrate."
            rec["systematic"] = [dict(name="shared hydration constant", sigma=round(0.5925 * sd * k_h / (1 + k_h), 3),
                                      reason=(f"No constant has been measured for this aldehyde. All values were corrected with {k_h:.2g}, the mean of {n_h} measurements on butanal, pentanal and hexanal, because the constant does not depend on the chain length. One and a half times their scatter was used."
                                              if mid in LONGER_ALKANALS else f"All values were corrected with one hydration constant, {k_h:.2g}, the geometric mean of {n_h} measurements that scatter by about {100 * sd:.0f}%."))]
        refresh(rec)
        out = outliers([d for d in dets if d["used"]])
        for d in out:
            d["used"], d["exclusion"] = False, "pending"
            d["reason"] += " Set aside: it lies far from the other measurements, and the cause is not known."
        outside = {d["id"] for d in far_outside(dets)}
        for d in low_trust_conflicts(dets):
            d["used"], d["exclusion"] = False, "low_trust"
            d["reason"] += (" Left out: its method has the lowest trust rating, and it disagrees with every better documented measurement, by more than they disagree with one another."
                            if d["id"] in outside else " Left out: its method has the lowest trust rating, and it disagrees with at least two better documented measurements that agree with one another.")
        # the same group reporting the same number again is one measurement (Pontolillo & Eganhouse 2001)
        live = sorted((d for d in dets if d["used"]), key=lambda d: d["verification"]["level"] not in READ)
        for n1, d in enumerate(live):
            twin = next((x for x in live[:n1] if x["used"] and same_number(x, d) and surnames(cite[x["source"]]) & surnames(cite[d["source"]])), None)
            if twin and d["verification"]["level"] not in READ:
                d.update(used=False, exclusion="duplicate", duplicate_of=twin["id"])
                d["reason"] += " Same number from the same authors as another entry, so taken to be the same data."
        rec["decision"] = refresh(rec)
        aldehyde = mol.HasSubstructMatch(ALDEHYDE) and mid not in K_HYDRATE
        if mid in K_HYDRATE:
            flags.append("hydrates")
        if aldehyde:
            flags.append("hydrates")
            questions.append("Literature values probably include the hydrate. A sourced hydration constant is needed to correct them.")
            if rec["decision"] not in ("insufficient_data", "pending_primary"):
                rec["decision"] = "pending_primary"
                rec["decision_override"] = "The values include the hydrated form and have not been corrected, so FreeSolv's value is kept."
        unsupported, copied = "", False
        if not aldehyde and rec["decision"] not in ("insufficient_data", "pending_primary"):
            unsupported, copied = settle(rec, dets, mid)
            fsv, cv = rec["freesolv"]["expt"], rec["consensus"]
            ps = [] if vp else [(k, rows) for k, rows in groups["V"].items() if k not in have and not tier.get(k, "").strip().upper().startswith("E")]
            if not unsupported and rec["decision"] in ("revised_value", "revised_within_uncertainty") and len(ps) >= 2 and len(sound) < 3:
                # cross-check against vapor pressure / solubility values, which are not used in the combined value
                start = len(dets)
                for k, rows in ps:
                    add_sander("V", k, rows)
                refresh(rec)
                once = []  # the same number in several compilations is one value
                for d in dets[start:]:
                    if d["dg"] is not None and not any(same_number(x, d) for x in once):
                        once.append(d)
                mid_ps = statistics.median(d["dg"] for d in once)
                if abs(mid_ps - cv["value"]) > 0.5 and abs(mid_ps - fsv) < abs(mid_ps - cv["value"]):
                    unsupported = (f"{len(once)} different vapor pressure/solubility values (median {mid_ps:.2f}) agree better with FreeSolv "
                                   "than with the measurements used, and the conflict is not explained")
                    for d in dets[start:]:
                        d.update(used=False, exclusion="pending", reason=d["reason"] + " Not used: kept as a cross-check that conflicts with the measurements used.")
                    decision = rec["decision"]
                    refresh(rec)
                    rec["decision"] = decision
                    questions.append("Direct measurements and vapor pressure/solubility values disagree by more than 0.5 kcal/mol. Which is right?")
                else:
                    del dets[start:]
                    decision = rec["decision"]
                    refresh(rec)
                    rec["decision"] = decision
            if unsupported:
                rec["decision"] = "pending_primary"
                rec["decision_override"] = f"FreeSolv's value is kept: {unsupported}."
        if any(mol.HasSubstructMatch(q) for q in IONIZABLE):
            flags.append("ionizable")
        c, fs, used = rec["consensus"], rec["freesolv"], [d for d in dets if d["used"]]
        txt = f"FreeSolv lists {fs['expt']:.2f} kcal/mol" + ("" if sigma_stated(fs["d_expt"]) else " with a placeholder uncertainty") + ". "
        if c is None:
            txt += "No measured value that can be used was found in the papers read so far or in Sander (2023), so FreeSolv's value is kept."
            txt += " " + UNRESOLVED.get(rec["mobley_id"], "")
        else:
            prim = [d for d in used if d["verification"]["level"] in READ]
            kind = "vapor pressure/solubility values" if all(d["tier"] == "B" for d in used) else "measurements"
            txt += f"{len(used)} {kind if len(used) > 1 else kind[:-1]} " + ("were" if len(used) > 1 else "was") + " used"
            how = defaultdict(list)  # say where each number was read: the paper, its abstract, or a transcription of it
            for d in prim:
                how["in the abstract" if d["verification"]["level"] == "abstract" else "in the original paper" if d["verification"]["level"] == "primary"
                    else "in an IUPAC data sheet" if str(d.get("location", "")).startswith("IUPAC data sheet") else "in a NIST data file"].append(label(d["source"]))
            say = []
            for h, ns in how.items():
                k = Counter(ns)
                say.append(f"{len(ns)} {'of them ' if not say else ''}read {h} ({', '.join(n + (f', {v} values' if v > 1 else '') for n, v in k.items())})")
            txt += ", " + " and ".join(say) if say else ", none of them read in the original paper"
            if len(used) > 1:
                txt += f". They range from {min(d['dg'] for d in used):.2f} to {max(d['dg'] for d in used):.2f} kcal/mol"
            txt += f". The combined value is {c['value']:.2f} ± {c['sigma']:.2f} kcal/mol. "
            if out:
                txt += f"{len(out)} value{'s' if len(out) > 1 else ''} far from the rest {'were' if len(out) > 1 else 'was'} set aside. "
            if aldehyde:
                txt += "This aldehyde partly forms a hydrate in water, so the measured values are probably too negative for the molecule FreeSolv describes. "
            if mid in K_HYDRATE:
                txt += (f"This aldehyde partly forms a hydrate in water, and most papers report the total. The values were corrected to the free aldehyde with a hydration constant of {K_HYDRATE[mid][0]:.2g}, "
                        f"the mean of {K_HYDRATE[mid][2]} measurements{' on butanal, pentanal and hexanal, because none was found for this aldehyde and the constant does not depend on chain length' if mid in LONGER_ALKANALS else ''}. ")
            if copied and rec["decision"] in ("revised_value", "revised_within_uncertainty"):
                txt += ("The new value rests on this one measurement. FreeSolv's number came from the same paper but does not match it, "
                        "so the copying error is corrected. ")
            if rec["decision"] == "pending_primary":
                txt += "FreeSolv's value is kept until " + (f"more of the original papers are read, because {unsupported}." if unsupported
                                                             else "a hydration constant is found." if rec.get("decision_override") else "an original paper is read.")
                unread = sorted({d["source"] for d in used if d["verification"]["level"] == "compilation"})
                name = lambda k: cite[k].split(",")[0].split(";")[0] + " " + "".join(ch for ch in k if ch.isdigit())[:4] + (f" ({doi_of[k]})" if doi_of.get(k) else "")
                direct, second = [k for k in unread if k not in SECONDARY], [k for k in unread if k in SECONDARY]
                known = [k for k in direct if k in full]; direct = [k for k in direct if k not in full]
                if known:
                    txt += f" {', '.join(label(k) for k in known)} {'was' if len(known) == 1 else 'were'} read, but we found no measurement of this compound there that we could use at 25 °C, so another paper is needed."
                if direct:
                    txt += f" Papers to read next: {', '.join(label(k) for k in direct)}."
                elif second:
                    txt += (f" The unread values come only from reviews, handbooks, databases or papers quoting others ({', '.join(label(k) for k in second)}), which repeat or"
                            " derive numbers from other work, so the original measurements have to be identified first.")
                gap = abs(c["value"] - fs["expt"])
                if not unsupported and not aldehyde:
                    txt += (" The values found so far agree with FreeSolv within 0.2 kcal/mol." if gap <= 0.2 else
                            f" The values found so far differ from FreeSolv by {gap:.2f} kcal/mol, so this one deserves priority." if gap > 0.5 else "")
        rec["rationale"] = txt.strip()
        save(rec)
        n += 1
    src += new
    src.sort(key=lambda s: s["key"])
    with open(CUR / "sources.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(src[0]), lineterminator=eol)
        w.writeheader()
        w.writerows(src)
    print(f"{n} records written, {len(new)} sources added")


if __name__ == "__main__":
    main(sys.argv[1])
