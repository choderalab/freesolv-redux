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
- With two values, one read in its paper and one not, that differ by more than 1.0, the unread one is set aside.
- Identical type V numbers are taken to be copies: the first is used and the rest are marked as duplicates.
- A change of value needs support from the papers read here: their mean must differ from FreeSolv in the same direction
  by more than 0.1 kcal/mol. Otherwise FreeSolv's value is kept and the record waits for more papers to be read.
- Hiatt (2013) is calibrated against averages from an earlier version of Sander's compilation, so it cannot be the only
  paper supporting a decision.
- A combined value with an uncertainty above 0.6 kcal/mol (FreeSolv's default) never replaces a value.
- Stereochemistry: exact InChIKey match, or the same skeleton when the FreeSolv entry has at most one stereocenter and
  no stereo double bond (a racemate and its enantiomers have the same hydration free energy).
- Aliphatic aldehydes form hydrates in water. Literature values usually include the hydrate, so no value is changed
  without a sourced hydration constant.
- FreeSolv's value is kept (pending_primary) unless at least one used value was read in its paper or abstract.

Usage: python curation/tools/build_records.py SANDER_DIR   (folder holding HscpSI.f90 and henry.bib)
Records whose provenance does not name this script are never overwritten.
"""
from __future__ import annotations

import csv
import datetime
import json
import math
import statistics
import sys
from pathlib import Path

import yaml
from rdkit import Chem

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sander  # noqa: E402
from edit_record import refresh, save  # noqa: E402
from freesolv_io import REPO, read_database, sigma_stated  # noqa: E402

ME = "build_records.py (scripted by an AI agent)"
CUR = REPO / "curation"
TODAY = datetime.datetime.now(datetime.timezone.utc).date().isoformat()
ALDEHYDE = Chem.MolFromSmarts("[CX4,#1][CX3H1,CX3H2]=O")
IONIZABLE = [Chem.MolFromSmarts(s) for s in ("C(=O)[OH]", "[NX3;H2,H1,H0;!$(N-C=[O,S,N]);!$(N-S=O);!$(N-[#6;a])]([CX4])", "[OH]c")]
# Same group as van Ruth 2001, which measured at 37 C and whose values Sander's bulk file lists unchanged at 298 K.
CALIBRATED = ("hiatt2013determination",)
TEMPERATURE_SUSPECT = "ruth2002"
SAME_DATA = {  # reports of the same data: keep the second, drop the first
    "10.21236/ADA188571": "10.1016/0304-3894(88)85057-X",
}


def load_sources():
    with open(CUR / "sources.csv", newline="") as f:
        text = f.read()
    rows = list(csv.DictReader(text.splitlines()))
    return rows, ("\r\n" if "\r\n" in text else "\n")


def sander_entry(V, skel, mol):
    key = Chem.MolToInchiKey(mol)
    if key in V:
        return V[key], "exact structure"
    centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
    ez = any(b.GetStereo() > Chem.BondStereo.STEREOANY for b in mol.GetBonds())
    same = [k for k in skel.get(key[:14], []) if k.endswith(key[-1])]
    if len(centers) <= 1 and not ez and same:
        k = max(same, key=lambda k: len(V[k]["rows"]))
        return V[k], "same skeleton; racemate and enantiomers have equal hydration free energies"
    return None, None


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
                return [d]
    if len(vals) == 2 and abs(vals[0] - vals[1]) > 1.0:
        unread = [d for d in ds if d["verification"]["level"] == "compilation"]
        if len(unread) == 1:
            return unread
    return []


def main(folder: str) -> None:
    V = sander.read_values(Path(folder) / "HscpSI.f90")
    B = sander.read_bib(Path(folder) / "henry.bib")
    skel = {}
    for k in V:
        skel.setdefault(k[:14], []).append(k)
    src, eol = load_sources()
    bydoi = {s["doi"].lower(): s["key"] for s in src if s["doi"]}
    tier = {s["key"]: s["tier"] for s in src}
    cite = {s["key"]: s["citation"] for s in src}
    bycite, new = {}, []

    def key_for(ref):
        if ref in bycite:
            return bycite[ref]
        b = B[ref]
        doi = b.get("doi", "")
        k = bydoi.get(doi.lower()) if doi else None
        k = k or next((x for x, c in cite.items() if c == sander.citation(b)), None)
        if not k:
            k = sander.make_key(b, set(tier))
            row = dict(key=k, citation=sander.citation(b), doi=doi, url=f"https://doi.org/{doi}" if doi else "",
                       crossref_verified="n" if doi else "", full_text_read="n", access="not checked", tier="",
                       notes=f"Citation from Sander (2023) bibliography, reference {ref}. Paper not read.")
            new.append(row)
            tier[k], cite[k] = "", row["citation"]
            if doi:
                bydoi[doi.lower()] = k
        bycite[ref] = k
        return k

    read = {}
    with open(CUR / "extractions/freesolv_matches.csv", newline="") as f:
        for r in csv.DictReader(f):
            read.setdefault(r["mobley_id"], []).append(r)
    _, db = read_database()
    n = 0
    for mid, e in db.items():
        path = CUR / "molecules" / f"{mid}.yaml"
        if path.exists() and ME not in yaml.safe_load(path.read_text())["provenance"]["researched_by"]:
            continue
        mol = Chem.MolFromSmiles(e["smiles"])
        dets, flags, questions = [], [], []

        def add(**d):
            d = {"id": f"d{len(dets) + 1}", **d}
            dets.append(d)
            return d

        for r in read.get(mid, []):
            use = r["use"]
            reason = {"y": "Read in the paper.", "limit": "Not used: a limit, not a value.", "physical": "Not used.",
                      "hydrate": "Not used without a hydration constant.", "temperature": "Not used until corrected to 25 C."}[use]
            d = add(source=r["source"], via=None, location=r["location"],
                    method="direct_partition" if r["tier"] == "A" else "other_cycle", tier=r["tier"],
                    reported=r["reported"], inputs=json.loads(r["inputs"]), dg=0.0, sigma=1.0, used=use == "y",
                    reason=f"{reason} {r['note']}".strip(), duplicate_of=None,
                    verification=dict(status="verified", level="primary", by="two independent readings (AI agents)",
                                      date="2026-12-28", note=f"See extractions/{r['source']}.csv."))
            if use != "y":
                d["exclusion"] = "physical" if use == "physical" else "pending"
        have = {d["source"] for d in dets}
        entry, how = sander_entry(V, skel, mol)
        groups = {"M": {}, "V": {}}
        for r in (entry or {"rows": []})["rows"]:
            if r["type"] in groups:
                groups[r["type"]].setdefault(key_for(r["ref"]), []).append(r)
        present = {bycite.get(r["ref"]) for r in (entry or {"rows": []})["rows"]}
        for old, keep in SAME_DATA.items():
            o, k = bydoi.get(old.lower()), bydoi.get(keep.lower())
            if o in groups["M"] and k in present:
                groups["M"].pop(o)

        def add_sander(kind, k, rows):
            h = math.exp(sum(math.log(r["H"]) for r in rows) / len(rows))
            inp = dict(kind="henry", form="Hcp_mol_m3_Pa", value=float(f"{h:.3g}"), T_K=298.15)
            t = "B" if kind == "V" else tier.get(k) if tier.get(k) in ("A", "C") else "A"
            method = "vp_solubility" if kind == "V" else "other_cycle" if t == "C" else "direct_partition"
            slopes = [r["slope"] for r in rows if r["slope"] is not None]
            add(source=k, via="sander2023compilation", location=f"Sander (2023) v5.0.0 bulk file, type {kind}, {how}",
                method=method, tier=t,
                reported="Hscp = " + " and ".join(r["text"] for r in rows) + " mol/(m3 Pa) at 298.15 K"
                         + (f", temperature slope {slopes[0]:.0f} K" if slopes else ""),
                inputs=inp, dg=0.0, sigma=1.0, used=True,
                reason=("Measured value listed by Sander" if kind == "M" else "Vapor pressure divided by solubility, listed by Sander")
                       + "; the original paper was not read."
                       + (" Geometric mean of several entries from the same paper." if len(rows) > 1 else ""),
                duplicate_of=None,
                verification=dict(status="verified", level="compilation", by="scripted read of the bulk file", date=TODAY))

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
        vp = sum(d["used"] for d in dets) < 2
        if vp:
            for k, rows in groups["V"].items():
                if k not in have:
                    add_sander("V", k, rows)
            first = {}
            for d in dets:
                if d["tier"] == "B" and d["used"]:
                    v = d["inputs"]["value"]
                    if v in first:
                        d.update(used=False, exclusion="duplicate", duplicate_of=first[v])
                        d["reason"] += " Same number as another entry, so taken to be the same data."
                    else:
                        first[v] = d["id"]
        rec = dict(mobley_id=mid, iupac=e["iupac"], smiles=e["smiles"], status="draft", cas=(entry or {}).get("cas") or None,
                   freesolv=dict(expt=float(e["expt"]), d_expt=float(e["d_expt"]), expt_reference=e["expt_reference"],
                                 traced_to=None),
                   determinations=dets, consensus=None, decision="insufficient_data", flags=flags, rationale="",
                   open_questions=questions, provenance=dict(researched_by=ME, date=TODAY))
        if vp and any(d["tier"] == "B" for d in dets):
            rec["systematic"] = [dict(name="shared vapor pressures and solubilities", sigma=0.2,
                                      reason="Type V values often reuse the same handbook data, so they are not fully independent.")]
        refresh(rec)
        out = outliers([d for d in dets if d["used"]])
        for d in out:
            d["used"], d["exclusion"] = False, "pending"
            d["reason"] += " Set aside: it lies far from the other measurements, and the cause is not known."
        rec["decision"] = refresh(rec)
        aldehyde = mol.HasSubstructMatch(ALDEHYDE)
        if aldehyde:
            flags.append("hydrates")
            questions.append("Literature values probably include the hydrate. A sourced hydration constant is needed to correct them.")
            if rec["decision"] not in ("insufficient_data", "pending_primary"):
                rec["decision"] = "pending_primary"
                rec["decision_override"] = "The values include the hydrated form and have not been corrected, so FreeSolv's value is kept."
        unsupported = ""
        if not aldehyde and rec["decision"] not in ("insufficient_data", "pending_primary"):
            fsv, cv = rec["freesolv"]["expt"], rec["consensus"]
            pv = [d["dg"] for d in dets if d["used"] and d["verification"]["level"] == "primary" and d["source"] not in CALIBRATED]
            if not pv:
                unsupported = "the only paper read is calibrated against compiled values, so it is not independent support"
            elif rec["decision"].startswith("revised_") and cv["sigma"] > 0.6:
                unsupported = "the measurements disagree too much (combined uncertainty above 0.6 kcal/mol)"
            elif rec["decision"] in ("revised_value", "revised_within_uncertainty"):
                delta, own = cv["value"] - fsv, sum(pv) / len(pv) - fsv
                used_now = [d for d in dets if d["used"]]
                if len(used_now) == 1 and used_now[0]["tier"] == "C":
                    unsupported = "a change would rest on one indirect measurement"
                elif own * delta <= 0 or abs(own) <= 0.1:
                    unsupported = "the papers read so far do not support a change"
            ps = [] if vp else [(k, rows) for k, rows in groups["V"].items() if k not in have]
            if not unsupported and rec["decision"].startswith("revised_") and len(ps) >= 2:
                # cross-check against vapor pressure / solubility values, which are not used in the combined value
                start = len(dets)
                for k, rows in ps:
                    add_sander("V", k, rows)
                refresh(rec)
                mid_ps = statistics.median(d["dg"] for d in dets[start:])
                if abs(mid_ps - cv["value"]) > 0.5 and abs(mid_ps - fsv) < abs(mid_ps - cv["value"]):
                    unsupported = (f"{len(ps)} vapor pressure/solubility values (median {mid_ps:.2f}) agree better with FreeSolv "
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
        else:
            prim = [d for d in used if d["verification"]["level"] == "primary"]
            who = ", ".join(cite[d["source"]].split(",")[0].split(";")[0] + " " + "".join(ch for ch in d["source"] if ch.isdigit())[:4] for d in prim)
            kind = "vapor pressure/solubility values" if all(d["tier"] == "B" for d in used) else "measurements"
            txt += f"{len(used)} {kind if len(used) > 1 else kind[:-1]} " + ("were" if len(used) > 1 else "was") + " used"
            txt += f", {len(prim)} of them read in the original paper ({who})" if prim else ", none of them read in the original paper"
            if len(used) > 1:
                txt += f". They range from {min(d['dg'] for d in used):.2f} to {max(d['dg'] for d in used):.2f} kcal/mol"
            txt += f". The combined value is {c['value']:.2f} ± {c['sigma']:.2f} kcal/mol. "
            if out:
                txt += f"{len(out)} value{'s' if len(out) > 1 else ''} far from the rest {'were' if len(out) > 1 else 'was'} set aside. "
            if aldehyde:
                txt += "This aldehyde partly forms a hydrate in water, so the measured values are probably too negative for the molecule FreeSolv describes. "
            if rec["decision"] == "pending_primary":
                txt += "FreeSolv's value is kept until " + (f"more of the original papers are read, because {unsupported}." if unsupported
                                                             else "a hydration constant is found." if rec.get("decision_override") else "an original paper is read.")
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
