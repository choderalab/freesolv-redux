"""Find older publications that print the same number as FreeSolv, to show where each value came from.

usage: origins.py LEADS.csv   (GuthrieSolv rows matched to FreeSolv IDs)

FreeSolv mostly cites papers that reuse published values. A match is only recorded for (1) the compilations that reproduce
FreeSolv's numbers systematically, so that a match is not a coincidence, and (2) measurements older than those compilations
that agree within 0.03 kcal/mol, which are possible origins, not proven ones. Writes extractions/freesolv_origins.csv.
"""
from __future__ import annotations

import csv
import json
import math
import re
import sys
from collections import defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
OUT = REPO / "curation/extractions/freesolv_origins.csv"
RT = 0.0019872043 * 298.15
ATM = 0.082057 * 298.15  # L atm/mol
VW = 18.0686e-3  # L/mol, water
CHAIN = {"[Abraham, 1994 #105]": "abraham1994hydrogen", "[Abraham, 1990 #106]": "abraham1990thermodynamics", "[Cabani, 1981 #1045]": "cabani1981group"}


MOBLEY = "Mobley, 2007 #322"  # source of the rounded values that cite Abraham 1990 for their uncertainty only


def dg(process: str, unit: str, v: float) -> float | None:
    """1 M gas to 1 M solution, kcal/mol; None if the unit is not handled."""
    try:
        if process == "KGW":
            if unit in ("log(M/M)", "[log(molar/molar)]"):
                return -RT * math.log(10) * v
            if unit in ("M/M", "[molar/molar]"):
                return -RT * math.log(v)
            if unit in ("M/atm", "mol/(L atm)", "mol/(kg atm)"):
                return -RT * math.log(v * ATM)
        if process == "KWG":
            if unit == "log(M/M)":
                return RT * math.log(10) * v
            if unit in ("M/M", "[M/M]", "[molar/molar]"):
                return RT * math.log(v)
            per_atm = {"atm m3/mol": 1000, "atm m^3/mol": 1000, "(atm m3)/mol": 1000, "(atm m^3)/mol": 1000, "Pa m3/mol": 1000 / 101325, "(Pa m3)/mol": 1000 / 101325,
                       "kPa m3/mol": 1000 / 101.325, "Pa/mf": VW / 101325, "kPa/mf": VW / 101.325, "mmHg/mf": VW / 760, "atm/mf": VW}
            if unit in per_atm:
                return RT * math.log(v * per_atm[unit] / ATM)
        if process in ("FEOH", "DGS"):
            return v if unit.lower() == "kcal/mol" else v / 4.184 if unit.lower() == "kj/mol" else None
    except (ValueError, OverflowError):
        pass
    return None


def main(leads: str) -> None:
    db = json.loads((REPO / "curation/baseline/database_v0.52.json").read_text())
    found = defaultdict(dict)
    total = defaultdict(lambda: [0, 0])
    for r in csv.DictReader(open(leads)):
        if r["te53p"] not in ("25", "25.0", "298", "298.15", "", "nan"):
            continue
        try:
            g = dg(r["process"], r["dimension1"].strip(), float(r["value1"].replace(",", "").split()[0]))
        except (ValueError, IndexError):
            continue
        year = re.search(r", (\d{4})", r["pub1"])
        if g is None or not year:
            continue
        for i in (x.strip() for x in r["ids"].split(";")):
            if i not in db:
                continue
            d = abs(g - db[i]["expt"])
            row = dict(mobley_id=i, source=CHAIN.get(r["pub1"], ""), label=re.sub(r"[\[\]<>,]", "", r["pub1"]).split(" #")[0], role="compilation" if r["pub1"] in CHAIN else "measurement",
                       reported=f"{r['value1']} {r['dimension1']}", dg=round(g, 2))
            if MOBLEY.lower() in r["pub1"].lower():
                if d <= .015 and db[i]["expt_reference"] == "10.1039/P29900000291":
                    found[i][MOBLEY] = {**row, "label": "Mobley 2007", "role": "compilation"}
                continue
            if r["pub1"] in CHAIN:
                total[r["pub1"]][0] += d <= .015
                total[r["pub1"]][1] += 1
                if d <= .015:
                    found[i][r["pub1"]] = row
            elif r["status1"] == "measured" and int(year[1]) <= 1994 and d <= .03:
                found[i].setdefault(r["pub1"], row)
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["mobley_id", "source", "label", "role", "reported", "dg"], lineterminator="\n")
        w.writeheader()
        for i in sorted(found):
            w.writerows(sorted(found[i].values(), key=lambda x: (x["role"], -int(re.search(r"\d{4}", x["label"])[0]), x["label"])))
    print({CHAIN[k]: f"{a} of {b} rows match" for k, (a, b) in total.items()}, len(found), "molecules")


if __name__ == "__main__":
    main(sys.argv[1])
