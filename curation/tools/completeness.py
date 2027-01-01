"""Which papers still stand between a record and FreeSolv's data files."""
from __future__ import annotations

import csv
import math

from freesolv_io import CURATION

VALUE = ("revised_value", "revised_within_uncertainty")
SETTLED = VALUE + ("revised_uncertainty", "confirmed")
READ = ("primary", "abstract", "transcription")


def _rows(name: str) -> list[dict]:
    with open(CURATION / "extractions" / name, newline="") as f:
        return list(csv.DictReader(f))


CLOSED = {r["source"] for r in _rows("not_obtained.csv") if r["search_closed"] == "yes"}  # cannot be obtained
TRIED = {r["source"] for r in _rows("not_obtained.csv")}  # looked for, not obtained
SECOND = {r["source"] for r in _rows("second_readings.csv")}


RATING = {r["key"]: r["rating"] for r in csv.DictReader(open(CURATION / "source_quality.csv", newline=""))}
LOWEST = "4"


ESTIMATED = {(r["mobley_id"], r["source"]) for r in _rows("estimated_inputs.csv")}  # one half of the measurement was only estimated


def measured_inputs(dets: list[dict], mid: str) -> list[dict]:
    """The measurements used and read whose vapor pressure and solubility were both measured. Extrapolating measured data is allowed."""
    return [d for d in dets if d["used"] and d["verification"].get("level") in READ and (mid, d["source"]) not in ESTIMATED]


ADSORPTION_SIGMA = 0.3  # kcal/mol, for solute carried out on the surface of the bubbles (Shunthirasingham 2007)
STRIPPED = {r["source"] for r in _rows("bubble_stripping.csv") if r["affected"] == "yes"}
ADSORBED = {r["mobley_id"] for r in _rows("bubble_stripping_compounds.csv")}
PART = {(r["mobley_id"], r["source"]): r["rating"] for r in _rows("part_ratings.csv")}


def paper_rules(det: dict, mid: str) -> dict:
    """What the rules add to one measurement: the rating of the part of the paper that is used, when it differs from the rating
    of the whole paper, and the extra uncertainty for bubble stripping of compounds that collect on the surface of bubbles."""
    out = {}
    if (mid, det["source"]) in PART:
        out["rating"] = PART[mid, det["source"]]
    if mid in ADSORBED and det["source"] in STRIPPED and det["tier"] in "ABC":
        out["adsorption_sigma"] = ADSORPTION_SIGMA
    return out


def apply_paper_rules(dets: list[dict], mid: str) -> None:
    for d in dets:
        for k in ("rating", "adsorption_sigma"):
            d.pop(k, None)
        d.update(paper_rules(d, mid))


def good_enough(dets: list[dict], mid: str) -> bool:
    """Whether the measurements read are good enough to support a value, new or kept.

    At least one must come from a paper whose trust rating is not the lowest, or two papers with the lowest rating must agree
    within their uncertainties. The rating describes how well the paper documents its method. It never considers agreement with
    FreeSolv v0.52 or calculated values. A paper that has not been rated yet does not count as lowest. A measurement that
    depends on an estimated vapor pressure or solubility gives no support.
    """
    read = measured_inputs(dets, mid)
    if any((d.get("rating") or RATING.get(d["source"])) != LOWEST for d in read):
        return True
    return any(a["source"] != b["source"] and abs(a["dg"] - b["dg"]) <= 1.96 * math.hypot(a["sigma"], b["sigma"])
               for i, a in enumerate(read) for b in read[i + 1:])


def single_source(rec: dict) -> bool:
    """Whether every measurement used comes from one work."""
    return len({d["source"] for d in rec["determinations"] if d["used"]}) == 1


def unread_origin(rec: dict) -> list[str]:
    """Works in the origin chain of FreeSolv's value that were not read and may still be obtainable."""
    return list(dict.fromkeys(k for g in rec["explanation"]["genealogy"] if g["basis"] in ("cited", "guthrie_database")
                              and g["kind"] != "freesolv" and g["link"] != "parallel" for k in g["sources"] if k not in CLOSED))


def unread_evidence(rec: dict) -> list[str]:
    """Sources averaged for the new value whose paper was not read."""
    return list(dict.fromkeys(d["source"] for d in rec["determinations"] if d["used"] and d["verification"].get("level") not in READ))


def without_second_reading(rec: dict) -> list[str]:
    """Papers read once, whose numbers have not been compared with a second, independent reading."""
    return list(dict.fromkeys(d["source"] for d in rec["determinations"]
                              if d["used"] and d["verification"].get("level") in READ and d["source"] not in SECOND))


def origin_class(rec: dict) -> str | None:
    """What the end of the trail means for an unsettled value. The same rule for every molecule.

    no_measurement: every work in the trail was read, the last one is an estimate or names no measurement, and no other
    evidence is known.
    not_obtainable: the source is known, but was looked for and could not be obtained.
    """
    if rec["decision"] not in ("pending_primary", "insufficient_data"):
        return None
    steps = [g for g in rec["explanation"]["genealogy"] if g["kind"] != "freesolv" and g["link"] != "parallel"]
    unread = [g for g in steps if g["basis"] in ("cited", "guthrie_database")]
    if unread:
        return "not_obtainable" if all(k in TRIED for g in unread for k in g["sources"]) else None
    if not steps or not steps[-1].get("dead_end") or any(g["kind"] in ("measurement", "candidate") or g.get("evidence") == "measured" for g in steps):
        return None
    return None if any(d["used"] or d.get("exclusion") == "pending" for d in rec["determinations"]) else "no_measurement"


def waiting_for(rec: dict) -> str | None:
    """Why the record is not settled yet, or None if it is. Papers behind FreeSolv's own number that were not read don't hold up a
    new value that rests on measurements that were read; they stay on the list of papers sought."""
    if origin_class(rec):
        return None
    if rec["decision"] not in SETTLED:
        return "open"
    if rec["decision"] in VALUE and unread_evidence(rec):
        return "papers"
    return "second reading" if without_second_reading(rec) else None


CLASSES = {
    "supported": "The value rests on at least one measurement that we have read, from a paper without the lowest trust rating, or on two papers with that rating that agree. No vapor pressure or solubility it needs was only estimated.",
    "weak_evidence": "A measurement was read, but it is too weak, or conflicts too much with others, to confirm or change the value.",
    "compiled_only": "Numbers are known only from compilations or later works. The original measurement has not been read.",
    "source_not_obtained": "The source of the value is known, but we looked for it and could not obtain it.",
    "no_usable_number": "No usable measurement has been found yet.",
    "no_measurement": "Every work behind the value was read, and none reports a measurement of it. The value is an estimate, belongs to another compound, or its origin is not stated.",
}


def evidence_class(rec: dict) -> str:
    """Which database files a molecule belongs to: FreeSolv redux holds only 'supported', the unsafe files hold every molecule.

    The same rule for every molecule. A paywall is no evidence against a value, so 'source_not_obtained' is kept apart from
    'no_measurement'. Agreement with FreeSolv or with calculated values plays no part.
    """
    used = [d["verification"].get("level") for d in rec["determinations"] if d["used"]]
    if rec["decision"] in SETTLED and waiting_for(rec) is None and any(v in READ for v in used) and good_enough(rec["determinations"], rec["mobley_id"]):
        return "supported"
    kind = origin_class(rec)
    if kind:
        return "no_measurement" if kind == "no_measurement" else "source_not_obtained"
    return "weak_evidence" if any(v in READ for v in used) else "compiled_only" if used else "no_usable_number"
