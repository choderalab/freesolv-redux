"""Which papers still stand between a record and FreeSolv's data files."""
from __future__ import annotations

import csv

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


def unread_origin(rec: dict) -> list[str]:
    """Works in the origin chain of FreeSolv's value that were not read and may still be obtainable."""
    return list(dict.fromkeys(k for g in rec["explanation"]["genealogy"] if g["basis"] in ("cited", "guthrie_database")
                              and g["kind"] != "freesolv" and g["link"] != "parallel" for k in g["sources"] if k not in CLOSED))


def unread_evidence(rec: dict) -> list[str]:
    """Sources averaged for the new value whose paper was not read."""
    return list(dict.fromkeys(d["source"] for d in rec["determinations"] if d["used"] and d["verification"].get("level") != "primary"))


def without_second_reading(rec: dict) -> list[str]:
    """Papers read once, whose numbers have not been compared with a second, independent reading."""
    return list(dict.fromkeys(d["source"] for d in rec["determinations"]
                              if d["used"] and d["verification"].get("level") in READ and d["source"] not in SECOND))


def origin_class(rec: dict) -> str | None:
    """What the end of the trail means for an unsettled value. The same rule for every molecule.

    no_measurement: every work in the trail was read, the last one is an estimate or names no measurement, and no other
    evidence is known. The value is withdrawn from the data files.
    not_obtainable: the source is known, but was looked for and could not be obtained. The value is kept, with low confidence.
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
    """Why the record cannot be written to the data files yet, or None if it can."""
    if origin_class(rec):
        return None
    if rec["decision"] not in SETTLED:
        return "open"
    if rec["decision"] in VALUE and (unread_origin(rec) or unread_evidence(rec)):
        return "papers"
    return "second reading" if without_second_reading(rec) else None
