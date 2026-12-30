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


def waiting_for(rec: dict) -> str | None:
    """Why the record cannot be written to the data files yet, or None if it can."""
    if rec["decision"] not in SETTLED:
        return "open"
    if rec["decision"] in VALUE and (unread_origin(rec) or unread_evidence(rec)):
        return "papers"
    return "second reading" if without_second_reading(rec) else None
