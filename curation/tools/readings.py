"""Who read each number, and the rule that two separate readers must have done it.

Every number used from a paper is read twice: once by the agent that enters it, and once by a separate agent that gets only the
source, the compound and the quantity to look for. `extractions/readings.csv` holds both readings side by side.
`extractions/readings_undocumented.csv` lists the older pairs of source and molecule whose second reading was logged by date only,
so nothing shows that a separate agent did it. That list can only shrink; a new number can't be added to it.
"""
from __future__ import annotations

import csv
import re

from freesolv_io import CURATION

READ = ("primary", "abstract", "transcription")
AGREED = ("agrees", "corrected", "resolved")  # corrected: the first reading was wrong and was changed; resolved: a third reader decided
UNDOCUMENTED_AT_START = 1502  # pairs of source and molecule listed when the rule began (2027-01-01)
TEXT = {
    "separate": "read by two separate AI agents, the second without seeing the first reading; compared side by side",
    "undocumented": "read twice by AI agents; an independent second reading is not documented",
    "missing": "read once by an AI agent; the reading by a separate agent is pending",
}


def _rows(name: str) -> list[dict]:
    path = CURATION / "extractions" / name
    if not path.exists():
        return []
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


LOG = _rows("readings.csv")
OPEN = {(r["source"], r["mobley_id"]) for r in LOG if r["result"] not in AGREED}
DONE = {(r["source"], r["mobley_id"]) for r in LOG} - OPEN
DATE = {(r["source"], r["mobley_id"]): r["date"] for r in LOG}
UNDOCUMENTED = {(r["source"], r["mobley_id"]) for r in _rows("readings_undocumented.csv")}
with open(CURATION / "sources.csv", newline="") as _f:
    _KEYS = [r["key"] for r in csv.DictReader(_f) if r["full_text_read"] == "y"]


def paired(det: dict) -> list[list[str]]:
    """Papers named in the location or the reported value as the source of the other half, as lists of possible source keys."""
    out = []
    text = re.sub(r"[A-Z][\w'’-]+ \d{4}[a-z]? \(NIST ThermoML\)|ThermoML[^;]*", "", f"{det['location']}; {det['reported']}")  # copied by program
    for name, year, letter in re.findall(r"([A-Z][A-Za-z'’-]+) (1[89]\d\d|20\d\d)([a-z]?)\b", text):
        keys = [k for k in _KEYS if k.startswith(re.sub(r"[^a-z]", "", name.lower()) + year)]
        if letter:  # a label such as Scott 1949b names one paper
            from explain import labels
            keys = [k for k in keys if labels().get(k, "").endswith(year + letter)]
        if keys and det["source"] not in keys and keys not in out:
            out.append(keys)
    return out


def scripted(det: dict) -> bool:
    """Values copied by a program from NIST's ThermoML files, and checked with a separately written program."""
    return det["location"].startswith("ThermoML")


def needed(det: dict) -> list[list[str]]:
    """The sources whose numbers this measurement uses; each item lists the possible keys of one source."""
    if not det["used"] or det["verification"].get("level") not in READ:
        return []
    return ([] if scripted(det) else [[det["source"]]]) + paired(det)


def status(keys: list[str], mid: str) -> str:
    pairs = [(k, mid) for k in keys]
    if any(p in OPEN for p in pairs):
        return "missing"
    return "separate" if any(p in DONE for p in pairs) else "undocumented" if any(p in UNDOCUMENTED for p in pairs) else "missing"


def worst(det: dict, mid: str) -> str | None:
    """The weakest status among the numbers behind one measurement."""
    have = {status(k, mid) for k in needed(det)}
    return next((s for s in ("missing", "undocumented", "separate") if s in have), None)


def apply_readings(dets: list[dict], mid: str) -> None:
    """Say in each measurement who read its numbers."""
    for d in dets:
        s = worst(d, mid)
        if s and not scripted(d):
            d["verification"]["by"] = TEXT[s]
            if s == "separate" and (d["source"], mid) in DATE:
                d["verification"]["date"] = DATE[d["source"], mid]


def check_log() -> list[str]:
    """Problems with the log itself."""
    errs = []
    for r in LOG:
        tag = f"readings.csv {r['id']}"
        if not r["first_reader"] or not r["second_reader"]:
            errs.append(f"{tag}: both readers must be named")
        elif r["first_reader"] == r["second_reader"]:
            errs.append(f"{tag}: the same agent did both readings")
        if r["third_reader"] and r["third_reader"] in (r["first_reader"], r["second_reader"]):
            errs.append(f"{tag}: the third reader must be a new agent")
        if r["result"] in ("corrected", "resolved") and not r["resolution"]:
            errs.append(f"{tag}: say how the difference was settled")
        if r["result"] not in AGREED + ("open",):
            errs.append(f"{tag}: unknown result {r['result']!r}")
    if len(UNDOCUMENTED) > UNDOCUMENTED_AT_START:
        errs.append("readings_undocumented.csv has grown; a new number needs a separate second reader")
    return errs
