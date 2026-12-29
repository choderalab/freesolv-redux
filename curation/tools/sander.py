"""Read Sander's compilation of Henry's law constants (version 5.0.0): HscpSI.f90 and henry.bib.

R. Sander, Atmos. Chem. Phys. 23, 10901-12440 (2023), https://doi.org/10.5194/acp-23-10901-2023 (CC BY 4.0).
The files are not redistributed here; download them from https://www.henrys-law.org/henry/download.html.
The bulk files carry the value, slope, type and reference of each entry, but not the notes shown on the web pages
(for example, that a value was measured at another temperature).
"""
from __future__ import annotations

import re
import unicodedata
from pathlib import Path


def read_values(path: Path) -> dict[str, dict]:
    """InChIKey -> {name, cas, rows: [{H, slope, type, ref}]}; H is Hscp in mol/(m3 Pa) at 298.15 K."""
    out, cur = {}, {}
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        m = re.match(r"! (species|casrn|inchikey):\s*(.*)", line)
        if m:
            if m[1] == "species":
                cur = {"name": m[2].strip(), "rows": []}
            elif m[1] == "casrn":
                cur["cas"] = m[2].strip()
            else:
                out[m[2].strip()] = cur
            continue
        m = re.match(r"HscpSI\w+\s*=\s*([-+.\dE]+)(?:\s*\*\s*EXP\(\s*(-?[\d.]+)\*.*?\))?\s*! .*type: (\S+), ref: (\d+)", line)
        if m:
            cur["rows"].append({"H": float(m[1]), "text": m[1], "slope": float(m[2]) if m[2] else None,
                                "type": m[3], "ref": m[4]})
    return out


def _plain(s: str) -> str:
    s = re.sub(r"\\chem\{([^}]*)\}", r"\1", s)
    s = s.replace("\\,", " ").replace("\\ ", " ").replace("~", " ").replace("--", "-")
    s = re.sub(r"\\unit\{([^}]*)\}", r"\1", s).replace("\\degree", " deg ")
    s = re.sub(r"\\['`\"^~=.]\s*\{?\\?([A-Za-z])\}?", r"\1", s)
    s = re.sub(r"\\[uvHcdbkr](?:\s+|\{)([A-Za-z])\}?", r"\1", s)
    s = re.sub(r"\\(ss|o|O|l|L|ae|AE|aa|AA|i)\b\s*", lambda m: {"ss": "ss", "ae": "ae", "aa": "a"}.get(m[1], m[1]), s)
    s = re.sub(r"\\[a-zA-Z]+\s*", "", s)
    return re.sub(r"\s+", " ", re.sub(r"[{}$\\_]", "", s)).strip()


def read_bib(path: Path) -> dict[str, dict]:
    text = path.read_text(encoding="utf-8", errors="replace")
    macros = {m[1].lower(): _plain(m[2]) for m in re.finditer(r"@STRING\s*\{\s*(\w+)\s*=\s*[{\"](.*?)[}\"]\s*\}", text, re.I)}
    out = {}
    for m in re.finditer(r"@(\w+)\{(\d+),(.*?)\n\}", text, re.S):
        fields = {}
        for f in re.finditer(r"^\s*(\w+)\s*=\s*(\{.*?\}|\w+|\".*?\")\s*,?\s*$(?=\s*\w+\s*=|\s*\Z)", m[3], re.S | re.M):
            v = f[2]
            fields[f[1].lower()] = _plain(v[1:-1] if v[0] in "{\"" else macros.get(v.lower(), v))
        out[m[2]] = fields
    return out


def citation(b: dict) -> str:
    names = []
    for a in re.split(r"\s+and\s+", b.get("author", b.get("editor", "Unknown"))):
        parts = a.split()
        i = next((k for k, p in enumerate(parts) if not re.fullmatch(r"(?:[A-Z][a-z]?\.-?)+|[A-Z]", p)), len(parts) - 1)
        names.append(" ".join(parts[i:]) + (", " + " ".join(parts[:i]) if i else ""))
    where = b.get("journal") or b.get("booktitle") or b.get("institution") or b.get("school") or b.get("publisher", "")
    tail = ", ".join(x for x in (b.get("year", ""), b.get("volume", ""), b.get("pages", "")) if x)
    return f"{'; '.join(names)} {b.get('title', '').rstrip('.')}. {where} {tail}.".replace("  ", " ")


def make_key(b: dict, taken: set[str]) -> str:
    last = re.split(r"\s+and\s+", b.get("author", "unknown"))[0].split()[-1]
    last = re.sub(r"[^a-z]", "", unicodedata.normalize("NFKD", last).encode("ascii", "ignore").decode().lower()) or "unknown"
    skip = {"determination", "measurement", "about", "using", "their", "which", "between", "these", "study", "from"}
    words = [w for w in re.findall(r"[a-z]{5,}", b.get("title", "").lower()) if w not in skip] or ["untitled"]
    for w in words + [words[0] + str(i) for i in range(2, 9)]:
        k = f"{last}{b.get('year', '')}{w}"
        if k not in taken:
            return k
    raise ValueError(b)
