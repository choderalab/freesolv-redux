"""Combine independent determinations into one audited value and uncertainty, and suggest a decision.

Rules (curation/README.md, "Consensus and uncertainty"; revised 2026-12-07 after the pilot review):
- Use determinations with used=True. Tiers A-C are preferred; tier D is used only if no A-C determination is used.
- Effective sigma of each determination: max(sigma, PER_DET_FLOOR), plus TRUST_SIGMA in quadrature. TRUST_SIGMA depends only
  on how well the paper documents its experiment (the rating in source_quality.csv, given without looking at agreement with
  other values); a paper that was not read, or not rated, counts as "not assessed". So a poorly documented experiment gets
  less weight however small an error it states. Its age never counts by itself. (Added 2026-12-29.)
- A bubble-stripping result for a compound that collects on the surface of bubbles has `adsorption_sigma` (0.3 kcal/mol) added in
  quadrature (completeness.paper_rules; added 2027-01-01).
- One determination: its value; sigma = max(effective sigma, tier default, EXTREME_SINGLE_FLOOR if K_aw < 1e-6).
- Two or more: DerSimonian-Laird random-effects mean with the modified Hartung-Knapp standard error
  (max of HK and DL standard errors) times the Student t quantile for a 1-sigma (68.27%) interval with n-1 degrees
  of freedom.
- Method split: if two or more method groups (direct_partition, vp_solubility, other) each have two or more
  determinations, sigma is at least half the spread between the group means (systematic disagreement).
- Overall floor: CONSENSUS_FLOOR.
"""
from __future__ import annotations

import csv
import math
from functools import lru_cache
from pathlib import Path

from scipy.stats import t as student_t

from convert import TIER_DEFAULT_SIGMA
from freesolv_io import sigma_stated

PER_DET_FLOOR = 0.10
TRUST_SIGMA = {"1": 0.0, "2": 0.05, "3": 0.15, "4": 0.30}  # kcal/mol: high, good, limited, low
NOT_ASSESSED_SIGMA = 0.20
CONSENSUS_FLOOR = 0.08
EXTREME_SINGLE_FLOOR = 0.40
EXTREME_DG = -8.19  # kcal/mol: K_aw = 1e-6 at 298.15 K


@lru_cache
def ratings() -> dict:
    with open(Path(__file__).resolve().parents[1] / "source_quality.csv", newline="") as f:
        return {r["key"]: r["rating"] for r in csv.DictReader(f)}


def trust_sigma(d: dict) -> float:
    read = (d.get("verification") or {}).get("level") == "primary"
    return TRUST_SIGMA.get(d.get("rating") or ratings().get(d.get("source"), ""), NOT_ASSESSED_SIGMA) if read else NOT_ASSESSED_SIGMA


def effective_sigma(d: dict) -> float:
    return math.hypot(max(float(d["sigma"]), PER_DET_FLOOR), trust_sigma(d), d.get("adsorption_sigma", 0.0))


def combine(values: list[float], sigmas: list[float]) -> dict:
    """Random-effects combination of n >= 1 values with 1-sigma uncertainties."""
    n = len(values)
    if n == 0:
        raise ValueError("no determinations")
    if n == 1:
        return {"value": values[0], "sigma": sigmas[0], "method": "single", "birge_ratio": None, "tau": None}
    w = [1.0 / s**2 for s in sigmas]
    sw = sum(w)
    mean_fe = sum(wi * x for wi, x in zip(w, values)) / sw
    q = sum(wi * (x - mean_fe) ** 2 for wi, x in zip(w, values))
    birge = math.sqrt(q / (n - 1))
    tau2 = max(0.0, (q - (n - 1)) / (sw - sum(wi**2 for wi in w) / sw))
    ws = [1.0 / (s**2 + tau2) for s in sigmas]
    sws = sum(ws)
    mean = sum(wi * x for wi, x in zip(ws, values)) / sws
    se_dl = math.sqrt(1.0 / sws)
    se_hk = math.sqrt(sum(wi * (x - mean) ** 2 for wi, x in zip(ws, values)) / ((n - 1) * sws))
    tq = float(student_t.ppf(0.5 + 0.6827 / 2, n - 1))
    return {"value": mean, "sigma": tq * max(se_dl, se_hk), "method": "random_effects_hk", "birge_ratio": birge,
            "tau": math.sqrt(tau2)}


def far_outside(determinations: list[dict]) -> list[dict]:
    """Used values with the lowest trust rating that disagree with every better documented value, from at least two papers, and
    lie further from the nearest of them than the better documented values lie from one another."""
    def base(d):
        return max(float(d["sigma"]), PER_DET_FLOOR)

    def rating(d):
        return (d.get("rating") or ratings().get(d.get("source"), "")) if (d.get("verification") or {}).get("level") == "primary" else ""
    used = [d for d in determinations if d.get("used") and d["tier"] in ("A", "B", "C")]
    good = [d for d in used if rating(d) in ("1", "2", "3")]
    if len({d.get("source") for d in good}) < 2:
        return []
    spread = max(d["dg"] for d in good) - min(d["dg"] for d in good)
    return [d for d in used if rating(d) == "4"
            and all(abs(d["dg"] - g["dg"]) > max(spread, 2 * math.hypot(base(d), base(g))) for g in good)]


def low_trust_conflicts(determinations: list[dict]) -> list[dict]:
    """Used values to leave out because two things are both true: the paper has the lowest trust rating, judged from its method
    alone, and the value disagrees with at least two better documented papers. Those papers must either agree with one another,
    or the value must disagree with every one of them and lie further from them than they lie from each other (added 2026-12-30,
    after 1,3,5-trichlorobenzene, where a small conflict between two better papers kept in a value far from both).

    Neither reason is enough by itself: a poorly documented value that agrees stays in, and so does a well documented one that
    disagrees. The age of a paper is never a reason, and FreeSolv's value and calculated values play no part. "Agree" means
    within twice the combined uncertainty, without the trust term, which would otherwise hide the conflict."""
    def base(d):
        return max(float(d["sigma"]), PER_DET_FLOOR)

    def rating(d):
        return (d.get("rating") or ratings().get(d.get("source"), "")) if (d.get("verification") or {}).get("level") == "primary" else ""
    used = [d for d in determinations if d.get("used") and d["tier"] in ("A", "B", "C")]
    good = [d for d in used if rating(d) in ("1", "2", "3")]
    if len({d.get("source") for d in good}) < 2:
        return []
    if any(abs(a["dg"] - b["dg"]) > 2 * math.hypot(base(a), base(b)) for a in good for b in good):
        return far_outside(determinations)
    w = [base(d) ** -2 for d in good]
    mean, s = sum(x * d["dg"] for x, d in zip(w, good)) / sum(w), sum(w) ** -0.5
    return [d for d in used if rating(d) == "4" and abs(d["dg"] - mean) > 2 * math.hypot(base(d), s)]


def _group(d: dict) -> str:
    return d["method"] if d["method"] in ("direct_partition", "vp_solubility") else "other"


def consensus(determinations: list[dict], systematic: list[dict] | None = None) -> dict | None:
    """determinations: dicts with tier, method, dg, sigma, used, verification. systematic: record-level uncertainties
    shared by several determinations (e.g. one K_h used for every hydrate correction, one vapor pressure used in
    several cycles), [{name, sigma, reason}], added in quadrature after combining. Returns the consensus block."""
    used = [d for d in determinations if d.get("used")]
    best = [d for d in used if d["tier"] in ("A", "B", "C")] or [d for d in used if d["tier"] == "D"]
    if not best:
        return None
    vals = [float(d["dg"]) for d in best]
    sig = [effective_sigma(d) for d in best]
    out = combine(vals, sig)
    floors = []
    if len(best) == 1:
        f = max(TIER_DEFAULT_SIGMA[best[0]["tier"]], EXTREME_SINGLE_FLOOR if vals[0] < EXTREME_DG else 0.0)
        if f > out["sigma"]:
            out["sigma"], floors = f, floors + ["single_determination"]
    groups: dict[str, list[float]] = {}
    for d, v in zip(best, vals):
        groups.setdefault(_group(d), []).append(v)
    big = {g: sum(v) / len(v) for g, v in groups.items() if len(v) >= 2}
    out["method_split"] = None
    if len(big) >= 2:
        half = (max(big.values()) - min(big.values())) / 2.0
        out["method_split"] = {g: round(m, 3) for g, m in sorted(big.items())}
        if half > out["sigma"]:
            out["sigma"], floors = half, floors + ["method_split"]
    sys_sig = math.sqrt(sum(float(x["sigma"]) ** 2 for x in (systematic or [])))
    if sys_sig > 0:
        out["sigma"] = math.hypot(out["sigma"], sys_sig)
        floors = floors + ["systematic"]
    if out["sigma"] < CONSENSUS_FLOOR:
        out["sigma"], floors = CONSENSUS_FLOOR, floors + ["consensus_floor"]
    out["floors_applied"] = floors
    out["tiers"] = sorted({d["tier"] for d in best})
    out["n"] = len(best)
    return out


def read_level(determinations: list[dict]) -> bool:
    """True if at least one used determination was checked against the primary paper, its abstract, or NIST's
    transcription of the paper's data tables (ThermoML)."""
    return any(d.get("used") and (d.get("verification") or {}).get("level") in ("primary", "abstract", "transcription")
               for d in determinations)


def suggest_decision(expt: float, d_expt: float, cons: dict | None, determinations: list[dict] | None = None) -> str:
    """Rule-based decision. `unreliable` is a human judgment and is never suggested.

    pending_primary: measured data exist, but no used determination was read in its primary paper or abstract, so
    FreeSolv's value is kept. revised_value: |delta| > 0.1 and |delta| > 2 sqrt(s_consensus^2 + s_FreeSolv^2), where
    s_FreeSolv counts only if it is a stated uncertainty and not the 0.60 kcal/mol placeholder.
    """
    if cons is None or cons["tiers"] == ["D"]:
        return "insufficient_data"
    if determinations is not None and not read_level(determinations):
        return "pending_primary"
    s_fs = d_expt if sigma_stated(d_expt) else 0.0
    delta = cons["value"] - expt
    if abs(delta) > 0.1 and abs(delta) > 2.0 * math.hypot(cons["sigma"], s_fs):
        return "revised_value"
    if abs(delta) > 0.1:
        return "revised_within_uncertainty"
    if abs(cons["sigma"] - d_expt) > 0.05:
        return "revised_uncertainty"
    return "confirmed"
