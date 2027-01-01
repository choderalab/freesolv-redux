"""Compare FreeSolv's calculated hydration free energies with the old (v0.52) and audited experimental values.

This is reported for information only. Calculated values are never used to choose, weight or exclude experimental data.

The audited set uses the combined value where a record's decision is revised_value or revised_within_uncertainty, and
FreeSolv's value everywhere else. Errors are calculated minus experimental. 95% confidence intervals are percentile
bootstrap intervals over molecules (10,000 resamples, fixed seed). The change is bootstrapped with the same resampled
molecules for both sets (paired), so it is not the difference of two independent intervals. The intervals cover the
choice of molecules only, not measurement or simulation uncertainty.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import yaml
from scipy.stats import rankdata

sys.path.insert(0, str(Path(__file__).resolve().parent))
from completeness import single_source  # noqa: E402
from freesolv_io import REPO, read_database  # noqa: E402

CHANGED = ("revised_value", "revised_within_uncertainty")
NAMES = ["RMSE", "Mean unsigned error", "Mean signed error", "Pearson r", "Spearman rho"]


def pearson(x, y):
    x, y = x - x.mean(-1, keepdims=True), y - y.mean(-1, keepdims=True)
    return (x * y).sum(-1) / np.sqrt((x * x).sum(-1) * (y * y).sum(-1))


def stats(calc, expt):
    """Statistics along the last axis, stacked on the first axis in the order of NAMES."""
    e = calc - expt
    return np.stack([np.sqrt((e**2).mean(-1)), np.abs(e).mean(-1), e.mean(-1), pearson(calc, expt),
                     pearson(rankdata(calc, axis=-1), rankdata(expt, axis=-1))])


def compare(calc, old, new, n_boot=10000, seed=20261229):
    calc, old, new = (np.asarray(v, float) for v in (calc, old, new))
    a, b = stats(calc, old), stats(calc, new)
    idx = np.random.default_rng(seed).integers(0, len(calc), (n_boot, len(calc)))
    parts = [(stats(calc[i], old[i]), stats(calc[i], new[i])) for i in np.array_split(idx, 20)]
    A, B = (np.concatenate([p[k] for p in parts], axis=1) for k in (0, 1))
    ci = lambda v: np.percentile(v, [2.5, 97.5], axis=1)  # noqa: E731
    ca, cb, cd = ci(A), ci(B), ci(B - A)
    return [dict(statistic=n, old=a[i], old_lo=ca[0, i], old_hi=ca[1, i], new=b[i], new_lo=cb[0, i], new_hi=cb[1, i],
                 change=b[i] - a[i], change_lo=cd[0, i], change_hi=cd[1, i]) for i, n in enumerate(NAMES)]


def main():
    _, db = read_database()
    pts = []
    for mid, e in db.items():
        r = yaml.load((REPO / "curation/molecules" / f"{mid}.yaml").read_text(), Loader=getattr(yaml, "CSafeLoader", yaml.SafeLoader))
        old, ch = float(e["expt"]), r["decision"] in CHANGED
        pts.append(dict(id=mid, name=e["iupac"], calc=float(e["calc"]), old=old,
                        new=r["consensus"]["value"] if ch else old, changed=ch, redux=r["explanation"]["evidence_class"] == "supported", single=single_source(r)))
    rows = []
    for label, sel in (("All molecules", pts), ("FreeSolv redux", [p for p in pts if p["redux"]]), ("FreeSolv redux, two or more sources", [p for p in pts if p["redux"] and not p["single"]]),
                       ("FreeSolv redux, one source", [p for p in pts if p["redux"] and p["single"]]), ("Changed molecules only", [p for p in pts if p["changed"]])):
        for s in compare(*([p[k] for p in sel] for k in ("calc", "old", "new"))):
            rows.append(dict(set=label, n=len(sel), **{k: (round(float(v), 4) if not isinstance(v, str) else v) for k, v in s.items()}))
    return pts, rows


if __name__ == "__main__":
    points, table = main()
    if len(sys.argv) > 1:
        Path(sys.argv[1]).write_text(json.dumps(dict(points=points, stats=table)))
    for t in table:
        print(f"{t['set']:<37}{t['n']:>4}  {t['statistic']:<20}"
              + "  ".join(f"{k} {t[k]:6.3f} [{t[k + '_lo']:.3f}, {t[k + '_hi']:.3f}]" for k in ("old", "new", "change")))
