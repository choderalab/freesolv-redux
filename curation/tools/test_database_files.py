"""FreeSolv redux (database.*) and the unsafe files (database_unsafe.*) must agree with each other, the records and v0.52."""
import json
import pickle

import yaml

from freesolv_io import BASELINE_JSON, FIELDS, REPO, corrected_names

BASE = json.loads(BASELINE_JSON.read_text())
NAMES = corrected_names()
KEYS = ("expt", "d_expt", "expt_reference")


def text(name):
    rows = [x.split(";") for x in (REPO / name).read_text().splitlines() if x and not x.startswith("#")]
    assert all(len(r) == len(FIELDS) for r in rows)
    return {r[0].strip(): {k: r[FIELDS.index(k)].strip() for k in KEYS + ("notes",)} for r in rows}


def load(name):
    with open(REPO / f"{name}.pickle", "rb") as f:
        return json.loads((REPO / f"{name}.json").read_text()), pickle.load(f), text(f"{name}.txt")


def test_two_sets():
    redux, every = load("database"), load("database_unsafe")
    for r, e in zip(redux, every):
        assert set(e) == set(BASE) and set(r) < set(e)
        assert all(r[m] == e[m] for m in r)
    assert set(redux[0]) == set(redux[1]) == set(redux[2])
    for m, b in BASE.items():
        cls = yaml.safe_load((REPO / f"curation/molecules/{m}.yaml").read_text().split("\n  evidence_class:")[1].split("\n")[0])
        assert (m in redux[0]) == (cls == "supported")
        assert every[0][m]["evidence_class"] == every[1][m]["evidence_class"] == cls
        if m not in redux[0]:
            assert all(every[0][m][k] == every[1][m][k] == b[k] for k in KEYS)
            assert every[2][m]["notes"].startswith("UNVERIFIED") and every[0][m]["notes"][0].startswith("UNVERIFIED")
        assert all(every[0][m][k] == b[k] for k in b if k not in KEYS + ("notes", "iupac"))
        assert every[0][m]["iupac"] == every[1][m]["iupac"] == (NAMES[m]["name"] if m in NAMES else b["iupac"])
        assert float(every[2][m]["expt"]) == round(every[0][m]["expt"], 2)


def test_corrected_names():
    lookup = json.loads((REPO / "iupac_to_cid.json").read_text())
    with open(REPO / "iupac_to_cid.pickle", "rb") as f:
        assert pickle.load(f) == lookup
    groups = (REPO / "groups.txt").read_text()
    table = (REPO / "database_unsafe.txt").read_text()
    for m, r in NAMES.items():
        assert BASE[m]["iupac"] == r["name_v0.52"] != r["name"] and lookup[r["name"]] == lookup[r["name_v0.52"]] == m
        assert f"{m}; \t {r['name']} \t;" in groups and f"{m}; {BASE[m]['smiles']}; {r['name']};" in table
