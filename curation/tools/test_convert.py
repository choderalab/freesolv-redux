"""Tests for convert.py and consensus.py. Reference values are the hand calculations in the 2026-12-07 spot check
(chloropicrin and 1,4-benzoquinone), made independently of this module."""
import math

import pytest

from consensus import low_trust_conflicts, trust_sigma
from consensus import combine, consensus, suggest_decision
from convert import T0, dg_from_inputs, kaw_cc, neutral_fraction, rt_kcal


def dg(inp, tier="A"):
    return dg_from_inputs(inp, tier)[0]


@pytest.mark.parametrize("inp,expected", [
    ({"kind": "henry", "form": "Kaw_cc", "value": 0.084}, -1.47),                  # Kawamoto & Urano 1989
    ({"kind": "henry", "form": "Hpc_atm_M", "value": 2.1}, -1.45),                 # Worthington & Wade 2007
    ({"kind": "henry", "form": "Hcp_mol_m3_Pa", "value": 4.0e-3}, -1.36),         # Welke 1998 via Sander
    ({"kind": "henry", "form": "Hpc_atm_m3_mol", "value": 2.05e-3}, -1.47),       # HENRYWIN value
    ({"kind": "vp_solubility", "P": 23.8, "P_units": "mmHg", "P_T_K": T0,
      "S": 2300, "S_units": "mg_L", "MW": 164.38, "S_T_K": T0}, -1.42),
])
def test_chloropicrin(inp, expected):
    assert dg(inp) == pytest.approx(expected, abs=0.006)


def test_benzoquinone():
    # Wolfenden 1987 at 20 C: -5.79 unshifted (hand value); default shift with dS = -0.025 kcal/(mol K) adds +0.125
    assert dg({"kind": "henry", "form": "Kaw_cc", "value": 4.80e-5, "T_K": 293.15}) == pytest.approx(-5.79 + 0.125,
                                                                                                    abs=0.006)
    # Lukashenko 1969 0.268 mmHg at 23 C shifted with dH_sub 66.7 kJ/mol; Granger & Nelson 1921 0.127 M
    v = dg({"kind": "vp_solubility", "P": 0.268, "P_units": "mmHg", "P_T_K": 296.15, "dH_phase_kJ": 66.7,
            "S": 0.127, "S_units": "M", "S_T_K": T0}, "B")
    assert v == pytest.approx(-5.27, abs=0.006)
    v = dg({"kind": "vp_solubility", "P": 15.2, "P_units": "mTorr", "P_T_K": 278.45, "dH_phase_kJ": 66.7,
            "S": 0.127, "S_units": "M", "S_T_K": T0}, "B")
    assert v == pytest.approx(-5.95, abs=0.006)


def test_forms_consistent():
    k = 0.01
    T = T0
    rt = 8.314462618 * T
    assert kaw_cc("Kwa_cc", 1 / k, T) == pytest.approx(k)
    assert kaw_cc("log10_Kwa_cc", -math.log10(k), T) == pytest.approx(k)
    assert kaw_cc("Hpc_Pa_m3_mol", k * rt, T) == pytest.approx(k)
    assert kaw_cc("Hcp_M_atm", 1 / (k * rt) * 101325 / 1000, T) == pytest.approx(k)


def test_temperature_sigma_and_gibbs_helmholtz():
    v, s = dg_from_inputs({"kind": "henry", "form": "Kaw_cc", "value": 1e-3, "T_K": 288.15}, "A")
    assert v == pytest.approx(rt_kcal(288.15) * math.log(1e-3) + 0.025 * 10)
    assert s == pytest.approx(math.hypot(0.15, 0.3))
    v, s = dg_from_inputs({"kind": "henry", "form": "Kaw_cc", "value": 1e-3, "T_K": 288.15, "dh_hyd_kcal": -10.0, "dh_basis": "Kaw"},
                          "A")
    g = rt_kcal(288.15) * math.log(1e-3)
    assert v == pytest.approx(g * T0 / 288.15 - 10.0 * (1 - T0 / 288.15))
    assert s == pytest.approx(0.15)


def test_standard_state_and_neutral():
    # 1 atm gas standard state -> 1 M: subtract RT ln(24.465) = 1.894 kcal/mol at 298.15 K. Cross-check with an
    # independent route: Hcp 5500 M/atm is dG(1 atm/1 M) = -RT ln 5500 = -5.10, and must equal the Henry path.
    assert dg({"kind": "dg", "value": -5.0, "standard_state": "1atm/1M"}) == pytest.approx(-5.0 - 1.894, abs=0.002)
    g_atm = -rt_kcal(T0) * math.log(5500.0)
    assert dg({"kind": "dg", "value": g_atm, "standard_state": "1atm/1M"}) == pytest.approx(
        dg({"kind": "henry", "form": "Hcp_M_atm", "value": 5500.0}), abs=1e-6)
    assert neutral_fraction(7.0, 7.0, "acid") == pytest.approx(0.5)
    a = dg({"kind": "henry", "form": "Kaw_cc", "value": 1e-4})
    b = dg({"kind": "henry", "form": "Kaw_cc", "value": 1e-4, "neutral": {"pH": 7.0, "pKa": 7.0, "kind": "acid"}})
    assert b - a == pytest.approx(rt_kcal(T0) * math.log(2))  # neutral is less soluble than total


def test_new_inputs():
    k = 1e-3
    base = dg({"kind": "henry", "form": "Kaw_cc", "value": k})
    # hydrate: intrinsic K_aw = effective * (1 + K_h); K_h = 1999 -> +RT ln 2000
    h = dg({"kind": "henry", "form": "Kaw_cc", "value": k, "hydrate": {"K_h": 1999.0}})
    assert h - base == pytest.approx(rt_kcal(T0) * math.log(2000.0))
    # molal Henry form: 5500 mol/(kg atm) ~ 5500 * 0.99705 M/atm
    assert dg({"kind": "henry", "form": "Hcp_mol_kg_atm", "value": 5500.0}) == pytest.approx(
        dg({"kind": "henry", "form": "Hcp_M_atm", "value": 5500.0 * 0.99705}))
    # 1 bar gas standard state: RT ln(24.79) = 1.902 kcal/mol
    assert dg({"kind": "dg", "value": -5.0, "standard_state": "1bar/1M"}) == pytest.approx(-5.0 - 1.902, abs=0.002)
    # 95% half-width input
    assert dg_from_inputs({"kind": "henry", "form": "Kaw_cc", "value": k, "rel_sigma_95": 0.196}, "A")[1] == \
        pytest.approx(rt_kcal(T0) * 0.1)
    with pytest.raises(ValueError):  # not ideal-dilute without an explicit override
        dg({"kind": "vp_solubility", "P": 10, "P_units": "Pa", "P_T_K": T0, "S": 1.0, "S_units": "M", "S_T_K": T0})


def _d(dg, sigma, tier="A", method="direct_partition", level="primary", used=True):
    return {"tier": tier, "method": method, "dg": dg, "sigma": sigma, "used": used, "rating": "1",
            "verification": {"status": "verified", "level": level}}


def test_consensus():
    assert combine([1.0], [0.2])["method"] == "single"
    c = combine([1.0, 1.0], [0.2, 0.2])  # identical values: DL SE with a t(1) multiplier
    assert c["value"] == 1.0 and c["sigma"] == pytest.approx(1.8373 * 0.2 / math.sqrt(2), rel=1e-3)
    c = combine([0.0, 0.0, 3.0], [0.1, 0.1, 0.1])
    assert c["method"] == "random_effects_hk" and c["tau"] > 1.0
    # single determination: floored at the tier default; extreme K_aw floored at 0.40
    assert consensus([_d(-5.0, 0.05)])["sigma"] == pytest.approx(0.15)
    assert consensus([_d(-10.2, 0.05)])["sigma"] == pytest.approx(0.40)
    # a paper that was not read adds 0.20 in quadrature; per-determination floor 0.10
    assert consensus([_d(-5.0, 0.3, level="compilation")])["sigma"] == pytest.approx(math.hypot(0.3, 0.2))
    # method split: half the spread between group means
    c = consensus([_d(-2.5, 0.1), _d(-2.5, 0.1), _d(-1.8, 0.2, "B", "vp_solubility"), _d(-1.8, 0.2, "B", "vp_solubility")])
    assert "method_split" in c["floors_applied"] and c["sigma"] >= 0.35 - 1e-9
    dets = [_d(-6.5, 0.6, "D", "compiled"), _d(-5.79, 0.2), {**_d(-2.3, 1.0, "E", "estimate"), "used": False}]
    c = consensus(dets)
    assert c["tiers"] == ["A"] and c["value"] == -5.79
    assert suggest_decision(-6.5, 0.2, c) == "revised_value"          # 0.71 > 2 * hypot(0.2, 0.2)
    assert suggest_decision(-6.0, 0.2, c) == "revised_within_uncertainty"
    assert suggest_decision(-6.5, 0.2, consensus(dets[:1])) == "insufficient_data"


def test_trust():
    d = lambda v, r, src, s=0.1: {**_d(v, s), "rating": r, "source": src}
    assert [trust_sigma(d(-5, r, "x")) for r in "1234"] == [0.0, 0.05, 0.15, 0.30]
    old = d(-6.36, "4", "old", 0.15)
    assert low_trust_conflicts([old, d(-6.91, "2", "a"), d(-6.87, "3", "b")]) == [old]
    assert not low_trust_conflicts([old, d(-6.91, "2", "a")])                          # one better paper is not enough
    assert not low_trust_conflicts([old, d(-6.91, "2", "a"), d(-6.87, "3", "a")])      # nor two values from one paper
    assert not low_trust_conflicts([old, d(-6.91, "2", "a"), d(-6.40, "3", "b")])      # the better papers must agree
    far = d(-5.0, "4", "far", 0.15)
    assert low_trust_conflicts([far, d(-6.91, "2", "a"), d(-6.40, "3", "b")]) == [far]  # unless it is far outside all of them
    assert not low_trust_conflicts([far, d(-6.91, "2", "a"), d(-5.90, "3", "b")])       # further than they are from each other
    assert not low_trust_conflicts([d(-6.6, "4", "mid"), d(-7.4, "2", "a"), d(-5.9, "3", "b")])     # a value between them stays
    assert not low_trust_conflicts([d(-6.80, "4", "old"), d(-6.91, "2", "a"), d(-6.87, "3", "b")])  # a low rating alone is not a reason
    assert not low_trust_conflicts([d(-6.36, "3", "x"), d(-6.91, "2", "a"), d(-6.87, "3", "b")])    # nor is a conflict alone


def test_decision_rules():
    c = {"value": -6.0, "sigma": 0.1, "tiers": ["A"]}
    read = [{"used": True, "verification": {"level": "primary"}}]
    unread = [{"used": True, "verification": {"level": "compilation"}}]
    assert suggest_decision(-6.5, 0.6, c, read) == "revised_value"  # the 0.60 placeholder does not hide a 5 sigma shift
    assert suggest_decision(-6.5, 0.61, c, read) == "revised_within_uncertainty"  # a stated sigma does count
    assert suggest_decision(-6.5, 0.6, c, unread) == "pending_primary"


def test_freesolv_standard_state():
    # Methane, Rettich et al. 1981: 39186 atm (mole-fraction Henry constant) at 298.15 K; FreeSolv lists 2.00
    assert dg({"kind": "henry", "form": "Hpx_atm", "value": 39186}) == pytest.approx(1.994, abs=0.005)
    # A 1 atm gas standard state would differ by RT ln(24.47)
    assert 5.0 - dg({"kind": "dg", "value": 5.0, "standard_state": "1atm/1M"}) == pytest.approx(1.894, abs=0.002)


def test_v3_inputs():
    # enthalpy basis: Sander slope 5000 K -> dH_Hcp = -9.935 kcal/mol; concentration basis adds RT
    from convert import dh_cc_kcal
    assert dh_cc_kcal({"dlnH_dinvT_K": 5000}, T0) == pytest.approx(-8.314462618 * 5000 / 4184 + rt_kcal(T0))
    assert dh_cc_kcal({"dh_hyd_kcal": -10.0, "dh_basis": "Kaw"}, T0) == -10.0
    # P/S lists: geometric means, so the pairing does not matter; spread added to sigma
    a = dg_from_inputs({"kind": "vp_solubility", "P": [1.0, 4.0], "P_units": "Pa", "P_T_K": T0,
                        "S": [0.01, 0.04], "S_units": "M", "S_T_K": T0}, "B")
    b = dg_from_inputs({"kind": "vp_solubility", "P": 2.0, "P_units": "Pa", "P_T_K": T0, "S": 0.02, "S_units": "M",
                        "S_T_K": T0}, "B")
    assert a[0] == pytest.approx(b[0]) and a[1] > b[1]
    # extrapolation sigma: 35 K below a 333-353 K range adds 0.35
    s = dg_from_inputs({"kind": "henry", "form": "Kaw_cc", "value": 1e-3, "T_range_K": [333, 353]}, "A")[1]
    assert s == pytest.approx(math.hypot(0.15, 0.01 * (333 - T0)))
    # compiler error larger than the default is kept as a floor
    s = dg_from_inputs({"kind": "henry", "form": "Kaw_cc", "value": 1e-3, "compiler_rel_sigma": 0.5}, "A")[1]
    assert s == pytest.approx(rt_kcal(T0) * 0.5)


def test_systematic():
    c = consensus([_d(-2.5, 0.1), _d(-2.5, 0.1)], [{"name": "K_h", "sigma": 0.3, "reason": "shared"}])
    assert c["sigma"] >= 0.3 and "systematic" in c["floors_applied"]


def test_gamma_inf():
    # by hand: Kaw = gamma * p / (55.34 mol/dm3 * 1000 * R * T); gamma 100 and 1 kPa give 100000 / 1.37188e8 = 7.289e-4
    v, s = dg_from_inputs({"kind": "gamma_inf", "gamma": [[T0, 100.0]], "psat_kPa_298": [1.0]}, "A")
    assert v == pytest.approx(-rt_kcal(T0) * math.log(1 / 7.289e-4) * 1.0, abs=0.003) and s == pytest.approx(0.15)
    # two temperatures: ln(gamma) is linear in 1/T, so the geometric mean applies midway in 1/T
    t1, t2 = 1 / (1 / T0 + 1e-4), 1 / (1 / T0 - 1e-4)
    w = dg_from_inputs({"kind": "gamma_inf", "gamma": [[t1, 50.0], [t2, 200.0]], "psat_kPa_298": [1.0]}, "A")[0]
    assert w == pytest.approx(v, abs=0.001)


def test_gamma_inf_with_pressures_at_the_same_temperatures():
    # ln(gamma * p) is linear in 1/T: points mirrored about 1/T0 give the geometric mean of 50 * 1 and 200 * 1
    t1, t2 = 1 / (1 / T0 + 1e-4), 1 / (1 / T0 - 1e-4)
    a = dg_from_inputs({"kind": "gamma_inf", "gamma": [[t1, 100.0], [t2, 100.0]], "psat_kPa": [0.5, 2.0]}, "A")[0]
    b = dg_from_inputs({"kind": "gamma_inf", "gamma": [[T0, 100.0]], "psat_kPa_298": [1.0]}, "A")[0]
    assert abs(a - b) < 1e-6
