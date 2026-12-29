"""Convert experimental partition, Henry's law, and vapor-pressure/solubility data to a hydration free energy.

Convention: dG_hyd = -RT ln(c_aq / c_gas) for the neutral solute, standard state 1 M (ideal gas) -> 1 M (ideal
dilute aqueous solution), reported at 298.15 K in kcal/mol. This matches FreeSolv.

Every determination in a molecule record carries an `inputs` mapping; `dg_from_inputs` turns it into
(dG at 298.15 K, sigma) so that no agent computes a free energy by hand. See curation/README.md for the method.
"""
from __future__ import annotations

import math

R_J = 8.314462618  # J/(mol K)
CAL = 4184.0  # J per kcal
T0 = 298.15
ATM = 101325.0  # Pa
MMHG = 133.322387415  # Pa
NO_DH_SIGMA_PER_K = 0.03  # kcal/mol per K of temperature offset when no enthalpy is available (|dS_hyd| ~ 0.03)
GENERIC_DS_HYD = -0.025  # kcal/(mol K); default entropy of hydration for the temperature shift when dH is unknown
HIGH_SOLUBILITY_M = 0.5  # above this, VP/solubility is not ideal-dilute; needs high_solubility_ok and a reason

TIER_DEFAULT_SIGMA = {"A": 0.15, "B": 0.35, "C": 0.40, "D": 0.60}

PRESSURE = {"Pa": 1.0, "kPa": 1e3, "bar": 1e5, "atm": ATM, "mmHg": MMHG, "Torr": ATM / 760.0, "mTorr": ATM / 760.0e3}


def rt_kcal(T: float) -> float:
    return R_J * T / CAL


def kaw_cc(form: str, value: float, T: float) -> float:
    """Return dimensionless K_aw = c_gas / c_aq (molar concentrations) at temperature T from a Henry's law quantity.

    Forms (Sander 2023 notation where it exists):
      Kaw_cc        c_gas/c_aq, dimensionless
      Kwa_cc        c_aq/c_gas, dimensionless (Abraham K_w; also 'Ostwald' for gases)
      log10_Kwa_cc  log10(c_aq/c_gas) (Abraham log K_w)
      Hcp_mol_m3_Pa c_aq/p, mol/(m3 Pa)
      Hcp_M_atm     c_aq/p, M/atm
      Hcp_mol_kg_atm c_aq/p, mol/(kg atm) (molal; converted with the density of water)
      Hpc_atm_m3_mol p/c_aq, atm m3/mol
      Hpc_Pa_m3_mol p/c_aq, Pa m3/mol
      Hpc_atm_M     p/c_aq, atm/M (= atm L/mol)
      Hpx_atm       p/x_aq, atm (mole-fraction Henry constant; dilute water, 55.34 M at 298 K)
    """
    rt_pa = R_J * T  # Pa m3/mol
    if form == "Kaw_cc":
        return value
    if form == "Kwa_cc":
        return 1.0 / value
    if form == "log10_Kwa_cc":
        return 10.0 ** (-value)
    if form == "Hcp_mol_m3_Pa":
        return 1.0 / (value * rt_pa)
    if form == "Hcp_M_atm":
        return kaw_cc("Hcp_mol_m3_Pa", value * 1000.0 / ATM, T)
    if form == "Hcp_mol_kg_atm":
        return kaw_cc("Hcp_M_atm", value * water_density(T), T)
    if form == "Hpc_atm_m3_mol":
        return value * ATM / rt_pa
    if form == "Hpc_Pa_m3_mol":
        return value / rt_pa
    if form == "Hpc_atm_M":
        return kaw_cc("Hpc_atm_m3_mol", value / 1000.0, T)
    if form == "Hpx_atm":
        c_water = water_molarity(T)  # mol/L
        return kaw_cc("Hpc_atm_M", value / c_water, T)
    raise ValueError(f"unknown Henry form {form!r}")


def water_density(T: float) -> float:
    """kg/L, linear about 298.15 K (0.99705); adequate (<0.1%) between 278 and 318 K."""
    return 0.99705 * (1.0 - 2.6e-4 * (T - T0))


def water_molarity(T: float) -> float:
    """Molarity of pure water (mol/L); density from the Kell (1975) fit is overkill here, so use 0.99705 g/mL at
    298.15 K and a linear 2.6e-4 /K expansion; adequate (<0.1%) between 278 and 318 K."""
    rho = 0.99705 * (1.0 - 2.6e-4 * (T - T0))
    return rho * 1000.0 / 18.01528


def solubility_molar(value: float, units: str, mw: float | None) -> float:
    if units == "M":
        return value
    if units in ("g_L", "mg_L", "mg_mL", "ug_mL"):
        if not mw:
            raise ValueError("molecular weight needed for mass solubility")
        g_per_l = {"g_L": 1.0, "mg_L": 1e-3, "mg_mL": 1.0, "ug_mL": 1e-3}[units] * value
        return g_per_l / mw
    if units == "log10_M":
        return 10.0 ** value
    raise ValueError(f"unknown solubility units {units!r} (convert mole fraction or molality by hand, with a note)")


def shift_pressure(p: float, T_from: float, T_to: float, dh_kj: float) -> float:
    """Clausius-Clapeyron shift of a vapor or sublimation pressure with a constant enthalpy (kJ/mol)."""
    return p * math.exp(dh_kj * 1e3 / R_J * (1.0 / T_from - 1.0 / T_to))


def neutral_fraction(pH: float, pKa: float, kind: str) -> float:
    if kind == "acid":
        return 1.0 / (1.0 + 10.0 ** (pH - pKa))
    if kind == "base":
        return 1.0 / (1.0 + 10.0 ** (pKa - pH))
    raise ValueError(kind)


def dh_cc_kcal(inp: dict, T: float) -> float | None:
    """Enthalpy of hydration on the concentration-ratio (1 M/1 M) basis, kcal/mol, or None.

    Inputs: dh_hyd_kcal with dh_basis 'Hcp' (default: van 't Hoff enthalpy of a Henry solubility constant c_aq/p, e.g.
    Sander's slope or a paper's K_H in M/atm) or 'Kaw' (already on the concentration basis); or dlnH_dinvT_K, Sander's
    d ln(Hcp)/d(1/T) in K. Hcp = Kwa / RT, so dH_cc = dH_Hcp + RT.
    """
    if "dlnH_dinvT_K" in inp:
        dh = -R_J * float(inp["dlnH_dinvT_K"]) / CAL
        basis = "Hcp"
    elif inp.get("dh_hyd_kcal") is not None:
        dh = float(inp["dh_hyd_kcal"])
        basis = inp.get("dh_basis", "Hcp")
    else:
        return None
    if basis == "Hcp":
        return dh + rt_kcal(T)
    if basis == "Kaw":
        return dh
    raise ValueError(f"unknown dh_basis {basis!r}")


def dg_to_298(dg: float, T: float, dh_hyd_kcal: float | None) -> tuple[float, float]:
    """Return (dG at 298.15 K, extra sigma). Gibbs-Helmholtz with a constant measured dH if given; otherwise shift
    with the generic entropy of hydration (dG(T0) = dG(T) - dS (T0 - T)) and add NO_DH_SIGMA_PER_K per K to sigma."""
    if abs(T - T0) < 0.5:
        return dg, 0.0
    if dh_hyd_kcal is not None:
        return dg * T0 / T + dh_hyd_kcal * (1.0 - T0 / T), 0.0
    return dg - GENERIC_DS_HYD * (T0 - T), NO_DH_SIGMA_PER_K * abs(T - T0)


def dg_from_inputs(inp: dict, tier: str) -> tuple[float, float]:
    """Return (dG_hyd at 298.15 K in kcal/mol, sigma in kcal/mol) for one determination's `inputs`.

    kind: henry | vp_solubility | gamma_inf | dg
    gamma_inf takes gamma: [[T_K, value], ...] and psat_kPa_298: [independent vapor pressures at 298.15 K],
    or psat_kPa: [one vapor pressure per gamma, same temperatures], when gamma * p is extrapolated to 298.15 K.
    Optional keys for all kinds:
      rel_sigma / rel_sigma_95   relative 1-sigma (or 95% half-width) of K or H, as stated by the source
      sigma_kcal / sigma_kcal_95 1-sigma (or 95% half-width) in kcal/mol, as stated by the source
      dh_hyd_kcal                measured enthalpy of hydration, for the temperature shift
      neutral: {pH, pKa, kind: acid|base}  the measured quantity includes ionized solute; corrected to neutral
      hydrate: {K_h, K_h_rel_sigma}        the measured quantity includes the hydrate (gem-diol); corrected to the
                                           unhydrated species: Kaw_intrinsic = Kaw_effective * (1 + K_h)
      dh_basis: Hcp (default) | Kaw      basis of dh_hyd_kcal; or dlnH_dinvT_K (Sander's slope, K) instead
      T_range_K: [lo, hi]                measured temperature range of a compiled/fitted 298 K value (extrapolation sigma)
      compiler_rel_sigma                 a compiler's relative error; kept as a floor on sigma if larger than the default
    vp_solubility also takes dH_phase_sigma_kJ (propagated), P_T_range_K (range of the pressure fit, extrapolation
    sigma), high_solubility_ok (required above 0.5 M), and lists for P and S (independent measurements).
    dg takes standard_state: 1M/1M | 1atm/1M | 1bar/1M | 1atm/1molal | 1bar/1molal, and units kcal | kJ.
    """
    kind = inp["kind"]
    T = float(inp.get("T_K", T0))
    if kind == "henry":
        kaw = kaw_cc(inp["form"], float(inp["value"]), T)
    elif kind == "vp_solubility":
        # P and S may be lists of independent measurements (same units and temperature): the cycle uses their
        # geometric means, and the spread of each list (sample SD of ln) is added to sigma, so the result does not
        # depend on an arbitrary pairing of pressures with solubilities.
        T_p, T = float(inp["P_T_K"]), float(inp["S_T_K"])
        ps = [float(x) * PRESSURE[inp["P_units"]] for x in (inp["P"] if isinstance(inp["P"], list) else [inp["P"]])]
        ss = [solubility_molar(float(x), inp["S_units"], inp.get("MW"))
              for x in (inp["S"] if isinstance(inp["S"], list) else [inp["S"]])]
        def _sd(v):
            if len(v) < 2:
                return 0.0
            m = sum(math.log(x) for x in v) / len(v)
            return math.sqrt(sum((math.log(x) - m) ** 2 for x in v) / (len(v) - 1))
        extra_pair = rt_kcal(T) * math.hypot(_sd(ps), _sd(ss))
        p = math.exp(sum(math.log(x) for x in ps) / len(ps))
        extra_phase = 0.0
        if abs(T_p - T) >= 0.5:
            if "dH_phase_kJ" not in inp:
                raise ValueError("vapor pressure and solubility at different T need dH_phase_kJ")
            p = shift_pressure(p, T_p, T, float(inp["dH_phase_kJ"]))
            extra_phase = rt_kcal(T) * float(inp.get("dH_phase_sigma_kJ", 0.0)) * 1e3 / R_J * abs(1 / T_p - 1 / T)
        if "P_T_range_K" in inp:  # pressure extrapolated from a fit: heat-capacity term, 0.003 kcal/mol per K
            lo, hi = sorted(float(x) for x in inp["P_T_range_K"])
            extra_phase = math.hypot(extra_phase, 0.003 * max(0.0, lo - T, T - hi))
        s_m = math.exp(sum(math.log(x) for x in ss) / len(ss))
        if s_m > HIGH_SOLUBILITY_M and not inp.get("high_solubility_ok"):
            raise ValueError(f"solubility {s_m:.2f} M is not ideal-dilute; set high_solubility_ok and give the reason")
        kaw = p / (R_J * T) / (s_m * 1000.0)
    elif kind == "gamma_inf":
        # limiting activity coefficient (mole-fraction basis, pure-liquid reference) times the vapor pressure at 25 C
        pts = sorted((float(t), float(g)) for t, g in inp["gamma"])
        x = [1 / t - 1 / T0 for t, _ in pts]
        own = inp.get("psat_kPa")  # vapor pressures at the same temperatures: extrapolate gamma * p, the Henry constant
        if own:
            if len(own) != len(pts) or [float(t) for t, _ in inp["gamma"]] != [t for t, _ in pts]:
                raise ValueError("psat_kPa needs one value for each gamma, in order of increasing temperature")
            pts = [(t, g * float(p)) for (t, g), p in zip(pts, own)]
        y = [math.log(g) for _, g in pts]
        mx, my = sum(x) / len(x), sum(y) / len(y)
        sxx = sum((a - mx) ** 2 for a in x)
        slope = sum((a - mx) * (b - my) for a, b in zip(x, y)) / sxx if pts[-1][0] - pts[0][0] > 4 else 0.0
        ps = [1.0] if own else [float(p) for p in inp["psat_kPa_298"]]
        p = math.exp(sum(math.log(v) for v in ps) / len(ps))
        T = T0
        kaw = kaw_cc("Hpx_atm", math.exp(my - slope * mx) * p * 1000.0 / ATM, T0)
        gap = max(0.0, pts[0][0] - T0, T0 - pts[-1][0])
        extra_phase = 0.01 * gap if gap > 0.5 else 0.0
        extra_pair = 0.0
    elif kind == "dg":
        dg = float(inp["value"]) / (4.184 if inp.get("units", "kcal") == "kJ" else 1.0)
        ss = inp.get("standard_state", "1M/1M")
        if ss not in ("1M/1M", "1atm/1M", "1bar/1M", "1atm/1molal", "1bar/1molal"):
            raise ValueError(f"unsupported standard state {ss!r}")
        gas, aq = ss.split("/")
        if gas in ("1atm", "1bar"):
            # dG(P0 gas -> 1 M aq) = -RT ln(c_aq / (p/P0)) and p/P0 = c_gas * RT/P0 (24.47 L/mol at 1 atm, 298 K),
            # so dG(1 M -> 1 M) = dG(P0 -> 1 M) - RT ln(RT/P0).
            p0 = ATM if gas == "1atm" else 1e5
            dg -= rt_kcal(T) * math.log(R_J * T / p0 * 1000.0)
        if aq == "1molal":  # c (M) = m * rho, so dG(.. -> 1 M) = dG(.. -> 1 molal) - RT ln(rho)
            dg -= rt_kcal(T) * math.log(water_density(T))
        kaw = math.exp(dg / rt_kcal(T))
    else:
        raise ValueError(f"unknown kind {kind!r}")
    if kind not in ("vp_solubility", "gamma_inf"):
        extra_phase = extra_pair = 0.0
    if "neutral" in inp:  # apparent c_aq includes ions; neutral c_aq = f_neutral * apparent c_aq
        n = inp["neutral"]
        kaw = kaw / neutral_fraction(float(n["pH"]), float(n["pKa"]), n["kind"])
    extra_h = 0.0
    if "hydrate" in inp:  # measured c_aq includes the gem-diol; free c_aq = total / (1 + K_h)
        kh = float(inp["hydrate"]["K_h"])
        kaw = kaw * (1.0 + kh)
        extra_h = rt_kcal(T) * float(inp["hydrate"].get("K_h_rel_sigma", 0.0)) * kh / (1.0 + kh)
    dg_T = rt_kcal(T) * math.log(kaw)
    dg298, extra = dg_to_298(dg_T, T, dh_cc_kcal(inp, T))
    # extrapolation beyond the measured temperature range of a Henry constant (e.g. a compiler's 298 K value from a
    # fit to 333-353 K data): 0.01 kcal/mol per K of distance from the range, for unmodelled heat capacity
    extra_x = 0.0
    if "T_range_K" in inp:
        lo, hi = sorted(float(x) for x in inp["T_range_K"])
        extra_x = 0.01 * max(0.0, lo - T0, T0 - hi)
    if "sigma_kcal" in inp:
        sig = float(inp["sigma_kcal"])
    elif "sigma_kcal_95" in inp:
        sig = float(inp["sigma_kcal_95"]) / 1.96
    elif "rel_sigma" in inp:
        sig = rt_kcal(T) * float(inp["rel_sigma"])
    elif "rel_sigma_95" in inp:
        sig = rt_kcal(T) * float(inp["rel_sigma_95"]) / 1.96
    else:
        sig = TIER_DEFAULT_SIGMA[tier]
    if "compiler_rel_sigma" in inp:  # a compiler's error larger than the default is kept as a floor
        sig = max(sig, rt_kcal(T) * float(inp["compiler_rel_sigma"]))
    return dg298, math.sqrt(sig**2 + extra**2 + extra_phase**2 + extra_h**2 + extra_x**2 + extra_pair**2)
