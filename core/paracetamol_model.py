"""
Paracetamol PK/PD simulation module.

Literature citations:
- Prescott LF (1980) Br J Clin Pharmacol 10(Suppl 2):291S-298S
  (Paracetamol PK: F ~ 0.88, Vd ~ 0.9 L/kg, t1/2 ~ 2.0 h;
   elimination fractions ~55% glucuronidation, ~30% sulfation,
   ~10% CYP2E1 oxidation, ~5% unchanged renal).
- Forrest JAH, Clements JA, Prescott LF (1982) Clin Pharmacokinet 7:93-107
  (Therapeutic plasma window 10-20 mg/L; saturable conjugation in overdose
   prolongs half-life).
- Rumack BH, Matthew H (1975) Pediatrics 55(6):871-876
  (Treatment nomogram: 150 mg/L at 4 h and probable toxicity 200 mg/L at 4 h,
   decaying with 4 h half-life up to 24 h).
- Mitchell JR et al. (1973) J Pharmacol Exp Ther 187(1):211-217 &
  Remien CH et al. (2012) Hepatology 56(2):727-734
  (Critical hepatic GSH depletion <30% triggers covalent NAPQI mitochondrial
   protein adducts; NAC restores hepatic GSH synthesis).
- Anderson BJ et al. (2008) Paediatr Anaesth
  (CNS COX/PGHS effect‑site Emax Hill model: ke0 = 1.4 h⁻¹,
   EC50 = 10.0 mg/L, Hill n = 1.6).
"""

import argparse
import json
import math
from dataclasses import asdict, dataclass, fields
from typing import Any, Dict, List, Optional, Tuple

# --------------------------------------------------------------------------- #
# Constants
# --------------------------------------------------------------------------- #
MW_PARACETAMOL = 151.163
NAPQI_UMOL_PER_MG = 1000.0 / MW_PARACETAMOL

KM_GLUC = 85.0
KM_SULF = 38.0
KM_CYP = 450.0

THERAPEUTIC_MIN_MG_L = 10.0
THERAPEUTIC_MAX_MG_L = 20.0
CRITICAL_GSH_THRESHOLD_PCT = 30.0

# --------------------------------------------------------------------------- #
# Data structures
# --------------------------------------------------------------------------- #
@dataclass
class SimulationParams:
    weight_kg: float = 70.0
    dose_mg: float = 1000.0
    n_doses: int = 1
    dose_interval_h: float = 6.0
    bioavailability: float = 0.90
    ka_per_h: float = 2.2
    vd_l_per_kg: float = 0.85
    half_life_ref_h: float = 2.0
    cyp2e1_factor: float = 1.0
    renal_factor: float = 1.0
    gsh_baseline_pct: float = 100.0
    hepatic_gsh_pool_umol: float = 5200.0
    k_gsh_turn_per_h: float = 0.14
    k_conj_per_umol_h: float = 0.015
    k_adduct_per_h: float = 1.0
    nac_enabled: bool = False
    nac_start_h: float = 4.5
    nac_duration_h: float = 16.0
    nac_boost_umol_per_h: float = 4000.0
    k_nac_direct_per_h: float = 25.0
    ke0_per_h: float = 1.4
    ec50_mg_l: float = 10.0
    hill_n: float = 1.6
    emax_pct: float = 100.0
    t_end_h: float = 24.0
    dt_h: float = 0.02

    @property
    def vd_l(self) -> float:
        """Total apparent volume of distribution (L)."""
        return self.vd_l_per_kg * self.weight_kg

    @property
    def ke_ref_per_h(self) -> float:
        """Reference elimination rate constant derived from half‑life."""
        return math.log(2.0) / self.half_life_ref_h

    def to_dict(self) -> Dict[str, Any]:
        """Serialise to a plain dict (useful for JSON output)."""
        return asdict(self)

    @classmethod
    def from_dict(cls, d: Dict[str, Any]) -> "SimulationParams":
        """Create an instance from a dict, ignoring unknown keys."""
        valid = {f.name for f in fields(cls)}
        filtered = {k: v for k, v in d.items() if k in valid}
        return cls(**filtered)  # type: ignore[arg-type]

# --------------------------------------------------------------------------- #
# Helper functions
# --------------------------------------------------------------------------- #
def analytical_one_compartment_concentration(
    t_h: float,
    dose_mg: float = 1000.0,
    bioavailability: float = 0.88,
    ka_per_h: float = 1.8,
    ke_per_h: float = math.log(2.0) / 2.0,
    vd_l: float = 63.0,
    n_doses: int = 1,
    dose_interval_h: float = 6.0,
) -> float:
    """
    Bateman solution with superposition for multiple oral doses.
    Returns plasma concentration (mg/L) at time t_h.
    """
    conc = 0.0
    for k in range(n_doses):
        t_k = t_h - k * dose_interval_h
        if t_k <= 0:
            continue
        if abs(ka_per_h - ke_per_h) < 1e-8:
            # limit when ka ≈ ke
            term = (
                bioavailability
                * dose_mg
                * ka_per_h
                * t_k
                * math.exp(-ke_per_h * t_k)
                / vd_l
            )
        else:
            term = (
                bioavailability
                * dose_mg
                * ka_per_h
                / (vd_l * (ka_per_h - ke_per_h))
                * (math.exp(-ke_per_h * t_k) - math.exp(-ka_per_h * t_k))
            )
        conc += term
    return conc


def rumack_matthew_line(t_h: float, line_mg_l_at_4h: float = 150.0) -> Optional[float]:
    """
    Returns the Rumack‑Matthew nomogram concentration at time t_h.
    Returns None if outside the 4‑24 h window.
    """
    if t_h < 4.0 or t_h > 24.0:
        return None
    return line_mg_l_at_4h * (2.0 ** (-(t_h - 4.0) / 4.0))


def pathway_rates_mg_h(
    c_mg_l: float,
    params: SimulationParams,
    linear_pk_only: bool = False,
) -> Tuple[float, float, float, float]:
    """
    Returns clearance‑based rates (mg/h) for glucuronidation, sulfation,
    CYP2E1 (NAPQI formation) and renal excretion.
    """
    c = max(0.0, c_mg_l)
    cl_tot_ref = params.ke_ref_per_h * params.vd_l

    cl_gluc0 = 0.55 * cl_tot_ref
    cl_sulf0 = 0.30 * cl_tot_ref
    cl_cyp0 = 0.10 * cl_tot_ref * params.cyp2e1_factor
    cl_renal = 0.05 * cl_tot_ref * params.renal_factor

    if linear_pk_only:
        return (
            0.55 * cl_tot_ref * c,
            0.30 * cl_tot_ref * c,
            0.10 * cl_tot_ref * c,
            0.05 * cl_tot_ref * c,
        )

    r_gluc = (cl_gluc0 * KM_GLUC * c) / (KM_GLUC + c)
    r_sulf = (cl_sulf0 * KM_SULF * c) / (KM_SULF + c)
    r_cyp = (cl_cyp0 * KM_CYP * c) / (KM_CYP + c)
    r_ren = cl_renal * c
    return r_gluc, r_sulf, r_cyp, r_ren


# --------------------------------------------------------------------------- #
# Core simulation
# --------------------------------------------------------------------------- #
def simulate_paracetamol(
    params: SimulationParams, linear_pk_only: bool = False
) -> Dict[str, Any]:
    """
    Run a full PK/PD simulation using RK4.
    Returns a dictionary with time‑series and a summary.
    """
    n_steps = int(round(params.t_end_h / params.dt_h)) + 1
    dt = params.dt_h

    # State vector indices for readability
    IDX_GUT = 0
    IDX_CENT = 1
    IDX_EFF = 2
    IDX_GSH = 3
    IDX_NAPQI = 4
    IDX_ADDUCT = 5
    IDX_CUM_GLU = 6
    IDX_CUM_SULF = 7
    IDX_CUM_CYP = 8
    IDX_CUM_RENAL = 9

    # Initialise state
    state: List[float] = [0.0] * 10
    gsh_target = params.hepatic_gsh_pool_umol * (params.gsh_baseline_pct / 100.0)
    state[IDX_GSH] = gsh_target

    # Pre‑compute dose schedule steps
    dose_steps = {
        int(round(k * params.dose_interval_h / dt)): params.bioavailability * params.dose_mg
        for k in range(params.n_doses)
    }

    # Containers for results
    time_series: List[float] = []
    gut_series: List[float] = []
    plasma_series: List[float] = []
    effect_series: List[float] = []
    effect_pct_series: List[float] = []
    rumack_150_series: List[Optional[float]] = []
    rumack_200_series: List[Optional[float]] = []
    gsh_pct_series: List[float] = []
    napqi_series: List[float] = []
    adduct_series: List[float] = []
    hepatotoxicity_series: List[float] = []
    pathway_series: Dict[str, List[float]] = {
        "glucuronidation": [],
        "sulfation": [],
        "cyp2e1_napqi": [],
        "renal": [],
    }

    # ------------------------------------------------------------------- #
    # Derivative function
    # ------------------------------------------------------------------- #
    def deriv(t: float, y: List[float]) -> List[float]:
        # enforce non‑negative compartments
        a_gut = max(0.0, y[IDX_GUT])
        a_central = max(0.0, y[IDX_CENT])
        ce = max(0.0, y[IDX_EFF])
        gsh = max(0.0, y[IDX_GSH])
        napqi = max(0.0, y[IDX_NAPQI])

        c_plasma = a_central / params.vd_l

        r_gluc, r_sulf, r_cyp, r_ren = pathway_rates_mg_h(
            c_plasma, params, linear_pk_only
        )

        da_gut = -params.ka_per_h * a_gut
        da_central = params.ka_per_h * a_gut - (r_gluc + r_sulf + r_cyp + r_ren)

        dce = params.ke0_per_h * (c_plasma - ce)

        nac_active = (
            params.nac_enabled
            and params.nac_start_h <= t <= (params.nac_start_h + params.nac_duration_h)
        )

        r_napqi_form = r_cyp * NAPQI_UMOL_PER_MG
        r_conj = params.k_conj_per_umol_h * napqi * gsh
        r_nac_direct = params.k_nac_direct_per_h * napqi if nac_active else 0.0
        r_adduct = params.k_adduct_per_h * napqi

        r_gsh_homeo = params.k_gsh_turn_per_h * max(0.0, gsh_target - gsh)
        r_gsh_nac = (
            params.nac_boost_umol_per_h
            * max(0.0, 1.0 - gsh / params.hepatic_gsh_pool_umol)
            if nac_active
            else 0.0
        )
        dgsh = r_gsh_homeo + r_gsh_nac - r_conj

        dnapqi = r_napqi_form - r_conj - r_nac_direct - r_adduct
        dadduct = r_adduct

        # cumulative amounts (mg)
        dcum_gluc = r_gluc
        dcum_sulf = r_sulf
        dcum_cyp = r_cyp
        dcum_renal = r_ren

        return [
            da_gut,
            da_central,
            dce,
            dgsh,
            dnapqi,
            dadduct,
            dcum_gluc,
            dcum_sulf,
            dcum_cyp,
            dcum_renal,
        ]

    # ------------------------------------------------------------------- #
    # RK4 integration loop
    # ------------------------------------------------------------------- #
    for step in range(n_steps):
        t = step * dt

        # Apply scheduled oral bolus
        if step in dose_steps:
            state[IDX_GUT] += dose_steps[step]

        # Record current state
        c_plasma = max(0.0, state[IDX_CENT]) / params.vd_l
        ce = max(0.0, state[IDX_EFF])
        gsh = max(0.0, state[IDX_GSH])
        napqi = max(0.0, state[IDX_NAPQI])
        adduct = max(0.0, state[IDX_ADDUCT])

        # PD effect (analgesic)
        if ce > 0:
            effect_pct = params.emax_pct * (ce ** params.hill_n) / (
                params.ec50_mg_l ** params.hill_n + ce ** params.hill_n
            )
        else:
            effect_pct = 0.0

        # Hepatotoxicity index (empirical)
        hepatotoxicity = 100.0 * adduct / (2500.0 + adduct)

        # Store series
        time_series.append(t)
        gut_series.append(state[IDX_GUT])
        plasma_series.append(c_plasma)
        effect_series.append(ce)
        effect_pct_series.append(effect_pct)
        rumack_150_series.append(rumack_matthew_line(t, 150.0))
        rumack_200_series.append(rumack_matthew_line(t, 200.0))
        gsh_pct_series.append(100.0 * gsh / params.hepatic_gsh_pool_umol)
        napqi_series.append(napqi)
        adduct_series.append(adduct)
        hepatotoxicity_series.append(hepatotoxicity)

        r_gluc, r_sulf, r_cyp, r_ren = pathway_rates_mg_h(c_plasma, params, linear_pk_only)
        pathway_series["glucuronidation"].append(r_gluc)
        pathway_series["sulfation"].append(r_sulf)
        pathway_series["cyp2e1_napqi"].append(r_cyp)
        pathway_series["renal"].append(r_ren)

        # RK4 step (advance only if not at final recorded point)
        if step < n_steps - 1:
            k1 = deriv(t, state)
            y2 = [y + 0.5 * dt * k for y, k in zip(state, k1)]
            k2 = deriv(t + 0.5 * dt, y2)
            y3 = [y + 0.5 * dt * k for y, k in zip(state, k2)]
            k3 = deriv(t + 0.5 * dt, y3)
            y4 = [y + dt * k for y, k in zip(state, k3)]
            k4 = deriv(t + dt, y4)

            state = [
                max(0.0, y + (dt / 6.0) * (k1_i + 2 * k2_i + 2 * k3_i + k4_i))
                for y, k1_i, k2_i, k3_i, k4_i in zip(state, k1, k2, k3, k4)
            ]

    # ------------------------------------------------------------------- #
    # Summary calculations
    # ------------------------------------------------------------------- #
    # Cmax / Tmax
    cmax = max(plasma_series)
    tmax = time_series[plasma_series.index(cmax)]

    # AUC (trapezoidal)
    auc = 0.0
    for i in range(1, len(time_series)):
        auc += 0.5 * (plasma_series[i] + plasma_series[i - 1]) * (time_series[i] - time_series[i - 1])

    # Effective half‑life from post‑dose elimination phase
    last_dose_time = (params.n_doses - 1) * params.dose_interval_h
    elim_phase = [
        (t, c)
        for t, c in zip(time_series, plasma_series)
        if t >= last_dose_time + 3.0 and c > 0.5
    ]
    if len(elim_phase) >= 2:
        # linear regression on log‑concentration
        xs = [t for t, _ in elim_phase]
        ys = [math.log(c) for _, c in elim_phase]
        n = len(xs)
        sum_x = sum(xs)
        sum_y = sum(ys)
        sum_xx = sum(x * x for x in xs)
        sum_xy = sum(x * y for x, y in zip(xs, ys))
        denom = n * sum_xx - sum_x ** 2
        if abs(denom) > 1e-12:
            slope = (n * sum_xy - sum_x * sum_y) / denom
            effective_half_life = math.log(2.0) / -slope if slope < 0 else params.half_life_ref_h
        else:
            effective_half_life = params.half_life_ref_h
    else:
        effective_half_life = params.half_life_ref_h

    # Peak effect
    peak_effect = max(effect_pct_series)
    time_in_therapeutic = sum(
        dt
        for c in plasma_series
        if THERAPEUTIC_MIN_MG_L <= c <= THERAPEUTIC_MAX_MG_L
    )

    min_gsh_pct = min(gsh_pct_series)
    time_below_30 = sum(
        dt for pct in gsh_pct_series if pct < CRITICAL_GSH_THRESHOLD_PCT
    )

    final_adduct = adduct_series[-1]
    max_hepato_index = max(hepatotoxicity_series)

    # Pathway fractions (overall amount cleared via each route from RK4 cumulative integrals)
    cum_gluc = state[IDX_CUM_GLU]
    cum_sulf = state[IDX_CUM_SULF]
    cum_cyp = state[IDX_CUM_CYP]
    cum_renal = state[IDX_CUM_RENAL]
    total_cleared = cum_gluc + cum_sulf + cum_cyp + cum_renal
    if total_cleared > 0:
        fractions = {
            "glucuronidation": 100.0 * cum_gluc / total_cleared,
            "sulfation": 100.0 * cum_sulf / total_cleared,
            "cyp2e1_napqi": 100.0 * cum_cyp / total_cleared,
            "renal": 100.0 * cum_renal / total_cleared,
        }
    else:
        fractions = {k: 0.0 for k in pathway_series}

    # Rumack‑Matthew exceedance (clinically defined for single acute ingestion at t >= 4h)
    exceeds_150 = (
        params.n_doses == 1
        and any(
            (r150 is not None and c > r150)
            for c, r150 in zip(plasma_series, rumack_150_series)
        )
    )

    # Risk level logic grounded in hepatic GSH depletion (<30% threshold), covalent adducts & nomogram
    if min_gsh_pct < 15.0 or final_adduct >= 1500.0:
        risk = "SEVERE_HEPATOTOXICITY"
    elif min_gsh_pct < CRITICAL_GSH_THRESHOLD_PCT or exceeds_150:
        risk = "HEPATOTOXIC_RISK"
    elif min_gsh_pct < 60.0 or cmax > 30.0:
        risk = "CAUTION"
    else:
        risk = "SAFE"

    summary = {
        "cmax_mg_l": cmax,
        "tmax_h": tmax,
        "auc_0_t_mg_h_l": auc,
        "effective_half_life_h": effective_half_life,
        "peak_effect_pct": peak_effect,
        "time_in_therapeutic_window_h": time_in_therapeutic,
        "min_gsh_pct": min_gsh_pct,
        "time_below_30pct_gsh_h": time_below_30,
        "final_adduct_umol": final_adduct,
        "max_hepatotoxicity_index_pct": max_hepato_index,
        "pathway_fractions_pct": fractions,
        "exceeds_rumack_150": exceeds_150,
        "risk_level": risk,
    }

    result = {
        "params": params.to_dict(),
        "time_h": time_series,
        "gut_mg": gut_series,
        "plasma_mg_l": plasma_series,
        "effect_site_mg_l": effect_series,
        "analgesic_effect_pct": effect_pct_series,
        "rumack_150_mg_l": rumack_150_series,
        "rumack_200_mg_l": rumack_200_series,
        "gsh_pct": gsh_pct_series,
        "napqi_umol": napqi_series,
        "adduct_umol": adduct_series,
        "hepatotoxicity_index_pct": hepatotoxicity_series,
        "pathway_rates_mg_h": pathway_series,
        "summary": summary,
    }

    return result


# --------------------------------------------------------------------------- #
# Clinical presets
# --------------------------------------------------------------------------- #
CLINICAL_PRESETS: Dict[str, Dict[str, Any]] = {
    "therapeutic_standard": {
        "label_en": "Standard Therapeutic Adult (1 g q6h)",
        "label_uz": "Standart Terapevtik Doza (1 g har 6 soatda)",
        "description_en": "1000 mg oral q6h × 4 doses (4 g/24 h max recommended adult regimen).",
        "description_uz": "1000 mg ichishga har 6 soatda × 4 marta (kattalar uchun sutkalik 4 g me'yor).",
        "params": SimulationParams(dose_mg=1000.0, n_doses=4, dose_interval_h=6.0, t_end_h=24.0),
    },
    "acute_overdose": {
        "label_en": "Acute Overdose (15 g Single Ingestion)",
        "label_uz": "O'tkir Dozani Oshirib Yuborish (15 g bir martalik)",
        "description_en": "Single 15 g toxic ingestion without NAC antidote — sulfation saturates, GSH collapses <30%, NAPQI adducts surge.",
        "description_uz": "NAC antidotisiz bir martalik 15 g toksik doza — sulfatatsiya to'yinadi, GSH <30% ga tushib, NAPQI adduktlari keskin ortadi.",
        "params": SimulationParams(dose_mg=15000.0, n_doses=1, nac_enabled=False, t_end_h=24.0),
    },
    "high_risk_hepatocyte": {
        "label_en": "High-Risk Hepatocyte (CYP2E1 Induction + Low GSH)",
        "label_uz": "Yuqori Xavfli Gepatotsit (CYP2E1 induksiyasi + past GSH)",
        "description_en": "Supratherapeutic dosing (2 g q6h × 3) in chronic alcohol / malnutrition (2.4× CYP2E1, 50% baseline GSH).",
        "description_uz": "Surunkali alkogol yoki malnutritsiya fonida (2.4× CYP2E1, 50% boshlang'ich GSH) 2 g har 6 soatda × 3 marta qabul qilish.",
        "params": SimulationParams(
            dose_mg=2000.0,
            n_doses=3,
            dose_interval_h=6.0,
            cyp2e1_factor=2.4,
            gsh_baseline_pct=50.0,
            t_end_h=24.0,
        ),
    },
    "timely_nac_rescue": {
        "label_en": "Timely NAC Antidote Rescue (15 g + NAC at 4.5 h)",
        "label_uz": "O'z Vaqtida NAC Antidoti (15 g + 4.5-soatda NAC)",
        "description_en": "15 g acute overdose treated with IV N-acetylcysteine at 4.5 h (immediately post 4-h Rumack-Matthew lab level).",
        "description_uz": "15 g o'tkir zaharlanishda 4-soatlik Rumack-Matthew tahlilidan so'ng (4.5-soatda) boshlangan N-atsetilsistein (NAC) terapiyasi.",
        "params": SimulationParams(
            dose_mg=15000.0,
            n_doses=1,
            nac_enabled=True,
            nac_start_h=4.5,
            nac_duration_h=16.0,
            t_end_h=24.0,
        ),
    },
    "delayed_nac_rescue": {
        "label_en": "Delayed NAC Antidote Rescue (15 g + NAC at 16 h)",
        "label_uz": "Kechikib Berilgan NAC Antidoti (15 g + 16-soatda NAC)",
        "description_en": "15 g acute overdose where NAC initiation is delayed to 16 h after irreversible covalent binding has occurred.",
        "description_uz": "15 g o'tkir zaharlanishda NAC terapiyasi 16-soatgacha kechikib, mitoxondrial oqsil adduktlari hosil bo'lgandan so'ng boshlanishi.",
        "params": SimulationParams(
            dose_mg=15000.0,
            n_doses=1,
            nac_enabled=True,
            nac_start_h=16.0,
            nac_duration_h=16.0,
            t_end_h=24.0,
        ),
    },
}


def get_preset_params(preset_id: str) -> SimulationParams:
    """Return a deep‑copied SimulationParams instance for the given preset."""
    preset = CLINICAL_PRESETS.get(preset_id)
    if not preset:
        raise ValueError(f"Preset '{preset_id}' not found.")
    # Use from_dict to ensure a fresh copy
    return SimulationParams.from_dict(preset["params"].to_dict())


# --------------------------------------------------------------------------- #
# Command‑line interface
# --------------------------------------------------------------------------- #
def _build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Run a paracetamol PK/PD simulation and output JSON."
    )
    parser.add_argument(
        "--preset",
        choices=list(CLINICAL_PRESETS.keys()),
        default="therapeutic_standard",
        help="Clinical preset to use.",
    )
    parser.add_argument(
        "--dose-mg",
        type=float,
        help="Override dose (mg) for the simulation (applies to all doses).",
    )
    parser.add_argument(
        "--json",
        action="store_true",
        help="Print the full result as JSON to stdout.",
    )
    return parser


def main() -> None:
    parser = _build_arg_parser()
    args = parser.parse_args()

    params = get_preset_params(args.preset)

    if args.dose_mg is not None:
        params.dose_mg = args.dose_mg

    result = simulate_paracetamol(params)

    if args.json:
        json.dump(result, sys.stdout, indent=2, default=str)
        sys.stdout.write("\n")
    else:
        # Human‑readable brief summary
        summ = result["summary"]
        print(f"Cmax: {summ['cmax_mg_l']:.2f} mg/L at {summ['tmax_h']:.2f} h")
        print(f"Peak analgesic effect: {summ['peak_effect_pct']:.1f}%")
        print(f"Therapeutic exposure: {summ['time_in_therapeutic_window_h']:.2f} h")
        print(f"Min GSH: {summ['min_gsh_pct']:.1f}% (below 30% for {summ['time_below_30pct_gsh_h']:.2f} h)")
        print(f"Max hepatotoxicity index: {summ['max_hepatotoxicity_index_pct']:.1f}%")
        print(f"Risk level: {summ['risk_level']}")


if __name__ == "__main__":
    import sys

    main()
