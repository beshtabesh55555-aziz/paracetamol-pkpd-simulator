"""Paracetamol Multi-Scale PK/PD & Hepatocyte GSH-NAPQI Core Package."""

from typing import Any

__all__ = [
    "CLINICAL_PRESETS",
    "CRITICAL_GSH_THRESHOLD_PCT",
    "KM_CYP",
    "KM_GLUC",
    "KM_SULF",
    "MW_PARACETAMOL",
    "NAPQI_UMOL_PER_MG",
    "SimulationParams",
    "THERAPEUTIC_MAX_MG_L",
    "THERAPEUTIC_MIN_MG_L",
    "analytical_one_compartment_concentration",
    "get_preset_params",
    "pathway_rates_mg_h",
    "rumack_matthew_line",
    "simulate_paracetamol",
]


def __getattr__(name: str) -> Any:
    if name in __all__:
        from . import paracetamol_model

        return getattr(paracetamol_model, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
