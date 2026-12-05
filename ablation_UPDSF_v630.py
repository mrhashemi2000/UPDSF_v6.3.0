#!/usr/bin/env python3
"""
UPDSF v6.3.0 — paired-seed ablation study
-----------------------------------------
Runs the baseline and one-factor-at-a-time controls at the v6.3.0
reported optimum (90 C, in-situ pH 11, dark vent by default).

Ablations:
  equal_UT_pools       Equalizes initial U/T pools and U/T influx.
  no_compartments      Disables clay/lipid compartmentalization.
  no_influx            Sets external nucleotide influx to zero.
  matched_influx       Makes U/T influx composition match the initial pool.
  UV_surface           Changes only photon flux from dark vent to 1e16.

All conditions use the same seed for a given replicate (paired seeds).
The script reports CSI and its direct/pool-drift components separately.
It does not interpret enrichment as Darwinian evolution.
"""

from __future__ import annotations

import argparse
import importlib.util
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd


HERE = Path(__file__).resolve().parent
DEFAULT_MODEL = HERE / "UPDSF_v6.3.0.py"


def load_model(model_path: Path):
    spec = importlib.util.spec_from_file_location("updsf_v630", model_path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load model file: {model_path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def conditions():
    # One change at a time relative to the baseline wherever possible.
    return [
        {
            "condition": "baseline_vent",
            "description": "Configured pools/influx, compartments on, UV off",
            "photon_flux": 0.0,
            "equalize_ut_pools": False,
            "disable_compartments": False,
            "influx_mode": "configured",
            "initial_pool_mode": "configured",
        },
        {
            "condition": "equal_UT_pools",
            "description": "Equal initial U/T pools and U/T influx",
            "photon_flux": 0.0,
            "equalize_ut_pools": True,
            "disable_compartments": False,
            "influx_mode": "configured",
            "initial_pool_mode": "configured",
        },
        {
            "condition": "no_compartments",
            "description": "Clay and lipid compartmentalization disabled",
            "photon_flux": 0.0,
            "equalize_ut_pools": False,
            "disable_compartments": True,
            "influx_mode": "configured",
            "initial_pool_mode": "configured",
        },
        {
            "condition": "no_influx",
            "description": "No external nucleotide influx",
            "photon_flux": 0.0,
            "equalize_ut_pools": False,
            "disable_compartments": False,
            "influx_mode": "none",
            "initial_pool_mode": "configured",
        },
        {
            "condition": "matched_influx",
            "description": "U/T influx ratio matched to initial U/T pool ratio",
            "photon_flux": 0.0,
            "equalize_ut_pools": False,
            "disable_compartments": False,
            "influx_mode": "match_initial",
            "initial_pool_mode": "configured",
        },
        {
            "condition": "UV_surface",
            "description": "Surface comparison: photon flux 1e16",
            "photon_flux": 1e16,
            "equalize_ut_pools": False,
            "disable_compartments": False,
            "influx_mode": "configured",
            "initial_pool_mode": "configured",
        },
    ]


def safe_call(obj, method_name):
    method = getattr(obj, method_name, None)
    if method is None:
        return np.nan
    try:
        value = method()
        return float(value) if value is not None else np.nan
    except (ValueError, ZeroDivisionError, FloatingPointError):
        return np.nan


def run_ablation(model, args):
    rows = []
    seed_base = args.seed_base

    for cond in conditions():
        print(f"\n[{cond['condition']}] {cond['description']}")
        for rep in range(args.replicates):
            # Paired seed policy: same stochastic seed across all conditions
            # within each replicate.
            seed = seed_base + rep * 7919

            engine = model.VSSUFEngine(
                temperature_C=args.temperature,
                pH_in_situ=args.pH,
                seed=seed,
                max_time_hours=args.hours,
                verbose=False,
                photon_flux=cond["photon_flux"],
                wavelength_nm=args.wavelength,
                polymer_length=args.polymer_length,
                lipid_conc=args.lipid_conc,
                record_interval_seconds=args.record_interval,
                dt=args.dt,
                strand_state=args.strand_state,
                use_incorporation_bias=False,
                use_fidelity_advantage=False,
                equalize_ut_pools=cond["equalize_ut_pools"],
                disable_compartments=cond["disable_compartments"],
                influx_mode=cond["influx_mode"],
                initial_pool_mode=cond["initial_pool_mode"],
                min_valid_ut_count=args.min_valid_ut_count,
            )
            engine.run()

            rows.append({
                "condition": cond["condition"],
                "description": cond["description"],
                "replicate": rep,
                "seed": seed,
                "temperature_C": args.temperature,
                "pH_in_situ": args.pH,
                "hours": args.hours,
                "photon_flux": cond["photon_flux"],
                "equalize_ut_pools": cond["equalize_ut_pools"],
                "disable_compartments": cond["disable_compartments"],
                "influx_mode": cond["influx_mode"],
                "initial_pool_mode": cond["initial_pool_mode"],
                "CSI": safe_call(engine, "get_chemical_selection_index"),
                "direct_DNA_vs_free_pool": safe_call(
                    engine, "get_dna_TU_over_free_TU"
                ),
                "pool_drift_factor": safe_call(engine, "get_pool_drift_factor"),
                "free_T_fraction": safe_call(engine, "get_free_TU_ratio"),
                "DNA_T_fraction_UT": safe_call(engine, "get_dna_TU_fraction"),
                "final_T_fraction": safe_call(
                    engine, "get_final_thymine_fraction"
                ),
                "total_DNA": safe_call(engine, "total_dna"),
                "total_DNA_residues": safe_call(engine, "total_dna_residues"),
                "regime": engine.get_regime(),
                "CSI_shape": engine.csi_regime(),
                "peak_CSI": safe_call(engine, "peak_csi"),
                "time_to_peak_CSI_h": safe_call(engine, "time_to_peak_csi_h"),
                "final_survival": safe_call(engine, "get_final_survival"),
                "residue_survival": safe_call(engine, "get_residue_survival"),
                "hydrolysis_events": getattr(engine, "hydrolysis_events", np.nan),
                "UV_damage_events": getattr(engine, "uv_damage_events", np.nan),
                "mass_balance_max_rel_error": safe_call(
                    engine, "max_abs_rel_error"
                ),
                "consumed_identity_max_residual": safe_call(
                    engine, "max_abs_consumed_residual"
                ),
            })

        print(f"  completed {args.replicates} paired-seed replicates")

    return pd.DataFrame(rows)


def summarize(raw: pd.DataFrame) -> pd.DataFrame:
    metrics = [
        "CSI", "direct_DNA_vs_free_pool", "pool_drift_factor",
        "free_T_fraction", "DNA_T_fraction_UT", "final_T_fraction",
        "total_DNA", "peak_CSI", "time_to_peak_CSI_h",
        "final_survival", "residue_survival", "hydrolysis_events",
        "UV_damage_events", "mass_balance_max_rel_error",
        "consumed_identity_max_residual",
    ]
    grouped = raw.groupby("condition", sort=False)
    summary = grouped[metrics].agg(["mean", "std", "count"])
    summary.columns = [f"{metric}_{stat}" for metric, stat in summary.columns]
    summary = summary.reset_index()

    # Paired change from baseline, calculated by replicate/seed.
    baseline = raw.loc[
        raw["condition"] == "baseline_vent",
        ["seed"] + metrics
    ].set_index("seed")
    paired_rows = []
    for condition, frame in raw.groupby("condition", sort=False):
        if condition == "baseline_vent":
            continue
        aligned = frame.set_index("seed")[metrics].join(
            baseline, how="inner", lsuffix="_condition", rsuffix="_baseline"
        )
        result = {"condition": condition}
        for metric in metrics:
            delta = (
                aligned[f"{metric}_condition"] -
                aligned[f"{metric}_baseline"]
            )
            result[f"{metric}_paired_delta_mean"] = delta.mean()
            result[f"{metric}_paired_delta_std"] = delta.std()
        paired_rows.append(result)

    if paired_rows:
        paired = pd.DataFrame(paired_rows)
        summary = summary.merge(paired, on="condition", how="left")
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", type=Path, default=DEFAULT_MODEL)
    parser.add_argument("--outdir", type=Path, default=Path("ablation_v630"))
    parser.add_argument("--replicates", type=int, default=30)
    parser.add_argument("--seed-base", type=int, default=900000)
    parser.add_argument("--temperature", type=float, default=90.0)
    parser.add_argument("--pH", type=float, default=11.0)
    parser.add_argument("--hours", type=float, default=240.0)
    parser.add_argument("--wavelength", type=float, default=260.0)
    parser.add_argument("--polymer-length", type=int, default=100)
    parser.add_argument("--lipid-conc", type=float, default=0.05)
    parser.add_argument("--record-interval", type=float, default=600.0)
    parser.add_argument("--dt", type=float, default=60.0)
    parser.add_argument("--strand-state", default="dsDNA")
    parser.add_argument("--min-valid-ut-count", type=float, default=10.0)
    args = parser.parse_args()

    if args.replicates < 1:
        parser.error("--replicates must be >= 1")
    if not args.model.exists():
        parser.error(f"Model file not found: {args.model}")

    model = load_model(args.model)
    args.outdir.mkdir(parents=True, exist_ok=True)

    raw = run_ablation(model, args)
    summary = summarize(raw)

    raw_path = args.outdir / "ablation_raw_v630.csv"
    summary_path = args.outdir / "ablation_summary_v630.csv"
    raw.to_csv(raw_path, index=False)
    summary.to_csv(summary_path, index=False)

    print("\nAblation summary (mean values):")
    display_cols = [
        "condition", "CSI_mean", "direct_DNA_vs_free_pool_mean",
        "pool_drift_factor_mean", "final_T_fraction_mean",
        "total_DNA_mean", "mass_balance_max_rel_error_mean",
    ]
    print(summary[[c for c in display_cols if c in summary.columns]].to_string(index=False))
    print(f"\nSaved raw replicates: {raw_path}")
    print(f"Saved summary:       {summary_path}")


if __name__ == "__main__":
    main()
