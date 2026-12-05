#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
UPDSF v6.3.0 — T-incorporation coefficient × polymer-length sensitivity sweep.

This is an imposed sensitivity experiment, not a claim that the model derives
T-selective incorporation from first-principles chemistry.

Default design:
  T incorporation multiplier: 0.50, 0.75, 1.00, 1.25, 1.50, 2.00, 3.00
  Polymer length:             10, 25, 50, 100, 200 residues
  Replicates:                  10 paired seeds per condition
  Environment:                 90 C, pH 11, dark, 120 h
  Feed:                        unchanged configured U/T influx
  dt / record interval:        60 s / 300 s

Run from a folder containing UPDSF_v6.3.0.py:
  python chemical_incorporation_length_sweep_v630.py

Optional:
  python chemical_incorporation_length_sweep_v630.py --model /path/to/UPDSF_v6.3.0.py
"""

import argparse
import importlib.util
import os
import sys
from datetime import datetime

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


DEFAULT_MULTIPLIERS = [0.50, 0.75, 1.00, 1.25, 1.50, 2.00, 3.00]
DEFAULT_LENGTHS = [10, 25, 50, 100, 200]


def load_model(path):
    if not os.path.isfile(path):
        raise FileNotFoundError(
            f"Model source not found: {path}\n"
            "Place UPDSF_v6.3.0.py beside this script or pass --model."
        )
    spec = importlib.util.spec_from_file_location("updsf_v630_module", path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Could not load model source: {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    if not hasattr(module, "VSSUFEngine"):
        raise AttributeError("The selected model file has no VSSUFEngine class.")
    return module


def run_one(model, multiplier, polymer_length, seed, args):
    engine = model.VSSUFEngine(
        temperature_C=args.temperature,
        pH_in_situ=args.pH,
        seed=seed,
        max_time_hours=args.hours,
        verbose=False,
        photon_flux=args.photon_flux,
        wavelength_nm=260.0,
        polymer_length=polymer_length,
        lipid_conc=args.lipid_conc,
        lipid_chain_length=18,
        ionic_strength_M=0.1,
        Ca_mM=1.0,
        record_interval_seconds=args.record_interval,
        dt=args.dt,
        strand_state="dsDNA",
        use_incorporation_bias=False,
        use_fidelity_advantage=False,
        equalize_ut_pools=False,
        disable_compartments=False,
        influx_mode="configured",
        initial_pool_mode="configured",
        min_valid_ut_count=10.0,
    )

    # Apply the multiplier only to T's incorporation-choice weight.
    # All other nucleotide weights, configured influxes, and kinetic rates
    # remain unchanged. At multiplier=1.0 this is the neutral-weight control.
    original_bias = engine._incorporation_bias
    engine._incorporation_bias = (
        lambda base, _original=original_bias:
        _original(base) * (multiplier if base == "T" else 1.0)
    )

    engine.run()
    return {
        "multiplier_T_incorporation": float(multiplier),
        "polymer_length": int(polymer_length),
        "seed": int(seed),
        "temperature_C": float(args.temperature),
        "pH_in_situ": float(args.pH),
        "photon_flux": float(args.photon_flux),
        "hours": float(args.hours),
        "dt_seconds": float(args.dt),
        "input_T_fraction": float(engine._pool_influx_T_frac()),
        "final_free_T_fraction": float(engine.get_free_TU_ratio()),
        "final_DNA_T_fraction": float(engine.get_dna_TU_fraction()),
        "final_DNA_T_fraction_all_species": float(engine.get_final_thymine_fraction()),
        "CSI_final": float(engine.get_chemical_selection_index()),
        "CSI_peak": float(engine.peak_csi()),
        "CSI_time_to_peak_h": float(engine.time_to_peak_csi_h()),
        "direct_DNA_vs_free_TU": float(engine.get_dna_TU_over_free_TU()),
        "pool_drift": float(engine.get_pool_drift_factor()),
        "total_DNA_molecules": int(engine.total_dna()),
        "total_DNA_residues": int(engine.total_dna_residues()),
        "polymerization_events": int(engine.polymerization_events),
        "hydrolysis_events": int(engine.hydrolysis_events),
        "UV_damage_events": int(engine.uv_damage_events),
        "lipid_entry_events": int(engine.lipid_entry_events),
        "clay_adsorption_events": int(engine.clay_adsorption_events),
        "residue_survival": float(engine.get_residue_survival()),
        "cohort_survival": float(engine.get_final_survival_fraction()),
        "max_abs_mass_balance_rel_error": float(engine.max_abs_rel_error()),
        "max_abs_consumed_identity_residual": float(engine.max_abs_consumed_residual()),
        "regime": str(engine.get_regime()),
        "CSI_regime": str(engine.csi_regime()),
    }


def summarize(raw):
    numeric = [
        c for c in raw.select_dtypes(include=[np.number]).columns
        if c not in {"seed", "polymer_length", "multiplier_T_incorporation"}
    ]
    keys = ["polymer_length", "multiplier_T_incorporation"]
    summary = (
        raw.groupby(keys, dropna=False)[numeric]
        .agg(["mean", "std", "count"])
        .reset_index()
    )
    summary.columns = [
        "_".join(str(x) for x in col if str(x) != "")
        if isinstance(col, tuple) else col
        for col in summary.columns
    ]
    regimes = (
        raw.groupby(keys)["regime"]
        .agg(lambda x: ";".join(f"{k}:{v}" for k, v in x.value_counts().sort_index().items()))
        .reset_index(name="regime_counts")
    )
    csi_regimes = (
        raw.groupby(keys)["CSI_regime"]
        .agg(lambda x: ";".join(f"{k}:{v}" for k, v in x.value_counts().sort_index().items()))
        .reset_index(name="CSI_regime_counts")
    )
    return summary.merge(regimes, on=keys).merge(csi_regimes, on=keys)


def add_paired_deltas(raw):
    # Compare every multiplier against multiplier=1.0 at the same length and seed.
    baseline = raw[np.isclose(raw["multiplier_T_incorporation"], 1.0)].copy()
    metrics = [
        "final_free_T_fraction", "final_DNA_T_fraction", "CSI_final",
        "direct_DNA_vs_free_TU", "total_DNA_residues", "residue_survival",
        "max_abs_mass_balance_rel_error",
    ]
    baseline = baseline[["polymer_length", "seed"] + metrics].rename(
        columns={m: f"{m}_baseline" for m in metrics}
    )
    paired = raw.merge(baseline, on=["polymer_length", "seed"], how="left", validate="many_to_one")
    for m in metrics:
        paired[f"delta_{m}"] = paired[m] - paired[f"{m}_baseline"]
    return paired


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "UPDSF_v6.3.0.py"))
    parser.add_argument("--outdir", default="UPDSF_T_incorporation_length_sweep_v630")
    parser.add_argument("--replicates", type=int, default=10)
    parser.add_argument("--seed-start", type=int, default=1000)
    parser.add_argument("--hours", type=float, default=120.0)
    parser.add_argument("--temperature", type=float, default=90.0)
    parser.add_argument("--pH", type=float, default=11.0)
    parser.add_argument("--photon-flux", type=float, default=0.0)
    parser.add_argument("--dt", type=float, default=60.0)
    parser.add_argument("--record-interval", type=float, default=300.0)
    parser.add_argument("--lipid-conc", type=float, default=0.05)
    parser.add_argument("--multipliers", type=float, nargs="+", default=DEFAULT_MULTIPLIERS)
    parser.add_argument("--lengths", type=int, nargs="+", default=DEFAULT_LENGTHS)
    args = parser.parse_args()

    if args.replicates < 2:
        raise ValueError("--replicates must be >= 2 for replicate SDs.")
    if any(x <= 0 for x in args.multipliers):
        raise ValueError("All T incorporation multipliers must be > 0.")
    if any(x < 2 for x in args.lengths):
        raise ValueError("All polymer lengths must be >= 2.")
    if not any(np.isclose(x, 1.0) for x in args.multipliers):
        raise ValueError("Include multiplier 1.0 as the paired baseline.")

    model = load_model(args.model)
    os.makedirs(args.outdir, exist_ok=True)
    total_runs = len(args.multipliers) * len(args.lengths) * args.replicates
    print("=" * 76)
    print("UPDSF v6.3.0 — T incorporation multiplier × polymer length")
    print(f"Runs: {total_runs} | replicates/condition: {args.replicates}")
    print(f"Multipliers: {args.multipliers}")
    print(f"Polymer lengths: {args.lengths}")
    print(f"Environment: {args.temperature} C, pH {args.pH}, {args.hours} h, dark={args.photon_flux == 0}")
    print("Feed: configured U/T influx unchanged in every condition")
    print("=" * 76)

    rows = []
    completed = 0
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    raw_path = os.path.join(args.outdir, f"chemical_incorporation_length_raw_{timestamp}.csv")

    for length in args.lengths:
        for multiplier in args.multipliers:
            for rep in range(args.replicates):
                seed = args.seed_start + rep
                row = run_one(model, multiplier, length, seed, args)
                rows.append(row)
                completed += 1
                if completed % 10 == 0 or completed == total_runs:
                    print(f"Progress: {completed}/{total_runs} runs")
                    pd.DataFrame(rows).to_csv(raw_path, index=False)

    raw = pd.DataFrame(rows)
    raw.to_csv(raw_path, index=False)
    summary = summarize(raw)
    summary_path = os.path.join(args.outdir, f"chemical_incorporation_length_summary_{timestamp}.csv")
    summary.to_csv(summary_path, index=False)

    paired = add_paired_deltas(raw)
    paired_path = os.path.join(args.outdir, f"chemical_incorporation_length_paired_{timestamp}.csv")
    paired.to_csv(paired_path, index=False)

    # Compact paired-delta summary (mean and SD across matched seeds).
    delta_cols = [c for c in paired.columns if c.startswith("delta_")]
    paired_summary = (
        paired.groupby(["polymer_length", "multiplier_T_incorporation"])[delta_cols]
        .agg(["mean", "std", "count"])
        .reset_index()
    )
    paired_summary.columns = [
        "_".join(str(x) for x in col if str(x) != "")
        if isinstance(col, tuple) else col
        for col in paired_summary.columns
    ]
    paired_summary_path = os.path.join(args.outdir, f"chemical_incorporation_length_paired_summary_{timestamp}.csv")
    paired_summary.to_csv(paired_summary_path, index=False)

    # Plot mean DNA T/(U+T) and CSI against the imposed T weight, one line per length.
    for metric, ylabel, filename in [
        ("final_DNA_T_fraction", "Final DNA T/(U+T)", "DNA_T_fraction_by_multiplier.png"),
        ("CSI_final", "Final chemical selection index (CSI)", "CSI_by_multiplier.png"),
    ]:
        fig, ax = plt.subplots(figsize=(8.5, 5.5))
        for length in args.lengths:
            sub = summary[summary["polymer_length"] == length].sort_values("multiplier_T_incorporation")
            x = sub["multiplier_T_incorporation"].to_numpy()
            y = sub[f"{metric}_mean"].to_numpy()
            sd = sub[f"{metric}_std"].fillna(0).to_numpy()
            ax.errorbar(x, y, yerr=sd, marker="o", capsize=3, label=f"L={length}")
        ax.set_xlabel("Imposed T incorporation-choice multiplier")
        ax.set_ylabel(ylabel)
        ax.set_xscale("log", base=2)
        ax.grid(True, alpha=0.25)
        ax.legend(title="Polymer length")
        fig.tight_layout()
        fig.savefig(os.path.join(args.outdir, filename), dpi=300)
        plt.close(fig)

    metadata_path = os.path.join(args.outdir, f"experiment_metadata_{timestamp}.txt")
    with open(metadata_path, "w", encoding="utf-8") as f:
        f.write("UPDSF v6.3.0 — T incorporation × polymer length sensitivity experiment\n")
        f.write(f"Model source: {os.path.abspath(args.model)}\n")
        f.write(f"Replicates: {args.replicates}; seed_start: {args.seed_start}\n")
        f.write(f"Multipliers: {args.multipliers}\nPolymer lengths: {args.lengths}\n")
        f.write(f"Temperature_C: {args.temperature}; pH: {args.pH}; hours: {args.hours}\n")
        f.write(f"Photon flux: {args.photon_flux}; dt_s: {args.dt}; record_interval_s: {args.record_interval}\n")
        f.write("U/T influx: configured model values; unchanged across all scenarios.\n")
        f.write("T incorporation weight alone is multiplied; other base weights remain unchanged.\n")
        f.write("Multiplier=1.0 is the neutral T-weight baseline at each polymer length and matched seed.\n")
        f.write("All reported T-incorporation multipliers are imposed sensitivity parameters, not inferred natural constants.\n")
        f.write("Mass balance and consumed-identity residuals are recorded for every run.\n")

    print("\nFinished.")
    print("Raw:", raw_path)
    print("Summary:", summary_path)
    print("Paired raw:", paired_path)
    print("Paired summary:", paired_summary_path)
    print("Metadata:", metadata_path)
    print("Plots: DNA_T_fraction_by_multiplier.png, CSI_by_multiplier.png")
    print("Maximum mass-balance relative error:", f"{raw['max_abs_mass_balance_rel_error'].max():.3e}")


if __name__ == "__main__":
    main()
