#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
UPDSF v6.3.0 — Internal T/U selection mechanism experiment
----------------------------------------------------------
Tests three internal mechanisms while keeping the U/T feed ratio unchanged:
  1) lipid-compartment entry selectivity (T partition multiplier),
  2) differential T hydrolysis (T hydrolysis-rate multiplier),
  3) polymerization/incorporation preference for T.

This is a controlled perturbation experiment, not evidence that the imposed
multipliers are experimentally established. The native v6.3.0 U/T kinetics
remain the baseline.

Example:
  python internal_selection_UPDSF_v630.py --replicates 20
  python internal_selection_UPDSF_v630.py --hours 240 --replicates 30
"""

import argparse
import importlib.util
import itertools
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd


def load_model(path):
    spec = importlib.util.spec_from_file_location("updsf_v630", path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load model: {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def build_scenarios():
    """Baseline, one-factor-at-a-time tests, and combined 2x2x2 factorial."""
    scenarios = [{"scenario": "baseline", "lipid_T_entry": 1.0,
                  "T_hydrolysis": 1.0, "T_incorporation": 1.0,
                  "design": "baseline"}]

    # One-factor-at-a-time dose response.
    for mechanism, column in [
        ("lipid_entry", "lipid_T_entry"),
        ("T_hydrolysis", "T_hydrolysis"),
        ("T_incorporation", "T_incorporation"),
    ]:
        for factor in (0.5, 1.5, 2.0):
            row = {"lipid_T_entry": 1.0, "T_hydrolysis": 1.0,
                   "T_incorporation": 1.0}
            row[column] = factor
            row.update(scenario=f"{mechanism}_x{factor:g}",
                       design="one_factor")
            scenarios.append(row)

    # Combined factorial: low/high selectivity for all three mechanisms.
    for lipid, hydro, incorporation in itertools.product((0.5, 2.0), repeat=3):
        scenarios.append({
            "scenario": f"combined_L{lipid:g}_H{hydro:g}_P{incorporation:g}",
            "lipid_T_entry": lipid,
            "T_hydrolysis": hydro,
            "T_incorporation": incorporation,
            "design": "combined_factorial",
        })
    return scenarios


def apply_mechanisms(engine, scenario):
    """Apply instance-local changes; do not modify the source model."""
    # Mechanism 1: alter only T's partition coefficient into the lipid phase.
    lipid_factor = float(scenario["lipid_T_entry"])
    original_partition = engine.lipid_membrane.get_partition_coefficient

    def partition_with_T_selectivity(base):
        value = original_partition(base)
        return value * lipid_factor if base == "T" else value

    engine.lipid_membrane.get_partition_coefficient = partition_with_T_selectivity

    # Mechanism 2: scale T hydrolysis, then keep compartment rates consistent
    # with the engine's native protection factors.
    hydro_factor = float(scenario["T_hydrolysis"])
    engine.k_hydro["T"] *= hydro_factor
    engine.k_hydro_clay["T"] = engine.k_hydro["T"] / engine.clay_protection
    engine.k_hydro_lipid["T"] = (
        engine.k_hydro["T"] / engine.lipid_protection_factor
    )

    # Mechanism 3: apply an additional T-specific incorporation multiplier.
    # This is a direct perturbation of the selection probability at monomer
    # choice; it does not alter the incoming U/T flux.
    incorporation_factor = float(scenario["T_incorporation"])
    original_bias = engine._incorporation_bias

    def incorporation_with_T_selectivity(base):
        value = original_bias(base)
        return value * incorporation_factor if base == "T" else value

    engine._incorporation_bias = incorporation_with_T_selectivity


def run_one(module, scenario, seed, args):
    # Match the same initial pools, influx, environmental conditions, and
    # stochastic seed across scenarios. Only the three named mechanisms vary.
    engine = module.VSSUFEngine(
        temperature_C=args.temperature,
        pH_in_situ=args.ph,
        seed=seed,
        max_time_hours=args.hours,
        verbose=False,
        photon_flux=args.photon_flux,
        polymer_length=args.polymer_length,
        dt=args.dt,
        record_interval_seconds=args.record_interval,
        use_incorporation_bias=False,
        use_fidelity_advantage=False,
        equalize_ut_pools=False,
        disable_compartments=False,
        influx_mode="configured",
        initial_pool_mode="configured",
    )

    # Capture and verify the unchanged U/T feed composition.
    feed_t_fraction = engine._pool_influx_T_frac()
    apply_mechanisms(engine, scenario)
    engine.run()

    dna_t_fraction = engine.get_dna_TU_fraction()
    free_t_fraction = engine.get_free_TU_ratio()
    csi = engine.get_chemical_selection_index()

    return {
        "scenario": scenario["scenario"],
        "design": scenario["design"],
        "seed": seed,
        "lipid_T_entry_multiplier": scenario["lipid_T_entry"],
        "T_hydrolysis_multiplier": scenario["T_hydrolysis"],
        "T_incorporation_multiplier": scenario["T_incorporation"],
        "input_T_fraction": feed_t_fraction,
        "free_T_fraction": free_t_fraction,
        "DNA_T_fraction": dna_t_fraction,
        "CSI": csi,
        "direct_DNA_vs_free_selectivity": engine.get_dna_TU_over_free_TU(),
        "total_DNA_residues": engine.total_dna_residues(),
        "residue_survival": engine.get_residue_survival(),
        "max_mass_balance_relative_error": engine.max_abs_rel_error(),
        "polymerization_events": engine.polymerization_events,
        "hydrolysis_events": engine.hydrolysis_events,
        "lipid_entry_events": engine.lipid_entry_events,
    }


def main():
    parser = argparse.ArgumentParser(
        description="Test internal T/U selection mechanisms in UPDSF v6.3.0"
    )
    parser.add_argument("--model", default="UPDSF_v6.3.0.py",
                        help="Path to the original UPDSF model file")
    parser.add_argument("--outdir", default="UPDSF_internal_selection_results")
    parser.add_argument("--replicates", type=int, default=10)
    parser.add_argument("--hours", type=float, default=120.0)
    parser.add_argument("--temperature", type=float, default=90.0)
    parser.add_argument("--ph", type=float, default=11.0)
    parser.add_argument("--photon-flux", type=float, default=0.0)
    parser.add_argument("--polymer-length", type=int, default=100)
    parser.add_argument("--dt", type=float, default=60.0)
    parser.add_argument("--record-interval", type=float, default=300.0)
    parser.add_argument("--seed-start", type=int, default=1000)
    args = parser.parse_args()

    if args.replicates < 1 or args.hours <= 0 or args.dt <= 0:
        parser.error("replicates, hours, and dt must be positive")

    model_path = Path(args.model).expanduser().resolve()
    if not model_path.exists():
        raise FileNotFoundError(
            f"Model file not found: {model_path}. Put this script beside "
            "UPDSF_v6.3.0.py or pass --model with its full path."
        )

    os.makedirs(args.outdir, exist_ok=True)
    module = load_model(str(model_path))
    scenarios = build_scenarios()

    rows = []
    total_runs = len(scenarios) * args.replicates
    run_index = 0
    for scenario in scenarios:
        for rep in range(args.replicates):
            seed = args.seed_start + rep
            rows.append(run_one(module, scenario, seed, args))
            run_index += 1
            if run_index % 10 == 0 or run_index == total_runs:
                print(f"Completed {run_index}/{total_runs} simulations")

    raw = pd.DataFrame(rows)
    raw_path = Path(args.outdir) / "internal_selection_raw_v630.csv"
    raw.to_csv(raw_path, index=False)

    metric_cols = [
        "input_T_fraction", "free_T_fraction", "DNA_T_fraction", "CSI",
        "direct_DNA_vs_free_selectivity", "total_DNA_residues",
        "residue_survival", "max_mass_balance_relative_error",
    ]
    summary = raw.groupby(["scenario", "design"], as_index=False)[metric_cols].agg(
        ["mean", "std"]
    )
    summary.columns = [
        "_".join([str(x) for x in col if str(x) != ""]).strip("_")
        if isinstance(col, tuple) else col
        for col in summary.columns
    ]
    summary_path = Path(args.outdir) / "internal_selection_summary_v630.csv"
    summary.to_csv(summary_path, index=False)

    # Save explicit design metadata to prevent confusion between imposed
    # perturbations and measured/validated chemical mechanisms.
    metadata = {
        "model_version": "UPDSF_v6.3.0",
        "experiment": "internal_T_U_selection_mechanisms",
        "feed_ratio_policy": "unchanged configured U/T influx in every scenario",
        "mechanisms": {
            "lipid_T_entry_multiplier":
                "multiplies native T lipid partition coefficient only",
            "T_hydrolysis_multiplier":
                "multiplies native T hydrolysis rate in free/clay/lipid DNA states",
            "T_incorporation_multiplier":
                "multiplies T monomer incorporation-choice weight",
        },
        "interpretation": (
            "Multipliers are imposed sensitivity parameters, not established "
            "experimental constants or proof of a natural mechanism."
        ),
        "settings": vars(args),
        "scenario_count": len(scenarios),
        "replicates_per_scenario": args.replicates,
    }
    with open(Path(args.outdir) / "experiment_metadata.json", "w",
              encoding="utf-8") as f:
        json.dump(metadata, f, indent=2, ensure_ascii=False)

    print("\n=== Finished ===")
    print(f"Raw data: {raw_path}")
    print(f"Summary:  {summary_path}")
    print("Compare DNA_T_fraction and CSI against baseline; confirm that "
          "input_T_fraction remains constant across scenarios.")
    print("Also inspect max_mass_balance_relative_error for numerical "
          "mass-accounting integrity.")


if __name__ == "__main__":
    main()
