#!/usr/bin/env python3
"""
UPDSF v6.3.0 — chemical T-over-U filtering experiment
=====================================================

Tests the explicit hypothesis that a chemical filter enriches incoming
thymine nucleotide (T) relative to uracil nucleotide (U).

Operational definition:
    The filter acts on the U/T fraction of each incoming influx pulse.
    It multiplies incoming T:U odds by a selectivity factor alpha while
    preserving the total incoming U+T amount:

        (T/U)_filtered = alpha * (T/U)_unfiltered

    alpha = 1.0 is the no-filter control.
    alpha > 1.0 favors T.
    alpha < 1.0 favors U.

This is an explicit experimental intervention, not a claim that the
original v6.3.0 model already contains this filtering mechanism.

Outputs:
    chemical_filter_raw_v630.csv
    chemical_filter_summary_v630.csv

Example:
    python chemical_filter_UPDSF_v630.py --replicates 100
    python chemical_filter_UPDSF_v630.py --replicates 30 --hours 240
"""

from __future__ import annotations

import argparse
import importlib.util
import math
import sys
from pathlib import Path
from types import MethodType

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DEFAULT_MODEL = HERE / "UPDSF_v6.3.0.py"


def load_model(model_path: Path):
    spec = importlib.util.spec_from_file_location("updsf_v630_filter", model_path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load model file: {model_path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def apply_influx_filter(engine, alpha: float):
    """Patch this engine instance so its incoming U/T odds are filtered."""
    if not np.isfinite(alpha) or alpha <= 0:
        raise ValueError("alpha must be finite and > 0")

    original = engine._get_vent_influx

    def filtered_influx(self):
        influx = original()
        total_ut = influx["U"] + influx["T"]
        if total_ut > 0:
            # Stable odds transformation; total U+T influx is conserved.
            p_t = influx["T"] / total_ut
            p_t_filtered = (alpha * p_t) / (
                (1.0 - p_t) + alpha * p_t
            )
            influx["T"] = total_ut * p_t_filtered
            influx["U"] = total_ut * (1.0 - p_t_filtered)
        return influx

    engine._get_vent_influx = MethodType(filtered_influx, engine)


def safe_ratio(a, b):
    return float(a / b) if b and np.isfinite(a) and np.isfinite(b) else float("nan")


def run_one(model, alpha, seed, hours, dt, record_interval):
    engine = model.VSSUFEngine(
        temperature_C=90.0,
        pH_in_situ=11.0,
        seed=seed,
        max_time_hours=hours,
        verbose=False,
        photon_flux=0.0,
        record_interval_seconds=record_interval,
        dt=dt,
        equalize_ut_pools=False,
        disable_compartments=False,
        influx_mode="configured",
        initial_pool_mode="configured",
    )
    apply_influx_filter(engine, alpha)
    engine.run()

    dna_t, dna_u = engine._dna_TU_counts()
    free_t = float(engine.species["T_residues"])
    free_u = float(engine.species["U_residues"])
    in_t = float(engine.mass_influx["T"])
    in_u = float(engine.mass_influx["U"])
    initial_t = float(model.EmpiricalRates.INITIAL_T_RESIDUES.value)
    initial_u = float(model.EmpiricalRates.INITIAL_U_RESIDUES.value)
    unfiltered_in_t = float(model.EmpiricalRates.INFLUX_T_RESIDUES.value)
    unfiltered_in_u = float(model.EmpiricalRates.INFLUX_U_RESIDUES.value)

    input_odds = safe_ratio(in_t, in_u)
    initial_odds = safe_ratio(initial_t, initial_u)
    unfiltered_input_odds = safe_ratio(unfiltered_in_t, unfiltered_in_u)
    dna_odds = safe_ratio(float(dna_t), float(dna_u))
    free_odds = safe_ratio(free_t, free_u)

    return {
        "seed": seed,
        "alpha_T_over_U": alpha,
        "selectivity_log2": math.log2(alpha),
        "input_T_fraction": safe_ratio(in_t, in_t + in_u),
        "initial_T_fraction": safe_ratio(initial_t, initial_t + initial_u),
        "final_free_T_fraction": engine.get_free_TU_ratio(),
        "final_DNA_T_fraction": engine.get_dna_TU_fraction(),
        "input_T_over_U_odds": input_odds,
        "final_free_T_over_U_odds": free_odds,
        "final_DNA_T_over_U_odds": dna_odds,
        "input_enrichment_vs_unfiltered": safe_ratio(input_odds, unfiltered_input_odds),
        "free_pool_enrichment_vs_initial": engine.get_pool_drift_factor(),
        "DNA_enrichment_vs_initial": safe_ratio(dna_odds, initial_odds),
        "CSI": engine.get_chemical_selection_index(),
        "DNA_over_free_TU": engine.get_dna_TU_over_free_TU(),
        "total_DNA_molecules": engine.total_dna(),
        "total_DNA_residues": engine.total_dna_residues(),
        "residue_survival": engine.get_residue_survival(),
        "polymerization_events": engine.polymerization_events,
        "hydrolysis_events": engine.hydrolysis_events,
        "mass_balance_max_rel_error": engine.max_abs_rel_error(),
        "consumed_identity_max_residual": engine.max_abs_consumed_residual(),
        "mass_influx_U": in_u,
        "mass_influx_T": in_t,
        "final_free_U": free_u,
        "final_free_T": free_t,
        "final_DNA_U": dna_u,
        "final_DNA_T": dna_t,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", type=Path, default=DEFAULT_MODEL)
    parser.add_argument("--replicates", type=int, default=30)
    parser.add_argument("--hours", type=float, default=240.0)
    parser.add_argument("--dt", type=float, default=60.0)
    parser.add_argument("--record-interval", type=float, default=300.0)
    parser.add_argument("--seed-start", type=int, default=1000)
    parser.add_argument(
        "--alphas", type=float, nargs="+",
        default=[0.5, 1.0, 1.25, 1.5, 2.0, 3.0, 4.0],
        help="T:U incoming-odds multipliers; 1.0 is the no-filter control",
    )
    parser.add_argument("--outdir", type=Path, default=HERE / "chemical_filter_v630")
    args = parser.parse_args()

    if args.replicates < 1:
        parser.error("--replicates must be >= 1")
    if args.hours <= 0 or args.dt <= 0 or args.record_interval <= 0:
        parser.error("--hours, --dt and --record-interval must be > 0")
    if 1.0 not in args.alphas:
        parser.error("--alphas must include 1.0 as the no-filter control")
    if any((not np.isfinite(a) or a <= 0) for a in args.alphas):
        parser.error("all alpha values must be finite and > 0")

    model = load_model(args.model)
    args.outdir.mkdir(parents=True, exist_ok=True)

    rows = []
    for alpha in args.alphas:
        print(f"Running alpha={alpha:g} ({args.replicates} paired replicates)")
        for rep in range(args.replicates):
            seed = args.seed_start + rep
            rows.append(
                run_one(
                    model, alpha, seed, args.hours, args.dt,
                    args.record_interval
                )
            )

    raw = pd.DataFrame(rows)
    raw_path = args.outdir / "chemical_filter_raw_v630.csv"
    raw.to_csv(raw_path, index=False)

    numeric = [
        "input_T_fraction", "final_free_T_fraction", "final_DNA_T_fraction",
        "input_enrichment_vs_unfiltered", "free_pool_enrichment_vs_initial",
        "DNA_enrichment_vs_initial", "CSI", "DNA_over_free_TU",
        "total_DNA_molecules", "total_DNA_residues", "residue_survival",
        "polymerization_events", "hydrolysis_events",
        "mass_balance_max_rel_error", "consumed_identity_max_residual",
    ]
    summary = (
        raw.groupby("alpha_T_over_U")[numeric]
        .agg(["mean", "std", "count"])
    )
    summary.columns = [f"{a}_{b}" for a, b in summary.columns]
    summary = summary.reset_index()

    # Paired changes relative to alpha=1 for every seed.
    baseline = raw[raw["alpha_T_over_U"] == 1.0].set_index("seed")
    paired_rows = []
    outcomes = [
        "input_T_fraction", "final_free_T_fraction", "final_DNA_T_fraction",
        "free_pool_enrichment_vs_initial", "DNA_enrichment_vs_initial",
        "CSI", "total_DNA_residues", "residue_survival",
    ]
    for alpha in args.alphas:
        if alpha == 1.0:
            continue
        treatment = raw[raw["alpha_T_over_U"] == alpha].set_index("seed")
        item = {"alpha_T_over_U": alpha}
        for col in outcomes:
            delta = treatment[col] - baseline[col]
            item[f"paired_delta_{col}_mean"] = delta.mean()
            item[f"paired_delta_{col}_std"] = delta.std()
            item[f"paired_n_{col}"] = int(delta.notna().sum())
        paired_rows.append(item)

    paired = pd.DataFrame(paired_rows)
    if not paired.empty:
        summary = summary.merge(paired, on="alpha_T_over_U", how="left")

    summary_path = args.outdir / "chemical_filter_summary_v630.csv"
    summary.to_csv(summary_path, index=False)

    print("\nFinished.")
    print(f"Raw results:     {raw_path}")
    print(f"Summary results: {summary_path}")
    print("\nKey columns to inspect:")
    print("  input_T_fraction              — T share after chemical filtering")
    print("  final_free_T_fraction         — T share in final free pool")
    print("  final_DNA_T_fraction          — T share in DNA")
    print("  DNA_enrichment_vs_initial     — DNA T/U odds vs initial T/U odds")
    print("  CSI                           — model's chemical selection index")
    print("  paired_delta_*                — change vs alpha=1 using same seeds")
    print("  mass_balance_max_rel_error    — mass-balance diagnostic")


if __name__ == "__main__":
    main()
