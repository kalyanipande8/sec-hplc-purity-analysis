"""
generate_chromatograms.py

*** SYNTHETIC DATA GENERATOR — NO REAL DATA IS DOWNLOADED OR USED ***

This script SIMULATES Size-Exclusion Chromatography (SEC-HPLC) UV traces for
a purification campaign. Nothing in this file fetches, scrapes, or otherwise
touches any real / public dataset. All chromatograms are produced from
parametric Gaussian peak models plus synthetic baseline noise, using a fixed
random seed for reproducibility.

Each simulated "run" represents one purification run in a sequence (e.g. a
process-development or manufacturing campaign) and contains three co-eluting
species, in typical SEC elution order (largest hydrodynamic size elutes
first):

    1. Aggregate / high-molecular-weight species (HMW)  -> elutes ~8.0 min
    2. Monomer (main product peak)                       -> elutes ~10.5 min
    3. Fragment / low-molecular-weight species (LMW)      -> elutes ~13.0 min

Run-to-run variability is injected to resemble a real purification campaign:
    - Slow drift in monomer purity across the run sequence (e.g. resin aging)
    - Random run-to-run noise
    - A deliberate subset of "problem" runs with elevated aggregate and/or
      degraded peak shape, standing in for real column/method issues that a
      analyst would need to troubleshoot.

Output: a single combined long-format CSV at
    data/chromatograms/all_chromatograms.csv
with columns: run_id, time_min, absorbance_mAU

and a ground-truth parameter file (used only for documentation / sanity
checking, NOT consumed by the "blind" integration step) at:
    data/chromatograms/run_truth.csv
"""

import os

import numpy as np
import pandas as pd

# ----------------------------------------------------------------------------
# Configuration
# ----------------------------------------------------------------------------
RANDOM_SEED = 42
N_RUNS = 320
N_POINTS = 1000          # time-axis resolution per run
T_MIN, T_MAX = 0.0, 30.0  # minutes

# Nominal peak retention times (min) and widths (sigma, min) -- typical of an
# analytical SEC column (e.g. TSKgel/Superdex-class) run for a mAb-like
# molecule.
PEAK_RT = {"aggregate": 8.0, "monomer": 10.5, "fragment": 13.0}
PEAK_SIGMA = {"aggregate": 0.30, "monomer": 0.35, "fragment": 0.40}

TOTAL_AREA = 1000.0       # arbitrary AU*min, held ~constant run to run
BASELINE_NOISE_STD = 0.6  # mAU, random detector noise
BASELINE_DRIFT_AMP = 0.8  # mAU, slow baseline wander

OUT_DIR = os.path.join(os.path.dirname(__file__), "data", "chromatograms")


def gaussian(t, area, mu, sigma):
    """Return a Gaussian peak (in signal units) with the given integrated area."""
    amplitude = area / (sigma * np.sqrt(2 * np.pi))
    return amplitude * np.exp(-0.5 * ((t - mu) / sigma) ** 2)


def sample_run_composition(rng, run_index, n_runs, is_problem_run):
    """
    Sample the true (monomer %, aggregate %, fragment %) composition for one
    run, plus a peak-shape "quality" factor.

    A slow downward drift in monomer purity is added across the run sequence
    to mimic gradual process/column drift over a campaign. Problem runs get
    an extra aggregate spike and broadened peaks (mimicking column
    fouling / method issues that would need troubleshooting).
    """
    campaign_progress = run_index / max(n_runs - 1, 1)
    drift = 1.2 * campaign_progress  # purity trends down slightly over the campaign

    monomer_pct = rng.normal(loc=97.0 - drift, scale=0.6)
    aggregate_pct = rng.normal(loc=2.2 + 0.4 * drift, scale=0.35)
    fragment_pct = rng.normal(loc=0.8 + 0.2 * drift, scale=0.2)

    shape_factor = 1.0  # 1.0 = nominal peak width

    if is_problem_run:
        # Simulate a method/column issue: elevated aggregate, lower monomer,
        # broader / noisier peaks.
        aggregate_pct += rng.uniform(6.0, 14.0)
        monomer_pct -= rng.uniform(5.0, 11.0)
        shape_factor = rng.uniform(1.4, 2.0)

    # Clip to sane, non-negative values then renormalize to sum to 100%.
    monomer_pct = max(monomer_pct, 1.0)
    aggregate_pct = max(aggregate_pct, 0.1)
    fragment_pct = max(fragment_pct, 0.1)
    total = monomer_pct + aggregate_pct + fragment_pct
    monomer_pct, aggregate_pct, fragment_pct = (
        100.0 * monomer_pct / total,
        100.0 * aggregate_pct / total,
        100.0 * fragment_pct / total,
    )
    return monomer_pct, aggregate_pct, fragment_pct, shape_factor


def generate_all_chromatograms():
    rng = np.random.default_rng(RANDOM_SEED)
    os.makedirs(OUT_DIR, exist_ok=True)

    t = np.linspace(T_MIN, T_MAX, N_POINTS)

    # Fix which run indices are "problem" runs ahead of time (deterministic).
    problem_run_ids = set(
        rng.choice(np.arange(N_RUNS), size=10, replace=False).tolist()
    )

    trace_rows = []
    truth_rows = []

    for run_index in range(N_RUNS):
        run_id = f"run_{run_index + 1:03d}"
        is_problem = run_index in problem_run_ids

        monomer_pct, aggregate_pct, fragment_pct, shape_factor = sample_run_composition(
            rng, run_index, N_RUNS, is_problem
        )

        signal = np.zeros_like(t)
        for species, pct in (
            ("aggregate", aggregate_pct),
            ("monomer", monomer_pct),
            ("fragment", fragment_pct),
        ):
            area = TOTAL_AREA * pct / 100.0
            sigma = PEAK_SIGMA[species] * shape_factor
            # small run-to-run retention-time jitter (column/pump variability)
            mu = PEAK_RT[species] + rng.normal(0, 0.03)
            signal += gaussian(t, area, mu, sigma)

        # Baseline: slow sinusoidal wander + white detector noise
        baseline = BASELINE_DRIFT_AMP * np.sin(2 * np.pi * t / 30.0 + rng.uniform(0, 2 * np.pi))
        noise = rng.normal(0, BASELINE_NOISE_STD, size=t.shape)
        signal_observed = signal + baseline + noise

        trace_rows.append(
            pd.DataFrame(
                {
                    "run_id": run_id,
                    "time_min": t,
                    "absorbance_mAU": signal_observed,
                }
            )
        )

        truth_rows.append(
            {
                "run_id": run_id,
                "run_index": run_index + 1,
                "true_monomer_pct": monomer_pct,
                "true_aggregate_pct": aggregate_pct,
                "true_fragment_pct": fragment_pct,
                "is_simulated_problem_run": is_problem,
            }
        )

    all_traces = pd.concat(trace_rows, ignore_index=True)
    all_traces.to_csv(os.path.join(OUT_DIR, "all_chromatograms.csv"), index=False)

    truth_df = pd.DataFrame(truth_rows)
    truth_df.to_csv(os.path.join(OUT_DIR, "run_truth.csv"), index=False)

    return all_traces, truth_df


if __name__ == "__main__":
    traces, truth = generate_all_chromatograms()
    n_runs = truth["run_id"].nunique()
    print("Simulated SEC-HPLC chromatogram generation complete.")
    print(f"  Runs generated: {n_runs}")
    print(f"  Points per run: {N_POINTS}")
    print(f"  Total rows written: {len(traces)}")
    print(f"  Output: {os.path.join(OUT_DIR, 'all_chromatograms.csv')}")
    print(f"  Ground truth (for reference only): {os.path.join(OUT_DIR, 'run_truth.csv')}")
