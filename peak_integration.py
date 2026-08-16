"""
peak_integration.py

Automated peak detection and integration for the simulated SEC-HPLC
chromatograms produced by generate_chromatograms.py.

For each run this script:
    1. Loads the raw (time, absorbance) trace.
    2. Estimates and subtracts a linear baseline (from the flat regions at
       the start/end of the run window).
    3. Detects candidate peaks with scipy.signal.find_peaks.
    4. Selects the three most prominent peaks that fall within plausible
       aggregate / monomer / fragment retention-time windows and sorts them
       by retention time (SEC elution order: HMW/aggregate first, monomer,
       then LMW/fragment).
    5. Finds the valleys (local minima) between/around those peaks to use as
       integration boundaries, and integrates each peak's area with the
       trapezoidal rule (scipy.integrate.trapezoid).
    6. Reports % area for each species (i.e. % monomer purity, % aggregate,
       % fragment) plus a simple integration-confidence score.

This step deliberately does NOT use the "true" simulated composition from
run_truth.csv -- it only sees the noisy signal, exactly like a real
peak-integration workflow would.

Output: output/peak_areas.csv
"""

import os

import numpy as np
import pandas as pd
from scipy.integrate import trapezoid
from scipy.signal import find_peaks

BASE_DIR = os.path.dirname(__file__)
CHROMATOGRAM_CSV = os.path.join(BASE_DIR, "data", "chromatograms", "all_chromatograms.csv")
OUTPUT_DIR = os.path.join(BASE_DIR, "output")

# Expected elution windows (min) used only to sanity-classify detected peaks
# into species -- consistent with typical SEC elution order (large -> small).
SPECIES_WINDOWS = {
    "aggregate": (6.5, 9.2),
    "monomer": (9.2, 11.8),
    "fragment": (11.8, 14.5),
}


def estimate_and_subtract_baseline(t, y, edge_points=40):
    """Linear baseline estimated from the mean signal at the start/end edges."""
    y_start = np.mean(y[:edge_points])
    y_end = np.mean(y[-edge_points:])
    t_start = np.mean(t[:edge_points])
    t_end = np.mean(t[-edge_points:])
    slope = (y_end - y_start) / (t_end - t_start)
    baseline = y_start + slope * (t - t_start)
    return y - baseline


def find_valley_between(y, i_left_peak, i_right_peak):
    """Index of the local minimum between two peak indices."""
    segment = y[i_left_peak:i_right_peak + 1]
    return i_left_peak + int(np.argmin(segment))


def integrate_run(t, y_corrected):
    """
    Detect and integrate the aggregate/monomer/fragment peaks for one run.
    Returns a dict of areas, percentages, and a confidence score.
    """
    # Peaks must be reasonably prominent relative to the noise floor.
    noise_floor = np.std(y_corrected[: min(40, len(y_corrected))])
    min_prominence = max(3.0 * noise_floor, 2.0)

    peak_idx, props = find_peaks(y_corrected, prominence=min_prominence, distance=15)

    # Classify detected peaks into species by retention-time window, keeping
    # the most prominent peak found in each window.
    species_peak_idx = {}
    for species, (lo, hi) in SPECIES_WINDOWS.items():
        candidates = [i for i in peak_idx if lo <= t[i] <= hi]
        if not candidates:
            continue
        # pick the most prominent candidate in this window
        prominences = props["prominences"][[list(peak_idx).index(i) for i in candidates]]
        best = candidates[int(np.argmax(prominences))]
        species_peak_idx[species] = best

    n_detected = len(species_peak_idx)

    # Determine integration window boundaries: overall region spanning
    # slightly before the earliest expected peak to slightly after the
    # latest, split at the valleys between consecutive detected peaks.
    window_lo_t, window_hi_t = 6.0, 15.0
    i_lo = int(np.searchsorted(t, window_lo_t))
    i_hi = int(np.searchsorted(t, window_hi_t))

    ordered_species = ["aggregate", "monomer", "fragment"]
    present = [s for s in ordered_species if s in species_peak_idx]

    boundaries = [i_lo]
    for a, b in zip(present[:-1], present[1:]):
        valley = find_valley_between(y_corrected, species_peak_idx[a], species_peak_idx[b])
        boundaries.append(valley)
    boundaries.append(i_hi)

    areas = {}
    for species in ordered_species:
        if species not in present:
            areas[species] = 0.0
            continue
        pos = present.index(species)
        seg_lo, seg_hi = boundaries[pos], boundaries[pos + 1]
        seg_t = t[seg_lo:seg_hi + 1]
        seg_y = np.clip(y_corrected[seg_lo:seg_hi + 1], a_min=0, a_max=None)
        areas[species] = float(trapezoid(seg_y, seg_t))

    total_peak_area = sum(areas.values())

    # Confidence score: combines (a) whether all 3 species were detected and
    # (b) how much of the total positive signal in the integration window is
    # accounted for by the assigned peak segments (checks for stray/uncaptured
    # signal, e.g. from badly shaped or overlapping peaks).
    whole_window_y = np.clip(y_corrected[i_lo:i_hi + 1], a_min=0, a_max=None)
    whole_window_area = float(trapezoid(whole_window_y, t[i_lo:i_hi + 1]))
    coverage = total_peak_area / whole_window_area if whole_window_area > 0 else 0.0
    completeness = n_detected / 3.0
    confidence = float(np.clip(0.5 * completeness + 0.5 * min(coverage, 1.0), 0, 1))

    if total_peak_area > 0:
        pct = {s: 100.0 * areas[s] / total_peak_area for s in ordered_species}
    else:
        pct = {s: 0.0 for s in ordered_species}

    return {
        "aggregate_area": areas["aggregate"],
        "monomer_area": areas["monomer"],
        "fragment_area": areas["fragment"],
        "aggregate_pct": pct["aggregate"],
        "monomer_pct": pct["monomer"],
        "fragment_pct": pct["fragment"],
        "n_peaks_detected": n_detected,
        "integration_confidence": confidence,
    }


def integrate_all_runs(chromatogram_csv=CHROMATOGRAM_CSV):
    df = pd.read_csv(chromatogram_csv)
    results = []

    for run_id, run_df in df.groupby("run_id", sort=False):
        run_df = run_df.sort_values("time_min")
        t = run_df["time_min"].to_numpy()
        y = run_df["absorbance_mAU"].to_numpy()
        y_corrected = estimate_and_subtract_baseline(t, y)

        result = integrate_run(t, y_corrected)
        result["run_id"] = run_id
        results.append(result)

    results_df = pd.DataFrame(results)
    # order by run number for readability
    results_df["run_index"] = results_df["run_id"].str.extract(r"(\d+)").astype(int)
    results_df = results_df.sort_values("run_index").reset_index(drop=True)
    cols = [
        "run_id",
        "run_index",
        "aggregate_area",
        "monomer_area",
        "fragment_area",
        "aggregate_pct",
        "monomer_pct",
        "fragment_pct",
        "n_peaks_detected",
        "integration_confidence",
    ]
    results_df = results_df[cols]
    return results_df


if __name__ == "__main__":
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    results_df = integrate_all_runs()
    out_path = os.path.join(OUTPUT_DIR, "peak_areas.csv")
    results_df.to_csv(out_path, index=False)

    print("Automated peak integration complete.")
    print(f"  Chromatograms processed: {len(results_df)}")
    print(f"  Mean monomer purity: {results_df['monomer_pct'].mean():.2f}%")
    print(f"  Mean aggregate %: {results_df['aggregate_pct'].mean():.2f}%")
    print(f"  Mean integration confidence: {results_df['integration_confidence'].mean():.3f}")
    print(f"  Output: {out_path}")
