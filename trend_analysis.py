"""
trend_analysis.py

Trends automated SEC-HPLC purity results (from peak_integration.py) across
the simulated sequence of purification runs, and flags runs that likely
require method troubleshooting.

Approach (control-chart / SPC style, common in analytical QC):
    1. Sort runs by run sequence (run_index).
    2. Compute a rolling mean/std of monomer purity and aggregate % over a
       trailing window of runs.
    3. Derive rolling control limits (mean +/- 3*std, "Westgard-style")
       for monomer purity (lower limit) and aggregate % (upper limit).
    4. Flag a run for troubleshooting if ANY of the following hold:
         a. monomer purity falls below its rolling lower control limit
         b. aggregate % rises above its rolling upper control limit
         c. aggregate % exceeds an absolute QC-style spec limit
         d. automated peak-integration confidence is low (poor peak
            detection / integration quality, so results shouldn't be
            trusted without manual review)

Output:
    output/purity_trend.csv   -- per-run trend metrics + rolling stats
    output/flagged_runs.csv   -- subset of runs flagged, with reasons
    output/purity_trend.png   -- trend plot with flagged runs highlighted
"""

import os

import matplotlib

matplotlib.use("Agg")  # non-interactive backend, save-to-file only
import matplotlib.pyplot as plt
import pandas as pd

BASE_DIR = os.path.dirname(__file__)
OUTPUT_DIR = os.path.join(BASE_DIR, "output")
PEAK_AREAS_CSV = os.path.join(OUTPUT_DIR, "peak_areas.csv")

ROLLING_WINDOW = 20
CONTROL_LIMIT_SIGMA = 3.0

ABSOLUTE_AGGREGATE_SPEC_PCT = 8.0   # typical-style biopharma SEC aggregate spec ceiling
MIN_CONFIDENCE = 0.85               # below this, integration quality is suspect


def compute_trend(peak_areas_df):
    df = peak_areas_df.sort_values("run_index").reset_index(drop=True)

    # Rolling stats (trailing window, min_periods keeps early runs usable)
    roll_monomer = df["monomer_pct"].rolling(window=ROLLING_WINDOW, min_periods=5)
    roll_aggregate = df["aggregate_pct"].rolling(window=ROLLING_WINDOW, min_periods=5)

    df["monomer_rolling_mean"] = roll_monomer.mean()
    df["monomer_rolling_std"] = roll_monomer.std()
    df["aggregate_rolling_mean"] = roll_aggregate.mean()
    df["aggregate_rolling_std"] = roll_aggregate.std()

    df["monomer_lower_control_limit"] = (
        df["monomer_rolling_mean"] - CONTROL_LIMIT_SIGMA * df["monomer_rolling_std"]
    )
    df["aggregate_upper_control_limit"] = (
        df["aggregate_rolling_mean"] + CONTROL_LIMIT_SIGMA * df["aggregate_rolling_std"]
    )

    reasons = []
    flagged = []
    for _, row in df.iterrows():
        run_reasons = []

        if pd.notna(row["monomer_lower_control_limit"]) and (
            row["monomer_pct"] < row["monomer_lower_control_limit"]
        ):
            run_reasons.append("monomer purity below rolling control limit")

        if pd.notna(row["aggregate_upper_control_limit"]) and (
            row["aggregate_pct"] > row["aggregate_upper_control_limit"]
        ):
            run_reasons.append("aggregate % above rolling control limit")

        if row["aggregate_pct"] > ABSOLUTE_AGGREGATE_SPEC_PCT:
            run_reasons.append(f"aggregate % exceeds {ABSOLUTE_AGGREGATE_SPEC_PCT:.1f}% spec limit")

        if row["integration_confidence"] < MIN_CONFIDENCE:
            run_reasons.append("low automated peak-integration confidence")

        reasons.append("; ".join(run_reasons) if run_reasons else "")
        flagged.append(bool(run_reasons))

    df["flagged_for_troubleshooting"] = flagged
    df["flag_reason"] = reasons
    return df


def make_trend_plot(trend_df, out_path):
    fig, ax = plt.subplots(figsize=(11, 5.5))

    ax.plot(
        trend_df["run_index"],
        trend_df["monomer_pct"],
        color="#3b6fa0",
        linewidth=1.2,
        label="Monomer purity (%)",
    )
    ax.plot(
        trend_df["run_index"],
        trend_df["monomer_rolling_mean"],
        color="#3b6fa0",
        linewidth=1.8,
        linestyle="--",
        alpha=0.7,
        label=f"Rolling mean (window={ROLLING_WINDOW})",
    )
    ax.plot(
        trend_df["run_index"],
        trend_df["monomer_lower_control_limit"],
        color="#c0392b",
        linewidth=1.2,
        linestyle=":",
        label=f"Lower control limit ({CONTROL_LIMIT_SIGMA:.0f}-sigma)",
    )

    flagged = trend_df[trend_df["flagged_for_troubleshooting"]]
    ax.scatter(
        flagged["run_index"],
        flagged["monomer_pct"],
        color="#c0392b",
        s=45,
        zorder=5,
        label=f"Flagged runs (n={len(flagged)})",
    )

    ax.set_xlabel("Purification run sequence")
    ax.set_ylabel("Monomer purity (%)")
    ax.set_title("Simulated SEC-HPLC monomer purity trend across purification runs")
    ax.legend(loc="lower left", fontsize=9)
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def run_trend_analysis(peak_areas_csv=PEAK_AREAS_CSV, output_dir=OUTPUT_DIR):
    os.makedirs(output_dir, exist_ok=True)
    peak_areas_df = pd.read_csv(peak_areas_csv)

    trend_df = compute_trend(peak_areas_df)
    trend_csv_path = os.path.join(output_dir, "purity_trend.csv")
    trend_df.to_csv(trend_csv_path, index=False)

    flagged_df = trend_df[trend_df["flagged_for_troubleshooting"]].copy()
    flagged_csv_path = os.path.join(output_dir, "flagged_runs.csv")
    flagged_df[
        [
            "run_id",
            "run_index",
            "monomer_pct",
            "aggregate_pct",
            "fragment_pct",
            "integration_confidence",
            "flag_reason",
        ]
    ].to_csv(flagged_csv_path, index=False)

    plot_path = os.path.join(output_dir, "purity_trend.png")
    make_trend_plot(trend_df, plot_path)

    return trend_df, flagged_df


if __name__ == "__main__":
    trend_df, flagged_df = run_trend_analysis()
    print("Purity trend analysis complete.")
    print(f"  Runs analyzed: {len(trend_df)}")
    print(f"  Runs flagged for troubleshooting: {len(flagged_df)}")
    if len(flagged_df):
        print("  Flagged run IDs:", ", ".join(flagged_df["run_id"].tolist()))
    print(f"  Output: {os.path.join(OUTPUT_DIR, 'purity_trend.csv')}")
    print(f"  Output: {os.path.join(OUTPUT_DIR, 'flagged_runs.csv')}")
    print(f"  Output: {os.path.join(OUTPUT_DIR, 'purity_trend.png')}")
