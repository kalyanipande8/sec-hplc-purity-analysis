"""
run_all.py

Orchestrates the full simulated SEC-HPLC purity-analysis pipeline:

    1. generate_chromatograms.py  -> data/chromatograms/all_chromatograms.csv
    2. peak_integration.py        -> output/peak_areas.csv
    3. trend_analysis.py          -> output/purity_trend.csv,
                                      output/flagged_runs.csv,
                                      output/purity_trend.png

Prints a console summary and writes output/summary.md.

Reminder: all chromatogram data is SYNTHETICALLY GENERATED for portfolio /
demonstration purposes. No real or public chromatogram data is used. See
README.md for details.
"""

import os
from datetime import datetime, timezone

from generate_chromatograms import generate_all_chromatograms
from peak_integration import integrate_all_runs
from trend_analysis import run_trend_analysis

BASE_DIR = os.path.dirname(__file__)
OUTPUT_DIR = os.path.join(BASE_DIR, "output")


def main():
    print("=" * 70)
    print("SEC-HPLC Purity Analysis Pipeline (SIMULATED DATA)")
    print("=" * 70)

    print("\n[1/3] Generating simulated chromatograms...")
    traces_df, truth_df = generate_all_chromatograms()
    n_runs = truth_df["run_id"].nunique()
    print(f"      -> {n_runs} chromatograms generated.")

    print("\n[2/3] Running automated peak detection & integration...")
    peak_areas_df = integrate_all_runs()
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    peak_areas_df.to_csv(os.path.join(OUTPUT_DIR, "peak_areas.csv"), index=False)
    print(f"      -> {len(peak_areas_df)} chromatograms integrated.")

    print("\n[3/3] Trending purity across runs & flagging troubleshooting candidates...")
    trend_df, flagged_df = run_trend_analysis()
    print(f"      -> {len(flagged_df)} run(s) flagged for method troubleshooting.")

    avg_monomer_purity = peak_areas_df["monomer_pct"].mean()
    avg_aggregate_pct = peak_areas_df["aggregate_pct"].mean()
    avg_confidence = peak_areas_df["integration_confidence"].mean()

    summary_lines = [
        "# SEC-HPLC Purity Analysis -- Run Summary",
        "",
        "**All data in this pipeline is synthetically generated. No real or "
        "publicly downloaded chromatography data was used.** See README.md.",
        "",
        f"Generated: {datetime.now(timezone.utc).isoformat(timespec='seconds')}",
        "",
        "## Pipeline results",
        "",
        f"- Total chromatograms processed: **{n_runs}**",
        f"- Average monomer purity (automated integration): **{avg_monomer_purity:.2f}%**",
        f"- Average aggregate %: **{avg_aggregate_pct:.2f}%**",
        f"- Average peak-integration confidence: **{avg_confidence:.3f}**",
        f"- Runs flagged for method troubleshooting: **{len(flagged_df)}** "
        f"({100 * len(flagged_df) / n_runs:.1f}% of runs)",
        "",
        "## Flagged runs",
        "",
        "| run_id | monomer % | aggregate % | fragment % | confidence | reason |",
        "|---|---|---|---|---|---|",
    ]
    for _, row in flagged_df.iterrows():
        summary_lines.append(
            f"| {row['run_id']} | {row['monomer_pct']:.2f} | {row['aggregate_pct']:.2f} "
            f"| {row['fragment_pct']:.2f} | {row['integration_confidence']:.3f} | {row['flag_reason']} |"
        )

    summary_lines += [
        "",
        "## Outputs",
        "",
        "- `data/chromatograms/all_chromatograms.csv` -- simulated raw traces",
        "- `output/peak_areas.csv` -- per-run automated peak integration results",
        "- `output/purity_trend.csv` -- per-run trend metrics with rolling control limits",
        "- `output/flagged_runs.csv` -- runs flagged for troubleshooting",
        "- `output/purity_trend.png` -- trend plot",
    ]

    summary_path = os.path.join(OUTPUT_DIR, "summary.md")
    with open(summary_path, "w") as f:
        f.write("\n".join(summary_lines) + "\n")

    print("\n" + "=" * 70)
    print("SUMMARY")
    print("=" * 70)
    print(f"Total chromatograms processed: {n_runs}")
    print(f"Average monomer purity:        {avg_monomer_purity:.2f}%")
    print(f"Average aggregate %:            {avg_aggregate_pct:.2f}%")
    print(f"Average integration confidence: {avg_confidence:.3f}")
    print(f"Runs flagged for troubleshooting: {len(flagged_df)}")
    print(f"\nWritten: {summary_path}")


if __name__ == "__main__":
    main()
