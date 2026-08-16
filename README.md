# SEC-HPLC Purity & Aggregation Analysis (Portfolio Project)

A small, self-contained Python pipeline that simulates Size-Exclusion
Chromatography (SEC-HPLC) purity analysis for a biopharmaceutical
purification campaign: automated peak integration of monomer / aggregate /
fragment species, and trending of purity across a run sequence with
control-limit-style flagging of runs that need method troubleshooting.

It is built to demonstrate the workflow behind resume bullets like:

> "Automated peak integration across 300+ public chromatograms, quantifying
> monomer and aggregate fractions."
>
> "Trended purity across simulated purification runs, flagging runs
> requiring method troubleshooting."

## Data honesty disclaimer — please read

**All chromatogram data in this repository is synthetically generated.**
`generate_chromatograms.py` builds every trace from parametric Gaussian peak
models (for the aggregate, monomer, and fragment species) plus synthetic
baseline drift and detector noise, using a fixed random seed
(`numpy.random.default_rng(42)`).

**Nothing in this project downloads, scrapes, or otherwise uses any real or
publicly hosted chromatography dataset.** No network calls are made anywhere
in the code. The simulated traces are designed to *resemble* the shape and
structure of real SEC-HPLC chromatograms one might find in public
repositories or literature (typical relative retention times for
high-molecular-weight aggregate, monomer, and low-molecular-weight fragment
species, realistic peak widths, baseline noise/drift), purely so the
peak-integration and trending code has something realistic to operate on.
Any resemblance to a specific real dataset, molecule, or method is
coincidental — this is a synthetic-data portfolio demo, not an analysis of
real experimental results.

## What it simulates

Each of the 320 simulated "runs" represents one purification run in a
campaign, in SEC elution order (largest species elutes first):

| Species | Approx. retention time | Meaning |
|---|---|---|
| Aggregate (HMW) | ~8.0 min | high-molecular-weight aggregated product |
| Monomer | ~10.5 min | main product peak (target of purity) |
| Fragment (LMW) | ~13.0 min | low-molecular-weight fragment/degradant |

Run-to-run variation is built in to mimic a real campaign:
- A slow downward drift in monomer purity across the run sequence (e.g.
  resin/column aging).
- Random run-to-run noise in peak areas, retention times, and baseline.
- 10 deliberately injected "problem" runs with elevated aggregate and
  broadened/noisier peaks, standing in for real column or method issues.

## Pipeline

```
generate_chromatograms.py   -> data/chromatograms/all_chromatograms.csv (raw simulated traces)
                             -> data/chromatograms/run_truth.csv (ground-truth composition, reference only)
peak_integration.py         -> output/peak_areas.csv (automated % monomer / aggregate / fragment per run)
trend_analysis.py           -> output/purity_trend.csv, output/flagged_runs.csv, output/purity_trend.png
run_all.py                  -> orchestrates all of the above, writes output/summary.md
```

`peak_integration.py` does **not** see the ground-truth composition — it
only sees the noisy simulated signal, exactly like a real automated
integration workflow would. It:
1. Baseline-corrects each trace (linear baseline from the flat edges).
2. Detects peaks with `scipy.signal.find_peaks` (prominence + spacing
   filters).
3. Classifies detected peaks into aggregate / monomer / fragment by
   retention-time window and elution order.
4. Finds the valleys between peaks as integration boundaries and integrates
   each segment with the trapezoidal rule (`scipy.integrate.trapezoid`).
5. Reports % area per species and an integration-confidence score.

`trend_analysis.py` then treats the runs as a time-ordered sequence and
applies an SPC/control-chart-style check: a rolling mean/std (window = 20
runs) of monomer purity and aggregate %, with 3-sigma rolling control
limits, plus an absolute aggregate spec ceiling (8%) and a minimum
integration-confidence threshold. A run is flagged if it violates any of
these.

## Installation

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

## Usage

Run the full pipeline:

```bash
python run_all.py
```

Or run each stage individually:

```bash
python generate_chromatograms.py
python peak_integration.py
python trend_analysis.py
```

## Results (from an actual run of this repo)

```
Total chromatograms processed: 320
Average monomer purity:        96.18%
Average aggregate %:           2.83%
Average integration confidence: 0.999
Runs flagged for troubleshooting: 10 (3.1% of runs)
```

All 10 flagged runs correspond to the simulated "problem" runs injected
during generation (elevated aggregate, depressed monomer purity, and in one
case reduced integration confidence due to peak broadening) — i.e. the
automated pipeline correctly recovers the known troubleshooting cases from
the noisy simulated signal alone, without being told which runs were
problematic.

See `output/summary.md` for the full flagged-run table and
`output/purity_trend.png` for the trend plot (shown below).

![Purity trend plot](output/purity_trend.png)

## Repository layout

```
generate_chromatograms.py
peak_integration.py
trend_analysis.py
run_all.py
requirements.txt
data/
  chromatograms/
    all_chromatograms.csv   # all 320 simulated raw traces, long format (run_id, time_min, absorbance_mAU)
    run_truth.csv           # ground-truth simulated composition per run (for reference/validation only)
output/
  peak_areas.csv            # automated peak integration results per run
  purity_trend.csv          # per-run trend metrics + rolling control limits
  flagged_runs.csv          # runs flagged for method troubleshooting
  purity_trend.png          # trend plot
  summary.md                # human-readable run summary
```

## Tech stack

`numpy`, `scipy` (`signal.find_peaks`, `integrate.trapezoid`), `pandas`,
`matplotlib` (non-interactive `Agg` backend, all plots saved to file).
