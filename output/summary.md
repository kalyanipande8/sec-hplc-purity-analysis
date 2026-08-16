# SEC-HPLC Purity Analysis -- Run Summary

**All data in this pipeline is synthetically generated. No real or publicly downloaded chromatography data was used.** See README.md.

Generated: 2026-08-16T00:24:41+00:00

## Pipeline results

- Total chromatograms processed: **320**
- Average monomer purity (automated integration): **96.18%**
- Average aggregate %: **2.83%**
- Average peak-integration confidence: **0.999**
- Runs flagged for method troubleshooting: **10** (3.1% of runs)

## Flagged runs

| run_id | monomer % | aggregate % | fragment % | confidence | reason |
|---|---|---|---|---|---|
| run_028 | 87.71 | 12.29 | 0.00 | 0.833 | monomer purity below rolling control limit; aggregate % above rolling control limit; aggregate % exceeds 8.0% spec limit; low automated peak-integration confidence |
| run_031 | 88.56 | 11.41 | 0.03 | 1.000 | aggregate % exceeds 8.0% spec limit |
| run_065 | 89.80 | 10.00 | 0.20 | 1.000 | monomer purity below rolling control limit; aggregate % above rolling control limit; aggregate % exceeds 8.0% spec limit |
| run_137 | 84.79 | 14.76 | 0.45 | 1.000 | monomer purity below rolling control limit; aggregate % above rolling control limit; aggregate % exceeds 8.0% spec limit |
| run_138 | 89.35 | 9.48 | 1.17 | 1.000 | aggregate % exceeds 8.0% spec limit |
| run_205 | 85.83 | 13.27 | 0.89 | 1.000 | monomer purity below rolling control limit; aggregate % above rolling control limit; aggregate % exceeds 8.0% spec limit |
| run_222 | 86.43 | 13.40 | 0.17 | 1.000 | aggregate % exceeds 8.0% spec limit |
| run_242 | 84.65 | 14.65 | 0.70 | 1.000 | monomer purity below rolling control limit; aggregate % above rolling control limit; aggregate % exceeds 8.0% spec limit |
| run_272 | 83.01 | 15.74 | 1.26 | 1.000 | monomer purity below rolling control limit; aggregate % above rolling control limit; aggregate % exceeds 8.0% spec limit |
| run_317 | 85.62 | 13.61 | 0.77 | 1.000 | monomer purity below rolling control limit; aggregate % above rolling control limit; aggregate % exceeds 8.0% spec limit |

## Outputs

- `data/chromatograms/all_chromatograms.csv` -- simulated raw traces
- `output/peak_areas.csv` -- per-run automated peak integration results
- `output/purity_trend.csv` -- per-run trend metrics with rolling control limits
- `output/flagged_runs.csv` -- runs flagged for troubleshooting
- `output/purity_trend.png` -- trend plot
