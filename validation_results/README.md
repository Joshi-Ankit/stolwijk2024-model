# Validation Results

Model predictions compared against experimental measurements for all 15
validation cases from:

> Joshi A, Twidwell B, Park M, Rykaczewski K. Comparative analysis of
> thermoregulation models to assess heat strain in moderate to extreme heat.
> *J Thermal Biology* 2025; **127**: 104035.
> doi: [10.1016/j.jtherbio.2024.104035](https://doi.org/10.1016/j.jtherbio.2024.104035)

## Folder Structure

### `summary/`

Aggregate validation metrics and charts across all cases:

- `validation_summary.csv` — RMSD and bias per case per variable (equivalent
  to paper Tables 3–4). Includes an "Excluded" column and computes the mean
  from the 10 scored cases only.
- `box_chart_combined.png/pdf` — Two-panel prediction-error box chart
  (core temperature + mean skin temperature).
- `box_chart_core_errors.png/pdf` — Core temperature prediction errors.
- `box_chart_skin_errors.png/pdf` — Mean skin temperature prediction errors.
- `rmsd_bar_chart.png/pdf` — RMSD bar chart per case.

Excluded cases (2, 3, 6, 7, 10) appear in all charts with grey fill and
hatching to distinguish them from scored cases.

### `case_results/`

Per-case model output, time-series validation figures, and statistics:

- `<source>.xlsx` — Full model output workbook (one per case, 15 total).
- `<source>-core-temperature.png` — Time-series figure: model vs. measured
  core temperature with ±1 s.d. bands (where available).
- `<source>-mean-skin-temperature.png` — Same for mean skin temperature.
- `<source>-sweat-rate.png` — Same for sweat rate (cases 5 and 9 only).
- `statistics.csv` — RMSD, bias, threshold, pass/fail per case per variable.
  Every statistic is computed twice by independent interpolation routes
  (numpy + merge_asof); disagreement above 5×10⁻⁴ aborts the build.
- `summary.csv` — Model run sanity checks: core/skin temperature ranges,
  peak wettedness, protocol block count.

## Acceptance Corridors

| Variable              | Threshold |
|-----------------------|-----------|
| Core temperature      | 0.5 °C    |
| Mean skin temperature | 1.6 °C    |

## How to Reproduce

From the repository root:

```bash
cd scripts
python build_results_v0c1.py            # generates case_results/
python build_validation_outputs.py       # generates summary/
```
