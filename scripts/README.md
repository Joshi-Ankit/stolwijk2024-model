# Scripts

Post-processing scripts that reproduce all validation results and figures from:

> Joshi A, Twidwell B, Park M, Rykaczewski K. Comparative analysis of
> thermoregulation models to assess heat strain in moderate to extreme heat.
> *J Thermal Biology* 2025; **127**: 104035.
> doi: [10.1016/j.jtherbio.2024.104035](https://doi.org/10.1016/j.jtherbio.2024.104035)

## Files

### `build_results_v0c1.py`

Runs `stolwijk2024_v0c1` over all 15 validation cases. For each case it:

1. Reads the input workbook from `model_inputs/` and experimental data from
   `experimental_data/`.
2. Runs the model at 1-second timestep.
3. Writes a full model-output workbook (`.xlsx`) and time-series validation
   figures (`.png`, 600 dpi) into `validation_results/case_results/`.
4. Computes RMSD and bias against measured data, verified by dual independent
   interpolation routes (numpy on the measured time base + merge_asof with
   local gradient correction). Any disagreement above 5×10⁻⁴ aborts the build.
5. Writes `statistics.csv` (per-case per-variable metrics) and `summary.csv`
   (sanity checks) into `validation_results/case_results/`.

### `build_validation_outputs.py`

Reads `statistics.csv` produced by the step above and generates aggregate
validation outputs in `validation_results/summary/`:

- `validation_summary.csv` — RMSD and bias per case (Tables 3–4 equivalent).
- Box charts of prediction errors (core, skin, combined).
- RMSD bar chart per case.

Excluded cases (2, 3, 6, 7, 10) are rendered with grey fill and hatching.

### `figstyle.py`

Shared figure-style configuration applied by both scripts:

- Width: 105 mm (single-column journal figure)
- Font: 11 pt Latin Modern Roman
- Resolution: 600 dpi
- Monochrome palette with constrained layout

## Usage

```bash
cd scripts
python build_results_v0c1.py
python build_validation_outputs.py
```

Requirements: `numpy`, `pandas`, `matplotlib`, `openpyxl`.
