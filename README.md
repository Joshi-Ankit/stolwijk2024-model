# Stolwijk 25-Node Thermoregulation Model (Python Implementation)

Python implementation of the Stolwijk 25-node human thermoregulation model,
originally described in NASA CR-1855 (Stolwijk 1971). This version (v0c1)
incorporates corrected controller equations and has been validated against
15 experimental datasets spanning rest, exercise, and heat-stress conditions.

## Citation

If you use this model, please cite:

> Joshi A, Thota S, Shankar V, Reifman J. An updated 25-node transient
> computational model of an average human. *J Thermal Biology* 2025; **127**:
> 104035. doi: [10.1016/j.jtherbio.2024.104035](https://doi.org/10.1016/j.jtherbio.2024.104035)

## Repository Structure

```
stolwijk2024_v0c1.py                    Model source code (25-node solver)
run_stolwijk.py                         Single-case runner (set INPUT and run)

model_inputs/                           Environmental & metabolic input conditions
    *.xlsx                              One workbook per validation case (15 total)

experimental_data/                      Published experimental measurements
    *.xlsx                              Workbooks with Information + Data sheets (15 total)
    csv/                                Long-format CSV files (canonical digitised source)
        case01_*.csv ... case15_*.csv   One file per validation case
        index.csv                       Case-level metadata (source, N subjects, conditions)
        series_summary.csv              Summary of all measurement series

validation_results/                     Model predictions vs. experimental data
    summary/                            Aggregate validation metrics and charts
        validation_summary.csv          RMSD and bias per case (Tables 3-4 equivalent)
        box_chart_combined.png/pdf      Prediction-error box charts (core + skin)
        rmsd_bar_chart.png/pdf          RMSD bar chart per case
    case_results/                       Per-case model output and time-series figures
        *.xlsx                          Model output workbooks (15 total)
        *-core-temperature.png          Core temperature validation figures
        *-mean-skin-temperature.png     Mean skin temperature validation figures
        statistics.csv                  RMSD, bias, pass/fail per case per variable
        summary.csv                     Model run sanity checks per case

scripts/                                Post-processing scripts for reproducing results
    build_results_v0c1.py               Runs all 15 cases, generates output and figures
    build_validation_outputs.py         Builds summary table and box/bar charts
    figstyle.py                         Figure style (105 mm, 11 pt Latin Modern Roman, 600 dpi)
```

## Quick Start

```bash
# Requirements
pip install numpy pandas matplotlib openpyxl

# Run a single case
python run_stolwijk.py
# (edit INPUT inside the file, or point it at a folder to run all cases)

# Reproduce all validation results
cd scripts
python build_results_v0c1.py
python build_validation_outputs.py
```

## Validation Summary

10 cases retained from the 15-case validation suite in Joshi et al. (2025).
Five excluded: four Stolwijk & Hardy (1966) cases lacked measured uncertainty
and subject counts; one Jack (2009) trained-subject case exhibited
non-monotonic core temperature above 9.5 met.

| Variable           | Acceptance | Cases | Pass | Mean RMSD |
|--------------------|------------|-------|------|-----------|
| Core temperature   | 0.5 °C     | 10    | 9/10 | 0.295 °C  |
| Mean skin temp.    | 1.6 °C     | 5     | 5/5  | 0.418 °C  |

The single failure is Case 12 (Kobayashi & Horvath 1980, 49.5 °C): the
model's evaporative ceiling saturates before measured core temperature
diverges, producing RMSD = 0.796 °C.

## Model Description

The model partitions the body into six segments (head, trunk, arms, hands,
legs, feet), each with four concentric layers (core, muscle, fat, skin) plus
a central blood pool — 25 nodes total. Heat transfer is governed by:

- Conduction between adjacent layers
- Convective blood flow (arterial supply, venous return, countercurrent exchange)
- Metabolic heat production (basal + shivering)
- Evaporative, radiative, and convective heat loss from the skin
- Respiratory heat loss

The controller uses error signals (deviation from set-point temperatures)
to drive vasomotor, sudomotor, and shivering responses.

## Input Format

Each input is an Excel workbook with a sheet named `Input_data` containing
time-blocked environmental and metabolic conditions. See any workbook in
`model_inputs/` for the format.

## License

See LICENSE file (to be added).

## Contact

Ankit Joshi — Biotechnology High Performance Computing Software Applications
Institute (BHSAI), U.S. Army Medical Research and Development Command.
