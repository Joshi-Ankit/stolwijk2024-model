# Experimental Data

Published experimental measurements used for validation in:

> Joshi A, Twidwell B, Park M, Rykaczewski K. Comparative analysis of
> thermoregulation models to assess heat strain in moderate to extreme heat.
> *J Thermal Biology* 2025; **127**: 104035.
> doi: [10.1016/j.jtherbio.2024.104035](https://doi.org/10.1016/j.jtherbio.2024.104035)

## Contents

### Excel workbooks (root of this folder)

Each `.xlsx` workbook has two sheets:

- **Information** — case metadata (source publication, protocol, subject count)
- **Data** — columns: Variable, Units, Time (min), Value, s.d.

These are the files consumed by `scripts/build_results_v0c1.py`.

### CSV files (`csv/` subfolder)

The same underlying data in long-format CSV — the canonical digitised source
from which the Excel workbooks were derived. Each `caseNN_*.csv` has six columns:

| Column     | Description                                              |
|------------|----------------------------------------------------------|
| `series`   | `experiment`, `simulation_fiala`, `boundary`, etc.       |
| `variable` | `T_core`, `T_rectal`, `T_skin_mean`, `sweat_rate`, etc. |
| `units`    | `degC`, `W.m-2`, `met`, `g.min-1`, etc.                 |
| `time_min` | Minutes from protocol start                              |
| `value`    | Measured value                                           |
| `sd`       | Standard deviation across subjects (blank if unreported) |

Supporting files in `csv/`:

- `index.csv` — case-level metadata (source, N subjects, protocol, scored variables)
- `series_summary.csv` — summary of all measurement series across cases

Long format is deliberate: each variable was digitised on its own time base,
and interpolation is a modelling decision that does not belong in a data file.

### Which series is a validation target

Only `series == "experiment"`. The `simulation_fiala` series is Fiala's
published simulation as digitised by Psikuta et al. (2012) — preserved as an
independent calibration check, not as measured data.

## Validation Cases

| Case | Source                      | Conditions                       | N   |
|------|-----------------------------|----------------------------------|-----|
| 1    | Haslam & Parsons 1988       | 30 °C, intermittent exercise     | 11  |
| 2*   | Stolwijk & Hardy 1966       | 28→33→28 °C step                 | 3   |
| 3*   | Stolwijk & Hardy 1966       | 28→37→28 °C step                 | 3   |
| 4    | Smallcombe et al. 2022      | 21→40 °C ramp, clothed           | n/s |
| 5    | Psikuta 2012 (Fig 11)       | 28→45 °C, exercise               | 6   |
| 6*   | Stolwijk & Hardy 1966       | 28→42→28 °C step                 | 3   |
| 7*   | Stolwijk & Hardy 1966       | 28→48→28 °C step                 | 3   |
| 8    | Song et al. 2019            | 43 °C, clothed                   | 10  |
| 9    | Psikuta 2012 (Fig 12)       | 28→36 °C, radiant + exercise     | 5   |
| 10*  | Jack 2009 (trained)         | 28 °C, 9.2 met                   | 7   |
| 11   | Jack 2009 (untrained)       | 28 °C, 9.2 met                   | 7   |
| 12   | Kobayashi & Horvath 1980    | 49.5 °C, rest→exercise           | 5   |
| 13   | Moran et al. 1998           | 40 °C, 3.35 met                  | 100 |
| 14   | Gonzalez 1997               | 35 °C, 4.02 met, 0.82 clo       | 10  |
| 15   | Gonzalez 1997               | 35 °C, 3.75 met, 1.69 clo       | 10  |

*Excluded from scoring — cases 2, 3, 6, 7 lack reported measurement
uncertainty and subject counts; case 10 exhibits non-monotonic core
temperature above 9.5 met. All 15 datasets are provided for completeness.

## Known Outliers

Two digitisation outliers in the source data:

- `case13` (Moran 1998) at t = 92.37 min: core temperature 36.248 °C is
  ~2 K below neighbours — physically impossible, present in the original
  digitised source.
- `case14` (Gonzalez 1997) at t = 79.79 min: core temperature 36.299 °C —
  same issue, same published figure (Psikuta et al. 2012 Fig. 13).

Both are retained in the data files (which mirror the sources faithfully) but
excluded from statistics by `scripts/build_results_v0c1.py`.
