# Model Inputs

Environmental and metabolic input conditions for the 15 validation cases from:

> Joshi A, Twidwell B, Park M, Rykaczewski K. Comparative analysis of
> thermoregulation models to assess heat strain in moderate to extreme heat.
> *J Thermal Biology* 2025; **127**: 104035.
> doi: [10.1016/j.jtherbio.2024.104035](https://doi.org/10.1016/j.jtherbio.2024.104035)

## Format

Each `.xlsx` workbook contains a sheet named `Input_data` with time-blocked
rows specifying:

- Air temperature, mean radiant temperature, relative humidity, air velocity
- Metabolic rate
- Clothing resistance
- Protocol phase start and end times

See `run_stolwijk.py` in the repository root for a single-case example, or
`scripts/build_results_v0c1.py` to run all 15 cases.
