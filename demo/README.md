# Synthetic demo: historical functional independence

## Purpose

This small, self-contained demonstration shows how to read a person-wave dataset,
validate its structure, calculate weighted ADL limitation-free proportions by wave,
apply direct age- and sex-standardization using a fixed pooled reference distribution,
and generate a summary table and trend plot.

**All records and values are simulated. They are not observations from CHARLS, ELSA,
HRS, MHAS, SHARE, or any other study. The results are not manuscript findings.**

This demo is intended to demonstrate basic data handling and a representative
descriptive standardization workflow. It does **not** reproduce the manuscript's
full statistical analyses, multiple imputation, fitted models, or inferential results.

## Contents

- `data/simulated_functional_data.csv`: synthetic person-wave data.
- `scripts/run_demo.R`: self-contained R demonstration script.
- `expected_output/demo_summary_expected.csv`: expected numerical summary.
- `expected_output/expected_console_summary.txt`: compact expected results.

## Requirements

- R (the project documents R 4.5.1 for the final analyses).
- Base R only; no additional R packages are required for this demo.
- No non-standard hardware is required.

The demo uses a small dataset and is designed for an ordinary desktop or laptop.
Actual execution time depends on the local computer and should be measured locally
when completing the software submission checklist.

## Run

Run the command from the repository root:

```bash
Rscript demo/scripts/run_demo.R
```

On Windows, run the equivalent command from Command Prompt or PowerShell with
`Rscript` available on the PATH.

## Expected outputs

The script creates:

- `demo/results/demo_summary.csv`
- `demo/results/demo_trend.png`

It also compares the generated summary against
`demo/expected_output/demo_summary_expected.csv`. A successful run ends with:

```text
Synthetic demo completed successfully.
Expected-output comparison: PASS
```

The expected estimates are weighted descriptive proportions. The standardized
estimate uses the pooled weighted age-by-sex distribution across all synthetic
person-wave records as a fixed reference population.

## Data structure

The dataset contains synthetic participant IDs, survey waves, age, sex, an ADL
limitation-free indicator, four 0-100 intrinsic-capacity domain scores, a 0-3
vitality level, and a positive synthetic analysis weight. Some participants are
not observed in every wave to mimic incomplete follow-up.

## Interpretation and limitations

The synthetic weights are arbitrary positive values and are not survey-provider
weights. The direct-standardization calculation is illustrative and should not
be interpreted as an exact reproduction of the study's primary estimator. The
demo does not implement multiple imputation or the full analytical pipeline.
