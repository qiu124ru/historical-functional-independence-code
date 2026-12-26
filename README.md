# Historical differences in functional independence across ageing populations

Version 1.0.1 — 26 December 2026

This repository contains the statistical analysis code and aggregate figure source data for a multicohort study of historical differences in late-life functional independence, intrinsic capacity and limitation severity. It is organized to match the final manuscript Results rather than the internal research-question labels used during development.

## Scientific scope

The analysis uses repeated cross-sectional observations within five longitudinal ageing studies: CHARLS, ELSA, HRS, MHAS and SHARE.

The primary estimand is the age- and sex-standardized difference in functional independence between the latest and earliest eligible pre-pandemic survey waves within each population.

Subsequent analyses examine statistical accounting by measured intrinsic capacity and social composition, historical modification of the intrinsic-capacity–function relationship, the full limitation-severity distribution and cross-population configurations.

The primary sample contains 437,590 person-wave observations from 149,859 participants across 22 populations. The intrinsic-capacity-compatible sample contains 234,950 person-wave observations from 109,783 participants across 21 populations.

## Repository contents

- `analysis/01_data_preparation/`: all-wave harmonization, survey-weight integration, validation and analytical layers.
- `analysis/02_table1_and_sample_flow/`: analytical sample description, Table 1 and participant-flow code.
- `analysis/03_historical_differences/`: primary historical contrasts, age-specific contrasts and Result 1/Figure 1 code.
- `analysis/04_statistical_accounting/`: five-domain and domain-specific intrinsic-capacity accounting, education/partner accounting and Figure 2.
- `analysis/05_ic_function_modification/`: composite/domain interaction analyses, nonlinear analyses, descriptive heterogeneity and Figure 3.
- `analysis/06_limitation_distribution/`: count, threshold and four-category severity analyses and Figure 4.
- `analysis/07_population_configurations/`: descriptive cross-population synthesis and Figure 5.
- `analysis/08_sensitivity/`: conclusion-level sensitivity audit.
- `metadata/`: harmonized-variable dictionaries, source mappings and weight mappings.
- `source_data/`: aggregate, non-identifiable data underlying Figures 1–5.
- `config/example.env`: local path configuration template.
- `demo/`: standalone synthetic-data demonstration.
- `RUN_ORDER.md`: exact scientific execution sequence.
- `DATA_REQUIREMENTS.md`: data products, versions and access restrictions.
- `CODE_AVAILABILITY.md`: manuscript-ready Code availability language.
- `SHA256SUMS.txt`: integrity manifest generated for this release.

## Data are not included

No licensed respondent-level data, derived row-level analytical datasets, imputed datasets, fitted objects or study-supplied codebooks are distributed.

Users must obtain each parent or harmonized dataset directly from its official provider and comply with the applicable data-use terms. See `DATA_REQUIREMENTS.md`.

The files under `source_data/` contain aggregate population-level figure data and no participant identifiers.

## Software

The final analyses were performed using:

- R 4.5.1
- Python 3.12.14

Required R packages are listed in `install_R_packages.R`. Python packages are listed in `requirements.txt`.

Package-version locking was not available for the original completed environment; therefore, this repository does not claim an exact `renv.lock` or equivalent environment lockfile.

A new execution should save `sessionInfo()` and `pip freeze` alongside its outputs to document the computational environment.

## Tested environment and demonstration runtime

The repository's standalone demonstration was tested in the following environment:

- Operating system: macOS Tahoe 26.7.3
- Hardware: MacBook Air, Apple M4, 16 GB RAM
- Python version for the full analytical pipeline: 3.12.14

The full analytical environment used R 4.5.1 and Python 3.12.14.

No specialized hardware is required for the standalone demonstration.

### Standalone synthetic demonstration

A self-contained demonstration using entirely simulated person-wave data is provided in `demo/`.

The demonstration illustrates data validation, weighted descriptive estimates, direct age- and sex-standardization using a fixed pooled reference distribution, and generation of summary outputs.

All records and values are simulated. They are not observations from CHARLS, ELSA, HRS, MHAS, SHARE or any other study, and are not derived from the manuscript's study participants.

The standalone demonstration uses base R and does not require additional R package installations.

Run the demonstration from the repository root:

```bash
Rscript demo/scripts/run_demo.R
```

The demonstration was successfully executed on the tested system with an observed wall-clock runtime of approximately 0.25 seconds. Actual runtime may vary depending on hardware and operating system.

Expected outputs include:

- `demo_summary.csv`
- `demo_trend.png`

The numerical summary is automatically compared against the supplied expected output. The validation completed successfully.

The demonstration does not reproduce the manuscript's complete multiple-imputation or inferential analysis pipeline.

## Installation requirements

For the standalone synthetic demonstration, no additional R package installation is required once R is installed and the repository is available locally.

The full analytical pipeline requires the R and Python dependencies specified in:

- `install_R_packages.R`
- `requirements.txt`

Installation time for the full analytical environment depends on the operating system, network speed, package availability and whether packages need to be compiled.

The time required to obtain licensed study datasets is separate from software installation time.

## Quick start

1. Obtain the licensed datasets listed in `DATA_REQUIREMENTS.md`.

2. Copy `config/example.env` to a local shell configuration and set the authorized data paths.

3. Run every command from the repository root.

4. Install software dependencies:

```bash
Rscript install_R_packages.R
python3 -m pip install -r requirements.txt
```

5. Follow `RUN_ORDER.md`. The multiple-imputation stages are computationally intensive and are run separately for each analysis unit before aggregation.

6. Confirm that all validation checks and the SHA-256 manifest pass.

To run only the independent synthetic demonstration, follow the instructions in `demo/README.md`.

## Reproducibility boundaries

- Survey wave was modeled categorically; endpoint contrasts are not annualized rates of change.
- The principal age range is 60–89 years; ages 50–89 years form an expansion analysis.
- Primary estimates use eligible pre-pandemic waves. Pandemic-affected observations are reserved for sensitivity analyses.
- Intrinsic-capacity domains that were structurally unavailable at a study-wave were not imputed.
- The composite intrinsic-capacity score is the equal-weight mean of five 0–100 domains and was not standardized within wave.
- Statistical accounting is descriptive and is not interpreted as causal mediation.
- Cross-population summaries and correlations are descriptive ecological analyses, not universal effects or formal population classifications.

## Integrity and privacy

The repository contains no local usernames, absolute workstation paths, respondent identifiers, raw respondent-level data or credentials.

`SHA256SUMS.txt` can be used to confirm that the distributed files have not changed.

The standalone demonstration uses simulated data only.

## Citation and licence

Citation metadata are provided in `CITATION.cff`.

Please cite the associated manuscript when available and cite the archived software release:

Qiu, Ruxia; Dong, Yangyang; Wu, Xi Vivien; Feng, Hui. Code for historical differences in functional independence across ageing populations. Version 1.0.1. Zenodo (2026).

Version-specific DOI: https://doi.org/10.5281/zenodo.25649182

Concept DOI (all versions): https://doi.org/10.5281/zenodo.25646697

This repository is distributed under the MIT License. See `LICENSE` for the full licence text.

GitHub repository: https://github.com/qiu124ru/historical-functional-independence-code

Archived release: https://github.com/qiu124ru/historical-functional-independence-code/releases/tag/v1.0.1