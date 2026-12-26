# Historical differences in functional independence across ageing populations

Version 1.0.0 — 18 September 2026

This repository contains the statistical analysis code and aggregate figure source data for the multicohort study of historical differences in late-life functional independence, intrinsic capacity and limitation severity. It is organized to match the final manuscript Results rather than the internal research-question labels used during development.

## Scientific scope

The analysis uses repeated cross-sectional observations within five longitudinal ageing studies: CHARLS, ELSA, HRS, MHAS and SHARE. The primary estimand is the age- and sex-standardized difference in functional independence between the latest and earliest eligible pre-pandemic survey waves within each population. Subsequent analyses examine statistical accounting by measured intrinsic capacity and social composition, historical modification of the intrinsic-capacity–function relationship, the full limitation-severity distribution and cross-population configurations.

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
- `source_data/`: aggregate, non-identifiable data underlying Figs. 1–5.
- `config/example.env`: local path configuration template.
- `RUN_ORDER.md`: exact scientific execution sequence.
- `DATA_REQUIREMENTS.md`: data products, versions and access restrictions.
- `CODE_AVAILABILITY.md`: manuscript-ready Code availability language.
- `SHA256SUMS.txt`: integrity manifest generated for this release.

## Data are not included

No licensed respondent-level data, derived row-level analytical datasets, imputed datasets, fitted objects or study-supplied codebooks are distributed. Users must obtain each parent or harmonized dataset from its official provider and accept the applicable data-use terms. See `DATA_REQUIREMENTS.md`.

The files under `source_data/` are aggregate population-level figure data and contain no participant identifiers.

## Software

The final analyses were performed with R 4.5.1 and Python 3.12.14. Required R packages are listed in `install_R_packages.R`; Python packages are listed in `requirements.txt`. Package-version locking was not available for the original completed environment, so this repository does not claim an exact `renv.lock`. A new execution should save `sessionInfo()` and `pip freeze` alongside its outputs.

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

## Reproducibility boundaries

- Survey wave was modeled categorically; endpoint contrasts are not annualized rates of change.
- The principal age range is 60–89 years; ages 50–89 years form an expansion analysis.
- Primary estimates use eligible pre-pandemic waves. Pandemic-affected observations are reserved for sensitivity analyses.
- Intrinsic-capacity domains that were structurally unavailable at a study-wave were not imputed.
- The composite intrinsic-capacity score is the equal-weight mean of five 0–100 domains and was not standardized within wave.
- Statistical accounting is descriptive and is not interpreted as causal mediation.
- Cross-population summaries and correlations are descriptive ecological analyses, not universal effects or formal population classifications.

## Integrity and privacy

The repository contains no local usernames, absolute workstation paths, respondent identifiers, raw data or credentials. `SHA256SUMS.txt` can be used to confirm that the distributed files have not changed.

## Citation and licence

Citation metadata are supplied in `CITATION.cff`. Replace the provisional author and manuscript fields before public deposit. A software licence should be selected by the authors or their institution before public release; no licence is asserted by this draft attachment.

## Synthetic demonstration

A self-contained demonstration using entirely simulated person-wave data is provided in `demo/`.

The demo illustrates data validation, weighted descriptive estimates, direct age- and sex-standardization, and generation of summary outputs. All records are simulated and are not derived from CHARLS, ELSA, HRS, MHAS, SHARE, or the manuscript's study participants.

Run from the repository root:

```bash
Rscript demo/scripts/run_demo.R
```

The demonstration uses base R and requires no additional R packages. See `demo/README.md` for data descriptions, expected outputs, and limitations.

This demonstration does not reproduce the manuscript's complete multiple-imputation or inferential analysis pipeline.

