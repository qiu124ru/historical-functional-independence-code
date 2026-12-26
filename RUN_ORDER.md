# Canonical execution order

Run commands from the repository root. In the examples below, `python3` and `Rscript` must resolve to the environments described in `README.md`.

## 0. Configure paths and dependencies

```bash
export PROJECT_ROOT="$(pwd)"
export HARMONIZED_CSV_DIR="/authorized/path/to/harmonized_csv"
export ELSA_RAW_DIR="/authorized/path/to/ELSA"
Rscript install_R_packages.R
python3 -m pip install -r requirements.txt
```

## 1. Harmonization and analytical layers

Run, in order:

```text
analysis/01_data_preparation/profile_inputs.py
analysis/01_data_preparation/build_analysis_dataset_v1.py
analysis/01_data_preparation/validate_analysis_dataset_v1.py
analysis/01_data_preparation/build_weight_harmonized.py
analysis/01_data_preparation/restandardize_weight_outputs.py
analysis/01_data_preparation/validate_weight_harmonized.py
analysis/01_data_preparation/merge_weights_into_analysis_v2.py
analysis/01_data_preparation/extract_elsa_rq23_weights.py
analysis/01_data_preparation/build_analysis_ready_v3.py
analysis/01_data_preparation/validate_analysis_ready_v3.py
analysis/01_data_preparation/audit_ic_analysis_ready_v3.py
analysis/01_data_preparation/build_analysis_ready_v4_table1.py
analysis/01_data_preparation/build_rq23_mi_inputs.py
analysis/01_data_preparation/validate_rq23_mi_inputs.py
```

The verified ELSA intrinsic-capacity subsample weight file is required. Do not accept a run that silently continues without it.

## 2. Table 1 and participant flow

```text
analysis/02_table1_and_sample_flow/audit_table1_candidates.py
analysis/02_table1_and_sample_flow/build_table1_rq1.py
analysis/02_table1_and_sample_flow/build_study_flow_diagrams.py
```

## 3. Historical differences in functional independence

```text
analysis/03_historical_differences/extract_rq1_main.py
analysis/03_historical_differences/run_rq1_phenomenon_analysis.R
analysis/03_historical_differences/extract_rq1_sensitivity.py
analysis/03_historical_differences/audit_rq1_age_functions.R
analysis/03_historical_differences/run_rq1_sensitivity_analyses.R
analysis/03_historical_differences/run_rq1_share_design_variance.R
analysis/03_historical_differences/run_rq1_age_specific_marginal_contrasts.R
analysis/03_historical_differences/build_figure1_v2.R
```

Run `run_rq1_gee_one.R` and `run_rq1_glmm_one.R` for each requested study argument before final aggregation of those sensitivity results.

## 4. Statistical accounting by intrinsic capacity and social composition

The primary intrinsic-capacity analysis uses 50 imputations and 10 iterations. Run `run_rq2_mi_analysis.R` separately for every analysis unit by setting `RQ2_LIMIT_UNIT`, then aggregate only after all 21 units are present.

```bash
RQ2_M=50 RQ2_MAXIT=10 RQ2_LIMIT_UNIT=<unit> Rscript analysis/04_statistical_accounting/run_rq2_mi_analysis.R
Rscript analysis/04_statistical_accounting/audit_and_aggregate_rq2.R
Rscript analysis/04_statistical_accounting/run_rq2_complete_case.R
python3 analysis/04_statistical_accounting/build_rq2_analysis_bundle.py
```

Domain-specific accounting reuses the completed imputation objects:

```bash
RQ2_DOMAIN_LIMIT_UNIT=<unit> Rscript analysis/04_statistical_accounting/run_rq2_domain_accounting.R
Rscript analysis/04_statistical_accounting/aggregate_rq2_domain_accounting.R
```

Social-composition analysis:

```text
analysis/04_statistical_accounting/extract_results7_input.py
analysis/04_statistical_accounting/run_results7_social_composition_mi.R
analysis/04_statistical_accounting/run_results7_complete_case_sensitivity.R
```

The social-composition model uses its prespecified fixed seed and 20 imputations. It is separate from the `mice` objects used for the intrinsic-capacity analyses.

Create the final combined figure:

```bash
Rscript analysis/04_statistical_accounting/plot_figure2_statistical_accounting_v2.R
```

## 5. Historical modification of the intrinsic-capacity–function relationship

For the composite, domain and nonlinear scripts, run each of the 21 units separately with `RQ3_LIMIT_UNIT`, then aggregate:

```text
run_rq3_composite_mi_analysis.R → aggregate_rq3_composite.R
run_rq3_domain_mi_analysis.R → aggregate_rq3_domains.R
run_rq3_nonlinear_mi_analysis.R → aggregate_rq3_nonlinear_mi.R
run_rq3_composite_sensitivity.R
build_rq3_analysis_bundle.py
run_results5_heterogeneity.R
build_figure3_historical_stability_final.R
```

All scripts are under `analysis/05_ic_function_modification/`.

## 6. Limitation-severity distribution

```text
analysis/06_limitation_distribution/extract_rq6_severity_input.py
analysis/06_limitation_distribution/run_rq6_severity_analysis.R
analysis/06_limitation_distribution/run_rq6_distribution_analysis.R
analysis/06_limitation_distribution/build_figure4_distributional_change.R
```

The multinomial four-category model is descriptive. Formal inference is supplied by the mean-count and threshold analyses.

## 7. Population-level configuration synthesis

After the historical contrast, severity and modification outputs exist:

```bash
Rscript analysis/07_population_configurations/build_figure5_population_configurations.R
```

## 8. Final sensitivity audit

```text
analysis/08_sensitivity/run_final_missing_sensitivity.R
analysis/08_sensitivity/build_final_sensitivity_outputs.py
```

## Completion checks

- All validation scripts finish without error.
- No structurally unavailable intrinsic-capacity domain is imputed.
- Base and adjusted statistical-accounting models use identical analytical records.
- All 21 intrinsic-capacity analysis units exist before aggregation.
- The final sample counts equal 437,590 person-waves/149,859 participants and 234,950 person-waves/109,783 participants for the primary and intrinsic-capacity-compatible samples, respectively.
- Figure source-data files contain aggregate estimates only.
- `sha256sum -c SHA256SUMS.txt` succeeds on Linux, or `shasum -a 256 -c SHA256SUMS.txt` succeeds on macOS.
