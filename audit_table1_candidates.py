from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
INPUT = ROOT / "outputs/analysis_dataset_all_waves_analysis_ready_v3.csv.gz"
OUT = ROOT / "outputs"

CANDIDATES = {
    "age": "Age, years",
    "sex_male": "Sex",
    "functional_independent_adl5": "Functionally independent in ADL5",
    "adl5_limit_count": "Number of ADL5 limitations",
    "adl5_limit_severity_group": "ADL5 limitation severity",
    "education_level_source": "Education level (source coding)",
    "education_years_source": "Years of education (source coding)",
    "marital_status_source": "Marital status (source coding)",
    "living_arrangement_source": "Living arrangement (source coding)",
    "institution_residence_source": "Institutional residence (source coding)",
    "rural_urban_source": "Rural/urban residence (source coding)",
    "multimorbidity_count_core8": "Core-8 multimorbidity count",
    "ic_cognition_0_100": "Cognition capacity",
    "ic_psychological_0_100": "Psychological capacity",
    "ic_sensory_0_100": "Sensory capacity",
    "ic_locomotion_0_100": "Locomotion capacity",
    "ic_vitality_0_100": "Vitality proxy",
    "ic_composite_equal_0_100": "Equal-weight composite IC",
}

cols = [
    "study", "country_code", "wave", "person_id", "eligible_rq1_main",
    "eligible_rq2_main_mi", "rq1_analysis_weight", "rq23_analysis_weight",
] + list(CANDIDATES)

df = pd.read_csv(INPUT, usecols=cols, low_memory=False)


def coverage_table(data: pd.DataFrame, sample: str) -> pd.DataFrame:
    rows = []
    for study, part in data.groupby("study", sort=True):
        for variable, label in CANDIDATES.items():
            observed = int(part[variable].notna().sum())
            unique = int(part[variable].nunique(dropna=True))
            rows.append({
                "sample": sample,
                "study": study,
                "variable": variable,
                "label": label,
                "person_waves": len(part),
                "observed_n": observed,
                "observed_pct": round(100 * observed / len(part), 2),
                "distinct_nonmissing": unique,
            })
    return pd.DataFrame(rows)


rq1 = df.loc[df["eligible_rq1_main"].eq(1)].copy()
rq23 = df.loc[df["eligible_rq2_main_mi"].eq(1)].copy()
coverage = pd.concat([
    coverage_table(rq1, "RQ1_main"),
    coverage_table(rq23, "RQ2_RQ3_MI_input"),
], ignore_index=True)
coverage.to_csv(OUT / "table1_candidate_variable_coverage.csv", index=False)

wave_rows = []
for study, part in rq1.groupby("study", sort=True):
    waves = sorted(part["wave"].dropna().unique().tolist())
    first_wave, last_wave = waves[0], waves[-1]
    for label, wave in [("earliest_eligible", first_wave), ("latest_eligible", last_wave)]:
        p = part.loc[part["wave"].eq(wave)]
        wave_rows.append({
            "study": study,
            "wave_position": label,
            "wave": wave,
            "person_waves": len(p),
            "participants": p["person_id"].nunique(),
            "countries": p["country_code"].nunique(),
        })
pd.DataFrame(wave_rows).to_csv(OUT / "table1_earliest_latest_wave_counts.csv", index=False)

codes = []
source_vars = [
    "education_level_source", "education_years_source", "marital_status_source",
    "living_arrangement_source", "institution_residence_source", "rural_urban_source",
]
for study, part in rq1.groupby("study", sort=True):
    for variable in source_vars:
        vals = part[variable].dropna()
        examples = sorted(vals.astype(str).unique().tolist())[:20]
        codes.append({
            "study": study,
            "variable": variable,
            "observed_pct": round(100 * len(vals) / len(part), 2),
            "distinct_nonmissing": vals.nunique(),
            "first_20_codes": " | ".join(examples),
        })
pd.DataFrame(codes).to_csv(OUT / "table1_source_coding_audit.csv", index=False)

print(f"RQ1 rows: {len(rq1):,}; studies: {rq1['study'].nunique()}")
print(f"RQ2/RQ3 rows: {len(rq23):,}; studies: {rq23['study'].nunique()}")
print(coverage.pivot_table(index='variable', columns=['sample', 'study'], values='observed_pct').to_string())
