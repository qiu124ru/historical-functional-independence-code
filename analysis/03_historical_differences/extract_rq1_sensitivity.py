import pandas as pd

src = "outputs/analysis_dataset_all_waves_analysis_ready_v4.csv.gz"
dst = "work/rq1_sensitivity_slim.csv.gz"
cols = [
    "record_id", "study", "country_code", "country_name", "person_id", "wave",
    "interview_year", "interview_month", "age", "sex_male", "adl5_limitation_free",
    "rq1_analysis_weight", "rq1_analysis_weight_mean1", "weight_community",
    "weight_combined_residence", "weight_nursing_home", "survey_psu",
    "survey_stratum1", "survey_stratum2", "eligible_rq1_main",
    "eligible_rq1_expanded_50_89", "covid_affected_wave", "post_march_2020_record",
    "proxy_interview_source",
]
d = pd.read_csv(src, usecols=cols, low_memory=False)
rq1_studies = ["CHARLS", "ELSA", "HRS", "MHAS", "SHARE"]
base = d.study.isin(rq1_studies) & d.adl5_limitation_free.notna() & d.sex_male.notna()
# Keep every row that can contribute to the primary, expanded-age, COVID-inclusive,
# or HRS combined-residence analyses. Exact model masks are applied in R.
keep = base & d.age.between(50, 89) & (
    d.rq1_analysis_weight.gt(0) | d.weight_combined_residence.gt(0)
)
d.loc[keep, cols].to_csv(dst, index=False, compression="gzip")
print(f"wrote {keep.sum():,} rows to {dst}")
