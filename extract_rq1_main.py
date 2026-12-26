import pandas as pd

src = "outputs/analysis_dataset_all_waves_analysis_ready_v4.csv.gz"
dst = "work/rq1_main_slim.csv.gz"
cols = [
    "study", "country_code", "country_name", "person_id", "wave", "interview_year", "age",
    "sex_male", "adl5_limitation_free", "rq1_analysis_weight_mean1",
    "survey_psu", "survey_stratum1", "survey_stratum2", "eligible_rq1_main",
]
d = pd.read_csv(src, usecols=cols, low_memory=False)
d = d.loc[d["eligible_rq1_main"].eq(1), cols[:-1]].copy()
d.to_csv(dst, index=False, compression="gzip")
print(f"wrote {len(d):,} rows to {dst}")
