import csv
import gzip
from collections import Counter, defaultdict

SOURCE = "outputs/analysis_dataset_all_waves_analysis_ready_v4.csv.gz"
TARGET = "work/results7_social_composition_input.csv.gz"
COLUMNS = [
    "study", "country_code", "country_name", "person_id", "wave",
    "interview_year", "age", "sex_male", "adl5_limitation_free",
    "education_level_3", "married_or_partnered",
    "rq1_analysis_weight_mean1", "survey_psu", "survey_stratum1",
    "survey_stratum2", "eligible_rq1_main",
]

qa = defaultdict(Counter)
with gzip.open(SOURCE, "rt", encoding="utf-8-sig", newline="") as src, gzip.open(
    TARGET, "wt", encoding="utf-8", newline="", compresslevel=6
) as dst:
    reader = csv.DictReader(src)
    missing = [c for c in COLUMNS if c not in reader.fieldnames]
    if missing:
        raise RuntimeError(f"Missing columns: {missing}")
    writer = csv.DictWriter(dst, fieldnames=COLUMNS[:-1])
    writer.writeheader()
    for row in reader:
        if row["eligible_rq1_main"] != "1":
            continue
        writer.writerow({c: row[c] for c in COLUMNS[:-1]})
        unit = row["country_code"] if row["study"] == "SHARE" else row["study"]
        qa[unit]["rows"] += 1
        qa[unit]["education_observed"] += int(row["education_level_3"] != "")
        qa[unit]["partner_observed"] += int(row["married_or_partnered"] != "")

for unit in sorted(qa):
    z = qa[unit]
    print(unit, z["rows"], z["education_observed"], z["partner_observed"])
