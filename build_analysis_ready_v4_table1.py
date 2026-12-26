from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
INPUT = ROOT / "outputs/analysis_dataset_all_waves_analysis_ready_v3.csv.gz"
OUTPUT = ROOT / "outputs/analysis_dataset_all_waves_analysis_ready_v4.csv.gz"
QA = ROOT / "outputs/analysis_ready_v4_education_partner_qa.csv"

if OUTPUT.exists():
    OUTPUT.unlink()

qa_parts = []
first = True
for chunk in pd.read_csv(INPUT, chunksize=100_000, low_memory=False):
    edu = pd.to_numeric(chunk["education_level_source"], errors="coerce")
    marital = pd.to_numeric(chunk["marital_status_source"], errors="coerce")

    chunk["education_level_3"] = edu.where(edu.isin([1, 2, 3])).astype("Int64")
    chunk["education_level_3_label"] = chunk["education_level_3"].map({
        1: "less_than_upper_secondary",
        2: "upper_secondary_or_vocational",
        3: "tertiary",
    })

    chunk["married_or_partnered"] = pd.Series(pd.NA, index=chunk.index, dtype="Int64")
    chunk.loc[marital.isin([1, 2, 3]), "married_or_partnered"] = 1
    chunk.loc[marital.isin([4, 5, 7, 8]), "married_or_partnered"] = 0
    chunk["married_or_partnered_label"] = chunk["married_or_partnered"].map({
        1: "married_or_partnered",
        0: "not_married_or_partnered",
    })

    qa = (
        chunk.groupby(["study", "wave"], dropna=False)
        .agg(
            person_waves=("record_id", "size"),
            education_observed=("education_level_3", "count"),
            partner_observed=("married_or_partnered", "count"),
        )
        .reset_index()
    )
    qa_parts.append(qa)
    chunk.to_csv(OUTPUT, mode="w" if first else "a", header=first, index=False,
                 compression={"method": "gzip", "compresslevel": 5})
    first = False

qa = pd.concat(qa_parts).groupby(["study", "wave"], as_index=False).sum()
qa["education_observed_pct"] = (100 * qa["education_observed"] / qa["person_waves"]).round(2)
qa["partner_observed_pct"] = (100 * qa["partner_observed"] / qa["person_waves"]).round(2)
qa.to_csv(QA, index=False)

check = pd.read_csv(OUTPUT, usecols=[
    "record_id", "education_level_3", "education_level_3_label",
    "married_or_partnered", "married_or_partnered_label",
], low_memory=False)
assert len(check) == 916_824
assert check["record_id"].is_unique
assert set(check["education_level_3"].dropna().unique()).issubset({1, 2, 3})
assert set(check["married_or_partnered"].dropna().unique()).issubset({0, 1})
assert check.loc[check["education_level_3"].notna(), "education_level_3_label"].notna().all()
assert check.loc[check["married_or_partnered"].notna(), "married_or_partnered_label"].notna().all()

print(f"Created {OUTPUT.name}: {len(check):,} person-waves")
print(f"Education observed: {check['education_level_3'].notna().sum():,}")
print(f"Partner status observed: {check['married_or_partnered'].notna().sum():,}")
