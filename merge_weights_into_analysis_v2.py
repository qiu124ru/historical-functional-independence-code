import csv
import gzip
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
ANALYSIS = ROOT / "outputs" / "analysis_dataset_all_waves_v1.csv"
WEIGHT_DIR = ROOT / "outputs" / "weight_harmonized"
OUT = ROOT / "outputs" / "analysis_dataset_all_waves_weighted_v2.csv"
OUT_GZ = ROOT / "outputs" / "analysis_dataset_all_waves_weighted_v2.csv.gz"
QA = ROOT / "outputs" / "过程文件" / "analysis_dataset_all_waves_weighted_v2_weight_qa.csv"
SUMMARY = ROOT / "outputs" / "过程文件" / "analysis_dataset_all_waves_weighted_v2_build_summary.json"

STUDIES = ["charls", "elsa", "hrs", "klosa", "lasi", "mhas", "share"]
WEIGHT_COLUMNS = [
    "weight_main",
    "weight_main_source",
    "weight_main_mean1",
    "weight_main_positive",
    "weight_main_available",
    "weight_scaling_unit",
    "weight_household",
    "weight_biomarker",
    "weight_biomarker_eligible",
    "weight_longitudinal",
    "weight_longitudinal_wave1_base",
    "weight_longitudinal_wave4_base",
    "weight_longitudinal_wave5_base",
    "weight_community",
    "weight_nursing_home",
    "weight_combined_residence",
    "weight_physical_measure",
    "weight_physical_source",
    "weight_design",
    "survey_psu",
    "survey_stratum1",
    "survey_stratum2",
    "survey_cluster_source",
    "survey_stratum_source",
    "survey_psu_source",
    "survey_stratum1_source",
    "survey_stratum2_source",
    "weight_household_id",
    "sample_cohort_source",
    "sampling_state",
    "sampling_ssu_candidate",
    "subsample",
]


def number(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


weight_handles = {}
weight_readers = {}
weight_headers = {}
weight_counts = Counter()
for study in STUDIES:
    handle = (WEIGHT_DIR / f"{study}_weights.csv").open(
        "r", encoding="utf-8-sig", newline=""
    )
    reader = csv.DictReader(handle)
    weight_handles[study] = handle
    weight_readers[study] = reader
    weight_headers[study] = set(reader.fieldnames or [])

qa = defaultdict(lambda: {
    "rows": 0,
    "weight_available_n": 0,
    "weight_positive_n": 0,
    "weight_zero_n": 0,
    "weight_missing_n": 0,
    "weight_mean1_sum": 0.0,
    "weight_mean1_n": 0,
})
person_wave_seen = set()
duplicate_person_wave = 0
study_source_last = Counter()

with ANALYSIS.open("r", encoding="utf-8-sig", newline="") as source, OUT.open(
    "w", encoding="utf-8-sig", newline=""
) as target:
    reader = csv.DictReader(source)
    output_fields = list(reader.fieldnames or []) + WEIGHT_COLUMNS
    writer = csv.DictWriter(target, fieldnames=output_fields, extrasaction="ignore")
    writer.writeheader()

    for row in reader:
        study = row["study"].strip().lower()
        if study not in weight_readers:
            raise RuntimeError(f"Unexpected study in analysis layer: {study}")
        source_row = int(row["source_row_number"])
        expected = study_source_last[study] + 1
        if source_row != expected:
            raise RuntimeError(
                f"Non-contiguous source row for {study}: got {source_row}, expected {expected}"
            )
        study_source_last[study] = source_row

        try:
            weight_row = next(weight_readers[study])
        except StopIteration as exc:
            raise RuntimeError(f"Weight file ended early for {study}") from exc
        weight_counts[study] += 1
        for column in WEIGHT_COLUMNS:
            row[column] = weight_row.get(column, "") if column in weight_headers[study] else ""

        wave = row["wave"]
        country = row["country_code"] if study == "share" else row["study"]
        unit = (study, wave, country)
        stats = qa[unit]
        stats["rows"] += 1
        available = row["weight_main_available"] == "1"
        positive = row["weight_main_positive"] == "1"
        main = number(row["weight_main"])
        scaled = number(row["weight_main_mean1"])
        stats["weight_available_n"] += int(available)
        stats["weight_positive_n"] += int(positive)
        stats["weight_zero_n"] += int(main == 0)
        stats["weight_missing_n"] += int(main is None)
        if scaled is not None:
            stats["weight_mean1_sum"] += scaled
            stats["weight_mean1_n"] += 1

        key = row["person_wave_key"]
        if key in person_wave_seen:
            duplicate_person_wave += 1
        person_wave_seen.add(key)
        writer.writerow(row)

for study, reader in weight_readers.items():
    if next(reader, None) is not None:
        raise RuntimeError(f"Weight file has unmatched trailing rows for {study}")
for handle in weight_handles.values():
    handle.close()

with QA.open("w", encoding="utf-8-sig", newline="") as handle:
    fields = [
        "study", "wave", "standardization_group", "rows", "weight_available_n",
        "weight_positive_n", "weight_zero_n", "weight_missing_n",
        "weight_main_mean1_mean", "mean1_deviation_from_1",
    ]
    writer = csv.DictWriter(handle, fieldnames=fields)
    writer.writeheader()
    for (study, wave, country), stats in sorted(qa.items()):
        mean1 = (
            stats["weight_mean1_sum"] / stats["weight_mean1_n"]
            if stats["weight_mean1_n"] else None
        )
        writer.writerow({
            "study": study.upper(),
            "wave": wave,
            "standardization_group": country,
            **{k: stats[k] for k in [
                "rows", "weight_available_n", "weight_positive_n",
                "weight_zero_n", "weight_missing_n",
            ]},
            "weight_main_mean1_mean": "" if mean1 is None else f"{mean1:.12f}",
            "mean1_deviation_from_1": "" if mean1 is None else f"{abs(mean1 - 1):.12g}",
        })

with OUT.open("rb") as source, gzip.open(OUT_GZ, "wb", compresslevel=6) as target:
    for block in iter(lambda: source.read(1024 * 1024), b""):
        target.write(block)

summary = {
    "input_analysis": str(ANALYSIS),
    "weight_inputs": {s: str(WEIGHT_DIR / f"{s}_weights.csv") for s in STUDIES},
    "rows_by_study": dict(weight_counts),
    "total_rows": sum(weight_counts.values()),
    "added_weight_columns": WEIGHT_COLUMNS,
    "duplicate_person_wave_key_count": duplicate_person_wave,
    "output_csv": str(OUT),
    "output_csv_sha256": sha256(OUT),
    "output_gzip": str(OUT_GZ),
    "output_gzip_sha256": sha256(OUT_GZ),
    "merge_key": "study + source_row_number; both layers preserve original source CSV order",
}
SUMMARY.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
print(json.dumps(summary, ensure_ascii=False, indent=2))
