#!/usr/bin/env python3
"""High-signal quality checks for the all-wave harmonized dataset."""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
from collections import Counter, defaultdict
import os
from pathlib import Path


SOURCE_DIR = Path(os.environ.get("HARMONIZED_CSV_DIR", "data/harmonized_csv"))
DATA = Path("outputs/analysis_dataset_all_waves_v1.csv.gz")
OUT_STUDY = Path("outputs/analysis_dataset_all_waves_v1_study_qa.csv")
OUT_JSON = Path("outputs/analysis_dataset_all_waves_v1_quality_summary.json")

EXPECTED_ROWS = {
    "CHARLS": 96628,
    "ELSA": 90069,
    "HRS": 208674,
    "KLOSA": 44273,
    "LASI": 73408,
    "MHAS": 76506,
    "SHARE": 327266,
}


def in_range(value: str, low: float, high: float) -> bool:
    if value == "":
        return True
    try:
        result = float(value)
    except ValueError:
        return False
    return low <= result <= high


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    counts: dict[str, Counter] = defaultdict(Counter)
    people: dict[str, set[str]] = defaultdict(set)
    waves: dict[str, set[str]] = defaultdict(set)
    countries: dict[str, set[str]] = defaultdict(set)
    record_ids: set[str] = set()
    person_wave_keys: set[str] = set()
    errors = Counter()
    total_rows = 0

    with gzip.open(DATA, "rt", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        header = reader.fieldnames or []
        for row in reader:
            total_rows += 1
            study = row["study"]
            q = counts[study]
            q["rows"] += 1
            people[study].add(row["person_id"])
            waves[study].add(row["wave"])
            countries[study].add(row["country_name"])
            q["age_present"] += bool(row["age"])
            q["age_derived"] += row["age_harmonization_method"].startswith(
                "derived"
            )
            q["adl5_complete"] += row["adl5_nonmissing_n"] == "5"
            q["adl5_independent"] += (
                row["functional_independent_adl5"] == "1"
            )
            q["cognition_present"] += bool(row["cognition_memory_pct"])
            q["psychological_present"] += bool(
                row["psychological_capacity_pct"]
            )
            q["sensory_complete"] += bool(
                row["sensory_capacity_pct_complete"]
            )
            q["grip_present"] += bool(row["grip_best_kg"])
            q["bmi_present"] += bool(row["bmi_validated"])
            q["ic_proxy_complete5"] += (
                row["ic_proxy_complete_5domains"] == "1"
            )
            q["rq1_eligible"] += row["analysis_rq1_eligible_v1"] == "1"
            q["rq2_rq3_complete_proxy_eligible"] += (
                row[
                    "analysis_rq2_rq3_complete_proxy_eligible_v1"
                ]
                == "1"
            )

            record_id = row["record_id"]
            if record_id in record_ids:
                errors["duplicate_record_id"] += 1
            record_ids.add(record_id)
            person_wave_key = row["person_wave_key"]
            if person_wave_key in person_wave_keys:
                errors["duplicate_person_wave_key"] += 1
            person_wave_keys.add(person_wave_key)

            if not in_range(row["age"], 0, 125):
                errors["age_out_of_range_or_non_numeric"] += 1
            for field in (
                "functional_independent_adl5",
                "functional_independent_iadl5",
                "functional_independent_source_adl",
                "ic_proxy_complete_5domains",
                "analysis_rq1_eligible_v1",
                "analysis_rq2_rq3_complete_proxy_eligible_v1",
            ):
                if row[field] not in {"", "0", "1"}:
                    errors[f"invalid_binary:{field}"] += 1
            for field, low, high in (
                ("adl5_limit_count", 0, 5),
                ("iadl5_limit_count", 0, 5),
                ("cognition_memory_pct", 0, 100),
                ("psychological_capacity_pct", 0, 100),
                ("vision_capacity_pct", 0, 100),
                ("hearing_capacity_pct", 0, 100),
                ("sensory_capacity_pct_complete", 0, 100),
                ("bmi_validated", 10, 80),
                ("vitality_bmi_score_global_0_3", 0, 3),
                ("multimorbidity_count_core8", 0, 8),
            ):
                if not in_range(row[field], low, high):
                    errors[f"invalid_range:{field}"] += 1

            if row["adl5_limit_count"]:
                expected = str(int(float(row["adl5_limit_count"]) == 0))
                if row["functional_independent_adl5"] != expected:
                    errors["adl5_independence_inconsistent"] += 1
            if row["analysis_rq1_eligible_v1"] == "1":
                if not (
                    row["age"]
                    and row["wave"]
                    and row["functional_independent_adl5"]
                ):
                    errors["rq1_flag_inconsistent"] += 1
            if (
                row["analysis_rq2_rq3_complete_proxy_eligible_v1"]
                == "1"
                and row["ic_proxy_complete_5domains"] != "1"
            ):
                errors["rq2_rq3_flag_inconsistent"] += 1

    study_rows = []
    for study in sorted(counts):
        q = counts[study]
        n = q["rows"]
        study_rows.append(
            {
                "study": study,
                "rows": n,
                "expected_source_rows": EXPECTED_ROWS[study],
                "all_source_rows_retained": int(
                    n == EXPECTED_ROWS[study]
                ),
                "unique_people": len(people[study]),
                "countries": len(countries[study]),
                "waves": len(waves[study]),
                "wave_values": ",".join(
                    sorted(waves[study], key=lambda x: float(x))
                ),
                "age_present_n": q["age_present"],
                "age_derived_n": q["age_derived"],
                "adl5_complete_n": q["adl5_complete"],
                "adl5_complete_pct": q["adl5_complete"] / n * 100,
                "adl5_independent_n": q["adl5_independent"],
                "adl5_independent_among_complete_pct": (
                    q["adl5_independent"]
                    / q["adl5_complete"]
                    * 100
                    if q["adl5_complete"]
                    else 0
                ),
                "cognition_present_pct": q["cognition_present"] / n * 100,
                "psychological_present_pct": (
                    q["psychological_present"] / n * 100
                ),
                "sensory_complete_pct": q["sensory_complete"] / n * 100,
                "grip_present_pct": q["grip_present"] / n * 100,
                "bmi_present_pct": q["bmi_present"] / n * 100,
                "ic_proxy_complete5_n": q["ic_proxy_complete5"],
                "ic_proxy_complete5_pct": (
                    q["ic_proxy_complete5"] / n * 100
                ),
                "rq1_eligible_n": q["rq1_eligible"],
                "rq2_rq3_complete_proxy_eligible_n": (
                    q["rq2_rq3_complete_proxy_eligible"]
                ),
            }
        )

    with OUT_STUDY.open(
        "w", encoding="utf-8-sig", newline=""
    ) as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(study_rows[0])
        )
        writer.writeheader()
        writer.writerows(study_rows)

    source_manifest = {}
    for study in EXPECTED_ROWS:
        path = SOURCE_DIR / f"{study.lower()}.csv"
        source_manifest[study] = {
            "path": str(path),
            "size_bytes": path.stat().st_size,
            "sha256": sha256(path),
        }
    result = {
        "data_path": str(DATA),
        "data_size_bytes": DATA.stat().st_size,
        "data_sha256": sha256(DATA),
        "row_count": total_rows,
        "column_count": len(header),
        "all_rows_retained": all(
            counts[study]["rows"] == expected
            for study, expected in EXPECTED_ROWS.items()
        ),
        "duplicate_record_ids": errors["duplicate_record_id"],
        "duplicate_person_wave_keys": errors[
            "duplicate_person_wave_key"
        ],
        "validation_errors": dict(errors),
        "source_manifest": source_manifest,
    }
    OUT_JSON.write_text(
        json.dumps(result, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
