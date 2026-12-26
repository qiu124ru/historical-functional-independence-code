#!/usr/bin/env python3
"""Create the all-wave analysis-ready layer without dropping source records."""

import csv
import gzip
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "outputs" / "analysis_dataset_all_waves_weighted_v2.csv.gz"
OUT = ROOT / "outputs" / "analysis_dataset_all_waves_analysis_ready_v3.csv.gz"
QA = ROOT / "outputs" / "analysis_ready_v3_wave_qa.csv"
DICT = ROOT / "outputs" / "analysis_ready_v3_added_variable_dictionary.csv"
SUMMARY = ROOT / "outputs" / "analysis_ready_v3_build_summary.json"
ELSA_WEIGHT_FILE = ROOT / "outputs" / "过程文件" / "elsa_rq23_nurse_weights.csv"

MAIN_RQ1_WAVES = {
    "CHARLS": {"1", "2", "3", "4"},
    "ELSA": {"1", "2", "3", "5", "6", "7", "8", "9"},
    "HRS": {str(x) for x in range(5, 15)},
    "MHAS": {"1", "2", "3", "4", "5"},
    "SHARE": {"1", "2", "4", "5", "6", "7"},
}
RQ23_CANDIDATE_WAVES = {
    "CHARLS": {"1", "2", "3"},
    "ELSA": {"2", "6", "8"},
    "HRS": {str(x) for x in range(7, 14)},
    "SHARE": {"1", "2", "4", "5", "6", "7"},
}
COVID_WAVES = {"CHARLS": {"5"}, "HRS": {"15"}, "KLOSA": {"8"}, "SHARE": {"8"}}
ADDED = [
    "age_main_60_89", "age_extended_50_89", "covid_affected_wave",
    "post_march_2020_record", "adl5_limitation_free", "adl5_assistance_free",
    "adl5_limit_severity_group", "ic_cognition_0_100", "ic_psychological_0_100",
    "ic_sensory_0_100", "ic_locomotion_0_100", "ic_vitality_0_100",
    "ic_vitality_asian_sensitivity_0_100", "ic_domain_observed_n",
    "ic_complete_5domains", "ic_composite_equal_0_100",
    "rq1_analysis_weight", "rq1_analysis_weight_mean1", "rq1_weight_source",
    "rq23_analysis_weight", "rq23_analysis_weight_mean1", "rq23_weight_source",
    "rq23_weight_status", "rq1_wave_eligible", "rq23_wave_candidate",
    "eligible_rq1_main", "eligible_rq1_expanded_50_89",
    "eligible_rq2_main_mi", "eligible_rq2_complete_case",
    "eligible_rq3_main_mi", "eligible_rq3_complete_case",
    "eligible_lasi_wave1_descriptive", "eligible_klosa_assistance_supplement",
]

ELSA_NURSE_WEIGHTS = {}
if ELSA_WEIGHT_FILE.exists():
    with ELSA_WEIGHT_FILE.open("r", encoding="utf-8-sig", newline="") as f:
        for x in csv.DictReader(f):
            ELSA_NURSE_WEIGHTS[(x["person_id_source"], x["wave"])] = (
                float(x["weight"]), x["source_variable"]
            )


def num(x):
    try:
        v = float(x)
        return v if v == v else None
    except (TypeError, ValueError):
        return None


def positive(x):
    v = num(x)
    return v if v is not None and v > 0 else None


def chosen_weights(row):
    study = row["study"]
    if study == "HRS":
        rq1 = positive(row.get("weight_community"))
        rq1_source = "weight_community"
    else:
        rq1 = positive(row.get("weight_main"))
        rq1_source = "weight_main"
    if study == "CHARLS":
        rq23, source, status = positive(row.get("weight_biomarker")), "weight_biomarker", "verified_biomarker"
    elif study == "HRS":
        rq23, source, status = positive(row.get("weight_physical_measure")), "weight_physical_measure", "verified_physical_measure"
    elif study == "SHARE":
        rq23, source, status = positive(row.get("weight_main")), "weight_main", "verified_main_interview"
    elif study == "LASI":
        rq23, source, status = positive(row.get("weight_biomarker")), "weight_biomarker", "descriptive_only"
    elif study == "ELSA":
        item = ELSA_NURSE_WEIGHTS.get((str(int(float(row["person_id_source"]))) if row.get("person_id_source") else "", row["wave"]))
        rq23, source, status = ((item[0], item[1], "verified_nurse") if item else (None, "", "not_in_verified_nurse_weight_sample"))
    elif study == "MHAS":
        rq23, source, status = None, "", "no_verified_physical_subsample_weight"
    else:
        rq23, source, status = None, "", "excluded_threshold_incompatible"
    return rq1, rq1_source, rq23, source, status


def unit(row):
    return (row["study"], row["wave"], row["country_code"] if row["study"] == "SHARE" else row["study"])


def core(row, lo, hi):
    age = num(row.get("age"))
    return (age is not None and lo <= age <= hi and row.get("sex_male") in {"0", "1"})


# Pass 1: calculate means for selected weights and identify SHARE countries with >=2 usable RQ1 waves.
sums = defaultdict(lambda: [0.0, 0, 0.0, 0])
share_waves = defaultdict(set)
with gzip.open(SRC, "rt", encoding="utf-8-sig", newline="") as f:
    for row in csv.DictReader(f):
        u = unit(row)
        w1, _, w23, _, _ = chosen_weights(row)
        if w1 is not None:
            sums[u][0] += w1; sums[u][1] += 1
        if w23 is not None:
            sums[u][2] += w23; sums[u][3] += 1
        if (row["study"] == "SHARE" and row["wave"] in MAIN_RQ1_WAVES["SHARE"]
                and core(row, 60, 89) and row.get("functional_independent_adl5") in {"0", "1"}
                and w1 is not None):
            share_waves[row["country_code"]].add(row["wave"])
share_multiwave = {c for c, waves in share_waves.items() if len(waves) >= 2}

qa = defaultdict(Counter)
rows = 0
with gzip.open(SRC, "rt", encoding="utf-8-sig", newline="") as source, gzip.open(
    OUT, "wt", encoding="utf-8-sig", newline="", compresslevel=6
) as target:
    reader = csv.DictReader(source)
    writer = csv.DictWriter(target, fieldnames=list(reader.fieldnames or []) + ADDED)
    writer.writeheader()
    for row in reader:
        rows += 1
        study, wave = row["study"], row["wave"]
        u = unit(row)
        w1, w1src, w23, w23src, w23status = chosen_weights(row)
        age_main, age_ext = core(row, 60, 89), core(row, 50, 89)
        covid = wave in COVID_WAVES.get(study, set())
        year, month = num(row.get("interview_year")), num(row.get("interview_month"))
        post2020 = bool(year is not None and (year > 2020 or (year == 2020 and (month is None or month >= 3))))
        difficulty = study != "KLOSA"
        outcome = row.get("functional_independent_adl5")
        limitation_free = outcome if difficulty and outcome in {"0", "1"} else ""
        assistance_free = outcome if study == "KLOSA" and outcome in {"0", "1"} else ""
        count = num(row.get("adl5_limit_count"))
        severity = "" if count is None else ("0" if count == 0 else "1" if count == 1 else "2" if count == 2 else "3+")
        domains = [num(row.get(x)) for x in (
            "cognition_memory_pct", "psychological_capacity_pct", "sensory_capacity_pct_complete",
            "grip_capacity_percentile_baseline", "vitality_bmi_capacity_global_pct")]
        observed = sum(v is not None for v in domains)
        complete = observed == 5 and all(0 <= v <= 100 for v in domains if v is not None)
        composite = sum(domains) / 5 if complete else None
        rq1_wave = wave in MAIN_RQ1_WAVES.get(study, set())
        rq23_wave = wave in RQ23_CANDIDATE_WAVES.get(study, set())
        share_ok = study != "SHARE" or row["country_code"] in share_multiwave
        rq1 = rq1_wave and age_main and limitation_free != "" and w1 is not None and share_ok
        rq1_ext = rq1_wave and age_ext and limitation_free != "" and w1 is not None and share_ok
        rq23_mi = rq23_wave and age_main and limitation_free != "" and w23 is not None and share_ok
        rq23_cc = rq23_mi and complete
        lasi_desc = study == "LASI" and wave == "1" and age_main and limitation_free != "" and w1 is not None
        klosa_supp = study == "KLOSA" and not covid and age_main and assistance_free != "" and w1 is not None
        mean1 = w1 / (sums[u][0] / sums[u][1]) if w1 is not None and sums[u][1] else None
        mean23 = w23 / (sums[u][2] / sums[u][3]) if w23 is not None and sums[u][3] else None
        vals = {
            "age_main_60_89": int(age_main), "age_extended_50_89": int(age_ext),
            "covid_affected_wave": int(covid), "post_march_2020_record": int(post2020),
            "adl5_limitation_free": limitation_free, "adl5_assistance_free": assistance_free,
            "adl5_limit_severity_group": severity,
            "ic_cognition_0_100": row.get("cognition_memory_pct", ""),
            "ic_psychological_0_100": row.get("psychological_capacity_pct", ""),
            "ic_sensory_0_100": row.get("sensory_capacity_pct_complete", ""),
            "ic_locomotion_0_100": row.get("grip_capacity_percentile_baseline", ""),
            "ic_vitality_0_100": row.get("vitality_bmi_capacity_global_pct", ""),
            "ic_vitality_asian_sensitivity_0_100": row.get("vitality_bmi_capacity_asian_pct", ""),
            "ic_domain_observed_n": observed, "ic_complete_5domains": int(complete),
            "ic_composite_equal_0_100": "" if composite is None else f"{composite:.6f}",
            "rq1_analysis_weight": "" if w1 is None else f"{w1:.12g}",
            "rq1_analysis_weight_mean1": "" if mean1 is None else f"{mean1:.12g}",
            "rq1_weight_source": w1src,
            "rq23_analysis_weight": "" if w23 is None else f"{w23:.12g}",
            "rq23_analysis_weight_mean1": "" if mean23 is None else f"{mean23:.12g}",
            "rq23_weight_source": w23src, "rq23_weight_status": w23status,
            "rq1_wave_eligible": int(rq1_wave), "rq23_wave_candidate": int(rq23_wave),
            "eligible_rq1_main": int(rq1), "eligible_rq1_expanded_50_89": int(rq1_ext),
            "eligible_rq2_main_mi": int(rq23_mi), "eligible_rq2_complete_case": int(rq23_cc),
            "eligible_rq3_main_mi": int(rq23_mi), "eligible_rq3_complete_case": int(rq23_cc),
            "eligible_lasi_wave1_descriptive": int(lasi_desc),
            "eligible_klosa_assistance_supplement": int(klosa_supp),
        }
        row.update({k: str(v) for k, v in vals.items()})
        writer.writerow(row)
        q = qa[(study, row["country_name"], wave)]
        q["rows"] += 1
        for flag in ("eligible_rq1_main", "eligible_rq1_expanded_50_89", "eligible_rq2_main_mi",
                     "eligible_rq2_complete_case", "eligible_rq3_main_mi", "eligible_rq3_complete_case",
                     "eligible_lasi_wave1_descriptive", "eligible_klosa_assistance_supplement"):
            q[flag] += int(vals[flag])
        for i, name in enumerate(("cognition", "psychological", "sensory", "locomotion", "vitality")):
            q[f"ic_{name}_observed"] += int(domains[i] is not None)

qfields = ["study", "country_name", "wave", "rows", "eligible_rq1_main", "eligible_rq1_expanded_50_89",
           "eligible_rq2_main_mi", "eligible_rq2_complete_case", "eligible_rq3_main_mi",
           "eligible_rq3_complete_case", "eligible_lasi_wave1_descriptive", "eligible_klosa_assistance_supplement",
           "ic_cognition_observed", "ic_psychological_observed", "ic_sensory_observed", "ic_locomotion_observed", "ic_vitality_observed"]
with QA.open("w", encoding="utf-8-sig", newline="") as f:
    w = csv.DictWriter(f, fieldnames=qfields); w.writeheader()
    for (study, country, wave), z in sorted(qa.items()):
        w.writerow({"study": study, "country_name": country, "wave": wave, **{x: z[x] for x in qfields[3:]}})

dictionary = {
    "adl5_limitation_free": "Six difficulty-based studies only: 1 when all five core ADLs have no difficulty; KLoSA is blank.",
    "adl5_assistance_free": "KLoSA only: 1 when no help is needed in all five core ADLs; never pooled with limitation-free status.",
    "ic_locomotion_0_100": "Best grip strength percentile anchored to earliest study-country-sex reference; higher is better; no within-wave standardization.",
    "ic_vitality_0_100": "BMI-category capacity proxy rescaled 0-100 using global cut points; higher is better. This is a limited vitality proxy.",
    "ic_composite_equal_0_100": "Equal mean of five 0-100 domain proxies, calculated only when all five are observed.",
    "eligible_rq1_main": "Age 60-89, sex/outcome observed, verified positive population weight, eligible pre-COVID wave, and >=2 eligible waves for SHARE country.",
    "eligible_rq2_main_mi": "RQ2 structural/sample eligibility with verified physical-subsample weight; individual IC missingness may be multiply imputed.",
    "eligible_rq2_complete_case": "RQ2 main eligibility plus all five IC domains observed; sensitivity analysis only.",
    "eligible_rq3_main_mi": "Same structural/sample definition as RQ2 for the wave by IC model.",
    "rq23_weight_status": "Whether the IC/physical-measurement analysis weight is verified, descriptive-only, pending linkage, unavailable, or threshold-incompatible.",
}
with DICT.open("w", encoding="utf-8-sig", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["variable", "definition"]); w.writeheader()
    for v in ADDED:
        w.writerow({"variable": v, "definition": dictionary.get(v, "Derived implementation field; see build script and analysis-ready report.")})

h = hashlib.sha256()
with OUT.open("rb") as f:
    for b in iter(lambda: f.read(1024 * 1024), b""): h.update(b)
summary = {"input": str(SRC), "output": str(OUT), "rows": rows, "columns_added": len(ADDED),
           "sha256": h.hexdigest(), "share_countries_with_2plus_rq1_waves": len(share_multiwave),
           "share_country_codes_with_2plus_rq1_waves": sorted(share_multiwave),
           "elsa_rq23_weight_mapping": str(ELSA_WEIGHT_FILE),
           "important_limitation": "MHAS has no verified physical-subsample weight and is excluded from five-domain RQ2/RQ3 main analyses."}
SUMMARY.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
print(json.dumps(summary, ensure_ascii=False, indent=2))
