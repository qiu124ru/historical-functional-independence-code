#!/usr/bin/env python3
"""Build an all-wave, research-focused harmonized dataset from seven CSV files.

Every source row is retained. The script creates comparable core ADL outcomes,
retains raw intrinsic-capacity inputs, and adds transparent provisional domain
scales. A final overall IC score is intentionally deferred until measurement
invariance and wave coverage have been assessed.
"""

from __future__ import annotations

import csv
import gzip
import json
import math
from collections import Counter, defaultdict
import os
from pathlib import Path
from statistics import NormalDist


SOURCE_DIR = Path(os.environ.get("HARMONIZED_CSV_DIR", "data/harmonized_csv"))
OUTPUT_DIR = Path("outputs")
OUTPUT_DATA = OUTPUT_DIR / "analysis_dataset_all_waves_v1.csv.gz"
OUTPUT_DICT = OUTPUT_DIR / "analysis_dataset_all_waves_v1_dictionary.csv"
OUTPUT_MAP = OUTPUT_DIR / "analysis_dataset_all_waves_v1_source_mapping.csv"
OUTPUT_QA = OUTPUT_DIR / "analysis_dataset_all_waves_v1_wave_qa.csv"
OUTPUT_BUILD = OUTPUT_DIR / "analysis_dataset_all_waves_v1_build_summary.json"

MISSING = {"", "na", "n/a", "nan", "null", ".", ".a", ".b", ".c", ".d"}
NORMAL = NormalDist()
STUDIES = ["charls", "elsa", "hrs", "klosa", "lasi", "mhas", "share"]

SHARE_COUNTRIES = {
    "11": ("Austria", "AUT"),
    "12": ("Germany", "DEU"),
    "13": ("Sweden", "SWE"),
    "14": ("Netherlands", "NLD"),
    "15": ("Spain", "ESP"),
    "16": ("Italy", "ITA"),
    "17": ("France", "FRA"),
    "18": ("Denmark", "DNK"),
    "19": ("Greece", "GRC"),
    "20": ("Switzerland", "CHE"),
    "23": ("Belgium", "BEL"),
    "25": ("Israel", "ISR"),
    "28": ("Czechia", "CZE"),
    "29": ("Poland", "POL"),
    "30": ("Ireland", "IRL"),
    "31": ("Luxembourg", "LUX"),
    "32": ("Hungary", "HUN"),
    "33": ("Portugal", "PRT"),
    "34": ("Slovenia", "SVN"),
    "35": ("Estonia", "EST"),
    "47": ("Croatia", "HRV"),
    "48": ("Lithuania", "LTU"),
    "51": ("Bulgaria", "BGR"),
    "53": ("Cyprus", "CYP"),
    "55": ("Finland", "FIN"),
    "57": ("Latvia", "LVA"),
    "59": ("Malta", "MLT"),
    "61": ("Romania", "ROU"),
    "63": ("Slovakia", "SVK"),
}

SINGLE_COUNTRY = {
    "charls": ("China", "CHN"),
    "elsa": ("England", "GBR"),
    "hrs": ("United States", "USA"),
    "klosa": ("South Korea", "KOR"),
    "lasi": ("India", "IND"),
    "mhas": ("Mexico", "MEX"),
}

PERSON_ID = {
    "charls": "ID",
    "elsa": "idauniqc",
    "hrs": "hhidpn",
    "klosa": "pid",
    "lasi": "prim_key",
    "mhas": "rahhidnp",
    "share": "mergeid",
}

# Each target keeps the unmodified source value. First available candidate wins.
RAW_CANDIDATES = {
    # survey design and demographics
    "household_id_source": ["householdID", "hhidc", "hhhhid", "hhhid", "hhid"],
    "wave_source": ["wave"],
    "country_source": ["country"],
    "interview_year_source": ["iwy", "iwindy", "iwendy", "r1iwy"],
    "interview_month_source": ["iwm", "iwindm", "iwendm", "r1iwm"],
    "birth_year_source": ["rabyear"],
    "birth_month_source": ["rabmonth"],
    "death_year_source": ["radyear"],
    "age_source_reported": ["age", "agey", "ragey_e", "r1agey"],
    "sex_source": ["ragender"],
    "education_level_source": ["raeducl", "raeduc_c", "raeduc_e", "raeduc_k", "raeduc_l"],
    "education_years_source": ["raedyrs", "raedyrs_e"],
    "marital_status_source": ["mstath", "marry", "r1mstath"],
    "rural_urban_source": ["rural2", "hrural", "rural", "hh1rural"],
    "region_source": ["region", "region_k"],
    "interview_status_source": ["iwstat"],
    "proxy_interview_source": ["proxy"],
    "institution_residence_source": ["nhmliv"],
    "person_weight_source": ["wtresp", "wtcrnh"],
    "household_weight_source": ["wthh"],
    # outcome: five items available in every study after KLoSA overrides
    "adl_dressing_source": ["dressa", "r1dressa"],
    "adl_bathing_source": ["batha", "r1batha"],
    "adl_eating_source": ["eata", "r1eata"],
    "adl_bed_transfer_source": ["beda", "r1beda"],
    "adl_toileting_source": ["toilta", "r1toilta"],
    "adl_indoor_walking_source": ["walkra", "r1walkra"],
    "adl_continence_source": ["urina", "urinb"],
    "adl_source_total_source": ["adlab_c", "adltot6", "adl6a", "r1adltot6"],
    "dependency_source": ["dependency"],
    # IADLs retained for alternative functional definitions
    "iadl_phone_source": ["phonea", "phoneb", "r1phonea"],
    "iadl_medications_source": ["medsa", "medsb", "r1medsa"],
    "iadl_money_source": ["moneya", "moneyb", "r1moneya"],
    "iadl_shopping_source": ["shopa", "shopb", "r1shopa"],
    "iadl_meals_source": ["mealsa", "mealsb", "r1mealsa"],
    "iadl_housework_source": ["housewka", "housewkb", "r1housewka"],
    "iadl_map_or_navigation_source": ["mapa", "gooutb", "r1geta"],
    "iadl_transport_source": ["transb", "leavhsa"],
    "iadl_source_total_source": ["iadl", "iadltot2_e", "iadl5a", "iadlfour", "r1iadltot_l"],
    # intrinsic capacity: cognition
    "cog_immediate_source": ["imrc", "imrc3", "imrc8", "r1imrc"],
    "cog_delayed_source": ["dlrc", "dlrc3", "dlrc8", "r1dlrc"],
    "cog_memory_total_source": ["tr20", "tr16", "tr6", "r1tr20"],
    "cog_orientation_source": ["orient", "dat", "r1orient", "orient_m"],
    "cog_serial7_source": ["ser7", "r1ser7"],
    "cog_verbal_fluency_source": ["verbf", "r1verbf"],
    "cog_total_source": ["total_cognition", "cog_total", "r1cog_total"],
    # intrinsic capacity: psychological
    "psych_symptom_score_source": ["cesd10", "cesd", "cesd10b", "cesd10a", "r1cesd10", "cesd_m", "eurod"],
    "psych_depression_binary_source": ["depressive", "r1cesd10dep"],
    # intrinsic capacity: sensory
    "vision_general_source": ["sight", "sighta"],
    "vision_distance_source": ["eyesight_distance", "dsight", "dsighta", "r1dsighta"],
    "vision_near_source": ["eyesight_close", "nsight", "nsighta", "r1nsighta"],
    "hearing_source": ["hear", "hearing", "hearinga"],
    "hearing_condition_source": ["r1hearcnde"],
    "glasses_source": ["glass", "glasses", "r1glasses"],
    "hearing_aid_source": ["hear_aid", "hearaid", "r1hearaid"],
    # intrinsic capacity: locomotor
    "grip_left_source": ["lgrip", "grpl", "r1lgrip"],
    "grip_right_source": ["rgrip", "grpr", "r1rgrip"],
    "grip_dominant_source": ["gripsum"],
    "grip_complete_source": ["gripcomp"],
    "walk_speed_source": ["wspeed", "r1wspeed"],
    "walk_complete_source": ["walkcomp", "r1walkcomp"],
    "chair_rise_seconds_source": ["chr5sec"],
    "chair_rise_difficulty_source": ["chaira", "r1chaira"],
    "walk100_difficulty_source": ["walk100a", "r1walk100a"],
    "climb_difficulty_source": ["climsa", "clim1a", "r1clim1a"],
    "lift_difficulty_source": ["lifta", "r1lifta"],
    "stoop_difficulty_source": ["stoopa", "r1stoopa"],
    "arms_difficulty_source": ["armsa", "r1armsa"],
    # intrinsic capacity: vitality
    "bmi_source": ["bmi", "mbmi", "pmbmi", "r1mbmi"],
    "weight_kg_source": ["weight", "mweight", "pmwght", "r1mweight"],
    "height_m_source": ["height", "mheight", "r1mheight"],
    "waist_cm_source": ["mwaist", "r1mwaist"],
    "fatigue_source": ["fatigue", "r1fatigue"],
    "peak_flow_source": ["puff"],
    # health status / potential confounders and descriptors
    "self_rated_health_source": ["srh", "shlt", "r1shlt"],
    "hypertension_source": ["hibpe", "r1hibpe"],
    "diabetes_source": ["diabe", "r1diabe"],
    "cancer_source": ["cancre", "r1cancre"],
    "lung_disease_source": ["lunge", "r1lunge"],
    "heart_disease_source": ["hearte", "r1hearte"],
    "stroke_source": ["stroke", "r1stroke"],
    "arthritis_source": ["arthre", "r1arthre"],
    "psychiatric_condition_source": ["psyche", "r1psyche"],
    "chronic_count_source": ["chronic_num"],
    # health behavior and health care
    "smoking_ever_source": ["smokev", "r1smokev"],
    "smoking_current_source": ["smoken", "r1smoken"],
    "drinking_current_source": ["drinkl", "drink", "drink3m", "r1drink3m"],
    "physical_activity_source": ["phy_acta", "vigact", "vgactx", "r1vgactx"],
    "doctor_use_source": ["doctor", "doctor1y", "r1doctor1y"],
    "hospital_use_source": ["hospital", "hosp1y", "r1hosp1y"],
    "public_insurance_source": ["higov", "higovt_k", "r1higov", "ins"],
    "private_insurance_source": ["hipriv", "r1covr"],
    # socioeconomic and social/environmental context
    "household_size_source": ["family_size", "hhres", "hres", "hh1hhres"],
    "coresident_child_source": ["hcoresd", "coresd", "r1coresd"],
    "social_participation_source": ["socwk", "socyr", "r1socwk", "r1socyr"],
    "work_source": ["work", "r1work"],
    "retirement_source": ["retire", "retemp", "sayret", "r1sayret_l"],
    "household_income_source": ["income_total", "itothhinc", "hhitothhinc", "itot", "hh1itot"],
    "wealth_source": ["hatotfa", "hatotb", "atotb", "hhatotb", "hh1atotb"],
    "consumption_per_capita_source": ["hhcperc", "cperc", "hh1cperc"],
    "clean_cooking_source": ["clean_cook", "hh1clncook"],
    "clean_heating_source": ["clean_heat"],
    "improved_water_source": ["water", "hh1waterhm"],
    "electricity_source": ["electricity", "hh1electr"],
    "sanitation_source": ["toilet", "hh1sanitat"],
    # additional composition, life-course, support, and contextual variables
    "race_ethnicity_caste_source": ["nation", "raracem", "r1caste"],
    "citizenship_source": ["racitizen"],
    "native_born_source": ["rabcountry"],
    "childhood_health_source": ["rahltcom", "rachshlta"],
    "childhood_financial_status_source": ["rafinacom", "rafinanch"],
    "maternal_education_source": ["ramomeducl", "rameduc_l"],
    "paternal_education_source": ["radadeducl", "rafeduc_l"],
    "children_count_source": ["hchild", "child", "r1child"],
    "living_arrangement_source": ["r1lvwith"],
    "social_isolation_source": ["sisa", "sisb"],
    "physical_activity_moderate_source": ["mdactx_c", "mdactx", "r1mdactx"],
    "physical_activity_light_source": ["ltactx_c", "r1yogax"],
    "sleep_duration_source": ["sleep_night"],
    "fall_source": ["fall_down", "fall", "r1fall"],
    "pain_source": ["painfr", "r1painfr"],
    "urinary_incontinence_source": ["urinai", "urinae", "r1urinae"],
    "life_satisfaction_source": ["satlife", "satlife_m", "r1satlife"],
    "long_term_care_insurance_source": ["hiltc_k", "ea001s10"],
    "pension_source": ["pension", "pubpen", "r1pubpen"],
}

OVERRIDES = {
    "charls": {
        "marital_status_source": ["marry"],
        "rural_urban_source": ["rural2", "hrural"],
    },
    "hrs": {
        "age_source_reported": ["ragey_e"],
        "interview_year_source": ["iwendy"],
        "interview_month_source": ["iwendm"],
    },
    "klosa": {
        "adl_dressing_source": ["dressb"],
        "adl_bathing_source": ["bathb"],
        "adl_eating_source": ["eatb"],
        "adl_bed_transfer_source": ["bedb_k"],
        "adl_toileting_source": ["toiltb"],
        "adl_indoor_walking_source": [],
        "adl_source_total_source": [],
        "psych_symptom_score_source": ["cesd10b", "cesd10a"],
        "vision_general_source": ["sighta"],
        "hearing_source": ["hearinga"],
    },
    "lasi": {
        "household_id_source": ["hhid"],
        "wave_source": [],
        "interview_year_source": ["r1iwy"],
        "interview_month_source": ["r1iwm"],
        "age_source_reported": ["r1agey"],
        "education_level_source": ["raeducl", "raeduc_l"],
        "marital_status_source": ["r1mstath"],
        "rural_urban_source": ["hh1rural"],
        "psych_symptom_score_source": ["r1cesd10"],
        "bmi_source": ["r1mbmi"],
    },
    "mhas": {"psych_symptom_score_source": ["cesd_m"]},
    "share": {"psych_symptom_score_source": ["eurod"]},
}

PSYCH_MAX = {"charls": 30, "elsa": 8, "hrs": 8, "klosa": 30, "lasi": 30, "mhas": 9, "share": 12}
PSYCH_SCALE = {
    "charls": "CESD-10_0-30",
    "elsa": "CESD-8_0-8",
    "hrs": "CESD-8_0-8",
    "klosa": "CESD-10_0-30_coalesced_b_then_a",
    "lasi": "CESD-10_0-30",
    "mhas": "CESD-9_0-9",
    "share": "EURO-D_0-12",
}
MEMORY_MAX = {"charls": 20, "elsa": 20, "hrs": 20, "klosa": 6, "lasi": 20, "mhas": 16, "share": 20}

# Direction was checked against age and assistive/limitation indicators.
VISION_HIGHER_BETTER = {"charls": True, "elsa": True, "hrs": True, "klosa": False, "lasi": True, "mhas": True, "share": True}
HEARING_HIGHER_BETTER = {"charls": True, "elsa": True, "hrs": True, "klosa": True, "lasi": False, "mhas": False, "share": True}

ADL5_TARGETS = [
    "adl_dressing_source",
    "adl_bathing_source",
    "adl_eating_source",
    "adl_bed_transfer_source",
    "adl_toileting_source",
]
IADL5_TARGETS = [
    "iadl_phone_source",
    "iadl_medications_source",
    "iadl_money_source",
    "iadl_shopping_source",
    "iadl_meals_source",
]
CORE8_TARGETS = [
    "hypertension_source",
    "diabetes_source",
    "cancer_source",
    "lung_disease_source",
    "heart_disease_source",
    "stroke_source",
    "arthritis_source",
    "psychiatric_condition_source",
]


def base_header(value: str) -> str:
    return value.strip().lstrip("\ufeff").split(" (", 1)[0]


def clean(value: object) -> str:
    result = "" if value is None else str(value).strip()
    return "" if result.lower() in MISSING else result


def number(value: object) -> float | None:
    value = clean(value)
    if not value:
        return None
    try:
        result = float(value)
    except ValueError:
        return None
    return result if math.isfinite(result) else None


def numeric_text(value: float | None, digits: int = 6) -> str:
    if value is None:
        return ""
    return f"{value:.{digits}f}".rstrip("0").rstrip(".")


def binary(value: object) -> int | None:
    result = number(value)
    return int(result) if result in (0, 1) else None


def valid_range(value: object, low: float, high: float) -> float | None:
    result = number(value)
    return result if result is not None and low <= result <= high else None


def choose_mapping(study: str, available: set[str]) -> dict[str, str | None]:
    result: dict[str, str | None] = {}
    for target, candidates in RAW_CANDIDATES.items():
        candidates = OVERRIDES.get(study, {}).get(target, candidates)
        result[target] = next((name for name in candidates if name in available), None)
    return result


def value(row: dict[str, str], mapping: dict[str, str | None], target: str) -> str:
    source = mapping.get(target)
    return clean(row.get(source, "")) if source else ""


def country(
    study: str,
    row: dict[str, str],
    mapping: dict[str, str | None],
) -> tuple[str, str, str]:
    if study != "share":
        name, iso = SINGLE_COUNTRY[study]
        return study.upper(), name, iso
    code = value(row, mapping, "country_source")
    name, iso = SHARE_COUNTRIES.get(code, (f"Unmapped SHARE code {code}", ""))
    return code, name, iso


def age_values(
    row: dict[str, str],
    mapping: dict[str, str | None],
) -> tuple[str, str, str]:
    reported = valid_range(value(row, mapping, "age_source_reported"), 0, 125)
    year = valid_range(value(row, mapping, "interview_year_source"), 1900, 2100)
    birth_year = valid_range(value(row, mapping, "birth_year_source"), 1800, 2100)
    interview_month = valid_range(
        value(row, mapping, "interview_month_source"), 1, 12
    )
    birth_month = valid_range(value(row, mapping, "birth_month_source"), 1, 12)
    derived = None
    if year is not None and birth_year is not None:
        derived = year - birth_year
        if (
            interview_month is not None
            and birth_month is not None
            and interview_month < birth_month
        ):
            derived -= 1
        if not 0 <= derived <= 125:
            derived = None
    final = reported if reported is not None else derived
    if reported is not None:
        method = "reported"
    elif derived is not None and interview_month is not None and birth_month is not None:
        method = "derived_year_month"
    elif derived is not None:
        method = "derived_year"
    else:
        method = "missing"
    return numeric_text(final, 3), numeric_text(reported, 3), method


def sex_values(source_value: str) -> tuple[str, str]:
    code = binary(source_value)
    if code is None:
        return "", ""
    # These cleaned files consistently code 0=female, 1=male.
    return str(code), "male" if code == 1 else "female"


def capacity_from_1_to_5(raw: object, higher_better: bool) -> float | None:
    score = valid_range(raw, 1, 5)
    if score is None:
        return None
    if higher_better:
        return (score - 1) / 4 * 100
    return (5 - score) / 4 * 100


def bmi_scores(raw: object) -> tuple[float | None, float | None, float | None]:
    bmi = valid_range(raw, 10, 80)
    if bmi is None:
        return None, None, None
    if 18.5 <= bmi < 25:
        global_score = 3
    elif 25 <= bmi < 35:
        global_score = 2
    elif bmi < 18.5:
        global_score = 1
    else:
        global_score = 0
    if 18.5 <= bmi < 23:
        asian_score = 3
    elif 23 <= bmi < 30:
        asian_score = 2
    elif bmi < 18.5:
        asian_score = 1
    else:
        asian_score = 0
    return bmi, global_score, asian_score


def grip_best(
    row: dict[str, str],
    mapping: dict[str, str | None],
) -> float | None:
    candidates = [
        valid_range(value(row, mapping, "grip_left_source"), 0.1, 100),
        valid_range(value(row, mapping, "grip_right_source"), 0.1, 100),
        valid_range(value(row, mapping, "grip_dominant_source"), 0.1, 100),
    ]
    observed = [item for item in candidates if item is not None]
    return max(observed) if observed else None


def group_count(items: list[int | None]) -> tuple[str, str, str]:
    observed = [item for item in items if item is not None]
    n = len(observed)
    if n != len(items):
        return "", "", str(n)
    count = sum(observed)
    return str(count), str(int(count == 0)), str(n)


def build_mappings() -> tuple[
    dict[str, dict[str, str | None]],
    dict[str, list[str]],
]:
    mappings: dict[str, dict[str, str | None]] = {}
    headers: dict[str, list[str]] = {}
    for study in STUDIES:
        path = SOURCE_DIR / f"{study}.csv"
        with path.open("r", encoding="utf-8-sig", newline="") as handle:
            raw_headers = next(csv.reader(handle))
        names = [base_header(item) for item in raw_headers]
        if len(names) != len(set(names)):
            raise ValueError(f"Duplicate source names in {path}")
        headers[study] = names
        mappings[study] = choose_mapping(study, set(names))
    return mappings, headers


def baseline_grip_stats(
    mappings: dict[str, dict[str, str | None]],
    headers: dict[str, list[str]],
) -> tuple[
    dict[tuple[str, str, str], tuple[float, float]],
    dict[str, object],
]:
    """Estimate study-country-sex references from the earliest usable wave."""
    aggregates: dict[tuple[str, str, str, int], list[float]] = defaultdict(
        lambda: [0.0, 0.0, 0.0]
    )
    for study in STUDIES:
        path = SOURCE_DIR / f"{study}.csv"
        mapping = mappings[study]
        with path.open("r", encoding="utf-8-sig", newline="") as handle:
            reader = csv.reader(handle)
            next(reader)
            for raw_row in reader:
                row = dict(zip(headers[study], raw_row))
                best = grip_best(row, mapping)
                sex = value(row, mapping, "sex_source")
                wave_raw = (
                    value(row, mapping, "wave_source")
                    if study != "lasi"
                    else "1"
                )
                wave_num = number(wave_raw)
                _, country_name, _ = country(study, row, mapping)
                if (
                    best is None
                    or sex not in {"0", "1"}
                    or wave_num is None
                ):
                    continue
                key = (study, country_name, sex, int(wave_num))
                accumulator = aggregates[key]
                accumulator[0] += 1
                accumulator[1] += best
                accumulator[2] += best * best

    stats: dict[tuple[str, str, str], tuple[float, float]] = {}
    detail: dict[str, object] = {}
    strata = sorted({key[:3] for key in aggregates})
    for stratum in strata:
        candidates = sorted(
            (key[3], aggregates[key])
            for key in aggregates
            if key[:3] == stratum and aggregates[key][0] >= 30
        )
        if not candidates:
            continue
        wave, (n, total, total_sq) = candidates[0]
        mean = total / n
        variance = (
            max((total_sq - total * total / n) / (n - 1), 0)
            if n > 1
            else 0
        )
        sd = math.sqrt(variance)
        if sd <= 0:
            continue
        stats[stratum] = (mean, sd)
        detail["|".join(stratum)] = {
            "reference_wave": wave,
            "n": int(n),
            "mean": mean,
            "sd": sd,
        }
    return stats, detail


DERIVED_FIELDS = [
    "source_row_number",
    "record_id",
    "person_wave_key",
    "study",
    "country_code",
    "country_name",
    "country_iso3",
    "person_id_source",
    "person_id",
    "wave",
    "interview_year",
    "interview_month",
    "age",
    "age_source_reported",
    "age_harmonization_method",
    "sex_male",
    "sex_label",
    "adl_measurement_threshold",
    "adl5_dressing_limitation",
    "adl5_bathing_limitation",
    "adl5_eating_limitation",
    "adl5_bed_transfer_limitation",
    "adl5_toileting_limitation",
    "adl5_limit_count",
    "functional_independent_adl5",
    "adl5_nonmissing_n",
    "adl_source_item_count",
    "adl_source_item_n",
    "functional_independent_source_adl",
    "adl_source_item_definition",
    "iadl5_limit_count",
    "functional_independent_iadl5",
    "iadl5_nonmissing_n",
    "functional_independent_adl_iadl10",
    "cognition_memory_pct",
    "psychological_capacity_pct",
    "psychological_scale",
    "vision_capacity_pct",
    "hearing_capacity_pct",
    "sensory_capacity_pct_complete",
    "sensory_capacity_pct_any",
    "sensory_component_n",
    "grip_best_kg",
    "grip_z_baseline_study_country_sex",
    "grip_capacity_percentile_baseline",
    "grip_reference_available",
    "bmi_validated",
    "vitality_bmi_score_global_0_3",
    "vitality_bmi_capacity_global_pct",
    "vitality_bmi_score_asian_0_3",
    "vitality_bmi_capacity_asian_pct",
    "multimorbidity_count_core8",
    "multimorbidity_core8_nonmissing_n",
    "ic_proxy_domain_available_n",
    "ic_proxy_complete_5domains",
    "analysis_rq1_eligible_v1",
    "analysis_rq2_rq3_complete_proxy_eligible_v1",
]


def transform_row(
    study: str,
    row_number: int,
    row: dict[str, str],
    mapping: dict[str, str | None],
    grip_stats: dict[tuple[str, str, str], tuple[float, float]],
) -> dict[str, str]:
    raw = {
        target: value(row, mapping, target)
        for target in RAW_CANDIDATES
    }
    if study == "klosa":
        # KLoSA stores the harmonized 0-30 CES-D score in complementary
        # version-specific columns; retain coverage by coalescing b then a.
        raw["psych_symptom_score_source"] = (
            clean(row.get("cesd10b", ""))
            or clean(row.get("cesd10a", ""))
        )
    source_id = clean(row.get(PERSON_ID[study], ""))
    wave = raw["wave_source"] if study != "lasi" else "1"
    code, country_name, iso = country(study, row, mapping)
    age, age_reported, age_method = age_values(row, mapping)
    sex_male, sex_label = sex_values(raw["sex_source"])

    result = dict(raw)
    result.update(
        {
            "source_row_number": str(row_number),
            "study": study.upper(),
            "country_code": code,
            "country_name": country_name,
            "country_iso3": iso,
            "person_id_source": source_id,
            "person_id": f"{study.upper()}:{source_id}" if source_id else "",
            "wave": wave,
            "interview_year": raw["interview_year_source"],
            "interview_month": raw["interview_month_source"],
            "age": age,
            "age_source_reported": age_reported,
            "age_harmonization_method": age_method,
            "sex_male": sex_male,
            "sex_label": sex_label,
            "record_id": (
                f"{study.upper()}:{source_id}:W{wave}:R{row_number}"
            ),
            "person_wave_key": f"{study.upper()}:{source_id}:W{wave}",
            "adl_measurement_threshold": (
                "needs_help" if study == "klosa" else "difficulty"
            ),
        }
    )

    adl_items = [binary(raw[target]) for target in ADL5_TARGETS]
    adl_output_names = [
        "adl5_dressing_limitation",
        "adl5_bathing_limitation",
        "adl5_eating_limitation",
        "adl5_bed_transfer_limitation",
        "adl5_toileting_limitation",
    ]
    result.update(
        dict(
            zip(
                adl_output_names,
                ["" if item is None else str(item) for item in adl_items],
            )
        )
    )
    adl_count, adl_independent, adl_n = group_count(adl_items)
    result["adl5_limit_count"] = adl_count
    result["functional_independent_adl5"] = adl_independent
    result["adl5_nonmissing_n"] = adl_n

    if study == "klosa":
        source_names = [
            "dressb",
            "bathb",
            "eatb",
            "toiltb",
            "bedb_k",
            "brushb",
            "urinb",
        ]
        source_items = [binary(row.get(name, "")) for name in source_names]
        definition = (
            "7 help items: dressing,bathing,eating,toileting,"
            "bed transfer,brushing,continence"
        )
    else:
        total = valid_range(raw["adl_source_total_source"], 0, 6)
        if total is not None:
            source_items = (
                [1] * int(total) + [0] * (6 - int(total))
            )
        else:
            sixth = binary(
                raw["adl_continence_source"]
                if study == "charls"
                else raw["adl_indoor_walking_source"]
            )
            source_items = adl_items + [sixth]
        definition = (
            "6 difficulty items: core ADL5 + continence"
            if study == "charls"
            else "6 difficulty items: core ADL5 + indoor walking"
        )
    source_count, source_independent, source_n = group_count(source_items)
    result["adl_source_item_count"] = source_count
    result["functional_independent_source_adl"] = source_independent
    result["adl_source_item_n"] = source_n
    result["adl_source_item_definition"] = definition

    iadl_items = [binary(raw[target]) for target in IADL5_TARGETS]
    iadl_count, iadl_independent, iadl_n = group_count(iadl_items)
    result["iadl5_limit_count"] = iadl_count
    result["functional_independent_iadl5"] = iadl_independent
    result["iadl5_nonmissing_n"] = iadl_n
    if adl_independent and iadl_independent:
        result["functional_independent_adl_iadl10"] = str(
            int(adl_independent == "1" and iadl_independent == "1")
        )
    else:
        result["functional_independent_adl_iadl10"] = ""

    memory = valid_range(
        raw["cog_memory_total_source"], 0, MEMORY_MAX[study]
    )
    cognition_pct = (
        memory / MEMORY_MAX[study] * 100
        if memory is not None
        else None
    )
    psych = valid_range(
        raw["psych_symptom_score_source"], 0, PSYCH_MAX[study]
    )
    psych_pct = (
        (PSYCH_MAX[study] - psych) / PSYCH_MAX[study] * 100
        if psych is not None
        else None
    )
    result["cognition_memory_pct"] = numeric_text(cognition_pct)
    result["psychological_capacity_pct"] = numeric_text(psych_pct)
    result["psychological_scale"] = PSYCH_SCALE[study]

    vision_raw = (
        raw["vision_general_source"]
        or raw["vision_distance_source"]
    )
    vision_pct = capacity_from_1_to_5(
        vision_raw, VISION_HIGHER_BETTER[study]
    )
    if study == "lasi":
        hearing_condition = binary(raw["hearing_condition_source"])
        hearing_pct = (
            None
            if hearing_condition is None
            else (1 - hearing_condition) * 100
        )
    else:
        hearing_pct = capacity_from_1_to_5(
            raw["hearing_source"], HEARING_HIGHER_BETTER[study]
        )
    sensory_present = [
        item
        for item in (vision_pct, hearing_pct)
        if item is not None
    ]
    sensory_any = (
        sum(sensory_present) / len(sensory_present)
        if sensory_present
        else None
    )
    sensory_complete = (
        sum(sensory_present) / 2
        if len(sensory_present) == 2
        else None
    )
    result["vision_capacity_pct"] = numeric_text(vision_pct)
    result["hearing_capacity_pct"] = numeric_text(hearing_pct)
    result["sensory_capacity_pct_any"] = numeric_text(sensory_any)
    result["sensory_capacity_pct_complete"] = numeric_text(
        sensory_complete
    )
    result["sensory_component_n"] = str(len(sensory_present))

    grip = grip_best(row, mapping)
    grip_key = (study, country_name, sex_male)
    grip_ref = grip_stats.get(grip_key)
    grip_z = (
        (grip - grip_ref[0]) / grip_ref[1]
        if grip is not None and grip_ref
        else None
    )
    grip_pct = NORMAL.cdf(grip_z) * 100 if grip_z is not None else None
    result["grip_best_kg"] = numeric_text(grip)
    result["grip_z_baseline_study_country_sex"] = numeric_text(grip_z)
    result["grip_capacity_percentile_baseline"] = numeric_text(grip_pct)
    result["grip_reference_available"] = str(int(grip_ref is not None))

    bmi, bmi_global, bmi_asian = bmi_scores(raw["bmi_source"])
    result["bmi_validated"] = numeric_text(bmi)
    result["vitality_bmi_score_global_0_3"] = numeric_text(
        bmi_global, 0
    )
    result["vitality_bmi_capacity_global_pct"] = numeric_text(
        bmi_global / 3 * 100 if bmi_global is not None else None
    )
    result["vitality_bmi_score_asian_0_3"] = numeric_text(
        bmi_asian, 0
    )
    result["vitality_bmi_capacity_asian_pct"] = numeric_text(
        bmi_asian / 3 * 100 if bmi_asian is not None else None
    )

    chronic_items = [binary(raw[target]) for target in CORE8_TARGETS]
    chronic_present = [
        item for item in chronic_items if item is not None
    ]
    result["multimorbidity_core8_nonmissing_n"] = str(
        len(chronic_present)
    )
    result["multimorbidity_count_core8"] = (
        str(sum(chronic_present))
        if len(chronic_present) == len(CORE8_TARGETS)
        else ""
    )

    domains = [
        cognition_pct,
        psych_pct,
        sensory_complete,
        grip_z,
        bmi_global,
    ]
    result["ic_proxy_domain_available_n"] = str(
        sum(item is not None for item in domains)
    )
    result["ic_proxy_complete_5domains"] = str(
        int(all(item is not None for item in domains))
    )
    rq1 = bool(age and wave and adl_independent)
    result["analysis_rq1_eligible_v1"] = str(int(rq1))
    result["analysis_rq2_rq3_complete_proxy_eligible_v1"] = str(
        int(rq1 and all(item is not None for item in domains))
    )
    return result


def variable_dictionary(
    mappings: dict[str, dict[str, str | None]],
) -> list[dict[str, str]]:
    source_map = {
        target: "; ".join(
            f"{study.upper()}={mapping.get(target) or 'unavailable'}"
            for study, mapping in mappings.items()
        )
        for target in RAW_CANDIDATES
    }
    rows: list[dict[str, str]] = []
    roles = {
        "adl": "outcome/input",
        "iadl": "secondary outcome/context",
        "cog": "intrinsic capacity",
        "psych": "intrinsic capacity",
        "vision": "intrinsic capacity",
        "hearing": "intrinsic capacity",
        "grip": "intrinsic capacity",
        "walk": "intrinsic capacity/outcome input",
        "chair": "intrinsic capacity",
        "bmi": "intrinsic capacity",
        "vitality": "intrinsic capacity",
    }
    for target in RAW_CANDIDATES:
        role = next(
            (
                label
                for prefix, label in roles.items()
                if target.startswith(prefix)
            ),
            "covariate/design/context",
        )
        rows.append(
            {
                "variable": target,
                "storage": (
                    "source value as text; standard missing tokens become blank"
                ),
                "role": role,
                "definition": (
                    "Retained source variable for the named construct."
                ),
                "harmonization": (
                    "First listed available source variable is copied "
                    "without changing its numeric code."
                ),
                "source_mapping": source_map[target],
                "caveat": (
                    "Interpret using the source mapping and codebook; "
                    "monetary values are not currency/PPP harmonized."
                ),
            }
        )

    definitions = {
        "functional_independent_adl5": (
            "primary outcome",
            (
                "1 when all five common ADLs have no limitation/help; "
                "0 when at least one is limited; missing unless complete."
            ),
            (
                "Common items: dressing, bathing, eating, bed transfer, "
                "toileting. KLoSA uses need-for-help rather than difficulty."
            ),
            (
                "Recommended cross-study outcome; threshold heterogeneity "
                "remains for KLoSA."
            ),
        ),
        "adl5_limit_count": (
            "secondary outcome",
            (
                "Count of limitations/help across the common five ADLs, "
                "range 0-5."
            ),
            "Computed only when all five items are nonmissing.",
            "Severity count for secondary analysis.",
        ),
        "functional_independent_source_adl": (
            "sensitivity outcome",
            "Independence using each study's broader source ADL item set.",
            (
                "CHARLS uses continence as item 6; most studies use indoor "
                "walking; KLoSA uses 7 help items."
            ),
            "Not directly comparable without item-set adjustment.",
        ),
        "cognition_memory_pct": (
            "intrinsic capacity proxy",
            (
                "Immediate plus delayed word recall rescaled to 0-100 using "
                "the study-specific theoretical maximum."
            ),
            "No wave-specific centering; preserves secular change.",
            "Test lengths differ: 6, 16, or 20 points.",
        ),
        "psychological_capacity_pct": (
            "intrinsic capacity proxy",
            (
                "Depressive-symptom score reversed and rescaled to 0-100; "
                "higher is better capacity."
            ),
            "Uses CES-D variants or EURO-D with study-specific maxima.",
            "Different instruments require invariance/sensitivity checks.",
        ),
        "sensory_capacity_pct_complete": (
            "intrinsic capacity proxy",
            (
                "Mean of vision and hearing capacities on 0-100 scales, "
                "requiring both."
            ),
            (
                "Study-specific direction recoded; values outside 1-5 "
                "excluded. LASI hearing is binary diagnosed condition."
            ),
            "LASI hearing is less granular; self-report scales may differ.",
        ),
        "grip_z_baseline_study_country_sex": (
            "intrinsic capacity proxy",
            (
                "Best handgrip standardized to the earliest wave with at "
                "least 30 valid observations within study-country-sex."
            ),
            "Anchored to baseline, never standardized within each wave.",
            (
                "Reference waves may differ by stratum; body-size "
                "adjustment is deferred."
            ),
        ),
        "vitality_bmi_score_global_0_3": (
            "intrinsic capacity proxy",
            (
                "BMI score: 18.5-24.9=3, 25.0-34.9=2, <18.5=1, "
                ">=35=0."
            ),
            "BMI outside 10-80 is treated as invalid.",
            "BMI is a limited proxy for vitality.",
        ),
        "vitality_bmi_score_asian_0_3": (
            "intrinsic capacity sensitivity proxy",
            (
                "Asian-cut-point score: 18.5-22.9=3, 23.0-29.9=2, "
                "<18.5=1, >=30=0."
            ),
            (
                "Provided as a sensitivity definition; no automatic "
                "country filtering."
            ),
            "Use only with a prespecified population rule.",
        ),
        "ic_proxy_complete_5domains": (
            "eligibility flag",
            (
                "1 when provisional cognition, psychological, sensory, "
                "grip, and BMI proxies are all present."
            ),
            "Does not itself define a composite IC score.",
            (
                "Final IC scoring requires measurement-invariance and "
                "wave-coverage decisions."
            ),
        ),
        "analysis_rq1_eligible_v1": (
            "eligibility flag",
            (
                "1 when age, wave, and the complete common ADL5 outcome "
                "are available."
            ),
            "Rows are flagged, never dropped.",
            "Final age range and interview-status rules are deferred.",
        ),
        "analysis_rq2_rq3_complete_proxy_eligible_v1": (
            "eligibility flag",
            (
                "RQ1 eligibility plus all five provisional IC proxy "
                "domains."
            ),
            "Rows are flagged, never dropped.",
            "Complete-case restriction is not recommended as the only analysis.",
        ),
    }
    default = (
        "derived/design",
        "Derived harmonized field.",
        "See the reproducible build script.",
        "See the harmonization report.",
    )
    for field in DERIVED_FIELDS:
        if field in RAW_CANDIDATES:
            continue
        role, definition, harmonization, caveat = definitions.get(
            field, default
        )
        rows.append(
            {
                "variable": field,
                "storage": "derived text/numeric",
                "role": role,
                "definition": definition,
                "harmonization": harmonization,
                "source_mapping": "derived",
                "caveat": caveat,
            }
        )
    return rows


def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    mappings, headers = build_mappings()
    grip_stats, grip_detail = baseline_grip_stats(mappings, headers)
    raw_fields = list(RAW_CANDIDATES)
    fieldnames = DERIVED_FIELDS + [
        field for field in raw_fields if field not in DERIVED_FIELDS
    ]
    qa: dict[tuple[str, str, str], Counter] = defaultdict(Counter)
    person_wave_counts: Counter = Counter()
    total_rows = 0

    with gzip.open(
        OUTPUT_DATA,
        "wt",
        encoding="utf-8-sig",
        newline="",
        compresslevel=6,
    ) as out:
        writer = csv.DictWriter(
            out, fieldnames=fieldnames, extrasaction="ignore"
        )
        writer.writeheader()
        for study in STUDIES:
            path = SOURCE_DIR / f"{study}.csv"
            mapping = mappings[study]
            with path.open(
                "r", encoding="utf-8-sig", newline=""
            ) as handle:
                reader = csv.reader(handle)
                next(reader)
                for row_number, raw_row in enumerate(reader, start=1):
                    row = dict(zip(headers[study], raw_row))
                    result = transform_row(
                        study,
                        row_number,
                        row,
                        mapping,
                        grip_stats,
                    )
                    writer.writerow(result)
                    total_rows += 1
                    person_wave_counts[result["person_wave_key"]] += 1
                    key = (
                        result["study"],
                        result["country_name"],
                        result["wave"],
                    )
                    q = qa[key]
                    q["n_rows"] += 1
                    q["n_age"] += bool(result["age"])
                    q["n_adl5_complete"] += (
                        result["adl5_nonmissing_n"] == "5"
                    )
                    q["n_functionally_independent_adl5"] += (
                        result["functional_independent_adl5"] == "1"
                    )
                    q["n_cognition"] += bool(
                        result["cognition_memory_pct"]
                    )
                    q["n_psychological"] += bool(
                        result["psychological_capacity_pct"]
                    )
                    q["n_sensory_complete"] += bool(
                        result["sensory_capacity_pct_complete"]
                    )
                    q["n_grip"] += bool(result["grip_best_kg"])
                    q["n_bmi"] += bool(result["bmi_validated"])
                    q["n_ic_proxy_complete5"] += (
                        result["ic_proxy_complete_5domains"] == "1"
                    )
                    q["n_rq1_eligible"] += (
                        result["analysis_rq1_eligible_v1"] == "1"
                    )
                    q["n_rq2_rq3_complete_proxy_eligible"] += (
                        result[
                            "analysis_rq2_rq3_complete_proxy_eligible_v1"
                        ]
                        == "1"
                    )
                    if result["interview_year"]:
                        q[f"year_{result['interview_year']}"] += 1

    with OUTPUT_MAP.open(
        "w", encoding="utf-8-sig", newline=""
    ) as out:
        writer = csv.DictWriter(
            out,
            fieldnames=[
                "study",
                "target_variable",
                "source_variable",
                "available",
            ],
        )
        writer.writeheader()
        for study in STUDIES:
            for target, source in mappings[study].items():
                writer.writerow(
                    {
                        "study": study.upper(),
                        "target_variable": target,
                        "source_variable": source or "",
                        "available": int(source is not None),
                    }
                )

    dictionary_rows = variable_dictionary(mappings)
    with OUTPUT_DICT.open(
        "w", encoding="utf-8-sig", newline=""
    ) as out:
        writer = csv.DictWriter(
            out, fieldnames=list(dictionary_rows[0])
        )
        writer.writeheader()
        writer.writerows(dictionary_rows)

    qa_fields = [
        "study",
        "country_name",
        "wave",
        "interview_year_counts",
        "n_rows",
        "n_age",
        "n_adl5_complete",
        "n_functionally_independent_adl5",
        "n_cognition",
        "n_psychological",
        "n_sensory_complete",
        "n_grip",
        "n_bmi",
        "n_ic_proxy_complete5",
        "n_rq1_eligible",
        "n_rq2_rq3_complete_proxy_eligible",
    ]
    with OUTPUT_QA.open(
        "w", encoding="utf-8-sig", newline=""
    ) as out:
        writer = csv.DictWriter(out, fieldnames=qa_fields)
        writer.writeheader()
        for key in sorted(qa):
            study, country_name, wave = key
            q = qa[key]
            years = {
                name.removeprefix("year_"): count
                for name, count in q.items()
                if name.startswith("year_")
            }
            writer.writerow(
                {
                    "study": study,
                    "country_name": country_name,
                    "wave": wave,
                    "interview_year_counts": json.dumps(
                        years, sort_keys=True
                    ),
                    **{field: q[field] for field in qa_fields[4:]},
                }
            )

    duplicate_keys = {
        key: n
        for key, n in person_wave_counts.items()
        if n > 1
    }
    summary = {
        "input_directory": str(SOURCE_DIR),
        "input_studies": STUDIES,
        "total_rows_written": total_rows,
        "output_columns": len(fieldnames),
        "person_wave_duplicate_key_count": len(duplicate_keys),
        "person_wave_rows_on_duplicate_keys": sum(
            duplicate_keys.values()
        ),
        "duplicate_key_examples": dict(
            list(duplicate_keys.items())[:20]
        ),
        "grip_baseline_reference": grip_detail,
        "source_mapping": mappings,
        "important_design_decisions": [
            (
                "All source rows and all waves retained; no analytic age "
                "or complete-case filtering."
            ),
            (
                "Primary provisional outcome is independence on five "
                "common ADLs."
            ),
            (
                "KLoSA ADLs measure need for help; other studies measure "
                "difficulty."
            ),
            (
                "No final composite IC score is created in data "
                "preparation."
            ),
            (
                "No wave-specific standardization is used for IC "
                "proxies."
            ),
            (
                "Monetary fields remain in source currencies and "
                "reference periods."
            ),
        ],
    }
    OUTPUT_BUILD.write_text(
        json.dumps(summary, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    print(
        json.dumps(
            {
                "data": str(OUTPUT_DATA),
                "rows": total_rows,
                "columns": len(fieldnames),
                "duplicate_person_wave_keys": len(duplicate_keys),
            },
            ensure_ascii=False,
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
