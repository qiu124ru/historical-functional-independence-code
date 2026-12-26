from pathlib import Path
import json
import math

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
INPUT = ROOT / "outputs/analysis_dataset_all_waves_analysis_ready_v4.csv.gz"
OUT = ROOT / "outputs"
STUDIES = ["CHARLS", "ELSA", "HRS", "MHAS", "SHARE"]

cols = [
    "study", "country_code", "person_id", "wave", "interview_year", "age",
    "sex_male", "education_level_3", "married_or_partnered",
    "functional_independent_adl5", "adl5_limit_severity_group",
    "rq1_analysis_weight_mean1", "eligible_rq1_main",
]
df = pd.read_csv(INPUT, usecols=cols, low_memory=False)
df = df.loc[df["eligible_rq1_main"].eq(1)].copy()
df["w"] = pd.to_numeric(df["rq1_analysis_weight_mean1"], errors="coerce")
assert len(df) == 437_590
assert df["w"].gt(0).all()


def wmean(x, w):
    ok = x.notna() & w.notna() & w.gt(0)
    return np.average(x[ok].astype(float), weights=w[ok])


def wsd(x, w):
    ok = x.notna() & w.notna() & w.gt(0)
    values, weights = x[ok].astype(float), w[ok].astype(float)
    mu = np.average(values, weights=weights)
    return math.sqrt(np.average((values - mu) ** 2, weights=weights))


def wpct(mask, eligible, w):
    ok = eligible & w.notna() & w.gt(0)
    return 100 * w[ok & mask].sum() / w[ok].sum()


rows = []


def add(section, characteristic, key, kind, values):
    row = {"section": section, "characteristic": characteristic, "key": key, "statistic_type": kind}
    row.update(values)
    rows.append(row)


study_parts = {s: df.loc[df.study.eq(s)].copy() for s in STUDIES}

add("Study sample", "Survey waves", "waves", "text", {
    s: ", ".join(str(int(v)) for v in sorted(g.wave.unique())) for s, g in study_parts.items()
})
add("Study sample", "Interview years", "years", "text", {
    s: f"{int(g.interview_year.min())}–{int(g.interview_year.max())}" for s, g in study_parts.items()
})
add("Study sample", "Person-wave observations, N", "person_waves", "integer", {
    s: f"{len(g):,}" for s, g in study_parts.items()
})
add("Study sample", "Unique participants, n", "participants", "integer", {
    s: f"{g.person_id.nunique():,}" for s, g in study_parts.items()
})
add("Study sample", "Observations per participant, median (IQR)", "observations_per_participant", "median_iqr", {
    s: (lambda c: f"{c.median():.0f} ({c.quantile(0.25):.0f}–{c.quantile(0.75):.0f})")(g.groupby("person_id").size())
    for s, g in study_parts.items()
})
add("Sociodemographic characteristics", "Age, years, mean (SD)", "age_mean_sd", "mean_sd", {
    s: f"{wmean(g.age, g.w):.1f} ({wsd(g.age, g.w):.1f})" for s, g in study_parts.items()
})

for low, high in [(60, 69), (70, 79), (80, 89)]:
    vals = {}
    for s, g in study_parts.items():
        mask = g.age.between(low, high)
        vals[s] = f"{int(mask.sum()):,} ({wpct(mask, g.age.notna(), g.w):.1f})"
    add("Sociodemographic characteristics", f"Age {low}–{high} years, n (%)", f"age_{low}_{high}", "n_pct", vals)

for characteristic, key, variable, code in [
    ("Female, n (%)", "female", "sex_male", 0),
    ("Less than upper secondary education, n (%)", "edu_1", "education_level_3", 1),
    ("Upper secondary or vocational education, n (%)", "edu_2", "education_level_3", 2),
    ("Tertiary education, n (%)", "edu_3", "education_level_3", 3),
    ("Married or partnered, n (%)", "partnered", "married_or_partnered", 1),
]:
    vals = {}
    for s, g in study_parts.items():
        eligible = g[variable].notna()
        mask = g[variable].eq(code)
        vals[s] = f"{int(mask.sum()):,} ({wpct(mask, eligible, g.w):.1f})"
    add("Sociodemographic characteristics", characteristic, key, "n_pct", vals)

for label, key, code in [
    ("Functionally independent (0 limitations), n (%)", "adl_0", "0"),
    ("1 ADL limitation, n (%)", "adl_1", "1"),
    ("2 ADL limitations, n (%)", "adl_2", "2"),
    ("3–5 ADL limitations, n (%)", "adl_3plus", "3+"),
]:
    vals = {}
    for s, g in study_parts.items():
        eligible = g.adl5_limit_severity_group.notna()
        mask = g.adl5_limit_severity_group.astype(str).eq(code)
        vals[s] = f"{int(mask.sum()):,} ({wpct(mask, eligible, g.w):.1f})"
    add("Functional status", label, key, "n_pct", vals)

display = pd.DataFrame(rows)
display.to_csv(OUT / "Table1_RQ1_study_populations_and_characteristics.csv", index=False)

# Tidy numeric audit data underlying the formatted cells.
audit = []
for s, g in study_parts.items():
    audit.extend([
        {"study": s, "measure": "person_waves", "unweighted_n": len(g), "weighted_value": np.nan},
        {"study": s, "measure": "participants", "unweighted_n": g.person_id.nunique(), "weighted_value": np.nan},
        {"study": s, "measure": "observations_per_participant_median", "unweighted_n": g.person_id.nunique(), "weighted_value": g.groupby("person_id").size().median()},
        {"study": s, "measure": "observations_per_participant_q1", "unweighted_n": g.person_id.nunique(), "weighted_value": g.groupby("person_id").size().quantile(0.25)},
        {"study": s, "measure": "observations_per_participant_q3", "unweighted_n": g.person_id.nunique(), "weighted_value": g.groupby("person_id").size().quantile(0.75)},
        {"study": s, "measure": "age_mean", "unweighted_n": g.age.notna().sum(), "weighted_value": wmean(g.age, g.w)},
        {"study": s, "measure": "age_sd", "unweighted_n": g.age.notna().sum(), "weighted_value": wsd(g.age, g.w)},
    ])
    for low, high in [(60, 69), (70, 79), (80, 89)]:
        mask = g.age.between(low, high)
        audit.append({"study": s, "measure": f"age_{low}_{high}_pct",
                      "unweighted_n": int(mask.sum()),
                      "weighted_value": wpct(mask, g.age.notna(), g.w)})
    for measure, variable, code in [
        ("female_pct", "sex_male", 0), ("edu_1_pct", "education_level_3", 1),
        ("edu_2_pct", "education_level_3", 2), ("edu_3_pct", "education_level_3", 3),
        ("partnered_pct", "married_or_partnered", 1),
        ("adl_independent_pct", "adl5_limit_severity_group", "0"),
        ("adl_1_pct", "adl5_limit_severity_group", "1"),
        ("adl_2_pct", "adl5_limit_severity_group", "2"),
        ("adl_3plus_pct", "adl5_limit_severity_group", "3+"),
    ]:
        eligible = g[variable].notna()
        mask = g[variable].astype(str).eq(str(code)) if variable == "adl5_limit_severity_group" else g[variable].eq(code)
        audit.append({"study": s, "measure": measure, "unweighted_n": int(mask.sum()),
                      "weighted_value": wpct(mask, eligible, g.w)})
pd.DataFrame(audit).to_csv(OUT / "Table1_RQ1_numeric_audit.csv", index=False)

summary = {
    "person_waves": int(len(df)),
    "participants": int(df.person_id.nunique()),
    "studies": len(STUDIES),
    "countries": int(df.country_code.nunique()),
}
with open(OUT / "Table1_RQ1_build_summary.json", "w", encoding="utf-8") as f:
    json.dump(summary, f, ensure_ascii=False, indent=2)

print(display.to_string(index=False))
