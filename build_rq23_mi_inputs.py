#!/usr/bin/env python3
"""Build study-specific RQ2/RQ3 MI inputs and complete-case comparators from V3."""
import csv, gzip, json
from collections import Counter, defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
SRC=ROOT/'outputs'/'analysis_dataset_all_waves_analysis_ready_v3.csv.gz'
OUTDIR=ROOT/'outputs'/'rq23_imputation_inputs'
OUTDIR.mkdir(parents=True,exist_ok=True)
STUDIES=('CHARLS','ELSA','HRS','SHARE')

CORE=[
 'record_id','person_wave_key','person_id','person_id_source','study','country_code','country_name','country_iso3',
 'wave','interview_year','interview_month','age','sex_male','adl5_limitation_free','adl5_limit_count',
 'ic_cognition_0_100','ic_psychological_0_100','ic_sensory_0_100','ic_locomotion_0_100','ic_vitality_0_100',
 'ic_vitality_level_0_3','ic_composite_equal_0_100_observed','ic_domain_observed_n','ic_complete_5domains',
 'rq23_analysis_weight','rq23_analysis_weight_mean1','rq23_weight_source','survey_psu','survey_stratum1','survey_stratum2',
]
AUX=[
 'functional_independent_iadl5','iadl5_limit_count','multimorbidity_count_core8','bmi_validated','grip_best_kg',
 'vision_capacity_pct','hearing_capacity_pct','age_source_reported','education_level_source','education_years_source',
 'marital_status_source','rural_urban_source','region_source','proxy_interview_source','institution_residence_source',
 'self_rated_health_source','household_size_source','smoking_current_source','drinking_current_source',
 'physical_activity_source','social_participation_source','wealth_source','household_income_source',
]
FIELDS=CORE+AUX

def num(x):
 try: return float(x)
 except (TypeError,ValueError): return None

def transform(row):
 out={k:row.get(k,'') for k in FIELDS if k not in {'ic_vitality_level_0_3','ic_composite_equal_0_100_observed'}}
 v=num(row.get('ic_vitality_0_100'))
 out['ic_vitality_level_0_3']='' if v is None else str(int(round(v/100*3)))
 out['ic_composite_equal_0_100_observed']=row.get('ic_composite_equal_0_100','')
 return {k:out.get(k,'') for k in FIELDS}

handles={}; writers={}; cc_handles={}; cc_writers={}; counts=defaultdict(Counter); missing=defaultdict(Counter)
for study in STUDIES:
 h=gzip.open(OUTDIR/f'rq23_mi_input_{study.lower()}_v1.csv.gz','wt',encoding='utf-8-sig',newline='',compresslevel=6)
 c=gzip.open(OUTDIR/f'rq23_complete_case_{study.lower()}_v1.csv.gz','wt',encoding='utf-8-sig',newline='',compresslevel=6)
 handles[study]=h; cc_handles[study]=c
 writers[study]=csv.DictWriter(h,fieldnames=FIELDS); writers[study].writeheader()
 cc_writers[study]=csv.DictWriter(c,fieldnames=FIELDS); cc_writers[study].writeheader()

with gzip.open(SRC,'rt',encoding='utf-8-sig',newline='') as f:
 for row in csv.DictReader(f):
  study=row['study']
  if study not in STUDIES or row.get('eligible_rq2_main_mi')!='1': continue
  out=transform(row); writers[study].writerow(out); counts[study]['mi_rows']+=1
  counts[study][f'wave_{row["wave"]}']+=1
  for x in FIELDS: missing[(study,x)]['missing']+=out[x]==''; missing[(study,x)]['n']+=1
  if row.get('eligible_rq2_complete_case')=='1':
   cc_writers[study].writerow(out); counts[study]['complete_case_rows']+=1
for h in list(handles.values())+list(cc_handles.values()): h.close()

with (OUTDIR/'rq23_mi_input_missingness.csv').open('w',encoding='utf-8-sig',newline='') as f:
 fields=['study','variable','n','missing_n','missing_pct']; w=csv.DictWriter(f,fieldnames=fields); w.writeheader()
 for (study,var),z in sorted(missing.items()):
  w.writerow({'study':study,'variable':var,'n':z['n'],'missing_n':z['missing'],'missing_pct':f'{100*z["missing"]/z["n"]:.3f}'})

spec=[
 ('adl5_limitation_free','not_imputed','Outcome; included as predictor for IC and auxiliary imputations.'),
 ('age','not_imputed','Eligibility-defining continuous covariate.'),('sex_male','not_imputed','Eligibility-defining binary covariate.'),
 ('wave','not_imputed','Categorical historical-wave indicator; include in every conditional model.'),
 ('rq23_analysis_weight_mean1','not_imputed','Analysis weight; include as predictor or apply survey-compatible MI method.'),
 ('ic_cognition_0_100','pmm_bounded_0_100','Predictive mean matching within study; retain observed support.'),
 ('ic_psychological_0_100','pmm_bounded_0_100','PMM accommodates skew and ceiling better than normal linear imputation.'),
 ('ic_sensory_0_100','pmm_bounded_0_100','PMM retains the discrete observed support.'),
 ('ic_locomotion_0_100','pmm_bounded_0_100','PMM on fixed-baseline grip percentile.'),
 ('ic_vitality_level_0_3','ordinal_logit','Four ordered BMI-capacity levels; impute level, then derive 0-100 score.'),
 ('ic_vitality_0_100','passive_from_level','Set to level/3*100 after each iteration.'),
 ('ic_composite_equal_0_100_observed','not_directly_imputed','Observed QA field only; do not use as an imputation target.'),
 ('ic_composite_equal_0_100','passive_from_five_domains','Recalculate equal mean after each completed dataset.'),
 ('person_id','cluster_identifier','Retain repeated-person grouping; never impute.'),
 ('country_code','stratification_or_fixed_effect','For SHARE, impute within country where estimable or include country and country-by-wave structure.'),
 ('auxiliary_variables','type_specific','Continuous PMM; binary logistic; unordered categorical multinomial; ordered categorical ordinal.'),
]
with (OUTDIR/'rq23_mi_method_specification.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.writer(f); w.writerow(['variable_or_group','method','rule']); w.writerows(spec)

summary={'source':str(SRC),'studies':{},'fields':FIELDS,'number_of_imputations_planned':50,
 'important_rules':['No outcome, age, sex, wave, ID, or weight imputation.','Structural wave-level missingness is excluded before MI.',
                    'Impute within study; SHARE must retain country structure.','Composite IC is passively recalculated, never directly imputed.']}
for s in STUDIES:
 summary['studies'][s]=dict(counts[s])
(OUTDIR/'rq23_mi_input_build_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(summary['studies'],ensure_ascii=False,indent=2))
