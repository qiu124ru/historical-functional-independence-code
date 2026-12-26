#!/usr/bin/env python3
import csv,gzip,json
from pathlib import Path
from collections import Counter

ROOT=Path(__file__).resolve().parents[2]; D=ROOT/'outputs'/'rq23_imputation_inputs'
expected={'charls':(20526,17498),'elsa':(16100,14930),'hrs':(15538,14719),'share':(182786,160024)}
domains=['ic_cognition_0_100','ic_psychological_0_100','ic_sensory_0_100','ic_locomotion_0_100','ic_vitality_0_100']
required=['record_id','person_wave_key','person_id','study','wave','age','sex_male','adl5_limitation_free','rq23_analysis_weight','rq23_analysis_weight_mean1']
result={}; overall=True
for study,(exp_mi,exp_cc) in expected.items():
 out={}
 for kind,exp in [('mi_input',exp_mi),('complete_case',exp_cc)]:
  p=D/f'rq23_{kind}_{study}_v1.csv.gz'; n=0; keys=set(); dup=0; missing=Counter(); bad=Counter()
  with gzip.open(p,'rt',encoding='utf-8-sig',newline='') as f:
   for r in csv.DictReader(f):
    n+=1
    if r['person_wave_key'] in keys: dup+=1
    keys.add(r['person_wave_key'])
    for x in required: missing[x]+=r[x]==''
    v=r['ic_vitality_0_100']; level=r['ic_vitality_level_0_3']
    if (v=='') != (level==''): bad['vitality_missing_mismatch']+=1
    if v and abs(float(v)-int(level)/3*100)>1e-4: bad['vitality_level_mismatch']+=1
    if kind=='complete_case' and any(r[x]=='' for x in domains): bad['cc_domain_missing']+=1
  passed=n==exp and dup==0 and sum(missing.values())==0 and sum(bad.values())==0
  out[kind]={'rows':n,'expected_rows':exp,'duplicate_keys':dup,'required_missing':dict(missing),'logic_errors':dict(bad),'pass':passed}
  overall &= passed
 result[study]=out
report={'validation_pass':overall,'expected_total_mi_rows':sum(x[0] for x in expected.values()),
        'expected_total_complete_case_rows':sum(x[1] for x in expected.values()),'by_study':result}
(D/'rq23_mi_input_validation.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(report,ensure_ascii=False,indent=2))
