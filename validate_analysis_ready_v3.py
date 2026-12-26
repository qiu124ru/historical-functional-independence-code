#!/usr/bin/env python3
import csv, gzip, json, math
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P = ROOT / "outputs" / "analysis_dataset_all_waves_analysis_ready_v3.csv.gz"
OUT = ROOT / "outputs" / "analysis_ready_v3_quality_report.json"

def number(x):
    try:
        v=float(x); return v if math.isfinite(v) else None
    except (TypeError,ValueError): return None

def wquantile(values, weights, p):
    pairs=sorted(zip(values,weights))
    total=sum(weights); target=p*total; s=0
    for value, weight in pairs:
        s += weight
        if s >= target: return value
    return pairs[-1][0]

rows=0; keys=set(); duplicates=0; bad_range=Counter(); bad_logic=Counter()
counts=Counter(); by_study=defaultdict(Counter); unit_weights=defaultdict(lambda:[0.0,0])
ages=[]; age_weights=[]
with gzip.open(P,'rt',encoding='utf-8-sig',newline='') as f:
    reader=csv.DictReader(f); header=reader.fieldnames or []
    for r in reader:
        rows+=1; key=r['person_wave_key']
        if key in keys: duplicates+=1
        keys.add(key)
        for flag in ('eligible_rq1_main','eligible_rq1_expanded_50_89','eligible_rq2_main_mi',
                     'eligible_rq2_complete_case','eligible_rq3_main_mi','eligible_rq3_complete_case',
                     'eligible_lasi_wave1_descriptive','eligible_klosa_assistance_supplement'):
            if r[flag] not in {'0','1'}: bad_logic[f'{flag}_not_binary']+=1
            counts[flag]+=r[flag]=='1'; by_study[r['study']][flag]+=r[flag]=='1'
        if r['eligible_rq2_complete_case']=='1' and r['eligible_rq2_main_mi']!='1': bad_logic['rq2_cc_not_subset']+=1
        if r['eligible_rq3_complete_case']=='1' and r['eligible_rq3_main_mi']!='1': bad_logic['rq3_cc_not_subset']+=1
        if r['eligible_rq1_main']=='1' and r['age_main_60_89']!='1': bad_logic['rq1_age']+=1
        if r['study']=='KLOSA' and r['adl5_limitation_free']!='': bad_logic['klosa_limitation_nonblank']+=1
        for x in ('ic_cognition_0_100','ic_psychological_0_100','ic_sensory_0_100','ic_locomotion_0_100','ic_vitality_0_100','ic_composite_equal_0_100'):
            v=number(r[x])
            if v is not None and not 0 <= v <= 100: bad_range[x]+=1
        w=number(r['rq1_analysis_weight_mean1'])
        if w is not None:
            unit=(r['study'],r['wave'],r['country_code'] if r['study']=='SHARE' else r['study'])
            unit_weights[unit][0]+=w; unit_weights[unit][1]+=1
        if r['eligible_rq1_main']=='1' or r['eligible_lasi_wave1_descriptive']=='1':
            age=number(r['age']); wt=number(r['rq1_analysis_weight_mean1'])
            if age is not None and wt is not None: ages.append(age); age_weights.append(wt)

deviations={"|".join(k): abs(s/n-1) for k,(s,n) in unit_weights.items() if n}
raw_knots=[wquantile(ages,age_weights,p) for p in (.05,.35,.65,.95)]
rounded=[int(math.floor(x+0.5)) for x in raw_knots]
fallback=[int(math.floor(wquantile(ages,age_weights,p)+0.5)) for p in (.10,.50,.90)]
report={
    'rows':rows, 'columns':len(header), 'duplicate_person_wave_keys':duplicates,
    'flag_counts':dict(counts), 'flag_counts_by_study':{k:dict(v) for k,v in sorted(by_study.items())},
    'out_of_range_counts':dict(bad_range), 'logic_violation_counts':dict(bad_logic),
    'max_abs_mean1_weight_deviation':max(deviations.values()) if deviations else None,
    'age_knot_population':'RQ1 main eligible plus LASI Wave 1 descriptive; age 60-89; positive normalized RQ1 weight',
    'age_knot_weighted_percentiles_5_35_65_95_raw':raw_knots,
    'age_knots_main_rounded_years':rounded,
    'age_knots_fallback_10_50_90_rounded_years':fallback,
    'validation_pass': rows==916824 and duplicates==0 and not bad_range and not bad_logic and len(set(rounded))==4,
}
OUT.write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(report,ensure_ascii=False,indent=2))
