#!/usr/bin/env python3
from pathlib import Path
import pandas as pd
import numpy as np

ROOT=Path(__file__).resolve().parents[2]
SRC=ROOT/'outputs'/'analysis_dataset_all_waves_analysis_ready_v3.csv.gz'
OUT=ROOT/'outputs'/'ic_domain_audit_v3.csv'
SAMPLE=ROOT/'outputs'/'analysis_sample_counts_v3.csv'
domains=['ic_cognition_0_100','ic_psychological_0_100','ic_sensory_0_100','ic_locomotion_0_100','ic_vitality_0_100']
cols=['study','country_name','wave','age','sex_male','eligible_rq1_main','eligible_rq2_main_mi','eligible_rq2_complete_case','rq23_analysis_weight_mean1','ic_composite_equal_0_100']+domains
df=pd.read_csv(SRC,usecols=cols,low_memory=False)
for c in domains+['ic_composite_equal_0_100','rq23_analysis_weight_mean1']:
    df[c]=pd.to_numeric(df[c],errors='coerce')

def wmean(x,w):
    ok=x.notna()&w.notna()&(w>0)
    return np.average(x[ok],weights=w[ok]) if ok.any() else np.nan

records=[]
base=df[df.eligible_rq2_main_mi==1]
for (study,wave),g in base.groupby(['study','wave'],sort=True):
    w=g.rq23_analysis_weight_mean1
    for d in domains+['ic_composite_equal_0_100']:
        x=g[d]; obs=x.notna()
        records.append({'study':study,'wave':wave,'domain':d,'eligible_n':len(g),'observed_n':int(obs.sum()),
            'missing_pct':round((1-obs.mean())*100,3),'mean':round(x.mean(),3),'weighted_mean':round(wmean(x,w),3),
            'sd':round(x.std(),3),'p05':round(x.quantile(.05),3),'p50':round(x.quantile(.50),3),
            'p95':round(x.quantile(.95),3),'floor_0_pct':round((x[obs]==0).mean()*100,3) if obs.any() else np.nan,
            'ceiling_100_pct':round((x[obs]==100).mean()*100,3) if obs.any() else np.nan,
            'near_floor_le5_pct':round((x[obs]<=5).mean()*100,3) if obs.any() else np.nan,
            'near_ceiling_ge95_pct':round((x[obs]>=95).mean()*100,3) if obs.any() else np.nan,
            'distinct_values':int(x.nunique(dropna=True))})
pd.DataFrame(records).to_csv(OUT,index=False,encoding='utf-8-sig')

samples=[]
for (study,wave),g in df.groupby(['study','wave'],sort=True):
    samples.append({'study':study,'wave':wave,'all_rows':len(g),'rq1_main_n':int(g.eligible_rq1_main.sum()),
                    'rq23_mi_n':int(g.eligible_rq2_main_mi.sum()),'rq23_complete_case_n':int(g.eligible_rq2_complete_case.sum()),
                    'rq23_complete_case_pct':round(100*g.eligible_rq2_complete_case.sum()/g.eligible_rq2_main_mi.sum(),2) if g.eligible_rq2_main_mi.sum() else np.nan})
pd.DataFrame(samples).to_csv(SAMPLE,index=False,encoding='utf-8-sig')
print({'rows_loaded':len(df),'rq23_mi_n':len(base),'audit_rows':len(records),'outputs':[str(OUT),str(SAMPLE)]})
