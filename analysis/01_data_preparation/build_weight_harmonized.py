import csv, glob, os
import numpy as np
import pandas as pd
import pyreadstat

SRC=os.environ.get('HARMONIZED_CSV_DIR','data/harmonized_csv')
OUT='outputs/weight_harmonized'
os.makedirs(OUT,exist_ok=True)

def colbase(cols, prefix):
    return next(c for c in cols if c.startswith(prefix+' (') or c==prefix)

def keystr(s): return s.astype(str).str.strip().str.replace(r'\.0$','',regex=True)
def add_wave_norm(d, groups=['_wavekey']):
    d=d.copy(); positive=d['weight_main'].where(d['weight_main']>0)
    d['weight_main_mean1']=positive/positive.groupby([d[g] for g in groups]).transform('mean')
    return d

def write_augmented(study, lookup, key_cols, extra_builder=None, chunksize=25000):
    src=f'{SRC}/{study}.csv'; out=f'{OUT}/{study}_weights.csv'
    with open(src,newline='',encoding='utf-8-sig') as f: src_header=next(csv.reader(f))
    id_name=colbase(src_header,key_cols[0])
    first=True; n=0; miss=0; pos=0
    for ch in pd.read_csv(src,chunksize=chunksize,low_memory=False,dtype={id_name:str}):
        idc=colbase(ch.columns,key_cols[0]); ch['_idkey']=keystr(ch[idc])
        if len(key_cols)>1:
            wc=colbase(ch.columns,key_cols[1]); ch['_wavekey']=pd.to_numeric(ch[wc],errors='coerce')
            m=ch.merge(lookup,on=['_idkey','_wavekey'],how='left',validate='one_to_one')
        else:m=ch.merge(lookup,on='_idkey',how='left',validate='one_to_one')
        if extra_builder:m=extra_builder(m)
        m.drop(columns=[c for c in ['_idkey','_wavekey'] if c in m],inplace=True)
        m.to_csv(out,index=False,mode='w' if first else 'a',header=first,encoding='utf-8-sig')
        first=False;n+=len(m);miss+=int(m['weight_main'].isna().sum());pos+=int((m['weight_main']>0).sum())
    return {'study':study.upper(),'rows':n,'positive_main_n':pos,'missing_main_n':miss,'output':out}

results=[]

# CHARLS
parts=[]
for w,yr in enumerate([2011,2013,2015,2018,2020],1):
    p=f'work/charls_weight_audit/{yr}charls/'+('weight.dta' if w==1 else 'Weights.dta')
    _,meta=pyreadstat.read_dta(p,metadataonly=True); names=meta.column_names
    cols=['ID','communityID','householdID',('ind_weight_ad2' if w==1 else 'INDV_weight_ad2')]
    for v in ['bio_weight2','Biomarker_weight','INDV_L_weight','crosssection']:
        if v in names:cols.append(v)
    d,_=pyreadstat.read_dta(p,usecols=cols);d['_idkey']=keystr(d.ID)
    if w==1:d['_idkey']=d['_idkey'].str[:-2]+'0'+d['_idkey'].str[-2:]
    main=cols[3];d=d.rename(columns={main:'weight_main','communityID':'survey_cluster_source','householdID':'weight_household_id'})
    d['_wavekey']=w;d['weight_main_source']=main;d['weight_biomarker']=d.get('bio_weight2',d.get('Biomarker_weight',np.nan));d['weight_longitudinal']=d.get('INDV_L_weight',np.nan)
    parts.append(d[['_idkey','_wavekey','weight_main','weight_main_source','weight_biomarker','weight_longitudinal','survey_cluster_source','weight_household_id']])
lk=pd.concat(parts,ignore_index=True)
lk=lk[lk['_idkey'].ne('') & lk['_idkey'].ne('nan')].drop_duplicates(['_idkey','_wavekey'])
lk=add_wave_norm(lk)
def charls_extra(m):
    m['weight_main_positive']=(m.weight_main>0).astype('int8');m['weight_main_available']=m.weight_main.notna().astype('int8');m['weight_scaling_unit']='study_wave';return m
results.append(write_augmented('charls',lk,['ID','wave'],charls_extra))

# ELSA
files={1:'wave1/wave_1_core_data_v3.dta',2:'wave2/wave_2_core_data_v4.dta',3:'wave3/wave_3_elsa_data_v4.dta',4:'wave4/wave_4_elsa_data_v3.dta',5:'wave5/wave_5_elsa_data_v4.dta',6:'wave6/wave_6_elsa_data_v2.dta',7:'wave7/wave_7_elsa_data.dta',8:'wave8/wave_8_elsa_data_eul_v2.dta',9:'wave9/wave_9_elsa_data_eul_v1.dta'}
base=os.environ.get('ELSA_RAW_DIR','data/authorized_raw/ELSA');parts=[]
for w,rel in files.items():
    p=f'{base}/{rel}';_,meta=pyreadstat.read_dta(p,metadataonly=True); low={x.lower():x for x in meta.column_names}; main=low[('w1wgt' if w==1 else 'w2wgt' if w==2 else f'w{w}xwgt')]
    lvars=[x for x in meta.column_names if 'lwgt' in x.lower()];cols=[low['idauniq'],main]+lvars
    d,_=pyreadstat.read_dta(p,usecols=cols);d['_idkey']=keystr(d[low['idauniq']]);d['_wavekey']=w;d['weight_main']=d[main];d['weight_main_source']=main
    d['weight_longitudinal']=d[lvars[0]] if len(lvars)==1 else np.nan
    d['weight_longitudinal_wave1_base']=d.get(next((x for x in lvars if 'w1lwgt' in x.lower()),''),np.nan);d['weight_longitudinal_wave4_base']=d.get(next((x for x in lvars if 'w4lwgt' in x.lower()),''),np.nan)
    parts.append(d[['_idkey','_wavekey','weight_main','weight_main_source','weight_longitudinal','weight_longitudinal_wave1_base','weight_longitudinal_wave4_base']])
lk=pd.concat(parts)
lk=add_wave_norm(lk)
results.append(write_augmented('elsa',lk,['idauniqc','wave'],charls_extra))

# KLoSA
maps={3:('w03wgt_c','w03wgt_p',None),4:('w04wgt_c','w04wgt_p',None),5:('w05wgt_a','w05wgt_p',None),6:('w06wgt_ac','w06wgt_p','w06wgt_ap'),7:('w07wgt_ac','w07wgt_p','w07wgt_ap'),8:('w08wgt_ac','w08wgt_p','w08wgt_ap')};parts=[]
for w,(main,l1,l5) in maps.items():
    p=f'work/klosa_weight_audit/wave{w}/'+('str05_e.dta' if w==5 else f'w{w:02d}_e.dta'); pref=f'w{w:02d}'
    cols=['pid',main,l1]+([l5] if l5 else [])+[f'{pref}enu_type',f'{pref}region1',f'{pref}region2']+([f'{pref}oldnew'] if w>=5 else [])
    d,_=pyreadstat.read_dta(p,usecols=cols);d['_idkey']=keystr(d.pid);d['_wavekey']=w;d['weight_main']=d[main];d['weight_main_source']=main;d['weight_longitudinal_wave1_base']=d[l1];d['weight_longitudinal_wave5_base']=d[l5] if l5 else np.nan;d['sample_cohort_source']=d.get(f'{pref}oldnew',np.nan);d['survey_stratum_source']=d[f'{pref}region1'].astype(str)+'_'+d[f'{pref}region2'].astype(str)+'_'+d[f'{pref}enu_type'].astype(str)
    parts.append(d[['_idkey','_wavekey','weight_main','weight_main_source','weight_longitudinal_wave1_base','weight_longitudinal_wave5_base','sample_cohort_source','survey_stratum_source']])
results.append(write_augmented('klosa',add_wave_norm(pd.concat(parts)),['pid','wave'],charls_extra))

# LASI
d,_=pyreadstat.read_dta('work/lasi_weight_audit/H_LASI_a3.dta',usecols=['prim_key','r1wtresp','hh1wthh','r1nwtresp','hh1state']);d['_idkey']=keystr(d.prim_key);d=d.rename(columns={'r1wtresp':'weight_main','hh1wthh':'weight_household','r1nwtresp':'weight_biomarker','hh1state':'sampling_state'});d['weight_main_source']='r1wtresp'
raw,_=pyreadstat.read_dta('work/lasi_weight_audit/lasi_w1b_ind_bm.dta',usecols=['prim_key','ssuid']);raw['_idkey']=keystr(raw.prim_key);d=d.merge(raw[['_idkey','ssuid']],on='_idkey',how='left');d['sampling_ssu_candidate']=d.ssuid
def lasi_extra(m):
    m['weight_main_positive']=(m.weight_main>0).astype('int8');m['weight_main_available']=m.weight_main.notna().astype('int8');m['weight_biomarker_eligible']=(m.weight_biomarker>0).astype('int8');m['weight_scaling_unit']='study_wave';return m
d['weight_main_mean1']=d.weight_main.where(d.weight_main>0)/d.weight_main.where(d.weight_main>0).mean()
results.append(write_augmented('lasi',d[['_idkey','weight_main','weight_main_source','weight_household','weight_biomarker','sampling_state','sampling_ssu_candidate','weight_main_mean1']],['prim_key'],lasi_extra))

# MHAS
use=['rahhidnp']+[f'r{w}wtresp' for w in range(1,6)]+[f'r{w}wthh' for w in range(1,6)];wide,_=pyreadstat.read_dta('work/mhas_weight_audit/H_MHAS_c2.dta',usecols=use);wide['_idkey']=keystr(wide.rahhidnp);parts=[]
for w in range(1,6):
    x=wide[['_idkey',f'r{w}wtresp',f'r{w}wthh']].copy();x['_wavekey']=w;x=x.rename(columns={f'r{w}wtresp':'weight_main',f'r{w}wthh':'weight_household'});x['weight_main_source']=f'r{w}wtresp';parts.append(x)
results.append(write_augmented('mhas',add_wave_norm(pd.concat(parts)),['rahhidnp','wave'],charls_extra))

# SHARE
parts=[]
for w in [1,2,4,5,6,7,8]:
    p=f'work/share_weight_audit/sharew{w}_rel9-0-0_gv_weights.dta';_,meta=pyreadstat.read_dta(p,metadataonly=True);names=meta.column_names
    main=f'cciw_w{w}_REG' if w==7 else f'cciw_w{w}_main' if w==8 else f'cciw_w{w}'
    dw=f'dw_w{w}';cols=['mergeid','country',main,dw,'psu','stratum1','stratum2','subsample'];d,_=pyreadstat.read_dta(p,usecols=cols);d['_idkey']=keystr(d.mergeid);d['_wavekey']=w;d=d.rename(columns={main:'weight_main',dw:'weight_design','psu':'survey_psu_source','stratum1':'survey_stratum1_source','stratum2':'survey_stratum2_source'});d['weight_main_source']=main;parts.append(d.drop(columns='mergeid'))
def share_extra(m):
    m['weight_main_positive']=(m.weight_main>0).astype('int8');m['weight_main_available']=m.weight_main.notna().astype('int8');cc=colbase(m.columns,'country');m['weight_scaling_unit']='country_wave';m['survey_psu']=m[cc].astype(str)+'_'+m.survey_psu_source.astype(str);m['survey_stratum1']=m[cc].astype(str)+'_'+m.survey_stratum1_source.astype(str);m['survey_stratum2']=m[cc].astype(str)+'_'+m.survey_stratum2_source.astype(str);return m
share_lk=pd.concat(parts);share_lk=add_wave_norm(share_lk,['_wavekey','country'])
results.append(write_augmented('share',share_lk,['mergeid','wave'],share_extra))

# HRS: base weights already in clean; add unified aliases, design, physical weights.
t,_=pyreadstat.read_dta('work/hrs_weight_audit/trk2020tr_r.dta',usecols=['HHID','PN','SECU','STRATUM','JPMWGTR','KPMWGTR','LPMWGTR','MPMWGTR','NPMWGTR','OPMWGTR','PPMWGTR','QPMWGTR']);t['_idkey']=keystr(t.HHID).str.zfill(6)+keystr(t.PN).str.zfill(3)
pm={7:'JPMWGTR',8:'KPMWGTR',9:'LPMWGTR',10:'MPMWGTR',11:'NPMWGTR',12:'OPMWGTR',13:'PPMWGTR',14:'QPMWGTR'};parts=[]
for w in range(5,16):
    x=t[['_idkey','SECU','STRATUM']+([pm[w]] if w in pm else [])].copy();x['_wavekey']=w;x['weight_physical_measure']=x[pm[w]] if w in pm else np.nan;x['weight_physical_source']=pm.get(w,'not_available');parts.append(x[['_idkey','_wavekey','SECU','STRATUM','weight_physical_measure','weight_physical_source']])
def hrs_extra(m):
    m['weight_community']=pd.to_numeric(m[colbase(m.columns,'wtresp')],errors='coerce');m['weight_nursing_home']=pd.to_numeric(m[colbase(m.columns,'wtr_nh')],errors='coerce');m['weight_combined_residence']=pd.to_numeric(m[colbase(m.columns,'wtcrnh')],errors='coerce');m['weight_main']=m.weight_combined_residence;m['weight_main_source']='wtcrnh';m['weight_main_positive']=(m.weight_main>0).astype('int8');m['weight_main_available']=m.weight_main.notna().astype('int8');wc=colbase(m.columns,'wave');m['weight_main_mean1']=m.weight_main.where(m.weight_main>0)/m[wc].map(hrs_means);m['weight_scaling_unit']='study_wave';m['survey_psu']=m.STRATUM.astype(str)+'_'+m.SECU.astype(str);return m
hrs_src=f'{SRC}/hrs.csv';hrs_hdr=pd.read_csv(hrs_src,nrows=0).columns;hrs_wc=colbase(hrs_hdr,'wave');hrs_weight=colbase(hrs_hdr,'wtcrnh');hrs_tmp=pd.read_csv(hrs_src,usecols=[hrs_wc,hrs_weight]);hrs_means=hrs_tmp[hrs_weight].where(hrs_tmp[hrs_weight]>0).groupby(hrs_tmp[hrs_wc]).mean().to_dict()
results.append(write_augmented('hrs',pd.concat(parts),['hhidpn','wave'],hrs_extra))

pd.DataFrame(results).to_csv(f'{OUT}/build_summary.csv',index=False)
print(pd.DataFrame(results).to_string(index=False))
