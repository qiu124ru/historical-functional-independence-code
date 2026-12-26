import csv, os
import pandas as pd

base='outputs/weight_harmonized'
ids={'charls':('ID','wave'),'elsa':('idauniqc','wave'),'klosa':('pid','wave'),'lasi':('prim_key',None),'mhas':('rahhidnp','wave'),'share':('mergeid','wave'),'hrs':('hhidpn','wave')}
rows=[]
for study,(ip,wp) in ids.items():
    p=f'{base}/{study}_weights.csv'
    with open(p,newline='',encoding='utf-8-sig') as f:h=next(csv.reader(f))
    idc=next(x for x in h if x==ip or x.startswith(ip+' (')); wc=next((x for x in h if wp and (x==wp or x.startswith(wp+' ('))),None)
    cols=[idc,'weight_main','weight_main_mean1','weight_main_positive','weight_main_available']+([wc] if wc else [])
    if study=='share':
        cc=next(x for x in h if x=='country' or x.startswith('country ('));cols.append(cc)
    n=pos=miss=zero=dup=0; seen=set(); sums={}; counts={}
    for ch in pd.read_csv(p,usecols=cols,chunksize=50000,low_memory=False,dtype={idc:str}):
        n+=len(ch);pos+=int((ch.weight_main>0).sum());miss+=int(ch.weight_main.isna().sum());zero+=int((ch.weight_main==0).sum())
        keys=list(zip(ch[idc].astype(str),ch[wc])) if wc else list(ch[idc].astype(str));dup+=sum(k in seen for k in keys);seen.update(keys)
        groupcols=([cc,wc] if study=='share' else [wc] if wc else [])
        if groupcols:
            for k,g in ch[ch.weight_main_mean1.notna()].groupby(groupcols,dropna=False):
                sums[k]=sums.get(k,0)+g.weight_main_mean1.sum();counts[k]=counts.get(k,0)+len(g)
        else:sums['all']=sums.get('all',0)+ch.weight_main_mean1.sum();counts['all']=counts.get('all',0)+ch.weight_main_mean1.notna().sum()
    means=[sums[k]/counts[k] for k in sums if counts[k]]
    rows.append({'study':study.upper(),'rows':n,'duplicate_keys':dup,'positive_main_n':pos,'zero_main_n':zero,'missing_main_n':miss,'mean1_group_min':min(means),'mean1_group_max':max(means),'file_mb':round(os.path.getsize(p)/1024**2,1)})
pd.DataFrame(rows).to_csv(f'{base}/validation_summary.csv',index=False)
print(pd.DataFrame(rows).to_string(index=False))
