import csv,os
import pandas as pd

base='outputs/weight_harmonized'
for study in ['charls','elsa','klosa','lasi','mhas','share','hrs']:
    p=f'{base}/{study}_weights.csv';tmp=f'{base}/{study}_weights.restandardized.csv'
    with open(p,newline='',encoding='utf-8-sig') as f:h=next(csv.reader(f))
    wc=next((x for x in h if x=='wave' or x.startswith('wave (')),None)
    cc=next((x for x in h if x=='country' or x.startswith('country (')),None) if study=='share' else None
    group=[cc,wc] if cc else ([wc] if wc else [])
    sums={};counts={}
    use=['weight_main']+group
    for ch in pd.read_csv(p,usecols=use,chunksize=75000,low_memory=False):
        q=ch[ch.weight_main>0]
        if group:
            for k,g in q.groupby(group,dropna=False):sums[k]=sums.get(k,0)+g.weight_main.sum();counts[k]=counts.get(k,0)+len(g)
        else:sums['all']=sums.get('all',0)+q.weight_main.sum();counts['all']=counts.get('all',0)+len(q)
    means={k:sums[k]/counts[k] for k in sums}
    first=True
    for ch in pd.read_csv(p,chunksize=40000,low_memory=False):
        if group:
            keys=list(map(tuple,ch[group].to_numpy()))
            den=pd.Series(keys,index=ch.index).map(means)
        else:den=means['all']
        ch['weight_main_mean1']=ch.weight_main.where(ch.weight_main>0)/den
        ch.to_csv(tmp,index=False,mode='w' if first else 'a',header=first,encoding='utf-8-sig');first=False
    os.replace(tmp,p)
