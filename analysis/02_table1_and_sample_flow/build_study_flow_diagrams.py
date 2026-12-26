#!/usr/bin/env python3
from pathlib import Path
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch

ROOT=Path(__file__).resolve().parents[2]
SRC=ROOT/'outputs'/'analysis_dataset_all_waves_analysis_ready_v3.csv.gz'
RQ1CSV=ROOT/'outputs'/'study_flow_counts_rq1.csv'
RQ23CSV=ROOT/'outputs'/'study_flow_counts_rq23.csv'
cols=['study','country_code','wave','person_id','age','sex_male','adl5_limitation_free','rq1_analysis_weight',
      'rq23_analysis_weight','eligible_rq1_main','eligible_rq2_main_mi','eligible_rq2_complete_case']
df=pd.read_csv(SRC,usecols=cols,dtype={'wave':str,'country_code':str},low_memory=False)
rq1waves={'CHARLS':{'1','2','3','4'},'ELSA':{'1','2','3','5','6','7','8','9'},
          'HRS':set(map(str,range(5,15))),'MHAS':{'1','2','3','4','5'},'SHARE':{'1','2','4','5','6','7'}}
rq23waves={'CHARLS':{'1','2','3'},'ELSA':{'2','6','8'},'HRS':set(map(str,range(7,14))),'SHARE':{'1','2','4','5','6','7'}}

def n(mask): return int(mask.sum())
def persons(mask): return int(df.loc[mask,'person_id'].nunique())
age=pd.to_numeric(df.age,errors='coerce').between(60,89)
outsex=df.adl5_limitation_free.isin([0,1])&df.sex_male.isin([0,1])

r1=[]
for study,waves in rq1waves.items():
 start=(df.study==study)&df.wave.isin(waves)
 aged=start&age; complete=aged&outsex
 wt=complete&pd.to_numeric(df.rq1_analysis_weight,errors='coerce').gt(0)
 final=df.eligible_rq1_main.eq(1)&(df.study==study)
 r1.append({'study':study,'waves':','.join(sorted(waves,key=int)),'start':n(start),'excluded_age':n(start)-n(aged),
            'after_age':n(aged),'excluded_outcome_or_sex':n(aged)-n(complete),'after_outcome_sex':n(complete),
            'excluded_weight':n(complete)-n(wt),'after_weight':n(wt),'excluded_share_country_support':n(wt)-n(final),
            'included_observations':n(final),'included_participants':persons(final)})
pd.DataFrame(r1).to_csv(RQ1CSV,index=False,encoding='utf-8-sig')

r23=[]
for study,waves in rq23waves.items():
 start=(df.study==study)&df.wave.isin(waves); aged=start&age; complete=aged&outsex
 final=df.eligible_rq2_main_mi.eq(1)&(df.study==study); cc=df.eligible_rq2_complete_case.eq(1)&(df.study==study)
 r23.append({'study':study,'waves':','.join(sorted(waves,key=int)),'start':n(start),'excluded_age':n(start)-n(aged),
             'after_age':n(aged),'excluded_outcome_or_sex':n(aged)-n(complete),'after_outcome_sex':n(complete),
             'excluded_weight_or_country_support':n(complete)-n(final),'included_mi_observations':n(final),
             'included_mi_participants':persons(final),'complete_case_observations':n(cc),'complete_case_participants':persons(cc)})
pd.DataFrame(r23).to_csv(RQ23CSV,index=False,encoding='utf-8-sig')

mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Helvetica','DejaVu Sans'],
 'svg.fonttype':'none','pdf.fonttype':42,'font.size':6.3})
edge='#222222'; bg='#F4F6F1'; boxfc='#FAFBF8'
def add_box(ax,x,y,w,h,text,lw=.8,fs=5.45):
 ax.add_patch(Rectangle((x,y),w,h,facecolor=boxfc,edgecolor=edge,linewidth=lw))
 ax.text(x+w/2,y+h/2,text,ha='center',va='center',fontsize=fs,linespacing=1.12)
def arrow(ax,a,b): ax.add_patch(FancyArrowPatch(a,b,arrowstyle='-|>',mutation_scale=7,linewidth=.7,color=edge))
def panel_rq1(ax,row,label):
 ax.set_xlim(0,1); ax.set_ylim(0,1); ax.axis('off'); ax.text(.015,.96,label,fontsize=8,fontweight='bold',va='top')
 leftx=.06; rightx=.52; w=.36; rw=.46; h=.12; ys=[.79,.56,.33,.10]
 add_box(ax,leftx,ys[0],w,h,f"{row.start:,} observations\n{row.study}: waves {row.waves}")
 add_box(ax,rightx,ys[0]-.12,rw,h,f"{row.excluded_age:,} excluded:\nage outside 60–89 years",fs=5.25)
 arrow(ax,(leftx+w/2,ys[0]),(leftx+w/2,ys[1]+h)); arrow(ax,(leftx+w/2,ys[0]+.01),(rightx,ys[0]-.06))
 add_box(ax,leftx,ys[1],w,h,f"{row.after_age:,} observations\nage 60–89 years")
 add_box(ax,rightx,ys[1]-.12,rw,h,f"{row.excluded_outcome_or_sex:,} excluded:\nADL5 outcome or sex missing",fs=5.2)
 arrow(ax,(leftx+w/2,ys[1]),(leftx+w/2,ys[2]+h)); arrow(ax,(leftx+w/2,ys[1]+.01),(rightx,ys[1]-.06))
 add_box(ax,leftx,ys[2],w,h,f"{row.after_outcome_sex:,} observations\nADL5 and sex observed")
 extra=row.excluded_weight+row.excluded_share_country_support
 text=f"{row.excluded_weight:,} excluded:\nno positive analysis weight"
 if row.excluded_share_country_support: text+=f"\n{row.excluded_share_country_support:,}: <2 eligible waves"
 add_box(ax,rightx,ys[2]-.12,rw,h,text,fs=5.05)
 arrow(ax,(leftx+w/2,ys[2]),(leftx+w/2,ys[3]+h)); arrow(ax,(leftx+w/2,ys[2]+.01),(rightx,ys[2]-.06))
 add_box(ax,leftx,ys[3],w,h,f"{row.included_observations:,} observations included\n{row.included_participants:,} participants",lw=1.1)

def panel_rq23(ax,row,label):
 ax.set_xlim(0,1); ax.set_ylim(0,1); ax.axis('off'); ax.text(.015,.96,label,fontsize=8,fontweight='bold',va='top')
 leftx=.06; rightx=.54; w=.37; rw=.43; h=.11; ys=[.82,.61,.40,.12]
 add_box(ax,leftx,ys[0],w,h,f"{row.start:,} observations\n{row.study}: waves {row.waves}")
 add_box(ax,rightx,ys[0]-.10,rw,.105,f"{row.excluded_age:,} excluded:\nage outside 60–89 years",fs=5.25)
 arrow(ax,(leftx+w/2,ys[0]),(leftx+w/2,ys[1]+h)); arrow(ax,(leftx+w/2,ys[0]+.008),(rightx,ys[0]-.05))
 add_box(ax,leftx,ys[1],w,h,f"{row.after_age:,} observations\nage 60–89 years")
 add_box(ax,rightx,ys[1]-.10,rw,.105,f"{row.excluded_outcome_or_sex:,} excluded:\nADL5 outcome or sex missing",fs=5.2)
 arrow(ax,(leftx+w/2,ys[1]),(leftx+w/2,ys[2]+h)); arrow(ax,(leftx+w/2,ys[1]+.008),(rightx,ys[1]-.05))
 add_box(ax,leftx,ys[2],w,h,f"{row.after_outcome_sex:,} observations\nADL5 and sex observed")
 add_box(ax,rightx,ys[2]-.10,rw,.105,f"{row.excluded_weight_or_country_support:,} excluded:\nno verified IC weight/wave support",fs=5.15)
 arrow(ax,(leftx+w/2,ys[2]),(leftx+w/2,ys[3]+h)); arrow(ax,(leftx+w/2,ys[2]+.008),(rightx,ys[2]-.05))
 add_box(ax,leftx,ys[3],w,h,f"MI sample\n{row.included_mi_observations:,} observations\n{row.included_mi_participants:,} participants",lw=1.1,fs=5.3)
 add_box(ax,rightx,ys[3],rw,h,f"Complete-case sensitivity\n{row.complete_case_observations:,} observations\n{row.complete_case_participants:,} participants",fs=5.15)
 arrow(ax,(leftx+w,ys[3]+h/2),(rightx,ys[3]+h/2))

rq1=pd.DataFrame(r1)
fig,axes=plt.subplots(2,3,figsize=(183/25.4,128/25.4),facecolor=bg)
for ax in axes.flat: ax.set_facecolor(bg)
for i,row in enumerate(rq1.itertuples(index=False)): panel_rq1(axes.flat[i],row,chr(65+i))
axes.flat[5].axis('off')
fig.suptitle('Supplementary Figure 1 | Sample selection for analyses of later-wave differences',x=.055,y=.995,ha='left',fontsize=8.7,fontweight='bold')
fig.text(.055,.012,'N denotes person-wave observations; n denotes unique participants. ADL5, five core activities of daily living.',fontsize=5.4)
fig.subplots_adjust(left=.045,right=.98,top=.94,bottom=.055,wspace=.12,hspace=.10)
for ext in ('svg','pdf','png'): fig.savefig(ROOT/'outputs'/f'Supplementary_Figure_1_later_wave_sample_flow.{ext}',dpi=600 if ext=='png' else None,bbox_inches='tight')
plt.close(fig)

rq23=pd.DataFrame(r23)
fig,axes=plt.subplots(2,2,figsize=(183/25.4,125/25.4),facecolor=bg)
for i,row in enumerate(rq23.itertuples(index=False)): axes.flat[i].set_facecolor(bg); panel_rq23(axes.flat[i],row,chr(65+i))
fig.suptitle('Supplementary Figure 2 | Sample selection for analyses involving intrinsic capacity',x=.055,y=.995,ha='left',fontsize=8.7,fontweight='bold')
fig.text(.055,.012,'Unadjusted and IC-adjusted wave models and wave-by-IC models use the same MI sample. Observations are person-waves.',fontsize=5.4)
fig.subplots_adjust(left=.045,right=.98,top=.94,bottom=.06,wspace=.10,hspace=.10)
for ext in ('svg','pdf','png'): fig.savefig(ROOT/'outputs'/f'Supplementary_Figure_2_IC_sample_flow.{ext}',dpi=600 if ext=='png' else None,bbox_inches='tight')
plt.close(fig)
print({'rq1_counts':str(RQ1CSV),'rq23_counts':str(RQ23CSV)})
