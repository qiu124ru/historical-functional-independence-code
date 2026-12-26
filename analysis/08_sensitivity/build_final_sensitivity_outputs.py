from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'outputs'; ANA=OUT/'final_sensitivity_analysis'; ANA.mkdir(exist_ok=True)
RQ1=OUT/'rq1_phenomenon_analysis'; RQ2=OUT/'rq2_ic_standardization_analysis'; RQ3=OUT/'rq3_effect_modification_analysis'

sample=pd.read_csv(RQ1/'sensitivity'/'sample_sensitivity_latest_vs_earliest.csv')
primary=sample[sample.analysis=='primary'][['unit','study','country_name','difference','lcl','ucl']].rename(columns={'difference':'primary','lcl':'primary_lcl','ucl':'primary_ucl'})
wide=primary.copy()
for mode,label in [('expanded_50_89','age_50_89'),('covid_inclusive','all_covid_affected_waves')]:
    g=sample[sample.analysis==mode][['unit','difference','lcl','ucl']].rename(columns={'difference':label,'lcl':label+'_lcl','ucl':label+'_ucl'})
    wide=wide.merge(g,on='unit',how='left')
new=pd.read_csv(ANA/'new_required_sensitivity_results.csv')
date=new[new.analysis=='exclude_post_march_2020_records'][['unit','difference','lcl','ucl']].rename(columns={'difference':'exclude_post_march_2020','lcl':'exclude_post_march_2020_lcl','ucl':'exclude_post_march_2020_ucl'})
wide=wide.merge(date,on='unit',how='left')
for c in [x for x in wide.columns if x not in ['unit','study','country_name']]:wide[c]=100*wide[c]
wide.to_csv(ANA/'rq1_sample_definition_sensitivity_pp.csv',index=False)

hrs=sample[(sample.unit=='HRS') & sample.analysis.isin(['primary','expanded_50_89','covid_inclusive','hrs_combined_residence'])][['analysis','n','participants','difference','lcl','ucl']]
hrs2=new[new.analysis=='HRS_exclude_proxy_interviews'][['analysis','n','participants','difference','lcl','ucl']]
hrs=pd.concat([hrs,hrs2],ignore_index=True);hrs[['difference','lcl','ucl']]*=100;hrs.to_csv(ANA/'hrs_target_population_sensitivity_pp.csv',index=False)

r2=pd.read_csv(RQ2/'rq2_primary_latest_vs_earliest.csv')[['unit','study','country_name','adjusted_difference','adjusted_lcl','adjusted_ucl']].rename(columns=lambda c:'mi_'+c if c.startswith('adjusted') else c)
for f,prefix in [('rq2_complete_case_latest_vs_earliest.csv','cc_linear'),('rq2_complete_case_nonlinear_ic_latest_vs_earliest.csv','cc_nonlinear')]:
    g=pd.read_csv(RQ2/f)[['unit','adjusted_difference','adjusted_lcl','adjusted_ucl']].rename(columns=lambda c:prefix+'_'+c if c!='unit' else c);r2=r2.merge(g,on='unit')
for c in [x for x in r2 if 'adjusted' in x]:r2[c]*=100
r2.to_csv(ANA/'rq2_sensitivity_comparison_pp.csv',index=False)

r3=pd.read_csv(RQ3/'rq3_composite_primary.csv')[['unit','study','country_name','penalty_change','change_lcl','change_ucl']].rename(columns={'penalty_change':'mi_change','change_lcl':'mi_lcl','change_ucl':'mi_ucl'})
c3=pd.read_csv(RQ3/'rq3_composite_complete_case_sensitivity.csv')
for mode in ['linear','endpoints','nonlinear']:
    g=c3[c3['mode']==mode][['unit','penalty_change','change_lcl','change_ucl']].rename(columns={'penalty_change':mode+'_change','change_lcl':mode+'_lcl','change_ucl':mode+'_ucl'});r3=r3.merge(g,on='unit')
r3_numeric=['mi_change','mi_lcl','mi_ucl','linear_change','linear_lcl','linear_ucl','endpoints_change','endpoints_lcl','endpoints_ucl','nonlinear_change','nonlinear_lcl','nonlinear_ucl']
r3[r3_numeric]=r3[r3_numeric].mul(100)
r3.to_csv(ANA/'rq3_sensitivity_comparison_pp.csv',index=False)

rows=[
['RQ1','Age range','60–89 years','50–89 years','21/22 population directions agreed; maximum absolute change 2.62 pp','Unchanged'],
['RQ1','Pandemic period','Pre-COVID waves','Include entire COVID-affected waves','17/22 directions agreed; China became negative when 2020 was included','Pre-COVID conclusion retained; pandemic estimates are distinct'],
['RQ1','Pandemic interview timing','Exclude affected waves','Retain pre-March 2020 records within mixed waves','19/22 primary-population directions agreed; heterogeneity persisted','Unchanged'],
['RQ1','HRS target population','Community residents','Community plus nursing-home residents','US difference +1.40 to +2.09 pp','Small US advantage remained model dependent'],
['RQ1','Proxy interviews','Proxies retained','Exclude HRS proxies','US difference +1.40 to +0.58 pp and CI crossed zero','Reinforced model-dependent US interpretation'],
['RQ1','Age function','Four-knot restricted cubic spline','Three-knot spline, linear, quadratic, and 5-year groups','22/22 directions agreed; maximum change 0.38 pp','Unchanged'],
['RQ1','Age-by-wave heterogeneity','Common age function by wave','Wave-by-age interaction','0/22 tests survived BH correction','Unchanged'],
['RQ1','Standardization target','Balanced ages 60–89 and sex','Pooled and population empirical targets','22/22 directions agreed','Unchanged'],
['RQ1','Repeated-observation model','Marginal model with participant-cluster covariance','Exchangeable GEE and random-intercept model','England improvement and Mexico decline persisted; China and US were model sensitive','Heterogeneity conclusion strengthened'],
['RQ1','Survey variance','Participant-cluster robust covariance','Available SHARE design-based variance','Point estimates identical; 6 versus 7 intervals excluded zero','Unchanged'],
['RQ2','Missing IC data','50-fold multiple imputation','Complete cases','19/21 adjusted-contrast directions agreed; maximum difference 1.93 pp','Unchanged'],
['RQ2','IC functional form','Linear continuous domain scores','Restricted cubic splines in complete cases','21/21 adjusted-contrast directions agreed; maximum difference 0.84 pp','Unchanged'],
['RQ3','Sample and model form','MI linear composite IC interaction','Complete-case linear, endpoints-only, and nonlinear models','Direction agreement 18/21, 19/21, and 18/21','No generalized buffering remained'],
['RQ3','Low-capacity nonlinearity','Average 10-point IC penalty change','Nonlinear MI curves and local 10-point contrasts','No joint or local contrast survived prespecified FDR correction','No hidden generalized low-capacity buffering'],
['Cross-study synthesis','SHARE dependence','Populations entered separately','SHARE first summarized as one framework','RQ1 PI still crossed both directions; RQ3 summary remained compatible with no buffering','Unchanged'],
['Secondary severity','Count model link','Poisson log link','Gaussian identity link','22/22 directions agreed','Unchanged'],
['Additional explanation','Missing education and partner status','Multiple imputation','Complete cases','22/22 joint-model directions agreed; maximum difference 0.41 pp','Unchanged'],
]
matrix=pd.DataFrame(rows,columns=['section','decision_tested','primary_specification','sensitivity_specification','result','impact_on_conclusion'])
matrix.to_csv(ANA/'sensitivity_analysis_matrix.csv',index=False)

notrun=pd.DataFrame([
['Age 90 years or older','Changes the target population; sparse support and age top-coding threaten comparability','Not required after the prespecified 50–89 extension'],
['Longitudinal survey weights','Unavailable or partial across most cohorts and target continuing respondents, not repeated cross-sectional populations','Not a same-estimand robustness check'],
['Latent-variable IC','Item-level cross-wave measurement invariance has not been established','Cannot be defensibly estimated from five domain summaries'],
['IADL5 or ADL plus IADL','MHAS lacks harmonized IADL5 and item content differs more across studies','Retained as a future secondary outcome, not an ADL5 sensitivity replacement'],
],columns=['candidate','reason_not_run','decision'])
notrun.to_csv(ANA/'sensitivity_not_run_audit.csv',index=False)

(ANA/'analysis-report.md').write_text('''# Final sensitivity analysis report

## Question
Do the principal conclusions for later-wave functional independence, intrinsic-capacity standardization, and wave-by-capacity effect modification depend on prespecified sample, modelling, missing-data, or variance choices?

## Evidence summary
The audit recovered all previously completed RQ1–RQ3 sensitivity outputs and added two prespecified checks that were supported by the harmonized data: exclusion of individual interviews conducted from March 2020 onward while retaining earlier records from mixed waves, and exclusion of HRS proxy interviews. No analysis produced evidence of universal later-wave improvement or generalized later-wave buffering. England's improvement and Mexico's decline were the most stable RQ1 study-level patterns. China lacked stable improvement, and the small United States advantage remained model and sample dependent. RQ2 remained consistent with partial, population-specific statistical accounting by measured IC rather than complete explanation. RQ3 remained inconsistent with generalized contextual buffering, including in nonlinear low-capacity ranges.

## Newly completed checks
The record-date COVID analysis retained 474,545 person-wave observations from 162,204 participants across 24 eligible populations. Among the 22 populations in the primary analysis, 19 directions agreed with the pre-COVID primary analysis; differences reflected the addition of later SHARE wave 8 records and did not remove cross-population heterogeneity. Excluding 7,758 HRS proxy observations reduced the US contrast from +1.40 pp to +0.58 pp and moved its confidence interval across zero.

## Claim candidates
- Claim: The main conclusions were robust to prespecified alternative sample and modelling choices.
  - Allowed wording: Sensitivity analyses did not alter the conclusions of heterogeneous historical change, incomplete IC accounting, and no generalized buffering.
  - Forbidden stronger wording: Every population estimate was invariant across analyses.
  - Uncertainty: Several small population-specific contrasts changed direction or precision, especially in the United States and around COVID-affected periods.
  - Decision: keep.
''')
(ANA/'stats-appendix.md').write_text('''# Final sensitivity analysis statistical appendix

All sensitivity estimates retained the probability-scale estimands used in their source analysis unless explicitly identified as a different correlation or target-population estimand. Direction agreement was calculated from paired population point estimates and is descriptive; it is not a statistical test. Confidence-interval changes were not treated as contradictory when point estimates remained small and compatible with zero. The conclusion-level audit evaluated whether a sensitivity result reversed the prespecified interpretation for RQ1, RQ2, or RQ3.

The newly fitted RQ1 models used survey weights normalized within population-wave, categorical wave, the prespecified age spline and sex, and participant-cluster robust covariance. The record-date analysis excluded records flagged as interviewed from March 2020 onward but retained earlier records from mixed survey waves. The proxy analysis was limited to HRS because MHAS had no proxy interviews in the RQ1 analytic sample and the other studies lacked comparable proxy indicators.

Candidate analyses not run are recorded in `sensitivity_not_run_audit.csv`. They were excluded because they changed the estimand, lacked cross-cohort support, or failed a necessary measurement-validity prerequisite—not because their results were unfavorable.
''')
(ANA/'figure-catalog.md').write_text('''# Final sensitivity analysis figure catalog

No new figure was created. A compact conclusion-level summary table is the primary display because the sensitivity checks span different estimands and scales; combining them in one quantitative plot would imply comparability that the design does not support. Exact population-level estimates are supplied in separate CSV tables and the source RQ-specific figures remain unchanged.
''')
print('created final sensitivity audit outputs')
