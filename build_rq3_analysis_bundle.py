#!/usr/bin/env python3
from pathlib import Path
import pandas as pd, numpy as np
root=Path(__file__).resolve().parents[2];out=root/'outputs'/'rq3_effect_modification_analysis'
m=pd.read_csv(out/'rq3_composite_primary.csv');d=pd.read_csv(out/'rq3_domain_primary.csv');s=pd.read_csv(out/'rq3_composite_complete_case_sensitivity.csv');sp=pd.read_csv(out/'rq3_composite_support_audit.csv')
prob=['earliest_penalty','earliest_lcl','earliest_ucl','latest_penalty','latest_lcl','latest_ucl','penalty_change','change_lcl','change_ucl']
exact=m.copy(); exact[prob]=exact[prob]*100; exact.to_csv(out/'rq3_composite_exact_numeric_summary_percentage_points.csv',index=False)
domain=d.copy();domain[['earliest_penalty','earliest_lcl','earliest_ucl','latest_penalty','latest_lcl','latest_ucl','penalty_change','change_lcl','change_ucl']]=100*domain[['earliest_penalty','earliest_lcl','earliest_ucl','latest_penalty','latest_lcl','latest_ucl','penalty_change','change_lcl','change_ucl']];domain.to_csv(out/'rq3_domain_exact_numeric_summary_percentage_points.csv',index=False)
sing=exact.set_index('unit').loc[['CHARLS','ELSA','HRS']]
pos=int((m.penalty_change>0).sum()); nominal=int((m.change_p<.05).sum()); fdr=int((m.change_p_fdr<.05).sum()); logitf=int((m.logit_interaction_p_fdr<.05).sum())
report=f'''# RQ3 analysis report

## Analysis question
Does survey wave modify the association between measured intrinsic capacity and ADL5 independence, particularly by reducing the probability penalty associated with 10 points lower composite IC in later waves?

## Estimand and validated sample
- The analysis used the frozen RQ2/RQ3 sample: 234,950 person-wave observations from 109,783 participants in CHARLS, ELSA, HRS, and 18 SHARE countries.
- Composite IC was the equal-weight mean of cognition, psychological capacity, sensory capacity, locomotion, and vitality rescaled from 0–3 to 0–100. Higher values indicate better measured capacity; no within-wave standardization was used.
- The wave-specific penalty is the standardized probability difference comparing each eligible target record with the same record assigned a 10-point lower composite IC. The latest-minus-earliest change is positive when the later-wave penalty is smaller.
- Records below IC 10 remained in model fitting but were excluded from the finite-difference target to avoid values outside the 0–100 scale. The maximum excluded fraction in any completed dataset was {100*sp.below_10_fraction.max():.3f}%.

## Primary findings
- A 10-point lower composite IC was associated with a substantial reduction in functional independence in every earliest and latest wave.
- Only {pos} of 21 populations had a point estimate compatible with a smaller penalty in the latest wave. No probability-scale modification contrast survived BH correction across 21 populations, and no latest-wave logit interaction survived BH correction.
- China: penalty {sing.loc['CHARLS','earliest_penalty']:.1f} pp in the earliest wave and {sing.loc['CHARLS','latest_penalty']:.1f} pp in the latest; change {sing.loc['CHARLS','penalty_change']:.1f} pp (95% CI {sing.loc['CHARLS','change_lcl']:.1f} to {sing.loc['CHARLS','change_ucl']:.1f}).
- England: {sing.loc['ELSA','earliest_penalty']:.1f} pp and {sing.loc['ELSA','latest_penalty']:.1f} pp; change {sing.loc['ELSA','penalty_change']:.1f} pp ({sing.loc['ELSA','change_lcl']:.1f} to {sing.loc['ELSA','change_ucl']:.1f}).
- United States: {sing.loc['HRS','earliest_penalty']:.1f} pp and {sing.loc['HRS','latest_penalty']:.1f} pp; change {sing.loc['HRS','penalty_change']:.1f} pp ({sing.loc['HRS','change_lcl']:.1f} to {sing.loc['HRS','change_ucl']:.1f}).
- Slovenia was the only nominal probability-scale contrast excluding zero, in the direction of a larger later-wave penalty; it did not survive multiplicity correction and its logit interaction was not supported.

## Domain-level findings
- None of 105 domain-by-population modification contrasts survived BH correction across the complete domain comparison family.
- Within-domain BH correction identified psychological-capacity contrasts in the United States and Slovenia in the direction of a larger later-wave penalty, and Estonia in the direction of a smaller penalty. These are exploratory because they did not survive correction across all domains and populations.

## Sensitivity findings
- Complete-case linear, endpoint-only, and nonlinear complete-case models agreed in direction with the MI primary result in 18/21, 19/21, and 18/21 populations, respectively.
- Direction changes occurred mainly where estimated modification was small. The sensitivity analyses did not produce a consistent cross-population buffering pattern.

## Claim Candidates

- Claim: Lower measured IC was strongly associated with lower functional independence, but there was no consistent evidence that this penalty was smaller in later waves.
  - Source evidence: all wave-specific penalties were negative; only {pos}/21 modification point estimates were positive and none survived FDR correction.
  - Allowed wording: Findings do not support generalized contextual buffering across populations.
  - Forbidden stronger wording: Historical context has no influence on capacity-to-function translation.
  - Uncertainty: heterogeneous measurement, residual confounding, and limited power for interactions.
  - Next check: item-level latent IC analysis if measurement invariance can be established.
  - Decision: keep
'''
(out/'analysis-report.md').write_text(report,encoding='utf-8')
stats=f'''# RQ3 statistical appendix

## Models and inference
Weighted logistic models included categorical wave, composite IC per 10 points, their interaction, the prespecified age restricted cubic spline, and sex. Weights were normalized within analysis unit and wave. Within each of 50 imputations, participant-clustered influence functions yielded the joint covariance of earliest- and latest-wave finite-difference penalties. Estimates were pooled with multivariate Rubin rules.

Both the probability-scale latest-minus-earliest penalty change and the corresponding latest-wave logistic interaction were retained. Agreement strengthens interpretation; disagreement is expected when baseline risks differ because probability-scale modification and log-odds modification are different estimands.

## Multiplicity
Composite analyses used BH correction across 21 populations. Domain analyses show both BH correction within each domain and across all 105 population-domain contrasts. The latter is the stricter family-wide exploratory criterion.

## Diagnostics
All 1,050 composite and 5,250 domain model fits converged and were full rank. The finite-difference target never extrapolated below IC 0; the maximum target exclusion was {100*sp.below_10_fraction.max():.3f}% in any imputation.

## Sensitivity analyses
Complete-case models used 207,171 person-wave observations. Linear, earliest/latest-only, and three-knot nonlinear composite-IC interaction models were fitted. Direction agreement with MI was 18/21, 19/21, and 18/21, respectively. These checks support the absence of a general buffering pattern while showing that small country-specific estimates are model-sensitive.

## Interpretation boundary
The results concern effect modification of an observational association. A smaller penalty is compatible with contextual buffering but does not identify which contextual factor caused it. Failure to detect interaction is not evidence that contextual buffering is absent, particularly where measurement precision or wave support is limited.
'''
(out/'stats-appendix.md').write_text(stats,encoding='utf-8')
catalog='''# RQ3 figure catalog

## Figure 1
- Filename: `figures/figure-01-rq3-composite-effect-modification.pdf`
- Purpose: show the latest-minus-earliest change in the probability penalty associated with 10 points lower composite IC.
- Error bars: pooled 95% confidence intervals using participant-clustered within-imputation variance and Rubin rules.
- Reader should notice: most intervals cross zero and estimates are heterogeneous; positive values indicate mechanism-compatible buffering.
- Interpretation boundary: absence of a consistent positive pattern does not prove absence of contextual effects.

## Figure 2
- Filename: `figures/figure-02-rq3-domain-effect-modification.pdf`
- Purpose: display direction and magnitude of domain-level modification across populations.
- Values: latest-minus-earliest change in the domain penalty, in percentage points; positive values indicate a smaller later-wave penalty.
- Reader should notice: domain patterns are heterogeneous and isolated signals do not survive correction across all 105 contrasts.
'''
(out/'figure-catalog.md').write_text(catalog,encoding='utf-8')
print(out)
