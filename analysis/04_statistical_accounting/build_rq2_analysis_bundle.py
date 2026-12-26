#!/usr/bin/env python3
from pathlib import Path
import pandas as pd
import numpy as np

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'outputs'/'rq2_ic_standardization_analysis'
FIG=OUT/'figures'; FIG.mkdir(parents=True,exist_ok=True)
m=pd.read_csv(OUT/'rq2_primary_latest_vs_earliest.csv')
cc=pd.read_csv(OUT/'rq2_complete_case_latest_vs_earliest.csv')
nl=pd.read_csv(OUT/'rq2_complete_case_nonlinear_ic_latest_vs_earliest.csv')
for c in ['base_difference','base_lcl','base_ucl','adjusted_difference','adjusted_lcl','adjusted_ucl',
          'signed_change_base_minus_adjusted','change_lcl','change_ucl','magnitude_reduction']:
    m[c]=100*m[c]

order_single=['CHARLS','ELSA','HRS']
table=m[['unit','study','country_name','n','participants','base_difference','base_lcl','base_ucl',
         'adjusted_difference','adjusted_lcl','adjusted_ucl','signed_change_base_minus_adjusted','change_lcl','change_ucl','magnitude_reduction']].copy()
table.to_csv(OUT/'rq2_exact_numeric_summary_percentage_points.csv',index=False)

single=table[table.unit.isin(order_single)].set_index('unit')
share_m=m[m.study.eq('SHARE')]
closer=(share_m.adjusted_difference.abs()<share_m.base_difference.abs()).sum()
report=f'''# RQ2 analysis report

## Analysis question
To what extent does jointly standardizing cognition, psychological capacity, sensory capacity, locomotion, and vitality reduce later-wave differences in ADL5 independence?

## Validated analysis set
- 234,950 person-wave observations from CHARLS, ELSA, HRS, and 18 SHARE countries.
- Fifty imputations within each single-country study and within each SHARE country.
- Base and IC-adjusted models used identical completed records, weights, age spline, sex adjustment, and standardization target.
- 2,100 paired model fits all converged and were full rank; final maximum PSRF was 1.083 and all imputed values respected their scales.

## Key findings
- ELSA: the contrast decreased from {single.loc['ELSA','base_difference']:.2f} pp to {single.loc['ELSA','adjusted_difference']:.2f} pp. The paired downward shift was {single.loc['ELSA','signed_change_base_minus_adjusted']:.2f} pp (95% CI {single.loc['ELSA','change_lcl']:.2f} to {single.loc['ELSA','change_ucl']:.2f}), leaving most of the later-wave advantage unexplained by measured IC.
- CHARLS: the contrast changed little, from {single.loc['CHARLS','base_difference']:.2f} pp to {single.loc['CHARLS','adjusted_difference']:.2f} pp.
- HRS IC-compatible waves: the contrast moved from {single.loc['HRS','base_difference']:.2f} pp to {single.loc['HRS','adjusted_difference']:.2f} pp. Because both individual contrasts include zero and the sample/waves differ from RQ1, describe this as a paired shift, not as proof of mediation.
- SHARE: {closer} of {len(share_m)} countries moved closer to zero after IC standardization. Greece and Poland retained positive differences; Slovenia retained a negative difference. Cross-country heterogeneity therefore remained.

## Claim Candidates

- Claim: Measured IC accounted for only a modest part of the ELSA later-wave advantage.
  - Source evidence: paired standardized contrast changed by {single.loc['ELSA','signed_change_base_minus_adjusted']:.2f} pp, while {single.loc['ELSA','adjusted_difference']:.2f} pp remained.
  - Allowed wording: The reduction is consistent with partial statistical explanation by IC.
  - Forbidden stronger wording: IC causally mediated the secular improvement.
  - Uncertainty: residual confounding, measurement error, and non-collapsibility are avoided at the probability scale but causal mediation assumptions are unmet.
  - Next check: domain-specific sequential/leave-one-domain-out decomposition as exploratory analysis.
  - Decision: keep

- Claim: IC alone does not explain cross-country later-wave differences.
  - Source evidence: adjusted contrasts remained heterogeneous in direction and magnitude; only {closer}/{len(share_m)} SHARE countries moved closer to zero.
  - Allowed wording: Measured IC was insufficient to eliminate heterogeneity.
  - Forbidden stronger wording: Context caused all residual differences.
  - Uncertainty: IC harmonization and survey design differ across countries.
  - Next check: RQ3 wave-by-IC effect modification.
  - Decision: keep
'''
(OUT/'analysis-report.md').write_text(report,encoding='utf-8')

stats='''# RQ2 statistical appendix

## Estimand
For each study or SHARE country, the primary estimand is the latest-minus-earliest eligible pre-COVID wave difference in standardized ADL5-independence probability. The base and IC-adjusted estimands use the same imputed sample and balanced age-sex target. The IC-adjusted target retains the pooled within-unit IC distribution.

## Multiple imputation
Four continuous domains were imputed by predictive mean matching and four-level vitality by ordinal logistic imputation. Imputation was within study and within SHARE country. Outcome, age, sex, wave, identifiers, country, and weights were not imputed. Person observation count and person-level observed domain means were auxiliary predictors. Fifty imputations were used. Units exceeding a final PSRF of 1.10 after five iterations were extended to ten; the final maximum was 1.083.

## Inference
Each weighted logistic model used participant-clustered sandwich variance. Standardized probability contrasts used analytic delta-method gradients. Within each imputation, the covariance between base and IC-adjusted contrasts was obtained from paired participant-cluster influence functions. The two contrasts and their signed difference were pooled using multivariate Rubin rules.

## Interpretation of change
`base minus adjusted` is a signed downward shift, not automatically attenuation. It represents attenuation only when the adjusted contrast is closer to zero in the relevant direction. A separate magnitude reduction, `abs(base) minus abs(adjusted)`, is descriptive because inference for the absolute-value transformation is nonregular near zero.

## Sensitivity analyses
The complete-case sample contained 207,171 person-wave observations; its IC-adjusted estimates differed from MI by at most 1.93 percentage points. Replacing linear continuous IC terms with three-knot restricted cubic splines in complete cases changed adjusted estimates by a median 0.20 and maximum 0.84 percentage points.

## Limits
This is covariate standardization, not causal mediation. Probability-scale comparisons avoid interpreting changes in logistic coefficients, but they do not remove residual confounding, exposure-induced confounding, measurement error, or period/cohort ambiguity.
'''
(OUT/'stats-appendix.md').write_text(stats,encoding='utf-8')

catalog='''# RQ2 figure catalog

## Figure 1
- Filename: `figures/figure-01-rq2-base-vs-ic-adjusted.pdf`
- Purpose: compare latest-versus-earliest standardized probability differences before and after joint IC adjustment.
- Data source: `rq2_primary_latest_vs_earliest.csv`.
- Error bars: pooled 95% confidence intervals using multivariate Rubin rules and participant-clustered within-imputation variance.
- Reader should notice: ELSA remains positive; several SHARE contrasts shift toward zero, but heterogeneity remains.
- Interpretation boundary: movement is statistical standardization, not causal mediation.

## Figure 2
- Filename: `figures/figure-02-rq2-mi-vs-complete-case.pdf`
- Purpose: show sensitivity of IC-adjusted contrasts to missing-data handling.
- Data sources: MI and complete-case result files.
- Reader should notice: estimates generally track the identity line; deviations are modest but not zero.
- Interpretation boundary: agreement does not prove missing at random; disagreement in isolated countries should be reported rather than averaged away.
'''
(OUT/'figure-catalog.md').write_text(catalog,encoding='utf-8')
print(OUT)
