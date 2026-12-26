# Data requirements and provenance

## Products used

The completed analysis used the following harmonized products, supplemented with parent-study files where required to verify eligibility, construct variables or recover study-specific survey weights:

| Study | Harmonized product | Parent/weight source used where required | Study waves used in the primary analysis |
|---|---|---|---|
| CHARLS | Harmonized CHARLS version D | CHARLS wave-specific public-use files and weights | 1–4 |
| ELSA | Harmonized ELSA version G.3 | ELSA core and nurse files, including wave-specific weights | 1–3 and 5–9; wave 4 excluded by the prespecified wave rule |
| HRS | Harmonized HRS version D | HRS Tracker 2020 and corresponding RAND/HRS wave files | 5–14 |
| MHAS | Harmonized MHAS version C.2 | MHAS public-use files and wave-specific weights | 1–5 |
| SHARE | Harmonized SHARE version F | SHARE Release 9.0.0 public-use and weight files | 1, 2 and 4–7 |

The working copies were obtained in April 2025. File modification dates are not treated as official release dates. Researchers should record the exact download date, provider URL, release notes and licence identifier for their own access.

KLoSA and LASI were assessed during harmonization but were not part of the final primary comparisons: KLoSA did not provide a comparable five-item basic-ADL outcome for this estimand, and LASI contributed only one eligible wave and therefore could not identify a within-population historical contrast.

## Expected local layout

Set `HARMONIZED_CSV_DIR` to a directory containing the study-level harmonized CSV files:

```text
charls.csv
elsa.csv
hrs.csv
klosa.csv
lasi.csv
mhas.csv
share.csv
```

Set `ELSA_RAW_DIR` to the authorized ELSA raw-data directory used by the nurse-weight extraction and wave-specific weight code. Other study-specific weight files are expected in local, non-distributed directories under `work/*_weight_audit/`, preserving the relative names referenced in `build_weight_harmonized.py`.

## Data access

The repository does not grant access to any study data. Data must be requested from the official providers:

- CHARLS: National School of Development, Peking University.
- ELSA: UK Data Service.
- HRS: Health and Retirement Study data portal.
- MHAS: Mexican Health and Aging Study data portal.
- SHARE: SHARE Research Data Center.
- Harmonized products: originating study or Gateway to Global Aging Data, as applicable.

## Non-redistribution rule

Do not commit or archive respondent-level data, row-level derived datasets, multiple-imputation objects, fitted models containing participant records, study codebooks supplied under licence or local access credentials. Aggregate source data supplied with this repository are non-identifiable and are intended only to reproduce the manuscript figures.
