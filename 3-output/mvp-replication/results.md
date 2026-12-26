# Results: replication of the effect of GLP1R expression on polyarthrosis in the Million Veteran Program

## Answer

Both estimates have the direction of the UK Biobank finding: higher GLP1R expression, higher risk. The effect on osteoarthritis of more than one site is not significant (p = 0.24), and the effect on localized osteoarthritis is nominally significant (p = 0.02). The results are suggestive and not a clear replication.

## MR estimates

Per SD higher GLP1R expression, IVW with three SNPs.

| Phenotype | Phecode | Cases | Controls | β (SE) | Odds ratio (95% CI) | p |
|---|---|---|---|---|---|---|
| Osteoarthritis, more than one site | 740.3 | 4,911 | 438,966 | 0.233 (0.197) | 1.26 (0.86, 1.86) | 0.24 |
| Osteoarthritis, localized | 740.1 | 108,659 | 293,849 | 0.135 (0.058) | 1.14 (1.02, 1.28) | 0.02 |

## Effects of the instruments

Per copy of the effect allele: SD of expression, and log odds of each phenotype.

| SNP | Effect allele | Expression, β (SE) | 740.3, β (SE) | 740.1, β (SE) |
|---|---|---|---|---|
| rs9283907 | A | 0.1013 (0.0115) | 0.0431 (0.0305) | 0.0030 (0.0084) |
| rs1018437 | C | -0.0608 (0.0083) | -0.0129 (0.0211) | -0.0109 (0.0050) |
| rs10305420 | T | 0.0548 (0.0086) | -0.0040 (0.0217) | 0.0120 (0.0053) |

## Figure

- `mvp-m15-forest`: odds ratios of the two phenotypes with 95% confidence intervals.

## What the results do not show

- **The size of the discovery effect.** Both estimates are smaller than the estimate for polyarthrosis in UK Biobank.
- **Absence of an effect on osteoarthritis of more than one site.** With 4,911 cases, the GWAS has low power to detect small effects, and the interval reaches from 0.86 to 1.86.
- **Two independent replications.** Both GWAS come from one cohort.
- **The effect of a drug.** The estimates reflect lifelong genetic differences, not a dose.
