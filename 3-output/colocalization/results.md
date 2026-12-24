# Results: colocalization in the MR-PheWAS

## Answer

H4 exceeded H3 in 21 of 152 tests. No test had H4 > 0.80; the highest H4 was 0.68.

| Exposure | Population | Tests | Passed (H4 > H3) |
|---|---|---|---|
| GLP1R expression | Both sexes | 32 | 5 |
| GLP1R expression | Female | 30 | 5 |
| GLP1R expression | Male | 18 | 1 |
| BMI at the GLP1R locus | Both sexes | 30 | 1 |
| CETP protein concentration | Both sexes | 42 | 9 |

## Findings reported in the paper

| Exposure | Disease | Population | H1 | H3 | H4 | Result | Passes when p12 is above | Robustness checks passed |
|---|---|---|---|---|---|---|---|---|
| GLP1R expression | E10 Type 1 diabetes | Both sexes | 0.24 | 0.08 | 0.68 | Pass | 1.1 × 10⁻⁶ | 7 / 8 |
| GLP1R expression | M15 Polyarthrosis | Both sexes | 0.50 | 0.19 | 0.31 | Pass | 6.0 × 10⁻⁶ | 7 / 8 |
| GLP1R expression | E11 Type 2 diabetes (positive control) | Both sexes | 0.59 | 0.23 | 0.18 | Fail | 1.3 × 10⁻⁵ | 7 / 8 |
| GLP1R expression | N84 Polyp of female genital tract | Both sexes | 0.78 | 0.20 | 0.02 | Fail | 9.6 × 10⁻⁵ | 7 / 8 |
| GLP1R expression | C79 Secondary malignant neoplasm of other sites | Female | 0.55 | 0.32 | 0.12 | Fail | 2.6 × 10⁻⁵ | 7 / 8 |
| GLP1R expression | I31 Other diseases of pericardium | Female | 0.63 | 0.29 | 0.08 | Fail | 3.6 × 10⁻⁵ | 7 / 8 |
| CETP protein concentration | I20 Angina pectoris | Both sexes | 0.31 | 0.03 | 0.66 | Pass | 4.8 × 10⁻⁷ | 8 / 8 |

H0 and H2 are below 0.001 in each row. The analysis used p12 = 1 × 10⁻⁵.

## Figures

`<disease>-coloc_sensitivity`: prior and posterior probabilities of the five hypotheses across p12, with the association signals of both traits, for M15, E10, N84, C79, I31 and I20.

## What the results do not show

- **A pass is not strong evidence for a shared variant.** H4 is above 0.5 in 5 of the 21 tests that pass.
- **A fail is not proof of confounding by LD.** H1, a causal variant for the exposure only, has the highest posterior in 138 of 152 tests, because most disease signals at the two loci are weak.
- **More than one causal variant per trait.** coloc.abf does not model it.
