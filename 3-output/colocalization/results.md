# Results: colocalization in the MR-PheWAS

## Answer

H4 exceeded H3 in 24 of 141 tests. One test had H4 > 0.80: GLP1R expression and H02, other disorders of eyelid, in both sexes (H4 = 0.81, MR p = 0.018).

| Exposure | Population | Tests | Passed (H4 > H3) |
|---|---|---|---|
| GLP1R expression | Both sexes | 31 | 7 |
| GLP1R expression | Female | 22 | 5 |
| GLP1R expression | Male | 16 | 2 |
| BMI at the GLP1R locus | Both sexes | 30 | 1 |
| CETP protein concentration | Both sexes | 42 | 9 |

## Findings reported in the paper

| Exposure | Disease | Population | H1 | H3 | H4 | Result | Passes when p12 is above | Robustness checks passed |
|---|---|---|---|---|---|---|---|---|
| GLP1R expression | E10 Type 1 diabetes | Both sexes | 0.24 | 0.07 | 0.69 | Pass | 1.1 × 10⁻⁶ | 8 / 8 |
| GLP1R expression | M15 Polyarthrosis | Both sexes | 0.50 | 0.18 | 0.31 | Pass | 5.9 × 10⁻⁶ | 8 / 8 |
| GLP1R expression | E11 Type 2 diabetes (positive control) | Both sexes | 0.59 | 0.23 | 0.18 | Fail | 1.3 × 10⁻⁵ | 7 / 8 |
| GLP1R expression | C79 Secondary malignant neoplasm of other sites | Female | 0.56 | 0.32 | 0.13 | Fail | 2.5 × 10⁻⁵ | 7 / 8 |
| CETP protein concentration | I20 Angina pectoris | Both sexes | 0.31 | 0.03 | 0.66 | Pass | 4.8 × 10⁻⁷ | 8 / 8 |

H0 and H2 are below 0.001 in each row. The analysis used p12 = 1 × 10⁻⁵.

## Figures

`<disease>-coloc_sensitivity`: prior and posterior probabilities of the five hypotheses across p12, with the association signals of both traits, for M15, E10, C79 and I20.

## What the results do not show

- **A pass is not strong evidence for a shared variant.** H4 is above 0.5 in 8 of the 24 tests that pass.
- **A fail is not proof of confounding by LD.** H1, a causal variant for the exposure only, has the highest posterior in 126 of 141 tests, because most disease signals at the two loci are weak.
- **More than one causal variant per trait.** coloc.abf does not model it.
