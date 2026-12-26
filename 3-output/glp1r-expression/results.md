# Results: MR-PheWAS of GLP1R expression

## Answer

In both sexes, genetically proxied higher GLP1R expression is associated with a higher risk of polyarthrosis and with a lower risk of type 2 diabetes, the positive control, and of type 1 diabetes. In women it is associated with a lower risk of secondary malignant neoplasm of other sites. No disease has q < 0.05 in men. There is no evidence in any group that age-related diseases are affected differently from other diseases (p = 0.30 to 0.67).

## Diseases tested

| | Both sexes | Women | Men |
|---|---|---|---|
| Diseases (age-related / other) | 396 (224 / 172) | 345 (170 / 175) | 304 (210 / 94) |
| p < 0.05 | 30 | 21 | 15 |
| At least 6 checks passed (age-related / other) | 109 (60 / 49) | 216 (104 / 112) | 189 (135 / 54) |
| q < 0.05 | 3 | 1 | 0 |

## Findings

Effect per SD higher GLP1R expression, for diseases with q < 0.05.

| Disease | Group | Cases | Effect (95% CI) | p | q | Checks passed | H1 / H3 / H4 |
|---|---|---|---|---|---|---|---|
| M15 Polyarthrosis | Both sexes | 5,570 | OR 2.14 (1.50, 3.04) | 2.5 × 10⁻⁵ | 0.003 | 8 / 8 | 0.50 / 0.18 / 0.31 |
| E11 Type 2 diabetes (positive control) | Both sexes | 22,634 | OR 0.69 (0.57, 0.84) | 1.4 × 10⁻⁴ | 0.007 | 7 / 8 | 0.59 / 0.23 / 0.18 |
| E10 Type 1 diabetes | Both sexes | 3,246 | OR 0.42 (0.27, 0.67) | 2.5 × 10⁻⁴ | 0.009 | 8 / 8 | 0.24 / 0.07 / 0.69 |
| C79 Secondary malignant neoplasm of other sites | Women | 598 | -0.65 percentage points (-1.00, -0.30) | 2.3 × 10⁻⁴ | 0.049 | 7 / 8 | 0.56 / 0.32 / 0.13 |

- **Size of the effects.** Between the 15th and the 85th percentile of expression (2 SD), the odds ratio in both sexes is 4.56 (2.25, 9.25) for polyarthrosis, 0.48 (0.33, 0.70) for type 2 diabetes and 0.18 (0.07, 0.45) for type 1 diabetes.
- **Colocalization.** The check passes (H4 > H3) for polyarthrosis and type 1 diabetes, and fails for type 2 diabetes and secondary malignant neoplasm.

## Age-related diseases and disease categories

| Test | Both sexes | Women | Men |
|---|---|---|---|
| Age-related against other diseases, p | 0.67 | 0.49 | 0.30 |
| GBD level 1, lowest q | 0.69 | 0.56 | 0.03 |
| GBD level 2, lowest q | 0.18 | 0.34 | 0.21 |
| GBD level 3, lowest q | 0.41 | 0.10 | 0.57 |

In men, two of the three level 1 categories have q < 0.05: non-communicable diseases (167 diseases) in the protective direction (p = 0.020, q = 0.030) and communicable, maternal, neonatal and nutritional diseases (7 diseases) in the risk direction (p = 0.016, q = 0.030). The result depends on one rare disease: without pyothorax (J86, 111 cases), the lowest q is 0.20.

## Negative control

There is no evidence of an effect of GLP1R expression on dark brown hair colour (IVW β = 0.0023, SE = 0.0102, p = 0.82). The other four methods agree (p = 0.35 to 0.91).

## Files

- `results_both.csv`, `results_female.csv`, `results_male.csv`: every disease, with its GBD categories, cases, controls, estimates, checks and q value.
- `findings.csv`: the findings above. `signed_p_values.csv`: their p values with the sign of the effect, for the T2D-scaled, BMI-scaled and expression instruments in each group.
- `category_tests.csv`: every category test. `negative_control.csv`: the five methods. `run_manifest_*.json`: settings of the runs.
- `figures/`, with the file names of the paper:
  - `Figure 2`, `Figure 3`, `Figure 5 …`: age-related against other diseases; volcano plot for both sexes; nominally significant effects by category.
  - `glp1r-expr-fem-volc`, `glp1r-expr-male-volc`: volcano plots. `glp1r-expr-*-ard`: age-related diseases by category. `glp1r-expr-*-cat1` to `-cat3`: category tests at GBD levels 1 to 3.
  - `m15-both-*`, `e10-both-*`, `c79-fem-*`: forest, leave-one-out, scatter and locus plots of three findings, with the plotted values.

## What the results do not show

- **The effect of a drug.** The estimates reflect lifelong genetic differences, not a dose.
- **The size of the effect on secondary malignant neoplasm.** The estimate per SD (-0.65 percentage points) is larger than the share of women with the diagnosis (0.31%), so it cannot be read as a change in risk. It extrapolates from alleles that change expression by 0.05 to 0.10 SD, so only its direction is informative.
- **Expression outside blood.** The instruments were selected for expression in whole blood, not in the pancreas or the brain.
- **A shared causal variant for every finding.** For type 2 diabetes and secondary malignant neoplasm, H3 is above H4, so confounding by linkage disequilibrium is not excluded.
- **Replication.** Women and men are part of the both-sex data. Polyarthrosis is tested in independent data in `../mvp-replication`.
