# Results: GLP1R and the general genetic factor for age-related disease

## Answer

All three instrument sets estimate a lower factor with higher GLP1R activity: phenome-wide significant for the T2D-scaled set (p = 3.9 × 10⁻⁹), nominally significant for expression (p = 4.2 × 10⁻³) and not significant for the BMI-scaled variant (p = 0.09). The expression signal did not pass colocalization: two distinct causal variants are about five times more probable than one shared variant (H3 = 0.25, H4 = 0.05). It passed 5 of 8 robustness checks, one fewer than required.

## MR estimates

Change in the factor, in SD, per unit of each exposure in the direction of a GLP1R agonist.

| Set | Outcome variants | Method | Instruments | β (95% CI) | p |
|---|---|---|---|---|---|
| Expression (per SD higher) | All | IVW | 3 | -0.28 (-0.48, -0.09) | 4.2 × 10⁻³ |
| | All | Weighted median | 3 | -0.21 (-0.37, -0.05) | 8.5 × 10⁻³ |
| | All | Weighted mode | 3 | -0.20 (-0.56, 0.15) | 0.13 |
| | All | MR-Egger | 3 | 0.07 (-6.07, 6.20) | 0.91 |
| | All | IVW allowing for LD | 3 | -0.25 (-0.51, 0.01) | 0.058 |
| | Filtered | IVW | 2 | -0.20 (-0.35, -0.06) | 5.2 × 10⁻³ |
| T2D-scaled (per unit lower log odds) | All | IVW | 3 | -0.89 (-1.19, -0.60) | 3.9 × 10⁻⁹ |
| | All | Weighted median | 3 | -0.88 (-1.27, -0.49) | 8.6 × 10⁻⁶ |
| | All | Weighted mode | 3 | -0.88 (-1.94, 0.18) | 0.070 |
| | All | MR-Egger | 3 | -1.57 (-9.39, 6.25) | 0.24 |
| | All | IVW allowing for LD | 3 | -0.88 (-1.19, -0.56) | 5.4 × 10⁻⁸ |
| | Filtered | Wald ratio | 1 | -1.14 (-1.71, -0.56) | 1.1 × 10⁻⁴ |
| BMI-scaled (per SD lower) | All | Wald ratio | 1 | -1.29 (-2.79, 0.20) | 0.090 |

- **Instruments.** One expression instrument (rs114977861) is not in the factor GWAS. The filter removes rs10305420, rs2268647 and rs877446, each in LD with a variant that has heterogeneous effects (r² 0.73, 0.26 and 0.22), and so leaves no BMI-scaled instrument.
- **Heterogeneity.** Expression: Q p = 0.087, I² = 59%. T2D-scaled: Q p = 0.50, I² = 0%.
- **MR-Egger intercept.** Expression p = 0.59; T2D-scaled p = 0.46.
- **Leave-one-out.** Every estimate stays negative. Without rs10305420, the expression estimate is -0.20 (p = 5.2 × 10⁻³).

## Colocalization of GLP1R expression and the factor

| p12 | Variants | H0 | H1 | H2 | H3 | H4 | Result |
|---|---|---|---|---|---|---|---|
| 1 × 10⁻⁵ | 3,289 | < 0.001 | 0.69 | < 0.001 | 0.25 | 0.05 | Fail |
| 5 × 10⁻⁶ | 3,289 | < 0.001 | 0.71 | < 0.001 | 0.26 | 0.03 | Fail |

The test would pass with p12 above 4.9 × 10⁻⁵. The lead variants are rs9283907 for expression (p = 1.5 × 10⁻¹⁸) and rs10305420 for the factor (p = 3.7 × 10⁻⁵), with r² = 0.05 between them.

## Robustness checks

| Check | Expression | T2D-scaled |
|---|---|---|
| MR-Egger intercept | Pass (p = 0.59) | Pass (p = 0.46) |
| MR-Egger slope | Fail (0.07, opposite sign) | Pass (-1.57) |
| Weighted median | Pass (-0.21) | Pass (-0.88) |
| Weighted mode | Pass (-0.20) | Pass (-0.88) |
| Cochran's Q | Pass (p = 0.087) | Pass (p = 0.50) |
| I² | Fail (59%) | Pass (0%) |
| Leave-one-out | Pass | Pass |
| Colocalization | Fail (H4 = 0.05, H3 = 0.25) | Not run |
| Total | 5 of 8 | 7 of 7 |

## Figures

- `ardfactor-both-forest`, `ardfactor-both-leaveoneout`, `ardfactor-both-scatter`: the expression set, by instrument, without each instrument, and by estimator.
- `ardfactor-both-t2d-forest`, `ardfactor-both-t2d-leaveoneout`, `ardfactor-both-t2d-scatter`: the same for the T2D-scaled set.
- `ardfactor-both-stacked-manhattan`: associations of the region with GLP1R expression and with the factor.
- `ardfactor-both-coloc_sensitivity`: posterior probabilities of H0 to H4 across values of p12.

## What the results do not show

- **A broad effect apart from type 2 diabetes.** Type 2 diabetes is one of the 19 diseases of the factor, and three of the six instruments are linked to variants with disease-specific effects.
- **Confounding by LD with certainty.** The factor has no strong signal at GLP1R, so most of the posterior is on a causal variant for expression only (H1 = 0.69).
- **Three independent lines of evidence.** The sets share rs10305420 and are linked by LD (r² up to 0.70).
- **The effect of a drug.** The estimates reflect lifelong genetic differences, not a dose.
- **Replication.** No independent data were used.
