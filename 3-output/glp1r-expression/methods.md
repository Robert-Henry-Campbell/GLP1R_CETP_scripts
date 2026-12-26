# Methods: MR-PheWAS of GLP1R expression

## Question

Does higher GLP1R expression in blood, proxied by genetic variants at the gene, change the risk of diseases across the phenome? Are age-related diseases, or any category of disease, affected more than the others?

## Data

**Exposure.** Associations of cis variants with GLP1R expression in whole blood from eQTLGen (Võsa et al. 2021): Z score, sample size (up to 29,623 people) and allele frequency of 8,887 variants. Another 133 variants have no allele frequency and were left out.

**Outcomes.** Diseases, as three-character ICD-10 codes, in UK Biobank participants of European ancestry.

| Group | GWAS | Diseases | Cases | Effect scale |
|---|---|---|---|---|
| Both sexes | Pan-UKB | 396 | Main and secondary diagnoses, external causes and causes of death | Log odds ratio |
| Women | Neale lab round 2 | 345 | Main diagnoses | Risk difference |
| Men | Neale lab round 2 | 304 | Main diagnoses | Risk difference |

Diseases are grouped by the cause hierarchy (levels 1 to 3) of the Global Burden of Disease (GBD) study and marked as age-related or other, as in the rest of the paper.

**Negative control.** Dark brown hair colour (OpenGWAS ebi-a-GCST90029032, 531,771 people).

Only published summary statistics were used, no individual-level data.

## Statistical analysis

- **Scale.** Effects on expression are per copy of the allele, in SD of expression: SE = 1/√(2f(1 − f)(N + Z²)) and β = Z × SE, where f is the allele frequency and N the sample size of the variant in eQTLGen (Zhu et al. 2016).
- **Instruments.** Variants with p < 5 × 10⁻⁸ and a minor allele frequency of at least 5%, without palindromic variants of ambiguous strand, clumped at r² < 0.1 within 1 Mb in 1000 Genomes Europeans (503 people), with F ≥ 10. Three variants remain:

| SNP | Position (GRCh37) | Effect / other allele | Frequency | β (SE) | p | n | F |
|---|---|---|---|---|---|---|---|
| rs9283907 | 6:39,026,703 | A / G | 0.151 | 0.1013 (0.0115) | 1.5 × 10⁻¹⁸ | 29,294 | 77 |
| rs1018437 | 6:38,814,743 | C / T | 0.437 | -0.0608 (0.0083) | 2.0 × 10⁻¹³ | 29,621 | 54 |
| rs10305420 | 6:39,016,636 | T / C | 0.364 | 0.0548 (0.0086) | 1.9 × 10⁻¹⁰ | 29,085 | 41 |

- **MR.** The main estimate is inverse-variance-weighted (IVW) MR with multiplicative random effects (TwoSampleMR). It is the odds ratio (both sexes) or the difference in risk in percentage points (women, men) per SD higher expression.
- **Robustness checks.** MR-Egger intercept (p ≥ 0.05) and slope (same sign as IVW), weighted median and weighted mode (same sign as IVW and within one standard error of it), Cochran's Q (p ≥ 0.05), I² (≤ 50%), leave-one-out (no change of sign) and colocalization (H4 > H3). The Steiger check was not attempted. A result passes with at least 6 checks.
- **Colocalization.** coloc.abf for each disease with p < 0.05; see `../colocalization/methods.md`.
- **Multiple testing.** Benjamini-Hochberg q values among the diseases that pass, separately for both sexes, women and men. Findings have q < 0.05.
- **Category tests.** Each disease that passes has the score sign(β) × −log₁₀ p, weighted by 1/SE². The statistic is the sum of the weighted scores in a category. It is compared with the sums for random sets of as many diseases (10,000 permutations, or all possible sets if there are few), two-sided. Age-related diseases are tested against other diseases, and each GBD category against all other diseases, with q values within a level.
- **Negative control.** MR-Egger, weighted median, IVW, simple mode and weighted mode, with the same instruments.

Software: ardmr 0.1.0 (commit 0ba480c), TwoSampleMR 0.6.22 and coloc 5.2.3 in R 4.4.3.
