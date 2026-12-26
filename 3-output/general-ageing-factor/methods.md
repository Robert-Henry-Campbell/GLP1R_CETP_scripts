# Methods: GLP1R and the general genetic factor for age-related disease

## Question

Does genetically proxied GLP1R activity lower the general genetic factor for age-related disease? For GLP1R expression, is one causal variant shared with the factor (H4) more probable than two distinct causal variants (H3)?

The analysis was planned before the factor's results at GLP1R were looked at. It follows an earlier MR of several exposures on the factor, in which two of the expression instruments gave p = 5.1 × 10⁻³; the expression estimate is not independent of that result.

## Data

**Instruments.** The three GLP1R instrument sets of the paper (Tables 9, 11 and 13).

| Set | Variants | Source GWAS | Unit of the exposure |
|---|---|---|---|
| Expression | rs9283907, rs1018437, rs10305420 | eQTLGen, blood (Võsa et al. 2021), 29,085 to 29,621 people per variant | SD of GLP1R expression, higher |
| T2D-scaled | rs10305420, rs75151020, rs2268647 | Vujkovic et al. 2020, 228,499 cases and 1,178,783 controls; selected by Daghlas et al. 2021 | log odds of type 2 diabetes, lower |
| BMI-scaled | rs877446 | Pulit et al. 2019, 806,834 people; selected by Liang et al. 2025 | SD of BMI, lower |

**Outcome.** The general factor of a Genomic SEM bifactor model of 19 age-related diseases, type 2 diabetes among them, from FinnGen release 12, the Million Veteran Program and All of Us release 8 (European ancestry). The GWAS has 7,168,606 variants and an effective sample size of 39,086. Effects are per allele, in SD of the factor. It contains no UK Biobank data. Million Veteran Program participants are also in the type 2 diabetes GWAS.

**Filtered outcome.** The analysis was repeated without variants that have heterogeneous effects across the 19 diseases (Q_SNP p < 5 × 10⁻⁸) and variants in linkage disequilibrium (LD) with them (r² > 0.1 within 1 Mb).

Only published summary statistics were used, except for the GWAS of the factor, which is not yet released.

## Statistical analysis

- **Scale.** Expression effects are per allele, the scale of the factor GWAS: β = Z/√(2p(1 − p)(N + Z²)) and SE = 1/√(2p(1 − p)(N + Z²)), with Z, N and allele frequency p from eQTLGen (Zhu et al. 2016). The T2D and BMI effects have their sign reversed, so that each exposure has the direction of a GLP1R agonist.
- **MR.** Instruments were matched to the factor GWAS by position and alleles, without proxies. The main estimate is inverse-variance-weighted (IVW) MR with multiplicative random effects, or the Wald ratio for one instrument. With three instruments: weighted median, weighted mode, MR-Egger, Cochran's Q, I² and leave-one-out.
- **Correlated instruments.** The instruments of a set have r² up to 0.07. A second IVW estimate allows for their correlation in 1000 Genomes Europeans (503 people).
- **Robustness checks.** The checks of the MR-PheWAS with the same pass criteria: MR-Egger intercept (p ≥ 0.05) and slope (same sign as IVW), weighted median and weighted mode (same sign as IVW and within one standard error of it), Cochran's Q (p ≥ 0.05), I² (≤ 50%), leave-one-out (no change of sign) and colocalization (H4 > H3). A result needs 6 of 8 to pass. Colocalization could not be run for the T2D-scaled set, and the Steiger check was not attempted.
- **Tests.** Two-sided, with no correction across the three sets, which proxy one drug target. The sets are not pooled. "Phenome-wide significant" means below the Bonferroni threshold for the 396 diseases of the MR-PheWAS (p < 1.3 × 10⁻⁴).
- **Colocalization.** coloc.abf (coloc 5.2.3) for GLP1R expression and the factor, on the 3,232 variants within 500 kb of GLP1R (chr6:38,516,574-39,555,519, GRCh37) that are in both GWAS and in 1000 Genomes Europeans and have an allele frequency in eQTLGen, with both traits quantitative (SD 1), p1 = p2 = 1 × 10⁻⁴ and p12 = 1 × 10⁻⁵; p12 = 5 × 10⁻⁶ was also run. The test passes if H4 > H3, as in the rest of the paper; the original plan required H4 of 0.80 or more, and the result is the same under both rules. The T2D set was not tested, because the full GWAS is not openly available, and the BMI set was not tested.

Software: TwoSampleMR 0.6.22, MendelianRandomization 0.10.0 and coloc 5.2.3 in R 4.4.3.
