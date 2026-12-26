# Methods: replication of the effect of GLP1R expression on polyarthrosis in the Million Veteran Program

## Question

Does higher genetically proxied GLP1R expression raise the risk of osteoarthritis in the Million Veteran Program (MVP), as it raises the risk of polyarthrosis (ICD-10 M15) in UK Biobank?

## Data

**Instruments.** The three GLP1R expression instruments of the paper (Table 9): rs9283907, rs1018437 and rs10305420, from eQTLGen (blood, 29,085 to 29,621 people per variant). Effects are per copy of the allele, in SD of expression.

**Outcomes.** Two GWAS of MVP participants of European ancestry (Verma et al. 2024). Effects are log odds ratios per copy of the allele.

| Phenotype | Phecode | GWAS Catalog | Cases | Controls |
|---|---|---|---|---|
| Osteoarthrosis involving more than one site, but not specified as generalized | 740.3 | GCST90479027 | 4,911 | 438,966 |
| Osteoarthritis, localized | 740.1 | GCST90476254 | 108,659 | 293,849 |

Phecode 740.3 matches the definition of polyarthrosis as arthrosis of more than one site. Localized osteoarthritis is a similar phenotype with more cases. Both GWAS come from one cohort, so their estimates are not independent. Neither contains UK Biobank participants. Only published summary statistics were used.

## Statistical analysis

- **Matching.** The MVP effects refer to the effect allele of the instrument. Positions, alleles and allele frequencies of the three instruments agree between eQTLGen and both GWAS, so no proxies were needed.
- **MR.** Inverse-variance-weighted (IVW) MR with multiplicative random effects, the main method of the paper. Estimates are odds ratios per SD higher GLP1R expression, with 95% confidence intervals.
- **Criterion.** An effect in the same direction as in UK Biobank with p < 0.05 counts as evidence of replication. P values are two-sided and nominal.

Software: TwoSampleMR 0.6.22 in R 4.4.3.
