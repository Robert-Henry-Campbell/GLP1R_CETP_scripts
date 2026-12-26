# Methods: colocalization in the MR-PheWAS

## Question

For each exposure and disease tested, is one shared causal variant (H4) more probable than two distinct causal variants (H3), which would indicate confounding by linkage disequilibrium (LD)?

## Data

Five MR-PheWAS runs of the paper have an exposure GWAS with full summary statistics. Colocalization was tested for each disease with an MR estimate at p < 0.05, and for the first disease of each run (A04) as a technical check: 141 tests in all.

| Exposure | Exposure GWAS | Population | Disease GWAS | Tests |
|---|---|---|---|---|
| GLP1R expression in blood | eQTLGen (Võsa et al. 2021) | Both sexes | Pan-UKB, European ancestry | 31 |
| | | Female | Neale lab round 2 | 22 |
| | | Male | Neale lab round 2 | 16 |
| BMI at the GLP1R locus | Pulit et al. 2019 | Both sexes | Pan-UKB, European ancestry | 30 |
| CETP protein concentration | Blauw et al. 2018 | Both sexes | Pan-UKB, European ancestry | 42 |

The disease GWAS come from UK Biobank, as three-character ICD-10 codes. The Neale lab counts main diagnoses only; Pan-UKB counts main and secondary diagnoses, external causes and causes of death (pan.ukbb.broadinstitute.org/docs/qc). Only summary statistics were used, no individual-level data.

## Statistical analysis

- **Model.** Approximate Bayes factor colocalization (coloc.abf, coloc 5.2.3), which allows at most one causal variant per trait. The exposure is a quantitative trait (n = 12,201 for expression, 484,680 for BMI and 5,707 for CETP) and the disease a case-control trait.
- **Expression data.** eQTLGen gives a Z score, a sample size N and an allele frequency f for each SNP. The effect per copy of the allele, in SD of expression, is β = Z × SE with SE = 1/√(2f(1 − f)(N + Z²)) (Zhu et al. 2016). The sample size for the model is the median of the first 200 SNPs of the region.
- **Region.** 500 kb on either side of each instrument; overlapping windows are joined, which gives one region per test.
- **Priors.** The coloc defaults: p1 = p2 = 1 × 10⁻⁴ and p12 = 1 × 10⁻⁵.
- **Effect scale.** The Neale lab effects are risk differences. Effects and standard errors were divided by s(1 − s), where s is the proportion of cases, to give log odds ratios, the scale that coloc.abf assumes.
- **Pass rule.** A test passes if H4 > H3. The aim is to test for confounding by LD, and the instrument sets contain several causal variants by design, so a high H4 alone is not a suitable requirement. The rule was adopted after an initial analysis with H4 > 0.80, in which only one of the 141 tests passed.
- **Sensitivity to p12.** H4/H3 is proportional to p12, so each test has one value of p12 above which it passes: p12 × H3/H4.
