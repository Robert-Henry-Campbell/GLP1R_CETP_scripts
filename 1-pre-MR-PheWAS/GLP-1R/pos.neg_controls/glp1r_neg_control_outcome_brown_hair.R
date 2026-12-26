#Negative control: MR of GLP1R expression in blood (eQTLGen) on dark brown hair colour
#The effects on hair colour are those of the OpenGWAS study ebi-a-GCST90029032 at the three instruments, saved in
#brown_hair_effects.csv, so no token and no download is needed.

rm(list = ls())

if (!file.exists("2-MR-PheWAS/glp1r-expression/functions.R")) setwd(normalizePath(file.path(dirname(this.path::this.path()), "..", "..", "..")))

suppressPackageStartupMessages(library(TwoSampleMR))

instruments <- read.csv("2-MR-PheWAS/glp1r-expression/data/instruments.csv")
hair <- read.csv("1-pre-MR-PheWAS/GLP-1R/pos.neg_controls/brown_hair_effects.csv")
stopifnot(setequal(hair$SNP, instruments$SNP), hair$pos == instruments$pos[match(hair$SNP, instruments$SNP)])

exposure <- with(instruments, data.frame(
  SNP, beta.exposure = beta, se.exposure = se, effect_allele.exposure = effect_allele, other_allele.exposure = other_allele,
  eaf.exposure = eaf, pval.exposure = p, exposure = "GLP1R expression (eQTLGen)", id.exposure = "GLP1R_eQTL",
  mr_keep.exposure = TRUE))
outcome <- with(hair, data.frame(
  SNP, beta.outcome = beta, se.outcome = se, effect_allele.outcome = effect_allele, other_allele.outcome = other_allele,
  eaf.outcome = eaf, pval.outcome = p, outcome = "Hair color (dark brown)", id.outcome = gwas, mr_keep.outcome = TRUE))

h <- harmonise_data(exposure, outcome, action = 2)
stopifnot(h$mr_keep, nrow(h) == nrow(instruments))

#the standard errors of the weighted median and of the two mode estimates come from a bootstrap
set.seed(20261226)
results <- mr(h, method_list = c("mr_egger_regression", "mr_weighted_median", "mr_ivw", "mr_simple_mode", "mr_weighted_mode"))
results <- results[c("id.exposure", "id.outcome", "outcome", "exposure", "method", "nsnp", "b", "se", "pval")]

dir.create("3-output/glp1r-expression", recursive = TRUE, showWarnings = FALSE)
write.csv(results, "3-output/glp1r-expression/negative_control.csv", row.names = FALSE)
print(results[c("method", "nsnp", "b", "se", "pval")], digits = 3, row.names = FALSE)
