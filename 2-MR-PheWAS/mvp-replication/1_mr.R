#External replication of the effect of GLP1R expression on polyarthrosis (M15): MR on two osteoarthritis GWAS of the
#Million Veteran Program (Verma et al. 2024, doi 10.1126/science.adj1182), European ancestry
#The data folder holds chromosome 6, 38 to 40 Mb (GRCh37), of both GWAS, with log odds ratios per copy of the effect allele.

rm(list = ls())

script_dir <- dirname(this.path::this.path())
setwd(normalizePath(file.path(script_dir, "..", "..")))

suppressPackageStartupMessages(library(TwoSampleMR))
data_dir <- "2-MR-PheWAS/mvp-replication/data"
out_dir  <- "3-output/mvp-replication"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

gwas <- data.frame(
  phecode   = c("740.3", "740.1"),
  phenotype = c("Osteoarthrosis involving more than one site, but not specified as generalized", "Osteoarthritis, localized"),
  accession = c("GCST90479027", "GCST90476254"),
  n_cases = c(4911, 108659),
  n_controls = c(438966, 293849))

####instruments of GLP1R expression, effect per copy of the allele in SD of expression
instruments <- read.csv("2-MR-PheWAS/glp1r-expression/data/instruments.csv")

####effects of the instruments on the two phenotypes, for the effect allele of the instrument
read_outcome <- function(phecode, accession) {
  file <- sprintf("M15_MVP_EUR_phecode%s_%s_chr6_38-40Mb_GRCh37.rds", phecode, accession)
  x <- readRDS(file.path(data_dir, file))
  x <- x[match(instruments$SNP, x$SNP), ]
  same    <- x$effect_allele == instruments$effect_allele & x$other_allele == instruments$other_allele
  swapped <- x$effect_allele == instruments$other_allele & x$other_allele == instruments$effect_allele
  x$beta <- ifelse(same, 1, -1) * x$beta
  x$eaf  <- ifelse(same, x$eaf, 1 - x$eaf)
  #check: same position and alleles as in eQTLGen, and similar allele frequency
  stopifnot(!anyNA(x$SNP), x$chr == instruments$chr, x$pos == instruments$pos, same | swapped,
            abs(x$eaf - instruments$eaf) < 0.05)
  x[c("beta", "se", "eaf", "pval")]
}
outcomes <- Map(read_outcome, gwas$phecode, gwas$accession)

####MR: inverse variance weighted estimate, as in the MR-PheWAS
estimates <- lapply(outcomes, function(y) mr_ivw(instruments$beta, y$beta, instruments$se, y$se))
estimates <- data.frame(gwas, n_snps = sapply(estimates, `[[`, "nsnp"), beta = sapply(estimates, `[[`, "b"),
                        se = sapply(estimates, `[[`, "se"), p = sapply(estimates, `[[`, "pval"))
z <- qnorm(0.975)
estimates$ci_low      <- estimates$beta - z * estimates$se
estimates$ci_high     <- estimates$beta + z * estimates$se
estimates$or          <- exp(estimates$beta)
estimates$or_ci_low   <- exp(estimates$ci_low)
estimates$or_ci_high  <- exp(estimates$ci_high)

####one row per instrument
effects <- data.frame(instruments[c("SNP", "effect_allele", "other_allele")], eaf = instruments$eaf,
                      beta_expression = instruments$beta, se_expression = instruments$se, p_expression = instruments$p)
for (phecode in gwas$phecode) {
  y <- outcomes[[phecode]]
  effects[paste0(c("eaf_", "beta_", "se_", "p_"), phecode)] <- y[c("eaf", "beta", "se", "pval")]
}

write.csv(estimates, file.path(out_dir, "mr_estimates.csv"), row.names = FALSE)
write.csv(effects, file.path(out_dir, "instruments.csv"), row.names = FALSE)

options(width = 160)
print(estimates[c("phecode", "n_cases", "n_controls", "n_snps", "beta", "se", "p", "or", "or_ci_low", "or_ci_high")], digits = 3,
      row.names = FALSE)
print(effects, digits = 3, row.names = FALSE)
