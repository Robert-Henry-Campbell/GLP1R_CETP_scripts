#Colocalization of GLP1R expression with the general genetic factor for age-related disease, GLP1R +/- 500 kb

rm(list = ls())

script_dir <- dirname(this.path::this.path())
setwd(normalizePath(file.path(script_dir, "..", "..")))

source("2-MR-PheWAS/general-ageing-factor/functions.R")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

d <- read_region()

#priors of the paper, and half its p12
result <- lapply(c(1e-5, 5e-6), function(p12) {
  r <- run_coloc(d, p12)
  h <- posteriors(r)
  best <- which.max(r$results$SNP.PP.H4)
  data.frame(locus_id, p12, n_snps = nrow(d), t(h), pass_H4_above_H3 = h[["H4"]] > h[["H3"]],
             p12_above_which_test_passes = p12 * h[["H3"]] / h[["H4"]],
             best_shared_snp = r$results$snp[best], best_shared_snp_position = d$pos[match(r$results$snp[best], d$SNP)],
             best_shared_snp_probability = r$results$SNP.PP.H4[best])
})
result <- do.call(rbind, result)
top <- function(p) d$SNP[which.min(p)]
result$lead_snp_expression <- top(d$p_expression)
result$lead_snp_factor <- top(d$p_factor)
result$lead_snp_factor_p <- min(d$p_factor)
result$r2_between_leads <- d$r2_with_lead[which.min(d$p_factor)]

write.csv(result, file.path(out_dir, "coloc.csv"), row.names = FALSE)
options(width = 160)
print(result, digits = 3, row.names = FALSE)
