#MR of the three GLP1R instrument sets on the general genetic factor for age-related disease

rm(list = ls())

script_dir <- dirname(this.path::this.path())
setwd(normalizePath(file.path(script_dir, "..", "..")))

suppressPackageStartupMessages({
  library(TwoSampleMR)
  library(MendelianRandomization)
})
source("2-MR-PheWAS/general-ageing-factor/functions.R")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

####instruments
instruments <- read.csv(file.path(data_dir, "instruments.csv"))
expression <- read_expression()
e <- which(instruments$set == "expression")
x <- expression[match(instruments$SNP[e], expression$SNP), ]

#check: eQTLGen's file gives the values of the paper's table, effect = Z / sqrt(n) and standard error = 1 / sqrt(n)
stopifnot(x$assessed_allele == instruments$effect_allele[e], x$n == instruments$n[e],
          abs(x$z / sqrt(x$n) / instruments$beta[e] - 1) < 1e-4, abs(sqrt(x$n) * instruments$se[e] - 1) < 1e-5)

#expression effects per allele, the scale of the factor GWAS; T2D and BMI effects as given, with reversed sign, so that
#every exposure has the direction of a GLP1R agonist
instruments[e, c("beta", "se", "eaf", "p")] <- x[c("beta", "se", "frequency", "p")]
instruments$F_statistic <- (instruments$beta / instruments$se)^2

####outcome: the factor GWAS at the instruments
factor_gwas <- read.csv(file.path(data_dir, "factor_instruments.csv"))
outcome <- with(factor_gwas, data.frame(
  SNP, beta.outcome = beta, se.outcome = se, effect_allele.outcome = effect_allele, other_allele.outcome = other_allele,
  eaf.outcome = eaf, pval.outcome = p, outcome = "general factor", id.outcome = "factor", mr_keep.outcome = TRUE))
correlation <- as.matrix(read.csv(file.path(data_dir, "instrument_correlation.csv"), row.names = 1))

#IVW with random effects that allows for correlated instruments (Burgess et al. 2016)
ivw_correlated <- function(h) {
  fit <- mr_ivw(mr_input(bx = h$beta.exposure, bxse = h$se.exposure, by = h$beta.outcome, byse = h$se.outcome,
                         correlation = correlation[h$SNP, h$SNP]), model = "random", correl = TRUE)
  data.frame(method = "IVW allowing for LD", nsnp = nrow(h), b = fit@Estimate, se = fit@StdError, pval = fit@Pvalue)
}

####MR
quiet <- function(x) suppressMessages(suppressWarnings(x))
methods <- c("mr_wald_ratio", "mr_ivw", "mr_weighted_median", "mr_egger_regression", "mr_weighted_mode")
estimates <- list()
leave_one_out <- list()
for (set in unique(instruments$set)) for (variants in c("all", "filtered")) {
  exposure <- with(instruments[instruments$set == set, ], data.frame(
    SNP, beta.exposure = beta, se.exposure = se, effect_allele.exposure = effect_allele, other_allele.exposure = other_allele,
    eaf.exposure = eaf, pval.exposure = p, exposure = set, id.exposure = set, mr_keep.exposure = TRUE))
  y <- if (variants == "filtered") outcome[factor_gwas$in_filtered_set, ] else outcome
  if (!any(exposure$SNP %in% y$SNP)) next
  h <- quiet(harmonise_data(exposure, y, action = 2))
  h <- h[h$mr_keep, ]
  set.seed(20261224)
  m <- quiet(mr(h, method_list = methods))[c("method", "nsnp", "b", "se", "pval")]
  if (nrow(h) > 1) m <- rbind(m, ivw_correlated(h))

  #95% CI from the distribution of each method's P value: t for MR-Egger and the weighted mode, normal for the others
  df <- ifelse(m$method == "MR Egger", m$nsnp - 2, ifelse(m$method == "Weighted mode", m$nsnp - 1, Inf))
  stopifnot(abs(2 * pt(-abs(m$b / m$se), df) - m$pval) < 1e-8)
  m <- data.frame(set, variants, method = m$method, n_instruments = m$nsnp, beta = m$b, se = m$se,
                  ci_low = m$b - qt(0.975, df) * m$se, ci_high = m$b + qt(0.975, df) * m$se, p = m$pval,
                  Q = NA, Q_df = NA, Q_p = NA, I2 = NA, egger_intercept = NA, egger_intercept_se = NA, egger_intercept_p = NA)
  if (nrow(h) > 1) {
    q <- quiet(mr_heterogeneity(h, method_list = "mr_ivw"))
    m[m$method == "Inverse variance weighted", c("Q", "Q_df", "Q_p", "I2")] <-
      c(q$Q, q$Q_df, q$Q_pval, max(0, (q$Q - q$Q_df) / q$Q))
  }
  if (nrow(h) > 2) {
    i <- quiet(mr_pleiotropy_test(h))
    m[m$method == "MR Egger", c("egger_intercept", "egger_intercept_se", "egger_intercept_p")] <-
      c(i$egger_intercept, i$se, i$pval)
    l <- quiet(mr_leaveoneout(h))
    leave_one_out[[length(leave_one_out) + 1]] <- data.frame(set, variants, left_out = l$SNP, beta = l$b, se = l$se, p = l$p)
  }
  estimates[[length(estimates) + 1]] <- m
}
estimates <- do.call(rbind, estimates)
leave_one_out <- do.call(rbind, leave_one_out)

####one row per instrument; the factor's effects are those of the exposure's effect allele
m <- match(instruments$SNP, factor_gwas$SNP)
same <- instruments$effect_allele == factor_gwas$effect_allele[m]
instruments$factor_beta <- ifelse(same, 1, -1) * factor_gwas$beta[m]
instruments$factor_se <- factor_gwas$se[m]
instruments$factor_p <- factor_gwas$p[m]
instruments$wald_ratio <- instruments$factor_beta / instruments$beta
instruments$wald_ratio_se <- instruments$factor_se / abs(instruments$beta)
instruments$q_snp_p <- factor_gwas$q_snp_p[m]
instruments$in_filtered_set <- factor_gwas$in_filtered_set[m]

write.csv(instruments, file.path(out_dir, "instruments.csv"), row.names = FALSE)
write.csv(estimates, file.path(out_dir, "mr_estimates.csv"), row.names = FALSE)
write.csv(leave_one_out, file.path(out_dir, "leave_one_out.csv"), row.names = FALSE)

options(width = 160)
print(estimates[c("set", "variants", "method", "n_instruments", "beta", "se", "ci_low", "ci_high", "p", "Q_p", "I2", "egger_intercept_p")],
      digits = 3, row.names = FALSE)
