#Colocalization posteriors for the 152 tests of the MR-PheWAS runs, with the pass rule H4 > H3

rm(list = ls())

script_dir <- dirname(this.path::this.path())
setwd(normalizePath(file.path(script_dir, "..", "..")))

library(coloc)
source("2-MR-PheWAS/colocalization/functions.R")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

tests <- list()

for (i in seq_len(nrow(runs))) {
  run <- runs[i, ]
  data <- read_run(run$run, run$sex)
  tested <- data$results[!is.na(data$results$saved_H4), ]

  for (j in seq_len(nrow(tested))) {
    t <- tested[j, ]
    saved <- unlist(t[paste0("saved_H", 0:4)])

    #check: the SNP data and settings give the posteriors that the run saved
    r <- run_coloc(data, t$icd10, run$n_exposure, run$effect_scale, log_odds = FALSE)
    stopifnot(max(abs(posteriors(r) - saved)) < 1e-9)

    if (run$effect_scale == "risk difference") r <- run_coloc(data, t$icd10, run$n_exposure, run$effect_scale)
    h <- posteriors(r)
    pass <- h[["H4"]] > h[["H3"]]
    #in the runs a test passed with H4 > 0.80, which no test did, so checks_passed holds no colocalization pass
    stopifnot(t$coloc_loci == 1, t$coloc_loci_passed == 0)

    tests[[length(tests) + 1]] <- data.frame(
      run = run$run, sex = run$sex, icd10 = t$icd10, outcome = t$outcome, n_snps = r$summary[["nsnps"]],
      n_cases = t$n_cases, n_controls = t$n_controls, p_ivw = t$p_ivw,
      outcome_effect_scale = if (run$effect_scale == "risk difference") "log odds, converted from risk difference" else "log odds",
      t(h), pass_H4_above_0.80 = h[["H4"]] > 0.80, pass_H4_above_H3 = pass,
      p12_above_which_test_passes = priors$p12 * h[["H3"]] / h[["H4"]],
      checks_attempted = t$checks_attempted, checks_passed_old_rule = t$checks_passed,
      checks_passed = t$checks_passed + pass, t(saved))
  }
}

tests <- do.call(rbind, tests)
write.csv(tests, file.path(out_dir, "coloc_posteriors.csv"), row.names = FALSE)

cat(nrow(tests), "tests;", sum(tests$pass_H4_above_H3), "pass H4 > H3;", sum(tests$pass_H4_above_0.80), "pass H4 > 0.80\n")
print(aggregate(pass_H4_above_H3 ~ run + sex, tests, function(x) c(tests = length(x), passes = sum(x))))
main <- with(tests, (run == "glp1r-expression" & sex == "both" & icd10 %in% c("E10", "M15", "E11", "N84")) |
               (run == "glp1r-expression" & sex == "female" & icd10 %in% c("C79", "I31")) | (run == "cetp" & icd10 == "I20"))
print(tests[main, c("run", "sex", "icd10", "H1", "H3", "H4", "pass_H4_above_H3", "p12_above_which_test_passes",
                    "checks_passed", "checks_attempted")], digits = 3, row.names = FALSE)
