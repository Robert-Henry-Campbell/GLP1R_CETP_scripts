#Colocalization posteriors for every test of the MR-PheWAS runs, with the pass rule H4 > H3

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
    r <- run_coloc(data, t$icd10, run$n_exposure)
    h <- posteriors(r)
    stopifnot(max(abs(h - saved)) < 1e-9)
    pass <- h[["H4"]] > h[["H3"]]

    #a run with the rule H4 > H3 has counted its passes; in a run with the rule H4 > 0.80 no test passed, so its number of
    #checks passed holds no colocalization pass
    counted <- run$coloc_rule == "H4 > H3"
    stopifnot(t$coloc_loci == 1, t$coloc_loci_passed == (counted && pass))

    tests[[length(tests) + 1]] <- data.frame(
      run = run$run, sex = run$sex, icd10 = t$icd10, outcome = t$outcome, n_snps = r$summary[["nsnps"]],
      n_cases = t$n_cases, n_controls = t$n_controls, p_ivw = t$p_ivw,
      outcome_effect_scale = run$effect_scale,
      t(h), pass_H4_above_0.80 = h[["H4"]] > 0.80, pass_H4_above_H3 = pass,
      p12_above_which_test_passes = priors$p12 * h[["H3"]] / h[["H4"]],
      checks_attempted = t$checks_attempted, checks_passed = t$checks_passed + (pass && !counted), t(saved))
  }
}

tests <- do.call(rbind, tests)
write.csv(tests, file.path(out_dir, "coloc_posteriors.csv"), row.names = FALSE)

cat(nrow(tests), "tests;", sum(tests$pass_H4_above_H3), "pass H4 > H3;", sum(tests$pass_H4_above_0.80), "pass H4 > 0.80\n")
print(aggregate(pass_H4_above_H3 ~ run + sex, tests, function(x) c(tests = length(x), passes = sum(x))))
main <- with(tests, (run == "glp1r-expression" & sex == "both" & icd10 %in% c("E10", "M15", "E11")) |
               (run == "glp1r-expression" & sex == "female" & icd10 == "C79") | (run == "cetp" & icd10 == "I20"))
print(tests[main, c("run", "sex", "icd10", "H1", "H3", "H4", "pass_H4_above_H3", "p12_above_which_test_passes",
                    "checks_passed", "checks_attempted")], digits = 3, row.names = FALSE)
