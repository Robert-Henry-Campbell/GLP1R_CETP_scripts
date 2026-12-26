#Collects the results of the MR-PheWAS of GLP1R expression from the run folders of ardmr: tables, category tests, settings
#and figures, in 3-output/glp1r-expression. The figures have the file names that the paper uses.

rm(list = ls())

if (!file.exists("2-MR-PheWAS/glp1r-expression/functions.R")) setwd(normalizePath(file.path(dirname(this.path::this.path()), "..", "..")))

suppressPackageStartupMessages({
  library(TwoSampleMR)
  library(ggplot2)
})
source("2-MR-PheWAS/glp1r-expression/functions.R")
load_ardmr()
figure_dir <- file.path(out_dir, "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
groups <- c("both", "female", "male")

copy <- function(from, to) stopifnot(file.copy(from, to, overwrite = TRUE))
save_csv <- function(x, name) write.csv(x, file.path(out_dir, name), row.names = FALSE, na = "")
code_of <- function(outcome) substr(sub("^Diagnoses - main ICD10: ", "", outcome), 1, 3)

####one row per disease; q_bh is the Benjamini-Hochberg q value among the diseases that pass at least 6 checks
runs <- lapply(setNames(groups, groups), function(group) readRDS(file.path(run_folder(group), "results.rds")))
results <- lapply(setNames(groups, groups), function(group) {
  x <- as.data.frame(runs[[group]]$MR_df)
  counts <- if (group == "both") c("n_cases_EUR", "n_controls_EUR") else c("n_cases", "n_controls")
  tested <- read.csv(file.path(run_folder(group), "volcano_recolor", "BH", "all__main.csv"))
  d <- data.frame(icd10 = x$ICD10_explo, disease = sub("^[A-Z][0-9]{2} ", "", sub("^Diagnoses - main ICD10: ", "", x$description)),
                  x[c("cause_level_1", "cause_level_2", "cause_level_3")], age_related = x$ARD_selected, n_cases = x[[counts[1]]],
                  n_controls = x[[counts[2]]], x[grepl("^results_", names(x)) & !vapply(x, is.list, TRUE)])
  d$q_bh <- tested$q_bh[match(d$icd10, code_of(tested$results_outcome))]
  stopifnot(!anyDuplicated(d$icd10), code_of(d$results_outcome) == d$icd10, sum(!is.na(d$q_bh)) == nrow(tested),
            all.equal(d$q_bh[d$results_qc_pass], p.adjust(d$results_p_ivw[d$results_qc_pass], "BH")))
  save_csv(d, paste0("results_", group, ".csv"))
  d
})

####diseases with q < 0.05: effect per SD of expression, as odds ratio (both sexes) or percentage points (women, men)
disease_folder <- function(group, icd10) {
  f <- list.dirs(run_folder(group), recursive = FALSE)
  f[grepl(paste0("^(Diagnoses_-_main_ICD10_)?", icd10, "_"), basename(f))]
}
coloc_folder <- function(group, icd10) list.files(file.path(disease_folder(group, icd10), "coloc"), "^1-LEAD-", full.names = TRUE)
findings <- do.call(rbind, lapply(groups, function(group) {
  d <- results[[group]]
  d <- d[!is.na(d$q_bh) & d$q_bh < 0.05, ]
  d <- d[order(d$results_p_ivw), ]
  if (!nrow(d)) return(NULL)
  effect <- d$results_beta_ivw + outer(d$results_se_ivw, c(estimate = 0, ci_low = -1, ci_high = 1) * qnorm(0.975))
  scale <- if (group == "both") exp else function(x) 100 * x
  posterior <- do.call(rbind, lapply(d$icd10, function(code) read.csv(file.path(coloc_folder(group, code), "coloc_abf_summary.csv"))))
  stopifnot(all.equal(posterior$PP.H4, d$results_coloc_max_PPH4), all.equal(posterior$PP.H3, d$results_coloc_PPH3))
  names(posterior) <- sub("PP.H", "H", names(posterior), fixed = TRUE)
  #15th to 85th percentile: 2 SD of expression
  two_sd <- if (group == "both") exp(2 * effect) else effect * NA
  colnames(two_sd) <- paste0("OR_15th_to_85th_percentile", c("", "_ci_low", "_ci_high"))
  data.frame(group, d[c("icd10", "disease", "age_related", "n_cases", "n_controls")],
             effect_scale = if (group == "both") "odds ratio per SD of expression" else "percentage points per SD of expression",
             scale(effect), two_sd, p = d$results_p_ivw, q = d$q_bh, checks_passed = d$results_checks_passed,
             checks_attempted = d$results_checks_attempted, posterior[paste0("H", 0:4)],
             pass_H4_above_H3 = posterior$H4 > posterior$H3)
}))
save_csv(findings, "findings.csv")

####P values of the findings, with the sign of the effect, for the three instrument sets in both sexes, women and men
signed <- unique(findings[c("icd10", "disease")])
other_runs <- outer(groups, c("t2d", "bmi"), Vectorize(function(group, set) file.path(run_folder(group, set), "results.rds")))
if (all(file.exists(other_runs))) {
  for (set in c("t2d", "bmi", "expression")) for (group in groups) {
    x <- if (set == "expression") results[[group]] else as.data.frame(readRDS(file.path(run_folder(group, set), "results.rds"))$MR_df)
    i <- match(signed$icd10, if (set == "expression") x$icd10 else x$ICD10_explo)
    signed[[paste(set, group, sep = "_")]] <- sign(x$results_beta_ivw[i]) * x$results_p_ivw[i]
  }
  save_csv(signed, "signed_p_values.csv")
} else cat("signed_p_values.csv: skipped, the runs of the T2D-scaled and BMI-scaled instruments are not in ARDMR_CACHE_DIR\n")

####permutation tests of the disease categories
categories <- c(global = "age-related against other diseases", cause_level_1 = "level 1", cause_level_2 = "level 2", cause_level_3 = "level 3")
read_tests <- function(group) lapply(names(categories), function(level) {
  x <- read.csv(file.path(run_folder(group), "enrichment", level, "violin_forest__observed.csv"))
  data.frame(group, analysis = "all diseases that pass", test = categories[[level]], category = if (level == "global") NA else x$cause,
             n_in = if (level == "global") x$n_ard else x$n_pos, n_out = if (level == "global") x$n_non else x$n_neg,
             SES = x$SES_signed, p = x$p_signed, q = x$q_signed, permutations = x$n_perm_signed, exact = x$exact_signed)
})
tests <- do.call(rbind, unlist(lapply(groups, read_tests), recursive = FALSE))
#level 1 in men without J86 (pyothorax, 111 cases)
x <- runs$male$results_df
x <- x[code_of(x$results_outcome) != "J86", ]
stopifnot(nrow(x) == nrow(runs$male$results_df) - 1)
x <- as.data.frame(run_enrichment(x, exposure = "GLP1R Expression", levels = "cause_level_1", modes = "cause_vs_rest_all",
                                  use_qc_pass = TRUE, min_nsnp = 2, weight_scheme = "inv_se2", exact_max_combn = 1e5, mc_B = 10000,
                                  seed = 1)$by_cause_tbl)
tests <- rbind(tests, data.frame(group = "male", analysis = "without J86", test = "level 1", category = x$cause, n_in = x$n_pos,
                                 n_out = x$n_neg, SES = x$SES_signed, p = x$p_signed, q = x$q_signed,
                                 permutations = x$n_perm_signed, exact = x$exact_signed))
save_csv(tests, "category_tests.csv")

####settings of the runs
for (group in groups) copy(file.path(run_folder(group), "run_manifest.json"), file.path(out_dir, paste0("run_manifest_", group, ".json")))

####figures, under the names of the paper
short <- c(both = "both", female = "fem", male = "mal")
volcano <- c(both = "Figure 3.png", female = "glp1r-expr-fem-volc.png", male = "glp1r-expr-male-volc.png")
manhattan <- setNames(paste0("glp1r-expr-", groups, "-ard.png"), groups)
#a plot of ardmr with one labelled disease has the label on top of its point: this moves the label below the point
save_labelled <- function(p, name, height) {
  i <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomTextRepel"), TRUE))
  labelled <- p$layers[[i]]$data
  labelled$results_outcome <- sub("^Diagnoses - main ICD10: ", "", labelled$results_outcome)
  p$layers[[i]] <- geom_text(p$layers[[i]]$mapping, labelled, size = 2.7, vjust = 2, hjust = "inward")
  ggsave(file.path(figure_dir, name), p, width = 7.2, height = height, dpi = 300)
}
for (group in groups) {
  run <- run_folder(group)
  for (n in 1:3) {
    from <- file.path(run, "enrichment", paste0("cause_level_", n))
    to <- file.path(figure_dir, paste0("glp1r-expr-", short[[group]], "-cat", n))
    copy(file.path(from, "violin_forest.png"), paste0(to, ".png"))
    copy(file.path(from, "violin_forest__observed.csv"), paste0(to, ".csv"))
  }
  if (sum(findings$group == group) == 1) {
    x <- runs[[group]]$results_df
    save_labelled(volcano_plot_recolor(x, "BH", exposure = "GLP1R Expression"), volcano[[group]], 5)
    save_labelled(manhattan_plot_recolor(x[x$ARD_selected %in% TRUE, ], "BH", exposure = "GLP1R Expression"), manhattan[[group]], 6.5)
  } else {
    copy(file.path(run, "volcano_recolor", "BH", "all.png"), file.path(figure_dir, volcano[[group]]))
    copy(file.path(run, "manhattan_recolor", "BH", "ARD_only", "with_dot_names.png"), file.path(figure_dir, manhattan[[group]]))
  }
}

####figures of the findings other than the positive control. The forest, leave-one-out and scatter plots are drawn from the
#values that the run saved for its own plots, whose axis labels are too long for the figure
shown <- data.frame(group = c("both", "both", "female"), icd10 = c("M15", "E10", "C79"), name = c("m15-both-", "e10-both-", "c79-fem-"))
wrapped <- function(text) paste(strwrap(text, width = 40), collapse = "\n")
for (i in seq_len(nrow(shown))) with(shown[i, ], {
  to <- function(end) file.path(figure_dir, paste0(name, end))
  values <- function(plot) {
    copy(file.path(disease_folder(group, icd10), paste0(plot, "__data.csv")), to(paste0(plot, "__data.csv")))
    x <- read.csv(to(paste0(plot, "__data.csv")))
    x$outcome <- sub("^Diagnoses - main ICD10: ", "", x$outcome)
    x[x$SNP != "", ]
  }
  save_plot <- function(p, plot, height, width) suppressWarnings(
    ggsave(to(paste0(plot, ".png")), p, width = width, height = height, units = "mm", dpi = 500, type = "cairo"))
  beta <- with(results[[group]], results_beta_ivw[match(shown$icd10[i], icd10)])

  x <- values("forest")
  stopifnot(abs(x$b[x$SNP == "All - IVW"] - beta) < 1e-12)
  axis <- paste0("\n'", x$exposure[1], "' on\n", wrapped(paste0("'", x$outcome[1], "'")))
  save_plot(mr_forest_plot(x)[[1]] + labs(x = paste0("MR effect size for", axis)), "forest", 80, 89)

  x <- values("leaveoneout")
  stopifnot(abs(x$b[x$SNP == "All"] - beta) < 1e-12)
  save_plot(mr_leaveoneout_plot(x)[[1]] + labs(x = paste0("MR leave-one-out sensitivity analysis for", axis)), "leaveoneout", 80, 89)

  x <- values("scatter")
  estimates <- suppressMessages(mr(x, method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median", "mr_weighted_mode")))
  stopifnot(abs(estimates$b[1] - beta) < 1e-12)
  save_plot(mr_scatter_plot(estimates, x)[[1]] + labs(y = wrapped(paste("SNP effect on", x$outcome[1]))) +
              theme(text = element_text(size = 10), legend.text = element_text(size = 7.5)), "scatter", 100, 92)

  copy(file.path(coloc_folder(group, icd10), "stacked_manhattan.png"), to("stacked-manhattan.png"))
  copy(file.path(coloc_folder(group, icd10), "coloc_aligned_data.csv"), to("coloc_aligned_data.csv"))
})

options(width = 180)
print(findings[c("group", "icd10", "estimate", "ci_low", "ci_high", "p", "q", "checks_passed", "checks_attempted", "H1", "H3", "H4")], digits = 3, row.names = FALSE)
print(signed, digits = 2, row.names = FALSE)
print(do.call(rbind, by(tests, tests[c("test", "analysis", "group")], function(x) x[which.min(x$q), c("group", "analysis", "test", "category", "n_in", "p", "q")])), digits = 3, row.names = FALSE)
for (group in groups) with(results[[group]], cat(group, ": ", length(icd10), " diseases, ", sum(results_p_ivw < 0.05, na.rm = TRUE), " with P < 0.05, ",
  sum(results_qc_pass), " pass (", sum(results_qc_pass & age_related), " age-related, ", sum(results_qc_pass & !age_related), " other)\n", sep = ""))
