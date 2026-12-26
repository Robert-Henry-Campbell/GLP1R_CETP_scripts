#Collects the input of the colocalization scripts from the MR-PheWAS runs (output of ardmr).
#It needs the run folders; its output is in data/, so scripts 1 to 3 do not need the runs.
#A run whose files are already in data/ is skipped; delete its files to extract it again.

rm(list = ls())

script_dir <- dirname(this.path::this.path())
setwd(normalizePath(file.path(script_dir, "..", "..")))

#folder with the runs, <exposure>/<sex>/EUR/<run id>; those of BMI and CETP are in its folder 0_revision_results
runs_dir <- Sys.getenv("MR_RUNS_DIR", "C:/Users/Robert/Downloads/ardmr/output")
data_dir <- "2-MR-PheWAS/colocalization/data"

runs <- read.csv(file.path(data_dir, "runs.csv"))

for (i in seq_len(nrow(runs))) {
  run <- runs[i, ]
  tag <- paste(run$run, run$sex, sep = "_")
  files <- file.path(data_dir, paste0(c("results_", "snps_", "outcome_snps_"), tag, c(".csv", ".csv.gz", ".csv.gz")))
  if (all(file.exists(files))) next
  run_dir <- file.path(c(runs_dir, file.path(runs_dir, "0_revision_results")), run$run, run$sex, "EUR", run$run_id)
  run_dir <- run_dir[dir.exists(run_dir)]
  stopifnot(length(run_dir) == 1)

  ####main results: one row per outcome
  x <- as.data.frame(readRDS(file.path(run_dir, "results.rds"))$MR_df)
  counts <- if (run$sex == "both") c("n_cases_EUR", "n_controls_EUR") else c("n_cases", "n_controls")
  outcome <- sub("^Diagnoses - main ICD10: ", "", x$results_outcome)
  results <- data.frame(icd10 = substr(outcome, 1, 3), outcome = outcome, ARD_selected = x$ARD_selected,
                        n_cases = x[[counts[1]]], n_controls = x[[counts[2]]],
                        nsnp = x$results_nsnp_after, beta_ivw = x$results_beta_ivw, se_ivw = x$results_se_ivw,
                        p_ivw = x$results_p_ivw, checks_attempted = x$results_checks_attempted,
                        checks_passed = x$results_checks_passed, coloc_loci = x$results_coloc_n_loci_total,
                        coloc_loci_passed = x$results_coloc_n_loci_pass)
  rm(x)
  stopifnot(grepl("^[A-Z][0-9]{2}$", results$icd10), !anyDuplicated(results$icd10))

  ####colocalization tests: posteriors as saved by the run, and the SNPs of each test
  folders <- dirname(list.files(run_dir, "^coloc_aligned_data\\.csv$", recursive = TRUE, full.names = TRUE))
  icd10 <- sub("^(Diagnoses_-_main_ICD10_)?([A-Z][0-9]{2})_.*", "\\2", basename(dirname(dirname(folders))))
  stopifnot(!anyDuplicated(icd10), icd10 %in% results$icd10)
  #ardmr cannot save the data of a test on Windows if the disease name makes the path longer than 260 characters
  unsaved <- setdiff(results$icd10[results$coloc_loci %in% 1], icd10)
  if (length(unsaved)) cat(tag, ": tested, but without saved data:", unsaved, "\n")
  saved <- do.call(rbind, lapply(file.path(folders, "coloc_abf_summary.csv"), read.csv))
  k <- match(results$icd10, icd10)
  for (h in 0:4) results[[paste0("saved_H", h)]] <- saved[[paste0("PP.H", h)]][k]
  write.csv(results, files[1], row.names = FALSE, na = "")

  #text columns keep every digit of the saved files
  d <- lapply(file.path(folders, "coloc_aligned_data.csv"), read.csv, colClasses = "character")
  d <- do.call(rbind, Map(function(x, code) cbind(icd10 = code, x), d, icd10))
  snp_columns <- c("chr", "pos", "snp_rs", "ea_exp", "oa_exp", "beta_exp", "se_exp", "eaf_exp", "ea_out", "oa_out")
  snps <- unique(d[snp_columns])
  snps <- snps[order(as.numeric(snps$pos)), ]
  stopifnot(!anyDuplicated(snps$pos))   #exposure effects and alleles are the same in every test of a run
  write.csv(snps, gzfile(files[2]), row.names = FALSE, quote = FALSE)
  write.csv(d[c("icd10", "pos", "beta_out", "se_out", "eaf_out")], gzfile(files[3]), row.names = FALSE, quote = FALSE)
  cat(tag, ":", nrow(results), "outcomes,", length(folders), "colocalization tests,", nrow(snps), "SNPs\n")
}
