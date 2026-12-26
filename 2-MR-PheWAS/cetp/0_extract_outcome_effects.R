#Collects the effects of the instruments on every disease from the results of an MR-PheWAS run
#Only needed to rebuild data/outcome_effects.rds, which is part of the repository. With this list, the MR-PheWAS can be rerun
#without the full GWAS files.
#  CETP_RESULTS_BOTH, CETP_RESULTS_FEMALE, CETP_RESULTS_MALE   results.rds of a run of ardmr with the instruments of
#                                                              published_instruments.csv; default: the runs of this folder

rm(list = ls())

if (!file.exists("2-MR-PheWAS/cetp/functions.R")) setwd(normalizePath(file.path(dirname(this.path::this.path()), "..", "..")))

source("2-MR-PheWAS/cetp/functions.R")
instruments <- read.csv(file.path(data_dir, "published_instruments.csv"))

effects <- lapply(setNames(groups, groups), function(group) {
  x <- readRDS(Sys.getenv(paste0("CETP_RESULTS_", toupper(group)), file.path(run_folder(group), "results.rds")))$MR_df
  #name of the disease, as ardmr writes it in the names of its files
  names(x$outcome_snps) <- substr(gsub("[^A-Za-z0-9._-]+", "_", x$description), 1, 120)
  found <- vapply(x$outcome_snps, NROW, 1L)
  cat(group, ": ", sum(found > 0), " diseases", if (any(found == 0)) ", no effects on ",
      paste(x$ICD10_explo[found == 0], collapse = ", "), "\n", sep = "")
  x <- x$outcome_snps[found > 0]
  stopifnot(!anyDuplicated(names(x)), vapply(x, function(y) setequal(y$SNP, instruments$SNP[instruments$group == group]), TRUE))
  x
})
saveRDS(effects, file.path(data_dir, "outcome_effects.rds"))
