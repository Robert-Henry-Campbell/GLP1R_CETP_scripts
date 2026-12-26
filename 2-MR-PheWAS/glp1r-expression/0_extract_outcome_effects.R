#Collects the effects of the instruments on every disease from the files that ardmr saves while it runs
#Only needed to rebuild data/outcome_effects.rds, which is part of the repository. With this list, the MR-PheWAS can be rerun
#without the full GWAS files. Needs data/instruments.csv (1_instruments.R).
#  ARDMR_CACHE_DIR   folder in which ardmr saved the effects
#  SAVED_EFFECTS     hash in the names of the files

rm(list = ls())

if (!file.exists("2-MR-PheWAS/glp1r-expression/functions.R")) setwd(normalizePath(file.path(dirname(this.path::this.path()), "..", "..")))

source("2-MR-PheWAS/glp1r-expression/functions.R")
saved_effects <- Sys.getenv("SAVED_EFFECTS", "ebf02")
instruments <- read.csv(file.path(data_dir, "instruments.csv"))$SNP

ending <- paste0("__", saved_effects, "\\.rds$")
effects <- lapply(effect_folders, function(folder) {
  files <- list.files(file.path(Sys.getenv("ARDMR_CACHE_DIR"), folder), ending, full.names = TRUE)
  names(files) <- sub(ending, "", basename(files))
  lapply(files, function(file) {
    x <- readRDS(file)
    x[x$SNP %in% instruments, ]
  })
})
stopifnot(lengths(effects) > 0)
saveRDS(effects, file.path(data_dir, "outcome_effects.rds"))
cat("Diseases:", paste(names(effects), lengths(effects), collapse = ", "), "\n")
