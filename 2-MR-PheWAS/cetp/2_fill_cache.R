#Puts the effects of the instruments on every disease into the cache of ardmr, so that 3_mr_phewas.R finds them there and does
#not need the full GWAS files. Files that exist are left as they are.

rm(list = ls())

if (!file.exists("2-MR-PheWAS/cetp/functions.R")) setwd(normalizePath(file.path(dirname(this.path::this.path()), "..", "..")))

source("2-MR-PheWAS/cetp/functions.R")
load_ardmr()

effects <- readRDS(file.path(data_dir, "outcome_effects.rds"))

for (group in groups) {
  #ardmr names the files after the disease and a hash of the positions and alleles of the instruments
  hash <- ardmr:::.iv_set_hash(read_instruments(group)[c("chr", "pos", "effect_allele", "other_allele")])
  folder <- file.path(Sys.getenv("ARDMR_CACHE_DIR"), effect_folders[[group]])
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  files <- file.path(folder, paste0(names(effects[[group]]), "__", hash, ".rds"))
  new <- !file.exists(files)
  for (i in which(new)) saveRDS(effects[[group]][[i]], files[i])
  stopifnot(mapply(function(file, x) identical(readRDS(file), x), files, effects[[group]]))
  cat(group, ": ", length(files), " diseases, ", sum(new), " files written, hash ", hash, "\n", sep = "")
}
