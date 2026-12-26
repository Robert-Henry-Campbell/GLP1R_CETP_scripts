#Puts the effects of the instruments on every disease into the cache of ardmr, so that 3_mr_phewas.R finds them there and does
#not need the full GWAS files. Files that exist are left as they are.

rm(list = ls())

if (!file.exists("2-MR-PheWAS/glp1r-expression/functions.R")) setwd(normalizePath(file.path(dirname(this.path::this.path()), "..", "..")))

source("2-MR-PheWAS/glp1r-expression/functions.R")
load_ardmr()

instruments <- read.csv(file.path(data_dir, "instruments.csv"))
effects <- readRDS(file.path(data_dir, "outcome_effects.rds"))

#ardmr names the files after the disease and a hash of the instruments
hash <- ardmr:::.iv_set_hash(instruments[c("chr", "pos", "effect_allele", "other_allele")])
for (group in names(effect_folders)) {
  folder <- file.path(Sys.getenv("ARDMR_CACHE_DIR"), effect_folders[[group]])
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  files <- file.path(folder, paste0(names(effects[[group]]), "__", hash, ".rds"))
  new <- !file.exists(files)
  for (i in which(new)) saveRDS(effects[[group]][[i]], files[i])
  stopifnot(mapply(function(file, x) identical(readRDS(file), x), files, effects[[group]]))
  cat(group, ": ", length(files), " diseases, ", sum(new), " files written, hash ", hash, "\n", sep = "")
}
