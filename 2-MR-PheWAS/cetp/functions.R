#Settings and functions shared by the scripts of this folder.

data_dir <- "2-MR-PheWAS/cetp/data"
out_dir  <- "3-output/cetp"
groups   <- c("both", "female", "male")

#folder in which ardmr keeps its downloads, saved effects and runs
if (!nzchar(Sys.getenv("ARDMR_CACHE_DIR"))) Sys.setenv(ARDMR_CACHE_DIR = "C:\\Users\\Robert\\Downloads\\ardmr")

#where ardmr saves the effects of the instruments on the diseases, one file per disease (both sexes: Pan-UKB; women and men:
#Neale lab)
effect_folders <- c(both = "panukb_outcome_snps/EUR", female = "neale_outcome_snps/female", male = "neale_outcome_snps/male")

#folder of an MR-PheWAS run
run_ids <- c(both = "00000__93f4c", female = "00000__f1ae6", male = "00000__f1ae6")
run_folder <- function(group) file.path(Sys.getenv("ARDMR_CACHE_DIR"), "output", "cetp-reduction", group, "EUR", run_ids[[group]])

#ardmr: from the source folder in ARDMR_SOURCE if this is set, otherwise the installed package (version in renv.lock).
#R.utils: ardmr needs it to read the compressed lists of variants of Pan-UKB and the Neale lab
load_ardmr <- function() {
  source_dir <- Sys.getenv("ARDMR_SOURCE")
  if (nzchar(source_dir)) devtools::load_all(source_dir, quiet = TRUE) else library(ardmr)
  if (!requireNamespace("R.utils", quietly = TRUE)) stop("The package R.utils is missing. renv::restore() installs it.")
}

#instruments of a group, per SD decrease in CETP
read_instruments <- function(group) read.csv(file.path(data_dir, paste0("instruments_", group, ".csv")))
