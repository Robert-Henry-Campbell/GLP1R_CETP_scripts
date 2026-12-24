#Runs the colocalization and general ageing factor analyses. Each script runs in a new R session with the package versions
#of renv.lock; the missing ones are installed first. From any R session:
#  source("G:/My Drive/Documents/0Oxford_main/ARD paper/4_paper_stuff/GLP1R_CETP_scripts/2-MR-PheWAS/run_colocalization_and_ageing_factor.R")
#The scripts named 0_ are left out. They make the data folders, which are part of the repository.

(function() {
  packages <- "c('coloc', 'MendelianRandomization', 'patchwork', 'xml2', 'this.path')"
  scripts <- c("colocalization/1_coloc_posteriors.R", "colocalization/2_coloc_sensitivity_plots.R",
               "general-ageing-factor/1_mr.R", "general-ageing-factor/2_coloc.R", "general-ageing-factor/3_robustness_checks.R",
               "general-ageing-factor/4_figures.R", "colocalization/3_compare_with_paper.R")

  #path of this file, when it is run with source() or with Rscript
  file <- unlist(lapply(sys.frames(), function(f) f$ofile))
  if (is.null(file)) file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  folder <- dirname(normalizePath(file[1], "/"))

  old_dir <- setwd(file.path(folder, ".."))
  #a session that belongs to another renv project hands its settings to the sessions it starts
  settings <- c("RENV_PROJECT", "R_LIBS", "R_LIBS_USER", "R_LIBS_SITE", "R_PROFILE_USER")
  old <- Sys.getenv(settings, unset = NA)
  Sys.unsetenv(settings)
  on.exit({
    setwd(old_dir)
    old <- old[!is.na(old)]
    if (length(old)) do.call(Sys.setenv, as.list(old))
  })

  run <- function(script) {
    out <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), shQuote(script), stdout = TRUE, stderr = TRUE))
    cat(out, sep = "\n")
    if (!is.null(attr(out, "status"))) stop("This step stopped with an error; see the lines above.", call. = FALSE)
  }
  cat("Packages\n")
  restore <- tempfile(fileext = ".R")
  writeLines(sprintf("renv::restore(packages = %s, prompt = FALSE)", packages), restore)
  run(restore)
  for (script in scripts) {
    cat("\n", script, "\n", sep = "")
    run(file.path(folder, script))
  }
})()
