#Colocalization sensitivity plots: five supplementary figures and the CETP plot of CETP-angina-sensitivity.pptx
#Each figure is written with its data and legend to 3-output/colocalization/figures. The five supplementary figures are
#also copied to 3-supplementary-figures of the paper, if that folder is there.

rm(list = ls())

script_dir <- dirname(this.path::this.path())
setwd(normalizePath(file.path(script_dir, "..", "..")))

library(coloc)
source("2-MR-PheWAS/colocalization/functions.R")

#folder of the paper
paper_dir <- Sys.getenv("PAPER_DIR", "G:/My Drive/Documents/0Oxford_main/ARD paper/4_paper_stuff/output-revision-live-16.5.26/1-revising_ARD_paper_molecular")
paper_figures <- file.path(paper_dir, "3-supplementary-figures")
figure_dir <- file.path(out_dir, "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

#the n84-fem files of the paper hold the both-sex result
figures <- read.csv(text = "
file,run,sex,icd10,population,title,name
m15-both,glp1r-expression,both,M15,both-sex,M15 Polyarthrosis,polyarthrosis
e10-both,glp1r-expression,both,E10,both-sex,E10 Insulin-dependent diabetes mellitus,insulin-dependent diabetes mellitus
n84-fem,glp1r-expression,both,N84,female,N84 Polyp of female genital tract,polyp of female genital tract
c79-fem,glp1r-expression,female,C79,female,C79 Secondary malignant neoplasm of other sites,secondary malignant neoplasm of other and unspecified sites
i31-fem,glp1r-expression,female,I31,female,I31 Other diseases of pericardium,other diseases of pericardium
i20-cetp,cetp,both,I20,both-sex,I20 Angina pectoris,angina pectoris")

legend_text <- function(f, p12_limit, last_point_only) {
  exposure <- if (f$run == "cetp") "CETP protein concentration" else "GLP1R gene expression"
  locus <- if (f$run == "cetp") "CETP" else "GLP1R"
  sprintf(paste(
    "Colocalization sensitivity plot of %1$s and %2$s at the %3$s locus in the %4$s population of UK Biobank (UKB).",
    "The top-right panel shows the prior probabilities of all five hypotheses across a range of values for the shared",
    "causal SNP prior (p12, the prior probability of colocalization), while the bottom-right panel shows the posterior",
    "probability of all hypotheses given the corresponding prior. H0 through H4 represent competing hypotheses that the",
    "locus contains no causal variant (H0), a causal variant for %1$s only (H1), a causal variant for %2$s only (H2),",
    "two distinct causal variants for %1$s and %2$s (H3) indicating confounding by linkage disequilibrium, or a single",
    "causal variant for both %1$s and %2$s (H4) indicating colocalization. The top- and bottom-left panels show",
    "Manhattan plots at the %3$s locus for %1$s and %2$s respectively. Green shading in the right-hand panels marks the",
    "values of p12 for which the colocalization check is passed (H4 > H3), here p12 above %5$s%6$s; this study used",
    "p12 = 1 \u00d7 10\u207b\u2075."), exposure, f$name, locus, f$population, power_of_ten(p12_limit),
    if (last_point_only) " (the green line at the right edge)" else "")
}

for (i in seq_len(nrow(figures))) {
  f <- figures[i, ]
  run <- runs[runs$run == f$run & runs$sex == f$sex, ]
  data <- read_run(f$run, f$sex)
  r <- run_coloc(data, f$icd10, run$n_exposure, run$effect_scale)
  h <- posteriors(r)
  stem <- file.path(figure_dir, paste0(f$file, "-coloc_sensitivity"))
  by_p12 <- draw_sensitivity(r, paste0(stem, ".png"), run$exposure, f$title)

  write.csv(plotted_values(r, by_p12), paste0(stem, ".data.csv"), row.names = FALSE, na = "")

  text <- legend_text(f, priors$p12 * h[["H3"]] / h[["H4"]], sum(by_p12$pass) == 1)
  writeLines(enc2utf8(text), paste0(stem, ".legend.txt"), useBytes = TRUE)

  to_paper <- f$run != "cetp" && dir.exists(paper_figures)
  if (to_paper) stopifnot(file.copy(paste0(stem, ".png"), paper_figures, overwrite = TRUE))
  cat(sprintf("%s: H1 %.4f, H3 %.4f, H4 %.4f; H4 > H3 when p12 is above %.1e%s\n", f$file, h[["H1"]], h[["H3"]],
              h[["H4"]], priors$p12 * h[["H3"]] / h[["H4"]], if (to_paper) "; copied to the paper" else ""))
}
