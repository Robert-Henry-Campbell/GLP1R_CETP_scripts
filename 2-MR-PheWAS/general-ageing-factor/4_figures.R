#Supplementary figures of GLP1R and the general genetic factor for age-related disease, drawn as ardmr draws those of the
#disease outcomes: forest, leave-one-out and scatter plots of the expression and T2D-scaled instruments, and locus plot
#and colocalization sensitivity plot of GLP1R expression.
#Each figure is written with its data and legend to 3-output/general-ageing-factor/figures, and copied under the paper's
#file names to 3-supplementary-figures of the paper, if that folder is there.

rm(list = ls())

script_dir <- dirname(this.path::this.path())
setwd(normalizePath(file.path(script_dir, "..", "..")))

suppressPackageStartupMessages({
  library(TwoSampleMR)
  library(ggplot2)
  library(patchwork)
  library(coloc)
})
source("2-MR-PheWAS/general-ageing-factor/functions.R")

#folder of the paper
paper_dir <- Sys.getenv("PAPER_DIR", "G:/My Drive/Documents/0Oxford_main/ARD paper/4_paper_stuff/output-revision-live-16.5.26/1-revising_ARD_paper_molecular")
paper_figures <- file.path(paper_dir, "3-supplementary-figures")
figure_dir <- file.path(out_dir, "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

#size in mm; the warnings are about the empty row between the instruments and the pooled estimates
save_plot <- function(p, name, width, height, dpi) {
  suppressWarnings(ggsave(file.path(figure_dir, paste0(name, ".png")), p, width = width, height = height, units = "mm",
                          dpi = dpi, type = "cairo"))
}
#data and legend beside the PNG, and copies for the paper; paper_data is the name of the data file there, NULL for none
finish <- function(name, data, legend, paper_data = paste0(name, "__data.csv")) {
  stem <- file.path(figure_dir, name)
  write.csv(data, paste0(stem, ".data.csv"), row.names = FALSE, na = "")
  writeLines(enc2utf8(legend), paste0(stem, ".legend.txt"), useBytes = TRUE)
  if (dir.exists(paper_figures)) {
    stopifnot(file.copy(paste0(stem, c(".png", ".legend.txt", if (!is.null(paper_data)) ".data.csv")),
                        file.path(paper_figures, c(paste0(name, c(".png", ".txt")), paper_data)), overwrite = TRUE))
  }
  cat(name, if (dir.exists(paper_figures)) "(copied to the paper)", "\n")
}

outcome <- "general factor for age-related disease"
factor_name <- "the general genetic factor for age-related disease"
population <- "the both-sex population of FinnGen, the Million Veteran Program and All of Us"
one_missing <- "One instrument (rs114977861) is not shown as it was not available in the outcome GWAS."
no_ticks <- theme(axis.ticks.y = element_line(colour = NA))

####forest, leave-one-out and scatter plots
instruments <- read.csv(file.path(out_dir, "instruments.csv"))
estimates <- read.csv(file.path(out_dir, "mr_estimates.csv"))
estimates <- estimates[estimates$variants == "all" & estimates$method != "IVW allowing for LD", ]

sets <- read.csv(text = "
set,file,exposure
expression,ardfactor-both,GLP1R expression (eQTLGen)
T2D,ardfactor-both-t2d,GLP1R (T2D-scaled)")

for (i in seq_len(nrow(sets))) {
  s <- sets[i, ]
  expression_set <- s$set == "expression"
  proxied <- if (expression_set) "GLP1R gene expression" else "GLP1R (T2D-scaled)"
  per_unit <- if (expression_set) "per 1 SD increase in whole blood GLP1R gene expression" else
    "per 1 unit decrease in log-odds of GLP1R-driven type 2 diabetes risk"
  x_units <- if (expression_set) "standard deviation of GLP1R gene expression" else
    "decrease in log-odds of GLP1R-driven type 2 diabetes risk"
  x <- instruments[instruments$set == s$set & !is.na(instruments$factor_beta), ]
  h <- with(x, data.frame(
    SNP, effect_allele.exposure = effect_allele, other_allele.exposure = other_allele, effect_allele.outcome = effect_allele,
    other_allele.outcome = other_allele, beta.exposure = beta, se.exposure = se, pval.exposure = p, beta.outcome = factor_beta,
    se.outcome = factor_se, pval.outcome = factor_p, exposure = s$exposure, outcome = outcome, id.exposure = s$set,
    id.outcome = "ardfactor", samplesize.outcome = NA, mr_keep = TRUE))
  e <- estimates[estimates$set == s$set, ]
  ivw <- e$beta[e$method == "Inverse variance weighted"]

  single <- mr_singlesnp(h)
  single$SNP <- sub("^All - Inverse variance weighted$", "All - IVW", single$SNP)
  stopifnot(abs(single$b[single$SNP == "All - IVW"] - ivw) < 1e-12)
  p <- mr_forest_plot(single)[[1]] + no_ticks + labs(x = sprintf("MR effect size for\n'%s' on\n'%s'", s$exposure, outcome))
  name <- paste0(s$file, "-forest")
  save_plot(p, name, 89, 80, 500)
  finish(name, p$data, paste(c(sprintf(paste(
    "Forest plot of proxied %1$s on %2$s. Black rows show the single-instrument Wald ratio estimate for the effect of %1$s",
    "on the general factor in %3$s. Red rows show the meta-analyzed estimate of this effect using the inverse variance",
    "weighted (IVW) method or the MR Egger method. The X axis shows the estimated effect size in SD of the general factor",
    "%4$s. Dots indicate point estimates, and wings indicate confidence intervals (1.96 standard errors to each side) of",
    "these point estimates."), proxied, factor_name, population, per_unit), if (expression_set) one_missing), collapse = " "))

  loo <- mr_leaveoneout(h)
  stopifnot(abs(loo$b[loo$SNP == "All"] - ivw) < 1e-12)
  p <- mr_leaveoneout_plot(loo)[[1]] + no_ticks +
    labs(x = sprintf("MR leave-one-out sensitivity analysis for\n'%s' on\n'%s'", s$exposure, outcome))
  name <- paste0(s$file, "-leaveoneout")
  save_plot(p, name, 89, 80, 500)
  finish(name, p$data, paste(c(sprintf(paste(
    "Leave-one-out (LOO) plot of proxied %1$s on %2$s. Black rows show the inverse variance weighted (IVW) estimate for the",
    "effect of %1$s on the general factor in %3$s, each with the named genetic instrument removed. The red row ('All') shows",
    "the IVW estimate with no instruments removed. The X-axis shows the estimated effect size in SD of the general factor",
    "%4$s. Dots indicate point estimates, and wings indicate confidence intervals (1.96 standard errors to each side) of",
    "these point estimates."), proxied, factor_name, population, per_unit), if (expression_set) one_missing), collapse = " "))

  m <- data.frame(id.exposure = s$set, id.outcome = "ardfactor", method = e$method, b = e$beta)
  p <- mr_scatter_plot(m, h)[[1]] + labs(y = "SNP effect on general factor") + theme(text = element_text(size = 10))
  name <- paste0(s$file, "-scatter")
  save_plot(p, name, 92, 100, 500)
  finish(name, p$data, paste(c(sprintf(paste(
    "Scatter and slope plot of proxied %1$s on %2$s under four MR estimators. Black dots show individual SNP associations,",
    "with the effect on the exposure on the X-axis and the effect on the outcome on the Y-axis. Grey horizontal and",
    "vertical bars through each dot show the standard error of that SNP's association with the exposure and the outcome,",
    "respectively. The X-axis units are %4$s, and the Y-axis units are standard deviation of the general factor in %3$s.",
    "The four colored lines show the estimated linear effect of a unit increase in the exposure on the outcome under",
    "inverse-variance weighted (IVW), MR-Egger, weighted median, and weighted mode estimation."),
    proxied, factor_name, population, x_units), if (expression_set) one_missing), collapse = " "))
}

####locus plot, as coloc_stacked_plot() of ardmr
d <- read_region()
d$instrument <- d$SNP %in% instruments$SNP[instruments$set == "expression"]
panel <- function(p, label) {
  x <- data.frame(position = d$pos, y = -log10(p), instrument = d$instrument)
  ggplot(x, aes(position, y)) +
    geom_point(aes(colour = instrument), size = 0.6, alpha = 0.7) +
    geom_point(data = x[x$instrument, ], shape = 18, colour = "#D55E00", size = 2.4) +
    scale_colour_manual(values = c(`FALSE` = "grey55", `TRUE` = "#D55E00"), guide = "none") +
    scale_x_continuous(breaks = seq(38.6e6, 39.4e6, 2e5)) +
    labs(x = NULL, y = label) +
    theme_bw(base_size = 9) +
    theme(panel.grid.minor = element_blank())
}
p <- (panel(d$p_expression, expression(-log[10] * "(p)" ~ "exposure")) + ggtitle(locus_id)) /
  (panel(d$p_factor, expression(-log[10] * "(p)" ~ "outcome")) + labs(x = "position (bp)"))

#the factor's effect is given without its sign
aligned <- with(d, data.frame(chr = 6, pos, snp_rs = SNP, ea_exp = assessed_allele, oa_exp = other_allele, eaf_exp = frequency,
                              beta_exp = beta, se_exp = se_expression, pval_exp = p_expression, abs_beta_out = abs_beta,
                              se_out = se_factor, pval_out = p_factor, instrument))
name <- "ardfactor-both-stacked-manhattan"
save_plot(p, name, 130, 110, 400)
finish(name, aligned, paste(sprintf(paste(
  "Stacked Manhattan plot for GLP1R gene expression and %1$s in %2$s. The top panel shows p-values for genetic associations",
  "with the GLP1R gene expression exposure phenotype (SD units). The bottom panel shows p-values for genetic associations",
  "with the general factor outcome phenotype (SD units). Both panels report association p-values in the GLP1R locus, with",
  "the X-axis representing genomic coordinates. Each dot represents an allele within the locus. The Y-Axis represents the",
  "strength of association with the relevant phenotype measured in negative log10 probability. Orange diamonds denote the",
  "variants selected as genetic instruments for the Mendelian randomization analysis. These variants are the same in both",
  "panels, allowing for a vertical comparison across traits."), factor_name, population), one_missing),
  "ardfactor-both-coloc_aligned_data.csv")

####colocalization sensitivity plot
r <- run_coloc(d)
h <- posteriors(r)
name <- "ardfactor-both-coloc_sensitivity"
by_p12 <- draw_sensitivity(r, file.path(figure_dir, paste0(name, ".png")), "GLP1R expression (eQTLGen)",
                           "General factor for age-related disease")
stopifnot(by_p12$pass == (by_p12$PP.H4.abf > by_p12$PP.H3.abf))
finish(name, plotted_values(r, by_p12), sprintf(paste(
  "Colocalization sensitivity plot of GLP1R gene expression and %1$s at the GLP1R locus in %2$s. The top-right panel shows",
  "the prior probabilities of all five hypotheses across a range of values for the shared causal SNP prior (p12, the prior",
  "probability of colocalization), while the bottom-right panel shows the posterior probability of all hypotheses given the",
  "corresponding prior. H0 through H4 represent competing hypotheses that the locus contains no causal variant (H0), a",
  "causal variant for GLP1R gene expression only (H1), a causal variant for the general factor only (H2), two distinct",
  "causal variants for GLP1R gene expression and the general factor (H3) indicating confounding by linkage disequilibrium,",
  "or a single causal variant for both GLP1R gene expression and the general factor (H4) indicating colocalization. The",
  "top- and bottom-left panels show Manhattan plots at the GLP1R locus for GLP1R gene expression and the general factor",
  "respectively. Green shading in the right-hand panels marks the values of p12 for which the colocalization check is passed",
  "(H4 > H3), here p12 above %3$s; this study used p12 = 1 \u00d7 10\u207b\u2075."),
  factor_name, population, power_of_ten(1e-5 * h[["H3"]] / h[["H4"]])), NULL)
