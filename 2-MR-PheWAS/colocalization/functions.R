#Settings and functions shared by scripts 1 to 3.

data_dir <- "2-MR-PheWAS/colocalization/data"
out_dir  <- "3-output/colocalization"

#the five MR-PheWAS runs with colocalization
runs <- read.csv(file.path(data_dir, "runs.csv"))

#priors of the paper (coloc defaults)
priors <- list(p1 = 1e-4, p2 = 1e-4, p12 = 1e-5)

#data of one run: results (one row per outcome), snps (one row per SNP), outcome_snps (one row per outcome and SNP)
read_run <- function(run, sex) {
  tag <- paste(run, sex, sep = "_")
  list(results = read.csv(file.path(data_dir, paste0("results_", tag, ".csv"))),
       snps = read.csv(file.path(data_dir, paste0("snps_", tag, ".csv.gz"))),
       outcome_snps = read.csv(file.path(data_dir, paste0("outcome_snps_", tag, ".csv.gz"))))
}

#coloc.abf for one outcome, with the inputs that ardmr gives it. Neale lab effects are risk differences: with
#log_odds = TRUE, effect and standard error are divided by s(1 - s), s being the case fraction, which gives log odds
#ratios, the scale that coloc.abf assumes for a case-control trait.
run_coloc <- function(data, icd10, n_exposure, effect_scale, log_odds = TRUE) {
  o <- data$outcome_snps[data$outcome_snps$icd10 == icd10, ]
  d <- cbind(data$snps[match(o$pos, data$snps$pos), ], o[c("beta_out", "se_out", "eaf_out")])
  counts <- data$results[data$results$icd10 == icd10, c("n_cases", "n_controls")]
  s <- counts$n_cases / (counts$n_cases + counts$n_controls)
  k <- if (effect_scale == "risk difference" && log_odds) s * (1 - s) else 1
  maf <- function(eaf) {
    m <- pmin(eaf, 1 - eaf)
    ifelse(is.na(m) | m <= 0, 0.05, m)
  }
  id <- paste0("chr", d$chr, "_", d$pos)
  exposure <- list(beta = d$beta_exp, varbeta = d$se_exp^2, MAF = maf(d$eaf_exp), N = n_exposure, type = "quant",
                   snp = id, position = d$pos)
  outcome <- list(beta = d$beta_out / k, varbeta = (d$se_out / k)^2, MAF = maf(d$eaf_out),
                  N = counts$n_cases + counts$n_controls, type = "cc", s = s, snp = id, position = d$pos)
  capture.output(r <- suppressWarnings(coloc::coloc.abf(exposure, outcome, p1 = priors$p1, p2 = priors$p2, p12 = priors$p12)))
  r
}

#posterior probabilities H0 to H4
posteriors <- function(r) setNames(as.numeric(r$summary[paste0("PP.H", 0:4, ".abf")]), paste0("H", 0:4))

#6.0e-06 as 6.0 x 10^-6 with superscript digits
power_of_ten <- function(x) {
  e <- floor(log10(x))
  digits <- c("\u2070", "\u00b9", "\u00b2", "\u00b3", "\u2074", "\u2075", "\u2076", "\u2077", "\u2078", "\u2079")
  sprintf("%.1f \u00d7 10\u207b%s", x / 10^e, digits[abs(e) + 1])
}

#The four-panel plot of coloc::sensitivity(), drawn as ardmr draws it: trait names above the two Manhattan plots, a wider
#left margin and a plain label on the p12 axis. coloc has no arguments for these, so its function is run in an
#environment where title(), par(), matplot() and manh.plot() make the changes. Returns the posteriors for each p12.
draw_sensitivity <- function(r, file, exposure_label, outcome_label, rule = "H4 > H3") {
  wrapped <- function(x) paste(strwrap(x, width = 25), collapse = "\n")
  e <- new.env(parent = asNamespace("coloc"))
  e$title <- function(main = NULL, sub = NULL, ...) {
    if (!is.null(sub)) return(invisible(NULL))
    if (startsWith(main, "trait 1")) main <- wrapped(exposure_label)
    if (startsWith(main, "trait 2")) main <- wrapped(outcome_label)
    graphics::title(main = main, ...)
  }
  e$par <- function(...) {
    a <- list(...)
    if (length(a$mar) == 4 && all(a$mar == c(3, 3, 2, 1))) a$mar <- c(4, 4.4, 3, 1)
    do.call(graphics::par, a)
  }
  e$matplot <- function(..., xlab) graphics::matplot(..., xlab = "Shared causal SNP prior (p12)")
  e$manh.plot <- function(...) {
    old <- graphics::par(mgp = c(1.7, 0.4, 0))
    on.exit(graphics::par(old))
    getFromNamespace("manh.plot", "coloc")(...)
  }
  draw <- coloc::sensitivity
  environment(draw) <- e
  png(file, width = 7.2, height = 5.4, units = "in", res = 400, type = "cairo")
  on.exit(dev.off())
  suppressMessages(draw(r, rule = rule))
}

#values of the four panels, one row per point; by_p12 is the result of draw_sensitivity()
plotted_values <- function(r, by_p12) {
  p <- function(z) -(pnorm(-abs(z), log.p = TRUE) + log(2)) / log(10)
  s <- r$results
  n <- r$summary[["nsnps"]]
  prior <- data.frame(H1 = n * priors$p1, H2 = n * priors$p2, H3 = n * (n - 1) * priors$p1 * priors$p2, H4 = n * by_p12$p12)
  prior <- cbind(H0 = 1 - rowSums(prior), prior)
  long <- function(x, panel, quantity) data.frame(
    panel = panel, series = rep(paste0("H", 0:4), each = nrow(x)), x = rep(by_p12$p12, 5), x_quantity = "p12",
    y = unlist(x, use.names = FALSE), y_quantity = quantity, SNP_PP_H4 = NA, H4_above_H3 = rep(by_p12$pass, 5))
  manhattan <- function(z, panel) data.frame(
    panel = panel, series = s$snp, x = s$position, x_quantity = "position (bp, GRCh37)", y = p(z),
    y_quantity = "-log10(p)", SNP_PP_H4 = s$SNP.PP.H4, H4_above_H3 = NA)
  rbind(manhattan(s$z.df1, "top left"), manhattan(s$z.df2, "bottom left"), long(prior, "top right", "prior probability"),
        long(by_p12[paste0("PP.H", 0:4, ".abf")], "bottom right", "posterior probability"))
}
