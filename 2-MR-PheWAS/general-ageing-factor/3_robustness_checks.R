#The robustness checks of the MR-PheWAS, with the criteria of ardmr (mr_business_logic.R), applied to the estimates on
#the general genetic factor for age-related disease. Gives the two blocks of supplementary table glp1r-sensitivity.

rm(list = ls())

script_dir <- dirname(this.path::this.path())
setwd(normalizePath(file.path(script_dir, "..", "..")))

source("2-MR-PheWAS/general-ageing-factor/functions.R")

estimates <- read.csv(file.path(out_dir, "mr_estimates.csv"))
leave_one_out <- read.csv(file.path(out_dir, "leave_one_out.csv"))
instruments <- read.csv(file.path(out_dir, "instruments.csv"))
coloc <- read.csv(file.path(out_dir, "coloc.csv"))
coloc <- coloc[coloc$p12 == 1e-5, ]

####numbers as written in the table
minus <- function(x) sub("^-", "\u2212", x)
three_digits <- function(x) minus(formatC(x, digits = 3, format = "fg", flag = "#"))
three_decimals <- function(x) minus(sprintf("%.3f", x))
signed <- function(x) paste0(if (x > 0) "+", three_digits(x))

check_set <- function(set) {
  e <- estimates[estimates$set == set & estimates$variants == "all", ]
  get <- function(method) e[e$method == method, ]
  ivw <- get("Inverse variance weighted")
  egger <- get("MR Egger")
  x <- instruments[instruments$set == set & !is.na(instruments$factor_beta), ]
  i2_gx <- TwoSampleMR::Isq(x$beta, x$se)

  #weighted median and weighted mode: same sign as the IVW estimate and within one standard error of it
  near_ivw <- function(b) sign(b) == sign(ivw$beta) && abs(b - ivw$beta) <= ivw$se
  near_text <- function(name, b) sprintf("\u03b2_%s = %s (\u0394\u03b2 = %s, SE_IVW = %s)", name, signed(b),
                                         three_decimals(b - ivw$beta), three_decimals(ivw$se))
  row <- function(check, criterion, result, passed) {
    data.frame(set, check, criterion, result, status = if (is.na(passed)) "Not attempted" else if (passed) "Pass" else "Fail")
  }
  median <- get("Weighted median")$beta
  mode <- get("Weighted mode")$beta
  flips <- any(sign(leave_one_out$beta[leave_one_out$set == set]) != sign(ivw$beta))
  rbind(
    row("Egger intercept", "intercept p \u2265 0.05", paste("p =", three_decimals(egger$egger_intercept_p)),
        egger$egger_intercept_p >= 0.05),
    row("Egger slope agreement", "Egger, IVW \u03b2 sign concordance (auto-pass if I\u00b2_GX < 0.60)",
        sprintf("\u03b2_Egger = %s, (I\u00b2_GX = %s)", signed(egger$beta), three_decimals(i2_gx)),
        i2_gx < 0.6 || sign(egger$beta) == sign(ivw$beta)),
    row("Weighted median", "WMed, IVW \u03b2 sign concordance & |\u0394\u03b2| \u2264 SE_IVW", near_text("WMed", median), near_ivw(median)),
    row("Weighted mode", "WMode, IVW \u03b2 sign concordance & |\u0394\u03b2| \u2264 SE_IVW", near_text("WMode", mode), near_ivw(mode)),
    row("IVW Q", "Q p \u2265 0.05", paste("Q p =", three_decimals(ivw$Q_p)), ivw$Q_p >= 0.05),
    row("IVW I\u00b2", "I\u00b2 \u2264 50%", sprintf("I\u00b2 = %.1f%%", 100 * ivw$I2), 100 * ivw$I2 <= 50),
    row("Steiger direction", "fail-fraction \u2264 0.30", "NA", NA),
    row("Leave one out (LOO)", "no IVW sign flip", paste("loo_flip =", flips), !flips),
    #the full T2D GWAS is not openly available, so colocalization was run for the expression set only
    row("Colocalization (coloc.abf)", "PP.H4 > PP.H3; attempted only if IVW p < 0.05",
        if (set == "expression") {
          sprintf("IVW p = %s (attempted); PP.H4 = %s, PP.H3 = %s", gsub(" ", "", power_of_ten(ivw$p)), three_digits(coloc$H4), three_digits(coloc$H3))
        } else "Not run; full T2D GWAS not available",
        if (set == "expression") coloc$pass_H4_above_H3 else NA))
}
checks <- rbind(check_set("expression"), check_set("T2D"))

write.csv(checks, file.path(out_dir, "robustness_checks.csv"), row.names = FALSE, fileEncoding = "UTF-8")
options(width = 200)
print(checks[-3], right = FALSE, row.names = FALSE)
for (set in unique(checks$set)) {
  status <- checks$status[checks$set == set]
  cat(sprintf("%s: %d / %d pass\n", set, sum(status == "Pass"), sum(status != "Not attempted")))
}
