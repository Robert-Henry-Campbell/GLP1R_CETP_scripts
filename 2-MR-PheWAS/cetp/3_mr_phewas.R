#MR-PheWAS of CETP in the direction of a CETP inhibitor: every effect is per SD decrease in CETP
#  Both sexes      CETP concentration in blood, three instruments, diseases of Pan-UKB
#  Women and men   CETP expression in adipose tissue, one instrument, diseases of the Neale lab
#Run 2_fill_cache.R first. The run takes about an hour and needs the internet, because colocalization fetches regional
#statistics from Pan-UKB. The results go to <ARDMR_CACHE_DIR>/output/cetp-reduction/<both, female or male>/EUR/<run id>.

rm(list = ls())

if (!file.exists("2-MR-PheWAS/cetp/functions.R")) setwd(normalizePath(file.path(dirname(this.path::this.path()), "..", "..")))

source("2-MR-PheWAS/cetp/functions.R")
load_ardmr()

#a group, with its instruments in the format of ardmr
group <- function(sex, ...) {
  x <- read_instruments(sex)
  exposure <- data.frame(id.exposure = "CETP", exposure = "CETP reduction", SNP = x$SNP, effect_allele.exposure = x$effect_allele,
                         other_allele.exposure = x$other_allele, eaf.exposure = x$eaf, beta.exposure = x$beta,
                         se.exposure = x$se, pval.exposure = x$p, F = x$F)
  list(sex = sex, ancestry = "EUR", exposure_snps = exposure, ...)
}
regional_file <- normalizePath(file.path(data_dir, "cetp_protein.vcf.gz"))
checks <- c("egger_intercept", "egger_slope_agreement", "weighted_median", "weighted_mode", "steiger_direction", "leave_one_out",
            "ivw_Q", "ivw_I2")

#the standard errors of the weighted median and mode come from random draws
set.seed(1)

####both sexes: the instruments pass p < 5e-8, a minor allele frequency of at least 5% and F of at least 10; the study selected
####them as independent signals, so they are not clumped again
ard_compare(
  exposure                    = "CETP reduction",
  exposure_units              = "SD decrease in CETP concentration",
  groups                      = list(eur_both = group("both", exposure_sumstats = regional_file)),
  sensitivity_enabled         = c(checks, "coloc"),
  sensitivity_pass_min        = 5,
  Multiple_testing_correction = "BH",
  clump_opts                  = list(already_clumped = TRUE, p_backoff = 5e-8, f_threshold = 10, maf_min = 0.05,
                                     drop_palindromic = TRUE),
  force_refresh               = FALSE,
  verbose                     = TRUE,
  confirm                     = "no"
)

####women and men: one instrument, chosen for its colocalization with blood lipids, so there is no filter on p or F. The checks
####need at least two instruments and do not apply; every disease is reported
ard_compare(
  exposure                    = "CETP reduction",
  exposure_units              = "SD decrease in CETP expression",
  groups                      = list(eur_female = group("female"), eur_male = group("male")),
  sensitivity_enabled         = checks,
  sensitivity_pass_min        = 5,
  Multiple_testing_correction = "BH",
  clump_opts                  = list(already_clumped = TRUE, already_p_filtered = TRUE, f_threshold = 0, maf_min = 0.05),
  force_refresh               = FALSE,
  verbose                     = TRUE,
  confirm                     = "no"
)
