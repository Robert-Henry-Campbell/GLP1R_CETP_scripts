#MR-PheWAS of GLP1R expression in blood: both sexes (Pan-UKB), women and men (Neale lab)
#Run 2_fill_cache.R first. The run takes about four hours and needs the internet, because colocalization fetches regional
#statistics from Pan-UKB. The results go to <ARDMR_CACHE_DIR>/output/glp1r-expression/<both, female or male>/EUR/<run id>.

rm(list = ls())

if (!file.exists("2-MR-PheWAS/glp1r-expression/functions.R")) setwd(normalizePath(file.path(dirname(this.path::this.path()), "..", "..")))

source("2-MR-PheWAS/glp1r-expression/functions.R")
load_ardmr()

#candidate instruments and regional file, the same for every group; ardmr selects the instruments
candidates <- read.csv(file.path(data_dir, "instrument_candidates.csv"))
regional_file <- normalizePath(file.path(data_dir, "glp1r_expression.vcf.gz"))
group <- function(sex) list(sex = sex, ancestry = "EUR", exposure_snps = candidates, exposure_sumstats = regional_file)

#Pan-UKB and the Neale lab cannot be mixed in one call
for (groups in list(list(eur_both = group("both")), list(eur_female = group("female"), eur_male = group("male")))) {
  ard_compare(
    exposure                    = "GLP1R Expression",
    exposure_units              = "SD Gene Expression",
    groups                      = groups,
    sensitivity_enabled         = c("egger_intercept", "egger_slope_agreement", "weighted_median", "weighted_mode",
                                    "steiger_direction", "leave_one_out", "ivw_Q", "ivw_I2", "coloc"),
    sensitivity_pass_min        = 6,
    Multiple_testing_correction = "BH",
    clump_opts                  = clump_opts,
    force_refresh               = FALSE,
    verbose                     = TRUE,
    confirm                     = "no"
  )
}
