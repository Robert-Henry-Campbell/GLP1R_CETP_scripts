#Settings and functions shared by the scripts of this folder.

data_dir <- "2-MR-PheWAS/glp1r-expression/data"
out_dir  <- "3-output/glp1r-expression"

#folder in which ardmr keeps its downloads, saved effects and runs
if (!nzchar(Sys.getenv("ARDMR_CACHE_DIR"))) Sys.setenv(ARDMR_CACHE_DIR = "C:\\Users\\Robert\\Downloads\\ardmr")

#where ardmr saves the effects of the instruments on the diseases, one file per disease (both sexes: Pan-UKB; women and men:
#Neale lab)
effect_folders <- c(both = "panukb_outcome_snps/EUR", female = "neale_outcome_snps/female", male = "neale_outcome_snps/male")

#folder of an MR-PheWAS run: this one, and the runs of the T2D-scaled and BMI-scaled instruments
run_ids <- c(expression = "00000__e0b85", t2d = "00000__2a502", bmi = "00000__70314")
run_folder <- function(group, set = "expression") {
  exposure <- c(expression = "glp1r-expression", t2d = "0_revision_results/glp1r-t2d-path", bmi = "0_revision_results/glp1r-bmi-path")
  file.path(Sys.getenv("ARDMR_CACHE_DIR"), "output", exposure[[set]], group, "EUR", run_ids[[set]])
}

#ardmr: from the source folder in ARDMR_SOURCE if this is set, otherwise the installed package (version in renv.lock)
load_ardmr <- function() {
  source_dir <- Sys.getenv("ARDMR_SOURCE")
  if (nzchar(source_dir)) devtools::load_all(source_dir, quiet = TRUE) else library(ardmr)
}

#instrument selection: genome-wide significant variants with a minor allele frequency of at least 5%, without ambiguous
#palindromes, clumped at r2 < 0.1 in 1000 Genomes Europeans, F of at least 10
clump_opts <- list(
  already_clumped    = FALSE,
  already_p_filtered = FALSE,
  p_backoff          = c(5e-8, 1e-6),
  r2                 = 0.1,
  kb                 = 1000,
  f_threshold        = 10,
  maf_min            = 0.05,
  drop_palindromic   = TRUE
)

#effect per copy of the allele, in SD of expression, from the Z score, sample size and allele frequency (Zhu et al. 2016,
#doi 10.1038/ng.3538)
per_allele <- function(z, n, frequency) {
  se <- 1 / sqrt(2 * frequency * (1 - frequency) * (n + z^2))
  data.frame(beta = z * se, se = se)
}

#eQTLGen statistics of GLP1R expression as effects per copy of the assessed allele, with eQTLGen's allele frequencies;
#variants without a frequency are left out
read_expression <- function() {
  x <- read.delim(gzfile(file.path(data_dir, "eqtlgen_cis_glp1r.tsv.gz")))
  f <- read.delim(gzfile(file.path(data_dir, "eqtlgen_allele_frequencies.tsv.gz")))
  x <- merge(x, f[!is.na(f$AlleleB_all), ], by = "SNP")
  stopifnot(!anyDuplicated(x$SNP), x$SNPPos == x$hg19_pos,
            (x$AssessedAllele == x$AlleleB & x$OtherAllele == x$AlleleA) |
              (x$AssessedAllele == x$AlleleA & x$OtherAllele == x$AlleleB))
  eaf <- ifelse(x$AssessedAllele == x$AlleleB, x$AlleleB_all, 1 - x$AlleleB_all)
  x <- data.frame(SNP = x$SNP, chr = x$SNPChr, pos = x$SNPPos, effect_allele = x$AssessedAllele, other_allele = x$OtherAllele,
                  eaf, per_allele(x$Zscore, x$NrSamples, eaf), p = x$Pvalue, n = x$NrSamples, z = x$Zscore)
  x[order(x$p, x$pos), ]
}
