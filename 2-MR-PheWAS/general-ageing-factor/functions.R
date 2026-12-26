#Settings and functions shared by the scripts of this folder.

data_dir <- "2-MR-PheWAS/general-ageing-factor/data"
out_dir  <- "3-output/general-ageing-factor"

#region for colocalization: GLP1R exons (chr6, GRCh37) and 500 kb on either side
window <- c(39016574, 39055519) + c(-500000, 500000)
locus_id <- sprintf("chr6_%.0f_%.0f", window[1], window[2])

#effect per allele, in SD of expression, from the Z score, sample size and allele frequency (Zhu et al. 2016)
per_allele <- function(z, n, frequency) {
  se <- 1 / sqrt(2 * frequency * (1 - frequency) * (n + z^2))
  data.frame(beta = z * se, se = se)
}

#eQTLGen statistics of GLP1R expression as per-allele effects of the assessed allele, with eQTLGen's allele frequencies;
#variants that are in both eQTLGen and 1000 Genomes and have a frequency in eQTLGen
read_expression <- function() {
  x <- merge(read.csv(file.path(data_dir, "eqtlgen_glp1r.csv.gz")), read.csv(file.path(data_dir, "1000g_eur.csv.gz")),
             by = c("SNP", "pos"))
  f <- read.delim(gzfile("2-MR-PheWAS/glp1r-expression/data/eqtlgen_allele_frequencies.tsv.gz"))
  x <- merge(x, f[!is.na(f$AlleleB_all), c("SNP", "hg19_pos", "AlleleA", "AlleleB", "AlleleB_all")], by = "SNP")
  stopifnot(x$pos == x$hg19_pos, x$assessed_allele == x$AlleleB | x$assessed_allele == x$AlleleA)
  x$frequency <- ifelse(x$assessed_allele == x$AlleleB, x$AlleleB_all, 1 - x$AlleleB_all)
  cbind(x, per_allele(x$z, x$n, x$frequency))
}

#variants of the region with statistics for GLP1R expression and for the factor
read_region <- function() {
  factor_gwas <- read.csv(file.path(data_dir, "factor_region.csv.gz"))
  expression <- read_expression()
  d <- merge(expression, factor_gwas, by = c("SNP", "pos"), suffixes = c("_expression", "_factor"))
  d <- d[order(d$pos), ]
  stopifnot(!anyDuplicated(d$SNP), nrow(d) == sum(factor_gwas$SNP %in% expression$SNP), nrow(d) == 3232)
  d
}

#coloc.abf of GLP1R expression and the factor. Both traits have an SD of 1; 39,086 is the effective sample size of the
#factor GWAS.
run_coloc <- function(d, p12 = 1e-5) {
  trait <- function(beta, se, n) list(beta = beta, varbeta = se^2, type = "quant", sdY = 1, N = n,
                                      MAF = pmin(d$frequency, 1 - d$frequency), snp = d$SNP, position = d$pos)
  capture.output(r <- suppressWarnings(coloc::coloc.abf(
    trait(d$beta, d$se_expression, max(d$n)), trait(d$abs_beta, d$se_factor, 39086), p1 = 1e-4, p2 = 1e-4, p12 = p12)))
  r
}

#functions of the colocalization folder: H0 to H4 of a result, the sensitivity plot and its values, 4.9e-05 as 4.9 x 10^-5
coloc_functions <- new.env()
sys.source("2-MR-PheWAS/colocalization/functions.R", coloc_functions)
posteriors <- coloc_functions$posteriors
draw_sensitivity <- coloc_functions$draw_sensitivity
plotted_values <- coloc_functions$plotted_values
power_of_ten <- coloc_functions$power_of_ten
