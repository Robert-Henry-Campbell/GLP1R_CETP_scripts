#Extracts the GLP1R expression data from the eQTLGen files
#Only needed to rebuild data/, which is part of the repository. A part is skipped if its source is not on the computer.
#  EQTLGEN_FILE      eQTLGen full cis-eQTL file, https://download.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/cis-eQTLs_full_20180905.txt.gz
#  EQTLGEN_AF_FILE   eQTLGen allele frequencies, https://download.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/2018-07-18_SNP_AF_for_AlleleB_combined_allele_counts_and_MAF_pos_added.txt.gz
#  REGIONAL_FILE     GWAS-VCF of the GLP1R region, for the list of variants with their reference and alternative alleles

rm(list = ls())

if (!file.exists("2-MR-PheWAS/glp1r-expression/functions.R")) setwd(normalizePath(file.path(dirname(this.path::this.path()), "..", "..")))

source("2-MR-PheWAS/glp1r-expression/functions.R")
eqtlgen_file <- Sys.getenv("EQTLGEN_FILE", "cis-eQTLs_full_20180905.txt.gz")
frequency_file <- Sys.getenv("EQTLGEN_AF_FILE", "2018-07-18_SNP_AF_for_AlleleB_combined_allele_counts_and_MAF_pos_added.txt.gz")
regional_file <- Sys.getenv("REGIONAL_FILE", "glp1r-eqtlgen-sumstats-gwas.vcf.gz")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

save_gz <- function(lines, name) {
  con <- gzfile(file.path(data_dir, name), "wb")
  writeLines(lines, con, sep = "\n")
  close(con)
}

#header and rows of a large text file for which keep() is true
read_rows <- function(file, keep) {
  con <- gzfile(file, "rt")
  on.exit(close(con))
  header <- readLines(con, 1)
  rows <- character()
  while (length(x <- readLines(con, 1e6))) rows <- c(rows, x[keep(x)])
  c(header, rows)
}

####eQTLGen: the rows of GLP1R, as published
if (file.exists(eqtlgen_file)) {
  x <- read_rows(eqtlgen_file, function(x) grepl("\tENSG00000112164\t", x, fixed = TRUE))
  save_gz(x, "eqtlgen_cis_glp1r.tsv.gz")
  cat("eQTLGen:", length(x) - 1, "variants\n")
} else cat("eQTLGen: skipped\n")
eqtlgen <- read.delim(gzfile(file.path(data_dir, "eqtlgen_cis_glp1r.tsv.gz")))

####eQTLGen: allele frequencies of these variants, as published
if (file.exists(frequency_file)) {
  x <- read_rows(frequency_file, function(x) sub("\t.*", "", x) %in% eqtlgen$SNP)
  save_gz(x, "eqtlgen_allele_frequencies.tsv.gz")
  cat("eQTLGen allele frequencies:", length(x) - 1, "variants\n")
} else cat("eQTLGen allele frequencies: skipped\n")

####variants of the regional file for colocalization
if (file.exists(regional_file)) {
  x <- read.delim(gzfile(regional_file), comment.char = "#", header = FALSE)
  x <- c("pos\tSNP\tref\talt", paste(x$V2, x$V3, x$V4, x$V5, sep = "\t"))
  save_gz(x, "region_variants.tsv.gz")
  cat("Regional file:", length(x) - 1, "variants\n")
} else cat("Regional file: skipped\n")
