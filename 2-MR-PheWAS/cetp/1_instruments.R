#Instruments for CETP in the direction of a CETP inhibitor, and the regional file for colocalization
#The published effects are per SD higher CETP. Here they get the opposite sign, so that every result of the MR-PheWAS is the
#effect of an SD decrease in CETP. Alleles, frequencies, standard errors and p values stay as published.
#  Both sexes      CETP concentration in blood, Blauw et al. 2018, doi 10.1161/CIRCGEN.117.002034
#  Women and men   CETP expression in adipose tissue, Kanoni et al. 2022, doi 10.1186/s13059-022-02837-1

rm(list = ls())

if (!file.exists("2-MR-PheWAS/cetp/functions.R")) setwd(normalizePath(file.path(dirname(this.path::this.path()), "..", "..")))

source("2-MR-PheWAS/cetp/functions.R")

####instruments
published <- read.csv(file.path(data_dir, "published_instruments.csv"))
stopifnot(abs(published$F / (published$beta / published$se)^2 - 1) < 0.001)
for (group in groups) {
  x <- published[published$group == group, ]
  x$beta <- -x$beta
  write.csv(x[c("SNP", "chr", "pos", "effect_allele", "other_allele", "eaf", "beta", "se", "p", "F")],
            file.path(data_dir, paste0("instruments_", group, ".csv")), row.names = FALSE, eol = "\n")
  print(x[c("group", "SNP", "chr", "pos", "effect_allele", "other_allele", "eaf", "beta", "se", "p", "F")], row.names = FALSE)
}

####regional file: a GWAS-VCF with the effect per copy of the alternative allele
x <- read.delim(gzfile(file.path(data_dir, "cetp_region.tsv.gz")), colClasses = "character")
beta <- as.numeric(x$beta)
#the study calls six variants exm-rs...; their rs numbers are the names used elsewhere
snp <- sub("^exm-rs", "rs", x$SNP)
stopifnot(!anyDuplicated(snp), !is.unsorted(as.integer(x$pos)), published$SNP %in% snp)
vcf <- c(
  "##fileformat=VCFv4.2",
  "##GenomeBuild=GRCh37",
  "##contig=<ID=16>",
  "##FORMAT=<ID=ES,Number=A,Type=Float,Description=\"Effect per copy of ALT, in SD decrease of CETP concentration\">",
  "##FORMAT=<ID=SE,Number=A,Type=Float,Description=\"Standard error of ES\">",
  "##FORMAT=<ID=LP,Number=A,Type=Float,Description=\"-log10 p-value\">",
  "##FORMAT=<ID=AF,Number=A,Type=Float,Description=\"Frequency of ALT\">",
  "##FORMAT=<ID=SS,Number=A,Type=Float,Description=\"Sample size\">",
  "##FORMAT=<ID=SI,Number=A,Type=Float,Description=\"Imputation quality\">",
  paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "CETP"), collapse = "\t"),
  paste(x$chr, x$pos, snp, x$other_allele, x$effect_allele, ".", "PASS", ".", "ES:SE:LP:AF:SS:SI",
        paste(sprintf("%.8g", -beta), x$se, x$log10p, x$eaf, x$n, x$info, sep = ":"), sep = "\t"))
plain <- tempfile(fileext = ".vcf")
con <- file(plain, "wb")
writeLines(vcf, con, sep = "\n")
close(con)
regional_file <- file.path(data_dir, "cetp_protein.vcf.gz")
Rsamtools::bgzip(plain, regional_file, overwrite = TRUE)
Rsamtools::indexTabix(regional_file, format = "vcf")
cat("Regional file:", nrow(x), "variants\n")
