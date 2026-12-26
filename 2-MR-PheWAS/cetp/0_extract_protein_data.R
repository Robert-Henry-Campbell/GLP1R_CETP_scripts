#Extracts the CETP region from the GWAS of CETP concentration in blood (Blauw et al. 2018, doi 10.1161/CIRCGEN.117.002034)
#Only needed to rebuild data/cetp_region.tsv.gz, which is part of the repository.
#  CETP_GWAS_FILE   GWAS-VCF of the published summary statistics, with its tabix index (GRCh37). ES is the effect of the ALT
#                   allele in SD of CETP concentration, LP -log10 p, AF the frequency of ALT, SS the sample size and SI the
#                   imputation quality

rm(list = ls())

if (!file.exists("2-MR-PheWAS/cetp/functions.R")) setwd(normalizePath(file.path(dirname(this.path::this.path()), "..", "..")))

source("2-MR-PheWAS/cetp/functions.R")
gwas_file <- Sys.getenv("CETP_GWAS_FILE", "CETP_sumstats_from_BLAUW.vcf.bgz")

#500 kb on both sides of the instruments
instruments <- read.csv(file.path(data_dir, "published_instruments.csv"))
position <- range(instruments$pos[instruments$group == "both"]) + c(-1, 1) * 500000
region <- GenomicRanges::GRanges("16", IRanges::IRanges(position[1], position[2]))

x <- do.call(rbind, strsplit(Rsamtools::scanTabix(gwas_file, param = region)[[1]], "\t", fixed = TRUE))
stopifnot(x[, 9] == "ES:SE:LP:AF:SS:SI")
values <- apply(do.call(rbind, strsplit(x[, 10], ":", fixed = TRUE)), 2, trimws)
x <- data.frame(chr = x[, 1], pos = x[, 2], SNP = x[, 3], other_allele = x[, 4], effect_allele = x[, 5], beta = values[, 1],
                se = values[, 2], log10p = values[, 3], eaf = values[, 4], n = values[, 5], info = values[, 6])
con <- gzfile(file.path(data_dir, "cetp_region.tsv.gz"), "wb")
write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE, eol = "\n")
close(con)
cat("CETP region 16:", paste(format(position, big.mark = ","), collapse = "-"), ": ", nrow(x), " variants\n", sep = "")
