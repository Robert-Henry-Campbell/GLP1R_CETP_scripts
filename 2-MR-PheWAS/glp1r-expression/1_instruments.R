#Instruments for GLP1R expression in blood (eQTLGen) and the regional file for colocalization

rm(list = ls())

if (!file.exists("2-MR-PheWAS/glp1r-expression/functions.R")) setwd(normalizePath(file.path(dirname(this.path::this.path()), "..", "..")))

source("2-MR-PheWAS/glp1r-expression/functions.R")
load_ardmr()

expression <- read_expression()

####candidate instruments, P < 1e-6, for ardmr
x <- expression[expression$p < 1e-6, ]
candidates <- data.frame(
  id.exposure = "GLP1R_eQTL", exposure = "GLP1R expression (eQTLGen)", SNP = x$SNP, effect_allele.exposure = x$effect_allele,
  other_allele.exposure = x$other_allele, eaf.exposure = x$eaf, beta.exposure = x$beta, se.exposure = x$se,
  pval.exposure = x$p, F = (x$beta / x$se)^2)
write.csv(candidates, file.path(data_dir, "instrument_candidates.csv"), row.names = FALSE)

####regional file: a GWAS-VCF with the effect per copy of the alternative allele
region <- read.delim(gzfile(file.path(data_dir, "region_variants.tsv.gz")), colClasses = c(ref = "character", alt = "character"))
x <- expression[match(region$SNP, expression$SNP), ]
stopifnot(!anyNA(x$SNP), x$pos == region$pos, x$effect_allele == region$alt, x$other_allele == region$ref, !is.unsorted(region$pos))
g <- function(x) sprintf("%.6g", x)
vcf <- c(
  "##fileformat=VCFv4.2",
  "##GenomeBuild=GRCh37",
  "##contig=<ID=6>",
  "##FORMAT=<ID=ES,Number=A,Type=Float,Description=\"Effect on GLP1R expression per copy of ALT, in SD\">",
  "##FORMAT=<ID=SE,Number=A,Type=Float,Description=\"Standard error of ES\">",
  "##FORMAT=<ID=LP,Number=A,Type=Float,Description=\"-log10 p-value\">",
  "##FORMAT=<ID=AF,Number=A,Type=Float,Description=\"Frequency of ALT in eQTLGen\">",
  "##FORMAT=<ID=SS,Number=A,Type=Integer,Description=\"Sample size of the variant\">",
  paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "GLP1R"), collapse = "\t"),
  paste(x$chr, region$pos, region$SNP, region$ref, region$alt, ".", "PASS", ".", "ES:SE:LP:AF:SS",
        paste(g(x$beta), g(x$se), g(-log10(x$p)), g(x$eaf), x$n, sep = ":"), sep = "\t"))
plain <- tempfile(fileext = ".vcf")
con <- file(plain, "wb")
writeLines(vcf, con, sep = "\n")
close(con)
regional_file <- file.path(data_dir, "glp1r_expression.vcf.gz")
Rsamtools::bgzip(plain, regional_file, overwrite = TRUE)
Rsamtools::indexTabix(regional_file, format = "vcf")

####instruments: ardmr selects them as it does in the MR-PheWAS
selected <- ardmr:::preprocess_exposure_snps(candidates, clump_opts = clump_opts, ancestry = "EUR", confirm = "no", verbose = FALSE)
print(do.call(rbind, lapply(selected$steps, function(s) data.frame(step = s$step, n_in = s$n_in, n_out = s$n_out))), row.names = FALSE)
instruments <- expression[match(selected$snps$SNP, expression$SNP), ]
instruments$F <- (instruments$beta / instruments$se)^2
write.csv(instruments[c("SNP", "chr", "pos", "effect_allele", "other_allele", "eaf", "beta", "se", "p", "n", "F")],
          file.path(data_dir, "instruments.csv"), row.names = FALSE)

####correlation between the effect alleles of the instruments in 1000 Genomes Europeans
correlation <- compute_ld_matrix(selected$snps, ancestry = "EUR", confirm = "no", verbose = FALSE)$matrix
write.csv(correlation[instruments$SNP, instruments$SNP], file.path(data_dir, "instrument_correlation.csv"))

print(instruments, digits = 4, row.names = FALSE)
print(round(correlation[instruments$SNP, instruments$SNP], 3))
