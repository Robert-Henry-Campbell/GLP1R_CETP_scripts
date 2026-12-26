#Extracts the data of the general ageing factor analysis from three large sources
#Only needed to rebuild data/, which is part of the repository. A part is skipped if its source is not on the computer.
#  EQTLGEN_FILE  eQTLGen full cis-eQTL file, https://download.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/cis-eQTLs_full_20180905.txt.gz
#  LD_REFERENCE  1000 Genomes European panel in PLINK format (503 people, GRCh37), as downloaded by ardmr
#  FACTOR_FILE   GWAS of the general factor, ARD_general_factor_GWAS_v2.tsv.gz (not released yet)

rm(list = ls())

script_dir <- dirname(this.path::this.path())
setwd(normalizePath(file.path(script_dir, "..", "..")))

source("2-MR-PheWAS/general-ageing-factor/functions.R")
eqtlgen_file <- Sys.getenv("EQTLGEN_FILE", "cis-eQTLs_full_20180905.txt.gz")
ld_reference <- Sys.getenv("LD_REFERENCE", "C:/Users/Robert/Downloads/ardmr/ld_reference/EUR")
factor_file <- Sys.getenv("FACTOR_FILE", "ARD_general_factor_GWAS_v2.tsv.gz")

instruments <- read.csv(file.path(data_dir, "instruments.csv"))
instruments <- instruments[!duplicated(instruments$SNP), c("SNP", "effect_allele", "other_allele")]
allele_pair <- function(x, y) paste(pmin(x, y), pmax(x, y))
save_gz <- function(x, name) {
  con <- gzfile(file.path(data_dir, name), "w")
  write.csv(x, con, row.names = FALSE)
  close(con)
}

#rows of a large text file that match a pattern
read_rows <- function(file, pattern) {
  con <- gzfile(file, "rt")
  on.exit(close(con))
  header <- readLines(con, 1)
  rows <- character()
  while (length(x <- readLines(con, 1e6))) rows <- c(rows, grep(pattern, x, value = TRUE, perl = TRUE))
  read.delim(text = c(header, rows), check.names = FALSE)
}

####eQTLGen: GLP1R expression in blood
if (file.exists(eqtlgen_file)) {
  x <- read_rows(eqtlgen_file, "\tENSG00000112164\t")
  x <- x[x$SNPPos >= window[1] & x$SNPPos <= window[2], ]
  x <- data.frame(SNP = x$SNP, pos = x$SNPPos, assessed_allele = x$AssessedAllele, other_allele = x$OtherAllele,
                  z = x$Zscore, n = x$NrSamples, p = x$Pvalue)
  x <- x[order(x$pos, x$SNP), ]
  save_gz(x, "eqtlgen_glp1r.csv.gz")
  cat("eQTLGen:", nrow(x), "variants\n")
} else cat("eQTLGen: skipped\n")
eqtlgen <- read.csv(file.path(data_dir, "eqtlgen_glp1r.csv.gz"))

####1000 Genomes: linkage disequilibrium, for polymorphic variants that are also in eQTLGen
if (file.exists(paste0(ld_reference, ".bed"))) {
  people <- length(readLines(paste0(ld_reference, ".fam")))
  bim <- data.table::fread(paste0(ld_reference, ".bim"), header = FALSE, select = c(1, 2, 4, 5, 6), data.table = FALSE,
                           col.names = c("chr", "SNP", "pos", "a1", "a2"))
  rows <- which(bim$chr == 6 & bim$pos >= window[1] & bim$pos <= window[2])
  stopifnot(diff(rows) == 1)
  bim <- bim[rows, ]

  #genotypes, as the number of a1 alleles: the bed file has 3 bytes of header, then 2 bits per person, variant by variant
  bytes <- ceiling(people / 4)
  con <- file(paste0(ld_reference, ".bed"), "rb")
  stopifnot(identical(readBin(con, "raw", 3), as.raw(c(0x6c, 0x1b, 0x01))))
  skip <- (rows[1] - 1) * bytes
  while (skip > 0) skip <- skip - length(readBin(con, "raw", min(skip, 1e8)))
  b <- as.integer(readBin(con, "raw", length(rows) * bytes))
  close(con)
  g <- matrix(rbind(b %% 4, b %/% 4 %% 4, b %/% 16 %% 4, b %/% 64), ncol = length(rows))[seq_len(people), ]
  g <- matrix(c(2, NA, 1, 0)[g + 1], nrow = people, dimnames = list(NULL, bim$SNP))
  stopifnot(!anyNA(g))

  #variants that are also in eQTLGen, with the same position and alleles, and polymorphic
  bim$frequency_a1 <- colMeans(g) / 2
  used <- !bim$SNP %in% bim$SNP[duplicated(bim$SNP)] & bim$frequency_a1 > 0 & bim$frequency_a1 < 1 &
    paste(bim$SNP, bim$pos, allele_pair(bim$a1, bim$a2)) %in%
      paste(eqtlgen$SNP, eqtlgen$pos, allele_pair(eqtlgen$assessed_allele, eqtlgen$other_allele))
  lead <- with(eqtlgen[eqtlgen$SNP %in% bim$SNP[used], ], SNP[which.min(p)])
  bim$r2_with_lead[used] <- cor(g[, used], g[, lead])^2
  save_gz(bim[used, ], "1000g_eur.csv.gz")

  #correlation between the effect alleles of the instruments
  m <- match(instruments$SNP, bim$SNP)
  stopifnot(!anyNA(m), allele_pair(bim$a1[m], bim$a2[m]) == allele_pair(instruments$effect_allele, instruments$other_allele))
  effect <- g[, m]
  flip <- instruments$effect_allele != bim$a1[m]
  effect[, flip] <- 2 - effect[, flip]
  write.csv(cor(effect), file.path(data_dir, "instrument_correlation.csv"))
  cat("1000 Genomes:", sum(used), "variants;", people, "people; lead expression variant", lead, "\n")
} else cat("1000 Genomes: skipped\n")
panel <- read.csv(file.path(data_dir, "1000g_eur.csv.gz"))

####GWAS of the general factor
if (file.exists(factor_file)) {
  y <- read_rows(factor_file, "^6\t")
  y <- y[y$BP >= window[1] & y$BP <= window[2], ]
  y$pair <- allele_pair(y$A1, y$A2)
  cat("Factor GWAS:", nrow(y), "variants in the window\n")

  #instruments, by position and alleles
  i <- merge(cbind(instruments["SNP"], pair = allele_pair(instruments$effect_allele, instruments$other_allele)),
             panel[c("SNP", "chr", "pos")], by = "SNP")
  i <- merge(i, y[setdiff(names(y), "SNP")], by.x = c("pos", "pair"), by.y = c("BP", "pair"))
  i <- with(i, data.frame(SNP, chr, pos, effect_allele = A1, other_allele = A2, eaf = EAF_A1, beta, se = SE, p = P,
                          q_snp_p = Q_SNP_pval, heterogeneous = qsnp_hit, linked_to_heterogeneous = qsnp_ld,
                          in_filtered_set = pass_qfilter))
  write.csv(i, file.path(data_dir, "factor_instruments.csv"), row.names = FALSE)

  #variants with heterogeneous effects across the 19 diseases (Q_SNP P < 5e-8)
  h <- with(y[y$qsnp_hit, ], data.frame(SNP, pos = BP, a1 = A1, a2 = A2, beta, se = SE, p = P, q_snp_p = Q_SNP_pval))
  write.csv(h, file.path(data_dir, "factor_heterogeneous_variants.csv"), row.names = FALSE)

  #variants also in eQTLGen and 1000 Genomes, by rsID, position and alleles; the effect without its sign, as
  #colocalization needs its size only
  y <- y[paste(y$SNP, y$BP, y$pair) %in% paste(panel$SNP, panel$pos, allele_pair(panel$a1, panel$a2)), ]
  y <- y[order(y$BP), ]
  save_gz(with(y, data.frame(SNP, pos = BP, abs_beta = abs(beta), se = SE, p = P, heterogeneous = qsnp_hit,
                             linked_to_heterogeneous = qsnp_ld)), "factor_region.csv.gz")
  cat("Factor GWAS:", nrow(y), "variants also in eQTLGen and 1000 Genomes\n")
} else cat("Factor GWAS: skipped\n")

####the heterogeneous variant to which each instrument outside the filtered set is linked (highest r2 in 1000 Genomes)
if (exists("g")) {
  i <- read.csv(file.path(data_dir, "factor_instruments.csv"))
  h <- read.csv(file.path(data_dir, "factor_heterogeneous_variants.csv"))
  h <- h[h$SNP %in% colnames(g), ]
  removed <- i$SNP[!i$in_filtered_set]
  r2 <- cor(g[, removed, drop = FALSE], g[, h$SNP])^2
  best <- max.col(r2, "first")
  write.csv(data.frame(SNP = removed, heterogeneous_variant = h$SNP[best], pos = h$pos[best], q_snp_p = h$q_snp_p[best],
                       r2 = r2[cbind(seq_along(best), best)]),
            file.path(data_dir, "removed_instruments.csv"), row.names = FALSE)
}
