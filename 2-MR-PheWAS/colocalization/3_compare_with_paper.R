#Compares the results of colocalization and of the general ageing factor with the paper: manuscript text, main tables 1, 2,
#3 and 7, supplementary tables and figure legends. Also checks that no image of the paper carries an embedded provider
#label. Stops if anything differs.

rm(list = ls())

script_dir <- dirname(this.path::this.path())
setwd(normalizePath(file.path(script_dir, "..", "..")))

library(xml2)
source("2-MR-PheWAS/colocalization/functions.R")

paper_dir <- Sys.getenv("PAPER_DIR", "G:/My Drive/Documents/0Oxford_main/ARD paper/4_paper_stuff/output-revision-live-16.5.26/1-revising_ARD_paper_molecular")
if (!dir.exists(paper_dir)) {
  cat("Skipped: the folder of the paper is not on this computer\n")
  quit(save = "no")
}

tests <- read.csv(file.path(out_dir, "coloc_posteriors.csv"))
get_test <- function(run, sex, icd10) tests[tests$run == run & tests$sex == sex & tests$icd10 == icd10, ]
report <- list()
compare <- function(where, found, expected) {
  same <- if (is.numeric(expected)) abs(as.numeric(found) - expected) < 1e-9 else found == expected
  same[is.na(found) & is.na(expected)] <- TRUE
  same[is.na(same)] <- FALSE
  report[[length(report) + 1]] <<- data.frame(where = where, values = length(same), different = sum(!same))
}

####readers: first sheet of an Excel file as a text matrix; current text of a Word file
read_part <- function(path, part) {
  d <- tempfile()
  on.exit(unlink(d, recursive = TRUE))
  xml_ns_strip(read_xml(unzip(path, files = part, exdir = d)))
}
read_excel <- function(name) {
  path <- file.path(paper_dir, name)
  strings <- if ("xl/sharedStrings.xml" %in% unzip(path, list = TRUE)$Name) xml_text(xml_find_all(read_part(path, "xl/sharedStrings.xml"), "//si"))
  cells <- xml_find_all(read_part(path, "xl/worksheets/sheet1.xml"), "//sheetData/row/c")
  ref <- xml_attr(cells, "r")
  value <- xml_text(xml_find_first(cells, "./v"))
  type <- xml_attr(cells, "t")
  shared <- !is.na(type) & type == "s"
  value[shared] <- strings[as.integer(value[shared]) + 1]
  inline <- !is.na(type) & type == "inlineStr"
  value[inline] <- xml_text(cells[inline])
  row <- as.integer(sub("[A-Z]+", "", ref))
  letters <- sub("[0-9]+", "", ref)
  col <- vapply(strsplit(unique(letters), ""), function(x) Reduce(function(a, b) 26 * a + b, match(x, LETTERS)), 1)
  col <- col[match(letters, unique(letters))]
  m <- matrix(NA_character_, max(row), max(col))
  m[cbind(row, col)] <- value
  m[m %in% c("NA", "")] <- NA
  m
}

####supplementary tables of the five runs
files <- c("glp1r-expr-both-mrphe", "glp1r-expr-fem-mrphe", "glp1r-expr-mal-mrphe", "glp1r-bmi-both-mrphe", "CETP-pqtl-both-mrphe")
for (i in seq_len(nrow(runs))) {
  m <- read_excel(paste0("4-supplementary-tables/", files[i], ".xlsx"))
  h <- which(apply(m, 1, function(x) "results_outcome" %in% x))[1]
  d <- as.data.frame(m[-seq_len(h), ])
  names(d) <- m[h, ]
  d <- d[!is.na(d$results_outcome), ]
  icd10 <- substr(sub("^Diagnoses - main ICD10: ", "", d$results_outcome), 1, 3)
  all <- read.csv(file.path(data_dir, paste0("results_", runs$run[i], "_", runs$sex[i], ".csv")))
  t <- tests[tests$run == runs$run[i] & tests$sex == runs$sex[i], ]
  t <- t[match(all$icd10, t$icd10), ]
  all$H3 <- t$H3
  all$H4 <- t$H4
  all$passed <- ifelse(is.na(t$H4), all$checks_passed, t$checks_passed)
  all$loci_passed <- ifelse(is.na(t$H4), all$coloc_loci_passed, as.integer(t$pass_H4_above_H3))
  reported <- if (all(all$nsnp == 1, na.rm = TRUE)) !is.na(all$beta_ivw) else all$passed >= runs$min_checks[i] & !is.na(all$beta_ivw)
  compare(paste(files[i], "outcomes listed"), sort(icd10), sort(all$icd10[reported]))
  all <- all[match(icd10, all$icd10), ]
  compare(paste(files[i], "H4"), d$results_coloc_max_PPH4, all$H4)
  compare(paste(files[i], "H3"), d$results_coloc_PPH3, all$H3)
  compare(paste(files[i], "loci that pass"), d$results_coloc_n_loci_pass, as.numeric(all$loci_passed))
  compare(paste(files[i], "checks attempted"), d$results_checks_attempted, as.numeric(all$checks_attempted))
  compare(paste(files[i], "checks passed"), d$results_checks_passed, as.numeric(all$passed))
  if (runs$run[i] != "glp1r-bmi-path") {   #Table 1; the checks do not apply to the one-SNP BMI set
    n <- sprintf("%d (%d/%d)", nrow(all), sum(all$ARD_selected), sum(!all$ARD_selected))
    compare(paste("Table 1", runs$run[i], runs$sex[i]), read_excel("2-main-tables/Table.1.MR-PheWAS summary.xlsx")[c(3, 4, 5, NA, 12)[i], 8], n)
  }
}

####findings: Tables 2, 3 and 7, sensitivity table, manuscript text
found <- rbind(get_test("glp1r-expression", "both", "M15"), get_test("glp1r-expression", "female", "I31"),
               get_test("glp1r-expression", "both", "E10"), get_test("glp1r-expression", "both", "N84"),
               get_test("glp1r-expression", "female", "C79"), get_test("glp1r-expression", "both", "E11"))
pass <- ifelse(found$pass_H4_above_H3, "Pass", "Fail")
m <- read_excel("2-main-tables/Table.2.GLP1R sig effects.xlsx")
compare("Table 2 H3 / H4", m[match(found$icd10, m[, 2]), 7], sprintf("%.2f / %.2f", found$H3, found$H4))
m <- read_excel("2-main-tables/Table.3.GLP1R sens. heatmap.xlsx")
compare("Table 3 colocalization", m[grep("^Colocalization", m[, 1]), 3:7], pass[1:5])
compare("Table 3 total", trimws(m[grep("^Total", m[, 1]), 3:7]), sprintf("%d / %d", found$checks_passed, found$checks_attempted)[1:5])

three_digits <- function(x) formatC(x, digits = 3, format = "fg", flag = "#")
in_table <- rbind(found[1:5, ], get_test("glp1r-bmi-path", "both", "O32"))
m <- read_excel("4-supplementary-tables/glp1r-sensitivity.xlsx")
title <- substr(m[grep("^Robustness Check", m[, 1]) - 1, 3], 1, 3)
line <- grep("^Colocalization", m[, 1])[match(in_table$icd10, title)]
compare("glp1r-sensitivity posteriors", sub(".*(PP.H4 = .*)$", "\\1", m[line, 3]),
        sprintf("PP.H4 = %s, PP.H3 = %s", three_digits(in_table$H4), three_digits(in_table$H3)))
compare("glp1r-sensitivity status", m[line, 4], ifelse(in_table$pass_H4_above_H3, "Pass", "Fail"))
m <- read_excel("4-supplementary-tables/artef-glp1r-bmi-both-o32-overview.xlsx")
compare("artef-glp1r-bmi-both-o32-overview H3 / H4", m[2, 7], sprintf("%.2f / %.2f", in_table$H3[6], in_table$H4[6]))
cetp <- get_test("cetp", "both", "I20")
m <- read_excel("2-main-tables/Table.7.xlsx")
line <- grep("^Colocalization", m[, 1])
compare("Table 7 posteriors", sub(".*(PP.H4 = .*)$", "\\1", m[line, 3]), sprintf("PP.H4 = %.3f, PP.H3 = %.3f", cetp$H4, cetp$H3))
compare("Table 7 status", m[line, 4], if (cetp$pass_H4_above_H3) "Pass" else "Fail")

#w:t holds the current text; text deleted with tracked changes is in w:delText
text <- vapply(xml_find_all(read_part(file.path(paper_dir, "0-main.docx"), "word/document.xml"), "//w:p"),
               function(p) paste(xml_text(xml_find_all(p, ".//w:t")), collapse = ""), "")
text <- gsub(": +", ":", text)
expected <- c(sprintf("H4 = %.2f, H3 = %.2f", found$H4, found$H3),
              sprintf("H4:%.2f, H1:%.2f, H3:%.2f", cetp$H4, cetp$H1, cetp$H3),
              sprintf("PP.H4 = %.3f, PP.H3 = %.3f", cetp$H4, cetp$H3),
              sprintf("%d times more probable", as.integer(round(cetp$H4 / cetp$H3))))
compare("0-main.docx values in the text", vapply(expected, function(x) any(grepl(x, text, fixed = TRUE)), TRUE), rep(TRUE, length(expected)))

####GLP1R and the general genetic factor for age-related disease
factor_dir <- "3-output/general-ageing-factor"
estimates <- read.csv(file.path(factor_dir, "mr_estimates.csv"))
estimates <- estimates[estimates$method != "IVW allowing for LD", ]   #not in the paper
factor_coloc <- read.csv(file.path(factor_dir, "coloc.csv"))
factor_coloc <- factor_coloc[factor_coloc$p12 == priors$p12, ]
checks <- read.csv(file.path(factor_dir, "robustness_checks.csv"), encoding = "UTF-8")

m <- read_excel("4-supplementary-tables/glp1r-ardfactor-mr.xlsx")
d <- as.data.frame(m[-(1:2), ])
names(d) <- m[2, ]
d <- d[!is.na(d$method), ]
d$set <- c(`GLP1R expression (eQTLGen)` = "expression", `GLP1R (T2D-scaled)` = "T2D", `GLP1R agonism (BMI-scaled)` = "BMI")[d$exposure]
e <- estimates[match(paste(d$set, tolower(d$variants), d$method), paste(estimates$set, estimates$variants, estimates$method)), ]
compare("glp1r-ardfactor-mr rows", nrow(d), nrow(estimates))
for (column in list(c("nsnp", "n_instruments"), c("b", "beta"), c("se", "se"), c("pval", "p"))) {
  compare(paste("glp1r-ardfactor-mr", column[1]), d[[column[1]]], as.numeric(e[[column[2]]]))
}

m <- read_excel("4-supplementary-tables/glp1r-ardfactor-coloc.xlsx")
compare("glp1r-ardfactor-coloc locus and top SNP", m[3, c(1, 8)],
        c(factor_coloc$locus_id, paste0("chr6_", factor_coloc$best_shared_snp_position)))
compare("glp1r-ardfactor-coloc SNPs and posteriors", m[3, 2:7], as.numeric(factor_coloc[c("n_snps", paste0("H", 0:4))]))

m <- read_excel("4-supplementary-tables/glp1r-sensitivity.xlsx")
for (set in c("expression", "T2D")) {
  x <- checks[checks$set == set, ]
  label <- if (set == "expression") "GLP1R expression" else "GLP1R T2D pathway"
  passed <- sprintf("%d / %d", sum(x$status == "Pass"), sum(x$status != "Not attempted"))
  title <- sprintf("General genetic factor for age-related disease \u2014 %s / Both-sex (3 IVs) \u2014 %s pass", label, passed)
  line <- which(m[, 3] == title)
  compare(paste("glp1r-sensitivity block of the factor,", set), length(line), 1)
  compare(paste("glp1r-sensitivity checks of the factor,", set), c(m[line + 1 + seq_len(nrow(x)), c(1, 3, 4)]),
          c(x$check, x$result, x$status))
}

row <- function(set, method) estimates[estimates$set == set & estimates$variants == "all" & estimates$method == method, ]
short_p <- function(p) sub("e-0", "e-", sprintf("%.1e", p))
t2d <- row("T2D", "Inverse variance weighted")
expr <- row("expression", "Inverse variance weighted")
filtered <- estimates[estimates$variants == "filtered", ]
x <- checks[checks$set == "expression", ]
expected <- c(
  sprintf("\u03b2 = %.2f SD per unit decrease in log-OR T2D, 95%% CI [%.2f, %.2f], p = %s", t2d$beta, t2d$ci_low, t2d$ci_high, short_p(t2d$p)),
  sprintf("\u03b2 = %.2f SD per SD increase in GLP1R expression, 95%% CI [%.2f, %.2f], p = %s", expr$beta, expr$ci_low,
          expr$ci_high, short_p(expr$p)),
  sprintf("BMI-scaled instrument was not significant (p = %.2f)", row("BMI", "Wald ratio")$p),
  sprintf("H1:%.2f, H3:%.2f, H4:%.2f, H0:~%.2f, H2:~%.2f", factor_coloc$H1, factor_coloc$H3, factor_coloc$H4, factor_coloc$H0, factor_coloc$H2),
  sprintf("approximately %s times more likely", c("one", "two", "three", "four", "five", "six")[round(factor_coloc$H3 / factor_coloc$H4)]),
  sprintf("expression estimate passed %d / %d robustness checks", sum(x$status == "Pass"), sum(x$status != "Not attempted")))
compare("0-main.docx general factor values", vapply(expected, function(x) any(grepl(x, text, fixed = TRUE)), TRUE), rep(TRUE, length(expected)))
compare("0-main.docx filtered estimates nominally significant", filtered$p < 0.05, rep(TRUE, 2))

####legends and images
legends <- list.files(file.path(c(out_dir, factor_dir), "figures"), "\\.legend\\.txt$", full.names = TRUE)
legends <- legends[!grepl("cetp", basename(legends))]
read_text <- function(f) trimws(paste(readLines(f, encoding = "UTF-8", warn = FALSE), collapse = " "))
compare("legends of the supplementary figures", vapply(file.path(paper_dir, "3-supplementary-figures", sub("\\.legend", "", basename(legends))), read_text, ""),
        vapply(legends, read_text, ""))
images <- list.files(file.path(paper_dir, c("1-main-figures", "3-supplementary-figures")), "\\.(png|jpe?g)$",
                     full.names = TRUE, ignore.case = TRUE)
label <- vapply(images, function(f) length(grepRaw("c2pa", readBin(f, "raw", file.size(f)))) > 0, TRUE)
compare("images without a provider label", label, rep(FALSE, length(images)))
if (any(label)) cat("Images with a provider label:", basename(images[label]), sep = "\n  ")

report <- do.call(rbind, report)
write.csv(report, file.path(out_dir, "comparison_with_paper.csv"), row.names = FALSE)
print(report, right = FALSE, row.names = FALSE)
if (any(report$different > 0)) stop("The paper and the analysis differ; see comparison_with_paper.csv", call. = FALSE)
cat("All", sum(report$values), "values agree with the paper\n")
