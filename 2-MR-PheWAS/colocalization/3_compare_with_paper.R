#Compares the results of the GLP1R expression runs, of colocalization, of the general ageing factor and of the replication
#in the Million Veteran Program with the paper: manuscript text, main tables 1 to 5 and 7, supplementary tables and figure
#legends. Also checks that no image of the paper carries an embedded provider label. Stops if anything differs.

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
differences <- list()   #the first three values that differ in each comparison
compare <- function(where, found, expected) {
  if (length(found) != length(expected)) {   #a row, column or block is missing in the paper
    report[[length(report) + 1]] <<- data.frame(where = where, values = length(expected), different = max(1, length(expected)))
    return(invisible())
  }
  same <- if (is.numeric(expected)) abs(as.numeric(found) - expected) < 1e-9 else found == expected
  same[is.na(found) & is.na(expected)] <- TRUE
  same[is.na(same)] <- FALSE
  report[[length(report) + 1]] <<- data.frame(where = where, values = length(same), different = sum(!same))
  if (any(!same)) differences[[where]] <<- head(data.frame(paper = as.character(found), analysis = as.character(expected))[!same, ], 3)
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
#rows below the header row that starts with the given name, up to the next empty row; the header gives the column names
block <- function(m, first) {
  h <- which(m[, 1] == first)[1]
  below <- c(m[-seq_len(h), 1], NA)
  d <- as.data.frame(m[h + seq_len(which(is.na(below))[1] - 1), , drop = FALSE])
  names(d) <- m[h, ]
  d
}
#rows below the header row that holds the given column name
table_of <- function(m, column) {
  h <- which(apply(m, 1, function(x) column %in% x))[1]
  d <- as.data.frame(m[-seq_len(h), , drop = FALSE])
  names(d) <- m[h, ]
  d[!is.na(d[[column]]), ]
}
codes_in <- function(x) sort(x[grepl("^[A-Z][0-9]{2}$", x)])   #ICD-10 codes of a column

####supplementary tables of the five runs
files <- c("glp1r-expr-both-mrphe", "glp1r-expr-fem-mrphe", "glp1r-expr-mal-mrphe", "glp1r-bmi-both-mrphe", "CETP-pqtl-both-mrphe")
table1 <- read_excel("2-main-tables/Table.1.MR-PheWAS summary.xlsx")
for (i in seq_len(nrow(runs))) {
  d <- table_of(read_excel(paste0("4-supplementary-tables/", files[i], ".xlsx")), "results_outcome")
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
    compare(paste("Table 1", runs$run[i], runs$sex[i]), table1[c(3, 4, 5, NA, 12)[i], 8], n)
  }
}

####GLP1R expression: the three MR-PheWAS tables and Table 1
expression_dir <- "3-output/glp1r-expression"
groups <- c(both = "glp1r-expr-both-mrphe", female = "glp1r-expr-fem-mrphe", male = "glp1r-expr-mal-mrphe")
results <- lapply(setNames(nm = names(groups)), function(g) read.csv(file.path(expression_dir, paste0("results_", g, ".csv"))))
for (g in names(groups)) {
  r <- results[[g]][results[[g]]$results_qc_pass, ]   #the diseases that pass the robustness checks
  d <- table_of(read_excel(paste0("4-supplementary-tables/", groups[[g]], ".xlsx")), "results_outcome")
  compare(paste(groups[[g]], "diseases, in the order of the results"), d$results_outcome, r$results_outcome)
  r <- r[match(d$results_outcome, r$results_outcome), ]
  shared <- intersect(names(r), names(d))
  numbers <- shared[vapply(r[shared], function(x) is.numeric(x) || is.logical(x), TRUE)]   #Excel stores TRUE as 1
  compare(paste(groups[[g]], "estimates, tests and checks"), unlist(d[numbers]), as.numeric(unlist(r[numbers])))
  words <- unlist(r[setdiff(shared, numbers)])
  words[words %in% c("NA", "")] <- NA
  compare(paste(groups[[g]], "names and categories"), unlist(d[setdiff(shared, numbers)]), words)
  compare(paste(groups[[g]], "age-related diseases"), d$ARD_selected, as.numeric(r$age_related))

  row <- 2 + match(g, names(groups))
  significant <- r[r$q_bh < 0.05, ]
  compare(paste("Table 1 diseases that pass,", g), table1[row, 8], sprintf("%d (%d/%d)", nrow(r), sum(r$age_related), sum(!r$age_related)))
  risk <- sum(significant$results_beta_ivw > 0)
  compare(paste("Table 1 significant effects,", g), table1[row, 9],
          if (nrow(significant)) sprintf("%d (%d/%d)", nrow(significant), risk, nrow(significant) - risk) else "0")
}
categories <- read.csv(file.path(expression_dir, "category_tests.csv"))
categories <- categories[categories$analysis == "all diseases that pass", ]
wide <- categories[grepl("^level", categories$test) & categories$q < 0.05, ]
listed <- vapply(table1[3:5, 10], function(x) if (x == "0") 0L else length(strsplit(x, ";")[[1]]), 0L)
compare("Table 1 number of category-wide effects", listed, as.integer(table(factor(wide$group, names(groups)))))

####findings: Tables 2 to 5 and 7, sensitivity table, manuscript text
findings <- read.csv(file.path(expression_dir, "findings.csv"))
signed_p <- read.csv(file.path(expression_dir, "signed_p_values.csv"))
found <- do.call(rbind, lapply(c("M15", "E10", "C79", "E11"), function(code) get_test("glp1r-expression", findings$group[findings$icd10 == code], code)))
compare("findings of the expression runs", sort(found$icd10), sort(findings$icd10))

m <- read_excel("2-main-tables/Table.2.GLP1R sig effects.xlsx")
compare("Table 2 findings", codes_in(m[, 2]), sort(findings$icd10))
compare("Table 2 H3 / H4", m[match(found$icd10, m[, 2]), 7], sprintf("%.2f / %.2f", found$H3, found$H4))
#the other specifications with p < 0.05, in the order of Table 5
specification <- c(t2d_both = "T2D (both)", t2d_female = "T2D (fem)", t2d_male = "T2D (male)", bmi_both = "BMI (both)", bmi_female = "BMI (fem)",
           bmi_male = "BMI (male)", expression_both = "Expr. (both)", expression_female = "Expr. (fem)", expression_male = "Expr. (male)")
validated <- vapply(seq_len(nrow(found)), function(i) {
  p <- unlist(signed_p[signed_p$icd10 == found$icd10[i], names(specification)])
  p[paste0("expression_", found$sex[i])] <- NA   #the discovery specification
  x <- specification[!is.na(p) & abs(p) < 0.05]
  if (length(x)) paste(x, collapse = ", ") else "0"
}, "")
compare("Table 2 validation specifications", gsub("\\s+", " ", trimws(m[match(found$icd10, m[, 2]), 8])), validated)

#robustness checks of a finding, with the criteria of ardmr (mr_business_logic.R) and as the tables write them
minus <- function(x) sub("^-", "\u2212", x)
three_digits <- function(x) minus(formatC(x, digits = 3, format = "fg", flag = "#"))
three_decimals <- function(x) minus(sprintf("%.3f", x))
signed <- function(x) paste0(if (x > 0) "+", three_digits(x))
finding_checks <- function(group, code) {
  x <- results[[group]][results[[group]]$icd10 == code, ]
  names(x) <- sub("^results_", "", names(x))
  difference <- if (group == "both") three_decimals else three_digits   #risk differences are small numbers
  near_ivw <- function(b) sign(b) == sign(x$beta_ivw) && abs(b - x$beta_ivw) <= x$se_ivw
  near_text <- function(name, b) sprintf("\u03b2_%s = %s (\u0394\u03b2 = %s, SE_IVW = %s)", name, signed(b), difference(b - x$beta_ivw), difference(x$se_ivw))
  row <- function(check, result, passed) {
    data.frame(check, result, status = if (is.na(passed)) "Not attempted" else if (passed) "Pass" else "Fail")
  }
  checks <- rbind(
    row("Egger intercept", paste("p =", three_decimals(x$egger_intercept_p)), x$egger_intercept_p >= 0.05),
    row("Egger slope agreement", sprintf("\u03b2_Egger = %s, (I\u00b2_GX = %s)", signed(x$beta_egger), three_decimals(x$I2GX)),
        x$I2GX < 0.6 || sign(x$beta_egger) == sign(x$beta_ivw)),
    row("Weighted median", near_text("WMed", x$beta_wmed), near_ivw(x$beta_wmed)),
    row("Weighted mode", near_text("WMode", x$beta_wmode), near_ivw(x$beta_wmode)),
    row("IVW Q", paste("Q p =", three_decimals(x$Q_p_ivw)), x$Q_p_ivw >= 0.05),
    row("IVW I\u00b2", sprintf("I\u00b2 = %.1f%%", x$I2_ivw), x$I2_ivw <= 50),
    row("Steiger direction", NA, if (is.na(x$steiger_fail_frac)) NA else x$steiger_fail_frac <= 0.3),   #the table has "NA", which reads as missing
    row("Leave one out (LOO)", paste("loo_flip =", x$loo_flip), !x$loo_flip),
    row("Colocalization (coloc.abf)", sprintf("IVW p = %s (attempted); PP.H4 = %s, PP.H3 = %s", gsub(" ", "", power_of_ten(x$p_ivw)),
                                              three_digits(x$coloc_max_PPH4), three_digits(x$coloc_PPH3)), x$coloc_n_loci_pass >= 1))
  attr(checks, "title") <- sprintf("GLP1R expression / %s (%d IVs) \u2014 %d / %d pass", c(both = "Both-sex", female = "Female", male = "Male")[[group]],
                                   x$nsnp_after, sum(checks$status == "Pass"), sum(checks$status != "Not attempted"))
  compare(paste("robustness checks of", code, "as the run counted them"), c(sum(checks$status == "Pass"), sum(checks$status != "Not attempted")),
          as.numeric(c(x$checks_passed, x$checks_attempted)))
  checks
}
in_table <- found[found$icd10 != "E11", ]   #M15, E10 and C79, the columns of Table 3; E11 is the positive control
of_finding <- lapply(seq_len(nrow(in_table)), function(i) finding_checks(in_table$sex[i], in_table$icd10[i]))

m <- read_excel("2-main-tables/Table.3.GLP1R sens. heatmap.xlsx")
compare("Table 3 number of findings", sum(!is.na(m[2, ])) - 2, nrow(in_table))
compare("Table 3 checks", c(m[match(of_finding[[1]]$check, m[, 1]), 3:5]), unlist(lapply(of_finding, `[[`, "status")))
compare("Table 3 colocalization", m[grep("^Colocalization", m[, 1]), 3:5], ifelse(in_table$pass_H4_above_H3, "Pass", "Fail"))
compare("Table 3 total", trimws(m[grep("^Total", m[, 1]), 3:5]), sprintf("%d / %d", in_table$checks_passed, in_table$checks_attempted))

m <- read_excel("2-main-tables/Table.4. GLP1R MR std result.xlsx")
compare("Table 4 findings", sum(grepl("\\([A-Z][0-9]{2}\\)$", m[, 1])), nrow(findings))
line <- vapply(findings$icd10, function(code) grep(paste0("(", code, ")"), m[, 1], fixed = TRUE)[1], 1L)
compare("Table 4 cases and controls", c(m[line, 3:4]), as.numeric(c(findings$n_cases, findings$n_controls)))
compare("Table 4 estimates, confidence limits and P", c(m[line, 7:10]), as.numeric(unlist(findings[c("estimate", "ci_low", "ci_high", "p")])))

m <- read_excel("2-main-tables/Table.5.GLP1R Heatmap.xlsx")
compare("Table 5 findings", codes_in(m[, 2]), sort(signed_p$icd10))
compare("Table 5 signed P values", c(m[match(signed_p$icd10, m[, 2]), 3:11]), as.numeric(unlist(signed_p[names(specification)])))

m <- read_excel("4-supplementary-tables/glp1r-sensitivity.xlsx")
start <- grep("^Robustness Check", m[, 1]) - 1
title <- m[start, 3]
compare("glp1r-sensitivity blocks", substr(title, 1, 3), c("M15", "C79", "E10", "E11", "O32", "Gen", "Gen"))
for (i in seq_len(nrow(in_table))) {
  line <- start[startsWith(title, in_table$icd10[i])]
  compare(paste("glp1r-sensitivity title of", in_table$icd10[i]), sub("^.* \u2014 GLP1R", "GLP1R", m[line, 3]), attr(of_finding[[i]], "title"))
  compare(paste("glp1r-sensitivity checks of", in_table$icd10[i]), c(m[line + 1 + seq_len(nrow(of_finding[[i]])), c(1, 3, 4)]),
          unlist(of_finding[[i]][c("check", "result", "status")]))
}
in_table <- rbind(in_table, get_test("glp1r-bmi-path", "both", "O32"))
line <- grep("^Colocalization", m[, 1])[match(in_table$icd10, substr(title, 1, 3))]
compare("glp1r-sensitivity posteriors", sub(".*(PP.H4 = .*)$", "\\1", m[line, 3]),
        sprintf("PP.H4 = %s, PP.H3 = %s", three_digits(in_table$H4), three_digits(in_table$H3)))
compare("glp1r-sensitivity status", m[line, 4], ifelse(in_table$pass_H4_above_H3, "Pass", "Fail"))
m <- read_excel("4-supplementary-tables/artef-glp1r-bmi-both-o32-overview.xlsx")
compare("artef-glp1r-bmi-both-o32-overview H3 / H4", m[2, 7], sprintf("%.2f / %.2f", in_table$H3[4], in_table$H4[4]))
cetp <- get_test("cetp", "both", "I20")
m <- read_excel("2-main-tables/Table.7.xlsx")
line <- grep("^Colocalization", m[, 1])
compare("Table 7 posteriors", sub(".*(PP.H4 = .*)$", "\\1", m[line, 3]), sprintf("PP.H4 = %.3f, PP.H3 = %.3f", cetp$H4, cetp$H3))
compare("Table 7 status", m[line, 4], if (cetp$pass_H4_above_H3) "Pass" else "Fail")

#w:t holds the current text; text deleted with tracked changes is in w:delText
text <- vapply(xml_find_all(read_part(file.path(paper_dir, "0-main.docx"), "word/document.xml"), "//w:p"),
               function(p) paste(xml_text(xml_find_all(p, ".//w:t")), collapse = ""), "")
text <- gsub(": +", ":", text)
in_text <- function(expected) vapply(expected, function(x) any(grepl(x, text, fixed = TRUE)), TRUE)
finding <- function(code) findings[findings$icd10 == code, ]
range_text <- function(f) {   #odds ratio from the 15th to the 85th percentile of expression
  sprintf("%.2f (95%% CI %.2f\u2013%.2f)", f$OR_15th_to_85th_percentile, f$OR_15th_to_85th_percentile_ci_low, f$OR_15th_to_85th_percentile_ci_high)
}
times_ten <- function(p) sprintf("%.2f \u00d7 10%d", p / 10^floor(log10(p)), floor(log10(p)))   #the exponent is a superscript in the paper
limits <- function(b, se) b + c(-1, 1) * qnorm(0.975) * se
e11 <- results$both[results$both$icd10 == "E11", ]
e11_ci <- limits(e11$results_beta_ivw, e11$results_se_ivw)
hair <- read.csv(file.path(expression_dir, "negative_control.csv"))
hair <- hair[hair$method == "Inverse variance weighted", ]
hair_ci <- limits(hair$b, hair$se)
other <- found[found$icd10 != "E10", ]
musculoskeletal <- categories[categories$group == "both" & categories$test == "level 2" & categories$category %in% "Musculoskeletal disorders", ]
expected <- c(sprintf("H4 = %.2f, H3 = %.2f", found$H4, found$H3),
              sprintf("H1 = %.2f to %.2f", min(other$H1), max(other$H1)),
              paste("is", range_text(finding("M15"))),
              paste("OR of", range_text(finding("E11"))),
              sprintf("is non-significant (p = %.2f)", musculoskeletal$p),
              sprintf("(\u03b2 = %.3f, CI = [%s, %s], p = %s)", e11$results_beta_ivw, three_decimals(e11_ci[1]), three_decimals(e11_ci[2]),
                      times_ten(e11$results_p_ivw)),
              sprintf("(\u03b2 = %.3f, CI = [%s, %s], p = %.2f)", hair$b, minus(sprintf("%.2f", hair_ci[1])), minus(sprintf("%.2f", hair_ci[2])),
                      hair$pval),
              sprintf("H4:%.2f, H1:%.2f, H3:%.2f", cetp$H4, cetp$H1, cetp$H3),
              sprintf("PP.H4 = %.3f, PP.H3 = %.3f", cetp$H4, cetp$H3),
              sprintf("%d times more probable", as.integer(round(cetp$H4 / cetp$H3))))
compare("0-main.docx values in the text", in_text(expected), rep(TRUE, length(expected)))

####replication of polyarthrosis in the Million Veteran Program
mvp_dir <- "3-output/mvp-replication"
mvp <- read.csv(file.path(mvp_dir, "mr_estimates.csv"))
mvp_snps <- read.csv(file.path(mvp_dir, "instruments.csv"), check.names = FALSE)
m <- read_excel("4-supplementary-tables/mvp-m15-mr.xlsx")
d <- block(m, "phecode")
e <- mvp[match(d$phecode, mvp$phecode), ]
compare("mvp-m15-mr phenotypes", nrow(d), nrow(mvp))
compare("mvp-m15-mr accessions", d[["GWAS Catalog accession"]], e$accession)
compare("mvp-m15-mr estimates", unlist(d[c("cases", "controls", "nsnp", "b", "se", "pval", "OR", "OR 95% CI low", "OR 95% CI high")]),
        as.numeric(unlist(e[c("n_cases", "n_controls", "n_snps", "beta", "se", "p", "or", "or_ci_low", "or_ci_high")])))
d <- block(m, "SNP")
s <- mvp_snps[match(d$SNP, mvp_snps$SNP), ]
compare("mvp-m15-mr instruments", nrow(d), nrow(mvp_snps))
compare("mvp-m15-mr effects of the instruments",
        unlist(d[c("EAF", "b expression", "se expression", "pval expression", "b 740.3", "se 740.3", "pval 740.3", "b 740.1", "se 740.1",
                   "pval 740.1")]),
        as.numeric(unlist(s[c("eaf", "beta_expression", "se_expression", "p_expression", "beta_740.3", "se_740.3", "p_740.3", "beta_740.1",
                              "se_740.1", "p_740.1")])))
thousands <- function(n) formatC(n, format = "d", big.mark = ",")
expected <- c(sprintf("(\u03b2 = %.3f, SE = %.3f, p = %.2f)", mvp$beta, mvp$se, mvp$p),
              sprintf("phecode %s; %s cases and %s controls", mvp$phecode, thousands(mvp$n_cases), thousands(mvp$n_controls)))
compare("0-main.docx values of the replication", in_text(expected), rep(TRUE, length(expected)))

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
compare("0-main.docx general factor values", in_text(expected), rep(TRUE, length(expected)))
compare("0-main.docx filtered estimates nominally significant", filtered$p < 0.05, rep(TRUE, 2))

####legends and images
legends <- list.files(file.path(c(out_dir, factor_dir), "figures"), "\\.legend\\.txt$", full.names = TRUE)
legends <- legends[!grepl("cetp", basename(legends))]
read_text <- function(f) if (file.exists(f)) trimws(paste(readLines(f, encoding = "UTF-8", warn = FALSE), collapse = " ")) else NA_character_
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
for (where in names(differences)) {
  cat("\n", where, "\n", sep = "")
  print(differences[[where]], right = FALSE, row.names = FALSE)
}
if (any(report$different > 0)) stop("The paper and the analysis differ; see comparison_with_paper.csv", call. = FALSE)
cat("All", sum(report$values), "values agree with the paper\n")
