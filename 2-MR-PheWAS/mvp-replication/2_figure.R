#Forest plot of the effect of GLP1R expression on two osteoarthritis phenotypes of the Million Veteran Program
#Written with its plotted values and legend to 3-output/mvp-replication/figures, and copied to 1-main-figures of the paper, if
#that folder is there.

rm(list = ls())

script_dir <- dirname(this.path::this.path())
setwd(normalizePath(file.path(script_dir, "..", "..")))

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})
out_dir <- "3-output/mvp-replication"
figure_dir <- file.path(out_dir, "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
stem <- file.path(figure_dir, "mvp-m15-forest")

#folder of the paper
paper_dir <- Sys.getenv("PAPER_DIR", "G:/My Drive/Documents/0Oxford_main/ARD paper/4_paper_stuff/output-revision-live-16.5.26/1-revising_ARD_paper_molecular")
paper_figures <- file.path(paper_dir, "1-main-figures")

estimates <- read.csv(file.path(out_dir, "mr_estimates.csv"), colClasses = c(phecode = "character"))
label <- c("740.3" = "More than one site", "740.1" = "Localized")
number <- function(x) formatC(x, format = "d", big.mark = ",")

####plotted values, 740.3 in the upper row
d <- with(estimates, data.frame(
  phecode, label = label[phecode], row = c("740.3" = 2, "740.1" = 1)[phecode], n_cases, n_controls, or, or_ci_low, or_ci_high, p,
  or_text = sprintf("%.2f (%.2f to %.2f)", or, or_ci_low, or_ci_high), p_text = sprintf("%.2f", p)))
write.csv(d, paste0(stem, ".data.csv"), row.names = FALSE)

####three panels with the same rows: names and cases, odds ratios, numbers
font <- "Arial"
size <- 7
base <- theme_void(base_size = size, base_family = font) + theme(text = element_text(colour = "black"), plot.margin = margin(0, 0, 0, 0))
rows <- coord_cartesian(ylim = c(0.5, 2.95), clip = "off", expand = FALSE)
write_text <- function(x, y, label, hjust, face = "plain") {
  annotate("text", x = x, y = y, label = label, hjust = hjust, family = font, fontface = face, size = size / .pt, lineheight = 1)
}
header <- 2.75

left <- ggplot() +
  write_text(0, header, "Osteoarthritis", 0, "bold") + write_text(1, header, "Cases", 1, "bold") +
  write_text(0, d$row, sprintf("%s\n(phecode %s)", d$label, d$phecode), 0) + write_text(1, d$row, number(d$n_cases), 1) +
  scale_x_continuous(limits = c(0, 1)) + rows + base

middle <- ggplot(d, aes(or, row)) +
  annotate("segment", x = 1, xend = 1, y = 0.5, yend = 2.5, linetype = "dashed", linewidth = 0.25) +
  geom_errorbarh(aes(xmin = or_ci_low, xmax = or_ci_high), height = 0.14, linewidth = 0.35) +
  geom_point(size = 1.5) +
  scale_x_log10(limits = c(0.8, 2), breaks = c(0.8, 1, 1.25, 1.6, 2), labels = c("0.8", "1", "1.25", "1.6", "2")) +
  labs(x = expression("Odds ratio per SD increase in " * italic("GLP1R") * " expression")) + rows + base +
  theme(axis.line.x = element_line(linewidth = 0.25), axis.ticks.x = element_line(linewidth = 0.25),
        axis.ticks.length.x = unit(0.8, "mm"), axis.text.x = element_text(size = size, colour = "black", margin = margin(t = 1.5)),
        axis.title.x = element_text(size = size, margin = margin(t = 3)))

right <- ggplot() +
  write_text(0.72, header, "OR (95% CI)", 1, "bold") + write_text(1, header, "p", 1, "bold") +
  write_text(0.72, d$row, d$or_text, 1) + write_text(1, d$row, d$p_text, 1) +
  scale_x_continuous(limits = c(0, 1)) + rows + base

figure <- left + middle + right + plot_layout(widths = c(31, 25, 29)) &
  theme(plot.background = element_blank())
figure <- figure + plot_annotation(theme = theme(plot.margin = margin(1, 2, 1, 2, "mm")))
ggsave(paste0(stem, ".png"), figure, width = 89, height = 45, units = "mm", dpi = 600, type = "cairo", bg = "white")
ggsave(paste0(stem, ".pdf"), figure, width = 89, height = 45, units = "mm", device = cairo_pdf)

####legend
n <- function(phecode) with(estimates[estimates$phecode == phecode, ], sprintf("%s cases and %s controls", number(n_cases), number(n_controls)))
stopifnot(estimates$n_snps == 3)
writeLines(enc2utf8(sprintf(paste(
  "Figure 4. Effect of GLP1R expression on osteoarthritis in the Million Veteran Program. Mendelian randomization estimates",
  "from the inverse variance weighted method with three SNPs, in participants of European ancestry. The phenotypes are",
  "osteoarthritis of more than one site (phecode 740.3; %s) and localized osteoarthritis (phecode 740.1; %s). Dots show odds",
  "ratios per one standard deviation increase in whole blood GLP1R expression, and wings show 95%% confidence intervals. The",
  "dashed line marks an odds ratio of one, implying no effect. \u201cp\u201d represents the nominal two-sided p-value."),
  n("740.3"), n("740.1"))), paste0(stem, ".legend.txt"), useBytes = TRUE)

####copy for the paper
if (dir.exists(paper_figures)) {
  stopifnot(file.copy(paste0(stem, ".png"), file.path(paper_figures, "Figure 4 mvp-m15-forest.png"), overwrite = TRUE))
}
cat("mvp-m15-forest", if (dir.exists(paper_figures)) "(copied to the paper)", "\n")
