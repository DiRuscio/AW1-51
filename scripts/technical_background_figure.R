## ---------------------------------------------------------------------------
## technical_background_figure.R
## Figure S8: the effect of each treatment against its own technical background.
##
##   - labels are matched BY CONTRAST NAME, not by row position: if the CSV
##     changes order or carries an unexpected contrast the script stops instead
##     of silently mislabelling the bars
##   - the x axis uses a key unique to each arm ("control vs control" appears in
##     both arms, and as a shared level it broke the order of the bars)
##   - stacked panels: sixteen bars side by side leave no room for the labels
##   - the effect / background ratio is defined in the caption
##
## Input: null_contrasts_matched.csv (norm, arm, contrast, n, mean_dBeta,
##        median_dBeta, pct_hypo), written by null_contrasts_matched_space.R.
## Run from the EPIC working directory (see README).
## ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

SRC <- "null_contrasts_matched.csv"
if (!file.exists(SRC)) SRC <- file.path("matched", "null_contrasts_matched.csv")
stopifnot(file.exists(SRC))
OUT <- if (dirname(SRC) == ".") "." else dirname(SRC)

TRT_AW <- "#44546A"; TRT_AZ <- "#B2182B"; NULc <- "#C9C9C9"

d <- read.csv(SRC, stringsAsFactors = FALSE)
d$contrast <- trimws(d$contrast)
d$arm <- trimws(gsub("\\s+", " ", d$arm))

LAB <- c(
  "REAL   AW vs NC"          = "AW1-51\nvs NC",
  "NULL   NC_272 vs NC_262"  = "control\nvs control",
  "NULL   AW_273 vs AW_263"  = "treated\nvs treated",
  "NULL   pair4 vs pair2"    = "transfection\n1 vs 2",
  "REAL   AZA vs CT"         = "5-Aza\nvs control",
  "NULL   CT_2 vs CT_1"      = "control\nvs control",
  "NULL   AZA_2 vs AZA_1"    = "treated\nvs treated",
  "NULL   odd chip position" = "chip position\nodd vs even")

unknown <- setdiff(d$contrast, names(LAB))
if (length(unknown))
  stop("contrasts in the CSV that the label map does not cover; add them to LAB before drawing:\n  ",
       paste(unknown, collapse = "\n  "))

d$label <- LAB[d$contrast]
d$type  <- ifelse(grepl("^REAL", d$contrast), "treatment", "null")

arms <- c(grep("AW1-51", unique(d$arm), value = TRUE),
          grep("aza", unique(d$arm), value = TRUE, ignore.case = TRUE))
d$arm <- factor(d$arm, levels = arms)
d <- d[order(d$arm, d$type != "treatment"), ]

## key unique to each arm, so the order of the bars is guaranteed
d$key <- factor(paste(as.integer(d$arm), d$label, sep = "|"),
                levels = paste(as.integer(d$arm), d$label, sep = "|"))
xlab_map <- setNames(as.character(d$label), as.character(d$key))

d$fill <- ifelse(d$type == "null", NULc,
           ifelse(grepl("AW1-51", d$arm), TRT_AW, TRT_AZ))
cols <- setNames(d$fill, as.character(d$key))

## effect / background = the treatment contrast over the largest of the three nulls
ratio <- do.call(rbind, lapply(levels(d$arm), function(a) {
  x <- d[d$arm == a, ]
  r <- abs(x$mean_dBeta[x$type == "treatment"]) / max(abs(x$mean_dBeta[x$type == "null"]))
  data.frame(arm = a, lab = sprintf("effect / background = %.1f", r),
             stringsAsFactors = FALSE)
}))
ratio$arm <- factor(ratio$arm, levels = levels(d$arm))
ratio$y <- sapply(levels(d$arm), function(a) {
  v <- d$mean_dBeta[d$arm == a]
  if (abs(max(v)) >= abs(min(v))) max(v) * 1.30 else min(v) * 1.10
})

base_theme <- theme_classic(base_size = 12, base_family = "Helvetica") +
  theme(strip.background = element_blank(),
        strip.text = element_text(size = 12, margin = margin(b = 6)),
        axis.text.x = element_text(size = 10, lineheight = 0.95, colour = "grey20"),
        axis.title.y = element_text(size = 11),
        plot.title = element_text(size = 12, hjust = 0.5, lineheight = 1.2,
                                  margin = margin(b = 4)),
        plot.margin = margin(6, 12, 4, 6),
        panel.spacing.x = unit(14, "pt"),
        legend.position = "none")

pa <- ggplot(d, aes(key, mean_dBeta, fill = key)) +
  geom_col(width = 0.66) +
  geom_hline(yintercept = 0, colour = "grey30", linewidth = 0.4) +
  geom_text(data = ratio, aes(x = 2.5, y = y, label = lab), inherit.aes = FALSE,
            size = 3.4, colour = "grey35") +
  facet_wrap(~ arm, scales = "free_x") +
  scale_x_discrete(labels = xlab_map) +
  scale_fill_manual(values = cols) +
  labs(x = NULL, y = expression(mean~Delta*beta),
       title = paste("Effect against its own technical background",
                     "treatment contrast and three null contrasts on the same arrays",
                     sep = "\n")) +
  base_theme

pb <- ggplot(d, aes(key, pct_hypo, fill = key)) +
  geom_col(width = 0.66) +
  geom_hline(yintercept = 50, linetype = 2, colour = "grey45", linewidth = 0.45) +
  facet_wrap(~ arm, scales = "free_x") +
  scale_x_discrete(labels = xlab_map) +
  scale_fill_manual(values = cols) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.06))) +
  labs(x = NULL, y = "% of methylated CpGs losing methylation",
       title = paste("Direction of the change",
                     "dashed line: no directional change (50%)", sep = "\n")) +
  base_theme

fig <- (pa / pb) + plot_annotation(
  tag_levels = "a",
  caption = paste(
    "Each null contrast compares arrays between which no treatment difference can exist: one control against the",
    "other, one treated against the other, and a split that puts one control and one treated on each side (by",
    "transfection for AW1-51, by chip position for 5-azacytidine). Effect / background is the treatment contrast",
    "divided by the largest of the three nulls.", sep = "\n"),
  theme = theme(plot.caption = element_text(size = 8.5, colour = "grey40", hjust = 0,
                                            lineheight = 1.3, family = "Helvetica"),
                plot.tag = element_text(size = 13, face = "bold", family = "Helvetica")))

W <- 9.6; H <- 9.2
PNG <- file.path(OUT, "FigS8_technical_background.png")
PDF <- file.path(OUT, "FigS8_technical_background.pdf")
if (requireNamespace("ragg", quietly = TRUE)) {
  ragg::agg_png(PNG, width = W, height = H, units = "in", res = 300)
  print(fig); dev.off()
} else ggsave(PNG, fig, width = W, height = H, dpi = 300)
## Vector output uses the base pdf() device rather than cairo_pdf(), which fails
## without the cairo shared library while capabilities("cairo") still reports TRUE.
pdf(PDF, width = W, height = H, family = "Helvetica")
print(fig); dev.off()

cat("\norder of the bars as drawn:\n")
print(d[, c("arm","label","type","mean_dBeta","pct_hypo")], row.names = FALSE)
cat("\n"); print(ratio[, c("arm","lab")], row.names = FALSE)
cat("\nwritten: FigS8_technical_background.png / .pdf\n")
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_epic_figS8.txt"))
