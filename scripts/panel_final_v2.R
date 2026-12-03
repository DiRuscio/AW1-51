## panel_final_v2.R
## The four figures of the A549 72 h comparison, one file each, from one
## single source:
##   a  distribution of the Delta beta values + binomial test      Figure 5A
##   b  heatmap of Delta beta; each column is an independent draw  Figure S7
##      of 1,200 CpGs, so the two columns are NOT matched row by row
##   c  mean change by genomic context                             Figure S9
##   d  volcano                                                    Figure 5B
## All panels read matched/matched_all_contrasts.csv.
## Output in matched/figures_final/
## Run from the EPIC working directory (see README).

suppressPackageStartupMessages({
  library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
  library(ggplot2); library(hexbin); library(scales)
})

OUT <- file.path("matched", "figures_final")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
f <- file.path("matched", "matched_all_contrasts.csv")
stopifnot(file.exists(f))
BASE <- 0.8; K <- 0.05; NHM <- 1200; QCLIP <- 0.90; DPI <- 300
set.seed(42)
has_ragg <- requireNamespace("ragg", quietly = TRUE)
PNG_FAMILY <- if (has_ragg) "Arial" else ""

keep <- c("AW1-51 A549 72h", "5-Aza A549 72h")
lab  <- setNames(c("AW1-51  72 h", "5-azacytidine  72 h"), keep)
COL  <- setNames(c("#6E7B8B", "#C0392B"), keep)
LV   <- c("Open sea","Shelf","Shore","Island")

d <- read.csv(f, stringsAsFactors = FALSE)
d <- d[d$contrast %in% keep & is.finite(d$base) & is.finite(d$dBeta) & is.finite(d$P), ]
ann <- getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
c0 <- ann$Relation_to_Island[match(d$cpg, rownames(ann))]
d$ctx <- ifelse(c0 == "OpenSea", "Open sea",
         ifelse(c0 %in% c("N_Shelf","S_Shelf"), "Shelf",
         ifelse(c0 %in% c("N_Shore","S_Shore"), "Shore",
         ifelse(c0 == "Island", "Island", NA))))
d$contrast <- factor(d$contrast, levels = keep)

S <- list()
for (nm in keep) {
  x <- d[d$contrast == nm & d$base > BASE, ]
  h <- sum(x$dBeta < 0)
  S[[nm]] <- list(n = nrow(x), hypo = h, pct = 100*h/nrow(x),
                  p = binom.test(h, nrow(x), 0.5)$p.value)
}
fmtp <- function(p) if (p < 1e-300) "P < 1e-300" else sprintf("P = %s", format(p, digits = 2, scientific = TRUE))

mk <- function(fam) theme_classic(base_size = 11, base_family = fam) +
  theme(axis.text = element_text(colour = "black"),
        plot.title = element_text(size = 9.5, hjust = 0.5, lineheight = 1.15),
        plot.margin = margin(6, 10, 6, 10),
        legend.title = element_blank(), legend.position = "top",
        strip.background = element_blank())
mkh <- function(fam) theme_minimal(base_size = 11, base_family = fam) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        panel.grid = element_blank(),
        axis.text.x = element_text(colour = "black", size = 10),
        plot.title = element_text(size = 9.5, hjust = 0.5, lineheight = 1.15),
        plot.margin = margin(6, 10, 6, 10))

## ---------------------------------------------------------------- a
pa <- function(th) {
  x <- d[d$base > BASE, ]
  mu <- tapply(x$dBeta, x$contrast, mean)
  ggplot(x, aes(dBeta, colour = contrast, fill = contrast)) +
    geom_density(alpha = 0.18, linewidth = 0.9) +
    geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey45") +
    geom_vline(xintercept = mu[keep[1]], colour = COL[[keep[1]]], linetype = 2) +
    geom_vline(xintercept = mu[keep[2]], colour = COL[[keep[2]]], linetype = 2) +
    scale_colour_manual(values = COL, labels = lab) +
    scale_fill_manual(values = COL, labels = lab) +
    coord_cartesian(xlim = c(-0.10, 0.10)) +
    labs(title = "Distribution of per-probe change\nCpG methylated in the corresponding controls",
         x = expression(Delta*beta), y = "density") + th
}

## ---------------------------------------------------------------- b
## each column is an independent sample, ordered by Delta beta.
## The two columns compare DISTRIBUTIONS, not the same sites.
## Both read the matched table, as a, c and d do.
prep <- function(nm) {
  x  <- d[d$contrast == nm & d$base > BASE, ]
  s  <- sample(seq_len(nrow(x)), min(NHM, nrow(x)))
  v  <- sort(x$dBeta[s], decreasing = TRUE)
  data.frame(row = seq_along(v), dB = as.numeric(v),
             arm = lab[[nm]], stringsAsFactors = FALSE)
}
HM <- rbind(prep(keep[1]), prep(keep[2]))
HM$arm <- factor(HM$arm, levels = lab[keep])
LHM <- as.numeric(quantile(abs(HM$dB), QCLIP))

pb <- function(th) ggplot(HM, aes(arm, row, fill = dB)) +
  geom_raster() +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                       midpoint = 0, limits = c(-LHM, LHM), oob = squish,
                       name = expression(Delta*beta)) +
  scale_y_reverse(expand = c(0, 0)) + scale_x_discrete(expand = c(0, 0)) +
  labs(title = bquote(atop(.(sprintf("%d CpG methylated in controls, drawn at random", NHM)),
                           "rows ordered by " * Delta * beta *
                           .(sprintf("; colour clipped at the %d%% percentile", round(QCLIP * 100))))),
       x = NULL, y = NULL) + th

## ---------------------------------------------------------------- c
pc <- function(th) {
  x <- d[!is.na(d$ctx), ]; x$ctx <- factor(x$ctx, levels = LV)
  a <- aggregate(dBeta ~ contrast + ctx, x, mean)
  ggplot(a, aes(ctx, dBeta, fill = contrast)) +
    geom_col(position = position_dodge(width = 0.72), width = 0.62) +
    geom_hline(yintercept = 0, linewidth = 0.35, colour = "grey40") +
    scale_fill_manual(values = COL, labels = lab) +
    labs(title = "Change by genomic context", x = NULL,
         y = expression("mean "*Delta*beta)) + th + theme(legend.position = "none")
}

## ---------------------------------------------------------------- d
pd <- function(th) {
  x <- d[d$base > BASE, ]
  x$grp <- "ns"; x$grp[x$dBeta <= -K] <- "hypo"; x$grp[x$dBeta >= K] <- "hyper"
  x$panel <- factor(lab[as.character(x$contrast)], levels = lab[keep])
  ggplot(x[x$grp == "ns", ], aes(dBeta, -log10(P))) +
    geom_hex(bins = 95, aes(fill = after_stat(count)), show.legend = FALSE) +
    scale_fill_gradient(low = "grey94", high = "grey74", trans = "log10") +
    geom_point(data = x[x$grp != "ns", ], aes(colour = grp), size = 0.4, alpha = 0.55) +
    scale_colour_manual(values = c(hypo = "#2C6FA6", hyper = "#C0392B"), guide = "none") +
    geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey50") +
    facet_wrap(~ panel, nrow = 1) + coord_cartesian(xlim = c(-0.4, 0.4)) +
    labs(title = expression(atop("Volcano; colour marks an effect-size cut-off of 0.05 in absolute " *
                                Delta * beta * ",", "not statistical significance")),
         x = expression(Delta*beta), y = expression(-log[10]*"(P)")) + th +
    theme(legend.position = "none")
}

## Vector output uses the base pdf() device, as in matched_normalisation.R.
## cairo_pdf() is not used: where the cairo shared library is absent but R still
## reports capabilities("cairo") as TRUE, cairo_pdf() signals a warning rather than
## an error, so the failure is not caught and no file is written.
opdf <- function(path, w, h) {
  pdf(path, width = w, height = h, family = "Helvetica")
  invisible(TRUE)
}

opng <- function(path, w, h) {
  if (has_ragg) ragg::agg_png(path, width = w, height = h, units = "in", res = DPI, background = "white") else png(path, width = w, height = h, units = "in", res = DPI, bg = "white")
}

## One file per panel, named after the figure it becomes in the paper.
FIG <- c(pa = "Fig5A_delta_beta_density", pb = "FigS7_delta_beta_heatmap",
         pc = "FigS9_change_by_genomic_context", pd = "Fig5B_volcano")

for (g in c("pa","pb","pc","pd")) {
  w <- if (g == "pd") 9.5 else if (g == "pb") 4.8 else 5.6
  h <- if (g == "pb") 6.2 else 4.4
  th <- if (g == "pb") mkh(PNG_FAMILY) else mk(PNG_FAMILY)
  thp <- if (g == "pb") mkh("Helvetica") else mk("Helvetica")
  f2 <- file.path(OUT, FIG[[g]])
  opng(paste0(f2, ".png"), w, h); print(get(g)(th)); invisible(dev.off())
  opdf(paste0(f2, ".pdf"), w, h)
  print(get(g)(thp)); invisible(dev.off())
  cat("written:", basename(f2), ".png/.pdf\n")
}

## ------------------------------------------------ numbers for the legends
cat("\n================ NUMBERS FOR THE LEGENDS ================\n")
cat(sprintf("Total CpGs in the matched space (per arm): %d\n", sum(d$contrast == keep[1])))
for (nm in keep)
  cat(sprintf("%-18s base>%.1f: %d | hypo %d (%.1f%%) | %s\n", nm, BASE,
              S[[nm]]$n, S[[nm]]$hypo, S[[nm]]$pct, fmtp(S[[nm]]$p)))
cat(sprintf("heatmap colour limit (|dBeta| at the %d%% percentile): %.4f\n", round(QCLIP*100), LHM))
for (nm in keep) {
  x <- d[d$contrast == nm & d$base > BASE, ]
  xk <- x[abs(x$dBeta) >= K, ]
  cat(sprintf("%-18s above |dBeta|>=%.2f: %d | hypo %d (%.1f%%) | hyper %d\n", nm, K,
              nrow(xk), sum(xk$dBeta < 0), 100*mean(xk$dBeta < 0), sum(xk$dBeta > 0)))
}
cat("\ndone, in", OUT, "\n")
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_epic_panels.txt"))
