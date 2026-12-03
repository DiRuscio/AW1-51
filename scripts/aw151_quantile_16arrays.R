## aw151_quantile_16arrays.R
## AW1-51 off-target analysis on ALL 16 arrays with the PAPER's pipeline.
##   minfi + preprocessQuantile + EPIC v1 annotation (ilm10b4, hg19) + limma
##   Maksimovic/Phipson/Oshlack workflow, as declared in the paper M&M.
## All 16 arrays are normalised TOGETHER (preprocessQuantile is a between-array
## method: the result for any sample depends on which samples are in the set).
## Contrasts are then fitted per cell line x timepoint, paired by transfection.
## One threshold everywhere: FDR < 0.1.
##
## In the paper: the K562 48 h and 72 h volcanoes are Figure 2B and the A549
## 48 h volcano is Figure S10. All four contrasts are drawn in one panel and
## tabulated; the A549 72 h contrast is not shown in the paper.
##
## Run from the EPIC working directory (see README)  (or set RAW below)

suppressPackageStartupMessages({
  library(minfi)
  library(IlluminaHumanMethylationEPICmanifest)
  library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
  library(limma)
  library(ggplot2)
  library(patchwork)
})

## The figures are themed in Arial, which ragg provides for the raster output. The base
## pdf() device carries metrics for the standard PostScript families only and stops with
## "failed to find or load PDF CID font" when asked for Arial, so Arial is registered on
## that device with Helvetica's metrics. This keeps one set of plot objects for both the
## PNG and the vector PDF.
if (!"Arial" %in% names(grDevices::pdfFonts()))
  grDevices::pdfFonts(Arial = grDevices::pdfFonts()$Helvetica)

RAW <- "."                       # root that contains the two batch folders
OUT <- file.path(getwd(), "quantile_16arrays")
dir.create(OUT, showWarnings = FALSE)
FDR_CUT <- 0.1

## ---------------------------------------------------------------- 1. layout
## Sentrix position -> cell line / timepoint / treatment / transfection pair
layout <- data.frame(
  Slide = c(rep("203752100102", 8), rep("203524200097", 8)),
  Array = rep(sprintf("R%02dC01", 1:8), 2),
  line  = c(rep("A549", 8), rep("K562", 8)),
  time  = rep(c("48h","48h","72h","72h","48h","48h","72h","72h"), 2),
  trt   = rep(c("NC","AW","NC","AW","NC","AW","NC","AW"), 2),
  pair  = rep(c("p1","p1","p2","p2","p3","p3","p4","p4"), 2),
  sample = c("NC_260","AW_261","NC_262","AW_263","NC_270","AW_271","NC_272","AW_273",
             "NC_192","AW_193","NC_194","AW_195","NC_200","AW_201","NC_202","AW_203"),
  stringsAsFactors = FALSE
)
layout$Basename_key <- paste(layout$Slide, layout$Array, sep = "_")

## ---------------------------------------------------------------- 2. read
idats <- list.files(RAW, pattern = "_Grn\\.idat$", recursive = TRUE,
                    full.names = TRUE, ignore.case = TRUE)
idats <- idats[!grepl("textClipping", idats)]
base  <- unique(sub("_Grn\\.idat$", "", idats, ignore.case = TRUE))
key   <- basename(base)
cat("IDAT basenames found:", length(base), "\n")

idx <- match(layout$Basename_key, key)
if (any(is.na(idx))) {
  cat("MISSING:\n"); print(layout$Basename_key[is.na(idx)])
  cat("\nFound on disk:\n"); print(key)
  stop("not all 16 arrays were located")
}

targets <- layout
targets$Basename <- base[idx]
rgSet <- read.metharray(targets$Basename, verbose = TRUE, force = TRUE)
colnames(rgSet) <- targets$sample
cat("arrays read:", ncol(rgSet), "\n")

## ---------------------------------------------------------------- 3. QC
detP <- detectionP(rgSet)
cat("\n== mean detection p per array ==\n")
print(round(colMeans(detP), 6))

ok <- colMeans(detP) < 0.05
if (!all(ok)) cat("WARNING, arrays with a high mean detP:",
                  paste(colnames(detP)[!ok], collapse = ", "), "\n")

## sex check (before removing the sex chromosomes) -> verifies the mapping
gr <- mapToGenome(ratioConvert(preprocessRaw(rgSet)))
sx <- getSex(gr)
cat("\n== predicted sex (A549 expected M, K562 expected F) ==\n")
print(data.frame(sample = targets$sample, line = targets$line,
                 predicted = sx$predictedSex), row.names = FALSE)

## ----------------------------------------------------- 4. normalisation
## ALL 16 TOGETHER. That is the point: quantile is a between-array procedure.
mSet <- preprocessQuantile(rgSet)
cat("\npreprocessQuantile on", ncol(mSet), "array\n")

detP <- detP[match(featureNames(mSet), rownames(detP)), ]
keep <- rowSums(detP < 0.01) == ncol(mSet)
mSet <- mSet[keep, ]
cat("after the detection p filter:", nrow(mSet), "CpG\n")

mSet <- dropLociWithSnps(mSet)
cat("after removing SNP-overlapping probes:", nrow(mSet), "CpG\n")

ann <- getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
sexprobes <- rownames(ann)[ann$chr %in% c("chrX", "chrY")]
mSet <- mSet[!(featureNames(mSet) %in% sexprobes), ]
cat("after removing the sex chromosomes:", nrow(mSet), "CpG\n")

beta <- getBeta(mSet)
mval <- getM(mSet)
mval[!is.finite(mval)] <- NA
write.csv(beta, file.path(OUT, "AW151_QUANTILE_betas_16arrays.csv"))

## QC: high-methylation tail, under THIS normalisation
hi <- colMeans(beta > 0.8, na.rm = TRUE)
lo <- colMeans(beta < 0.2, na.rm = TRUE)
qc <- data.frame(sample = targets$sample, line = targets$line, time = targets$time,
                 trt = targets$trt, frac_beta_gt_0.8 = round(hi, 4),
                 frac_beta_lt_0.2 = round(lo, 4), median_beta = round(apply(beta, 2, median, na.rm = TRUE), 4))
cat("\n== QC of the distribution tails (quantile) ==\n"); print(qc, row.names = FALSE)

## ------------------------------------------------- 5. paired contrasts
run_contrast <- function(cell, tp) {
  sel <- targets$line == cell & targets$time == tp
  tg  <- targets[sel, ]
  M   <- mval[, tg$sample, drop = FALSE]
  B   <- beta[, tg$sample, drop = FALSE]
  pair <- factor(tg$pair)
  trt  <- factor(tg$trt, levels = c("NC", "AW"))
  design <- model.matrix(~ pair + trt)
  fit <- eBayes(lmFit(M, design))
  co  <- grep("^trtAW$", colnames(design), value = TRUE)
  tt  <- topTable(fit, coef = co, number = Inf, sort.by = "none")

  nc <- tg$sample[tg$trt == "NC"]; aw <- tg$sample[tg$trt == "AW"]
  dB <- rowMeans(B[, aw, drop = FALSE]) - rowMeans(B[, nc, drop = FALSE])

  out <- data.frame(cpg = rownames(tt), logFC_M = tt$logFC, dBeta = dB[rownames(tt)],
                    P.Value = tt$P.Value, FDR = tt$adj.P.Val,
                    stringsAsFactors = FALSE)
  out <- out[order(out$FDR, out$P.Value), ]
  a <- ann[match(out$cpg, rownames(ann)), c("chr","pos","UCSC_RefGene_Name","Relation_to_Island")]
  out <- cbind(out, a)

  nsig  <- sum(out$FDR < FDR_CUT)
  hypo  <- sum(out$FDR < FDR_CUT & out$dBeta < 0)
  hyper <- sum(out$FDR < FDR_CUT & out$dBeta > 0)
  praw  <- sum(out$P.Value < 0.05) / (0.05 * nrow(out))
  frhyp <- mean(out$dBeta < 0, na.rm = TRUE)

  cat(sprintf("\n-- %s %s --\n  CpGs tested %d | FDR<%.2f: %d (%d hypo / %d hyper)\n  lowest FDR %.3g | raw p<0.05 vs expected: %.2fx | %% CpGs hypo: %.1f%%\n",
              cell, tp, nrow(out), FDR_CUT, nsig, hypo, hyper,
              min(out$FDR, na.rm = TRUE), praw, 100 * frhyp))
  if (nsig > 0) print(head(out[out$FDR < FDR_CUT, ], 10), row.names = FALSE)

  write.csv(out, file.path(OUT, sprintf("DMP_%s_%s_quantile.csv", cell, tp)),
            row.names = FALSE)
  list(tab = out, n = nsig, hypo = hypo, hyper = hyper, praw = praw,
       frhyp = frhyp, cell = cell, tp = tp)
}

cat("\n================ CONTRASTS (paired, FDR <", FDR_CUT, ") ================\n")
R <- list()
for (cl in c("A549","K562")) for (tp in c("48h","72h"))
  R[[paste(cl, tp)]] <- run_contrast(cl, tp)

summ <- do.call(rbind, lapply(R, function(x) data.frame(
  line = x$cell, time = x$tp, sig_FDR0.1 = x$n, hypo = x$hypo, hyper = x$hyper,
  raw_p_ratio = round(x$praw, 2), pct_hypo = round(100 * x$frhyp, 1))))
cat("\n================= SUMMARY =================\n"); print(summ, row.names = FALSE)
write.csv(summ, file.path(OUT, "summary_quantile_16arrays.csv"), row.names = FALSE)

## ------------------------------------------------------------ 6. figures
th <- theme_classic(base_size = 11, base_family = "Arial") +
  theme(plot.title = element_text(size = 11, face = "plain", hjust = 0.5),
        axis.text = element_text(colour = "black"))

volc <- function(x) {
  d <- x$tab
  d$sig <- d$FDR < FDR_CUT
  d <- d[!is.na(d$dBeta) & !is.na(d$P.Value), ]
  ggplot(d, aes(dBeta, -log10(P.Value))) +
    geom_hex(data = subset(d, !sig), bins = 120, aes(fill = after_stat(count)), show.legend = FALSE) +
    scale_fill_gradient(low = "grey88", high = "grey45", trans = "log10") +
    geom_point(data = subset(d, sig), colour = "#2C6FA6", size = 1.6) +
    geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey60") +
    scale_x_continuous(limits = c(-1, 1)) +
    labs(title = sprintf("%s  %s  (n = %d at FDR < %.1f)", x$cell, x$tp, x$n, FDR_CUT),
         x = expression(Delta*beta*" (AW1-51 - NC)"), y = expression(-log[10]*"(P)")) + th
}
ord <- c("A549 48h","A549 72h","K562 48h","K562 72h")
## cairo_pdf() is not used here: where the cairo shared library is absent while
## capabilities("cairo") still reports TRUE, it signals a warning rather than an error, so
## the failure passes unnoticed and no file is written. Arial is registered on the base
## pdf() device at the top of this script, which is what lets the same plot objects go to
## both the PNG and the vector PDF.
sv <- function(p, f, w, h) {
  ggsave(file.path(OUT, paste0(f, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(OUT, paste0(f, ".pdf")), p, width = w, height = h, device = "pdf")
}

sv(wrap_plots(lapply(R[ord], volc), nrow = 2), "EPIC_Fig2B_FigS10_volcano_quantile", 9.5, 8)

cat("\nfigures and tables in:", OUT, "\n")
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_epic_quantile.txt"))
