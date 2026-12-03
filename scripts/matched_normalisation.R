## matched_normalisation.R
## Comparison with IDENTICAL NORMALISATION for the two arms.
## Until now AW1-51 was in preprocessQuantile (between-array, compressing) and
## 5-Aza in NOOB+SWAN (within-sample, preserving): part of the separation
## could have been method rather than biology. Here both arms are processed with
## NOOB+SWAN, brought to the same probe space (EPIC v1) and compared.
##
## Each contrast is normalised on its own 4 arrays: always and only NC vs AW1-51,
## or CT vs 5-Aza, within the same cell line and the same timepoint.
##
## Run from the EPIC working directory (see README).
##   The 5-azacytidine IDATs are read from the aza_idats subfolder.

suppressPackageStartupMessages({
  library(minfi); library(limma)
  library(IlluminaHumanMethylationEPICmanifest)
  library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
  library(IlluminaHumanMethylationEPICv2manifest)
  library(IlluminaHumanMethylationEPICv2anno.20a1.hg38)
  library(AnnotationHub)
})

AW_DIR <- normalizePath(".")
AZ_DIR <- "aza_idats"
OUT    <- file.path(AW_DIR, "matched")
dir.create(OUT, showWarnings = FALSE)
FDR_CUT <- 0.1

annv1 <- getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
sexv1 <- rownames(annv1)[annv1$chr %in% c("chrX","chrY")]

## ------------------------------------------------ AW1-51, per contrast
lay <- data.frame(
  key  = c(paste0("203752100102_R0", 1:8, "C01"), paste0("203524200097_R0", 1:8, "C01")),
  line = c(rep("A549", 8), rep("K562", 8)),
  time = rep(c("48h","48h","72h","72h","48h","48h","72h","72h"), 2),
  trt  = rep(c("CT","TR","CT","TR","CT","TR","CT","TR"), 2),
  pair = rep(c("p1","p1","p2","p2","p3","p3","p4","p4"), 2),
  samp = c("NC_260","AW_261","NC_262","AW_263","NC_270","AW_271","NC_272","AW_273",
           "NC_192","AW_193","NC_194","AW_195","NC_200","AW_201","NC_202","AW_203"),
  stringsAsFactors = FALSE)
iw <- list.files(AW_DIR, pattern = "_Grn\\.idat$", full.names = TRUE, ignore.case = TRUE)
bw <- unique(sub("_Grn\\.idat$", "", iw, ignore.case = TRUE))
lay$Basename <- bw[match(lay$key, basename(bw))]
stopifnot(!any(is.na(lay$Basename)))

prep_aw <- function(cell, tp) {
  tg <- lay[lay$line == cell & lay$time == tp, ]
  rg <- read.metharray(tg$Basename, verbose = FALSE, force = TRUE)
  colnames(rg) <- tg$samp
  dP <- detectionP(rg)
  set.seed(42)
  m  <- preprocessSWAN(rg, mSet = preprocessNoob(rg))       # same chain as the AZA arm
  m  <- mapToGenome(m)
  dP <- dP[match(featureNames(m), rownames(dP)), ]
  m  <- m[rowSums(dP < 0.01) == ncol(m), ]
  m  <- dropLociWithSnps(m)
  m  <- m[!(featureNames(m) %in% sexv1), ]
  b  <- getBeta(m)
  cat(sprintf("  AW1-51 %s %s: %d probes\n", cell, tp, nrow(b)))
  list(beta = b, tg = tg, paired = TRUE)
}

## ------------------------------------------------------------- 5-Aza
prep_az <- function() {
  ia <- list.files(AZ_DIR, pattern = "_Grn\\.idat$", full.names = TRUE, ignore.case = TRUE)
  ba <- unique(sub("_Grn\\.idat$", "", ia, ignore.case = TRUE))
  ## Only the four A549 arrays of this chip enter the analysis, positions R05C01 to R08C01.
  ## The four K562 5-azacytidine arrays on the same chip appear in no panel of the paper and
  ## are not deposited. Restricting the call here changes no beta value: preprocessNoob draws
  ## no random numbers, and the one random step in preprocessSWAN draws the probe subset from
  ## the probe set alone, so it is identical whatever arrays are in the call; each array is
  ## then normalised from its own column and its own background.
  ba <- ba[grepl("R0[5-8]C01", basename(ba))]
  stopifnot(length(ba) == 4)
  pos <- regmatches(basename(ba), regexpr("R0[5-8]C01", basename(ba)))
  k <- data.frame(pos = sprintf("R0%dC01", 5:8),
                  line = rep("A549", 4),
                  trt = c("CT","CT","TR","TR"),
                  stringsAsFactors = FALSE)
  mt <- k[match(pos, k$pos), ]
  mt$samp <- paste(mt$line, mt$trt, mt$pos, sep = "_")
  rg <- read.metharray(ba, verbose = FALSE, force = TRUE)
  colnames(rg) <- mt$samp
  set.seed(42)
  m <- preprocessSWAN(rg, mSet = preprocessNoob(rg))
  b <- getBeta(m)
  ## Processed data for the 5-azacytidine arrays, written on the native EPIC v2 probe
  ## identifiers, before replicate probes are collapsed and before identifiers are matched
  ## to EPIC v1. This is the processed matrix deposited for these samples: the collapsing
  ## and the cross-version matching below are steps of the comparison with AW1-51, not of
  ## the processing of these arrays.
  dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
  write.csv(round(b, 4), file.path(OUT, "AZA_NOOB_SWAN_betas_4arrays_EPICv2.csv"))
  cat(sprintf("  5-Aza: wrote native v2 beta matrix, %d probes x %d arrays\n",
              nrow(b), ncol(b)))
  core <- sub("_.*$", "", rownames(b))
  if (any(duplicated(core))) {
    n <- as.vector(table(core)); s <- rowsum(b, core, na.rm = TRUE)
    b <- s / n[match(rownames(s), names(table(core)))]
  }
  man <- AnnotationHub()[["AH116484"]]
  man$core <- sub("_.*$", "", rownames(man))
  v1 <- man$EPICv1probeID[match(rownames(b), man$core)]
  ok <- !is.na(v1) & v1 != "" & !duplicated(v1)
  b <- b[ok, ]; rownames(b) <- v1[ok]
  b <- b[rownames(b) %in% rownames(annv1), , drop = FALSE]
  b <- b[!(rownames(b) %in% sexv1), , drop = FALSE]
  cat(sprintf("  5-Aza: %d probes mapped onto v1\n", nrow(b)))
  list(beta = b, meta = mt)
}

cat("\n== preprocessing (NOOB+SWAN for both arms) ==\n")
AW <- list()
for (cl in c("A549","K562")) for (tp in c("48h","72h"))
  AW[[paste("AW1-51", cl, tp)]] <- prep_aw(cl, tp)
AZ <- prep_az()

## -------------------------------------- probe space common to all
common <- Reduce(intersect, c(lapply(AW, function(x) rownames(x$beta)),
                              list(rownames(AZ$beta))))
cat("\nprobes common to all contrasts:", length(common), "\n")

## -------------------------------------------- contrasts on a common basis
one <- function(b, ct, tr, pair = NULL, lab) {
  b <- b[common, c(ct, tr), drop = FALSE]
  M <- log2(pmax(pmin(b, 1 - 1e-6), 1e-6) / (1 - pmax(pmin(b, 1 - 1e-6), 1e-6)))
  g <- factor(c(rep("CT", length(ct)), rep("TR", length(tr))), levels = c("CT","TR"))
  design <- if (is.null(pair)) model.matrix(~ g) else model.matrix(~ factor(pair) + g)
  fit <- eBayes(lmFit(M, design))
  co <- grep("^gTR$", colnames(design), value = TRUE)
  tt <- topTable(fit, coef = co, number = Inf, sort.by = "none")
  base <- rowMeans(b[, ct, drop = FALSE]); dB <- rowMeans(b[, tr, drop = FALSE]) - base
  lfc <- tt$logFC[match(rownames(b), rownames(tt))]
  d <- data.frame(contrast = lab, cpg = rownames(b), base = base, dBeta = dB, logFC_M = lfc,
                  P = tt$P.Value[match(rownames(b), rownames(tt))],
                  FDR = tt$adj.P.Val[match(rownames(b), rownames(tt))],
                  stringsAsFactors = FALSE)
  cat(sprintf("%-28s FDR<%.1f: %4d | FDR min %.3f | %% hypo %.1f | mean dBeta %+.5f\n",
              lab, FDR_CUT, sum(d$FDR < FDR_CUT, na.rm = TRUE),
              min(d$FDR, na.rm = TRUE), 100 * mean(d$dBeta < 0), mean(d$dBeta)))
  d
}

cat("\n== contrasts, identical normalisation, identical probes ==\n")
R <- list()
for (nm in names(AW)) {
  x <- AW[[nm]]; tg <- x$tg
  R[[nm]] <- one(x$beta, tg$samp[tg$trt == "CT"], tg$samp[tg$trt == "TR"],
                 pair = tg$pair[order(tg$trt)], lab = nm)
}
for (cl in "A549") {
  s <- AZ$meta$line == cl
  lab <- paste("5-Aza", cl, "72h")
  R[[lab]] <- one(AZ$beta, AZ$meta$samp[s & AZ$meta$trt == "CT"],
                  AZ$meta$samp[s & AZ$meta$trt == "TR"], pair = NULL, lab = lab)
}
allr <- do.call(rbind, R)
write.csv(allr, file.path(OUT, "matched_all_contrasts.csv"), row.names = FALSE)

## --------------------------------------------------- profile by decile
cat("\n== mean dBeta by baseline decile ==\n")
prof <- do.call(rbind, lapply(names(R), function(nm) {
  d <- R[[nm]]; dec <- cut(d$base, seq(0, 1, 0.1), include.lowest = TRUE)
  data.frame(contrast = nm, mid = seq(0.05, 0.95, 0.1),
             mean_dBeta = as.numeric(tapply(d$dBeta, dec, mean, na.rm = TRUE)))
}))
print(reshape(prof, idvar = "contrast", timevar = "mid", direction = "wide"),
      row.names = FALSE)

## This script writes no figure. Its output is matched_all_contrasts.csv, the
## per-CpG table that panel_final_v2.R and null_contrasts_matched_space.R read
## to draw Figures 5, S7, S8 and S9.

cat("\ndone, in", OUT, "\n")
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_epic_matched.txt"))
