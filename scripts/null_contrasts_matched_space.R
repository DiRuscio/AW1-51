## null_contrasts_matched_space.R
## Recomputes the null contrasts in the SAME probe space as panels a-d,
## that is the CpGs present in matched_all_contrasts.csv.
## Normalisation: noob_swan in both arms (the only one used in the figures).
## Output: matched/null_contrasts_matched.csv
## Run from the EPIC working directory (see README).

suppressPackageStartupMessages({
  library(minfi)
  library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
  library(IlluminaHumanMethylationEPICv2anno.20a1.hg38)
})

BASE <- 0.8
MAT  <- file.path("matched", "matched_all_contrasts.csv")
stopifnot(file.exists(MAT))
mc  <- read.csv(MAT, stringsAsFactors = FALSE)
CPG <- unique(mc$cpg)
cat("CpGs in the matched space:", length(CPG), "\n\n")

norm_beta <- function(basenames, samples, annobj) {
  rg <- read.metharray(basenames, verbose = FALSE, force = TRUE)
  sampleNames(rg) <- samples
  detP <- detectionP(rg)
  set.seed(42)
  m <- preprocessSWAN(rg, mSet = preprocessNoob(rg))
  m <- mapToGenome(m)
  keepP <- intersect(featureNames(m), rownames(detP)[rowSums(detP < 0.01) == ncol(detP)])
  m <- m[keepP, ]
  m <- dropLociWithSnps(m)
  ann <- getAnnotation(annobj)
  sexp <- rownames(ann)[ann$chr %in% c("chrX","chrY")]
  m <- m[!(featureNames(m) %in% sexp), ]
  getBeta(m)
}

collapse_v2 <- function(b) {
  g <- sub("_.*$", "", rownames(b))
  s <- rowsum(b, g)
  n <- as.vector(table(g))[match(rownames(s), sort(unique(g)))]
  s / n
}

contrasts_on <- function(b, arm, CT) {
  b <- b[rownames(b) %in% CPG, , drop = FALSE]
  cat(sprintf("%-22s probes after restriction to the matched space: %d\n", arm, nrow(b)))
  do.call(rbind, lapply(CT, function(k) {
    nm <- k[[1]]; ct <- k[[2]]; tr <- k[[3]]
    base <- rowMeans(b[, ct, drop = FALSE])
    dB   <- rowMeans(b[, tr, drop = FALSE]) - base
    ok   <- which(is.finite(base) & base > BASE & is.finite(dB))
    cat(sprintf("   %s  n=%7d  mean %+8.5f  median %+8.5f  %% hypo %5.1f\n",
                nm, length(ok), mean(dB[ok]), median(dB[ok]), 100*mean(dB[ok] < 0)))
    data.frame(norm = "noob_swan", arm = arm, contrast = nm, n = length(ok),
               mean_dBeta = round(mean(dB[ok]), 5),
               median_dBeta = round(median(dB[ok]), 5),
               pct_hypo = round(100*mean(dB[ok] < 0), 1),
               stringsAsFactors = FALSE)
  }))
}

## ---------------- AW1-51 arm (EPIC v1, A549 72 h)
AWs <- "203752100102"
aw_s <- c("NC_262","AW_263","NC_272","AW_273")
aw_a <- c("R03C01","R04C01","R07C01","R08C01")
aw_b <- file.path(".", paste0(AWs, "_", aw_a))
stopifnot(all(file.exists(paste0(aw_b, "_Grn.idat"))))
b_aw <- norm_beta(aw_b, aw_s, IlluminaHumanMethylationEPICanno.ilm10b4.hg19)

CT_aw <- list(
  list("REAL   AW vs NC        ", c("NC_262","NC_272"),  c("AW_263","AW_273")),
  list("NULL   NC_272 vs NC_262", c("NC_262"),           c("NC_272")),
  list("NULL   AW_273 vs AW_263", c("AW_263"),           c("AW_273")),
  list("NULL   pair4 vs pair2  ", c("NC_262","AW_263"),  c("NC_272","AW_273")))
r_aw <- contrasts_on(b_aw, "AW1-51  72 h", CT_aw)

## ---------------- 5-azacytidine arm (EPIC v2, A549)
AZd <- "aza_idats"
AZs <- "209648840148"
az_s <- c("CT_1","CT_2","AZA_1","AZA_2")
az_a <- c("R05C01","R06C01","R07C01","R08C01")
az_b <- file.path(AZd, paste0(AZs, "_", az_a))
stopifnot(all(file.exists(paste0(az_b, "_Grn.idat"))))
b_az <- collapse_v2(norm_beta(az_b, az_s, IlluminaHumanMethylationEPICv2anno.20a1.hg38))

CT_az <- list(
  list("REAL   AZA vs CT       ", c("CT_1","CT_2"),   c("AZA_1","AZA_2")),
  list("NULL   CT_2 vs CT_1    ", c("CT_1"),          c("CT_2")),
  list("NULL   AZA_2 vs AZA_1  ", c("AZA_1"),         c("AZA_2")),
  list("NULL   odd chip position", c("CT_1","AZA_1"), c("CT_2","AZA_2")))
r_az <- contrasts_on(b_az, "5-azacytidine  72 h", CT_az)

out <- rbind(r_aw, r_az)
write.csv(out, file.path("matched", "null_contrasts_matched.csv"), row.names = FALSE)

cat("\n================ SUMMARY ================\n")
for (a in unique(out$arm)) {
  o <- out[out$arm == a, ]
  cat(sprintf("%-22s effect %+.5f | largest null %+.5f | ratio %.2f\n",
              a, o$mean_dBeta[1],
              o$mean_dBeta[which.max(abs(o$mean_dBeta[-1])) + 1],
              abs(o$mean_dBeta[1]) / max(abs(o$mean_dBeta[-1]))))
}
cat("\nwritten: matched/null_contrasts_matched.csv\n")
writeLines(capture.output(sessionInfo()), file.path("matched", "sessionInfo_epic_nulls.txt"))
