## ---------------------------------------------------------------------------
## AW1-51 RNA-seq - complete reanalysis starting from the aligned counts
##
## Input: the featureCounts matrices produced by the original STAR alignment
##        (Ensembl GRCh38.112, featureCounts -M -O -p), A549 and K562, 72 h,
##        two NC controls and two AW1-51 treated samples per cell line.
##
## Output, all in this directory:
##   Fig_a_volcano_global.png/pdf      volcanoes of the global DEGs, K562 and A549
##   Fig_b_volcano_cebpa.png/pdf       same volcanoes with the CEBPA targets marked
##   Fig_d_heatmap_cebpa_A549.png/pdf  heatmap of the differential CEBPA targets;
##                                     no K562 heatmap is written, that line has none
##   TableS1_DEG.xlsx                  six sheets, same structure as the original
##   DESeq2_<line>_allgenes.csv        complete table for each cell line
##
## Declared definitions: DEG = padj < 0.05 and |log2FC| > 1; universe = genes with
## non-NA padj; CEBPA target annotation = CHEA list (Harmonizome).
## ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(DESeq2); library(ggplot2); library(pheatmap); library(openxlsx)
})

CHEA_FILE <- "CHEA_CEBPA_targets.txt"   # must be present in the working directory
PAD <- 0.05; LFC <- 1
COL_DOWN <- "#2166AC"; COL_UP <- "#B2182B"; COL_NS <- "grey75"

## ---- CHEA list --------------------------------------------------------------
stopifnot(file.exists(CHEA_FILE))
CHEA <- unique(toupper(readLines(CHEA_FILE, warn = FALSE)))
cat(sprintf("CHEA list: %d genes\n", length(CHEA)))

## ---- reading and DESeq2 -----------------------------------------------------
read_fc <- function(f) {
  x <- read.delim(f, comment.char = "#", check.names = FALSE)
  ## Accepts both the headers featureCounts writes, which are full paths to the BAM files,
  ## and the library names used in GEO, which are those paths reduced to the sample name.
  ## The substitution on the next line is a no-op on the latter.
  bam <- grep("\\.bam$|_(nc|sa)72$", colnames(x), value = TRUE)
  stopifnot(length(bam) == 4)
  m <- as.matrix(x[, bam, drop = FALSE])
  colnames(m) <- sub(".*/([A-Za-z0-9]+[-_][0-9]+_[a-z]+72).*", "\\1", bam)
  rownames(m) <- x$Geneid; storage.mode(m) <- "integer"
  list(counts = m, sym = setNames(ifelse(is.na(x$gene_name) | x$gene_name == "",
                                         x$Geneid, x$gene_name), x$Geneid)) }

analyse <- function(f, line) {
  z <- read_fc(f); m <- z$counts; sym <- z$sym
  grp <- factor(ifelse(grepl("_nc", colnames(m)), "NC", "AW"), levels = c("NC","AW"))
  cat(sprintf("\n%s: %d genes, samples %s (%s)\n", line, nrow(m),
              paste(colnames(m), collapse = ", "), paste(grp, collapse = "/")))
  d <- DESeqDataSetFromMatrix(m, data.frame(grp), ~ grp)
  d <- d[rowSums(counts(d)) > 0, ]
  d <- DESeq(d, quiet = TRUE)
  r <- as.data.frame(results(d))
  r$gene   <- sym[rownames(r)]
  r$ensembl <- rownames(r)
  r$SYM    <- toupper(r$gene)
  r$cebpa  <- ifelse(r$SYM %in% CHEA, "yes", "no")
  r$sig    <- !is.na(r$padj) & r$padj < PAD & abs(r$log2FoldChange) > LFC
  cat(sprintf("  tested %d | padj<%.2f %d | DEG (padj<%.2f & |lfc|>%d) %d  (%d up / %d down)\n",
              sum(!is.na(r$padj)), PAD, sum(!is.na(r$padj) & r$padj < PAD), PAD, LFC,
              sum(r$sig), sum(r$sig & r$log2FoldChange > 0), sum(r$sig & r$log2FoldChange < 0)))
  cat(sprintf("  DEGs annotated as CEBPA targets (CHEA): %d\n", sum(r$sig & r$cebpa == "yes")))
  ## check: does the symbol filter explain the original count?
  has <- !grepl("^ENSG", r$gene)
  cat(sprintf("  [check] genes with a symbol only: tested %d | DEG %d\n",
              sum(!is.na(r$padj) & has), sum(r$sig & has)))
  write.csv(r, sprintf("DESeq2_%s_allgenes.csv", line), row.names = FALSE)
  list(res = r, dds = d) }

A <- analyse("A549_all", "A549")
K <- analyse("K562_all", "K562")

## ---- panel a: global volcanoes -------------------------------------------
vol_df <- function(r, line) {
  r$cls <- ifelse(r$sig, "padj & log2FC",
            ifelse(!is.na(r$padj) & r$padj < PAD, "padj only",
             ifelse(abs(r$log2FoldChange) > LFC, "log2FC only", "NS")))
  r$cls <- factor(r$cls, levels = c("NS","log2FC only","padj only","padj & log2FC"))
  r$line <- line; r[!is.na(r$padj), ] }
V <- rbind(vol_df(K$res, "K562  AW1-51 vs NC"), vol_df(A$res, "A549  AW1-51 vs NC"))
V$line <- factor(V$line, levels = c("K562  AW1-51 vs NC","A549  AW1-51 vs NC"))

p <- ggplot(V, aes(log2FoldChange, -log10(padj), colour = cls)) +
  geom_vline(xintercept = c(-LFC, LFC), linetype = 2, colour = "grey60", linewidth = .35) +
  geom_hline(yintercept = -log10(PAD), linetype = 2, colour = "grey60", linewidth = .35) +
  geom_point(size = .7, alpha = .75) +
  scale_colour_manual(values = c("NS" = COL_NS, "log2FC only" = "#9ECAE1",
                                 "padj only" = "#6BAED6", "padj & log2FC" = COL_UP), name = NULL) +
  facet_wrap(~ line, nrow = 1, scales = "free_y") +
  labs(x = expression(Log[2]~fold~change), y = expression(-Log[10]~adjusted~P)) +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  theme_bw(base_size = 12, base_family = "Helvetica") +
  theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"),
        strip.text = element_text(face = "bold"), legend.position = "right")
ggsave("Fig_a_volcano_global.png", p, width = 11, height = 5, dpi = 300)
ggsave("Fig_a_volcano_global.pdf", p, width = 11, height = 5)

## ---- panel b: CEBPA targets highlighted ----------------------------------
V2 <- V; V2$hl <- ifelse(V2$cebpa == "yes", "CEBPA target", "Other")
q <- ggplot() +
  geom_vline(xintercept = c(-LFC, LFC), linetype = 2, colour = "grey60", linewidth = .35) +
  geom_hline(yintercept = -log10(PAD), linetype = 2, colour = "grey60", linewidth = .35) +
  geom_point(data = subset(V2, hl == "Other"), aes(log2FoldChange, -log10(padj)),
             colour = "grey80", size = .6, alpha = .6) +
  geom_point(data = subset(V2, hl == "CEBPA target"),
             aes(log2FoldChange, -log10(padj), colour = sig), shape = 17, size = 1.6) +
  scale_colour_manual(values = c("TRUE" = COL_UP, "FALSE" = "grey45"),
                      labels = c("TRUE" = "CEBPA target, DEG", "FALSE" = "CEBPA target, not DEG"),
                      name = NULL) +
  facet_wrap(~ line, nrow = 1, scales = "free_y") +
  labs(x = expression(Log[2]~fold~change), y = expression(-Log[10]~adjusted~P)) +
  guides(colour = guide_legend(override.aes = list(size = 3))) +
  theme_bw(base_size = 12, base_family = "Helvetica") +
  theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95"),
        strip.text = element_text(face = "bold"))
ggsave("Fig_b_volcano_cebpa.png", q, width = 11, height = 5, dpi = 300)
ggsave("Fig_b_volcano_cebpa.pdf", q, width = 11, height = 5)

## ---- panel d: heatmap of the differentially expressed CEBPA targets --------------------
heat <- function(obj, line) {
  r <- obj$res; sel <- r$sig & r$cebpa == "yes"
  if (sum(sel) < 2) { cat(sprintf("%s: only %d differentially expressed CEBPA targets, heatmap not produced\n",
                                  line, sum(sel))); return(invisible(NULL)) }
  v <- assay(vst(obj$dds, blind = FALSE))[r$ensembl[sel], , drop = FALSE]
  rownames(v) <- make.unique(r$gene[sel])
  grp <- ifelse(grepl("_nc", colnames(v)), "NC", "AW1-51")
  v <- v[, order(grp, decreasing = TRUE)]; grp <- sort(grp, decreasing = TRUE)
  ann <- data.frame(Group = factor(grp, levels = c("NC","AW1-51"))); rownames(ann) <- colnames(v)
  h <- (nrow(v) * 0.11) + 2.2
  for (dev in c("png","pdf")) {
    f <- sprintf("Fig_d_heatmap_cebpa_%s.%s", line, dev)
    pheatmap(v, scale = "row", cluster_cols = FALSE, cluster_rows = TRUE,
             show_rownames = nrow(v) <= 120, fontsize_row = 5.5, fontsize = 10,
             annotation_col = ann,
             annotation_colors = list(Group = c(NC = "grey60", `AW1-51` = COL_UP)),
             color = colorRampPalette(c(COL_DOWN, "white", COL_UP))(101),
             breaks = seq(-1.5, 1.5, length.out = 102),
             main = sprintf("%s - significantly DEG CEBPA targets (n = %d)", line, nrow(v)),
             filename = f, width = 5.4, height = h) }
  cat(sprintf("%s: heatmap with %d differential CEBPA targets\n", line, nrow(v))) }
heat(A, "A549"); heat(K, "K562")

## ---- Table S1 ---------------------------------------------------------------
cols <- c("gene","ensembl","baseMean","log2FoldChange","lfcSE","stat","pvalue","padj","cebpa")
pick <- function(r, what) {
  d <- r[r$sig, cols]; d <- d[order(-d$log2FoldChange), ]
  switch(what,
    all  = d,
    up   = d[d$log2FoldChange > 0, ],
    down = d[d$log2FoldChange < 0, ][order(d$log2FoldChange[d$log2FoldChange < 0]), ]) }
wb <- createWorkbook()
add <- function(nm, d) { addWorksheet(wb, nm); writeData(wb, nm, d); freezePane(wb, nm, firstRow = TRUE) }
add("A549_DEG",                  pick(A$res, "all"))
add("A549_UPREGULATED ALL",      pick(A$res, "up"))
add("A549_UP TOP 100 (FC)",      head(pick(A$res, "up"), 100))
add("A549_DOWNREGULATED ALL",    pick(A$res, "down"))
add("A549_DOWN TOP 100 (FC)",    head(pick(A$res, "down"), 100))
add("K562_DEG",                  pick(K$res, "all"))
saveWorkbook(wb, "TableS1_DEG.xlsx", overwrite = TRUE)


writeLines(capture.output(sessionInfo()), "sessionInfo_rnaseq_deg.txt")
cat("\nDone. Figures, tables and sessionInfo in", getwd(), "\n")
