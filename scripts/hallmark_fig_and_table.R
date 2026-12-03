## ---------------------------------------------------------------------------
## GSEA on the Hallmark programs, A549 - figure and Table S2 from the same run,
## starting from the final count matrix (A549_all).
##
## The ranked list uses only the genes tested by DESeq2 (non-NA padj): these are the
## ones that pass the expression filter, and the set on which the Wald statistic is
## defined. Restricting it removes most of the ties.
##
## Run from the directory containing A549_all.
## ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(DESeq2); library(fgsea); library(msigdbr); library(openxlsx); library(ggplot2)
})
CH <- "#2166AC"; CR <- "#B2182B"
msig <- function(c) { o <- try(msigdbr(species = "Homo sapiens", collection = c), silent = TRUE)
  if (inherits(o, "try-error")) msigdbr(species = "Homo sapiens", category = c) else o }

## ---- differential expression ------------------------------------------------
x <- read.delim("A549_all", comment.char = "#", check.names = FALSE)
## Accepts both the headers featureCounts writes, which are full paths to the BAM files,
## and the library names used in GEO, which are those paths reduced to the sample name.
## The substitution two lines below is a no-op on the latter.
b <- grep("\\.bam$|_(nc|sa)72$", colnames(x), value = TRUE)
stopifnot(length(b) == 4)
m <- as.matrix(x[, b, drop = FALSE]); rownames(m) <- x$Geneid
colnames(m) <- sub(".*/(A549-[0-9]+_[a-z]+72).*", "\\1", b)
storage.mode(m) <- "integer"
sym <- setNames(ifelse(is.na(x$gene_name) | x$gene_name == "", x$Geneid, x$gene_name), x$Geneid)

g0 <- factor(ifelse(grepl("_nc", colnames(m)), "NC", "AW"), levels = c("NC","AW"))
d <- DESeqDataSetFromMatrix(m, data.frame(g0), ~ g0)
d <- d[rowSums(counts(d)) > 0, ]
r <- as.data.frame(results(DESeq(d, quiet = TRUE)))
r <- r[!is.na(r$padj) & !is.na(r$stat), ]
st <- r$stat; names(st) <- toupper(sym[rownames(r)])
ranks <- sort(tapply(st, names(st), mean), decreasing = TRUE)
cat(sprintf("genes in the ranked list (tested by DESeq2): %d\n", length(ranks)))
cat(sprintf("ties in the statistic: %.2f%%\n",
            100 * (1 - length(unique(round(ranks, 6))) / length(ranks))))

## ---- GSEA -------------------------------------------------------------------
H <- msig("H"); sets <- split(toupper(H$gene_symbol), H$gs_name)
stopifnot(all(c("CDK1","AURKA") %in% sets[["HALLMARK_G2M_CHECKPOINT"]]))
set.seed(42)
G <- as.data.frame(fgsea(sets, ranks, minSize = 10, maxSize = 500, nPermSimple = 10000))
cat(sprintf("gene sets tested: %d | FDR<0.05: %d (%d repressed, %d activated)\n",
            nrow(G), sum(G$padj < 0.05),
            sum(G$padj < 0.05 & G$NES < 0), sum(G$padj < 0.05 & G$NES > 0)))
cat("\nthe six strongest by |NES|:\n")
print(head(G[order(-abs(G$NES)), c("pathway","size","NES","padj")], 6), row.names = FALSE)

## ---- Table S2 ---------------------------------------------------------------
tab <- data.frame(gene_set = sub("^HALLMARK_", "", G$pathway), size = G$size,
                  ES = round(G$ES, 4), NES = round(G$NES, 4),
                  pval = signif(G$pval, 3), FDR = signif(G$padj, 3),
                  leading_edge = sapply(G$leadingEdge, paste, collapse = ";"),
                  stringsAsFactors = FALSE)
wb <- createWorkbook()
for (nm in c("Downregulated gene sets", "Upregulated gene sets")) {
  down <- grepl("^Down", nm)
  d2 <- tab[if (down) tab$NES < 0 else tab$NES > 0, ]
  d2 <- d2[order(if (down) d2$NES else -d2$NES), ]
  addWorksheet(wb, nm); writeData(wb, nm, d2); freezePane(wb, nm, firstRow = TRUE)
  setColWidths(wb, nm, cols = 1:7, widths = c(34, 8, 9, 9, 11, 11, 70))
  conditionalFormatting(wb, nm, cols = 6, rows = 2:(nrow(d2) + 1), rule = "<0.05",
                        style = createStyle(bgFill = if (down) "#C6EFCE" else "#BDD7EE"))
}
addWorksheet(wb, "Legend")
writeData(wb, "Legend", data.frame(
  Field = c("gene_set","size","ES","NES","pval","FDR","leading_edge"),
  Meaning = c("MSigDB Hallmark gene set (HALLMARK_ prefix removed)",
              "Genes of the set present in the ranked list",
              "Enrichment score",
              "Normalised enrichment score; negative, repressed after AW1-51",
              "Nominal permutation p-value",
              "Benjamini-Hochberg FDR across the 50 Hallmark sets; highlighted when < 0.05",
              "Genes driving the enrichment")))
setColWidths(wb, "Legend", cols = 1:2, widths = c(16, 70))
saveWorkbook(wb, "TableS2_GSEA.xlsx", overwrite = TRUE)

## ---- figure -----------------------------------------------------------------
gg <- G[G$padj < 0.05, ]
gg$lab <- gsub("_", " ", sub("^HALLMARK_", "", gg$pathway))
gg$dir <- factor(ifelse(gg$NES < 0, "Repressed", "Activated"), levels = c("Repressed","Activated"))
gg <- gg[order(gg$NES), ]; gg$lab <- factor(gg$lab, levels = gg$lab)
gg$txt <- ifelse(gg$padj < 1e-3, sprintf("%.0e", gg$padj), sprintf("%.3f", gg$padj))

p <- ggplot(gg, aes(NES, lab)) +
  geom_vline(xintercept = 0, colour = "grey65", linewidth = .4) +
  geom_segment(aes(x = 0, xend = NES, yend = lab, colour = dir), alpha = .30, linewidth = .55) +
  geom_point(aes(size = size, fill = dir), shape = 21, colour = "grey25", stroke = .35, alpha = .85) +
  geom_text(aes(x = ifelse(NES < 0, NES - 0.16, NES + 0.16), label = txt,
                hjust = ifelse(NES < 0, 1, 0)), size = 3.2, colour = "grey35") +
  scale_fill_manual(values = c(Repressed = CH, Activated = CR), name = NULL) +
  scale_colour_manual(values = c(Repressed = CH, Activated = CR), guide = "none") +
  scale_size_continuous(range = c(2.5, 9), name = "genes in set") +
  scale_x_continuous(limits = c(min(gg$NES) - 0.6, max(gg$NES) + 0.6)) +
  labs(x = "Normalised enrichment score (NES)", y = NULL,
       title = "AW1-51 reprograms the A549 transcriptome",
       subtitle = "MSigDB Hallmark gene sets at FDR < 0.05; point size, genes in the set") +
  guides(fill = guide_legend(override.aes = list(size = 5), order = 1)) +
  theme_minimal(base_size = 14, base_family = "Helvetica") +
  theme(panel.grid.major.y = element_line(colour = "grey94", linewidth = .35),
        panel.grid.major.x = element_line(colour = "grey96", linewidth = .3),
        panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 16),
        plot.subtitle = element_text(colour = "grey40", size = 11, margin = margin(b = 10)),
        axis.text.y = element_text(colour = "grey15", size = 12),
        axis.text.x = element_text(size = 12), axis.title.x = element_text(size = 14))
h <- max(6, nrow(gg) * 0.26 + 2)
ggsave("FigR_hallmark_A549.png", p, width = 10, height = h, dpi = 300)
ggsave("FigR_hallmark_A549.pdf", p, width = 10, height = h)

cat(sprintf("\nwritten: FigR_hallmark_A549 (%d gene sets) and TableS2_GSEA.xlsx\n", nrow(gg)))
writeLines(capture.output(sessionInfo()), "sessionInfo_gsea.txt")
