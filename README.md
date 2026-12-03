# AW1-51 (CEBPA-51) — analysis code

Code accompanying Patiño-Mercau, D'Onghia, Gaggi *et al.*, *Small activating RNA AW1-51
(CEBPA-51) elicits targeted DNA demethylation to promote gene activation*.

This repository contains the scripts that reproduce the Infinium MethylationEPIC array and RNA
sequencing analyses of the paper, and the supplementary tables that come out of them, starting
from the data deposited in GEO.

---

## Data

| Accession | Content |
| --- | --- |
| GSE305107 | Infinium MethylationEPIC arrays: 16 arrays for the AW1-51 experiment (EPIC v1.0) and 4 arrays for the 5-azacytidine experiment (EPIC v2.0). Raw IDATs for all 20 arrays, and two processed β matrices — `AW151_QUANTILE_betas_16arrays.csv` for the v1 arrays and `AZA_NOOB_SWAN_betas_4arrays_EPICv2.csv` for the v2 arrays |
| GSE305099 | RNA sequencing: raw reads and the gene-level count matrices `GSE305099_A549_reads.txt.gz` and `GSE305099_K562_reads.txt.gz` |

Each deposited β matrix is the processed data behind an analysis in the paper, and each is written
by one of the scripts below. The v1 matrix is `preprocessQuantile` output, which is what Figure 2B
and Figure S10 rest on. The v2 matrix is `preprocessNoob` followed by `preprocessSWAN`, on the native EPIC
v2 probe identifiers, before replicate probes are collapsed and before identifiers are matched to
v1: the collapsing and the matching belong to the comparison with AW1-51, not to the processing of
those arrays. The per-contrast β behind Figures 5, S7, S8 and S9 are not deposited as a matrix, because they
are specific to each four-array comparison; `matched_normalisation.R` regenerates them from the
IDATs.

The two deposits describe the same material. The RNA sequencing covers the 72 h timepoint only, two
libraries per arm per cell line, and those libraries come from the same transfections as the 72 h
EPIC arrays: the identifiers match, 262 and 272 against 263 and 273 in A549, 194 and 202 against 195
and 203 in K562. The column headers of the count matrices are the library names, in which
`nc72` marks the non-targeting control and `sa72` the AW1-51 arm.

The small files that are not part of either deposit are in `data/`. `CHEA_CEBPA_targets.txt` is the
CHEA CEBPA target list, read by `rnaseq_jr_final.R` to annotate Figures 7B and 7C. The three
`1_SampleAnnotation_*.txt` sheets map Sentrix chip and position to cell line and treatment for the
three EPIC chips; no script reads them, because the array layout is declared inside
`matched_normalisation.R` and `aw151_quantile_16arrays.R`, but they are the key that tells you which
deposited IDAT is which sample. `EPIC_sample_sheet.tsv` carries the same information for all 20
arrays in one table, together with the fields those three sheets do not have: timepoint,
transfection pair, array version, and the column name under which each array appears in the
deposited β matrices. It is the table to read first to understand the design.

## Working directories

The scripts read from the directory they are run in. Two directories are needed.

**EPIC.** Place the 32 IDAT files of the AW1-51 experiment (chips `203524200097` and
`203752100102`) directly in the directory, and the 8 IDAT files of the 5-azacytidine
experiment (chip `209648840148`, positions R05C01 to R08C01) in a subdirectory named `aza_idats`:

```
epic/
  203524200097_R0*C01_{Grn,Red}.idat     16 files, K562
  203752100102_R0*C01_{Grn,Red}.idat     16 files, A549
  aza_idats/
    209648840148_R0[5-8]C01_{Grn,Red}.idat   8 files
```

GSE305107 delivers all 40 IDAT files in a single directory. The split above is by chip code: the
two AW1-51 chips stay in the working directory, the 5-azacytidine chip goes into `aza_idats`. The
two experiments are on different array versions and are read with different annotation packages,
which is why they are kept apart.

**RNA-seq.** Place the two count matrices and the CHEA list in the directory:


```
rnaseq/
  A549_all
  K562_all
  CHEA_CEBPA_targets.txt
```

GSE305099 delivers the two count tables as `GSE305099_A549_reads.txt.gz` and
`GSE305099_K562_reads.txt.gz`. Decompress them and rename them to `A549_all` and `K562_all`,
which is what the scripts read.

## Run order

From the EPIC directory:

```
Rscript aw151_quantile_16arrays.R     # independent of the other three
Rscript matched_normalisation.R       # writes matched/matched_all_contrasts.csv
Rscript panel_final_v2.R              # reads it
Rscript null_contrasts_matched_space.R  # reads it
Rscript technical_background_figure.R   # reads the table the previous script writes
```

From the RNA-seq directory:

```
Rscript rnaseq_jr_final.R
Rscript hallmark_fig_and_table.R
```

`matched_normalisation.R` writes an intermediate table of roughly 600 MB, which is why it is not
deposited: it is regenerated from the IDATs in one step.

## What each script produces

| Script | Output in the paper |
| --- | --- |
| `aw151_quantile_16arrays.R` | Figure 2B — AW1-51 versus NC in K562 at 48 and 72 h — and Figure S10 — the same contrast in A549 at 48 h |
| `matched_normalisation.R` | the per-CpG table behind Figures 5, S7, S8 and S9 |
| `panel_final_v2.R` | Figures 5A and 5B, and Figures S7 and S9 |
| `null_contrasts_matched_space.R` | the table of null contrasts behind Figure S8 |
| `technical_background_figure.R` | Figure S8A–B |
| `rnaseq_jr_final.R` | Figures 7A, 7B and 7C, and Table S1 |
| `hallmark_fig_and_table.R` | Figure 7D and Table S2 |

The shell scripts are the upstream RNA-seq processing, run on a SLURM cluster, which produced
the deposited count matrices: `A549.sh` and `K562_all.sh` for deduplication, trimming, filtering
and quality control, and `A549_star_FC.sh`, `A549_star_2.sh` and `K562_star.sh` for alignment and
counting.

These five ran on a SLURM cluster and are deposited with their commands unchanged. Two things were
adapted. The paths are now three variables set at the top of each script — `PROJDIR` for the working
directory, `REFDIR` for the GTF and the STAR index, `CONDARC` for the file that defines the conda
shell function — so that the only site-specific values are declared in one place instead of being
spread through every command line. And the two scheduler directives that carried a notification
address were removed. Everything else, including the `module load` lines and the scheduler resource
directives, is as it ran: they still assume a SLURM cluster with those modules available, so they
document how the deposited count matrices were produced rather than offering a pipeline portable to
any machine. The R scripts do run anywhere and start from the deposited matrices.

## Analysis parameters

**EPIC, off-target analysis (Figure 2B and Figure S10).** All 16 arrays imported and normalized together
with `minfi::preprocessQuantile`, a between-array procedure, appropriate here because the
quantity of interest is whether individual probes differ between matched pairs. Probes failing
detection (p ≥ 0.01 in any array), probes overlapping a known SNP and probes on the sex
chromosomes removed, leaving 798,148 CpGs. β converted to M values; `limma` per cell line and
timepoint with the transfection replicate as a blocking factor; Benjamini–Hochberg; false
discovery rate below 0.1.

**EPIC, AW1-51 against 5-azacytidine (Figures 5, S7, S8 and S9).** Each comparison normalized on its own
four arrays with `preprocessNoob` followed by `preprocessSWAN`, within-sample procedures that
leave the absolute methylation level of each array unchanged: between-array procedures would
remove part of the genome-wide shift, which is the quantity measured here. EPIC v2 replicate
probes collapsed to their mean, probe identifiers matched between array versions, analysis
restricted to the 687,494 CpGs present on both. Descriptive analyses restricted to the CpGs
methylated in the corresponding controls, mean β above 0.8.

One asymmetry between the two scripts of this arm is deliberate and is recorded here so that a
reader who runs both is not puzzled by it. `matched_normalisation.R` applies the detection filter
to the AW1-51 arrays and not to the 5-azacytidine arrays; `null_contrasts_matched_space.R` applies
it to both. Neither choice affects a published quantity: the 5-azacytidine arm is described by the
direction and the size of the per-probe change and is already restricted to the CpGs methylated in
its own controls, not by a count of individually significant probes. The one consequence is that
the two scripts report 297,869 and 297,609 methylated CpGs for that arm, a difference of 260 CpGs,
0.09%, which leaves every percentage and every mean Δβ unchanged: both give 77.0% of methylated
CpGs losing methylation. Figure 5 and the text quote the value from `panel_final_v2.R`, the script
that draws the figure in which it appears; Figure S8 draws its own from
`null_contrasts_matched_space.R`.

**RNA sequencing (Figures 7A–D, Tables S1 and S2).** Genes with zero counts across all samples
removed, leaving 37,920 in A549 and 40,766 in K562; of these, 21,746 and 16,265 retain a non-NA
adjusted p value after the independent filtering applied by DESeq2, and those are the universe for
every analysis below. `DESeq2` Wald test. A gene is called
differentially expressed at an adjusted p value below 0.05 **and** an absolute log2 fold change
above 1; this single definition is used for every figure and table. Gene set enrichment with
`fgsea` on the ranked list of the genes tested by DESeq2, that is those retaining a non-NA
adjusted p value, ranked by the Wald statistic, against the MSigDB Hallmark collection, set
sizes 10 to 500, 10,000 permutations, Benjamini–Hochberg across the 50 sets.

**Upstream alignment.** The two cell lines were aligned in separate runs with different STAR
settings. A549: `--outFilterScoreMinOverLread 0.25 --outFilterMatchNminOverLread 0.25
--outFilterMultimapNmax 5`. K562: `--outFilterScoreMinOverLread 0.1 --outFilterMatchNminOverLread
0.1 --outFilterMultimapNmax 2`. Counting with `featureCounts v2.0.0`, flags `-g gene_id
--extraAttributes gene_name,transcript_id -M -O -J -p`, against Ensembl GRCh38.112. Each cell
line is analyzed against its own non-targeting control, so the alignment settings are constant
within every comparison reported.

**Random steps.** Three steps draw random numbers and all three use seed 42: `preprocessSWAN`,
seeded immediately before each call in `matched_normalisation.R` and `null_contrasts_matched_space.R`; the
draw of 1,200 CpGs displayed in Figure S7; and the fgsea permutations. Seeding SWAN is what makes
the methylation analysis reproducible: the procedure is stochastic, and left unseeded it returns
slightly different β values on each run, which moves the descriptive percentages in the third digit
and changes how many CpGs fall on either side of the 0.1 false discovery rate threshold.

## Software

R 4.4.2.

Methylation: `minfi` 1.50.0 and `limma` 3.60.6, with the manifest and annotation packages
`IlluminaHumanMethylationEPICmanifest`, `IlluminaHumanMethylationEPICanno.ilm10b4.hg19`,
`IlluminaHumanMethylationEPICv2manifest` and `IlluminaHumanMethylationEPICv2anno.20a1.hg38`.
`matched_normalisation.R` additionally retrieves record `AH116484` through `AnnotationHub` at run
time: that record carries the correspondence between EPIC v2 and EPIC v1 probe identifiers on which
the cross-version matching depends. It is fetched by accession rather than by version, so the
matching is stable, but the script needs network access on its first run.

Expression: `DESeq2` 1.44.0, `fgsea` 1.30.0, `msigdbr` 26.1.1.

Figures and tables: `ggplot2`, `patchwork`, `hexbin`, `scales`, `pheatmap`, `dplyr`, `openxlsx`,
and `ragg` if it is installed.

Upstream: STAR 2.5.4a, Trimmomatic 0.36, BBTools `clumpify.sh`, `fastq-filter`, subread 2.0.0,
samtools 1.15.1.

`sessionInfo/` holds the full `sessionInfo()` output of one run of each script, under the name that
script writes: `sessionInfo_epic_quantile.txt`, `sessionInfo_epic_matched.txt`,
`sessionInfo_epic_panels.txt`, `sessionInfo_epic_nulls.txt`, `sessionInfo_epic_figS8.txt`,
`sessionInfo_rnaseq_deg.txt` and `sessionInfo_gsea.txt`. Each script rewrites its own file as its last step, so a later run records
the environment it ran in.
