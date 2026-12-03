#!/bin/bash

#SBATCH --job-name=JR_A549_STAR_FC
#SBATCH -c 8
#SBATCH --mem=100G
#SBATCH --time=6:00:00
#SBATCH --partition=short
#SBATCH --output=JR_A549_STAR_%j.log

## Paths. Set these three before running: they are the only site-specific values.
PROJDIR=/path/to/JR_samples          # working directory, one subdirectory per cell line
REFDIR=/path/to/reference            # Homo_sapiens.GRCh38.112.gtf and the STAR index
CONDARC=$HOME/.bashrc                # file that defines the conda shell function

cd $PROJDIR/A549

#align to STAR
#load modules
module load star/2.5.4a

#262

STAR --runThreadN 8 --genomeDir $REFDIR/STAR_index_gff --readFilesIn $PROJDIR/A549/results/filter/A549-262_nc72_fitler_1.fq.gz $PROJDIR/A549/results/filter/A549-262_nc72_fitler_2.fq.gz --readFilesCommand zcat --outFilterScoreMinOverLread 0.25 --outFilterMatchNminOverLread 0.25 --outFilterMultimapNmax 5 --outFileNamePrefix $PROJDIR/A549/results/STAR/A549-262_nc72 --outSAMtype BAM SortedByCoordinate

#272

STAR --runThreadN 8 --genomeDir $REFDIR/STAR_index_gff --readFilesIn $PROJDIR/A549/results/filter/A549-272_nc72_fitler_1.fq.gz $PROJDIR/A549/results/filter/A549-272_nc72_fitler_2.fq.gz --readFilesCommand zcat --outFilterScoreMinOverLread 0.25 --outFilterMatchNminOverLread 0.25 --outFilterMultimapNmax 5 --outFileNamePrefix $PROJDIR/A549/results/STAR/A549-272_nc72 --outSAMtype BAM SortedByCoordinate

#263

STAR --runThreadN 8 --genomeDir $REFDIR/STAR_index_gff --readFilesIn $PROJDIR/A549/results/filter/A549-263_sa72_filter_1.fq.gz $PROJDIR/A549/results/filter/A549-263_sa72_filter_2.fq.gz --readFilesCommand zcat --outFilterScoreMinOverLread 0.25 --outFilterMatchNminOverLread 0.25 --outFilterMultimapNmax 5 --outFileNamePrefix $PROJDIR/A549/results/STAR/A549-263_sa72 --outSAMtype BAM SortedByCoordinate

#273

STAR --runThreadN 8 --genomeDir $REFDIR/STAR_index_gff --readFilesIn $PROJDIR/A549/results/filter/A549-273_sa72_filter_1.fq.gz $PROJDIR/A549/results/filter/A549-273_sa72_filter_2.fq.gz --readFilesCommand zcat --outFilterScoreMinOverLread 0.25 --outFilterMatchNminOverLread 0.25 --outFilterMultimapNmax 5 --outFileNamePrefix $PROJDIR/A549/results/STAR/A549-273_sa72 --outSAMtype BAM SortedByCoordinate

#load next module 
module load gcc/6.2.0 subread/2.0.0

#all
featureCounts -g gene_id --extraAttributes gene_name,transcript_id -M -O -J -T 8 -p -a $REFDIR/Homo_sapiens.GRCh38.112.gtf -o $PROJDIR/A549/results/STAR/A549_all $PROJDIR/A549/results/STAR/A549-262_nc72Aligned.sortedByCoord.out.bam $PROJDIR/A549/results/STAR/A549-272_nc72Aligned.sortedByCoord.out.bam $PROJDIR/A549/results/STAR/A549-263_sa72Aligned.sortedByCoord.out.bam $PROJDIR/A549/results/STAR/A549-273_sa72Aligned.sortedByCoord.out.bam

#load next modules
module load gcc/6.2.0 gcc/9.2.0 samtools/1.15.1

samtools sort -l 9 -O bam -@ 8 -o $PROJDIR/A549/results/STAR/A549-262_nc72Aligned.sorted.out.bam $PROJDIR/A549/results/STAR/A549_262_nc72Aligned.sortedByCoord.out.bam
samtools index  -@ 8 -b $PROJDIR/A549/results/STAR/A549_262_nc72Aligned.sorted.out.bam

samtools sort -l 9 -O bam -@ 8 -o $PROJDIR/A549/results/STAR/A549-263_sa72Aligned.sorted.out.bam $PROJDIR/A549/results/STAR/A549-263_sa72Aligned.sortedByCoord.out.bam
samtools index  -@ 8 -b $PROJDIR/A549/results/STAR/A549_263_mix72Aligned.sorted.out.bam

samtools sort -l 9 -O bam -@ 8 -o $PROJDIR/A549/results/STAR/A549-272_nc72Aligned.sorted.out.bam $PROJDIR/A549/results/STAR/A549_272_nc72Aligned.sortedByCoord.out.bam
samtools index  -@ 8 -b $PROJDIR/A549/results/STAR/A549_272_nc72Aligned.sorted.out.bam

samtools sort -l 9 -O bam -@ 8 -o $PROJDIR/A549/results/STAR/A549_273_sa72Aligned.sorted.out.bam $PROJDIR/A549/results/STAR/A549_273_sa72Aligned.sortedByCoord.out.bam
samtools index  -@ 8 -b $PROJDIR/A549/results/STAR/A549_273_sa72Aligned.sorted.out.bam

cd $PROJDIR/A549/results/multiqc

#load multiqc
module load gcc/9.2.0 multiqc/1.21

multiqc -n JR_A549_star_feature_count $PROJDIR/A549/results/STAR/*Log.final.out $PROJDIR/A549/results/STAR/*counts_ensembl_FC.summary

