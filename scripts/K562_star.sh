#!/bin/bash

#SBATCH --job-name=JR_K562_STAR_FC
#SBATCH -c 8
#SBATCH --mem=50G
#SBATCH --time=4:00:00
#SBATCH --partition=short
#SBATCH --output=JR_K562_STAR_FC%j.log

## Paths. Set these three before running: they are the only site-specific values.
PROJDIR=/path/to/JR_samples          # working directory, one subdirectory per cell line
REFDIR=/path/to/reference            # Homo_sapiens.GRCh38.112.gtf and the STAR index
CONDARC=$HOME/.bashrc                # file that defines the conda shell function

cd $PROJDIR/K562/
#align to STAR
#load modules
module load star/2.5.4a

#194
STAR --runThreadN 8 --genomeDir $REFDIR/STAR_index_gff --readFilesIn $PROJDIR/K562/results/filter/K562-194_nc72_1.fq.gz $PROJDIR/K562/results/filter/K562-194_nc72_2.fq.gz --readFilesCommand zcat --outFilterScoreMinOverLread 0.1 --outFilterMatchNminOverLread 0.1 --outFilterMultimapNmax 2 --outFileNamePrefix $PROJDIR/K562/results/STAR/K562_194_nc72 --outSAMtype BAM SortedByCoordinate

#195
STAR --runThreadN 8 --genomeDir $REFDIR/STAR_index_gff --readFilesIn $PROJDIR/K562/results/filter/K562-195_sa72_1.fq.gz $PROJDIR/K562/results/filter/K562-195_sa72_2.fq.gz --readFilesCommand zcat --outFilterScoreMinOverLread 0.1 --outFilterMatchNminOverLread 0.1 --outFilterMultimapNmax 2 --outFileNamePrefix $PROJDIR/K562/results/STAR/K562_195_sa72 --outSAMtype BAM SortedByCoordinate

#202
STAR --runThreadN 8 --genomeDir $REFDIR/STAR_index_gff --readFilesIn $PROJDIR/K562/results/filter/K562-202_nc72_1.fq.gz $PROJDIR/K562/results/filter/K562-202_nc72_2.fq.gz --readFilesCommand zcat --outFilterScoreMinOverLread 0.1 --outFilterMatchNminOverLread 0.1 --outFilterMultimapNmax 2 --outFileNamePrefix $PROJDIR/K562/results/STAR/K562_202_nc72 --outSAMtype BAM SortedByCoordinate

#203
STAR --runThreadN 8 --genomeDir $REFDIR/STAR_index_gff --readFilesIn $PROJDIR/K562/results/filter/K562-203_sa72_1.fq.gz $PROJDIR/K562/results/filter/K562-203_sa72_2.fq.gz --readFilesCommand zcat --outFilterScoreMinOverLread 0.1 --outFilterMatchNminOverLread 0.1 --outFilterMultimapNmax 2 --outFileNamePrefix $PROJDIR/K562/results/STAR/K562_203_sa72 --outSAMtype BAM SortedByCoordinate

#load next modules
module load gcc/6.2.0 gcc/9.2.0 samtools/1.15.1

samtools sort -l 9 -O bam -@ 8 -o $PROJDIR/K562/results/STAR/K562_194_nc72Aligned.sorted.out.bam $PROJDIR/K562/results/STAR/K562_194_nc72Aligned.sortedByCoord.out.bam
samtools index  -@ 8 -b $PROJDIR/K562/results/STAR/K562_194_nc72Aligned.sorted.out.bam

samtools sort -l 9 -O bam -@ 8 -o $PROJDIR/K562/results/STAR/K562_195_sa72Aligned.sorted.out.bam $PROJDIR/K562/results/STAR/K562_195_sa72Aligned.sortedByCoord.out.bam
samtools index  -@ 8 -b $PROJDIR/K562/results/STAR/K562_195_sa72Aligned.sorted.out.bam

samtools sort -l 9 -O bam -@ 8 -o $PROJDIR/K562/results/STAR/K562_202_nc72Aligned.sorted.out.bam $PROJDIR/K562/results/STAR/K562_202_nc72Aligned.sortedByCoord.out.bam
samtools index  -@ 8 -b $PROJDIR/K562/results/STAR/K562_202_nc72Aligned.sorted.out.bam

samtools sort -l 9 -O bam -@ 8 -o $PROJDIR/K562/results/STAR/K562_203_sa72Aligned.sorted.out.bam $PROJDIR/K562/results/STAR/K562_203_sa72Aligned.sortedByCoord.out.bam
samtools index  -@ 8 -b $PROJDIR/K562/results/STAR/K562_203_sa72Aligned.sorted.out.bam

#load next module 
module load gcc/6.2.0 subread/2.0.0

featureCounts -g gene_id --extraAttributes gene_name,transcript_id -M -O -J -T 1 -p -a $REFDIR/Homo_sapiens.GRCh38.112.gtf -o $PROJDIR/K562/results/featureCounts/K562_JR_ $PROJDIR/K562/results/STAR/K562_194_nc72Aligned.sorted.out.bam $PROJDIR/K562/results/STAR/K562_195_sa72Aligned.sorted.out.bam $PROJDIR/K562/results/STAR/K562_202_nc72Aligned.sorted.out.bam $PROJDIR/K562/results/STAR/K562_203_sa72Aligned.sorted.out.bam

#get bed files 

cd $PROJDIR/K562/results/STAR
module load gcc/9.2.0 bedtools/2.30.0

bedtools bamtobed -i K562_194_nc72Aligned.sorted.out.bam > K562_194_nc72.bed
bedtools bamtobed -i K562_195_sa72Aligned.sorted.out.bam > K562_195_sa72.bed
bedtools bamtobed -i K562_202_nc72Aligned.sorted.out.bam > K562_202_nc72.bed
bedtools bamtobed -i K562_203_sa72Aligned.sorted.out.bam > K562_203_sa72.bed

#load multiqc
cd $PROJDIR/K562/results/multiqc
module load gcc/9.2.0 multiqc/1.21

multiqc -n multiqc_report_rnaseq $PROJDIR/K562/results/STAR/*Log.final.out $PROJDIR/K562/results/featureCounts/*.summary

