#!/bin/bash

#SBATCH --job-name=JR_A549_processing
#SBATCH -c 8
#SBATCH --mem=100G
#SBATCH --time=12:00:00
#SBATCH --partition=short
#SBATCH --output=JR_A549_all_%j.log


## Paths. Set these three before running: they are the only site-specific values.
PROJDIR=/path/to/JR_samples          # working directory, one subdirectory per cell line
REFDIR=/path/to/reference            # Homo_sapiens.GRCh38.112.gtf and the STAR index
CONDARC=$HOME/.bashrc                # file that defines the conda shell function

cd $PROJDIR/A549


#load modules
module load gcc/9.2.0
module load conda2
module load fastqc/0.12.1
module load multiqc/1.21
module load trimmomatic/0.36

#prime for env. activation
source $CONDARC

#activate env. for dedulplication

#deduplication
conda activate clumpify 
clumpify.sh in1=$PROJDIR/A549/A549-273_Mix72_1.fq.gz in2=$PROJDIR/A549/A549-273_Mix72_2.fq.gz out1=$PROJDIR/A549/results/clumpify/A549-273_sa72_dedup_1.fq.gz out2=$PROJDIR/A549/results/clumpify/A549-273_sa72_dedup_2.fq.gz dedupe spany addcount

clumpify.sh in1=$PROJDIR/A549/A549-263_Mix72_1.fq.gz in2=$PROJDIR/A549/A549-263_Mix72_2.fq.gz out1=$PROJDIR/A549/results/clumpify/A549-263_sa72_dedup_1.fq.gz out2=$PROJDIR/A549/results/clumpify/A549-263_sa72_dedup_2.fq.gz dedupe spany addcount

clumpify.sh in1=$PROJDIR/A549/A549-262_NC72_1.fq.gz in2=$PROJDIR/A549/A549-262_NC72_2.fq.gz out1=$PROJDIR/A549/results/clumpify/A549-262_nc72_dedup_1.fq.gz out2=$PROJDIR/A549/results/clumpify/A549-262_nc72_dedup_2.fq.gz dedupe spany addcount

clumpify.sh in1=$PROJDIR/A549/A549-272_NC72_1.fq.gz in2=$PROJDIR/A549/A549-272_NC72_2.fq.gz out1=$PROJDIR/A549/results/clumpify/A549-272_nc72_dedup_1.fq.gz out2=$PROJDIR/A549/results/clumpify/A549-272_nc72_dedup_2.fq.gz dedupe spany addcount
conda deactivate


#trimming
java -jar $TRIMMOMATIC/trimmomatic-0.36.jar PE -threads 8 -phred33 $PROJDIR/A549/results/clumpify/A549-273_sa72_dedup_1.fq.gz $PROJDIR/A549/results/clumpify/A549-273_sa72_dedup_2.fq.gz $PROJDIR/A549/results/trimmomatic/A549-273_sa72_1_P.fq.gz $PROJDIR/A549/results/trimmomatic/A549-273_sa72_1_U.fq.gz $PROJDIR/A549/results/trimmomatic/A549-273_sa72_2_P.fq.gz $PROJDIR/A549/results/trimmomatic/A549-273_sa72_2_U.fq.gz LEADING:20 TRAILING:20 SLIDINGWINDOW:4:15  MINLEN:36

java -jar $TRIMMOMATIC/trimmomatic-0.36.jar PE -threads 8 -phred33 $PROJDIR/A549/results/clumpify/A549-263_sa72_dedup_1.fq.gz $PROJDIR/A549/results/clumpify/A549-263_sa72_dedup_2.fq.gz $PROJDIR/A549/results/trimmomatic/A549-263_sa72_1_P.fq.gz $PROJDIR/A549/results/trimmomatic/A549-263_sa72_1_U.fq.gz $PROJDIR/A549/results/trimmomatic/A549-263_sa72_2_P.fq.gz $PROJDIR/A549/results/trimmomatic/A549-263_sa72_2_U.fq.gz LEADING:20 TRAILING:20 SLIDINGWINDOW:4:15  MINLEN:36


java -jar $TRIMMOMATIC/trimmomatic-0.36.jar PE -threads 8 -phred33 $PROJDIR/A549/results/clumpify/A549-262_nc72_dedup_1.fq.gz $PROJDIR/A549/results/clumpify/A549-262_nc72_dedup_2.fq.gz $PROJDIR/A549/results/trimmomatic/A549-262_nc72_1_P.fq.gz $PROJDIR/A549/results/trimmomatic/A549-262_nc72_1_U.fq.gz $PROJDIR/A549/results/trimmomatic/A549-262_nc72_2_P.fq.gz $PROJDIR/A549/results/trimmomatic/A549-262_nc72_2_U.fq.gz LEADING:20 TRAILING:20 SLIDINGWINDOW:4:15  MINLEN:36

java -jar $TRIMMOMATIC/trimmomatic-0.36.jar PE -threads 8 -phred33 $PROJDIR/A549/results/clumpify/A549-272_nc72_dedup_1.fq.gz $PROJDIR/A549/results/clumpify/A549-272_nc72_dedup_2.fq.gz $PROJDIR/A549/results/trimmomatic/A549-272_nc72_1_P.fq.gz $PROJDIR/A549/results/trimmomatic/A549-272_nc72_1_U.fq.gz $PROJDIR/A549/results/trimmomatic/A549-272_nc72_2_P.fq.gz $PROJDIR/A549/results/trimmomatic/A549-272_nc72_2_U.fq.gz LEADING:20 TRAILING:20 SLIDINGWINDOW:4:15  MINLEN:36



#filter
conda activate filter
fastq-filter -e 0.01 -o $PROJDIR/A549/results/filter/A549-273_sa72_filter_1.fq.gz -o $PROJDIR/A549/results/filter/A549-273_sa72_filter_2.fq.gz $PROJDIR/A549/results/trimmomatic/A549-273_sa72_1_P.fq.gz $PROJDIR/A549/results/trimmomatic/A549-273_sa72_2_P.fq.gz 

fastq-filter -e 0.01 -o $PROJDIR/A549/results/filter/A549-263_sa72_filter_1.fq.gz -o $PROJDIR/A549/results/filter/A549-263_sa72_fitler_2.fq.gz $PROJDIR/A549/results/trimmomatic/A549-263_sa72_1_P.fq.gz $PROJDIR/A549/results/trimmomatic/A549-263_sa72_2_P.fq.gz 

fastq-filter -e 0.01 -o $PROJDIR/A549/results/filter/A549-262_nc72_fitler_1.fq.gz -o $PROJDIR/A549/results/filter/A549-262_nc72_fitler_2.fq.gz $PROJDIR/A549/results/trimmomatic/A549-262_nc72_1_P.fq.gz $PROJDIR/A549/results/trimmomatic/A549-262_nc72_2_P.fq.gz


fastq-filter -e 0.01 -o $PROJDIR/A549/results/filter/A549-272_nc72_fitler_1.fq.gz -o $PROJDIR/A549/results/filter/A549-272_nc72_fitler_2.fq.gz $PROJDIR/A549/results/trimmomatic/A549-272_nc72_1_P.fq.gz $PROJDIR/A549/results/trimmomatic/A549-272_nc72_2_P.fq.gz 
conda deactivate

#fastqc

fastqc -o $PROJDIR/A549/results/fastqc/clump -t 8 $PROJDIR/A549/results/clumpify/*fq.gz
fastqc -o $PROJDIR/A549/results/fastqc/trim -t 8 $PROJDIR/A549/results/trimmomatic/*_P.fq.gz
fastqc -o $PROJDIR/A549/results/fastqc/filter -t 8 $PROJDIR/A549/results/filter/*fq.gz


#multiqc

cd $PROJDIR/A549/results/multiqc

multiqc -n multiqc_report_rnaseq $PROJDIR/A549/results/fastqc/clump/*fastqc.zip $PROJDIR/A549/results/fastqc/trim/*fastqc.zip $PROJDIR/A549/results/fastqc/filter/*fastqc.zip


