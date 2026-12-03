#!/bin/bash

#SBATCH --job-name=JR_K562_processing
#SBATCH -c 8
#SBATCH --mem=200G
#SBATCH --time=6:00:00
#SBATCH --partition=short
#SBATCH --output=JR_K562_all_%j.log


## Paths. Set these three before running: they are the only site-specific values.
PROJDIR=/path/to/JR_samples          # working directory, one subdirectory per cell line
REFDIR=/path/to/reference            # Homo_sapiens.GRCh38.112.gtf and the STAR index
CONDARC=$HOME/.bashrc                # file that defines the conda shell function

cd $PROJDIR/K562


#load modules
module load gcc/9.2.0
module load miniconda3
module load fastqc/0.12.1
module load multiqc/1.21
module load trimmomatic/0.36

#prime for env. activation
source $CONDARC

#activate env. for dedulplication

#deduplication
conda activate clumpify 

clumpify.sh in1=$PROJDIR/K562/K562-NC72_194_1.fq.gz in2=$PROJDIR/K562/K562-NC72_194_2.fq.gz out1=$PROJDIR/K562/results/clumpify/K562-194_nc72_1.fq.gz out2=$PROJDIR/K562/results/clumpify/K562-194_nc72_2.fq.gz dedupe spany addcount

clumpify.sh in1=$PROJDIR/K562/K562-MIX72_195_1.fq.gz in2=$PROJDIR/K562/K562-MIX72_195_2.fq.gz out1=$PROJDIR/K562/results/clumpify/K562-195_sa72_1.fq.gz out2=$PROJDIR/K562/results/clumpify/K562-195_sa72_2.fq.gz dedupe spany addcount

clumpify.sh in1=$PROJDIR/K562/K562-NC72_202_1.fq.gz in2=$PROJDIR/K562/K562-NC72_202_2.fq.gz out1=$PROJDIR/K562/results/clumpify/K562-202_nc72_1.fq.gz out2=$PROJDIR/K562/results/clumpify/K562-202_nc72_2.fq.gz dedupe spany addcount

clumpify.sh in1=$PROJDIR/K562/K562-MIX72_203_1.fq.gz in2=$PROJDIR/K562/K562-MIX72_203_2.fq.gz out1=$PROJDIR/K562/results/clumpify/K562-203_sa72_1.fq.gz out2=$PROJDIR/K562/results/clumpify/K562-203_sa72_2.fq.gz dedupe spany addcount

conda deactivate

#trimming

java -jar $TRIMMOMATIC/trimmomatic-0.36.jar PE -threads 8 -phred33 $PROJDIR/K562/results/clumpify/K562-194_nc72_1.fq.gz $PROJDIR/K562/results/clumpify/K562-194_nc72_2.fq.gz $PROJDIR/K562/results/trimmomatic/K562-194_nc72_1_P.fq.gz $PROJDIR/K562/results/trimmomatic/K562-194_nc72_1_U.fq.gz $PROJDIR/K562/results/trimmomatic/K562-194_nc72_2_P.fq.gz $PROJDIR/K562/results/trimmomatic/K562-194_nc72_2_U.fq.gz LEADING:20 TRAILING:20 SLIDINGWINDOW:4:15  MINLEN:36

java -jar $TRIMMOMATIC/trimmomatic-0.36.jar PE -threads 8 -phred33 $PROJDIR/K562/results/clumpify/K562-195_sa72_1.fq.gz $PROJDIR/K562/results/clumpify/K562-195_sa72_2.fq.gz $PROJDIR/K562/results/trimmomatic/K562-195_sa72_1_P.fq.gz $PROJDIR/K562/results/trimmomatic/K562-195_sa72_1_U.fq.gz $PROJDIR/K562/results/trimmomatic/K562-195_sa72_2_P.fq.gz $PROJDIR/K562/results/trimmomatic/K562-195_sa72_2_U.fq.gz LEADING:20 TRAILING:20 SLIDINGWINDOW:4:15  MINLEN:36

java -jar $TRIMMOMATIC/trimmomatic-0.36.jar PE -threads 8 -phred33 $PROJDIR/K562/results/clumpify/K562-202_nc72_1.fq.gz $PROJDIR/K562/results/clumpify/K562-202_nc72_2.fq.gz $PROJDIR/K562/results/trimmomatic/K562-202_nc72_1_P.fq.gz $PROJDIR/K562/results/trimmomatic/K562-202_nc72_1_U.fq.gz $PROJDIR/K562/results/trimmomatic/K562-202_nc72_2_P.fq.gz $PROJDIR/K562/results/trimmomatic/K562-202_nc72_2_U.fq.gz LEADING:20 TRAILING:20 SLIDINGWINDOW:4:15  MINLEN:36

java -jar $TRIMMOMATIC/trimmomatic-0.36.jar PE -threads 8 -phred33 $PROJDIR/K562/results/clumpify/K562-203_sa72_1.fq.gz $PROJDIR/K562/results/clumpify/K562-203_sa72_2.fq.gz $PROJDIR/K562/results/trimmomatic/K562-203_sa72_1_P.fq.gz $PROJDIR/K562/results/trimmomatic/K562-203_sa72_1_U.fq.gz $PROJDIR/K562/results/trimmomatic/K562-203_sa72_2_P.fq.gz $PROJDIR/K562/results/trimmomatic/K562-203_sa72_2_U.fq.gz LEADING:20 TRAILING:20 SLIDINGWINDOW:4:15  MINLEN:36

#filter
conda activate filter

fastq-filter -e 0.01 -o $PROJDIR/K562/results/filter/K562-194_nc72_1.fq.gz -o $PROJDIR/K562/results/filter/K562-194_nc72_2.fq.gz $PROJDIR/K562/results/trimmomatic/K562-194_nc72_1_P.fq.gz $PROJDIR/K562/results/trimmomatic/K562-194_nc72_2_P.fq.gz 

fastq-filter -e 0.01 -o $PROJDIR/K562/results/filter/K562-195_sa72_1.fq.gz -o $PROJDIR/K562/results/filter/K562-195_sa72_2.fq.gz $PROJDIR/K562/results/trimmomatic/K562-195_sa72_1_P.fq.gz $PROJDIR/K562/results/trimmomatic/K562-195_sa72_2_P.fq.gz 

fastq-filter -e 0.01 -o $PROJDIR/K562/results/filter/K562-202_nc72_1.fq.gz -o $PROJDIR/K562/results/filter/K562-202_nc72_2.fq.gz $PROJDIR/K562/results/trimmomatic/K562-202_nc72_1_P.fq.gz $PROJDIR/K562/results/trimmomatic/K562-202_nc72_2_P.fq.gz 

fastq-filter -e 0.01 -o $PROJDIR/K562/results/filter/K562-203_sa72_1.fq.gz -o $PROJDIR/K562/results/filter/K562-203_sa72_2.fq.gz $PROJDIR/K562/results/trimmomatic/K562-203_sa72_1_P.fq.gz $PROJDIR/K562/results/trimmomatic/K562-203_sa72_2_P.fq.gz 

conda deactivate

#fastqc

fastqc -o $PROJDIR/K562/results/fastqc/clump -t 8 $PROJDIR/K562/results/clumpify/*fq.gz
fastqc -o $PROJDIR/K562/results/fastqc/trim -t 8 $PROJDIR/K562/results/trimmomatic/*_P.fq.gz
fastqc -o $PROJDIR/K562/results/fastqc/filter -t 8 $PROJDIR/K562/results/filter/*fq.gz


#multiqc

cd $PROJDIR/K562/results/multiqc

multiqc -n JR_K562 $PROJDIR/K562/results/fastqc/clump/*fastqc.zip $PROJDIR/K562/results/fastqc/trim/*fastqc.zip $PROJDIR/K562/results/fastqc/filter/*fastqc.zip


