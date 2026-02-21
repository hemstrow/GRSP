#!/bin/bash -l
#SBATCH --array=106,219,361,363,364,69,72,87,91
#SBATCH --mem=40G
#SBATCH -t 24:00:00
#SBATCH -J AlignGRASS
#SBATCH --partition=amilan

module load bwa
module load samtools

list=fqlist_with_genome.txt # A file containing the names of the files containing data for each individual. The RA and RB names are seperated by a tab, with the fourth column containing paths to reference genomes.
outdir=/scratch/alpine/c837403421@colostate.edu/GRASS/alns # the directory to place outfiles. Note that a final / is required after the directory (eg ~/myproject/fastqs/ not ~/myproject/fastqs).


string="sed -n ${SLURM_ARRAY_TASK_ID}p ${list}" 
str=$($string)

var=$(echo $str | awk -F"\t" '{print $1, $2, $3, $4}')   
set -- $var
R1=$1
R2=$2
ref=$5

c1=$(basename "$R1" .gz)
c1=$(basename "$c1" .fq)
c1=$(basename "$c1" .fastq)

echo "R1 file: $R1"
echo "R2 file: $R2"
echo "ref: $ref"
echo "basename: $c1"
echo "outdir: $outdir"
echo "outfiles: ${outdir}/${c1}"

bwa mem $ref $R1 $R2 | samtools view -Sb - | samtools sort - -n -o ${outdir}/${c1}.sort.bam # align and sort by name
samtools fixmate -r -m ${outdir}/${c1}.sort.bam ${outdir}/${c1}.fixmate.bam # fixmate
samtools sort -o ${outdir}/${c1}.psort.bam ${outdir}/${c1}.fixmate.bam # sort by position
samtools markdup -r ${outdir}/${c1}.psort.bam ${outdir}/${c1}.markdup.bam # remove dups
samtools view -q 5 -b ${outdir}/${c1}.markdup.bam > ${outdir}/${c1}.q1.bam # remove poorly mapped
samtools sort -n -o ${outdir}/${c1}.namesort.bam ${outdir}/${c1}.q1.bam # sort by name again
samtools fixmate -m ${outdir}/${c1}.namesort.bam ${outdir}/${c1}.fixmate.bam # filter bad mates again
samtools view -f 0x2 -b ${outdir}/${c1}.fixmate.bam > ${outdir}/${c1}.flt.bam # remove improper pairs
samtools sort -o ${outdir}/${c1}.sort.flt.bam ${outdir}/${c1}.flt.bam # sort
samtools index ${outdir}/${c1}.sort.flt.bam # index

# clean
rm ${outdir}/${c1}.markdup.bam
rm ${outdir}/${c1}.fixmate.bam
rm ${outdir}/${c1}.q1.bam
rm ${outdir}/${c1}.psort.bam
rm ${outdir}/${c1}.namesort.bam
