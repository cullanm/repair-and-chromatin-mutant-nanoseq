#!/bin/bash
#SBATCH --job-name=macs       			# Job name
#SBATCH --partition=batch               	# Partition (queue) name, i.e., highmem_p
#SBATCH --ntasks=1                          # Run a single task	
#SBATCH --cpus-per-task=1                  # Number of CPU cores per task
#SBATCH --mem=4G                          	# Job memory request snakemake rarely uses more than a ratio of 2G/core
#SBATCH --time=7-00:00:00                     # Time limit hrs:min:sec
#SBATCH --output=macs.out         # Standard output log
#SBATCH --error=macs.err          # Standard error log
#SBATCH --mail-type=END,FAIL                # Mail events (NONE, BEGIN, END, FAIL, ALL)
#SBATCH --mail-user=cullan.meyer@uga.edu   	# Where to send mail
#SBATCH --export=NONE                       # do not load any env variables to compute node
SCRIPT_PATH=$(scontrol show job $SLURM_JOBID | awk -F= '/Command=/{print $2;exit}')  # location of this script
HOME_DIR=$(dirname $(dirname $SCRIPT_PATH))     # directory with the git repo (contains all the scripts)
SCRATCH_DIR=/scratch/cam02551/$(basename $HOME_DIR)     # directory with the data
cd ${SCRATCH_DIR}
set -euo pipefail

ml MACS2
ml BEDTools/2.31.0-GCC-12.3.0

mkdir -p data/peak
#t='data/align/sarah_Col-0-H3K36me3_1_filtered.bam data/align/sarah_Col-0-H3K36me3_2_filtered.bam'
#c=data/align/sarah_sdg8-H3K36me3_1_filtered.bam
#macs2 callpeak -g 1.1e8 -n narrow_01 -q 0.01 --keep-dup all --nomodel --extsize 300 -t $t -c $c --outdir data/peak/
#macs2 callpeak -g 1.1e8 -n narrow_05 -q 0.05 --keep-dup all --nomodel --extsize 300 -t $t -c $c --outdir data/peak/
#macs2 callpeak -g 1.1e8 -n broad_4_01 --broad --broad-cutoff 0.4 -q 0.01 --keep-dup all --nomodel --extsize 300 -t $t -c $c --outdir data/peak/
#macs2 callpeak -g 1.1e8 -n broad_1_01 --broad --broad-cutoff 0.1 -q 0.01 --keep-dup all --nomodel --extsize 300 -t $t -c $c --outdir data/peak/


#macs2 callpeak -g 1.1e8 -n zefu_chip-h3k4me1_1 --broad --broad-cutoff 0.7 -q 0.05 --keep-dup all --nomodel --extsize 300 -t data/align/zefu_chip-h3k4me1_1_filtered.bam -c data/align/zefu_chip-input_1_filtered.bam --outdir data/peak/
#macs2 callpeak -g 1.1e8 -n zefu_chip-h3k27me3_1 --broad --broad-cutoff 0.1 -q 0.05 --keep-dup all --nomodel --extsize 300 -t data/align/zefu_chip-h3k27me3_1_filtered.bam -c data/align/zefu_chip-input_1_filtered.bam --outdir data/peak/
macs2 callpeak -g 1.1e8 -n zefu_chip-h3k36me3_1 --broad --broad-cutoff  0.7 -q 0.05 --keep-dup all --nomodel --extsize 300 -t data/align/zefu_chip-h3k36me3_1_filtered.bam -c data/align/zefu_chip-input_1_filtered.bam --outdir data/peak/
#macs2 callpeak -g 1.1e8 -n zefu_chip-h2az_1 --broad --broad-cutoff 0.4 -q 0.05 --keep-dup all --nomodel --extsize 300 -t data/align/zefu_chip-h2az_1_filtered.bam -c data/align/zefu_chip-input_1_filtered.bam --outdir data/peak/

#macs2 callpeak -g 1.1e8 -n bewick_chip-h3k9me2_1 --broad --broad-cutoff 0.1 -q 0.05 --keep-dup all --nomodel --extsize 300 -t data/align/bewick_chip-h3k9me2_1_filtered.bam -c data/align/zefu_chip-input_1_filtered.bam --outdir data/peak/

#macs2 callpeak -g 1.1e8 -n sdg8 -n sarah_sdg8-loss_1 --broad --broad-cutoff 0.4 -q 0.05 --keep-dup all --nomodel --extsize 300 -t data/align/sarah_Col-0-H3K36me3_1_filtered.bam data/align/sarah_Col-0-H3K36me3_2_filtered.bam -c data/align/sarah_sdg8-H3K36me3_1_filtered.bam --outdir data/peak/
#macs2 callpeak -g 1.1e8 -n sdg8 -n sarah_sdg8-loss_2 --broad --broad-cutoff 0.4 -q 0.05 --keep-dup all --nomodel --extsize 300 -t data/align/sarah_Col-0-H3K36me3_1_filtered.bam data/align/sarah_Col-0-H3K36me3_2_filtered.bam -c data/align/sarah_sdg8-H3K36me3_2_filtered.bam --outdir data/peak/
#bedtools intersect -a data/peak/sarah_sdg8-loss_1_peaks.broadPeak -b data/peak/sarah_sdg8-loss_2_peaks.broadPeak > data/peak/sarah_sdg8-loss_peaks.broadPeak

#macs2 callpeak -g 1.1e8 -n sdg8 -n yao_sdg8-loss_1 --broad --broad-cutoff 0.7 -q 0.1 --keep-dup all --nomodel --extsize 300 -t data/align/yao_Col-0-H3K36me3_1_filtered.bam -c data/align/yao_sdg8-H3K36me3_1_filtered.bam --outdir data/peak/
#macs2 callpeak -g 1.1e8 -n sdg8 -n yao_sdg8-loss_2 --broad --broad-cutoff 0.7 -q 0.1 --keep-dup all --nomodel --extsize 300 -t data/align/yao_Col-0-H3K36me3_2_filtered.bam -c data/align/yao_sdg8-H3K36me3_2_filtered.bam --outdir data/peak/
#bedtools intersect -a data/peak/yao_sdg8-loss_1_peaks.broadPeak -b data/peak/yao_sdg8-loss_2_peaks.broadPeak > data/peak/yao_sdg8-loss_peaks.broadPeak

#macs2 callpeak -g 1.1e8 -n liu_nrpe_1 -q 0.1 --keep-dup all --nomodel --extsize 300 -t data/align/liu_nrpe1_1_filtered.bam -c data/align/liu_preimmune_1_filtered.bam --outdir data/peak

# intersect these. The data look very noisy
#macs2 callpeak -g 1.1e8 -n osakabe_h2ax_1 --broad --broad-cutoff 0.8 -q 0.01 --keep-dup all --nomodel --extsize 300 -t data/align/osakabe_h2ax_1_filtered.bam -c data/align/osakabe_input_1_filtered.bam --outdir data/peak
#macs2 callpeak -g 1.1e8 -n osakabe_h2ax_2 --broad --broad-cutoff 0.8 -q 0.01 --keep-dup all --nomodel --extsize 300 -t data/align/osakabe_h2ax_2_filtered.bam -c data/align/osakabe_input_1_filtered.bam --outdir data/peak
#bedtools intersect -a data/peak/osakabe_h2ax_1_peaks.broadPeak -b data/peak/osakabe_h2ax_2_peaks.broadPeak > data/peak/osakabe_h2ax_peaks.broadPeak

#macs2 callpeak -g 1.1e8 -n lorkovic_h2aw7_1 --broad --broad-cutoff 0.4 -q 0.05 --keep-dup all --nomodel --extsize 300 -t data/align/lorkovic_h2aw7_1_filtered.bam -c data/align/lorkovic_input_1_filtered.bam --outdir data/peak

# Use bisulfite data instead. This ChIP looks too noisy
#macs2 callpeak -g 1.1e8 -n zhou_ddm1-flag_1 --broad --broad-cutoff 0.4 -q 0.05 --keep-dup all --nomodel --extsize 300 -t data/align/zhou_ddm1-flag_1_filtered.bam -c data/align/zhou_flag_1_filtered.bam --outdir data/peak
#macs2 callpeak -g 1.1e8 -n zhou_ddm1-flag_2 --broad --broad-cutoff 0.4 -q 0.05 --keep-dup all --nomodel --extsize 300 -t data/align/zhou_ddm1-flag_2_filtered.bam -c data/align/zhou_flag_2_filtered.bam --outdir data/peak

# union these
#macs2 callpeak -g 1.1e8 -n zefu_atac_1 -q 0.7 --keep-dup all --nomodel --extsize 200 --shift -100 --format BED -t data/bed/zefu_atac_1_insertions.bed -c data/bed/zefu_atac-input_1_insertions.bed --outdir data/peak/
#macs2 callpeak -g 1.1e8 -n zefu_atac_2 -q 0.7 --keep-dup all --nomodel --extsize 200 --shift -100 --format BED -t data/bed/zefu_atac_2_insertions.bed -c data/bed/zefu_atac-input_1_insertions.bed --outdir data/peak/
#cat data/peak/zefu_atac_1_peaks.narrowPeak data/peak/zefu_atac_2_peaks.narrowPeak | sort -k1,1 -k2,2n | bedtools merge -i stdin > data/peak/zefu_atac_peaks.narrowPeak

#module purge
#ml ChIP-R/1.1.0-foss-2022a-Python-3.10.4

#chipr -i data/atac/zefu_atac_1_peaks.narrowPeak data/atac/zefu_atac_2_peaks.narrowPeak -a 0.2 -o data/atac/zefu_atac_rep_


