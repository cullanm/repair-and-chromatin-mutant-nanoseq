#!/bin/bash
#SBATCH --job-name=dmrs       			# Job name
#SBATCH --partition=batch               	# Partition (queue) name, i.e., highmem_p
#SBATCH --ntasks=1                          # Run a single task	
#SBATCH --cpus-per-task=16                  # Number of CPU cores per task
#SBATCH --mem=64G                          	# Job memory request snakemake rarely uses more than a ratio of 2G/core
#SBATCH --time=72:00:00                     # Time limit hrs:min:sec
#SBATCH --output=dmrs_%a.out         # Standard output log
#SBATCH --error=dmrs_%a.err          # Standard error log
#SBATCH --mail-type=END,FAIL                # Mail events (NONE, BEGIN, END, FAIL, ALL)
#SBATCH --mail-user=cullan.meyer@uga.edu   	# Where to send mail
#SBATCH --export=NONE                       # do not load any env variables to compute node
#SBATCH --array=0-2
SCRIPT_PATH=$(scontrol show job $SLURM_JOBID | awk -F= '/Command=/{print $2;exit}')  # location of this script
HOME_DIR=$(dirname $(dirname $SCRIPT_PATH))     # directory with the git repo (contains all the scripts)
SCRATCH_DIR=/scratch/cam02551/$(basename $HOME_DIR)     # directory with the data
cd ${SCRATCH_DIR}
set -euo pipefail

ml methylpy/1.4.6-foss-2021b
#ml methylpy/1.4.7-foss-2023a # this version is messed up

#shopt -s extglob
#files=(data/methyl/stroud_!(Col-0*).allc)
#file=${files[SLURM_ARRAY_TASK_ID]}
#file=data/methyl/stroud_nrpe1_1.allc
#base=$(basename -s .allc $file)

#sigs=(0.0000001 0.000001 0.00001 0.0001 0.001 0.01 0.05 0.1 0.2 0.3)
#dists=(250 500 1000)
#sig=${sigs[$(($SLURM_ARRAY_TASK_ID / 3))]}
#dist=${dists[$(($SLURM_ARRAY_TASK_ID % 3))]}
#sig=0.3
#dist=500

#echo $sig $dist

#mkdir -p data/dmr
#methylpy DMRfind --allc-files data/methyl/stroud_Col-0_1.allc data/methyl/stroud_Col-0_2.allc $file \
#--samples WT_1 WT_2 $base --sig-cutoff $sig --dmr-max-dist $dist --sample-category 0 0 1 --chroms Chr1 Chr2 Chr3 Chr4 Chr5 \
#--mc-type "CHN"  --num-procs 8 --mc-max-dist 15 --output-prefix data/dmr/combine_${base}_${sig}_${dist}

#methylpy reidentify-DMR --input-rms-file data/dmr/combine_stroud_nrpe1_1_0.05_250_rms_results.tsv.gz --output-file data/dmr/combine_${base}_${sig}_${dist}.tsv \
#--sig-cutoff $sig --collapse-samples WT_1 WT_2 $base --dmr-max-dist $dist --sample-category 0 0 1
#
#methylpy DMRfind --allc-files data/methyl/stroud_Col-0_1.allc data/methyl/stroud_Col-0_2.allc $file \
#--samples WT_1 WT_2 $base --min-num-dms 10 --num-procs 16 --sig-cutoff $sig --dmr-max-dist $dist \
#--sample-category 0 0 1 --chroms Chr1 Chr2 Chr3 Chr4 Chr5 --mc-type "CHN" --output-prefix data/dmr/${base}

# require >0.1 methylation difference between WT and mutant and split results into hypo and hypermethylated DMRs
#awk '/^#/ || ($5=="WT_1,WT_2" || $5=="WT_2,WT_1") && ($7 + $8) / 2 - $9 > 0.1' data/dmr/${base}_rms_results_collapsed.tsv > data/dmr/${base}_hypo.tsv
#awk '/^#/ || ($6=="WT_1,WT_2" || $6=="WT_2,WT_1") && $9 - ($7 + $8) / 2 > 0.1' data/dmr/${base}_rms_results_collapsed.tsv > data/dmr/${base}_hyper.tsv

if [ $SLURM_ARRAY_TASK_ID -eq 0 ]; then
	file=data/methyl/stroud_ddm1_1.allc
	sig=0.3
	dist=500
	mc_type=CNN
elif [ $SLURM_ARRAY_TASK_ID -eq 1 ]; then
	file=data/methyl/stroud_nrpd1_1.allc
	sig=0.3
	dist=500
	mc_type=CHN
elif [ $SLURM_ARRAY_TASK_ID -eq 2 ]; then
	file=data/methyl/stroud_nrpe1_1.allc
	sig=0.3
	dist=500
	mc_type=CHN
fi

base=$(basename -s .allc $file)

methylpy DMRfind --allc-files data/methyl/stroud_Col-0_1.allc data/methyl/stroud_Col-0_2.allc $file \
--samples WT_1 WT_2 $base --min-num-dms 10 --num-procs 16 --sig-cutoff $sig --dmr-max-dist $dist \
--sample-category 0 0 1 --chroms Chr1 Chr2 Chr3 Chr4 Chr5 --mc-type $mc_type --output-prefix data/dmr/${base}
awk '/^#/ || ($5=="WT_1,WT_2" || $5=="WT_2,WT_1") && ($7 + $8) / 2 - $9 > 0.1' data/dmr/${base}_rms_results_collapsed.tsv > data/dmr/${base}_hypo.tsv
awk '/^#/ || ($6=="WT_1,WT_2" || $6=="WT_2,WT_1") && $9 - ($7 + $8) / 2 > 0.1' data/dmr/${base}_rms_results_collapsed.tsv > data/dmr/${base}_hyper.tsv
