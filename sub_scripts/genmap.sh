#!/bin/bash
#SBATCH --job-name=genmap       			# Job name
#SBATCH --partition=highmem_p               	# Partition (queue) name, i.e., highmem_p
#SBATCH --ntasks=1                          # Run a single task	
#SBATCH --cpus-per-task=1                  # Number of CPU cores per task
#SBATCH --mem=64G                          	# Job memory request snakemake rarely uses more than a ratio of 2G/core
#SBATCH --time=10:00:00                     # Time limit hrs:min:sec
#SBATCH --output=genmap.out         # Standard output log
#SBATCH --error=genmap.err          # Standard error log
#SBATCH --mail-type=END,FAIL                # Mail events (NONE, BEGIN, END, FAIL, ALL)
#SBATCH --mail-user=cullan.meyer@uga.edu   	# Where to send mail
#SBATCH --export=NONE                       # do not load any env variables to compute node
SCRIPT_PATH=$(scontrol show job $SLURM_JOBID | awk -F= '/Command=/{print $2;exit}')  # location of this script
HOME_DIR=$(dirname $(dirname $SCRIPT_PATH))     # directory with the git repo (contains all the scripts)
SCRATCH_DIR=/scratch/cam02551/$(basename $HOME_DIR)     # directory with the data
cd ${SCRATCH_DIR}
set -euo pipefail

ml GenMap
cd data/ref
#genmap index -F ref.fa -I genmap_index_w22/

genmap map -I genmap_index_w22/ -O genmap_output_w22/120_0 -E 0 -K 120 --bedgraph
genmap map -I genmap_index_w22/ -O genmap_output_w22/120_1 -E 1 -K 120 --bedgraph
genmap map -I genmap_index_w22/ -O genmap_output_w22/120_2 -E 2 -K 120 --bedgraph
#genmap map -I genmap_index_w22/ -O genmap_output_w22/120_3 -E 3 -K 120 --bedgraph
