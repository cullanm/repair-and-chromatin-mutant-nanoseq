#!/bin/bash
#SBATCH --job-name=deseq2       			# Job name
#SBATCH --partition=batch               	# Partition (queue) name, i.e., highmem_p
#SBATCH --ntasks=1                          # Run a single task	
#SBATCH --cpus-per-task=1                  # Number of CPU cores per task
#SBATCH --mem=12G                          	# Job memory request snakemake rarely uses more than a ratio of 2G/core
#SBATCH --time=1:00:00                     # Time limit hrs:min:sec
#SBATCH --output=deseq2.out         # Standard output log
#SBATCH --error=deseq2.err          # Standard error log
#SBATCH --mail-type=END,FAIL                # Mail events (NONE, BEGIN, END, FAIL, ALL)
#SBATCH --mail-user=cullan.meyer@uga.edu   	# Where to send mail
#SBATCH --export=NONE                       # do not load any env variables to compute node
HOME_DIR=     # directory with the git repo (contains all the scripts)
SCRATCH_DIR=     # directory with the data
cd ${SCRATCH_DIR}
set -euo pipefail

ml R-bundle-Bioconductor/3.22-foss-2025a-R-4.5.1 # load R

Rscript ${HOME_DIR}/python_scripts/deseq2.R data/rna/li_matrix.tsv data/rna/li_coldata.tsv '~ condition' data/rna/li_deseq.tsv
