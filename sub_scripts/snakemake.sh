#!/bin/bash
#SBATCH --job-name=snakemake       			# Job name
#SBATCH --partition=batch               	# Partition (queue) name, i.e., highmem_p
#SBATCH --ntasks=1                          # Run a single task	
#SBATCH --cpus-per-task=1                  # Number of CPU cores per task
#SBATCH --mem=2G                          	# Job memory request snakemake rarely uses more than a ratio of 2G/core
#SBATCH --time=7-00:00:00                     # Time limit hrs:min:sec
#SBATCH --output=snakemake.out         # Standard output log
#SBATCH --error=snakemake.err          # Standard error log
#SBATCH --mail-type=END,FAIL                # Mail events (NONE, BEGIN, END, FAIL, ALL)
#SBATCH --mail-user=cullan.meyer@uga.edu   	# Where to send mail
#SBATCH --export=NONE                       # do not load any env variables to compute node
SCRIPT_PATH=$(scontrol show job $SLURM_JOBID | awk -F= '/Command=/{print $2;exit}')  # location of this script
HOME_DIR=$(dirname $(dirname $SCRIPT_PATH))     # directory with the git repo (contains all the scripts)
SCRATCH_DIR=/scratch/cam02551/$(basename $HOME_DIR)     # directory with the data
set -euo pipefail

# load modules
ml Mamba

source activate snakemake       # this needs to be a mamba environment created from workflow/envs/snakemake.yaml

# for running on SLURM cluster
snakemake --profile ${HOME_DIR}/smk_profiles/slurm --directory ${SCRATCH_DIR} duplex_mutations duplex_metadata # to process NanoSeq data
#snakemake --profile ${HOME_DIR}/smk_profiles/slurm --directory ${SCRATCH_DIR} --config 'sample_table=methyl_table.tsv' align # to process bisulfite-seq data
#snakemake --profile ${HOME_DIR}/smk_profiles/slurm --directory ${SCRATCH_DIR} --config 'sample_table=rna_table.tsv' align # to process rna-seq data
#snakemake --profile ${HOME_DIR}/smk_profiles/slurm --directory ${SCRATCH_DIR} --config 'sample_table=chip_table.tsv' individual_bigwigs # to process ATAC-seq and ChIP-seq data
#snakemake --profile ${HOME_DIR}/smk_profiles/slurm --directory ${SCRATCH_DIR} duplex_mutations duplex_stats # when running on your own data

# for running locally
#snakemake --profile ${HOME_DIR}/smk_profiles/slurm --directory ${SCRATCH_DIR} --cores 64 --resources mem_mb=131072 duplex_mutations duplex_metadata # to process NanoSeq data
#snakemake --profile ${HOME_DIR}/smk_profiles/slurm --directory ${SCRATCH_DIR} --cores 64 --resources mem_mb=131072 --config 'sample_table=methyl_table.tsv' align # to process bisulfite-seq data
#snakemake --profile ${HOME_DIR}/smk_profiles/slurm --directory ${SCRATCH_DIR} --cores 64 --resources mem_mb=131072 --config 'sample_table=rna_table.tsv' align # to process rna-seq data
#snakemake --profile ${HOME_DIR}/smk_profiles/slurm --directory ${SCRATCH_DIR} --cores 64 --resources mem_mb=131072 --config 'sample_table=chip_table.tsv' individual_bigwigs # to process ATAC-seq and ChIP-seq data
#snakemake --profile ${HOME_DIR}/smk_profiles/slurm --directory ${SCRATCH_DIR} --cores 64 --resources mem_mb=131072 duplex_mutations duplex_stats # when running on your own data
