#!/bin/bash
#SBATCH --mail-user=user@nygenome.org
#SBATCH --mail-type=ALL
#SBATCH --job-name=ISOSEQ_PREPROCESSING
#SBATCH --partition=cpu
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/%x.logs
#SBATCH --error=logs/%x.error


module purge 
module load nextflow/24.04.2
module load samtools 



# Uncomment these lines if you need to make a clean run 
#rm -rf work 
#nextflow clean -f

nextflow run_isoseq_preprocessing.nf -c sample.config -profile conda


# Uncomment this if you need to re-run the files 
#nextflow run_isoseq_preprocessing.nf -c sample.config -profile conda -resume

