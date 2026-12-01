#!/bin/bash
#SBATCH --job-name=protein_clustalo
#SBATCH --partition=teach_cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=0:30:00
#SBATCH --mem=1000M
#SBATCH --output=slurm-%j.out
#SBATCH --error=slurm-%j.err

module load clustal-omega/1.2.4-skoy
mkdir -p result

clustalo \
    -i combined_26_proteins.fasta \
    -o result/combined_26_proteins_aligned.fasta \
    --seqtype=Protein \
    --outfmt=fasta \
    --threads=4 \
    --force \
    --verbose
