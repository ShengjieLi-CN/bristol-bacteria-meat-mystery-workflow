#!/bin/bash
#SBATCH --job-name=day2_clustalo
#SBATCH --partition=teach_cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=1:00:00
#SBATCH --mem=1000M
#SBATCH --output=slurm-%j.out
#SBATCH --error=slurm-%j.err

set -euo pipefail

work_dir="${SLURM_SUBMIT_DIR:?Submit this script using sbatch}"
input="${work_dir}/all_sequences_combined.fasta"
output="${work_dir}/all_sequences_aligned.fasta"
tree="${work_dir}/clustalo_guidetree.dnd"
threads="${SLURM_CPUS_PER_TASK:-1}"

if [[ ! -r "$input" ]]; then
    echo "ERROR: Input FASTA not found or unreadable: $input" >&2
    exit 1
fi

module load clustal-omega/1.2.4-skoy
echo "Job ID: ${SLURM_JOB_ID:-unknown}"
echo "Host: $(hostname)"
echo "Started: $(date)"
echo "Working directory: $work_dir"
echo "Input: $input"
echo "Threads: $threads"
echo "Clustal Omega version: $(clustalo --version)"

clustalo \
    -i "$input" \
    -o "$output" \
    --seqtype=DNA \
    --outfmt=fasta \
    --output-order=input-order \
    --guidetree-out="$tree" \
    --threads="$threads" \
    --force \
    --verbose

echo "Alignment: $output"
echo "Guide tree: $tree"
echo "Finished: $(date)"
