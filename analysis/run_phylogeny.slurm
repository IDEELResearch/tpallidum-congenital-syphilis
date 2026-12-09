#!/bin/bash
#SBATCH --job-name=cs_phylogeny
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=48:00:00
#SBATCH --output=cs_phylogeny_%j.out
#SBATCH --error=cs_phylogeny_%j.err

set -euo pipefail

# Run from the directory where the job was submitted.
cd "${SLURM_SUBMIT_DIR}"

# Adjust these module names to match those available on your cluster.
module load mafft/7.490
module load iqtree/2

INPUT="TPal_CS_usaAfter2000Only.snp.manualMasked.withRef.fa"
ALIGNMENT="TPal_CS_usaAfter2000Only.snp.manualMasked.withRef.aln.fa"
IQTREE_PREFIX="TPal_CS_usaAfter2000Only.snp.manualMasked.withRef.aln.iqtree.phylo"

# Align sequences.
mafft --auto --thread "${SLURM_CPUS_PER_TASK}" "${INPUT}" > "${ALIGNMENT}"

# Infer a maximum-likelihood tree with 10,000 ultrafast bootstrap replicates.
iqtree2 \
    -s "${ALIGNMENT}" \
    -m "GTR+F+I+G" \
    -B 10000 \
    -o CP002374.1 \
    -nt "${SLURM_CPUS_PER_TASK}" \
    -pre "${IQTREE_PREFIX}"
