#!/bin/bash
#SBATCH --job-name=27_dataset_final_labels
#SBATCH --nodelist=node48
#SBATCH --time=02:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=2
#SBATCH --output=27_dataset_final_labels.o%j.out

# Julia 1.12 installed by juliaup (`juliaup add 1.12`).
JULIA=/home/julie.daniel/.julia/juliaup/julia-1.12.7+0.x64.linux.gnu/bin/julia

# Run from the repository root so that the script finds scripts/Project.toml.
cd /stockage/EQUIPES/AMIG/MEMBERS/julie.daniel/IDRBindingDataset.jl || exit 1

# Join the initial dataset (DisProt labels) and the final labels of the
# pipeline on protein_id, and write the result next to the initial dataset,
# with FINAL_LABELS.md (data dictionary, inputs, how to reproduce) and
# FINAL_LABELS_PIPELINE.md (the steps 17 to 27 that built the labels).
# Every entry is kept (canonical and mutation; `state` tells them apart); add
# --canonical_only for one row per protein.
"$JULIA" --version
"$JULIA" scripts/27_dataset_final_labels.jl \
    --dataset_path data/dataset/cluster_dataset_labels.csv.gz \
    --final_labels_path data/derived/final_labels/final_labels.csv.gz \
    --residues \
    --output_dir data/dataset
