#!/bin/bash
#SBATCH --job-name=20_structure_quality
#SBATCH --nodelist=node48
#SBATCH --time=20:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=1
#SBATCH --output=20_structure_quality.o%j.out

# Plots the label tracks (one PNG per protein) of selected source combinations into
# data/scratch/plots/final_labels/<combination>/ (run after scripts 20 to 24).

# Julia 1.12 installed by juliaup (`juliaup add 1.12`).
JULIA=/home/julie.daniel/.julia/juliaup/julia-1.12.7+0.x64.linux.gnu/bin/julia

# Run from the repository root so that the script finds scripts/Project.toml.
cd /stockage/EQUIPES/AMIG/MEMBERS/julie.daniel/IDRBindingDataset.jl || exit 1

"$JULIA" --version
"$JULIA" scripts/20_structure_quality.jl \
    --max_resolution 3.0 \
    --min_order_residues 3 \
    --scope all \
    --mmcif_dir /alpha/database/pdb/mmcif_files \
    --sifts_xml_dir /alpha/database/sift_new-2025-10-27/sift_files \
    --download_dir data/scratch/structure_quality_files \
    --output_dir data/derived/structure_quality
