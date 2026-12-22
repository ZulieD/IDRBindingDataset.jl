# Final Labels: Pipeline Steps

- Generated (UTC): `2026-12-22T13:36:52Z`
- Script: `scripts/27_dataset_final_labels.jl`
- Initial dataset: `data/dataset/cluster_dataset_labels.csv.gz`
- Final labels: `data/derived/final_labels/final_labels.csv.gz`
- This dataset: `data/dataset/dataset_final_labels.csv.gz`

The initial dataset (steps 01 to 16: DisProt regions, clustering, splits,
ELM motif clusters) is documented in `README.md`. The labels joined here are
built from it by the steps below; the README of each folder gives the
parameters of the run that produced it.

## Steps

| Step | Script | What it adds to the labels | Output |
|---|---|---|---|
| 17 | `scripts/17_disprot_pdb_mapping.jl` | maps every dataset protein to the PDB entries covering it (SIFTS) | `data/derived/disprot_pdb_mapping/` |
| 18 | `scripts/18_uniprot_binding_sites.jl` | reads the binding sites annotated by UniProt for each protein | `data/derived/uniprot_binding_sites/` |
| 19 | `scripts/19_pdb_contacts.jl` | per PDB entry, the residues of the protein in contact (< 6 Å, heavy atoms) with a partner chain, the residues its structures resolve, their mismatches with the UniProt sequence and the identity of the mapping | `data/derived/pdb_contacts/` |
| 20 | `scripts/20_structure_quality.jl` | reviews the structures at or above 3 Å with the measure of their method (Cα B-factors for X-ray, Q-scores of the wwPDB validation reports for cryo-EM) and gives the verdict that keeps or drops them | `data/derived/structure_quality/` |
| 21 | `scripts/21_aggregated_labels.jl` | aggregates DisProt, UniProt and the PDB contacts of the structures kept into one row per entry, and builds the entries (canonical protein and mutations) | `data/derived/aggregated_labels/` |
| 22 | `scripts/22_disprot_bmrb_mapping.jl` | maps the proteins to the BMRB entities and their chemical shift lists | `data/derived/disprot_bmrb_mapping/` |
| 23 | `scripts/23_chemical_shift_labels.jl` | NMR labels: disorder from the secondary chemical shifts, binding from the free / bound comparisons; adds the mutations seen in the BMRB constructs | `data/derived/chemical_shift_labels/` |
| 24 | `scripts/24_slim_motifs.jl` | short linear motifs annotated on the sequence of each entry (ELM instances merged with the curated MoMaP ones) | `data/scratch/elm/slim_labels/` |
| 25 | `scripts/25_final_labels.jl` | aggregates the sources into the two labels of this dataset: disorder (DisProt, NMR) and binding (DisProt, UniProt, PDB, NMR, SLiM) | `data/derived/final_labels/` |
| 26 | `scripts/26_plot_final_labels.jl` | per-protein figures of the labels and of the entries whose variants change them | `data/derived/final_labels/plots/` |
| 27 | `scripts/27_dataset_final_labels.jl` | joins the final labels to the initial dataset on `protein_id`: this table | `data/dataset/` |

## Evidence behind the two labels

- `Label_aggregate_all_disorder` (`d`): mean disorder vote of DisProt
  (`0` / `1`) and of NMR, when the secondary chemical shifts can decide.
  `0.5` means DisProt calls the residue disordered and NMR ordered.
- `Label_aggregate_all_binding` (`b`): mean binding vote of the sources
  covering the residue, on the residues with `d > 0` only, so that an NMR
  ordered call lowers `d` and not `b`. Sources: DisProt (`0` / `1`),
  UniProt (`1` inside its binding sites, not counted elsewhere), the PDB
  contacts of the structures kept by step 20, the NMR free / bound
  comparisons, and the SLiM instances. `NaN` where `d = 0`: the residue is
  not considered disordered, so no binding label is computed.

## Entries

A protein has a `canonical` entry (the UniProt sequence) and one
`mutation` entry per set of variants seen in the PDB structures or the
BMRB constructs that were used (`details`, `<protein_id>_mutation_<n>`).
A mutation entry carries the DisProt labels and the sequence of its
canonical protein, since DisProt annotates the UniProt sequence.

## This run

- Entries: `3703` (`3199` canonical, `3199` proteins)
- DisProt binding residues (label 2): `164921`
- Residues with an aggregated binding label (`b > 0`): `171383`
- Of which DisProt does not call binding: `6462`
- DisProt binding residues left empty (`NaN`, `d = 0`): `0`
- Residue-level rows (`dataset_final_labels_residues.csv.gz`): `2241149`

## Reproducibility

Run from repository root:

```bash
julia scripts/27_dataset_final_labels.jl
```

Complete example:

```bash
julia scripts/27_dataset_final_labels.jl --dataset_path data/dataset/cluster_dataset_labels.csv.gz --final_labels_path data/derived/final_labels/final_labels.csv.gz --residues --output_dir data/dataset
```
