# IDRBindingDataset

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://diegozea.github.io/IDRBindingDataset.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://diegozea.github.io/IDRBindingDataset.jl/dev/)
[![Build Status](https://github.com/diegozea/IDRBindingDataset.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/diegozea/IDRBindingDataset.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Aqua](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)

IDRBindingDataset.jl builds a reproducible, FAIR-oriented per-protein dataset for
intrinsically disordered region (IDR) binding research, with deterministic
training/validation/testing assignment and residue-level labels.

The repository is designed so that the full dataset can be regenerated from
raw sources with explicit provenance and auditable transformation criteria.

The pipeline has two stages. **Stage A (scripts 01-16)** builds the protein
dataset itself: DisProt proteins, leakage-aware clusters and splits, and the
categorical DisProt residue labels (`0` ordered, `1` disordered, `2`
disordered binding). **Stage B (scripts 17-27)** adds two probabilistic
residue labels built from five sources of evidence - DisProt, UniProt binding
sites, heteromeric PDB contacts, NMR chemical shifts (BMRB) and short linear
motifs (ELM merged with MoMaP) - and the entries needed to describe the
mutated constructs those sources observe.

## Overview

This repository builds a protein-level dataset for IDR-binding analyses starting
from DisProt proteins and their annotated regions. The final dataset contains
one row per DisProt protein accession, keeps the full amino-acid `sequence`, and
stores a per-residue label track in `residue_labels`. These two fields are
positionally aligned, so residue label `i` describes sequence position `i` in
the same protein.

Protein sequences are grouped before any split is assigned. The pipeline first
applies a global DIAMOND clustering/reclustering pass to capture broader
sequence similarity, then a local all-vs-all DIAMOND blastp-like pass to detect
short high-identity matches. Final clusters are defined by the transitive
closure across both passes, so proteins connected by either rule stay together.
Train/validation/test labels are then assigned per final cluster using CAID
reference-protein membership and PDB release dates relative to the
2018-04-30 AlphaFold 2 training-data cutoff. Residue labels are derived from
retained DisProt regions through GO and IDPO ontology terms, CAID-3 invalid
regions are excluded before labeling, and optional ELM motif-cluster
annotations can be added for proteins with mapped motifs.

Stage B works per entry rather than per protein. An entry is either the
`canonical` protein (the UniProt sequence) or a `mutation`: one entry per
distinct variant set observed in the PDB structures or the BMRB constructs
that were used. Every source is aggregated into two labels in `[0, 1]`,
`Label_aggregate_all_disorder` and `Label_aggregate_all_binding`, and the
result is joined back to the protein dataset by `protein_id`.

## Final Dataset Artifacts

The final dataset is generated under `data/dataset/`:

- `data/dataset/cluster_dataset_labels.csv.gz`
- `data/dataset/cluster_dataset_labels.json.gz`

Both artifacts represent the same proteins and split labels, with one final
record per DisProt protein.
`residue_labels` are encoded as:

- JSON: integer vectors
- CSV: compact strings (`0`, `1`, `2`)

In both formats, `sequence` and `residue_labels` are positionally aligned and
have the same length for a given protein.

Stage B adds, in the same directory:

- `data/dataset/dataset_final_labels.csv.gz` - one row per entry: the DisProt
  labels of the protein next to the two aggregated labels, with counters that
  compare the two annotations
- `data/dataset/dataset_final_labels_residues.csv.gz` - the same content in
  long format, one row per residue and per entry (written with `--residues`)
- `data/dataset/FINAL_LABELS.md` - data dictionary, inputs, parameters of the
  run and the commands to reproduce it
- `data/dataset/FINAL_LABELS_PIPELINE.md` - the steps that built the labels,
  the evidence behind each one and the folder holding the parameters of each
  step

The intermediate artifacts of stage B live under `data/derived/`, one folder
per script, each with its own generated `README.md`.

## End-to-End Pipeline

### Stage A: Protein Dataset

The default orchestrated pipeline is implemented in `scripts/run_pipeline.jl`
and runs these scripts in order:

1. `01_download_disprot_data.jl`
2. `02_download_caid_data.jl`
3. `03_download_sifts.jl`
4. `05_download_invalid_regions.jl`
5. `06_download_go_data.jl`
6. `08_pdb_release_dates.jl`
7. `09_clustering.jl`
8. `10_fixed_labels.jl`
9. `11_download_elm.jl`
10. `13_mapping_elm_motifs.jl`
11. `14_elm_motif_clustering.jl`
12. `15_final_dataset.jl`
13. `16_check_idr_binding.jl`

Run from repository root:

```bash
julia scripts/run_pipeline.jl
```

### Stage B: Residue-Level Binding Labels

Scripts 17 to 27 run in order, once the protein dataset exists. They are not
part of `run_pipeline.jl`: several of them read large external mirrors
(SIFTS, mmCIF, wwPDB validation reports, BMRB) and are meant to run on a
cluster.

| Step | Script | What it adds | Output |
|---|---|---|---|
| 17 | `17_disprot_pdb_mapping.jl` | PDB entries covering each protein (SIFTS) | `data/derived/disprot_pdb_mapping/` |
| 18 | `18_uniprot_binding_sites.jl` | UniProt binding-site annotations | `data/derived/uniprot_binding_sites/` |
| 19 | `19_pdb_contacts.jl` | heteromeric contacts, resolved positions, mismatches with the UniProt sequence | `data/derived/pdb_contacts/` |
| 20 | `20_structure_quality.jl` | B-factor / Q-score review of the structures at or above 3 A | `data/derived/structure_quality/` |
| 21 | `21_aggregated_labels.jl` | DisProt + UniProt + PDB aggregation; dataset entries | `data/derived/aggregated_labels/` |
| 22 | `22_disprot_bmrb_mapping.jl` | BMRB entities and chemical shift lists | `data/derived/disprot_bmrb_mapping/` |
| 23 | `23_chemical_shift_labels.jl` | NMR disorder and binding labels | `data/derived/chemical_shift_labels/` |
| 24 | `24_slim_motifs.jl` | SLiM instances (ELM merged with MoMaP) | `data/scratch/elm/slim_labels/` |
| 25 | `25_final_labels.jl` | the two aggregated labels | `data/derived/final_labels/` |
| 26 | `26_plot_final_labels.jl` | per-protein figures and variant differences | `data/derived/final_labels/plots/` |
| 27 | `27_dataset_final_labels.jl` | join with the protein dataset | `data/dataset/` |

```bash
julia scripts/17_disprot_pdb_mapping.jl
julia scripts/18_uniprot_binding_sites.jl
julia --threads=8 scripts/19_pdb_contacts.jl --mmcif_dir <mmcif> --sifts_xml_dir <sifts>
julia --threads=8 scripts/20_structure_quality.jl --mmcif_dir <mmcif> --sifts_xml_dir <sifts>
julia scripts/21_aggregated_labels.jl
julia scripts/22_disprot_bmrb_mapping.jl
julia scripts/23_chemical_shift_labels.jl
julia scripts/24_slim_motifs.jl --momap_path data/raw/momap/<momap_instances>.tdt
julia scripts/25_final_labels.jl
julia scripts/26_plot_final_labels.jl
julia scripts/27_dataset_final_labels.jl --residues
```

Every script writes a `README.md` next to its output with the parameters of
the run, the inputs it read and a definition of each column it produced.
`check_csv_created.jl` prints a summary of all the artifacts of stage B:
categories, missing values, label ranges and what each filter removed.

## Deterministic Criteria Used To Build The Dataset

### 1. Sequence-Clustering Criteria

Protein-level clustering is built in `src/sequence_clustering.jl`. The pipeline
first runs a global DIAMOND clustering/reclustering pass, then a local
all-vs-all DIAMOND blastp-like pass, and finally defines `final_cluster_id` by
taking the transitive closure across proteins that share either a global or a
local representative.

- Global DIAMOND reclustering: identity >= 30.0 percent and mutual coverage >=
  80.0 percent
- Local all-vs-all DIAMOND blastp-like clustering: identity >= 80.0 percent on
  ungapped alignments with length >= 10 amino acids

These thresholds are documented in:

- `data/derived/clustering/README.md`

### 2. Split Criteria (Leakage-Aware)

Fixed labels are assigned at cluster level in `src/fixed_labels.jl`.

Fixed cluster label rules:

- `caid` if a cluster contains at least one CAID reference protein
- `training` if a cluster has at least one structure dated on or before
  2018-04-30 (AlphaFold 2.3 training cutoff)
- `training` (conservative) if a cluster has PDB structure mappings but missing
  release dates
- `missing` otherwise

Final split mapping in `src/dataset_finalization.jl`:

- `training` -> `training`
- `caid` -> `testing`
- `missing` -> `validation` (default)

Why this helps leakage control:

- Split assignment is cluster-based rather than independent per protein, so
  proteins grouped by the sequence-clustering rules stay in the same split.

### 3. Residue-Level Label Provenance

Residue labels are generated in `src/dataset_json_export.jl` using ontology
rules defined in `src/disprot_challenge_terms.jl`. For each protein,
`residue_labels` has the same length as `sequence`, and each label refers to
the residue at the same sequence position.

Label values and provenance:

- `0`: default ordered/non-annotated class in the final dataset; the residue
  was not labeled as disorder or binding after all retained annotations were
  applied
- `1`: residue covered by a retained DisProt region whose term is a descendant
  of `IDPO:0000002`
- `2`: residue covered by a retained DisProt region whose term is a descendant
  of `GO:0005488`

Ontology roots used for label classification:

- Disorder: IDPO branch rooted at `IDPO:0000002`
- Binding: GO branch rooted at `GO:0005488` (with explicit handling for key
  descendants including `GO:0005515` and `GO:0003676`)

Additional labeling rules:

- CAID-3 invalid regions are excluded during labeling
- Binding has precedence over disorder on overlapping regions
  (monotonic update: 0 -> 1 -> 2)
- CAID-3 validation checks the mapping `- -> 0`, `0 -> 1`, `1 -> 2`

### 4. ELM Motif Criteria

ELM motif mapping and clustering are generated by:

- `13_mapping_elm_motifs.jl`
- `14_elm_motif_clustering.jl`

Key criteria:

- Exclude ELM instance logic values: `false positive`, `true negative`
- Regex similarity edges require:
  - `NormIC >= 0.5`
  - `MatchIC >= 1.5`
  - at least 2 shared positions

Summary and thresholds are documented in:

- `data/derived/elm/README.md`

### 5. PDB Contact Criteria

Contacts are computed in `src/pdb_contacts.jl` (`19_pdb_contacts.jl`).

- A residue of the target protein is in contact when one of its heavy atoms
  lies within **6 A** of a heavy atom of a **different (heteromeric)** partner
  chain; homo-oligomeric copies of the protein itself are excluded
- Hydrogens are ignored, only the first model of the structure is read
- Author chains are mapped to UniProt positions through SIFTS; the table keeps
  the resolved positions, the mismatches with the UniProt sequence
  (`mutations`) and the identity of the mapping

### 6. Structure Quality Criteria

Reviewed in `src/structure_quality.jl` (`20_structure_quality.jl`). Raw
B-factors and Q-scores are not comparable between structures, so every value
is turned into a z-score over the polymer residues of the complex after the
median/MAD outlier removal of Smith et al. (2003).

- Resolution absent (NMR) or **< 3 A**: kept as it is
- **>= 3 A and X-ray** (or another diffraction method): reviewed with the
  C-alpha B-factors of the coordinates
- **>= 3 A and cryo-EM**: reviewed with the per-residue Q-scores of the wwPDB
  validation reports (Pintilie et al. 2020); the B-factors of a cryo-EM model
  are often meaningless (Wlodawer et al. 2017)
- Only the **ordered residues** (DisProt label `0`) are looked at: disordered
  and binding residues are expected to be mobile or weakly resolved
- The median z of those residues is compared to the **central 90 %**
  (`[p5, p95]`) of the same median over the validated structures of the same
  method, **one side only**: discarded above p95 for the B-factors, below p5
  for the Q-scores. A value better resolved than the reference is never a
  defect
- A structure resolving no ordered residue is `not_evaluable` and is kept by
  `21_aggregated_labels.jl` as an exception (`--drop_without_order_residues`
  for the opposite); a structure whose measure could not be read is dropped
  (`--keep_quality_not_evaluable` for the opposite)

### 7. Entry Criteria (Canonical And Mutation)

Built in `src/dataset_entries.jl` and `src/aggregated_labels.jl`.

- A structure or a BMRB construct joins the `canonical` entry when it is
  **100 % identical over the DisProt binding region extended by 3 residues**
  and **>= 95 % identical** elsewhere
- Otherwise it becomes a `mutation` entry, `<protein_id>_mutation_<n>`, and
  two sources share an entry only when they carry **exactly the same variant
  set**
- `variant_region` says where the variants fall (`binding`, `disorder`,
  `order`, or `complete` when they span more than one region) and
  `identity_to_canonical` how far the construct is from the UniProt sequence
- A low-identity candidate is kept only when it covers at least one DisProt
  binding residue
- `X` residues (modified or unknown) are never examined: neither a
  substitution to `X` nor a variant on a residue annotated `X` breaks a motif

### 8. NMR Criteria (BMRB)

Built in `src/chemical_shift_labels.jl` (`22` and `23`).

- Disorder comes from the secondary chemical shifts of a **free** list
  (`secondary_shifts` when the carbons are deposited, HN window otherwise)
- Binding comes from the chemical shift perturbations between a **free** and a
  **bound** list of the same protein
- A free / bound pair is compared only when pH, temperature, ionic strength,
  buffer and solvent are the same; a criterion that the entry does not deposit
  counts as unknown, not as a difference
- Magnetic field and spectrometer are recorded but never used to accept or
  reject a comparison
- A construct with free lists only is accepted: it carries disorder
  information even without a bound state

### 9. SLiM Criteria (ELM And MoMaP)

Built in `src/slim_motifs.jl` (`24_slim_motifs.jl`). ELM instances are
filtered by `InstanceLogic` and by class type, then merged with the curated
MoMaP instances when `--momap_path` is given:

- MoMaP base: at least one `true positive` curator assessment and one
  `certain` reliability, a real UniProt accession (which rules out the
  synthetic constructs), and PDB is not its only source
- A MoMaP instance within **5 residues of an ELM instance** of the same
  protein **on both bounds** is that motif and keeps the curated ELM bounds
- The remaining MoMaP instances are added as `MoMaP_<specificity_id>` with
  their consensus as regex; the ELM instances without a MoMaP counterpart are
  kept
- An instance counts only when it lies entirely inside a DisProt disordered
  region, and it is re-tested on the sequence of each entry: a variant that
  breaks the class regex removes the instance for that entry
  (`instances_lost`)

### 10. Final Aggregation Criteria

Built in `src/final_labels.jl` (`25_final_labels.jl`).

- `Label_aggregate_all_disorder` (`d`): mean disorder vote of DisProt (`0` /
  `1`) and of NMR where the secondary shifts can decide
- `Label_aggregate_all_binding` (`b`): mean binding vote of the sources
  covering the residue, **on the residues with `d > 0` only** - DisProt,
  UniProt, PDB contacts, NMR free/bound comparisons, SLiM instances. `NaN`
  where `d = 0`: the residue is not considered disordered, so no binding label
  is computed
- Equal weighting by default, `1/n` over the sources covering the residue
  (`1/5` when all five do). `--slim_weight 0.2` gives SLiM a single weight of
  `1/5` wherever it votes, the other covering sources sharing the rest

## Final Dataset Labels (What They Mean)

### Split Label (`cluster_dataset_label`)

- `training`: cluster assigned to training according to fixed-label protocol
- `validation`: unresolved fixed label (`missing`) mapped to validation
- `testing`: cluster containing at least one CAID reference protein

### Residue Label (`residue_labels`)

`sequence` and `residue_labels` are aligned position by position.

- `0`: default ordered/non-annotated class; residue not labeled as disorder or
  binding in the final dataset
- `1`: residue in a retained DisProt region with a qualifying IDPO disorder
  term
- `2`: residue in a retained DisProt region with a qualifying GO binding term
- If disorder and binding overlap, binding takes precedence.

### Aggregated Labels (`Label_aggregate_all_disorder`, `Label_aggregate_all_binding`)

Written by stage B, one vector per entry, aligned with `sequence` like
`residue_labels`.

- `d` in `[0, 1]`: mean disorder vote of DisProt and NMR. `d = 0.5` means
  DisProt annotates the residue as disordered and NMR sees it structured
- `b` in `[0, 1]`: mean binding vote of the sources covering the residue, on
  the residues with `d > 0`. **Empty (`NaN`) where `d = 0`** - that is not a
  zero, no binding label is computed there
- `final_labels_sources.csv.gz` records, per entry, which sources contributed
  and how many residues each count of sources covers

### Entry State (`state`, `details`, `variant_region`)

- `canonical`: the UniProt sequence of the protein
- `mutation`: a construct observed in the PDB or the BMRB, with its variants
  in `details` (for instance `T145X;D149E`) and its region in
  `variant_region`. A mutation entry carries the DisProt labels and the
  sequence of its canonical protein, since DisProt annotates the UniProt
  sequence

## Snapshot Statistics (Current Checked-In Artifacts)

The values below summarize the currently checked-in dataset artifacts in this
workspace snapshot: stage A was generated on 2026-04-21 UTC, stage B on
2026-12-22 UTC.

### Core Dataset Size

| Metric | Value | Source |
|---|---:|---|
| Proteins in final dataset | 3199 | `data/dataset/cluster_dataset_labels.csv.gz` |
| Final clusters | 2439 | `data/dataset/cluster_dataset_labels.csv.gz` |

### Split Distribution

| Split | Proteins | Final clusters |
|---|---:|---:|
| Training | 2448 | 1936 |
| Validation | 440 | 400 |
| Testing | 311 | 103 |

### IDR-Binding Annotation Coverage

| Split | IDR-binding proteins | IDR-binding clusters |
|---|---:|---:|
| Training | 640 | 549 |
| Validation | 137 | 128 |
| Testing | 182 | 97 |
| Total | 959 | 774 |

### ELM Mapping Summary

| Metric | Value | Source |
|---|---:|---|
| Protein-cluster assignment rows | 462 | `data/derived/elm/README.md` |
| Proteins with >=1 ELM cluster | 442 | `data/derived/elm/README.md` |
| Unique motif clusters | 10 | `data/derived/elm/README.md` |

### CAID-3 Residue-Label Validation

From `data/dataset/CAID3_LABELS.md`:

- CAID-3 raw labels are checked with the mapping `- -> 0`, `0 -> 1`, `1 -> 2`
- CAID-3 proteins checked: 52
- CAID-3 proteins passing all checks: 52
- Residues compared: 28263
- Residue mismatches: 0
- Overall result: PASS

### Stage B: Binding Labels (Run Of 2026-12-22)

| Metric | Value |
|---|---:|
| Entries in the final labels | 3703 |
| Canonical entries | 3199 |
| Mutation entries | 504 (182 proteins) |
| Proteins with at least one usable PDB structure | 599 |
| Proteins with UniProt binding annotations | 161 |
| Entries with an NMR label | 758 |
| SLiM instances kept | 2114 |

| Source combination | Entries |
|---|---:|
| DisProt alone | 1948 |
| DisProt + NMR | 462 |
| DisProt + PDB + SLiM | 389 |
| DisProt + PDB | 286 |
| DisProt + SLiM | 171 |
| Three sources or more | 236 |

PDB contacts and structure quality:

| Metric | Value |
|---|---:|
| Protein / PDB entry rows | 20789 |
| Usable rows (heteromeric partner, SIFTS mapping) | 9696 |
| Validated without review (< 3 A or no resolution) | 5714 |
| Reviewed with B-factors (X-ray >= 3 A) | 893 (22 discarded) |
| Reviewed with Q-scores (cryo-EM >= 3 A) | 3089 (62 discarded) |
| Reference interval, B-factors | n = 2794, [p5 -0.924; p95 1.649] |
| Reference interval, Q-scores | n = 671, [p5 -1.547; p95 0.982] |
| PDB entries used by the aggregation | 4144 (5177 duplicates) |

NMR and motifs:

| Metric | Value |
|---|---:|
| Chemical shift lists mapped | 2765 (1636 free, 832 bound) |
| Free lists used for disorder | 1545 |
| Free / bound comparisons accepted | 486 of 2049 |
| MoMaP instances kept after curation filters | 9792 |
| Instances from ELM / from MoMaP alone | 712 / 1402 (215 classes) |
| Mutation entries losing at least one motif | 33 (37 instances) |

### Stage A Pipeline Status

From `data/dataset/PIPELINE_RUN_SUMMARY.md`:

- Scripts run: 13
- Passed: 13
- Failed: 0
- Total elapsed: 612.29 seconds

## Data Schema (Key Columns)

Final records preserve cluster/fixed-label metadata and add sequence/label
fields.

| Column | Meaning |
|---|---|
| `protein_id` | UniProt accession |
| `final_cluster_id` | Deterministic sequence-cluster identifier |
| `cluster_dataset_label` | Final split (`training`, `validation`, `testing`) |
| `protein_elm_clusters` | Joined ELM motif-cluster IDs (or missing) |
| `sequence` | Full protein sequence (uppercase) |
| `residue_labels` | Per-residue labels (`0`, `1`, `2`) |

Columns added by stage B in `data/dataset/dataset_final_labels.csv.gz`:

| Column | Meaning |
|---|---|
| `entry_id` | `<protein_id>` for the canonical entry, `<protein_id>_mutation_<n>` otherwise |
| `state` / `details` | `canonical` or `mutation`, and the variants of the entry |
| `Label_aggregate_all_disorder` | `d` per residue, in `[0, 1]` |
| `Label_aggregate_all_binding` | `b` per residue, in `[0, 1]`, empty where `d = 0` |
| `n_binding_new` | residues the pipeline calls binding and DisProt does not |
| `n_binding_lost` | DisProt binding residues left empty because `d = 0` |

Extended column details for final artifacts are documented in:

- `data/dataset/README.md`

## Reproducibility

Run from repository root.

Generate final dataset artifacts only:

```bash
julia scripts/15_final_dataset.jl
```

Validate CAID-3 residue-label consistency:

```bash
julia scripts/16_check_idr_binding.jl
```

Full pipeline:

```bash
julia scripts/run_pipeline.jl
```

Regenerate the binding labels only (the protein dataset must exist):

```bash
julia scripts/25_final_labels.jl
julia scripts/27_dataset_final_labels.jl --residues
```

Inspect every artifact of stage B:

```bash
julia check_csv_created.jl
```

CLI help for modified parameters:

```bash
julia scripts/15_final_dataset.jl --help
julia scripts/16_check_idr_binding.jl --help
julia scripts/run_pipeline.jl --help
julia scripts/20_structure_quality.jl --help
julia scripts/21_aggregated_labels.jl --help
julia scripts/24_slim_motifs.jl --help
julia scripts/25_final_labels.jl --help
julia scripts/27_dataset_final_labels.jl --help
```

## External Data Sources And Ontologies

Exact run-specific download URLs and timestamps for the current checked-in
snapshot are recorded in generated provenance files under `data/raw/` and, for
ELM downloads, in `data/scratch/elm/README.md`. The main provenance files are:

- `data/raw/disprot/README.md`
- `data/raw/caid_2/README.md`
- `data/raw/caid_3/README.md`
- `data/raw/go/README.md`
- `data/raw/sifts/README.md`
- `data/scratch/elm/README.md`

General upstream resources represented in those provenance files include:

- DisProt API (`disprot_regions.json`) and DisProt ontology mapping files
- IDPO release assets
- CAID reference sets (including CAID-2 and CAID-3)
- Gene Ontology `go-basic.obo`
- SIFTS chain-level mapping data
- ELM instances and ELM motif index

Stage B reads, in addition:

- SIFTS residue-level XML mappings (PDB residue numbers to UniProt positions)
- PDB coordinates in mmCIF format (contacts and C-alpha B-factors)
- wwPDB EM validation reports (per-residue Q-scores)
- UniProt binding-site annotations
- BMRB entities, chemical shift lists and sample conditions
- MoMaP motif instances (`Motif Instances` export, `.tdt`), placed under
  `data/raw/momap/`

General upstream entry points include:

- https://disprot.org/
- https://caid.idpcentral.org/
- https://purl.obolibrary.org/obo/go/go-basic.obo
- https://www.ebi.ac.uk/pdbe/docs/sifts/quick.html
- https://elm.eu.org/
- https://www.rcsb.org/ and https://files.rcsb.org/pub/pdb/validation_reports/
- https://www.uniprot.org/
- https://bmrb.io/
- http://www.momap.net.cn/

## Key References For Stage B

- Smith DK et al. (2003) Protein Sci 12:1060-1072 - median/MAD outlier
  removal, per-structure normalization of B-factors
- Carugo O (2018) BMC Bioinformatics 19:61; Carugo O (2022) Acta Cryst
  D78:69-74 - B-factors depend on resolution and refinement, normalize before
  comparing
- Wlodawer A, Li M, Dauter Z (2017) Structure 25:1589-1597 - B-factors of
  cryo-EM models are often meaningless
- Pintilie G et al. (2020) Nat Methods 17:328-334; wwPDB (2022) - Q-score and
  its deposition in the EM validation reports

## License

This repository is licensed under MIT. See `LICENSE`.