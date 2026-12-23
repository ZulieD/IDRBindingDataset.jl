# IDRBindingDataset.jl

*A reproducible dataset of binding sites in intrinsically disordered regions (IDRs),
with residue-level labels and leakage-aware training, validation and testing splits.*

```@raw html
<p class="idr-badges">
  <a href="https://github.com/diegozea/IDRBindingDataset.jl"><img alt="GitHub" src="https://img.shields.io/badge/GitHub-repository-blue.svg"></a>
  <a href="https://github.com/diegozea/IDRBindingDataset.jl/blob/main/LICENSE"><img alt="License: MIT" src="https://img.shields.io/badge/license-MIT-green.svg"></a>
</p>
```

## Introduction

IDRBindingDataset.jl builds, from public resources, a per-protein dataset for the
study and the prediction of binding in disordered regions. Every step is a script
of the repository: the dataset can be regenerated from the raw sources, and each
table records the inputs and the parameters that produced it.

The dataset is built in two stages.

- **Stage A — the protein dataset (scripts 01 to 16).** DisProt proteins, grouped
  into sequence clusters (DIAMOND global and local clustering) before any split is
  assigned, so that similar proteins stay in the same split. Clusters go to
  `training` when one of their proteins has a PDB structure released before the
  AlphaFold 2 training cutoff (2018-04-30), to `testing` when they contain a CAID
  reference protein, and to `validation` otherwise. Each residue gets a DisProt
  label: `0` ordered, `1` disordered, `2` disordered binding.
- **Stage B — residue-level binding labels (scripts 17 to 27).** Five sources of
  evidence — DisProt, UniProt binding sites, heteromeric contacts in PDB
  structures, NMR chemical shifts from the BMRB and short linear motifs (ELM merged
  with MoMaP) — are aggregated into two labels per residue in `[0, 1]`: a disorder
  label `d` and a binding label `b`, computed only where `d > 0`. Mutated
  constructs observed in the PDB or the BMRB become their own entries.

| | |
|:--|--:|
| Proteins | 3199 |
| Sequence clusters | 2439 |
| Entries (canonical + mutation) | 3703 (3199 + 504) |
| Proteins in training / validation / testing | 2448 / 440 / 311 |

## Where to start

- [Dataset](dataset.md): every table of the dataset, its columns, where it comes
  from and a download link.
- [Manipulation](manipulation.md): combine the tables in your browser — choose the
  information (UniProt, PDB, BMRB, ELM...), the columns, the split, a PDB release
  date or a list of proteins — then download the result as a CSV file.
- The [GitHub repository](https://github.com/diegozea/IDRBindingDataset.jl) to
  regenerate the dataset (`julia scripts/run_pipeline.jl`, then scripts 17 to 27).

To read a table in Julia:

```julia
using CSV, DataFrames
dataset = CSV.read("data/dataset/dataset_final_labels.csv.gz", DataFrame)
```

or in Python:

```python
import pandas as pd
dataset = pd.read_csv("data/dataset/dataset_final_labels.csv.gz")
```

## Citation

If you use this dataset, please cite:

> Daniel J, Zea DJ, *et al.* (2026). IDRBindingDataset.jl: a reproducible dataset of
> binding sites in intrinsically disordered regions. Version 0.4.0.
> <https://github.com/diegozea/IDRBindingDataset.jl>

```bibtex
@software{IDRBindingDataset,
  author  = {Daniel, Julie and Zea, Diego Javier and contributors},
  title   = {{IDRBindingDataset.jl}: a reproducible dataset of binding sites in
             intrinsically disordered regions},
  year    = {2026},
  version = {0.4.0},
  url     = {https://github.com/diegozea/IDRBindingDataset.jl}
}
```

Please also cite the resources the dataset is built from: DisProt, CAID, UniProt,
the PDB and SIFTS, the BMRB, ELM and MoMaP (see the repository README for the
versions used).

## License

The code and the dataset are released under the
[MIT License](https://github.com/diegozea/IDRBindingDataset.jl/blob/main/LICENSE).

```
MIT License

Copyright (c) 2026 Diego Javier Zea <diegozea@gmail.com> and contributors
```

The data obtained from third-party resources remain subject to their own terms of
use.
