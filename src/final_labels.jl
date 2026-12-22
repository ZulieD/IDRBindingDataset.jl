using DataFrames

# ---------------------------------------------------------------------------
# Final residue-level labels combining the five evidence sources.
#
# Disorder, per residue: d = mean of the disorder votes of
#   - DisProt: 1 if labelled disordered or binding (1/2), else 0,
#   - chemical shift: `Label_chemical_shift_disorder` of script 23 (fraction of
#     free lists calling the residue disordered), when evaluable.
#   e.g. disordered in DisProt but ordered by NMR: d = 0.5.
# Binding, on residues with d > 0: b = x / n over the sources covering the
# residue (each source weighs 1/n, i.e. 1/5 when all five cover it):
#   - DisProt: always covers the residue; 1 if labelled binding (2), else 0,
#   - UniProt (added value): votes only on residues inside one of its binding
#     sites (script 18), x += 1 and n += 1 there; elsewhere it gives no
#     information and is not counted in n,
#   - PDB: `Label_PDB_binding` of script 21 (fraction of used PDB entries where
#     the residue contacts a heteromeric partner; DisProt binding residues),
#   - chemical shift: `Label_chemical_shift_binding` of script 23 (fraction of
#     free/bound pairs calling the residue binding; NMR disordered residues),
#   - SLiM: `Label_SLiM` of script 24 (1 inside a true-positive ELM instance,
#     0 on the other DisProt disordered residues).
# Disorder and binding are aggregated and kept apart, two labels in [0, 1]
# (no combined [0, 2] label): a source calling a residue ordered (NMR) lowers
# d only, never b. Only DisProt and NMR vote on disorder (PDB, UniProt and SLiM
# give binding only). Residues ordered for every disorder source (d = 0) get no
# binding value.
# One row per dataset entry (canonical protein or mutation of
# 21_aggregated_labels.jl / 23_chemical_shift_labels.jl): PDB, chemical-shift
# and SLiM vectors are read for
# the entry (`entry_id`); UniProt sites (annotated on the UniProt sequence) give
# no vote on the variant residues of an mutation.
# ---------------------------------------------------------------------------

"""
    FINAL_LABEL_SOURCES

Names of the evidence sources combined by `build_final_labels_table`, in the
order used by `_final_residue_labels`.
"""
const FINAL_LABEL_SOURCES = ("disprot", "uniprot", "pdb", "chemical_shift", "slim")

"""
    SLIM_SINGLE_WEIGHT

Weight of the SLiM vote in the binding label when a single weight is asked for
(`slim_weight` of `build_final_labels_table`, `--slim_weight` of
25_final_labels.jl): one fifth, the share SLiM would have if the five sources
of `FINAL_LABEL_SOURCES` covered the residue.
"""
const SLIM_SINGLE_WEIGHT = 1 / 5

"""
    _final_residue_labels(residue_labels, source_bindings; nmr_disorder = nothing,
        slim_weight = nothing)

Combine DisProt `residue_labels` (`0`/`1`/`2`) with the binding vectors of the
other sources and the NMR disorder vector (`NaN` = residue not covered by that
source; `nothing` = source absent for this protein).

Returns `(disorder, binding, n_sources)`, disorder and binding computed
separately:
- `disorder`: `d`, mean of the DisProt (`0`/`1`) and NMR disorder votes, in `[0, 1]`,
- `binding`: `b = x / n` in `[0, 1]`, mean binding vote of the covering sources
  on residues with `d > 0`, `NaN` where `d = 0`; with `slim_weight` (the SLiM
  vector is the last of `source_bindings`), SLiM keeps that single weight
  wherever it votes, `b = slim_weight * slim + (1 - slim_weight) * mean of the
  other covering sources`, instead of counting as one source among the
  covering ones,
- `n_sources`: number of binding sources covering each residue with `d > 0` (`0` elsewhere).
"""
function _final_residue_labels(
        residue_labels::AbstractVector{<:Integer},
        source_bindings::AbstractVector;
        nmr_disorder::Union{Nothing, AbstractVector{<:Real}} = nothing,
        slim_weight::Union{Nothing, Real} = nothing
)
    # NaN when SLiM votes like any other source (no single weight).
    fixed_slim_weight = slim_weight isa Real ? Float64(slim_weight) : NaN
    isnan(fixed_slim_weight) || 0 <= fixed_slim_weight <= 1 ||
        throw(ArgumentError("slim_weight must be in [0, 1], got $(fixed_slim_weight)."))
    n_positions = length(residue_labels)
    for vector in vcat(source_bindings, [nmr_disorder])
        vector === nothing && continue
        length(vector) == n_positions || throw(DimensionMismatch(
            "Source vector has $(length(vector)) values for a sequence of $(n_positions) residues."))
    end

    disorder = zeros(n_positions)
    binding_rate = fill(NaN, n_positions)
    n_sources = zeros(Int, n_positions)
    for position in 1:n_positions
        disprot = residue_labels[position]
        disorder_votes = Float64(disprot in
                                 (_RESIDUE_LABEL_DISORDERED, _RESIDUE_LABEL_BINDING))
        n_disorder = 1
        if nmr_disorder !== nothing && !isnan(nmr_disorder[position])
            disorder_votes += clamp(Float64(nmr_disorder[position]), 0.0, 1.0)
            n_disorder += 1
        end
        d = disorder_votes / n_disorder
        disorder[position] = d
        d > 0 || continue

        n = 1
        x = Float64(disprot == _RESIDUE_LABEL_BINDING)
        slim_vote = NaN
        for (index, binding) in enumerate(source_bindings)
            binding === nothing && continue
            value = binding[position]
            isnan(value) && continue
            vote = clamp(Float64(value), 0.0, 1.0)
            n += 1
            # Single weight for SLiM: its vote is set aside and the mean of the
            # other sources takes the remaining weight.
            if !isnan(fixed_slim_weight) && index == lastindex(source_bindings)
                slim_vote = vote
                continue
            end
            x += vote
        end
        binding_rate[position] = isnan(slim_vote) ? x / n :
                                 fixed_slim_weight * slim_vote +
                                 (1 - fixed_slim_weight) * (x / (n - 1))
        n_sources[position] = n
    end
    (disorder = disorder, binding = binding_rate, n_sources = n_sources)
end

"""
    _uniprot_binding_vector(positions, n_positions)

UniProt binding vector: `nothing` when the protein has no UniProt binding site,
otherwise `1` inside a binding site and `NaN` elsewhere. UniProt is an added
value: absence of a binding site is no information, so the residue is not
counted in `n`.
"""
function _uniprot_binding_vector(positions::AbstractVector{<:Integer}, n_positions::Integer)
    isempty(positions) && return nothing
    vector = fill(NaN, n_positions)
    for position in positions
        1 <= position <= n_positions && (vector[position] = 1.0)
    end
    vector
end

"""
    _binding_vectors_by_protein(table, column, name)

Map the entry (`entry_id`, or `protein_id` for a table without entries) to the
parsed binding vector of `column` (written by `_format_label_vector`).
"""
function _binding_vectors_by_protein(
        table::AbstractDataFrame, column::Symbol, name::AbstractString
)::Dict{String, Vector{Float64}}
    _require_columns(table, [:protein_id, column], name)
    Dict(_entry_id(row) => _parse_label_vector(string(row[column]))
    for row in eachrow(table) if !ismissing(row[column]))
end

"""
    build_final_labels_table(dataset, uniprot_binding_sites, aggregated_labels,
        chemical_shift_labels, slim_labels; slim_weight = nothing)

Combine DisProt labels, UniProt binding sites (script 18), PDB contacts
(`Label_PDB_binding` of script 21), chemical shifts
(`Label_chemical_shift_disorder` and `Label_chemical_shift_binding` of script
22) and SLiMs (`Label_SLiM` of script 24) into final residue labels, one row
per dataset entry (`dataset` from `build_dataset_entries`: canonical proteins
and mutation entries; PDB, chemical-shift and SLiM vectors are matched on
`entry_id`, UniProt binding sites on `protein_id` and not used on mutated
residues).

Disorder `d` is the mean of the DisProt (`0`/`1`) and NMR disorder votes.
On residues with `d > 0`, binding `b = x / n` where `n` is the number of
sources covering the residue and `x` the sum of their binding votes (DisProt
votes `0`/`1`, UniProt `1` inside its binding sites only and is not counted
elsewhere, PDB and chemical shift give a fraction, SLiM `1` inside an ELM
instance and `0` on the other disordered residues); each source covering the
residue weighs the same (`1/5` when all five do).

With `slim_weight` (`SLIM_SINGLE_WEIGHT` = `1/5`), SLiM keeps that single
weight wherever it votes instead of counting as one source among the covering
ones: `b = slim_weight * slim + (1 - slim_weight) * (x / n)` over the other
covering sources. On a residue covered by DisProt and SLiM only, SLiM then
weighs `1/5` instead of `1/2`.

Returns `(table, sources)`:
- `table`: `protein_disprot_id`, `protein_id`, entry columns,
  `Label_aggregate_all_disorder` (`d` in `[0, 1]`) and
  `Label_aggregate_all_binding` (`b` in `[0, 1]`, `NaN` where `d = 0`), two
  separate labels (no combined `[0, 2]` label),
- `sources`: one row per protein with the sources available (`;`-separated),
  the number of residues with `d > 0`, with `0 < d < 1`, disordered for NMR
  only, and covered by 1 to 5 binding sources.
"""
function build_final_labels_table(
        dataset::AbstractDataFrame,
        uniprot_binding_sites::AbstractDataFrame,
        aggregated_labels::AbstractDataFrame,
        chemical_shift_labels::AbstractDataFrame,
        slim_labels::AbstractDataFrame;
        slim_weight::Union{Nothing, Real} = nothing
)
    _require_columns(dataset, [:protein_id, :protein_disprot_id, :residue_labels], "dataset")
    _require_columns(uniprot_binding_sites, [:protein_id, :residues_binding_in_uniprot],
        "uniprot_binding_sites")

    uniprot_by_protein = Dict(String(row.protein_id) =>
                                  _parse_residue_ranges(row.residues_binding_in_uniprot)
    for row in eachrow(uniprot_binding_sites))
    pdb_by_protein = _binding_vectors_by_protein(aggregated_labels, :Label_PDB_binding,
        "aggregated_labels")
    nmr_by_protein = _binding_vectors_by_protein(chemical_shift_labels,
        :Label_chemical_shift_binding, "chemical_shift_labels")
    nmr_disorder_by_protein = _binding_vectors_by_protein(chemical_shift_labels,
        :Label_chemical_shift_disorder, "chemical_shift_labels")
    slim_by_protein = _binding_vectors_by_protein(slim_labels, :Label_SLiM, "slim_labels")

    table = DataFrame(protein_disprot_id = String[], protein_id = String[],
        entry_id = String[], state = String[], details = Union{Missing, String}[],
        Label_aggregate_all_disorder = String[], Label_aggregate_all_binding = String[])
    sources = DataFrame(protein_disprot_id = String[], protein_id = String[],
        entry_id = String[], state = String[], details = Union{Missing, String}[],
        sources = String[], n_disordered = Int[], n_partial_disorder = Int[],
        n_nmr_only_disorder = Int[], n_1_source = Int[],
        n_2_sources = Int[], n_3_sources = Int[], n_4_sources = Int[],
        n_5_sources = Int[])

    for row in eachrow(dataset)
        ismissing(row.residue_labels) && continue
        protein_id = String(row.protein_id)
        entry = _entry_columns(row)
        residue_labels = _decode_residue_labels(string(row.residue_labels))
        n_positions = length(residue_labels)

        # UniProt annotates the UniProt sequence: no vote on mutated residues.
        mutated = Set(_mutated_positions(entry.details))
        uniprot_vector = _uniprot_binding_vector(
            [p for p in get(uniprot_by_protein, protein_id, Int[]) if !(p in mutated)],
            n_positions)
        bindings = Union{Nothing, Vector{Float64}}[
            uniprot_vector,
            get(pdb_by_protein, entry.entry_id, nothing),
            get(nmr_by_protein, entry.entry_id, nothing),
            get(slim_by_protein, entry.entry_id, nothing)]
        nmr_disorder = get(nmr_disorder_by_protein, entry.entry_id, nothing)
        labels = _final_residue_labels(residue_labels, bindings;
            nmr_disorder = nmr_disorder, slim_weight = slim_weight)

        covered = [binding !== nothing && any(!isnan, binding) for binding in bindings]
        # SLiM (last source) covers every disordered residue: listed when a motif is found.
        covered[end] = bindings[end] !== nothing &&
                       any(v -> !isnan(v) && v > 0, bindings[end])
        # Chemical shifts (third binding source) also cover NMR disorder.
        covered[3] |= nmr_disorder !== nothing && any(!isnan, nmr_disorder)
        available = vcat(["disprot"],
            [name
             for (name, is_covered) in zip(FINAL_LABEL_SOURCES[2:end], covered)
             if is_covered])
        in_disprot_idr = [label in (_RESIDUE_LABEL_DISORDERED, _RESIDUE_LABEL_BINDING)
                          for label in residue_labels]

        push!(table,
            (String(row.protein_disprot_id), protein_id, entry...,
                _format_label_vector(labels.disorder),
                _format_label_vector(labels.binding)))
        push!(sources,
            (String(row.protein_disprot_id), protein_id, entry..., join(available, ";"),
                count(>(0), labels.disorder), count(d -> 0 < d < 1, labels.disorder),
                count(p -> labels.disorder[p] > 0 && !in_disprot_idr[p], 1:n_positions),
                count(==(1), labels.n_sources),
                count(==(2), labels.n_sources), count(==(3), labels.n_sources),
                count(==(4), labels.n_sources), count(==(5), labels.n_sources)))
    end

    sort!(table, [:protein_disprot_id, :protein_id, :state, :entry_id])
    sort!(sources, [:protein_disprot_id, :protein_id, :state, :entry_id])
    (table = table, sources = sources)
end

"""
    _FINAL_LABELS_COLUMN_DEFINITIONS

Data dictionary of the table returned by `build_final_labels_table`. Vector
columns are written as `[v1,v2,...]` with one value per residue of the UniProt
sequence.
"""
const _FINAL_LABELS_COLUMN_DEFINITIONS = [
    "protein_disprot_id" => "DisProt identifier of the dataset protein (key shared with the other derived CSVs)",
    "protein_id" => "UniProt accession of the dataset protein",
    _DATASET_ENTRY_COLUMN_DEFINITIONS...,
    "Label_aggregate_all_disorder" => "`d` in `[0, 1]`: mean disorder vote of DisProt (`0`/`1`) and NMR (`Label_chemical_shift_disorder`, when evaluable); e.g. `0.5` when DisProt calls the residue disordered and NMR ordered",
    "Label_aggregate_all_binding" => "`b` in `[0, 1]` on residues with `d > 0`, aggregated separately from `d` (an NMR ordered call lowers `d`, not `b`): mean binding vote of the covering sources (DisProt `0`/`1`, UniProt `1` inside its binding sites only (not counted elsewhere), `Label_PDB_binding`, `Label_chemical_shift_binding`, `Label_SLiM`); `NaN` where `d = 0`; with a single SLiM weight (`--slim_weight`), SLiM weighs that fraction wherever it votes and the other covering sources share the rest"
]

"""
    _FINAL_LABEL_SOURCES_COLUMN_DEFINITIONS

Data dictionary of the per-protein source table returned by `build_final_labels_table`.
"""
const _FINAL_LABEL_SOURCES_COLUMN_DEFINITIONS = [
    "protein_disprot_id" => "DisProt identifier of the dataset protein",
    "protein_id" => "UniProt accession of the dataset protein",
    _DATASET_ENTRY_COLUMN_DEFINITIONS...,
    "sources" => "sources with at least one covered residue (`disprot`, `uniprot` = has a binding site, `pdb`, `chemical_shift`, `slim` = has an ELM instance; `;`-separated)",
    "n_disordered" => "residues called disordered by at least one source (`d > 0`)",
    "n_partial_disorder" => "residues where DisProt and NMR disagree on disorder (`0 < d < 1`)",
    "n_nmr_only_disorder" => "residues ordered in DisProt but disordered for NMR",
    "n_1_source" => "disordered residues with DisProt as only binding source",
    "n_2_sources" => "disordered residues covered by 2 binding sources",
    "n_3_sources" => "disordered residues covered by 3 binding sources",
    "n_4_sources" => "disordered residues covered by 4 binding sources",
    "n_5_sources" => "disordered residues covered by all 5 binding sources"
]
