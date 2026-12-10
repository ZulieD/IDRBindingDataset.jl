using DataFrames

# ---------------------------------------------------------------------------
# Residue-level binding labels aggregated per DisProt protein.
#
# Combines three sources for each dataset protein:
# - DisProt residue labels (`residue_labels` of the final dataset),
# - UniProt binding sites (`uniprot_binding_sites.csv.gz`, script 18),
# - heteromeric PDB contacts (`pdb_contacts.csv.gz`, script 19).
#
# PDB evidence: N = number of used PDB entries where a residue is observed
# (`pdb_N`), x = number of those where it contacts a partner chain, p_pdb = x / N.
# By default the PDB binding vote is only given on DisProt binding residues
# (label 2); with `pdb_binding_scope = :disorder` on all DisProt disordered
# residues (labels 1 or 2).
# Entries: PDB entries identical to UniProt on the DisProt binding region ±
# `binding_flank` residues give the `canonical` entry of the protein; PDB
# entries carrying mutations there are grouped by their set of mutations, each
# set giving a `mutation` entry (sequence with the mutations, `details` =
# `L27P;A30G`) analysed by the next scripts as a protein of its own.
# Redundant entries are removed per entry: two used PDB entries are duplicates
# when their contacts on the DisProt binding residues (label 2) are exactly the
# same positions; only the entry with the most observed residues, then the best
# resolution, is kept. Different contacts: both are kept.
# Per-source labels are written here; combined final labels are computed later.
#
# Thresholds are project choices (not taken from a reference), kept as named
# constants and exposed as keyword arguments.
# ---------------------------------------------------------------------------
const PDB_LABEL_MAX_RESOLUTION = 5.0      # PDB used if resolution < this (Å)

"""
    _remove_duplicate_pdbs(rows, residue_labels; mutated = Set{Int}())

Split the used contacts `rows` of one entry into `(kept, duplicate_of)`: entries
are visited from the most observed residues (mismatches not in `mutated`
excluded) to the fewest, then by resolution (missing last) and PDB code; an
entry is a duplicate of an already kept entry when both have exactly the same
contact positions on the DisProt binding residues (label `2`). `duplicate_of`
maps a dropped PDB code to the kept one.
"""
function _remove_duplicate_pdbs(rows, residue_labels::AbstractVector{<:Integer};
        mutated::AbstractSet{<:Integer} = Set{Int}())
    n_positions = length(residue_labels)
    entries = map(rows) do row
        ignored = setdiff(Set(_parse_residue_ranges(row.mismatch_positions)), mutated)
        observed = Set(p
        for p in _parse_residue_ranges(row.resolved_positions)
        if 1 <= p <= n_positions && !(p in ignored))
        contacts = Set(p
        for p in _parse_residue_ranges(row.contact_positions)
        if p in observed && residue_labels[p] == _RESIDUE_LABEL_BINDING)
        resolution = ismissing(row.resolution) || isnan(row.resolution) ? Inf :
                     Float64(row.resolution)
        (row = row, observed = observed, contacts = contacts, resolution = resolution)
    end
    sort!(entries; by = e -> (-length(e.observed), e.resolution, String(e.row.PDB)))
    kept = eltype(entries)[]
    duplicate_of = Dict{String, String}()
    for entry in entries
        index = findfirst(other -> other.contacts == entry.contacts, kept)
        if index === nothing
            push!(kept, entry)
        else
            duplicate_of[String(entry.row.PDB)] = String(kept[index].row.PDB)
        end
    end
    ([entry.row for entry in kept], duplicate_of)
end

"""
    _binding_region_mutations(mutations, protected)

Mutations (`(reference, position, observed)`, see `_parse_mutations`) of a
contacts row on the `protected` positions (DisProt binding region ± flank).
"""
function _binding_region_mutations(mutations, protected::AbstractVector{Bool})
    [m
     for m in _parse_mutations(mutations)
     if 1 <= m[2] <= length(protected) && protected[m[2]]]
end

"""
    _passes_pdb_quality(category, resolution; max_resolution, keep_no_resolution, keep_no_info)

Return `true` when one PDB entry passes the quality filter. `category` is the
`quality_category` of the contacts table (`resolved`, `no_resolution`, `absent`).
"""
function _passes_pdb_quality(
        category::AbstractString,
        resolution;
        max_resolution::Real = PDB_LABEL_MAX_RESOLUTION,
        keep_no_resolution::Bool = true,
        keep_no_info::Bool = true
)::Bool
    category == "resolved" && return !ismissing(resolution) && resolution < max_resolution
    category == "no_resolution" ? keep_no_resolution : keep_no_info
end

"""
    _source_labels(disprot, in_idr, covered, score)

Per-source labels where disorder comes from DisProt (`in_idr`) restricted to
residues `covered` by the source and labelled in DisProt (`NaN` elsewhere).
`score[p]` in `[0, 1]` is the binding strength given by the source.

Returns `(label, disorder, binding)`:
- `label`: `0` ordered, `1 + score` disordered
- `disorder`: `0` / `1`
- `binding`: `score` on disordered residues, `NaN` otherwise
"""
function _source_labels(
        disprot::AbstractVector{Float64},
        in_idr::AbstractVector{Bool},
        covered::AbstractVector{Bool},
        score::AbstractVector{Float64}
)
    n_positions = length(disprot)
    label, disorder, binding = fill(NaN, n_positions), fill(NaN, n_positions),
    fill(NaN, n_positions)
    for position in 1:n_positions
        (covered[position] && !isnan(disprot[position])) || continue
        disorder[position] = Float64(in_idr[position])
        if in_idr[position]
            binding[position] = score[position]
            label[position] = 1.0 + score[position]
        else
            label[position] = 0.0
        end
    end
    (label = label, disorder = disorder, binding = binding)
end

"""
    _format_label_vector(values)::String

Encode a numeric vector as `"[0.0,1.5,NaN]"` (3 decimal digits).
"""
function _format_label_vector(values::AbstractVector{<:Real})::String
    "[" *
    join((isnan(v) ? "NaN" : string(round(Float64(v); digits = 3)) for v in values),
        ",") * "]"
end

"""
    _parse_label_vector(text)::Vector{Float64}

Parse a vector written by `_format_label_vector` (`"[0.0,1.5,NaN]"`).
"""
function _parse_label_vector(text::AbstractString)::Vector{Float64}
    inner = strip(strip(text), ['[', ']'])
    isempty(inner) && return Float64[]
    [parse(Float64, strip(token)) for token in split(inner, ",")]
end

"""
    _empty_aggregated_labels_table()

Return the empty output table (schema) of `build_aggregated_labels_table`.
"""
function _empty_aggregated_labels_table()::DataFrame
    DataFrame(protein_disprot_id = String[], protein_id = String[], entry_id = String[],
        state = String[], details = Union{Missing, String}[], sequence = String[],
        n_pdb = Int[],
        pdb_ids = String[], has_uniprot = Bool[], disprot = String[], uniprot = String[],
        pdb_N = String[], Label_PDB = String[],
        Label_PDB_disorder = String[], Label_PDB_binding = String[],
        Label_Uniprot = String[], Label_Uniprot_disorder = String[],
        Label_Uniprot_binding = String[])
end

"""
    _protein_aggregated_labels_row(protein_disprot_id, protein_id, residue_labels,
        uniprot_positions, pdb_rows; sequence, details = missing,
        pdb_binding_scope = :binding)

Aggregate one entry of a protein. `pdb_rows` are the contacts-table rows of the
PDB entries kept for this entry; `details` its mutations (`missing`: canonical
entry). Mismatched residues are not counted, except the mutations of the entry;
UniProt binding sites give no vote on mutated residues. The PDB binding vote is given on DisProt binding
residues (`pdb_binding_scope = :binding`, label `2`) or on all DisProt
disordered residues (`:disorder`, labels `1`/`2`); other disordered residues
get `Label_PDB = 1` and no `Label_PDB_binding`. Returns `nothing` when no PDB
entry has an observed residue.
"""
function _protein_aggregated_labels_row(
        protein_disprot_id::AbstractString,
        protein_id::AbstractString,
        residue_labels::AbstractVector{<:Integer},
        uniprot_positions::AbstractVector{<:Integer},
        pdb_rows;
        sequence::AbstractString = "",
        details::Union{Missing, AbstractString} = missing,
        pdb_binding_scope::Symbol = :binding
)
    pdb_binding_scope in (:binding, :disorder) || throw(ArgumentError(
        "pdb_binding_scope must be :binding or :disorder, got $(pdb_binding_scope)."))
    n_positions = length(residue_labels)
    disprot = Float64.(residue_labels)
    in_idr = [label in (_RESIDUE_LABEL_DISORDERED, _RESIDUE_LABEL_BINDING)
              for label in residue_labels]
    in_scope = pdb_binding_scope == :binding ?
               [label == _RESIDUE_LABEL_BINDING for label in residue_labels] : in_idr

    mutated = Set(_mutated_positions(details))
    pdb_n, pdb_x = zeros(Int, n_positions), zeros(Int, n_positions)
    used_pdbs = String[]
    for row in pdb_rows
        # Mismatched residues are not counted, except the entry mutations.
        mismatches = setdiff(Set(_parse_residue_ranges(row.mismatch_positions)), mutated)
        resolved = filter(p -> 1 <= p <= n_positions && !(p in mismatches),
            _parse_residue_ranges(row.resolved_positions))
        isempty(resolved) && continue
        contacts = Set(p
        for p in _parse_residue_ranges(row.contact_positions)
        if 1 <= p <= n_positions && in_scope[p])
        for position in resolved
            pdb_n[position] += 1
            position in contacts && (pdb_x[position] += 1)
        end
        push!(used_pdbs, uppercase(row.PDB))
    end
    isempty(used_pdbs) && return nothing

    has_uniprot = !isempty(uniprot_positions)
    uniprot = has_uniprot ? zeros(n_positions) : fill(NaN, n_positions)
    for position in uniprot_positions
        1 <= position <= n_positions && (uniprot[position] = 2.0)
    end
    # UniProt annotates the canonical sequence: no vote on mutated residues.
    for position in mutated
        1 <= position <= n_positions && (uniprot[position] = NaN)
    end

    pdb_p = [n > 0 ? x / n : NaN for (n, x) in zip(pdb_n, pdb_x)]
    pdb_labels = _source_labels(disprot, in_idr, pdb_n .> 0,
        [isnan(p) ? 0.0 : p for p in pdb_p])
    # Disordered residues outside the scope: disordered (1), no PDB binding vote.
    for position in 1:n_positions
        (in_idr[position] && !in_scope[position] && pdb_n[position] > 0) || continue
        pdb_labels.label[position] = 1.0
        pdb_labels.binding[position] = NaN
    end
    uniprot_labels = _source_labels(disprot, in_idr,
        [has_uniprot && !isnan(u) for u in uniprot], [Float64(u == 2.0) for u in uniprot])

    is_mutation = !ismissing(details)
    (protein_disprot_id = String(protein_disprot_id), protein_id = String(protein_id),
        entry_id = is_mutation ? _mutation_entry_id(protein_id, details) :
                   String(protein_id),
        state = is_mutation ? ENTRY_STATE_MUTATION : ENTRY_STATE_CANONICAL,
        details = is_mutation ? String(details) : missing,
        sequence = is_mutation ? _apply_mutations(uppercase(sequence), details) :
                   uppercase(sequence),
        n_pdb = length(used_pdbs), pdb_ids = join(sort!(used_pdbs), ";"),
        has_uniprot = has_uniprot, disprot = _format_label_vector(disprot),
        uniprot = _format_label_vector(uniprot),
        pdb_N = _format_label_vector(Float64.(pdb_n)),
        Label_PDB = _format_label_vector(pdb_labels.label),
        Label_PDB_disorder = _format_label_vector(pdb_labels.disorder),
        Label_PDB_binding = _format_label_vector(pdb_labels.binding),
        Label_Uniprot = _format_label_vector(uniprot_labels.label),
        Label_Uniprot_disorder = _format_label_vector(uniprot_labels.disorder),
        Label_Uniprot_binding = _format_label_vector(uniprot_labels.binding))
end

"""
    build_aggregated_labels_table(dataset, uniprot_binding_sites, pdb_contacts;
        max_resolution = PDB_LABEL_MAX_RESOLUTION, keep_no_resolution = true,
        keep_no_info = true, keep_pdb_without_partner = false,
        min_identity = PDB_CONTACT_MIN_MAPPING_IDENTITY,
        binding_flank = BINDING_REGION_FLANK, remove_duplicates = true,
        pdb_binding_scope = :binding)

Aggregate DisProt labels, UniProt binding sites (`build_uniprot_binding_sites_table`)
and PDB contacts (`build_pdb_contacts_table`) into one row per entry: the
`canonical` entry of a DisProt protein and one `mutation` entry per set of
mutations seen in its PDB structures.

PDB entries are used when their `status` is `ok` (or `no_heteromeric_partner`
with `keep_pdb_without_partner = true`, counting observed residues without
contact) and they pass the quality filter (`resolution < max_resolution`;
entries without resolution or absent from the quality table are kept unless
`keep_no_resolution` / `keep_no_info` are `false`) and the overall PDB/UniProt
sequence `identity` (`min_identity`). PDB entries identical to UniProt on the
DisProt binding region extended by `binding_flank` residues on each side go to
the `canonical` entry; the others are grouped by their mutations there
(`mutations` column of the contacts table), each group giving a `mutation`
entry (`details`, e.g. `L27P;A30G`; sequence carrying the mutations). Other
mismatched residues are not counted. With `remove_duplicates`, PDB entries of
the same entry with exactly the same contacts on DisProt binding residues are
counted once (`_remove_duplicate_pdbs`): the one with the most observed
residues, then the best resolution.
PDB contacts are only counted on DisProt binding residues (label `2`;
`pdb_binding_scope = :binding`, default) or on all DisProt disordered residues
(`:disorder`, labels `1`/`2`).

Only entries with at least one used PDB entry are returned. Returns
`(table, pdb_log)` where `pdb_log` gives, for every contacts row, the entry it
goes to (`entry_id`, empty when filtered before), whether it was used and why
(`used`, `status:<status>`, `low_quality`, `low_identity`,
`ambiguous_mutation` (two residues observed at one mutated position),
`no_resolved_position`, `duplicate`), with `duplicate_of` the kept entry for
duplicates.
"""
function build_aggregated_labels_table(
        dataset::AbstractDataFrame,
        uniprot_binding_sites::AbstractDataFrame,
        pdb_contacts::AbstractDataFrame;
        max_resolution::Real = PDB_LABEL_MAX_RESOLUTION,
        keep_no_resolution::Bool = true,
        keep_no_info::Bool = true,
        keep_pdb_without_partner::Bool = false,
        min_identity::Real = PDB_CONTACT_MIN_MAPPING_IDENTITY,
        binding_flank::Integer = BINDING_REGION_FLANK,
        remove_duplicates::Bool = true,
        pdb_binding_scope::Symbol = :binding
)
    _require_columns(dataset,
        [:protein_id, :protein_disprot_id, :sequence, :residue_labels], "dataset")
    _require_columns(uniprot_binding_sites, [:protein_id, :residues_binding_in_uniprot],
        "uniprot_binding_sites")
    _require_columns(pdb_contacts,
        [:protein_disprot_id, :protein_id, :PDB, :status, :quality_category, :resolution,
            :identity, :mismatch_positions, :mutations, :resolved_positions,
            :contact_positions],
        "pdb_contacts (rerun 19_pdb_contacts.jl if `mismatch_positions` or `mutations` is missing)")

    labels_by_protein = _dataset_residue_labels_by_protein(dataset)
    sequence_by_protein = Dict(String(row.protein_id) => string(row.sequence)
    for row in eachrow(dataset) if !ismissing(row.sequence))
    uniprot_by_protein = Dict(String(row.protein_id) =>
                                  _parse_residue_ranges(row.residues_binding_in_uniprot)
    for row in eachrow(uniprot_binding_sites))
    usable_statuses = keep_pdb_without_partner ? ("ok", "no_heteromeric_partner") : ("ok",)

    pdb_log = DataFrame(protein_disprot_id = String[], protein_id = String[],
        entry_id = Union{Missing, String}[], PDB = String[], used = Bool[],
        reason = String[], duplicate_of = Union{Missing, String}[])
    table = _empty_aggregated_labels_table()

    for protein_rows in groupby(DataFrame(pdb_contacts), :protein_id; sort = true)
        protein_id = String(first(protein_rows.protein_id))
        protein_disprot_id = String(first(protein_rows.protein_disprot_id))
        labels = get(labels_by_protein, protein_id, nothing)
        sequence = get(sequence_by_protein, protein_id, nothing)
        (labels === nothing || sequence === nothing) && continue

        protected = _binding_region_mask(labels; flank = binding_flank)
        # details (`missing` = canonical) => used contacts rows
        groups = Dict{Union{Missing, String}, Vector{DataFrameRow}}()
        log_start = nrow(pdb_log) + 1
        for row in eachrow(protein_rows)
            mutations = _binding_region_mutations(row.mutations, protected)
            positions = [m[2] for m in mutations]
            reason = if !(row.status in usable_statuses)
                "status:$(row.status)"
            elseif !_passes_pdb_quality(row.quality_category, row.resolution;
                max_resolution = max_resolution, keep_no_resolution = keep_no_resolution,
                keep_no_info = keep_no_info)
                "low_quality"
            elseif ismissing(row.identity) || isnan(row.identity) ||
                   row.identity < min_identity
                "low_identity"
            elseif !allunique(positions)
                "ambiguous_mutation"
            elseif ismissing(row.resolved_positions)
                "no_resolved_position"
            else
                "used"
            end
            details = isempty(mutations) ? missing :
                      join(
                ["$(r)$(p)$(o)" for (r, p, o) in sort(mutations; by = m -> m[2])],
                ";")
            entry_id = reason != "used" ? missing :
                       ismissing(details) ? protein_id :
                       _mutation_entry_id(protein_id, details)
            push!(pdb_log,
                (protein_disprot_id, protein_id, entry_id, String(row.PDB),
                    reason == "used", reason, missing))
            reason == "used" && push!(get!(groups, details, DataFrameRow[]), row)
        end

        for details in sort!(collect(keys(groups)); by = d -> (
            !ismissing(d), coalesce(d, "")))
            kept = groups[details]
            mutated = Set(_mutated_positions(details))
            if remove_duplicates && length(kept) > 1
                kept, duplicate_of = _remove_duplicate_pdbs(kept, labels; mutated = mutated)
                for log_index in log_start:nrow(pdb_log)
                    kept_pdb = get(duplicate_of, pdb_log.PDB[log_index], nothing)
                    (kept_pdb === nothing || !pdb_log.used[log_index]) && continue
                    isequal(pdb_log.entry_id[log_index],
                        ismissing(details) ? protein_id :
                        _mutation_entry_id(protein_id, details)) || continue
                    pdb_log.used[log_index] = false
                    pdb_log.reason[log_index] = "duplicate"
                    pdb_log.duplicate_of[log_index] = kept_pdb
                end
            end
            aggregated = _protein_aggregated_labels_row(protein_disprot_id, protein_id,
                labels, get(uniprot_by_protein, protein_id, Int[]), kept;
                sequence = sequence, details = details,
                pdb_binding_scope = pdb_binding_scope)
            aggregated === nothing || push!(table, aggregated)
        end
    end

    sort!(table, [:protein_disprot_id, :protein_id, :state, :entry_id])
    sort!(pdb_log, [:protein_disprot_id, :protein_id, :PDB])
    (table = table, pdb_log = pdb_log)
end

"""
    _AGGREGATED_LABELS_COLUMN_DEFINITIONS

Data dictionary of the table returned by `build_aggregated_labels_table`.
Vector columns are written as `[v1,v2,...]` with one value per residue of the
UniProt sequence (`NaN` = not covered).
"""
const _AGGREGATED_LABELS_COLUMN_DEFINITIONS = [
    "protein_disprot_id" => "DisProt identifier of the dataset protein (key shared with the other derived CSVs)",
    "protein_id" => "UniProt accession of the dataset protein",
    _DATASET_ENTRY_COLUMN_DEFINITIONS...,
    "sequence" => "sequence of the entry (UniProt sequence; with the mutations of `details` for a `mutation` entry)",
    "n_pdb" => "number of PDB entries used for the entry (filters passed, duplicates removed, at least one observed residue)",
    "pdb_ids" => "PDB entries used (`;`-separated)",
    "has_uniprot" => "`true` when the protein has UniProt binding sites on disordered residues",
    "disprot" => "DisProt residue labels (`0`/`1`/`2`)",
    "uniprot" => "UniProt track: `2` in a binding site, `0` elsewhere, `NaN` if no UniProt annotation (and on mutated residues of a `mutation` entry)",
    "pdb_N" => "number of used PDB entries where the residue is observed",
    "Label_PDB" => "`0` ordered, `1 + p_pdb` on DisProt binding residues (all disordered residues with `--pdb_binding_scope disorder`), `1` on the other disordered residues; residues observed in at least one used PDB",
    "Label_PDB_disorder" => "`0`/`1` DisProt disorder on residues observed in at least one used PDB",
    "Label_PDB_binding" => "`p_pdb` on DisProt binding residues (all disordered residues with `--pdb_binding_scope disorder`) observed in at least one used PDB: fraction of the `pdb_N` used PDB entries where the residue contacts a heteromeric partner chain; `NaN` elsewhere",
    "Label_Uniprot" => "`0` ordered, `1` disordered, `2` disordered in a UniProt binding site; `NaN` if no UniProt annotation",
    "Label_Uniprot_disorder" => "`0`/`1` DisProt disorder; `NaN` if no UniProt annotation",
    "Label_Uniprot_binding" => "`0`/`1` UniProt binding site on disordered residues; `NaN` if no UniProt annotation"
]
