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
# set giving an `mutation` entry (`<protein_id>_mutation_<n>`,
# sequence with the mutations, `details` = `L27P;A30G`) analysed by the next
# scripts as a protein of its own.
# PDB entries below the identity filter are mutations as well,
# carrying every variant of the construct: those carrying exactly the same
# ones share an entry, which must observe at least one DisProt binding
# residue. `variant_region` says where the variants sit, `observed_positions`
# which positions the structures cover and `identity_to_canonical` how far
# they are from UniProt there.
# Redundant entries are removed per entry: two used PDB entries are duplicates
# when their contacts on the DisProt binding residues (label 2) are exactly the
# same positions; only the entry with the most observed residues, then the best
# resolution, is kept. Different contacts: both are kept.
# Per-source binding labels in [0, 1] are written here (PDB and UniProt give no
# disorder information); combined final labels are computed later.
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
    _source_binding(in_idr, covered, score)::Vector{Float64}

Binding label of a source in `[0, 1]`: `score[p]` (binding strength given by
the source) on the DisProt disordered residues (`in_idr`) `covered` by the
source, `NaN` elsewhere. PDB and UniProt give no disorder information (their
disorder would only copy DisProt): only their binding label is kept.
"""
function _source_binding(
        in_idr::AbstractVector{Bool},
        covered::AbstractVector{Bool},
        score::AbstractVector{Float64}
)::Vector{Float64}
    [in_idr[p] && covered[p] ? score[p] : NaN for p in eachindex(in_idr)]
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
        state = String[], details = Union{Missing, String}[],
        variant_region = Union{Missing, String}[],
        observed_positions = Union{Missing, String}[],
        identity_to_canonical = Union{Missing, Float64}[], sequence = String[],
        n_pdb = Int[],
        pdb_ids = String[], has_uniprot = Bool[], disprot = String[], uniprot = String[],
        pdb_N = String[], Label_PDB_binding = String[], Label_Uniprot_binding = String[])
end

"""
    _protein_aggregated_labels_row(protein_disprot_id, protein_id, residue_labels,
        uniprot_positions, pdb_rows; sequence, details = missing,
        pdb_binding_scope = :binding, entry_id = nothing, state = nothing,
        observed_positions = missing)

Aggregate one entry of a protein. `pdb_rows` are the contacts-table rows of the
PDB entries kept for this entry; `details` its mutations (`missing`: canonical
entry). `entry_id` and `state` default to the canonical entry or to the first
mutation of the protein; `observed_positions` are the UniProt
positions its structures cover. Mismatched residues are not counted, except the mutations of the entry;
UniProt binding sites give no vote on mutated residues. The PDB binding vote is given on DisProt binding
residues (`pdb_binding_scope = :binding`, label `2`) or on all DisProt
disordered residues (`:disorder`, labels `1`/`2`); other disordered residues
get no `Label_PDB_binding`. Returns `nothing` when no PDB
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
        pdb_binding_scope::Symbol = :binding,
        entry_id::Union{Nothing, AbstractString} = nothing,
        state::Union{Nothing, AbstractString} = nothing,
        observed_positions::Union{Missing, AbstractString} = missing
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
    # PDB binding vote only on the residues of the scope.
    pdb_binding = _source_binding(in_idr, (pdb_n .> 0) .& in_scope,
        [isnan(p) ? 0.0 : p for p in pdb_p])
    uniprot_binding = _source_binding(in_idr,
        [has_uniprot && !isnan(u) for u in uniprot], [Float64(u == 2.0) for u in uniprot])

    is_mutation = !ismissing(details)
    (protein_disprot_id = String(protein_disprot_id), protein_id = String(protein_id),
        entry_id = entry_id !== nothing ? String(entry_id) :
                   is_mutation ? _mutation_entry_id(protein_id, 1) :
                   String(protein_id),
        state = state !== nothing ? String(state) :
                is_mutation ? ENTRY_STATE_MUTATION : ENTRY_STATE_CANONICAL,
        details = is_mutation ? String(details) : missing,
        variant_region = _variant_region(details, residue_labels),
        observed_positions = ismissing(observed_positions) ? missing :
                             String(observed_positions),
        identity_to_canonical = _variant_identity(details, observed_positions),
        sequence = is_mutation ? _apply_mutations(uppercase(sequence), details) :
                   uppercase(sequence),
        n_pdb = length(used_pdbs), pdb_ids = join(sort!(used_pdbs), ";"),
        has_uniprot = has_uniprot, disprot = _format_label_vector(disprot),
        uniprot = _format_label_vector(uniprot),
        pdb_N = _format_label_vector(Float64.(pdb_n)),
        Label_PDB_binding = _format_label_vector(pdb_binding),
        Label_Uniprot_binding = _format_label_vector(uniprot_binding))
end

"""
    build_aggregated_labels_table(dataset, uniprot_binding_sites, pdb_contacts;
        max_resolution = PDB_LABEL_MAX_RESOLUTION, keep_no_resolution = true,
        keep_no_info = true, keep_pdb_without_partner = false,
        min_identity = PDB_CONTACT_MIN_MAPPING_IDENTITY,
        binding_flank = BINDING_REGION_FLANK, remove_duplicates = true,
        pdb_binding_scope = :binding, group_mutations = true,
        structure_quality = nothing, quality_drop_reasons = (),
        quality_accept_not_evaluable = false, mutation_min_binding_residues = 1)

Aggregate DisProt labels, UniProt binding sites (`build_uniprot_binding_sites_table`)
and PDB contacts (`build_pdb_contacts_table`) into one row per entry: the
`canonical` entry of a DisProt protein and one `mutation` entry
per set of mutations seen in its PDB structures.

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
mismatched residues are not counted.

With `structure_quality` (`structure_quality_lookup` of the table of
20_structure_quality.jl), the verdict of that script decides whether a PDB
entry is kept (`low_quality_bfactor`, `low_quality_qscore`,
`quality_not_evaluable` in the log) in place of the `max_resolution` filter,
for every entry the table covers. A structure the review did not judge for
want of ordered residues (`QUALITY_NO_ORDER_REASONS`) is kept;
`quality_drop_reasons = QUALITY_NO_ORDER_REASONS` drops those instead, and
`quality_accept_not_evaluable` keeps every structure the review could not
judge, whatever the reason.

With `group_mutations`, PDB entries below
`min_identity` (that pass the other filters) are not discarded at once: they
are mutations carrying every variant of the construct
(`_normalize_details`), structures carrying exactly the same ones sharing an
entry, and each entry must observe at least
`mutation_min_binding_residues` DisProt binding residues. Every mutations
mutation of a protein is numbered by its first variant
(`<protein_id>_mutation_<n>`) and carries the positions its structures
cover (`observed_positions`). With `remove_duplicates`, PDB entries of
the same entry with exactly the same contacts on DisProt binding residues are
counted once (`_remove_duplicate_pdbs`): the one with the most observed
residues, then the best resolution.
PDB contacts are only counted on DisProt binding residues (label `2`;
`pdb_binding_scope = :binding`, default) or on all DisProt disordered residues
(`:disorder`, labels `1`/`2`).

Only entries with at least one used PDB entry are returned. Returns
`(table, pdb_log)` where `pdb_log` gives, for every contacts row, the entry it
goes to (`entry_id`, empty when filtered before), whether it was used and why
(`used`, `status:<status>`, `low_quality` (resolution filter),
`low_quality_bfactor` / `low_quality_qscore` / `quality_not_evaluable`
(verdict of 20_structure_quality.jl), `low_identity` (below
`min_identity`, `group_mutations` disabled or no variant to group on),
`mutation_no_binding_coverage` (construct observing too few binding
residues), `ambiguous_mutation` (two residues
observed at one mutated position), `no_resolved_position`, `duplicate`), with
`duplicate_of` the kept entry for duplicates.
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
        pdb_binding_scope::Symbol = :binding,
        group_mutations::Bool = true,
        structure_quality::Union{Nothing, AbstractDict} = nothing,
        quality_drop_reasons = (),
        quality_accept_not_evaluable::Bool = false,
        mutation_min_binding_residues::Integer = 1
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
        # Groups are keyed by their variants ("" for the canonical entry): only
        # the structures carrying exactly the same ones share an entry. The
        # entry identifiers are given once the groups are known (numbered).
        groups = Dict{String, Any}()
        add_to_group!(key, state, details, row) = push!(
            get!(groups, key, (state = state, details = details, rows = DataFrameRow[])).rows,
            row)
        mutation_candidates = Tuple{Int, DataFrameRow}[] # (pdb_log row, contacts row)
        log_start = nrow(pdb_log) + 1
        for row in eachrow(protein_rows)
            mutations = _binding_region_mutations(row.mutations, protected)
            positions = [m[2] for m in mutations]
            low_identity = ismissing(row.identity) || isnan(row.identity) ||
                           row.identity < min_identity
            # Quality: the verdict of 20_structure_quality.jl when the entry is
            # in `structure_quality`, the resolution filter otherwise.
            quality_reason = _pdb_quality_reason(row, structure_quality;
                max_resolution = max_resolution, keep_no_resolution = keep_no_resolution,
                keep_no_info = keep_no_info, drop_reasons = quality_drop_reasons,
                accept_not_evaluable = quality_accept_not_evaluable)
            reason = if !(row.status in usable_statuses)
                "status:$(row.status)"
            elseif quality_reason !== nothing
                quality_reason
            elseif low_identity &&
                   !(group_mutations && !ismissing(row.identity) &&
                     !isnan(row.identity))
                "low_identity"
            elseif low_identity
                all_positions = [m[2] for m in _parse_mutations(row.mutations)]
                !allunique(all_positions) ? "ambiguous_mutation" :
                ismissing(row.resolved_positions) ? "no_resolved_position" :
                "mutation_candidate"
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
            # Group key, replaced by the entry identifier once numbered.
            key = reason != "used" ? missing : coalesce(details, "")
            push!(pdb_log,
                (protein_disprot_id, protein_id, key, String(row.PDB),
                    reason == "used", reason, missing))
            if reason == "used"
                add_to_group!(key,
                    ismissing(details) ? ENTRY_STATE_CANONICAL : ENTRY_STATE_MUTATION,
                    details, row)
            elseif reason == "mutation_candidate"
                push!(mutation_candidates, (nrow(pdb_log), row))
            end
        end

        # PDB entries below the identity filter: an mutation
        # carrying every variant of the construct, structures carrying exactly
        # the same ones sharing an entry. The construct must be aligned on the
        # DisProt binding region.
        if !isempty(mutation_candidates)
            by_variants = Dict{String, Vector{Int}}()
            for (index, (_, row)) in enumerate(mutation_candidates)
                details = _normalize_details(row.mutations)
                # Without a variant to tell it apart, the construct stays out.
                ismissing(details) && continue
                push!(get!(by_variants, String(details), Int[]), index)
            end
            for details in sort!(collect(keys(by_variants)))
                members = by_variants[details]
                covered = Int[]
                for m in members
                    append!(covered,
                        _parse_residue_ranges(mutation_candidates[m][2].resolved_positions))
                end
                if !_covers_binding(covered, labels;
                    min_residues = mutation_min_binding_residues)
                    for m in members
                        pdb_log.reason[mutation_candidates[m][1]] = "mutation_no_binding_coverage"
                    end
                    continue
                end
                for m in members
                    log_index, row = mutation_candidates[m]
                    pdb_log.used[log_index] = true
                    pdb_log.reason[log_index] = "used"
                    pdb_log.entry_id[log_index] = details
                    add_to_group!(details, ENTRY_STATE_MUTATION, details, row)
                end
            end
        end
        for log_index in log_start:nrow(pdb_log)
            pdb_log.reason[log_index] == "mutation_candidate" &&
                (pdb_log.reason[log_index] = "low_identity")
        end

        # Number the mutations of the protein by their first
        # variant, so that the numbering does not depend on the order of the
        # contacts table.
        entry_ids = Dict{String, String}("" => String(protein_id))
        for (n, key) in enumerate(sort!([k for k in keys(groups) if !isempty(k)];
            by = k -> (minimum(v.position for v in _parse_variants(k)), k)))
            entry_ids[key] = _mutation_entry_id(protein_id, n)
        end

        for key in sort!(collect(keys(groups)); by = k -> (!isempty(k), entry_ids[k]))
            group = groups[key]
            kept, details = group.rows, group.details
            mutated = Set(_mutated_positions(details))
            if remove_duplicates && length(kept) > 1
                kept, duplicate_of = _remove_duplicate_pdbs(kept, labels; mutated = mutated)
                for log_index in log_start:nrow(pdb_log)
                    kept_pdb = get(duplicate_of, pdb_log.PDB[log_index], nothing)
                    (kept_pdb === nothing || !pdb_log.used[log_index]) && continue
                    isequal(pdb_log.entry_id[log_index], key) || continue
                    pdb_log.used[log_index] = false
                    pdb_log.reason[log_index] = "duplicate"
                    pdb_log.duplicate_of[log_index] = kept_pdb
                end
            end
            # Positions the structures of the entry cover (mutations only).
            observed = isempty(key) ? missing :
                       _merge_position_ranges((row.resolved_positions for row in kept)...)
            aggregated = _protein_aggregated_labels_row(protein_disprot_id, protein_id,
                labels, get(uniprot_by_protein, protein_id, Int[]), kept;
                sequence = sequence, details = details,
                pdb_binding_scope = pdb_binding_scope, entry_id = entry_ids[key],
                state = group.state, observed_positions = observed)
            aggregated === nothing || push!(table, aggregated)
        end

        # The log holds the group keys: replace them by the entry identifiers.
        for log_index in log_start:nrow(pdb_log)
            key = pdb_log.entry_id[log_index]
            ismissing(key) && continue
            pdb_log.entry_id[log_index] = get(entry_ids, key, key)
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
    _OBSERVED_POSITIONS_COLUMN_DEFINITION,
    _IDENTITY_TO_CANONICAL_COLUMN_DEFINITION,
    "sequence" => "sequence of the entry (UniProt sequence; with the variants of `details` for an `mutation`)",
    "n_pdb" => "number of PDB entries used for the entry (filters passed, duplicates removed, at least one observed residue)",
    "pdb_ids" => "PDB entries used (`;`-separated)",
    "has_uniprot" => "`true` when the protein has UniProt binding sites on disordered residues",
    "disprot" => "DisProt residue labels (`0`/`1`/`2`)",
    "uniprot" => "UniProt track: `2` in a binding site, `0` elsewhere, `NaN` if no UniProt annotation (and on the variant residues of an `mutation`)",
    "pdb_N" => "number of used PDB entries where the residue is observed",
    "Label_PDB_binding" => "`p_pdb` in `[0, 1]` on DisProt binding residues (all disordered residues with `--pdb_binding_scope disorder`) observed in at least one used PDB: fraction of the `pdb_N` used PDB entries where the residue contacts a heteromeric partner chain; `NaN` elsewhere",
    "Label_Uniprot_binding" => "`0`/`1` UniProt binding site on DisProt disordered residues; `NaN` if no UniProt annotation (and on ordered residues)"
]
