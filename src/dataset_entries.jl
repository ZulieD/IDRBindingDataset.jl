using DataFrames

# ---------------------------------------------------------------------------
# Dataset entries: the canonical protein, its mutants and its orthologues.
#
# 20_aggregated_labels.jl groups the PDB entries of a protein by the mutations
# they carry on the DisProt binding region ± `BINDING_REGION_FLANK` residues:
# PDB entries without such mutation give the `canonical` entry (UniProt
# sequence), each distinct set of mutations a `mutation` entry whose sequence
# carries the mutations (`details`, e.g. `L27P;A30G`).
# 22_chemical_shift_labels.jl does the same with the BMRB entities (variants on
# the binding region ± flank, indels included, e.g. `L40del`, `40_41insGG`)
# and adds the entries found only by NMR.
# Structures and BMRB entities below the identity filter (< 95 % identical to
# UniProt) are not discarded at once: those identical to each other on every
# UniProt position they both cover (at least `ORTHOLOGUE_MIN_OVERLAP`
# positions; no variant accepted between them) form an
# `orthologue` entry (`<protein_id>_orthologue_<n>`; `details` = all their
# variants against UniProt, `observed_positions` = UniProt positions covered).
# PDB orthologues are made by 20_aggregated_labels.jl; a BMRB orthologue needs
# a free and a bound list identical to each other (22_chemical_shift_labels.jl)
# and joins a PDB orthologue entry when identical to it on their overlap.
# Every entry is analysed as a protein
# of its own by the next scripts (chemical shifts, SLiMs, final labels), keyed
# by `entry_id`; per-residue vectors always follow the UniProt numbering.
# A table without `entry_id` / `state` / `details` columns (the original
# dataset) holds canonical entries only, with `entry_id = protein_id`.
# ---------------------------------------------------------------------------

"Value of `state` for the entry of the UniProt sequence."
const ENTRY_STATE_CANONICAL = "canonical"
"Value of `state` for an entry carrying variants seen in PDB or BMRB structures."
const ENTRY_STATE_MUTATION = "mutation"
"""
Value of `state` for an entry whose sequence fails the identity filter against
UniProt but is identical (100 % on the overlap) between its PDB structures and
its free and bound BMRB lists (see `_orthologue_signature`).
"""
const ENTRY_STATE_ORTHOLOGUE = "orthologue"
"""
Minimum number of UniProt positions two constructs must both cover to be
compared (and grouped) as orthologues: without overlap, "identical on the
overlap" would hold for any two constructs.
"""
const ORTHOLOGUE_MIN_OVERLAP = 5
"States of the entries built from variants (`details`) of the canonical sequence."
const ENTRY_VARIANT_STATES = (ENTRY_STATE_MUTATION, ENTRY_STATE_ORTHOLOGUE)

function _has_value(row, column::Symbol)
    hasproperty(row, column) &&
        !ismissing(row[column]) &&
        !isempty(strip(string(row[column])))
end

"""
    _entry_id(row)::String

`entry_id` of a table row; `protein_id` when the table has no (or an empty)
`entry_id` (canonical entry).
"""
_entry_id(row)::String = _has_value(row, :entry_id) ? String(row.entry_id) :
                         String(row.protein_id)

"""
    _entry_state(row)::String

`state` (`canonical`, `mutation` or `orthologue`) of a dataset-entries row; `canonical` when
the table has no `state` column. Only for dataset-entries rows: the BMRB tables
use `state` for the free/bound state.
"""
_entry_state(row)::String = _has_value(row, :state) ? String(row.state) :
                            ENTRY_STATE_CANONICAL

"""
    _entry_details(row)::Union{Missing, String}

Mutations of a dataset-entries row (`"L27P;A30G"`), `missing` for a canonical
entry.
"""
_entry_details(row)::Union{Missing, String} = _has_value(row, :details) ?
                                              String(row.details) : missing

"""
    _entry_columns(row)

`(entry_id, state, details)` of a dataset-entries row.
"""
function _entry_columns(row)
    (entry_id = _entry_id(row), state = _entry_state(row),
        details = _entry_details(row))
end

"""
    _mutation_entry_id(protein_id, details)::String

Identifier of a mutation entry: `"P12345_L27P_A30G"` for `details = "L27P;A30G"`.
"""
_mutation_entry_id(protein_id::AbstractString, details::AbstractString)::String = string(
    protein_id, "_", replace(details, ";" => "_"))

"""
    _orthologue_entry_id(protein_id, n)::String

Identifier of the `n`-th orthologue entry of a protein: `"P12345_orthologue_1"`.
"""
_orthologue_entry_id(protein_id::AbstractString, n::Integer)::String = string(
    protein_id, "_orthologue_", n)

# Variants of an entry (`details`, `;`-separated, sorted by position), on the
# UniProt numbering (HGVS-like protein notation):
#   substitution `L37A`, deletion `L40del`, insertion `40_41insGG` (residues
#   inserted between UniProt positions 40 and 41).
const _SUBSTITUTION_PATTERN = r"^([A-Z])(\d+)([A-Z])$"
const _DELETION_PATTERN = r"^([A-Z])(\d+)del$"
const _INSERTION_PATTERN = r"^(\d+)_(\d+)ins([A-Z]+)$"

"""
    _parse_variants(details)

Parse `details` (`"L37A;L40del;40_41insGG"`) into named tuples
`(kind, position, reference, observed)`: `kind` is `:substitution`,
`:deletion` or `:insertion` (inserted after `position`); `observed` is the new
residue(s) (`""` for a deletion). Empty for `missing`. Throws an
`ArgumentError` on an unknown item.
"""
function _parse_variants(details)
    variants = @NamedTuple{kind::Symbol, position::Int, reference::Char,
        observed::String}[]
    (ismissing(details) || isempty(strip(details))) && return variants
    for item in split(strip(details), ";"; keepempty = false)
        item = strip(item)
        if (m = match(_SUBSTITUTION_PATTERN, item)) !== nothing
            push!(variants,
                (kind = :substitution, position = parse(Int, something(m[2])),
                    reference = only(something(m[1])), observed = String(something(m[3]))))
        elseif (m = match(_DELETION_PATTERN, item)) !== nothing
            push!(variants,
                (kind = :deletion, position = parse(Int, something(m[2])),
                    reference = only(something(m[1])), observed = ""))
        elseif (m = match(_INSERTION_PATTERN, item)) !== nothing
            push!(variants,
                (kind = :insertion, position = parse(Int, something(m[1])),
                    reference = ' ', observed = String(something(m[3]))))
        else
            throw(ArgumentError("Unknown variant $(repr(item)) (expected L37A, L40del or 40_41insGG)."))
        end
    end
    variants
end

"""
    _format_variant(variant)::String

`L37A`, `L40del` or `40_41insGG` (see `_parse_variants`).
"""
_format_variant(v)::String = v.kind == :substitution ?
                             "$(v.reference)$(v.position)$(v.observed)" :
                             v.kind == :deletion ? "$(v.reference)$(v.position)del" :
                             "$(v.position)_$(v.position + 1)ins$(v.observed)"

"""
    _format_variants(variants)::Union{Missing, String}

`;`-separated variants sorted by position (insertions after the residue they
follow); `missing` when empty.
"""
function _format_variants(variants)::Union{Missing, String}
    isempty(variants) && return missing
    join(
        _format_variant.(sort(collect(variants);
            by = v -> (v.position, v.kind == :insertion, v.observed))),
        ";")
end

"""
    _mutated_positions(details)::Vector{Int}

UniProt positions touched by the variants of an entry: substituted and deleted
residues, and both residues around an insertion (`"L37A;40_41insG"` ->
`[37, 40, 41]`); empty for a canonical entry (`missing`).
"""
function _mutated_positions(details)::Vector{Int}
    positions = Int[]
    for v in _parse_variants(details)
        v.kind == :insertion ? append!(positions, (v.position, v.position + 1)) :
        push!(positions, v.position)
    end
    sort!(unique!(positions))
end

"""
    _apply_mutations(sequence, details)::String

`sequence` with the variants of `details` (substitutions, deletions,
insertions: the length changes with indels). Throws an `ArgumentError` when a
reference residue does not match `sequence`.
"""
function _apply_mutations(sequence::AbstractString, details)::String
    residues = collect(sequence)
    pieces = string.(residues)
    prefix = ""                       # insertion before the first residue
    for v in _parse_variants(details)
        if v.kind == :insertion
            0 <= v.position <= length(residues) ||
                throw(ArgumentError("Insertion $(_format_variant(v)) outside the sequence."))
            v.position == 0 ? (prefix *= v.observed) :
            (pieces[v.position] *= v.observed)
            continue
        end
        1 <= v.position <= length(residues) && residues[v.position] == v.reference ||
            throw(ArgumentError("Mutation $(_format_variant(v)) does not match the sequence."))
        pieces[v.position] = v.kind == :deletion ?
                             chopprefix(pieces[v.position], string(v.reference)) :
                             v.observed *
                             chopprefix(pieces[v.position], string(v.reference))
    end
    prefix * join(pieces)
end

"""
    _apply_substitutions(sequence, details)::String

`sequence` with the substitutions of `details` only (indels ignored): the
sequence of the entry on the UniProt numbering.
"""
function _apply_substitutions(sequence::AbstractString, details)::String
    substitutions = [_format_variant(v)
                     for v in _parse_variants(details) if v.kind == :substitution]
    _apply_mutations(sequence, isempty(substitutions) ? missing : join(substitutions, ";"))
end

# ---------------------------------------------------------------------------
# Orthologue signatures: the residues a structure or a BMRB entity shows on the
# UniProt numbering, to test "100 % identical on the overlap".
# ---------------------------------------------------------------------------

"""
    _OrthologueSignature

Residues of a construct on the UniProt numbering: `residues` (UniProt position
=> observed residue, on every covered position), `deleted` (UniProt positions
missing inside the aligned region), `inserted` (UniProt position => residues
inserted after it) and `knows_insertions` (`false` for PDB structures: SIFTS
does not map inserted residues, so a PDB never contradicts an insertion).
"""
const _OrthologueSignature = @NamedTuple{residues::Dict{Int, Char}, deleted::Set{Int},
    inserted::Dict{Int, String}, knows_insertions::Bool}

"""
    _orthologue_signature(sequence, positions; details = missing,
        knows_insertions = true)

Signature of a construct covering the UniProt `positions`, carrying the
variants `details` against the UniProt `sequence` (substitutions give the
observed residue; deletions and insertions are kept as such).
"""
function _orthologue_signature(sequence::AbstractString, positions;
        details = missing, knows_insertions::Bool = true)::_OrthologueSignature
    residues = collect(uppercase(sequence))
    n = length(residues)
    signature = (
        residues = Dict{Int, Char}(p => residues[p]
        for p in positions if 1 <= p <= n),
        deleted = Set{Int}(), inserted = Dict{Int, String}(),
        knows_insertions = knows_insertions)
    for v in _parse_variants(details)
        if v.kind == :substitution
            signature.residues[v.position] = only(v.observed)
        elseif v.kind == :deletion
            delete!(signature.residues, v.position)
            push!(signature.deleted, v.position)
        else
            signature.inserted[v.position] = v.observed
        end
    end
    signature
end

"""
    _orthologue_compatible(a, b; min_overlap = ORTHOLOGUE_MIN_OVERLAP)::Bool

`true` when two signatures cover at least `min_overlap` common UniProt positions
and are identical on every position they both cover (same residue, no deletion
on one where the other has a residue, same insertions between positions both
cover when both know insertions). Positions covered by only one of them are
not compared (constructs of different lengths, tags).
"""
function _orthologue_compatible(a::_OrthologueSignature, b::_OrthologueSignature;
        min_overlap::Integer = ORTHOLOGUE_MIN_OVERLAP)::Bool
    count(p -> haskey(b.residues, p), keys(a.residues)) >= min_overlap || return false
    for (p, residue) in a.residues
        other = get(b.residues, p, nothing)
        other === nothing || other == residue || return false
    end
    any(p -> haskey(b.residues, p), a.deleted) && return false
    any(p -> haskey(a.residues, p), b.deleted) && return false
    if a.knows_insertions && b.knows_insertions
        for (x, y) in ((a, b), (b, a)), p in union(keys(x.inserted), keys(y.inserted))

            covered = (haskey(x.residues, p) || p in x.deleted) &&
                      (haskey(y.residues, p + 1) || (p + 1) in y.deleted) &&
                      (haskey(y.residues, p) || p in y.deleted) &&
                      (haskey(x.residues, p + 1) || (p + 1) in x.deleted)
            covered && get(x.inserted, p, "") != get(y.inserted, p, "") && return false
        end
    end
    true
end

"""
    _orthologue_merge(a, b)::_OrthologueSignature

Union of two compatible signatures (see `_orthologue_compatible`).
"""
function _orthologue_merge(a::_OrthologueSignature,
        b::_OrthologueSignature)::_OrthologueSignature
    (residues = merge(a.residues, b.residues), deleted = union(a.deleted, b.deleted),
        inserted = merge(a.inserted, b.inserted),
        knows_insertions = a.knows_insertions || b.knows_insertions)
end

"""
    _orthologue_details(sequence, signature)::Union{Missing, String}

Variants of a signature against the UniProt `sequence` (`_format_variants`):
every substitution, deletion and insertion.
"""
function _orthologue_details(sequence::AbstractString,
        signature::_OrthologueSignature)::Union{Missing, String}
    residues = collect(uppercase(sequence))
    variants = _parse_variants(missing)
    for (p, residue) in signature.residues
        residue == residues[p] ||
            push!(variants,
                (kind = :substitution, position = p, reference = residues[p],
                    observed = string(residue)))
    end
    for p in signature.deleted
        push!(variants, (kind = :deletion, position = p, reference = residues[p],
            observed = ""))
    end
    for (p, inserted) in signature.inserted
        push!(variants, (kind = :insertion, position = p, reference = ' ',
            observed = inserted))
    end
    _format_variants(variants)
end

"""
    _orthologue_observed_positions(signature)::Union{Missing, String}

UniProt positions covered by a signature (residues and deletions), as ranges.
"""
function _orthologue_observed_positions(signature::_OrthologueSignature)
    _format_position_ranges(
        sort!(collect(union(keys(signature.residues), signature.deleted))))
end

"""
    _orthologue_identity(details, observed_positions)::Union{Missing, Float64}

Identity of an orthologue entry to the canonical (UniProt) sequence on the
positions it covers: `(n - v) / n` with `n` the covered UniProt positions
(`observed_positions`) and `v` its substitutions (including to `X`) and
deletions on them (`details`; insertions are not counted). `missing` without
`observed_positions` (canonical and mutation entries). Rounded to 3 digits.
"""
function _orthologue_identity(details, observed_positions)::Union{Missing, Float64}
    (ismissing(observed_positions) || isempty(strip(string(observed_positions)))) &&
        return missing
    observed = Set(_parse_residue_ranges(string(observed_positions)))
    isempty(observed) && return missing
    different = count(v -> v.kind != :insertion && v.position in observed,
        _parse_variants(details))
    round((length(observed) - different) / length(observed); digits = 3)
end

"""
    _covers_binding(signature, residue_labels; min_residues = 1)::Bool

`true` when the signature covers at least `min_residues` DisProt binding
residues (label `2`): an orthologue must be aligned on the binding region.
"""
function _covers_binding(signature::_OrthologueSignature,
        residue_labels::AbstractVector{<:Integer}; min_residues::Integer = 1)::Bool
    count(
        p -> 1 <= p <= length(residue_labels) &&
             residue_labels[p] == _RESIDUE_LABEL_BINDING,
        keys(signature.residues)) >= min_residues
end

"""
    _group_orthologues(signatures; min_overlap = ORTHOLOGUE_MIN_OVERLAP)

Greedy grouping of signatures identical on their overlap
(`_orthologue_compatible`): visited in order, each joins the first group whose
merged signature is compatible with it (the group signature becomes the
union), otherwise starts a new group. Returns `(groups, merged)`: the indices
of each group and its merged signature.
"""
function _group_orthologues(signatures::AbstractVector;
        min_overlap::Integer = ORTHOLOGUE_MIN_OVERLAP)
    groups = Vector{Vector{Int}}()
    merged = _OrthologueSignature[]
    for (index, signature) in enumerate(signatures)
        group = findfirst(m -> _orthologue_compatible(m, signature; min_overlap), merged)
        if group === nothing
            push!(groups, [index])
            push!(merged, signature)
        else
            push!(groups[group], index)
            merged[group] = _orthologue_merge(merged[group], signature)
        end
    end
    (groups = groups, merged = merged)
end

"""
    build_dataset_entries(dataset, tables...)

Dataset entries for the scripts after 20_aggregated_labels.jl. Starts from
`dataset`: the final dataset (every protein becomes a `canonical` entry,
`entry_id = protein_id`) or an entries table (kept as is). Adds one `mutation`
entry for each `mutation` row of `tables` (with `protein_id`, `entry_id`,
`state`, `details`) not yet present: same DisProt labels and dataset columns
as the canonical entry, `sequence` carrying the variants of `details`
(`_apply_mutations`; indels change its length, the per-residue vectors keep
the UniProt numbering). `orthologue` rows are added the same way, with their
`observed_positions`; an orthologue entry already present is updated from a
later table (22_chemical_shift_labels.jl merges BMRB variants into a PDB
orthologue entry). `identity_to_canonical` (`_orthologue_identity`) gives the
identity of each orthologue entry to the UniProt sequence on its covered
positions. The columns `entry_id`, `state`, `details`, `observed_positions` and
`identity_to_canonical` follow `protein_id`.
"""
function build_dataset_entries(dataset::AbstractDataFrame, tables::AbstractDataFrame...)::DataFrame
    _require_columns(dataset, [:protein_id, :protein_disprot_id, :sequence], "dataset")
    entries = DataFrame(dataset)
    if !("entry_id" in names(entries))
        entries = select(entries, Not(intersect(names(entries), ["state", "details"])))
        entries.entry_id = String.(entries.protein_id)
        entries.state = fill(ENTRY_STATE_CANONICAL, nrow(entries))
        entries.details = Vector{Union{Missing, String}}(missing, nrow(entries))
    else
        entries = copy(entries)
        entries.entry_id = String.(entries.entry_id)
        entries.state = [_entry_state(row) for row in eachrow(entries)]
        entries.details = Vector{Union{Missing, String}}(
            [_entry_details(row) for row in eachrow(entries)])
    end
    entries.sequence = Vector{Union{Missing, String}}(entries.sequence)
    entries.observed_positions = "observed_positions" in names(entries) ?
                                 Vector{Union{Missing, String}}([ismissing(x) ? missing :
                                                                 string(x)
                                                                 for x in entries.observed_positions]) :
                                 Vector{Union{Missing, String}}(missing, nrow(entries))

    canonical_row = Dict(String(row.protein_id) => index
    for (index, row) in enumerate(eachrow(entries))
    if row.state == ENTRY_STATE_CANONICAL)
    existing = Set(entries.entry_id)
    for table in tables
        _require_columns(table, [:protein_id, :entry_id, :state, :details], "entry table")
        for mutant in eachrow(table)
            state = String(mutant.state)
            state in ENTRY_VARIANT_STATES || continue
            entry_id = String(mutant.entry_id)
            index = get(canonical_row, String(mutant.protein_id), nothing)
            index === nothing && continue
            observed = state == ENTRY_STATE_ORTHOLOGUE &&
                       _has_value(mutant, :observed_positions) ?
                       String(mutant.observed_positions) : missing
            details = ismissing(mutant.details) ? missing : String(mutant.details)
            sequence = _apply_mutations(uppercase(string(entries.sequence[index])), details)
            if entry_id in existing
                # An orthologue entry grows when a later source joins it.
                state == ENTRY_STATE_ORTHOLOGUE || continue
                row = findfirst(==(entry_id), entries.entry_id)
                entries.details[row] = details
                entries.sequence[row] = sequence
                entries.observed_positions[row] = observed
                continue
            end
            entry = entries[[index], :]
            entry.entry_id[1] = entry_id
            entry.state[1] = state
            entry.details[1] = details
            entry.sequence[1] = sequence
            entry.observed_positions[1] = observed
            append!(entries, entry)
            push!(existing, entry_id)
        end
    end

    entries.identity_to_canonical = Union{Missing, Float64}[_orthologue_identity(
                                                                row.details,
                                                                row.observed_positions)
                                                            for row in eachrow(entries)]
    first_columns = ["protein_disprot_id", "protein_id", "entry_id", "state", "details",
        "observed_positions", "identity_to_canonical"]
    select!(entries, intersect(first_columns, names(entries)), :)
    sort!(entries, [:protein_disprot_id, :protein_id, :state, :entry_id])
end

"""
    _DATASET_ENTRY_COLUMN_DEFINITIONS

Definitions of the entry columns added to the derived tables.
"""
const _DATASET_ENTRY_COLUMN_DEFINITIONS = [
    "entry_id" => "entry analysed: `protein_id` for the canonical entry (UniProt sequence), `<protein_id>_<variants>` (e.g. `P12345_L27P_A30G`) for a mutation entry, `<protein_id>_orthologue_<n>` for an orthologue entry",
    "state" => "`canonical` (UniProt sequence), `mutation` (sequence carrying variants seen in PDB structures or BMRB entities on the DisProt binding region ± `BINDING_REGION_FLANK` residues) or `orthologue` (PDB structures / BMRB entities below the identity filter, identical to each other on every UniProt position they both cover; a BMRB orthologue needs at least one free list)",
    "details" => "variants of the entry on the UniProt numbering (`;`-separated, sorted by position): substitution `L27P`, deletion `L40del`, insertion `40_41insGG`; empty for `canonical`; all the variants of the construct for `orthologue`"
]

"""
    _OBSERVED_POSITIONS_COLUMN_DEFINITION

Definition of the `observed_positions` column (orthologue entries).
"""
const _OBSERVED_POSITIONS_COLUMN_DEFINITION = "observed_positions" => "`orthologue` entries: UniProt positions covered by their PDB structures / BMRB entities (ranges); empty otherwise"

"""
    _IDENTITY_TO_CANONICAL_COLUMN_DEFINITION

Definition of the `identity_to_canonical` column (orthologue entries).
"""
const _IDENTITY_TO_CANONICAL_COLUMN_DEFINITION = "identity_to_canonical" => "`orthologue` entries: identity to the UniProt sequence on `observed_positions`, `(n - v) / n` with `v` the substitutions (including to `X`) and deletions of `details` on these positions; empty otherwise"
