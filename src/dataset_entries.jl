using DataFrames

# ---------------------------------------------------------------------------
# Dataset entries: the canonical protein and its engineering mutations.
#
# 20_aggregated_labels.jl groups the PDB entries of a protein by the mutations
# they carry on the DisProt binding region ± `BINDING_REGION_FLANK` residues:
# PDB entries without such mutation give the `canonical` entry (UniProt
# sequence), each distinct set of mutations an `engineering_mutation` entry
# (`<protein_id>_engineering_<n>`) whose sequence carries them (`details`,
# e.g. `L27P;A30G`).
# 22_chemical_shift_labels.jl does the same with the BMRB entities (variants on
# the binding region ± flank, indels included, e.g. `L40del`, `40_41insGG`)
# and adds the entries found only by NMR.
# Structures and BMRB entities below the identity filter (< 95 % identical to
# UniProt) are handled the same way and are not discarded at once: they are
# engineering mutations carrying every variant of the construct, and only the
# structures / entities carrying exactly the same variants are aggregated into
# the same entry. Such a construct must be aligned on the DisProt binding
# region; a BMRB one needs at least one free list.
# `variant_region` says where the variants of an entry sit (`binding`,
# `disorder`, `order`, or `complete` when they sit in more than one region)
# and `identity_to_canonical` how far the construct is from the UniProt
# sequence on the positions it covers (`observed_positions`).
# Every entry is analysed as a protein
# of its own by the next scripts (chemical shifts, SLiMs, final labels), keyed
# by `entry_id`; per-residue vectors always follow the UniProt numbering.
# A table without `entry_id` / `state` / `details` columns (the original
# dataset) holds canonical entries only, with `entry_id = protein_id`.
# ---------------------------------------------------------------------------

"Value of `state` for the entry of the UniProt sequence."
const ENTRY_STATE_CANONICAL = "canonical"
"""
Value of `state` for an entry carrying variants (mutations, tags, engineered
residues, species differences) seen in PDB structures or BMRB entities: a
point mutation on the DisProt binding region as well as a construct below the
identity filter carrying every one of its variants. Only the structures /
entities carrying exactly the same variants share an entry.
"""
const ENTRY_STATE_ENGINEERING = "engineering_mutation"
"States of the entries built from variants (`details`) of the canonical sequence."
const ENTRY_VARIANT_STATES = (ENTRY_STATE_ENGINEERING,)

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

`state` (`canonical` or `engineering_mutation`) of a dataset-entries row; `canonical` when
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
    _engineering_entry_id(protein_id, n)::String

Identifier of the `n`-th engineering mutation of a protein:
`"P12345_engineering_1"`. Entries are numbered (and not named after their
variants) because a construct can carry dozens of them.
"""
_engineering_entry_id(protein_id::AbstractString, n::Integer)::String = string(
    protein_id, "_engineering_", n)

"Number `n` of an entry identifier `<protein_id>_engineering_<n>`, `0` otherwise."
function _engineering_entry_number(entry_id::AbstractString)::Int
    matched = match(r"_engineering_(\d+)$", entry_id)
    matched === nothing && return 0
    number = matched[1]
    number === nothing ? 0 : parse(Int, number)
end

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
# Engineering mutations: the variants a construct carries, where they sit, and
# how far it is from the UniProt sequence.
# ---------------------------------------------------------------------------

"""
    _normalize_details(details)::Union{Missing, String}

Variants of a construct parsed and written again, sorted by position
(`_format_variants`): the key that decides whether two structures or BMRB
entities carry exactly the same mutations. `missing` when there is none.
"""
_normalize_details(details)::Union{Missing, String} = _format_variants(
    _parse_variants(details))

"""
    VARIANT_REGIONS

Values of `variant_region`: where the variants of an engineering mutation sit
on the DisProt labels, `complete` when they sit in more than one region.
"""
const VARIANT_REGIONS = ("binding", "disorder", "order", "complete")

"""
    _variant_region(details, residue_labels)::Union{Missing, String}

Where the variants of `details` sit: `binding` (every variant on a DisProt
binding residue, label `2`), `disorder` (label `1`), `order` (label `0`) or
`complete` (variants in more than one of these regions). `missing` without
variant inside the sequence (canonical entry).
"""
function _variant_region(details,
        residue_labels::AbstractVector{<:Integer})::Union{Missing, String}
    regions = Set{String}()
    for variant in _parse_variants(details)
        1 <= variant.position <= length(residue_labels) || continue
        label = residue_labels[variant.position]
        push!(regions,
            label == _RESIDUE_LABEL_BINDING ? "binding" :
            label == _RESIDUE_LABEL_DISORDERED ? "disorder" : "order")
    end
    isempty(regions) ? missing : length(regions) == 1 ? only(regions) : "complete"
end

"""
    _merge_position_ranges(ranges...)::Union{Missing, String}

Union of position ranges (`"3-6;10"`), as ranges; `missing` when empty.
"""
function _merge_position_ranges(ranges...)::Union{Missing, String}
    positions = Int[]
    for value in ranges
        ismissing(value) || append!(positions, _parse_residue_ranges(string(value)))
    end
    isempty(positions) ? missing : _format_position_ranges(sort!(unique!(positions)))
end

"""
    _variant_identity(details, observed_positions)::Union{Missing, Float64}

Identity of an engineering mutation to the canonical (UniProt) sequence on the
positions it covers: `(n - v) / n` with `n` the covered UniProt positions
(`observed_positions`) and `v` its substitutions (including to `X`) and
deletions on them (`details`; insertions are not counted). `missing` without
`observed_positions`. Rounded to 3 digits.
"""
function _variant_identity(details, observed_positions)::Union{Missing, Float64}
    (ismissing(observed_positions) || isempty(strip(string(observed_positions)))) &&
        return missing
    observed = Set(_parse_residue_ranges(string(observed_positions)))
    isempty(observed) && return missing
    different = count(v -> v.kind != :insertion && v.position in observed,
        _parse_variants(details))
    round((length(observed) - different) / length(observed); digits = 3)
end

"""
    _covers_binding(positions, residue_labels; min_residues = 1)::Bool

`true` when the UniProt `positions` a construct covers include at least
`min_residues` DisProt binding residues (label `2`): a construct below the
identity filter must be aligned on the binding region.
"""
function _covers_binding(positions, residue_labels::AbstractVector{<:Integer};
        min_residues::Integer = 1)::Bool
    count(
        p -> 1 <= p <= length(residue_labels) &&
             residue_labels[p] == _RESIDUE_LABEL_BINDING,
        unique(positions)) >= min_residues
end

"""
    _engineering_registry(entries)

`protein_id => (ids, n_max)` of the engineering mutations of an entries table:
`ids` maps the normalized `details` of each entry to its `entry_id` (to reuse
the entry of 20_aggregated_labels.jl when a BMRB entity carries exactly the
same variants) and `n_max` is the highest number already used.
"""
function _engineering_registry(entries::AbstractDataFrame)
    registry = Dict{String, @NamedTuple{ids::Dict{String, String}, n_max::Int}}()
    ("entry_id" in names(entries) && "state" in names(entries)) || return registry
    for row in eachrow(entries)
        _entry_state(row) == ENTRY_STATE_ENGINEERING || continue
        details = _entry_details(row)
        ismissing(details) && continue
        entry_id = _entry_id(row)
        protein = get!(registry, String(row.protein_id),
            (ids = Dict{String, String}(), n_max = 0))
        protein.ids[String(details)] = entry_id
        registry[String(row.protein_id)] = (ids = protein.ids,
            n_max = max(protein.n_max, _engineering_entry_number(entry_id)))
    end
    registry
end

"""
    build_dataset_entries(dataset, tables...)

Dataset entries for the scripts after 20_aggregated_labels.jl. Starts from
`dataset`: the final dataset (every protein becomes a `canonical` entry,
`entry_id = protein_id`) or an entries table (kept as is). Adds one
`engineering_mutation` entry for each such row of `tables` (with `protein_id`,
`entry_id`, `state`, `details`, `observed_positions`) not yet present: same
DisProt labels and dataset columns as the canonical entry, `sequence` carrying
the variants of `details` (`_apply_mutations`; indels change its length, the
per-residue vectors keep the UniProt numbering). An entry already present
keeps its variants (a later table reuses its `entry_id` only when it carries
exactly the same ones) and its `observed_positions` grow with those of the new
source. `variant_region` (`_variant_region`) says where the variants sit and
`identity_to_canonical` (`_variant_identity`) how far the construct is from
the UniProt sequence on its covered positions. The columns `entry_id`,
`state`, `details`, `variant_region`, `observed_positions` and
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
            observed = _has_value(mutant, :observed_positions) ?
                       String(mutant.observed_positions) : missing
            details = ismissing(mutant.details) ? missing : String(mutant.details)
            sequence = _apply_mutations(uppercase(string(entries.sequence[index])), details)
            if entry_id in existing
                # Same entry (same variants): its covered positions grow.
                row = findfirst(==(entry_id), entries.entry_id)
                entries.observed_positions[row] = _merge_position_ranges(
                    entries.observed_positions[row], observed)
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

    entries.identity_to_canonical = Union{Missing, Float64}[_variant_identity(
                                                                row.details,
                                                                row.observed_positions)
                                                            for row in eachrow(entries)]
    entries.variant_region = Union{Missing, String}["residue_labels" in names(entries) ?
                                                    _variant_region(row.details,
                                                        _decode_residue_labels(string(row.residue_labels))) :
                                                    missing
                                                    for row in eachrow(entries)]
    first_columns = ["protein_disprot_id", "protein_id", "entry_id", "state", "details",
        "variant_region", "observed_positions", "identity_to_canonical"]
    select!(entries, intersect(first_columns, names(entries)), :)
    sort!(entries, [:protein_disprot_id, :protein_id, :state, :entry_id])
end

"""
    _DATASET_ENTRY_COLUMN_DEFINITIONS

Definitions of the entry columns added to the derived tables.
"""
const _DATASET_ENTRY_COLUMN_DEFINITIONS = [
    "entry_id" => "entry analysed: `protein_id` for the canonical entry (UniProt sequence), `<protein_id>_engineering_<n>` for an engineering mutation",
    "state" => "`canonical` (UniProt sequence) or `engineering_mutation` (sequence carrying the variants of PDB structures / BMRB entities: those on the DisProt binding region ± `BINDING_REGION_FLANK` residues for a construct passing the identity filter, every variant of the construct for one below it; only the structures / entities carrying exactly the same variants share an entry)",
    "details" => "variants of the entry on the UniProt numbering (`;`-separated, sorted by position): substitution `L27P`, deletion `L40del`, insertion `40_41insGG`; empty for `canonical`",
    "variant_region" => "where the variants sit on the DisProt labels: `binding` (all on label 2), `disorder` (label 1), `order` (label 0) or `complete` (in more than one of these regions); empty for `canonical`"
]

"""
    _OBSERVED_POSITIONS_COLUMN_DEFINITION

Definition of the `observed_positions` column (engineering mutations).
"""
const _OBSERVED_POSITIONS_COLUMN_DEFINITION = "observed_positions" => "`engineering_mutation` entries: UniProt positions their PDB structures / BMRB entities cover (ranges); empty for `canonical`"

"""
    _IDENTITY_TO_CANONICAL_COLUMN_DEFINITION

Definition of the `identity_to_canonical` column (engineering mutations).
"""
const _IDENTITY_TO_CANONICAL_COLUMN_DEFINITION = "identity_to_canonical" => "`engineering_mutation` entries: identity to the UniProt sequence on `observed_positions`, `(n - v) / n` with `v` the substitutions (including to `X`) and deletions of `details` on these positions; empty otherwise"
