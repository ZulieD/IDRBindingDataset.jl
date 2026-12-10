using DataFrames

# ---------------------------------------------------------------------------
# Dataset entries: the canonical protein and its mutants.
#
# 20_aggregated_labels.jl groups the PDB entries of a protein by the mutations
# they carry on the DisProt binding region ± `BINDING_REGION_FLANK` residues:
# PDB entries without such mutation give the `canonical` entry (UniProt
# sequence), each distinct set of mutations a `mutation` entry whose sequence
# carries the mutations (`details`, e.g. `L27P;A30G`).
# 22_chemical_shift_labels.jl does the same with the BMRB entities (variants on
# the binding region ± flank, indels included, e.g. `L40del`, `40_41insGG`)
# and adds the entries found only by NMR. Every entry is analysed as a protein
# of its own by the next scripts (chemical shifts, SLiMs, final labels), keyed
# by `entry_id`; per-residue vectors always follow the UniProt numbering.
# A table without `entry_id` / `state` / `details` columns (the original
# dataset) holds canonical entries only, with `entry_id = protein_id`.
# ---------------------------------------------------------------------------

"Value of `state` for the entry of the UniProt sequence."
const ENTRY_STATE_CANONICAL = "canonical"
"Value of `state` for an entry carrying variants seen in PDB or BMRB structures."
const ENTRY_STATE_MUTATION = "mutation"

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

`state` (`canonical` or `mutation`) of a dataset-entries row; `canonical` when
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

"""
    build_dataset_entries(dataset, tables...)

Dataset entries for the scripts after 20_aggregated_labels.jl. Starts from
`dataset`: the final dataset (every protein becomes a `canonical` entry,
`entry_id = protein_id`) or an entries table (kept as is). Adds one `mutation`
entry for each `mutation` row of `tables` (with `protein_id`, `entry_id`,
`state`, `details`) not yet present: same DisProt labels and dataset columns
as the canonical entry, `sequence` carrying the variants of `details`
(`_apply_mutations`; indels change its length, the per-residue vectors keep
the UniProt numbering). The columns `entry_id`, `state` and `details` follow
`protein_id`.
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

    canonical_row = Dict(String(row.protein_id) => index
    for (index, row) in enumerate(eachrow(entries))
    if row.state == ENTRY_STATE_CANONICAL)
    existing = Set(entries.entry_id)
    for table in tables
        _require_columns(table, [:protein_id, :entry_id, :state, :details], "entry table")
        for mutant in eachrow(table)
            String(mutant.state) == ENTRY_STATE_MUTATION || continue
            entry_id = String(mutant.entry_id)
            entry_id in existing && continue
            index = get(canonical_row, String(mutant.protein_id), nothing)
            index === nothing && continue
            entry = entries[[index], :]
            entry.entry_id[1] = entry_id
            entry.state[1] = ENTRY_STATE_MUTATION
            entry.details[1] = String(mutant.details)
            entry.sequence[1] = _apply_mutations(uppercase(string(entry.sequence[1])),
                mutant.details)
            append!(entries, entry)
            push!(existing, entry_id)
        end
    end

    first_columns = ["protein_disprot_id", "protein_id", "entry_id", "state", "details"]
    select!(entries, intersect(first_columns, names(entries)), :)
    sort!(entries, [:protein_disprot_id, :protein_id, :state, :entry_id])
end

"""
    _DATASET_ENTRY_COLUMN_DEFINITIONS

Definitions of the entry columns added to the derived tables.
"""
const _DATASET_ENTRY_COLUMN_DEFINITIONS = [
    "entry_id" => "entry analysed: `protein_id` for the canonical entry (UniProt sequence), `<protein_id>_<variants>` (e.g. `P12345_L27P_A30G`) for a mutation entry",
    "state" => "`canonical` (UniProt sequence) or `mutation` (sequence carrying variants seen in PDB structures or BMRB entities on the DisProt binding region ± `BINDING_REGION_FLANK` residues)",
    "details" => "variants of the entry on the UniProt numbering (`;`-separated, sorted by position): substitution `L27P`, deletion `L40del`, insertion `40_41insGG`; empty for `canonical`"
]
