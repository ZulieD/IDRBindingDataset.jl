using DataFrames

# ---------------------------------------------------------------------------
# Short linear motif (SLiM) evidence from ELM (Kumar et al. 2024, Nucleic
# Acids Res 52:D442; http://elm.eu.org), downloaded by 11_download_elm.jl.
#
# Only annotated ELM instances are used (class regexes are not: too many chance
# matches to give them a reliable confidence), and only instances validated as
# true positives (`InstanceLogic` = "true positive").
# Per residue, Label_SLiM is
#   - 1 inside an instance of the protein lying entirely in a DisProt
#     disordered region (residues labelled 1 or 2),
#   - 0 on the other DisProt disordered residues (no instance),
#   - NaN on ordered residues (not considered).
# Only the ELM classes of the selected types are used (default: LIG ligand,
# DOC docking, DEG degron). There is no disorder information in this source.
# Instances are searched on the sequence of each entry: engineering
# mutations (20_aggregated_labels.jl, 22_chemical_shift_labels.jl) keep an
# instance of their protein when none of their variants touches it (same local
# sequence); an instance touched by a variant is kept only if the regex of its
# ELM class still matches the entry sequence over the instance (a variant may
# break the very motif that mediates the binding). Substitutions to X
# (modified or unknown residue, e.g. a phosphorylated Ser) are not counted as
# changes by default (`ignore_x`).
# ---------------------------------------------------------------------------

"""
    SLIM_DEFAULT_ELM_TYPES

ELM class types (`ELMIdentifier` prefix) used by default: binding motifs
recognised by a partner (`LIG` ligand, `DOC` docking, `DEG` degron). `MOD`
(modification sites), `CLV` (cleavage) and `TRG` (targeting) are not used.
"""
const SLIM_DEFAULT_ELM_TYPES = ("LIG", "DOC", "DEG")

"""
    _elm_type(elm_identifier)::String

ELM class type of an identifier (`"LIG_SH3_3"` -> `"LIG"`).
"""
_elm_type(elm_identifier::AbstractString)::String = uppercase(first(split(
    elm_identifier, "_")))

"""
    SLIM_DEFAULT_INSTANCE_LOGIC

ELM `InstanceLogic` values kept by default: only instances validated as true
positives.
"""
const SLIM_DEFAULT_INSTANCE_LOGIC = ("true positive",)

"""
    build_slim_labels_table(dataset, elm_instances;
        elm_types = SLIM_DEFAULT_ELM_TYPES,
        instance_logic = SLIM_DEFAULT_INSTANCE_LOGIC, logger = println)

SLiM evidence per dataset protein from the annotated ELM instances of the
protein whose `InstanceLogic` is one of `instance_logic` (default: true
positives) and whose class type is in `elm_types`, lying entirely inside
DisProt disordered regions (labels `1` or `2`).

Instances follow the sequence of each entry (`_entry_keeps_instance`): a
`engineering_mutation` entry (`build_dataset_entries`) keeps an instance of
its protein that none of its variants (`details`) touches; an instance touched
by a variant is kept only when the regex of its ELM class (`elm_index`, ELM
classes index with `ELMIdentifier` and `Regex`) matches the entry sequence over
the instance. Substitutions to `X` (modified / unknown residue) are ignored
with `ignore_x = true`. Without `elm_index`, variant entries get the instances
of their protein (no sequence check). Positions stay on the UniProt numbering.

Returns one row per dataset entry with `entry_id`, `state`, `details`,
`n_instances`, `instances`
(`ELMIdentifier:start-end`, `;`-separated), `instances_lost` (instances of the
protein whose motif the entry variants break), `slim_positions` (ranges) and
`Label_SLiM` (one value per UniProt residue: `1` inside an instance, `0` on the
other DisProt disordered residues, `NaN` on ordered residues).
"""
function build_slim_labels_table(dataset::AbstractDataFrame,
        elm_instances::AbstractDataFrame;
        elm_types = SLIM_DEFAULT_ELM_TYPES,
        instance_logic = SLIM_DEFAULT_INSTANCE_LOGIC,
        elm_index::Union{Nothing, AbstractDataFrame} = nothing,
        ignore_x::Bool = true,
        logger::Function = println)::DataFrame
    _require_columns(
        dataset, [:protein_id, :protein_disprot_id, :sequence, :residue_labels],
        "dataset")
    _require_columns(elm_instances, _REQUIRED_ELM_INSTANCE_COLUMNS, "elm_instances")
    types = Set(uppercase.(string.(elm_types)))
    kept_logic = Set(lowercase.(_normalize_logic_values(collect(string.(instance_logic)))))

    selected = filter(
        row -> lowercase(_strip_wrapping_quotes(String(row.InstanceLogic))) in kept_logic &&
               _elm_type(_strip_wrapping_quotes(String(row.ELMIdentifier))) in types,
        elm_instances)
    logger("ELM instances kept: $(nrow(selected)) of $(nrow(elm_instances)) " *
           "(InstanceLogic $(join(sort!(collect(kept_logic)), ", ")); " *
           "types $(join(sort!(collect(types)), ", ")))")
    instances = _expand_elm_instances_by_accessions(DataFrame(selected))
    instances_by_protein = Dict{String, Vector{Tuple{String, Int, Int}}}()
    for row in eachrow(instances)
        push!(get!(instances_by_protein, row.protein_id, Tuple{String, Int, Int}[]),
            (row.ELMIdentifier, row.start, row[:end]))
    end

    regexes = nothing
    if elm_index !== nothing
        regexes = Dict{String, Regex}()
        for (id, pattern) in _elm_identifier_to_regex(elm_index)
            try
                regexes[id] = Regex(pattern)
            catch error
                logger("ELM class $(id): regex $(repr(pattern)) not usable ($(error)).")
            end
        end
    end
    # Canonical (UniProt) sequence of each protein, to rebuild variant sequences.
    canonical_sequence = Dict(String(row.protein_id) => uppercase(string(row.sequence))
    for row in eachrow(dataset)
    if !ismissing(row.sequence) && _entry_state(row) == ENTRY_STATE_CANONICAL)

    format_hits(hits) = isempty(hits) ? missing :
                        join(["$(id):$(start)-$(stop)" for (id, start, stop) in hits], ";")
    table = DataFrame(protein_disprot_id = String[], protein_id = String[],
        entry_id = String[], state = String[], details = Union{Missing, String}[],
        n_instances = Int[], instances = Union{Missing, String}[],
        instances_lost = Union{Missing, String}[],
        slim_positions = Union{Missing, String}[], Label_SLiM = String[])
    n_lost = 0
    for row in eachrow(dataset)
        (ismissing(row.sequence) || ismissing(row.residue_labels)) && continue
        protein_id = String(row.protein_id)
        entry = _entry_columns(row)
        # UniProt positions (an entry with indels has another length).
        residue_labels = _decode_residue_labels(string(row.residue_labels))
        n_positions = length(residue_labels)
        entry.state == ENTRY_STATE_CANONICAL &&
            length(string(row.sequence)) != n_positions &&
            throw(DimensionMismatch(
                "$(protein_id): $(n_positions) residue labels for $(length(string(row.sequence))) residues."))

        # Only DisProt disordered regions (labels 1 and 2) are considered:
        # instances must lie entirely in them.
        in_disorder = [label in (_RESIDUE_LABEL_DISORDERED, _RESIDUE_LABEL_BINDING)
                       for label in residue_labels]
        protein_instances = unique!(sort!(
            [hit
             for hit in get(instances_by_protein, protein_id, [])
             if 1 <= hit[2] <= hit[3] <= n_positions &&
                all(view(in_disorder, hit[2]:hit[3]))];
            by = hit -> (hit[2], hit[3], hit[1])))
        # Variant entries: instances searched on the entry sequence.
        lost = Tuple{String, Int, Int}[]
        canonical = get(canonical_sequence, protein_id, nothing)
        if entry.state != ENTRY_STATE_CANONICAL && regexes !== nothing &&
           canonical !== nothing
            variants = _parse_variants(entry.details)
            ignore_x && filter!(v -> !(v.kind == :substitution && v.observed == "X"),
                variants)
            sequence, index = _variant_sequence(canonical, variants)
            lost = [hit
                    for hit in protein_instances
                    if !_entry_keeps_instance(get(regexes, hit[1], nothing), sequence,
                index, variants, hit[2], hit[3])]
            filter!(!in(lost), protein_instances)
            n_lost += length(lost)
        end

        # 1 in an instance; 0 on the other disordered residues; NaN elsewhere.
        label = [disordered ? 0.0 : NaN for disordered in in_disorder]
        for (_, start, stop) in protein_instances
            label[start:stop] .= 1.0
        end
        push!(table,
            (String(row.protein_disprot_id), protein_id, entry...,
                length(protein_instances), format_hits(protein_instances),
                format_hits(lost), _format_position_ranges(findall(==(1.0), label)),
                _format_label_vector(label)))
    end
    regexes === nothing ||
        logger("Instances lost by engineering mutations (motif broken): $(n_lost)")
    sort!(table, [:protein_disprot_id, :protein_id, :state, :entry_id])
end

"""
    _variant_sequence(canonical, variants)

Sequence of an entry built from the UniProt `canonical` sequence and its
`variants` (`_parse_variants`), with `index[p]` the position of UniProt residue
`p` in that sequence (`0` when deleted).
"""
function _variant_sequence(canonical::AbstractString, variants)
    residues = collect(canonical)
    observed = Dict(v.position => v for v in variants if v.kind != :insertion)
    inserted = Dict(v.position => v.observed for v in variants if v.kind == :insertion)
    io, index, n = IOBuffer(), zeros(Int, length(residues)), 0
    if haskey(inserted, 0)
        write(io, inserted[0])
        n += length(inserted[0])
    end
    for p in eachindex(residues)
        v = get(observed, p, nothing)
        if v === nothing || v.kind == :substitution
            write(io, v === nothing ? residues[p] : v.observed)
            n += v === nothing ? 1 : length(v.observed)
            index[p] = n
        end
        if haskey(inserted, p)
            write(io, inserted[p])
            n += length(inserted[p])
        end
    end
    (String(take!(io)), index)
end

"""
    _entry_keeps_instance(regex, sequence, index, variants, start, stop)::Bool

`true` when an ELM instance `start:stop` (UniProt numbering) is kept for an
entry of `sequence` (`_variant_sequence`): no variant touches it (same local
sequence as the canonical entry where it is annotated), or the class `regex`
matches `sequence` over the instance (a match overlapping its residues). An
instance entirely deleted, or touched by a variant without class regex, is not
kept.
"""
function _entry_keeps_instance(regex::Union{Nothing, Regex}, sequence::AbstractString,
        index::AbstractVector{<:Integer}, variants, start::Integer, stop::Integer)::Bool
    touched = any(
        v -> v.kind == :insertion ? start <= v.position < stop :
             start <= v.position <= stop,
        variants)
    touched || return true
    regex === nothing && return false
    positions = filter(>(0), index[start:stop])
    isempty(positions) && return false
    first_index, last_index = first(positions), last(positions)
    any(m -> m.offset <= last_index && m.offset + length(m.match) - 1 >= first_index,
        eachmatch(regex, sequence; overlap = true))
end

"""
    _SLIM_LABELS_COLUMN_DEFINITIONS

Data dictionary of the table returned by `build_slim_labels_table`.
"""
const _SLIM_LABELS_COLUMN_DEFINITIONS = [
    "protein_disprot_id" => "DisProt identifier of the dataset protein (key shared with the other derived CSVs)",
    "protein_id" => "UniProt accession of the dataset protein",
    _DATASET_ENTRY_COLUMN_DEFINITIONS...,
    "n_instances" => "annotated ELM instances of the protein kept for the entry (an `engineering_mutation` keeps those not touched by its variants, and those whose ELM class regex still matches its sequence) (selected `InstanceLogic`, default true positive; selected ELM types) lying entirely in a DisProt disordered region (labels `1` or `2`)",
    "instances" => "those instances (`ELMIdentifier:start-end`, `;`-separated)",
    "instances_lost" => "`engineering_mutation` entries: instances of the protein not kept because a variant of the entry breaks the motif (class regex no longer matching the entry sequence over the instance; substitutions to `X` ignored by default)",
    "slim_positions" => "residues in an instance (ranges)",
    "Label_SLiM" => "`1` inside an annotated ELM instance lying entirely in a DisProt disordered region; `0` on the other DisProt disordered residues (labels `1`/`2`, no instance); `NaN` on ordered residues (not considered; no disorder information). ELM class regexes are not used"
]
