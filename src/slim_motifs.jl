using CSV
using CodecZlib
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
# Instances are searched on the sequence of each entry: mutations
# mutations (21_aggregated_labels.jl, 23_chemical_shift_labels.jl) keep an
# instance of their protein when none of their variants touches it (same local
# sequence); an instance touched by a variant is kept only if the regex of its
# ELM class still matches the entry sequence over the instance (a variant may
# break the very motif that mediates the binding). X residues (modified or
# unknown, e.g. a phosphorylated Ser) are not examined by default
# (`ignore_x`): neither a substitution to X nor a variant on a residue
# annotated X in the canonical sequence breaks a motif.
# MoMaP instances (see below) are merged with the ELM ones when their export
# is given.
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

# ---------------------------------------------------------------------------
# MoMaP motif instances (http://www.momap.net.cn), merged with the ELM
# instances before the labels are built (24_slim_motifs.jl).
#
# MoMaP has no "experimental / predicted" field: every instance is curated
# from the literature (PMIDs), PDB structures, ELM or IntAct (`sources`). The
# instances used here are those the curators assessed as true positives
# (`curator_assessment_logic`) with a certain assessment
# (`curator_assessment_reliability`); a row with several assessments
# (`true positive;unknown`) is kept when at least one of them is accepted.
# On top of that:
#   1. only instances of a real UniProt entry are kept (a synthetic construct
#      has no UniProt accession), and the instances whose only source is PDB
#      are dropped (a motif read off a structure, without curation of its
#      own);
#   2. an instance matching an ELM instance of the same protein, exactly or
#      within `MOMAP_DEFAULT_WINDOW` residues on both bounds, takes the ELM
#      boundaries (they are the curated ones) and the ELM class;
#   3. the ELM instances without a MoMaP counterpart are kept as they are.
# A MoMaP-only instance keeps its own class (`MoMaP_<specificity_id>`) and its
# consensus (`specificity_consensus`) is used as its regex, as an ELM class
# regex is used: a mutation entry keeps the instance when the consensus still
# matches its sequence over it. The ELM type filter (`elm_types`) is not
# applied to MoMaP-only instances: MoMaP classes are named after the domain
# that reads the motif (`PDZ_canonical`), not with the ELM `LIG`/`DOC`/`DEG`
# prefixes.
# ---------------------------------------------------------------------------

"Columns of the MoMaP instances export (`.tdt`) read by `read_momap_instances`."
const MOMAP_INSTANCE_COLUMNS = (instance_id = "instance_id",
    accession = "motif_protein_uniprot_accession",
    start = "motif_start_residue_number", stop = "motif_end_residue_number",
    sequence = "motif_sequence", class_id = "specificity_id",
    class_name = "specificity_name", consensus = "specificity_consensus",
    sources = "sources", logic = "curator_assessment_logic",
    reliability = "curator_assessment_reliability",
    species = "motif_species_scientific")

"`curator_assessment_logic` values kept by default: curated true positives."
const MOMAP_DEFAULT_LOGIC = ("true positive",)
"`curator_assessment_reliability` values kept by default: certain assessments."
const MOMAP_DEFAULT_RELIABILITY = ("certain",)
"""
Residues of tolerance on each bound when a MoMaP instance is matched to an ELM
instance of the same protein (`merge_momap_instances`).
"""
const MOMAP_DEFAULT_WINDOW = 5
"Prefix of the class of a MoMaP instance without an ELM counterpart."
const MOMAP_CLASS_PREFIX = "MoMaP_"

# UniProt accession (`P04637`, `A0A0B4J2F0`), isoform suffix stripped before.
const _UNIPROT_ACCESSION_REGEX = r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})$"

"UniProt accession of a MoMaP row, without the isoform suffix (`P04637-1`)."
_momap_accession(accession) = replace(strip(string(accession)), r"-\d+$" => "")

"`;`-separated values of a MoMaP cell (empty for `missing`)."
function _momap_values(cell)
    ismissing(cell) ? String[] :
    [String(strip(value)) for value in split(string(cell), ";"; keepempty = false)]
end

"""
    read_momap_instances(path)

MoMaP instances export (`.tdt`, tab separated, `.gz` accepted) as a table of
strings, with its comment lines (`#`) dropped. Throws when a column of
`MOMAP_INSTANCE_COLUMNS` is missing.
"""
function read_momap_instances(path::AbstractString)::DataFrame
    bytes = read(path)
    endswith(lowercase(path), ".gz") && (bytes = transcode(GzipDecompressor, bytes))
    table = DataFrame(CSV.File(IOBuffer(bytes); delim = '\t', comment = "#",
        types = String))
    missing_columns = setdiff(collect(values(MOMAP_INSTANCE_COLUMNS)), names(table))
    isempty(missing_columns) || throw(ArgumentError(
        "Not a MoMaP instances export: missing columns $(join(missing_columns, ", "))."))
    table
end

"""
    momap_experimental_instances(table; logic = MOMAP_DEFAULT_LOGIC,
        reliability = MOMAP_DEFAULT_RELIABILITY, keep_pdb_only = false,
        logger = println)

Curated MoMaP instances of a real UniProt entry: `protein_id`, `start`, `end`,
`class_id`, `class_name`, `consensus`, `sequence`, `sources` and
`instance_id`. A row is kept when at least one of its curator assessments is
in `logic` and at least one of its reliabilities in `reliability`, its
accession is a UniProt accession (which drops the synthetic constructs), its
positions are usable, and, unless `keep_pdb_only`, PDB is not its only source.
"""
function momap_experimental_instances(table::AbstractDataFrame;
        logic = MOMAP_DEFAULT_LOGIC, reliability = MOMAP_DEFAULT_RELIABILITY,
        keep_pdb_only::Bool = false, logger::Function = println)::DataFrame
    columns = MOMAP_INSTANCE_COLUMNS
    missing_columns = setdiff(collect(values(columns)), names(table))
    isempty(missing_columns) || throw(ArgumentError(
        "Not a MoMaP instances export: missing columns $(join(missing_columns, ", "))."))
    kept_logic = Set(lowercase.(string.(logic)))
    kept_reliability = Set(lowercase.(string.(reliability)))

    instances = DataFrame([:protein_id => String[], :start => Int[], :end => Int[],
        :class_id => String[], :class_name => String[],
        :consensus => Union{Missing, String}[], :sequence => String[],
        :sources => String[], :instance_id => String[]])
    n_logic = n_reliability = n_accession = n_position = n_pdb_only = 0
    for row in eachrow(table)
        if !any(in(kept_logic), lowercase.(_momap_values(row[columns.logic])))
            n_logic += 1
            continue
        end
        if !any(in(kept_reliability),
            lowercase.(_momap_values(row[columns.reliability])))
            n_reliability += 1
            continue
        end
        accession = _momap_accession(coalesce(row[columns.accession], ""))
        if !occursin(_UNIPROT_ACCESSION_REGEX, accession)
            n_accession += 1
            continue
        end
        start = tryparse(Int, strip(coalesce(row[columns.start], "")))
        stop = tryparse(Int, strip(coalesce(row[columns.stop], "")))
        if start === nothing || stop === nothing || start < 1 || stop < start
            n_position += 1
            continue
        end
        sources = _momap_values(row[columns.sources])
        if !keep_pdb_only && sources == ["PDB"]
            n_pdb_only += 1
            continue
        end
        text(column) = String(strip(coalesce(row[column], "")))
        consensus = text(columns.consensus)
        push!(instances,
            (accession, start, stop, text(columns.class_id), text(columns.class_name),
                isempty(consensus) ? missing : consensus, text(columns.sequence),
                join(sources, ";"), text(columns.instance_id)))
    end
    logger("MoMaP instances kept: $(nrow(instances)) of $(nrow(table)) " *
           "(not $(join(sort!(collect(kept_logic)), "/")): $(n_logic); not " *
           "$(join(sort!(collect(kept_reliability)), "/")): $(n_reliability); " *
           "no UniProt accession (synthetic constructs): $(n_accession); " *
           "unusable positions: $(n_position); PDB as only source: $(n_pdb_only))")
    unique!(instances, [:protein_id, :start, :end, :class_id])
end

"""
    merge_momap_instances(elm_instances, momap_instances;
        window = MOMAP_DEFAULT_WINDOW, logger = println)

Merge the expanded ELM instances (`protein_id`, `ELMIdentifier`, `start`,
`end`) with the MoMaP instances of `momap_experimental_instances`. A MoMaP
instance whose two bounds are within `window` residues of an ELM instance of
the same protein is the same motif: the ELM instance is kept (curated
boundaries and class) and the MoMaP one is dropped. The others are added with
the class `MoMaP_<specificity_id>`. Returns
`(instances, regexes, counts)`: the merged instances (same columns as
`elm_instances`), the consensus regexes of the MoMaP-only classes
(`class => Regex`) and the counts of the merge.
"""
function merge_momap_instances(elm_instances::AbstractDataFrame,
        momap_instances::AbstractDataFrame;
        window::Integer = MOMAP_DEFAULT_WINDOW, logger::Function = println)
    elm_by_protein = Dict{String, Vector{Tuple{Int, Int}}}()
    for row in eachrow(elm_instances)
        push!(get!(elm_by_protein, String(row.protein_id), Tuple{Int, Int}[]),
            (row.start, row[:end]))
    end

    merged = DataFrame([:protein_id => String[], :ELMIdentifier => String[],
        :start => Int[], :end => Int[]])
    append!(merged,
        select(DataFrame(elm_instances), [:protein_id, :ELMIdentifier, :start, :end]))
    regexes = Dict{String, Regex}()
    n_matched = n_added = n_no_consensus = 0
    for row in eachrow(momap_instances)
        protein_id = String(row.protein_id)
        if any(bounds -> abs(bounds[1] - row.start) <= window &&
                   abs(bounds[2] - row[:end]) <= window,
            get(elm_by_protein, protein_id, Tuple{Int, Int}[]))
            n_matched += 1
            continue
        end
        class = string(MOMAP_CLASS_PREFIX, row.class_id)
        consensus = row.consensus
        if consensus isa AbstractString
            if !haskey(regexes, class)
                try
                    regexes[class] = Regex(String(consensus))
                catch error
                    logger("MoMaP class $(class): consensus $(repr(consensus)) " *
                           "not usable ($(error)).")
                end
            end
        else
            n_no_consensus += 1
        end
        push!(merged, (protein_id, class, row.start, row[:end]))
        n_added += 1
    end
    unique!(merged, [:protein_id, :ELMIdentifier, :start, :end])
    logger("MoMaP instances matching an ELM instance (± $(window) residues, " *
           "ELM boundaries kept): $(n_matched); added as MoMaP classes: " *
           "$(n_added) ($(n_no_consensus) without a consensus regex); " *
           "ELM instances kept: $(nrow(elm_instances))")
    (instances = merged, regexes = regexes,
        counts = (matched = n_matched, added = n_added, elm = nrow(elm_instances)))
end

"""
    build_slim_labels_table(dataset, elm_instances;
        elm_types = SLIM_DEFAULT_ELM_TYPES,
        instance_logic = SLIM_DEFAULT_INSTANCE_LOGIC, logger = println)

SLiM evidence per dataset protein from the annotated ELM instances of the
protein whose `InstanceLogic` is one of `instance_logic` (default: true
positives) and whose class type is in `elm_types`, lying entirely inside
DisProt disordered regions (labels `1` or `2`).

With `momap_instances` (`momap_experimental_instances`), the MoMaP instances
are merged with the ELM ones (`merge_momap_instances`): a MoMaP instance
within `momap_window` residues of an ELM instance of the same protein on both
bounds is that motif (ELM boundaries kept), the others are added with the
class `MoMaP_<specificity_id>` and their consensus as regex, and the ELM
instances without a MoMaP counterpart are kept.

Instances follow the sequence of each entry (`_entry_keeps_instance`): a
`mutation` entry (`build_dataset_entries`) keeps an instance of
its protein that none of its variants (`details`) touches; an instance touched
by a variant is kept only when the regex of its ELM class (`elm_index`, ELM
classes index with `ELMIdentifier` and `Regex`) matches the entry sequence over
the instance. `X` residues (modified / unknown, in the variant as in the
canonical sequence) are not examined with `ignore_x = true`. Without
`elm_index` and without MoMaP consensus, variant entries get the instances of
their protein (no sequence check). Positions stay on the UniProt numbering.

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
        momap_instances::Union{Nothing, AbstractDataFrame} = nothing,
        momap_window::Integer = MOMAP_DEFAULT_WINDOW,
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
    # MoMaP instances merged with the ELM ones: ELM boundaries on the common
    # motifs, MoMaP classes (with their consensus as regex) on the others.
    momap_regexes = Dict{String, Regex}()
    if momap_instances !== nothing
        merge_result = merge_momap_instances(instances, momap_instances;
            window = momap_window, logger = logger)
        instances = merge_result.instances
        momap_regexes = merge_result.regexes
    end
    instances_by_protein = Dict{String, Vector{Tuple{String, Int, Int}}}()
    for row in eachrow(instances)
        push!(get!(instances_by_protein, row.protein_id, Tuple{String, Int, Int}[]),
            (row.ELMIdentifier, row.start, row[:end]))
    end
    # How many of the merged instances are on a dataset protein: a MoMaP
    # instance of another protein never reaches the labels, which tells apart
    # "MoMaP annotates nothing here" from "MoMaP was not merged at all".
    if momap_instances !== nothing
        dataset_proteins = Set(String(row.protein_id) for row in eachrow(dataset))
        on_dataset = [motif
                      for (protein_id, motifs) in instances_by_protein
                      if protein_id in dataset_proteins
                      for motif in motifs]
        n_momap = count(motif -> startswith(motif[1], MOMAP_CLASS_PREFIX), on_dataset)
        logger("Merged instances on a dataset protein: $(length(on_dataset)) " *
               "(MoMaP without an ELM counterpart: $(n_momap); they are kept for " *
               "an entry only when they lie entirely in a DisProt disordered region)")
    end

    regexes = isempty(momap_regexes) ? nothing : copy(momap_regexes)
    if elm_index !== nothing
        regexes = merge(Dict{String, Regex}(), momap_regexes)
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
            # X residues (modified or unknown, e.g. a phosphorylated Ser) are
            # not examined: neither a substitution to X nor a variant on a
            # residue annotated X in the canonical sequence breaks a motif.
            if ignore_x
                filter!(v -> !(v.kind == :substitution && v.observed == "X"), variants)
                filter!(
                    v -> !(1 <= v.position <= length(canonical) &&
                           canonical[v.position] == 'X'), variants)
            end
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
        logger("Instances lost by mutations (motif broken): $(n_lost)")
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
    "n_instances" => "annotated ELM instances of the protein kept for the entry (an `mutation` keeps those not touched by its variants, and those whose ELM class regex still matches its sequence) (selected `InstanceLogic`, default true positive; selected ELM types) lying entirely in a DisProt disordered region (labels `1` or `2`)",
    "instances" => "those instances (`ELMIdentifier:start-end`, `;`-separated; a MoMaP instance without an ELM counterpart as `MoMaP_<specificity_id>:start-end`)",
    "instances_lost" => "`mutation` entries: instances of the protein not kept because a variant of the entry breaks the motif (class regex no longer matching the entry sequence over the instance; substitutions to `X` ignored by default)",
    "slim_positions" => "residues in an instance (ranges)",
    "Label_SLiM" => "`1` inside an annotated ELM (or merged MoMaP) instance lying entirely in a DisProt disordered region; `0` on the other DisProt disordered residues (labels `1`/`2`, no instance); `NaN` on ordered residues (not considered; no disorder information). ELM class regexes are not used"
]
