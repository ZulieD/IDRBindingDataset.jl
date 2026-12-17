#!/home/julie.daniel/.julia/juliaup/julia-1.12.7+0.x64.linux.gnu/bin/julia

#SBATCH --job-name=annex_variant_analysis
#SBATCH --nodelist=node48
#SBATCH --time=48:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=16
#SBATCH --output=annex.o%j.out

import Pkg
Pkg.activate("scripts")
Pkg.instantiate()
Pkg.add("ArgParse")
using ArgParse
using CSV
using CodecZlib
using DataFrames
using Plots
# Annex: everything specific to this analysis is defined in this file; only
# existing (internal) helpers of the package are reused.
using IDRBindingDataset:
                         _decode_residue_labels,
                         _expand_elm_instances_by_accessions,
                         _format_position_ranges,
                         _relpath_from_repo,
                         _strip_wrapping_quotes,
                         _write_artifact_readme,
                         _write_csv_gz,
                         read_final_dataset_csv

const REPO_ROOT = "/stockage/EQUIPES/AMIG/MEMBERS/julie.daniel/IDRBindingDataset.jl"
const DEFAULT_DATASET_PATH = normpath(joinpath(
    REPO_ROOT, "data", "dataset", "cluster_dataset_labels.csv.gz"))
const DEFAULT_ELM_INSTANCES_PATH = normpath(joinpath(
    REPO_ROOT, "data", "scratch", "elm", "instances.tsv"))
const DEFAULT_MOMAP_PATH = normpath(joinpath(REPO_ROOT, "data", "raw", "momap",
    "momap_current_2026-12-11.complete.instances.tdt"))
const DEFAULT_OUTPUT_DIR = normpath(joinpath(
    REPO_ROOT, "data", "scratch", "momap_comparison"))

# ===========================================================================
# MoMaP motif instances
# ===========================================================================
# MoMaP (Motif Map of the Proteome, Davey lab, https://slim-tools.org/momap/),
# "Motif Instances" export (`momap_current_<date>.complete.instances.tdt`):
# tab-separated, `###` comment lines, one row per motif instance.
#
# MoMaP has no "experimental / predicted" field: every instance is curated
# from the literature (PMIDs), PDB structures, ELM or IntAct (`sources`). The
# experimental motifs are those the curators assessed as true positives
# (`curator_assessment_logic`, as ELM `InstanceLogic`) with a reliable
# assessment (`curator_assessment_reliability`); a row with several
# assessments (`true positive;unknown`) is kept only when all of them are
# accepted.

"Columns of the MoMaP instances export used here."
const MOMAP_COLUMNS = (instance_id = "instance_id",
    accession = "motif_protein_uniprot_accession",
    start = "motif_start_residue_number", stop = "motif_end_residue_number",
    sequence = "motif_sequence", class_id = "specificity_id",
    class_name = "specificity_name", sources = "sources",
    logic = "curator_assessment_logic",
    reliability = "curator_assessment_reliability",
    species = "motif_species_common", pmids = "pmid_ids", pdbs = "pdb_ids")

"ELM class type of an `ELMIdentifier` (`LIG`, `DOC`, `DEG`, `MOD`, `TRG`, `CLV`)."
elm_type(identifier) = uppercase(first(split(string(identifier), "_")))

"UniProt accession without the canonical isoform suffix `-1`."
normalize_accession(accession) = replace(strip(string(accession)), r"-1$" => "")

"`;`-separated values of a cell (empty for `missing`)."
function cell_values(cell)
    ismissing(cell) ? String[] :
    [String(strip(v)) for v in split(string(cell), ";"; keepempty = false)]
end

"MoMaP instances export (`.tdt`, TSV, `.gz` accepted) as a table of strings."
function read_momap(path::AbstractString)::DataFrame
    bytes = read(path)
    endswith(lowercase(path), ".gz") && (bytes = transcode(GzipDecompressor, bytes))
    table = DataFrame(CSV.File(IOBuffer(bytes); delim = '\t', comment = "#",
        types = String))
    missing_columns = setdiff(collect(values(MOMAP_COLUMNS)), names(table))
    isempty(missing_columns) ||
        throw(ArgumentError("Not a MoMaP instances export: missing columns $(join(missing_columns, ", "))."))
    table
end

"""
    momap_instances(table; logic, reliability, sources)

Experimental MoMaP instances (`accession`, `start`, `stop` and the MoMaP
fields), and the filtering counts. A row is kept when all its curator
assessments are in `logic` and all its reliabilities in `reliability`; when
`sources` is not empty, at least one of its sources must be in it.
"""
function momap_instances(table::AbstractDataFrame; logic, reliability, sources)
    c = MOMAP_COLUMNS
    counts = Dict("rows" => nrow(table), "logic" => 0, "reliability" => 0,
        "sources" => 0, "no_position" => 0)
    rows = DataFrame(accession = String[], start = Int[], stop = Int[],
        instance_id = String[], class_id = String[], class_name = String[],
        sources = String[], species = String[], sequence = String[],
        logic = String[], reliability = String[])
    for row in eachrow(table)
        row_logic, row_reliability = cell_values(row[c.logic]),
        cell_values(row[c.reliability])
        if isempty(row_logic) || !all(in(logic), lowercase.(row_logic))
            counts["logic"] += 1
            continue
        end
        if isempty(row_reliability) || !all(in(reliability), lowercase.(row_reliability))
            counts["reliability"] += 1
            continue
        end
        row_sources = cell_values(row[c.sources])
        if !isempty(sources) && !any(in(sources), row_sources)
            counts["sources"] += 1
            continue
        end
        start = tryparse(Int, coalesce(row[c.start], ""))
        stop = tryparse(Int, coalesce(row[c.stop], ""))
        if ismissing(row[c.accession]) || start === nothing || stop === nothing ||
           stop < start
            counts["no_position"] += 1
            continue
        end
        text(column) = coalesce(row[column], "")
        push!(rows,
            (normalize_accession(row[c.accession]), start, stop, text(c.instance_id),
                text(c.class_id), text(c.class_name), text(c.sources), text(c.species),
                text(c.sequence), text(c.logic), text(c.reliability)))
    end
    counts["kept"] = nrow(rows)
    (instances = rows, counts = counts)
end

"""
    elm_instances(path)

ELM true positive instances (`InstanceLogic` = true positive), one row per
accession: `accession`, `start`, `stop`, `class_id` (`ELMIdentifier`), `type`.
"""
function elm_instances(path::AbstractString)::DataFrame
    raw = DataFrame(CSV.File(path; delim = '\t', comment = "#", types = String))
    kept = filter(
        row -> lowercase(_strip_wrapping_quotes(coalesce(row.InstanceLogic, ""))) ==
               "true positive", raw)
    expanded = _expand_elm_instances_by_accessions(kept)
    table = DataFrame(accession = normalize_accession.(expanded.protein_id),
        start = expanded.start, stop = expanded[!, :end],
        class_id = expanded.ELMIdentifier)
    table.type = elm_type.(table.class_id)
    unique(table)
end

# ===========================================================================
# Comparison (same accession and exactly the same bounds)
# ===========================================================================

"""
    universe_filter(instances, proteins, universe)

Instances of one universe: `all` (every accession), `dataset` (dataset
proteins, bounds inside the sequence) or `dataset_disorder` (instance entirely
in DisProt disordered residues, as for `Label_SLiM`).
"""
function universe_filter(instances::AbstractDataFrame, proteins, universe::Symbol)
    universe == :all && return copy(instances)
    filter(instances) do row
        protein = get(proteins, row.accession, nothing)
        protein === nothing && return false
        n = length(protein.labels)
        (1 <= row.start && row.stop <= n) || return false
        universe == :dataset || all(>=(1), protein.labels[row.start:row.stop])
    end
end

const CATEGORIES = ("shared", "elm_only", "momap_in_elm_other_type",
    "momap_other_bounds", "momap_new_region")
const MOMAP_ONLY = ("momap_in_elm_other_type", "momap_other_bounds", "momap_new_region")
const CATEGORY_LABELS = Dict("shared" => "same motif (exact bounds)",
    "elm_only" => "ELM only",
    "momap_in_elm_other_type" => "MoMaP only: ELM motif of another type",
    "momap_other_bounds" => "MoMaP only: other bounds",
    "momap_new_region" => "MoMaP only: new region")
const CATEGORY_COLORS = Dict("shared" => :seagreen, "elm_only" => :steelblue,
    "momap_in_elm_other_type" => :mediumpurple, "momap_other_bounds" => :goldenrod,
    "momap_new_region" => :darkorange)

"""
    compare_instances(elm, momap, elm_other)

One row per distinct instance (`accession`, `start`, `stop`) of ELM (selected
types) and MoMaP, with a category:

- `shared`: same accession and same bounds in ELM and MoMaP;
- `elm_only`: ELM true positive not in MoMaP;
- `momap_in_elm_other_type`: MoMaP motif with the bounds of an ELM true
  positive of a type not used by the pipeline (`elm_other`, e.g. MOD);
- `momap_other_bounds`: MoMaP motif overlapping an ELM instance with other
  bounds (the same motif region, differently delimited);
- `momap_new_region`: MoMaP motif overlapping no ELM instance (new motif).
"""
function compare_instances(elm::AbstractDataFrame, momap::AbstractDataFrame,
        elm_other::AbstractDataFrame)::DataFrame
    key(row) = (accession = row.accession, start = row.start, stop = row.stop)
    joined(values) = join(sort(unique(filter(!isempty, values))), ";")
    elm_classes = Dict(k => joined(g.class_id)
    for (k, g) in pairs(groupby(elm, [:accession, :start, :stop])))
    momap_groups = Dict(NamedTuple(k) => g
    for (k, g) in pairs(groupby(momap, [:accession, :start, :stop])))
    elm_classes = Dict(NamedTuple(k) => v for (k, v) in elm_classes)
    elm_other_keys = Set(key(r) for r in eachrow(elm_other))
    elm_by_protein = Dict(k.accession => collect(zip(g.start, g.stop))
    for (k, g) in pairs(groupby(elm, :accession)))
    table = DataFrame(accession = String[], start = Int[], stop = Int[],
        category = String[], elm_classes = Union{Missing, String}[],
        momap_classes = Union{Missing, String}[], momap_sources = Union{Missing, String}[],
        momap_ids = Union{Missing, String}[], species = Union{Missing, String}[],
        momap_sequence = Union{Missing, String}[])
    for k in sort!(collect(union(keys(elm_classes), keys(momap_groups)));
        by = k -> (k.accession, k.start, k.stop))
        in_elm, g = haskey(elm_classes, k), get(momap_groups, k, nothing)
        category = in_elm && g !== nothing ? "shared" :
                   in_elm ? "elm_only" :
                   k in elm_other_keys ? "momap_in_elm_other_type" :
                   any(((s, e),) -> s <= k.stop && k.start <= e,
            get(elm_by_protein, k.accession, Tuple{Int, Int}[])) ?
                   "momap_other_bounds" : "momap_new_region"
        momap_field(column) = g === nothing ? missing :
                              joined(vcat(cell_values.(g[!, column])...))
        push!(table,
            (k.accession, k.start, k.stop, category, get(elm_classes, k, missing),
                momap_field(:class_id), momap_field(:sources), momap_field(:instance_id),
                momap_field(:species),
                g === nothing ? missing : first(g.sequence)))
    end
    table
end

"""
    protein_summary(comparison, proteins)

Per dataset protein (instances entirely in DisProt disordered residues):
instances of each category and residues covered by ELM (selected types),
MoMaP and both, on the disordered and on the DisProt binding (label 2)
residues; `momap_new_positions`: residues MoMaP adds to ELM.
"""
function protein_summary(comparison::AbstractDataFrame, proteins)::DataFrame
    table = DataFrame([:protein_disprot_id => String[], :protein_id => String[],
        :n_disordered => Int[], :n_binding => Int[],
        (Symbol("n_" * c) => Int[] for c in CATEGORIES)...,
        :n_residues_elm => Int[], :n_residues_momap => Int[], :n_residues_union => Int[],
        :n_binding_elm => Int[], :n_binding_momap => Int[], :n_binding_union => Int[],
        :momap_new_positions => Union{Missing, String}[]])
    by_protein = Dict(k.accession => g for (k, g) in pairs(groupby(comparison, :accession)))
    for (protein_id, protein) in sort!(collect(proteins); by = first)
        labels = protein.labels
        n = length(labels)
        elm_mask, momap_mask = falses(n), falses(n)
        counts = Dict(c => 0 for c in CATEGORIES)
        rows = get(by_protein, protein_id, nothing)
        if rows !== nothing
            for row in eachrow(rows)
                counts[row.category] += 1
                row.category in ("shared", "elm_only") &&
                    (elm_mask[row.start:row.stop] .= true)
                row.category == "elm_only" ||
                    (momap_mask[row.start:row.stop] .= true)
            end
        end
        disordered, binding = labels .>= 1, labels .== 2
        union_mask = elm_mask .| momap_mask
        new_positions = findall(momap_mask .& .!elm_mask)
        push!(table,
            (protein.disprot_id, protein_id, count(disordered), count(binding),
                (counts[c] for c in CATEGORIES)...,
                count(elm_mask .& disordered), count(momap_mask .& disordered),
                count(union_mask .& disordered), count(elm_mask .& binding),
                count(momap_mask .& binding), count(union_mask .& binding),
                isempty(new_positions) ? missing : _format_position_ranges(new_positions)))
    end
    table
end

"Counts of each value, most frequent first."
function sorted_counts(values)
    counts = Dict{String, Int}()
    for value in values
        counts[string(value)] = get(counts, string(value), 0) + 1
    end
    sort!(collect(counts); by = p -> (-last(p), first(p)))
end

"`;`-joined sources of a MoMaP-only instance, as a provenance group."
function source_group(sources)
    values = cell_values(sources)
    "ELM" in values ? "listed in ELM" :
    values == ["MoMaP"] ? "MoMaP curation only" :
    values == ["PDB"] ? "PDB only" : join(values, " + ")
end

# ===========================================================================
# Plots
# ===========================================================================

const PLOT_DEFAULTS = (framestyle = :box, left_margin = 8Plots.mm,
    bottom_margin = 8Plots.mm, legend = :outerright, titlefontsize = 11)

"Instances per category in each universe (stacked bars)."
function plot_instances(counts::AbstractDataFrame, path::AbstractString)
    figure = plot(; xlabel = "", ylabel = "instances",
        title = "ELM true positives vs MoMaP experimental motifs (exact bounds)",
        size = (1200, 550), PLOT_DEFAULTS...)
    bottom = zeros(nrow(counts))
    for category in CATEGORIES
        values = Float64.(counts[!, category])
        bar!(figure, counts.universe, bottom .+ values; fillrange = copy(bottom),
            label = CATEGORY_LABELS[category], color = CATEGORY_COLORS[category],
            linewidth = 0)
        bottom .+= values
    end
    savefig(figure, path)
end

"Dataset proteins with a motif from ELM, MoMaP or both."
function plot_proteins(proteins::AbstractDataFrame, path::AbstractString)
    has_elm = (proteins.n_shared .+ proteins.n_elm_only) .> 0
    has_momap = sum(proteins[!, Symbol("n_" * c)] for c in ("shared", MOMAP_ONLY...)) .> 0
    has_shared = proteins.n_shared .> 0
    labels = ["ELM and MoMaP\n(≥ 1 same motif)", "ELM and MoMaP\n(no same motif)",
        "ELM only", "MoMaP only\n(new proteins)"]
    values = [count(has_shared), count(has_elm .& has_momap .& .!has_shared),
        count(has_elm .& .!has_momap), count(has_momap .& .!has_elm)]
    figure = bar(labels, values; legend = false, ylabel = "dataset proteins",
        color = [:seagreen, :mediumseagreen, :steelblue, :darkorange],
        title = "Dataset proteins with a SLiM in a DisProt disordered region",
        size = (1000, 550), series_annotations = text.(string.(values), 9, :bottom),
        ylims = (0, 1.15 * max(maximum(values), 1)),
        framestyle = :box, left_margin = 8Plots.mm, bottom_margin = 12Plots.mm)
    savefig(figure, path)
end

"Disordered and DisProt binding residues covered by ELM, MoMaP and both."
function plot_residues(proteins::AbstractDataFrame, path::AbstractString)
    groups = ["disordered residues", "DisProt binding residues"]
    elm = [sum(proteins.n_residues_elm), sum(proteins.n_binding_elm)]
    momap = [sum(proteins.n_residues_momap), sum(proteins.n_binding_momap)]
    both = [sum(proteins.n_residues_union), sum(proteins.n_binding_union)]
    figure = groupedbar(repeat(groups; outer = 3), vcat(elm, momap, both);
        group = repeat(["ELM", "MoMaP", "ELM ∪ MoMaP"]; inner = 2),
        color = repeat([:steelblue, :darkorange, :seagreen]; inner = 2),
        ylabel = "residues covered by a SLiM", size = (900, 550),
        title = "SLiM residues of the dataset proteins",
        ylims = (0, 1.15 * max(maximum(both), 1)), PLOT_DEFAULTS...)
    savefig(figure, path)
end

"Minimal grouped bars (no StatsPlots dependency)."
function groupedbar(xs, ys; group, color, kwargs...)
    categories = unique(xs)
    groups = unique(group)
    width = 0.8 / length(groups)
    figure = plot(; xticks = (1:length(categories), categories), kwargs...)
    for (g, name) in enumerate(groups)
        positions = [findfirst(==(x), categories) + (g - (length(groups) + 1) / 2) * width
                     for (x, gr) in zip(xs, group) if gr == name]
        values = [y for (y, gr) in zip(ys, group) if gr == name]
        bar!(figure, positions, values; bar_width = width, label = name,
            color = color[findfirst(==(name), group)], linewidth = 0,
            series_annotations = text.(string.(values), 8, :bottom))
    end
    figure
end

# ===========================================================================
# Command line
# ===========================================================================

function parse_command_line(args)
    settings = ArgParseSettings(
        description = """
Annex analysis: how many new short linear motifs could MoMaP (Motif Map of the
Proteome, https://slim-tools.org/momap/) add to the ELM true positive
instances used by 23_slim_motifs.jl?

Input: the MoMaP "Motif Instances" export
(momap_current_<date>.complete.instances.tdt). MoMaP has no experimental /
predicted field: the experimental motifs are those assessed by the curators as
true positives (curator_assessment_logic, --logic) with a reliable assessment
(curator_assessment_reliability, --reliability).

Two motifs are the same when they are on the same UniProt accession (-1
isoform suffix removed) with exactly the same bounds. Comparison in three
universes: all accessions, dataset proteins, and instances entirely in DisProt
disordered residues of the dataset proteins (those Label_SLiM uses). Outputs
in --output_dir.""")
    @add_arg_table! settings begin
        "--momap_path"
        help = "MoMaP motif instances export (.tdt, .gz accepted)."
        arg_type = String
        default = DEFAULT_MOMAP_PATH
        "--logic"
        help = "Accepted curator_assessment_logic values (comma-separated)."
        arg_type = String
        default = "true positive"
        "--reliability"
        help = "Accepted curator_assessment_reliability values (comma-separated)."
        arg_type = String
        default = "certain,likely"
        "--sources"
        help = "Keep only MoMaP instances with one of these sources (MoMaP, PDB, ELM, IntAct; comma-separated); empty: all."
        arg_type = String
        default = ""
        "--elm_types"
        help = "ELM class types of the true positive instances (those of 23_slim_motifs.jl by default)."
        arg_type = String
        default = "LIG,DOC,DEG"
        "--elm_instances_path"
        arg_type = String
        default = DEFAULT_ELM_INSTANCES_PATH
        "--dataset_path"
        arg_type = String
        default = DEFAULT_DATASET_PATH
        "--output_dir"
        arg_type = String
        default = DEFAULT_OUTPUT_DIR
    end
    parsed = parse_args(args, settings)
    split_list(text) = [String(strip(x)) for x in split(text, ","; keepempty = false)]
    (momap_path = normpath(parsed["momap_path"]),
        logic = lowercase.(split_list(parsed["logic"])),
        reliability = lowercase.(split_list(parsed["reliability"])),
        sources = split_list(parsed["sources"]),
        elm_types = uppercase.(split_list(parsed["elm_types"])),
        elm_instances_path = normpath(parsed["elm_instances_path"]),
        dataset_path = normpath(parsed["dataset_path"]),
        output_dir = normpath(parsed["output_dir"]))
end

function main()
    options = parse_command_line(ARGS)
    isfile(options.momap_path) ||
        throw(ArgumentError("MoMaP export not found: $(options.momap_path) (download \"Motif Instances\" from https://slim-tools.org/momap/ and give it with --momap_path)."))
    mkpath(options.output_dir)
    lines = String[]
    report(line) = (println(line); push!(lines, line))

    # MoMaP experimental motifs.
    raw = read_momap(options.momap_path)
    report("MoMaP curator_assessment_logic: " *
           join(["$(k) $(v)" for (k, v) in sorted_counts(raw[!, MOMAP_COLUMNS.logic])], ", "))
    report("MoMaP curator_assessment_reliability: " *
           join(
        ["$(k) $(v)"
         for (k, v) in sorted_counts(raw[!, MOMAP_COLUMNS.reliability])],
        ", "))
    momap = momap_instances(raw; logic = options.logic,
        reliability = options.reliability, sources = options.sources)
    report("MoMaP rows $(momap.counts["rows"]); kept $(momap.counts["kept"]) " *
           "(logic in [$(join(options.logic, ", "))], reliability in " *
           "[$(join(options.reliability, ", "))]); set aside: logic " *
           "$(momap.counts["logic"]), reliability $(momap.counts["reliability"]), " *
           "sources $(momap.counts["sources"]), no position $(momap.counts["no_position"]).")
    report("MoMaP experimental instances on isoforms (-2, ...): " *
           "$(count(a -> occursin('-', a), momap.instances.accession)); species: " *
           join(
               ["$(isempty(k) ? "unknown" : k) $(v)"
                for (k, v) in first(sorted_counts(momap.instances.species), 5)],
               ", "))
    _write_csv_gz(momap.instances,
        joinpath(options.output_dir, "momap_experimental_instances.csv.gz"))

    # ELM true positives: selected types, and the other types (MOD, TRG, CLV).
    elm_all = elm_instances(options.elm_instances_path)
    elm = elm_all[in.(elm_all.type, Ref(options.elm_types)), :]
    elm_other = elm_all[.!in.(elm_all.type, Ref(options.elm_types)), :]
    report("ELM true positive instances (accession × bounds): " *
           "$(nrow(unique(elm, [:accession, :start, :stop]))) of type " *
           "$(join(options.elm_types, ", ")), " *
           "$(nrow(unique(elm_other, [:accession, :start, :stop]))) of other types.")

    # Dataset proteins (canonical): DisProt residue labels.
    dataset = read_final_dataset_csv(options.dataset_path)
    proteins = Dict(String(row.protein_id) =>
                        (disprot_id = String(row.protein_disprot_id),
                            labels = _decode_residue_labels(string(row.residue_labels)))
    for row in eachrow(dataset))

    # Comparison per universe.
    universes = [(:all, "all accessions"), (:dataset, "dataset proteins"),
        (:dataset_disorder, "dataset, in DisProt disorder")]
    counts = DataFrame([:universe => String[], :n_elm => Int[], :n_momap => Int[],
        (Symbol(c) => Int[] for c in CATEGORIES)..., :n_proteins_elm => Int[],
        :n_proteins_momap => Int[]])
    tables = Dict{Symbol, DataFrame}()
    for (universe, name) in universes
        e = universe_filter(elm, proteins, universe)
        m = universe_filter(momap.instances, proteins, universe)
        o = universe_filter(elm_other, proteins, universe)
        table = compare_instances(e, m, o)
        tables[universe] = table
        n(category) = count(==(category), table.category)
        push!(counts,
            (name, nrow(unique(e, [:accession, :start, :stop])),
                nrow(unique(m, [:accession, :start, :stop])),
                (n(c) for c in CATEGORIES)..., length(unique(e.accession)),
                length(unique(m.accession))))
        report("$(name): ELM $(last(counts).n_elm), MoMaP $(last(counts).n_momap) " *
               "instances; " *
               join(["$(CATEGORY_LABELS[c]) $(n(c))" for c in CATEGORIES], ", ") * ".")
    end
    comparison = tables[:dataset_disorder]
    _write_csv_gz(tables[:all],
        joinpath(options.output_dir, "instance_comparison_all.csv.gz"))
    _write_csv_gz(comparison, joinpath(options.output_dir, "instance_comparison.csv.gz"))
    new_motifs = comparison[in.(comparison.category, Ref(MOMAP_ONLY)), :]
    _write_csv_gz(new_motifs, joinpath(options.output_dir, "momap_new_motifs.csv.gz"))
    summary = protein_summary(comparison, proteins)
    _write_csv_gz(summary, joinpath(options.output_dir, "protein_summary.csv.gz"))
    CSV.write(joinpath(options.output_dir, "instance_counts.csv"), counts)

    # Provenance and classes of the MoMaP motifs not in ELM (dataset, disorder).
    report("MoMaP motifs not in ELM (dataset, disorder) by source: " *
           join(
        ["$(k) $(v)"
         for (k, v) in sorted_counts(source_group.(new_motifs.momap_sources))],
        ", "))
    report("Most frequent classes of the new regions: " *
           join(
        ["$(k) $(v)"
         for (k, v) in first(
            sorted_counts(new_motifs.momap_classes[new_motifs.category .== "momap_new_region"]),
            10)],
        ", "))

    # Dataset proteins and residues.
    has_elm = (summary.n_shared .+ summary.n_elm_only) .> 0
    has_momap = sum(summary[!, Symbol("n_" * c)] for c in ("shared", MOMAP_ONLY...)) .> 0
    report("Dataset proteins with a motif in DisProt disorder: ELM $(count(has_elm)), " *
           "MoMaP $(count(has_momap)), both $(count(has_elm .& has_momap)) " *
           "(≥ 1 same motif: $(count(summary.n_shared .> 0))), MoMaP only (new " *
           "proteins) $(count(has_momap .& .!has_elm)), ELM only " *
           "$(count(has_elm .& .!has_momap)).")
    report("Disordered residues covered: ELM $(sum(summary.n_residues_elm)), MoMaP " *
           "$(sum(summary.n_residues_momap)), ELM ∪ MoMaP " *
           "$(sum(summary.n_residues_union)) (+" *
           "$(sum(summary.n_residues_union) - sum(summary.n_residues_elm)) residues).")
    report("DisProt binding residues covered (of $(sum(summary.n_binding))): ELM " *
           "$(sum(summary.n_binding_elm)), MoMaP $(sum(summary.n_binding_momap)), " *
           "ELM ∪ MoMaP $(sum(summary.n_binding_union)).")

    plot_instances(counts, joinpath(options.output_dir, "instances_per_category.png"))
    plot_proteins(summary, joinpath(options.output_dir, "dataset_proteins.png"))
    plot_residues(summary, joinpath(options.output_dir, "dataset_residues.png"))

    _write_artifact_readme(joinpath(options.output_dir, "README.md");
        title = "MoMaP vs ELM: new short linear motifs (annex)",
        description = """
Annex analysis (no change in the pipeline): how many short linear motifs the
experimental motifs of MoMaP (Motif Map of the Proteome,
https://slim-tools.org/momap/) add to the ELM true positive instances used by
23_slim_motifs.jl. MoMaP has no experimental / predicted field: experimental
motifs are those the curators assessed as true positives with a reliable
assessment. Two motifs are the same when they are on the same UniProt
accession (`-1` isoform suffix removed) with exactly the same bounds. A MoMaP
motif not in ELM is (in this order) an ELM true positive of another type
(e.g. MOD), the same region with other bounds (overlaps an ELM instance), or a
new region.

## Results

$(join("- " .* lines, "\n"))
""",
        script_relpath = _relpath_from_repo(@__FILE__),
        inputs = ["MoMaP motif instances" => _relpath_from_repo(options.momap_path),
            "ELM instances" => _relpath_from_repo(options.elm_instances_path),
            "Dataset" => _relpath_from_repo(options.dataset_path)],
        outputs = [
            "MoMaP experimental instances" => "momap_experimental_instances.csv.gz",
            "Instance comparison (dataset, DisProt disorder)" => "instance_comparison.csv.gz",
            "Instance comparison (all accessions)" => "instance_comparison_all.csv.gz",
            "MoMaP motifs not in ELM (dataset, disorder)" => "momap_new_motifs.csv.gz",
            "Per-protein summary" => "protein_summary.csv.gz",
            "Instance counts per universe" => "instance_counts.csv",
            "Plots" => "instances_per_category.png, dataset_proteins.png, dataset_residues.png"],
        parameters = [
            "MoMaP curator_assessment_logic" => join(options.logic, ", "),
            "MoMaP curator_assessment_reliability" => join(options.reliability, ", "),
            "MoMaP sources" =>
                isempty(options.sources) ? "all" :
                join(options.sources, ", "),
            "ELM class types" => join(options.elm_types, ", "),
            "ELM InstanceLogic" => "true positive",
            "Same motif" => "same accession, exactly the same start and end"],
        columns = [
            "category" => "shared, elm_only, momap_in_elm_other_type (bounds of an ELM true positive of a type not used), momap_other_bounds (overlaps an ELM instance), momap_new_region (overlaps no ELM instance)",
            "momap_sources" => "MoMaP sources of the instance (MoMaP curation, PDB, ELM, IntAct)",
            "n_residues_elm / _momap / _union" => "DisProt disordered residues covered by the motifs of ELM, MoMaP, both",
            "n_binding_elm / _momap / _union" => "DisProt binding residues (label 2) covered",
            "momap_new_positions" => "residues covered by MoMaP and not by ELM"])
    println("Outputs in $(options.output_dir)")
end

main()
