#!/usr/bin/env julia

import Pkg
Pkg.activate(@__DIR__)
Pkg.instantiate()

using ArgParse
using CSV
using DataFrames
using Plots
using IDRBindingDataset:
                         _decode_residue_labels,
                         _entry_columns,
                         _entry_id,
                         _entry_details,
                         _entry_state,
                         _format_position_ranges,
                         _mutated_positions,
                         _variant_identity,
                         _variant_region,
                         ENTRY_STATE_ENGINEERING,
                         VARIANT_REGIONS,
                         _parse_label_vector,
                         _parse_residue_ranges,
                         _parse_variants,
                         _relpath_from_repo,
                         _write_csv_gz,
                         read_final_dataset_csv

const REPO_ROOT = normpath(joinpath(@__DIR__, ".."))
const DERIVED = joinpath(REPO_ROOT, "data", "derived")
# Dataset entries of 22_chemical_shift_labels.jl: every dataset protein
# (canonical) plus the engineering mutations seen in PDB structures (script 20) or
# BMRB entities (script 22), each with its sequence.
const DEFAULT_DATASET_PATH = normpath(joinpath(
    REPO_ROOT, "data", "derived", "chemical_shift_labels", "dataset_entries.csv.gz"))
const DEFAULT_UNIPROT_PATH = joinpath(DERIVED, "uniprot_binding_sites",
    "uniprot_binding_sites.csv.gz")
const DEFAULT_AGGREGATED_PATH = joinpath(DERIVED, "aggregated_labels",
    "aggregated_labels.csv.gz")
const DEFAULT_CHEMICAL_SHIFT_PATH = joinpath(DERIVED, "chemical_shift_labels",
    "chemical_shift_labels.csv.gz")
const DEFAULT_SLIM_PATH = normpath(joinpath(
    REPO_ROOT, "data", "scratch", "elm", "slim_labels", "slim_labels.csv.gz"))
const DEFAULT_FINAL_PATH = joinpath(DERIVED, "final_labels", "final_labels.csv.gz")
const DEFAULT_SOURCES_PATH = joinpath(DERIVED, "final_labels",
    "final_labels_sources.csv.gz")
# Plots are not versioned (data/scratch), one folder per source combination.
const DEFAULT_OUTPUT_DIR = normpath(joinpath(
    REPO_ROOT, "data", "scratch", "plots", "final_labels"))
# Engineering mutations whose labels differ from the canonical entry.
# A variant plot draws a dashed line per point mutation, up to this many.
const MAX_VARIANT_LINES = 10
const DEFAULT_VARIANT_OUTPUT_DIR = normpath(joinpath(
    REPO_ROOT, "data", "scratch", "plots", "variant_differences"))
# Source combination => number of proteins to plot.
const DEFAULT_GROUPS = "disprot;uniprot;pdb;chemical_shift;slim=10," *
                       "disprot;chemical_shift=20,disprot;slim=20," *
                       "disprot;uniprot;slim=10,disprot;pdb;chemical_shift;slim=20," *
                       "disprot;pdb;chemical_shift=3"
# Two separate [0, 1] scales (white = not covered): disorder 0 grey, 1 gold;
# binding 0 grey, 1 red.
const DISORDER_COLORS = cgrad([:grey80, :gold])
const BINDING_COLORS = cgrad([:grey80, :red])

"""
    parse_command_line(args)

Parse command-line options for the final-label plot script.
"""
function parse_command_line(args)
    settings = ArgParseSettings(
        description = """
One PNG per dataset entry with two panels, disorder and binding analysed
separately, each on a [0, 1] scale (white = not covered):
- disorder (0 grey ordered, 1 gold disordered): DisProt,
  Label_chemical_shift_disorder and the final Label_aggregate_all_disorder for
  entries with chemical shifts; DisProt alone, for information, otherwise
  (only NMR changes the disorder label);
- binding (0 grey, 1 red): DisProt, UniProt (Label_Uniprot binding sites),
  Label_PDB_binding, Label_chemical_shift_binding, Label_SLiM and the final
  Label_aggregate_all_binding.

Proteins are chosen per source combination (`sources` column of
final_labels_sources.csv.gz), those with the most disordered residues covered
by at least two binding sources first. PNGs are written to
<output_dir>/<combination>/<protein_disprot_id>_<entry_id>.png (entry_id = protein_id,
<protein_id>_engineering_<n> for an engineering mutation), with
selected_proteins.csv.gz listing them.

Variant differences (`--variant_output_dir`): one PNG per mutation or
engineering mutation whose final labels (disorder or binding) differ from those of
its canonical entry, in <variant_output_dir>/<variant_region>/ (binding,
disorder, order, complete); entries
with exactly the same labels are not drawn. Each source has a canonical row and
an entry row on the residues that differ (± 10); black crosses mark the entry
cells of a source whose value changed (covered on both sides: a segment
covered on one side only, e.g. deleted, is not marked; the aggregated final
rows are not marked); dashed blue lines mark the point mutations
an entry with at most $(MAX_VARIANT_LINES) of them; the title gives the region
of the variants and the identity to the canonical sequence. variant_differences.csv.gz lists them with the differing positions
and sources.

Run from repository root:
  julia scripts/25_plot_final_labels.jl

Choose the groups (combination=number, comma-separated):
  julia scripts/25_plot_final_labels.jl --groups "disprot;uniprot;pdb;chemical_shift;slim=10,disprot;chemical_shift=20"

The script activates and instantiates `scripts/Project.toml` internally.
""",
    )

    @add_arg_table! settings begin
        "--dataset_path"
        help = "Dataset entries CSV (gzip) from 22_chemical_shift_labels.jl (or 20_aggregated_labels.jl; the final dataset CSV also works: canonical entries only)."
        arg_type = String
        default = DEFAULT_DATASET_PATH
        "--uniprot_binding_sites_path"
        help = "UniProt binding sites CSV (18_uniprot_binding_sites.jl)."
        arg_type = String
        default = DEFAULT_UNIPROT_PATH
        "--aggregated_labels_path"
        help = "Aggregated labels CSV (20_aggregated_labels.jl)."
        arg_type = String
        default = DEFAULT_AGGREGATED_PATH
        "--chemical_shift_labels_path"
        help = "Chemical shift labels CSV (22_chemical_shift_labels.jl)."
        arg_type = String
        default = DEFAULT_CHEMICAL_SHIFT_PATH
        "--slim_labels_path"
        help = "SLiM labels CSV (23_slim_motifs.jl)."
        arg_type = String
        default = DEFAULT_SLIM_PATH
        "--final_labels_path"
        help = "Final labels CSV (24_final_labels.jl)."
        arg_type = String
        default = DEFAULT_FINAL_PATH
        "--final_sources_path"
        help = "Final label sources CSV (24_final_labels.jl)."
        arg_type = String
        default = DEFAULT_SOURCES_PATH
        "--groups"
        help = "Source combinations to plot with their number of proteins: `combination=n`, comma-separated."
        arg_type = String
        default = DEFAULT_GROUPS
        "--output_dir"
        help = "Output directory (one sub-folder per combination)."
        arg_type = String
        default = DEFAULT_OUTPUT_DIR
        "--variant_output_dir"
        help = "Output directory of the engineering mutations whose labels differ from the canonical entry."
        arg_type = String
        default = DEFAULT_VARIANT_OUTPUT_DIR
        "--no_variant_plots"
        help = "Do not draw the variant differences."
        action = :store_true
    end

    parsed = parse_args(args, settings)
    groups = Pair{String, Int}[]
    for item in split(parsed["groups"], ","; keepempty = false)
        combination, n = split(strip(item), "=")
        push!(groups, String(strip(combination)) => parse(Int, n))
    end
    (
        dataset_path = normpath(parsed["dataset_path"]),
        uniprot_binding_sites_path = normpath(parsed["uniprot_binding_sites_path"]),
        aggregated_labels_path = normpath(parsed["aggregated_labels_path"]),
        chemical_shift_labels_path = normpath(parsed["chemical_shift_labels_path"]),
        slim_labels_path = normpath(parsed["slim_labels_path"]),
        final_labels_path = normpath(parsed["final_labels_path"]),
        final_sources_path = normpath(parsed["final_sources_path"]),
        groups = groups,
        output_dir = normpath(parsed["output_dir"]),
        variant_output_dir = normpath(parsed["variant_output_dir"]),
        variant_plots = !parsed["no_variant_plots"]
    )
end

"Read a derived CSV with every column as `String`."
read_strings(path::AbstractString) = DataFrame(CSV.File(path; types = String))

"`protein_id => row` for a derived table."
rows_by_protein(table) = Dict(String(row.protein_id) => row for row in eachrow(table))

"`entry_id => row` for a derived table with entries (`protein_id` without)."
rows_by_entry(table) = Dict(_entry_id(row) => row for row in eachrow(table))

"Folder name of a source combination (`disprot;pdb` -> `disprot+pdb`)."
combination_folder(combination::AbstractString) = replace(combination, ";" => "+")

"""
    entry_vectors(protein_id, entry_id, details, residue_labels, rows)

Per-residue vectors of one entry on the `[0, 1]` scale (`NaN` = not covered):
`disprot_disorder`, `nmr_disorder` (`nothing` without chemical shifts),
`final_disorder`, `binding` (`source => vector` for DisProt, UniProt, PDB, NMR,
SLiM and Final; UniProt gives no vote on the variant residues of a mutation or
engineering mutation) and `names` (track names with their counts).
"""
function entry_vectors(protein_id::AbstractString, entry_id::AbstractString, details,
        residue_labels, rows)
    mutated = Set(_mutated_positions(details))
    n = length(residue_labels)
    in_idr = [label >= 1 for label in residue_labels]
    nmr_row = get(rows.chemical_shift, entry_id, nothing)
    final_row = rows.final[entry_id]
    nmr(column) = nmr_row === nothing ? fill(NaN, n) :
                  _parse_label_vector(nmr_row[column])

    # UniProt: 1 in a binding site on a disordered residue, 0 on the other ones.
    uniprot_row = get(rows.uniprot, protein_id, nothing)
    sites = uniprot_row === nothing ? Int[] :
            _parse_residue_ranges(uniprot_row.residues_binding_in_uniprot)
    uniprot = fill(NaN, n)
    if !isempty(sites)
        uniprot = [in_idr[p] ? 0.0 : NaN for p in 1:n]
        for p in sites
            1 <= p <= n && in_idr[p] && (uniprot[p] = 1.0)
        end
        for p in mutated
            1 <= p <= n && (uniprot[p] = NaN)
        end
    end
    pdb_row = get(rows.aggregated, entry_id, nothing)
    slim_row = get(rows.slim, entry_id, nothing)
    binding = [
        # DisProt: 1 on binding residues, 0 on the other disordered residues.
        "DisProt" => [in_idr[p] ? Float64(residue_labels[p] == 2) : NaN for p in 1:n],
        "UniProt" => uniprot,
        "PDB" =>
            pdb_row === nothing ? fill(NaN, n) :
            _parse_label_vector(pdb_row.Label_PDB_binding),
        "NMR" => nmr(:Label_chemical_shift_binding),
        "SLiM" =>
            slim_row === nothing ? fill(NaN, n) :
            _parse_label_vector(slim_row.Label_SLiM),
        "Final" => _parse_label_vector(final_row.Label_aggregate_all_binding)]
    names = Dict(
        "DisProt" => "DisProt",
        "UniProt" => isempty(sites) ? "UniProt (no binding site)" : "UniProt",
        "PDB" => pdb_row === nothing ? "PDB (none used)" :
                 "PDB ($(pdb_row.n_pdb) entries)",
        "NMR" =>
            nmr_row === nothing ? "Chemical shift (none)" :
            "Chemical shift ($(nmr_row.n_free_lists) free, $(nmr_row.n_pairs) pairs)",
        "SLiM" => "SLiM (ELM)",
        "Final" => "Final (Label_aggregate_all_binding)")
    (disprot_disorder = Float64.(in_idr),
        nmr_disorder = nmr_row === nothing ? nothing :
                       nmr(:Label_chemical_shift_disorder),
        final_disorder = _parse_label_vector(final_row.Label_aggregate_all_disorder),
        binding = binding, names = names)
end

"""
    protein_tracks(protein_id, entry_id, details, residue_labels, rows)

Label tracks of one entry, `(disorder, binding)`, each on the `[0, 1]` scale.
Disorder is analysed only with chemical shifts (DisProt, NMR, final);
without NMR the final disorder is the DisProt one, shown alone for
information. Binding: DisProt, UniProt, PDB, NMR, SLiM and final (binding on
DisProt disordered residues).
"""
function protein_tracks(protein_id::AbstractString, entry_id::AbstractString, details,
        residue_labels, rows)
    v = entry_vectors(protein_id, entry_id, details, residue_labels, rows)
    disorder = v.nmr_disorder === nothing ?
               Pair{String, Vector{Float64}}[
        "DisProt (information, no chemical shift)" => v.disprot_disorder] :
               Pair{String, Vector{Float64}}[
        "DisProt" => v.disprot_disorder,
        v.names["NMR"] => v.nmr_disorder,
        "Final (Label_aggregate_all_disorder)" => v.final_disorder]
    binding = Pair{String, Vector{Float64}}[v.names[source] => vector
                                            for (source, vector) in v.binding]
    (disorder = disorder, binding = binding)
end

"""
    track_heatmap(tracks, colors, colorbar_title; title = "", positions = nothing,
        final_separator = true, marks = Dict(), variant_positions = Int[])

Heatmap of label tracks on `[0, 1]` (rows: sources; columns: residues
`positions`, default all), with a thick separator above the last (final)
track. `marks` (`row => positions`) draws a black cross on the cells that
differ; `variant_positions` a dashed blue line on the variant residues.
"""
function track_heatmap(tracks, colors, colorbar_title::AbstractString; title = "",
        positions = nothing, final_separator::Bool = true, marks = Dict{Int, Vector{Int}}(),
        variant_positions = Int[])
    matrix = permutedims(reduce(hcat, last.(tracks)))
    positions = positions === nothing ? (1:size(matrix, 2)) : positions
    matrix = matrix[:, positions]
    n_tracks = size(matrix, 1)
    panel = heatmap(positions, 1:n_tracks, matrix;
        c = colors, clims = (0, 1), colorbar = true, colorbar_title = colorbar_title,
        yflip = true, yticks = (1:n_tracks, first.(tracks)), ytickfontsize = 8,
        xlabel = "UniProt position", title = title, titlefontsize = 10,
        background_color_inside = :white, framestyle = :box)
    hline!(panel, collect(0.5:1:(n_tracks + 0.5)); color = :white, lw = 2, label = false)
    final_separator &&
        hline!(panel, [n_tracks - 0.5]; color = :black, lw = 2, label = false)
    shown = filter(in(positions), variant_positions)
    isempty(shown) ||
        vline!(panel, shown; color = :blue, lw = 1.5, ls = :dash, label = false)
    for (row, columns) in marks
        columns = filter(in(positions), columns)
        isempty(columns) && continue
        scatter!(panel, columns, fill(row, length(columns)); marker = :xcross,
            color = :black, markersize = 4, label = false)
    end
    panel
end

"""
    plot_protein(title, tracks, output_path)

Two panels for one entry: disorder tracks (grey to gold; DisProt alone, for
information, without chemical shifts) above binding tracks (grey to red), both
on `[0, 1]`.
"""
function plot_protein(title::AbstractString, tracks, output_path::AbstractString)
    n_positions = length(last(first(tracks.disorder)))
    n_disorder, n_binding = length(tracks.disorder), length(tracks.binding)
    figure = plot(
        track_heatmap(tracks.disorder, DISORDER_COLORS, "disorder (0 grey · 1 gold)";
            title = "$(title)   disorder   (white = not covered)",
            final_separator = n_disorder > 1),
        track_heatmap(tracks.binding, BINDING_COLORS, "binding (0 grey · 1 red)";
            title = "binding (on disordered residues)");
        layout = grid(2, 1; heights = [n_disorder + 2, n_binding] ./
                                      (n_disorder + 2 + n_binding)),
        size = (clamp(3n_positions, 1000, 3200), 260 + 40 * (n_disorder + n_binding)),
        left_margin = 55Plots.mm, bottom_margin = 8Plots.mm, right_margin = 8Plots.mm)
    savefig(figure, output_path)
    nothing
end

"Same value on both sides (`NaN` = not covered; labels have 3 digits)."
function same_value(a::Real, b::Real)
    (isnan(a) && isnan(b)) ||
        (!isnan(a) && !isnan(b) && abs(a - b) < 1e-6)
end

"Positions where two label vectors differ (value changed, or covered on one side only)."
differing_positions(a, b) = [p for p in eachindex(a) if !same_value(a[p], b[p])]

"""
Positions covered on both sides with a different value: the crosses of the
variant plots (a segment covered on one side only, e.g. deleted or not
observed in the entry, is not marked).
"""
function changed_positions(a, b)
    [p
     for p in eachindex(a)
     if !isnan(a[p]) && !isnan(b[p]) && !same_value(a[p], b[p])]
end

"Identity to the canonical sequence as a percentage (`\"87.5 %\"`), empty when unknown."
function identity_text(identity)
    identity === missing || identity === nothing ? "" :
    "$(round(100 * identity; digits = 1)) %"
end

"""
    variant_differences(protein_id, entry, residue_labels, rows)

Compare an engineering mutation with the canonical entry of its protein:
positions where the final disorder and binding labels differ, sources whose
labels differ, and the variant positions. `nothing` without canonical entry.
"""
function variant_differences(protein_id::AbstractString, entry, residue_labels, rows)
    haskey(rows.final, protein_id) || return nothing
    canonical = entry_vectors(protein_id, protein_id, missing, residue_labels, rows)
    variant = entry_vectors(protein_id, entry.entry_id, entry.details, residue_labels, rows)
    disorder = differing_positions(canonical.final_disorder, variant.final_disorder)
    binding = differing_positions(last(canonical.binding[end]), last(variant.binding[end]))
    sources = [source
               for ((source, a), (_, b)) in zip(canonical.binding, variant.binding)
               if source != "Final" && !isempty(differing_positions(a, b))]
    nmr_a = something(canonical.nmr_disorder, fill(NaN, length(residue_labels)))
    nmr_b = something(variant.nmr_disorder, fill(NaN, length(residue_labels)))
    isempty(differing_positions(nmr_a, nmr_b)) || pushfirst!(sources, "NMR disorder")
    (canonical = canonical, variant = variant, disorder = disorder, binding = binding,
        sources = sources,
        # Point mutations only (substitutions): the dashed lines of the plots.
        variant_positions = sort!(unique!([v.position
                                           for v in _parse_variants(entry.details)
                                           if v.kind == :substitution])))
end

"""
    plot_variant(title, diff, n, output_path; flank = 10, identity = missing)

Canonical entry vs engineering mutation on the residues that differ
(± `flank`, point mutations included): for each source, a canonical row and
an entry row; black crosses on the entry cells of a source whose value changed
(covered on both sides; a segment covered on one side only, e.g. deleted, is
not marked; the aggregated final rows are never marked).
Dashed blue lines on the point mutations (substitutions) of an entry carrying
at most `MAX_VARIANT_LINES` of them, and its identity to the canonical
sequence (`identity`) next to its rows. Disorder rows only when one of the two
entries has chemical shifts (DisProt alone otherwise, for information).
"""
function plot_variant(title::AbstractString, diff, n::Integer,
        output_path::AbstractString; flank::Integer = 10, identity = missing)
    # A construct with dozens of variants would be a wall of dashed lines.
    lines = length(diff.variant_positions) <= MAX_VARIANT_LINES ?
            diff.variant_positions : Int[]
    focus = vcat(diff.disorder, diff.binding, filter(p -> 1 <= p <= n, lines))
    positions = max(1, minimum(focus) - flank):min(n, maximum(focus) + flank)
    c, v = diff.canonical, diff.variant
    entry_name = isempty(identity_text(identity)) ? "engineering" :
                 "engineering ($(identity_text(identity)))"
    legend = isempty(lines) ? "x = value changed" :
             "x = value changed, dashed = point mutation"

    pair_rows(name, a, b) = [
        "$(name) · canonical" => a, "$(name) · $(entry_name)" => b]
    disorder = Pair{String, Vector{Float64}}[
        "DisProt (information)" => c.disprot_disorder]
    disorder_marks = Dict{Int, Vector{Int}}()
    if c.nmr_disorder !== nothing || v.nmr_disorder !== nothing
        empty_vector = fill(NaN, n)
        append!(disorder,
            pair_rows("NMR", something(c.nmr_disorder, empty_vector),
                something(v.nmr_disorder, empty_vector)))
        disorder_marks[length(disorder)] = changed_positions(last(disorder[end - 1]),
            last(disorder[end]))
        # Final label: aggregated, never marked (each entry has its own sources).
        append!(disorder, pair_rows("Final", c.final_disorder, v.final_disorder))
    end
    binding = Pair{String, Vector{Float64}}[]
    binding_marks = Dict{Int, Vector{Int}}()
    for ((source, a), (_, b)) in zip(c.binding, v.binding)
        # Sources without data on the window are not drawn (final always).
        source == "Final" || any(!isnan, a[positions]) || any(!isnan, b[positions]) ||
            continue
        append!(binding, pair_rows(source, a, b))
        source == "Final" || (binding_marks[length(binding)] = changed_positions(a, b))
    end

    n_disorder, n_binding = length(disorder), length(binding)
    figure = plot(
        track_heatmap(disorder, DISORDER_COLORS, "disorder (0 grey · 1 gold)";
            title = "$(title)   disorder   ($(legend))",
            positions = positions, final_separator = false, marks = disorder_marks,
            variant_positions = lines),
        track_heatmap(binding, BINDING_COLORS, "binding (0 grey · 1 red)";
            title = "binding (on disordered residues)", positions = positions,
            final_separator = false, marks = binding_marks,
            variant_positions = lines);
        layout = grid(2, 1; heights = [n_disorder + 2, n_binding] ./
                                      (n_disorder + 2 + n_binding)),
        size = (clamp(12length(positions), 1000, 3200),
            260 + 36 * (n_disorder + n_binding)),
        left_margin = 55Plots.mm, bottom_margin = 8Plots.mm, right_margin = 8Plots.mm)
    savefig(figure, output_path)
    nothing
end

"""
    plot_variant_differences(final_table, residue_labels, rows, output_dir)

One PNG per engineering mutation whose final labels (disorder or
binding) differ from those of its canonical entry, in
`<output_dir>/<variant_region>/<protein_disprot_id>_<entry_id>.png` (`binding`,
`disorder`, `order` or `complete`, `other` when the region is unknown);
entries with exactly the same final labels are not drawn. Returns the table of
the entries drawn.
"""
function plot_variant_differences(final_table, residue_labels, rows,
        output_dir::AbstractString; identities = Dict{String, Float64}(),
        regions = Dict{String, String}())
    for region in vcat(collect(VARIANT_REGIONS), "other")
        rm(joinpath(output_dir, region); force = true, recursive = true)
    end
    table = DataFrame(protein_disprot_id = String[], protein_id = String[],
        entry_id = String[], state = String[], details = Union{Missing, String}[],
        n_disorder_differences = Int[], disorder_differences = Union{Missing, String}[],
        n_binding_differences = Int[], binding_differences = Union{Missing, String}[],
        n_value_changes = Int[], variant_region = String[],
        identity_to_canonical = Union{Missing, Float64}[],
        sources_differing = Union{Missing, String}[], png = String[])
    n_same = Ref(0)
    for row in eachrow(final_table)
        entry = _entry_columns(row)
        entry.state == ENTRY_STATE_ENGINEERING || continue
        protein_id = String(row.protein_id)
        labels = get(residue_labels, entry.entry_id, nothing)
        labels === nothing && continue
        diff = variant_differences(protein_id, entry, labels, rows)
        diff === nothing && continue
        if isempty(diff.disorder) && isempty(diff.binding)
            n_same[] += 1
            continue
        end
        # One folder per region of the variants.
        region = get(regions, entry.entry_id,
            something(_variant_region(entry.details, labels), "other"))
        folder = joinpath(output_dir, region)
        mkpath(folder)
        png = joinpath(folder, "$(row.protein_disprot_id)_$(entry.entry_id).png")
        identity = get(identities, entry.entry_id, missing)
        identity_part = isempty(identity_text(identity)) ? "" :
                        ", identity $(identity_text(identity))"
        title = "$(row.protein_disprot_id) / $(entry.entry_id) vs $(protein_id)   " *
                "$(region)$(identity_part), $(coalesce(entry.details, ""))"
        plot_variant(length(title) > 140 ? first(title, 137) * "..." : title,
            diff, length(labels), png; identity = identity)
        # Residues where a source (not the aggregated final label) changed value.
        empty_vector = fill(NaN, length(labels))
        n_changed = length(union(
            changed_positions(something(diff.canonical.nmr_disorder, empty_vector),
                something(diff.variant.nmr_disorder, empty_vector)),
            [changed_positions(a, b)
             for ((source, a), (_, b)) in zip(diff.canonical.binding, diff.variant.binding)
             if source != "Final"]...))
        ranges(p) = isempty(p) ? missing : _format_position_ranges(p)
        push!(table,
            (String(row.protein_disprot_id), protein_id, entry...,
                length(diff.disorder), ranges(diff.disorder), length(diff.binding),
                ranges(diff.binding), n_changed, region, identity,
                isempty(diff.sources) ? missing : join(diff.sources, ";"),
                _relpath_from_repo(png)))
    end
    println("Engineering mutations: $(nrow(table)) with labels different from the canonical entry (PNG in $(output_dir), one folder per region), $(n_same[]) with exactly the same labels (not drawn).")
    for region in sort(unique(table.variant_region))
        println("  ", rpad(region, 10), count(==(region), table.variant_region))
    end
    table
end

function main()
    options = parse_command_line(ARGS)
    dataset = read_final_dataset_csv(options.dataset_path)
    sources = read_strings(options.final_sources_path)
    final_table = read_strings(options.final_labels_path)
    rows = (uniprot = rows_by_protein(read_strings(options.uniprot_binding_sites_path)),
        aggregated = rows_by_entry(read_strings(options.aggregated_labels_path)),
        chemical_shift = rows_by_entry(read_strings(options.chemical_shift_labels_path)),
        slim = rows_by_entry(read_strings(options.slim_labels_path)),
        final = rows_by_entry(final_table))
    residue_labels = Dict(_entry_id(row) => _decode_residue_labels(
                              string(row.residue_labels))
    for row in eachrow(dataset))
    # Engineering mutations: identity to the canonical sequence on their
    # covered positions and region of their variants (recomputed for older
    # entries files).
    identities = Dict{String, Float64}()
    regions = Dict{String, String}()
    for row in eachrow(dataset)
        _entry_state(row) == ENTRY_STATE_ENGINEERING || continue
        entry_id = _entry_id(row)
        region = "variant_region" in names(dataset) && !ismissing(row.variant_region) ?
                 String(row.variant_region) :
                 _variant_region(_entry_details(row),
            _decode_residue_labels(string(row.residue_labels)))
        ismissing(region) || (regions[entry_id] = region)
        "observed_positions" in names(dataset) || continue
        identity = "identity_to_canonical" in names(dataset) &&
                   !ismissing(row.identity_to_canonical) ?
                   (row.identity_to_canonical isa AbstractString ?
                    parse(Float64, row.identity_to_canonical) :
                    Float64(row.identity_to_canonical)) :
                   _variant_identity(_entry_details(row), row.observed_positions)
        ismissing(identity) || (identities[entry_id] = identity)
    end

    # Disordered residues covered by at least two binding sources: most informative first.
    sources.n_multi = [sum(parse(Int, row[c])
                       for c in (:n_2_sources, :n_3_sources, :n_4_sources, :n_5_sources))
                       for row in eachrow(sources)]
    sources.n_disordered_int = parse.(Int, sources.n_disordered)

    selected = DataFrame(group = String[], rank = Int[], protein_disprot_id = String[],
        protein_id = String[], entry_id = String[], state = String[],
        details = Union{Missing, String}[], n_disordered = Int[], n_multi_source = Int[],
        png = String[])
    for (combination, n_wanted) in options.groups
        candidates = sort(sources[sources.sources .== combination, :],
            [:n_multi, :n_disordered_int, :protein_disprot_id];
            rev = [true, true, false])
        n_found = nrow(candidates)
        n_found < n_wanted &&
            println("$(combination): only $(n_found) proteins (asked $(n_wanted)).")
        folder = joinpath(options.output_dir, combination_folder(combination))
        rm(folder; force = true, recursive = true)
        n_found > 0 && mkpath(folder)
        for (rank, row) in enumerate(eachrow(first(candidates, n_wanted)))
            protein_id = String(row.protein_id)
            entry = _entry_columns(row)
            name = "$(row.protein_disprot_id)_$(entry.entry_id)"
            png = joinpath(folder, "$(name).png")
            tracks = protein_tracks(protein_id, entry.entry_id, entry.details,
                residue_labels[entry.entry_id], rows)
            identity = identity_text(get(identities, entry.entry_id, missing))
            title = ismissing(entry.details) ?
                    "$(row.protein_disprot_id) / $(protein_id)" :
                    "$(row.protein_disprot_id) / $(entry.entry_id) " *
                    "$(get(regions, entry.entry_id, "engineering"))" *
                    "$(isempty(identity) ? "" : ", identity $(identity)"), $(entry.details)"
            plot_protein(title, tracks, png)
            push!(selected,
                (combination, rank, row.protein_disprot_id, protein_id, entry...,
                    row.n_disordered_int, row.n_multi, _relpath_from_repo(png)))
        end
        println("$(combination): $(min(n_found, n_wanted)) PNG in $(folder)")
    end
    _write_csv_gz(selected, joinpath(options.output_dir, "selected_proteins.csv.gz"))
    println("Selected proteins listed in $(joinpath(options.output_dir, "selected_proteins.csv.gz"))")

    if options.variant_plots
        variants = plot_variant_differences(final_table, residue_labels, rows,
            options.variant_output_dir; identities = identities, regions = regions)
        mkpath(options.variant_output_dir)
        variants_path = joinpath(options.variant_output_dir, "variant_differences.csv.gz")
        _write_csv_gz(variants, variants_path)
        println("Variant entries with different labels listed in $(variants_path)")
    end
    nothing
end

main()
