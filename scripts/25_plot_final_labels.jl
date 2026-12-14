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
                         _mutated_positions,
                         _parse_label_vector,
                         _parse_residue_ranges,
                         _relpath_from_repo,
                         _write_csv_gz,
                         read_final_dataset_csv

const REPO_ROOT = normpath(joinpath(@__DIR__, ".."))
const DERIVED = joinpath(REPO_ROOT, "data", "derived")
# Dataset entries of 22_chemical_shift_labels.jl: every dataset protein
# (canonical) plus the mutation entries seen in PDB structures (script 20) or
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
  Label_chemical_shift_disorder and the final Label_aggregate_all_disorder;
- binding (0 grey, 1 red): DisProt, UniProt (Label_Uniprot binding sites),
  Label_PDB_binding, Label_chemical_shift_binding, Label_SLiM and the final
  Label_aggregate_all_binding.

Proteins are chosen per source combination (`sources` column of
final_labels_sources.csv.gz), those with the most disordered residues covered
by at least two binding sources first. PNGs are written to
<output_dir>/<combination>/<protein_disprot_id>_<entry_id>.png (entry_id = protein_id,
<protein_id>_<mutations> for a mutation entry, <protein_id>_orthologue_<n> for an
orthologue entry), with
selected_proteins.csv.gz listing them.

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
        output_dir = normpath(parsed["output_dir"])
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
    protein_tracks(protein_id, entry_id, details, residue_labels, rows)

Label tracks of one entry, `(disorder, binding)`, each on the `[0, 1]` scale
(`NaN` = not covered; UniProt gives no vote on the variant residues of a
mutation or orthologue entry). Disorder: DisProt, NMR and final. Binding:
DisProt, UniProt, PDB, NMR, SLiM and final (binding on DisProt disordered
residues).
"""
function protein_tracks(protein_id::AbstractString, entry_id::AbstractString, details,
        residue_labels, rows)
    mutated = Set(_mutated_positions(details))
    n = length(residue_labels)
    in_idr = [label >= 1 for label in residue_labels]
    nmr_row = get(rows.chemical_shift, entry_id, nothing)
    final_row = rows.final[entry_id]
    nmr_name = nmr_row === nothing ? "Chemical shift (none)" :
               "Chemical shift ($(nmr_row.n_free_lists) free, $(nmr_row.n_pairs) pairs)"
    nmr(column) = nmr_row === nothing ? fill(NaN, n) :
                  _parse_label_vector(nmr_row[column])

    disorder = Pair{String, Vector{Float64}}[
        "DisProt" => Float64.(in_idr),
        nmr_name => nmr(:Label_chemical_shift_disorder),
        "Final (Label_aggregate_all_disorder)" => _parse_label_vector(final_row.Label_aggregate_all_disorder)]

    # DisProt: 1 on binding residues, 0 on the other disordered residues.
    binding = Pair{String, Vector{Float64}}[
        "DisProt" => [in_idr[p] ? Float64(residue_labels[p] == 2) : NaN for p in 1:n]]
    # UniProt: 1 in a binding site on a disordered residue, 0 on the other ones.
    uniprot_row = get(rows.uniprot, protein_id, nothing)
    sites = uniprot_row === nothing ? Int[] :
            _parse_residue_ranges(uniprot_row.residues_binding_in_uniprot)
    if isempty(sites)
        push!(binding, "UniProt (no binding site)" => fill(NaN, n))
    else
        uniprot = [in_idr[p] ? 0.0 : NaN for p in 1:n]
        for p in sites
            1 <= p <= n && in_idr[p] && (uniprot[p] = 1.0)
        end
        for p in mutated
            1 <= p <= n && (uniprot[p] = NaN)
        end
        push!(binding, "UniProt" => uniprot)
    end
    pdb_row = get(rows.aggregated, entry_id, nothing)
    push!(binding,
        pdb_row === nothing ? "PDB (none used)" => fill(NaN, n) :
        "PDB ($(pdb_row.n_pdb) entries)" =>
            _parse_label_vector(pdb_row.Label_PDB_binding))
    push!(binding, nmr_name => nmr(:Label_chemical_shift_binding))
    slim_row = get(rows.slim, entry_id, nothing)
    push!(binding,
        "SLiM (ELM)" =>
            slim_row === nothing ? fill(NaN, n) :
            _parse_label_vector(slim_row.Label_SLiM))
    push!(binding,
        "Final (Label_aggregate_all_binding)" =>
            _parse_label_vector(final_row.Label_aggregate_all_binding))
    (disorder = disorder, binding = binding)
end

"""
    track_heatmap(tracks, colors, colorbar_title; title = "")

Heatmap of label tracks on `[0, 1]` (rows: sources; columns: residues), with a
thick separator above the last (final) track.
"""
function track_heatmap(tracks, colors, colorbar_title::AbstractString; title = "")
    matrix = permutedims(reduce(hcat, last.(tracks)))
    n_tracks, n_positions = size(matrix)
    panel = heatmap(1:n_positions, 1:n_tracks, matrix;
        c = colors, clims = (0, 1), colorbar = true, colorbar_title = colorbar_title,
        yflip = true, yticks = (1:n_tracks, first.(tracks)), ytickfontsize = 8,
        xlabel = "UniProt position", title = title, titlefontsize = 10,
        background_color_inside = :white, framestyle = :box)
    hline!(panel, collect(0.5:1:(n_tracks + 0.5)); color = :white, lw = 2, label = false)
    hline!(panel, [n_tracks - 0.5]; color = :black, lw = 2, label = false)
    panel
end

"""
    plot_protein(title, tracks, output_path)

Two panels for one entry: disorder tracks (grey to gold) above binding tracks
(grey to red), both on `[0, 1]`.
"""
function plot_protein(title::AbstractString, tracks, output_path::AbstractString)
    n_positions = length(last(first(tracks.disorder)))
    n_disorder, n_binding = length(tracks.disorder), length(tracks.binding)
    figure = plot(
        track_heatmap(tracks.disorder, DISORDER_COLORS, "disorder (0 grey · 1 gold)";
            title = "$(title)   disorder   (white = not covered)"),
        track_heatmap(tracks.binding, BINDING_COLORS, "binding (0 grey · 1 red)";
            title = "binding (on disordered residues)");
        layout = grid(2, 1; heights = [n_disorder, n_binding] ./ (n_disorder + n_binding)),
        size = (clamp(3n_positions, 1000, 3200), 260 + 40 * (n_disorder + n_binding)),
        left_margin = 55Plots.mm, bottom_margin = 8Plots.mm, right_margin = 8Plots.mm)
    savefig(figure, output_path)
    nothing
end

function main()
    options = parse_command_line(ARGS)
    dataset = read_final_dataset_csv(options.dataset_path)
    sources = read_strings(options.final_sources_path)
    rows = (uniprot = rows_by_protein(read_strings(options.uniprot_binding_sites_path)),
        aggregated = rows_by_entry(read_strings(options.aggregated_labels_path)),
        chemical_shift = rows_by_entry(read_strings(options.chemical_shift_labels_path)),
        slim = rows_by_entry(read_strings(options.slim_labels_path)),
        final = rows_by_entry(read_strings(options.final_labels_path)))
    residue_labels = Dict(_entry_id(row) => _decode_residue_labels(
                              string(row.residue_labels))
    for row in eachrow(dataset))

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
            title = ismissing(entry.details) ? "$(row.protein_disprot_id) / $(protein_id)" :
                    "$(row.protein_disprot_id) / $(entry.entry_id) $(entry.state) $(entry.details)"
            plot_protein(title, tracks, png)
            push!(selected,
                (combination, rank, row.protein_disprot_id, protein_id, entry...,
                    row.n_disordered_int, row.n_multi, _relpath_from_repo(png)))
        end
        println("$(combination): $(min(n_found, n_wanted)) PNG in $(folder)")
    end
    _write_csv_gz(selected, joinpath(options.output_dir, "selected_proteins.csv.gz"))
    println("Selected proteins listed in $(joinpath(options.output_dir, "selected_proteins.csv.gz"))")
    nothing
end

main()
