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
# Continuous colour scale on [0, 2]: 0 grey, 1 gold, 2 red (white = not covered).
const LABEL_COLORS = cgrad([:grey80, :gold, :red], [0.0, 0.5, 1.0])

"""
    parse_command_line(args)

Parse command-line options for the final-label plot script.
"""
function parse_command_line(args)
    settings = ArgParseSettings(
        description = """
One PNG per dataset entry with the label tracks of every source on a common [0, 2]
scale (0 grey ordered, 1 gold disordered, 2 red binding, white not covered):
DisProt, UniProt, PDB (Label_PDB), chemical shift (Label_chemical_shift),
SLiM (2 on motif residues) and the final Label_aggregate_all.

Proteins are chosen per source combination (`sources` column of
final_labels_sources.csv.gz), those with the most disordered residues covered
by at least two binding sources first. PNGs are written to
<output_dir>/<combination>/<protein_disprot_id>_<entry_id>.png (entry_id = protein_id, or
<protein_id>_<mutations> for a mutation entry of 20_aggregated_labels.jl), with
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

Label tracks of one entry on the common `[0, 2]` scale (`NaN` = not covered;
UniProt gives no vote on the mutated residues of a mutation entry).
"""
function protein_tracks(protein_id::AbstractString, entry_id::AbstractString, details,
        residue_labels, rows)
    mutated = Set(_mutated_positions(details))
    n = length(residue_labels)
    disorder = [label >= 1 for label in residue_labels]
    tracks = Pair{String, Vector{Float64}}["DisProt" => Float64.(residue_labels)]

    # UniProt: 0 ordered, 1 disordered, 2 binding site on a disordered residue.
    uniprot_row = get(rows.uniprot, protein_id, nothing)
    sites = uniprot_row === nothing ? Int[] :
            _parse_residue_ranges(uniprot_row.residues_binding_in_uniprot)
    if isempty(sites)
        push!(tracks, "UniProt (no binding site)" => fill(NaN, n))
    else
        uniprot = [disorder[p] ? 1.0 : 0.0 for p in 1:n]
        for p in sites
            1 <= p <= n && disorder[p] && (uniprot[p] = 2.0)
        end
        for p in mutated
            1 <= p <= n && (uniprot[p] = NaN)
        end
        push!(tracks, "UniProt" => uniprot)
    end

    pdb_row = get(rows.aggregated, entry_id, nothing)
    push!(tracks,
        pdb_row === nothing ? "PDB (none used)" => fill(NaN, n) :
        "PDB ($(pdb_row.n_pdb) entries)" => _parse_label_vector(pdb_row.Label_PDB))

    nmr_row = get(rows.chemical_shift, entry_id, nothing)
    push!(tracks,
        nmr_row === nothing ? "Chemical shift (none)" => fill(NaN, n) :
        "Chemical shift ($(nmr_row.n_free_lists) free, $(nmr_row.n_pairs) pairs)" =>
            _parse_label_vector(nmr_row.Label_chemical_shift))

    # SLiM: 2 inside a true-positive ELM instance, 1 on the other DisProt
    # disordered residues.
    slim_row = get(rows.slim, entry_id, nothing)
    slim = slim_row === nothing ? fill(NaN, n) :
           [isnan(v) ? NaN : 1.0 + v for v in _parse_label_vector(slim_row.Label_SLiM)]
    push!(tracks, "SLiM (ELM)" => slim)

    final_row = rows.final[entry_id]
    push!(tracks, "Final (Label_aggregate_all)" =>
        _parse_label_vector(final_row.Label_aggregate_all))
    tracks
end

"""
    plot_protein(title, tracks, output_path)

Heatmap of the label tracks of one protein (rows: sources; columns: residues).
"""
function plot_protein(title::AbstractString, tracks, output_path::AbstractString)
    matrix = permutedims(reduce(hcat, last.(tracks)))
    n_tracks, n_positions = size(matrix)
    figure = heatmap(1:n_positions, 1:n_tracks, matrix;
        c = LABEL_COLORS, clims = (0, 2), colorbar = true,
        colorbar_title = "label (0 grey · 1 gold · 2 red)",
        yflip = true, yticks = (1:n_tracks, first.(tracks)), ytickfontsize = 8,
        xlabel = "UniProt position", title = "$(title)   (white = not covered)",
        size = (clamp(3n_positions, 1000, 3200), 160 + 40n_tracks),
        left_margin = 55Plots.mm, bottom_margin = 8Plots.mm, right_margin = 8Plots.mm,
        background_color_inside = :white, framestyle = :box)
    # Thick separator above the final track.
    hline!(figure, collect(0.5:1:(n_tracks + 0.5)); color = :white, lw = 2, label = false)
    hline!(figure, [n_tracks - 0.5]; color = :black, lw = 2, label = false)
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
                    "$(row.protein_disprot_id) / $(protein_id) mutation $(entry.details)"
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
