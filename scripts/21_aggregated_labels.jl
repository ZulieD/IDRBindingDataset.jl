#!/usr/bin/env julia

import Pkg
Pkg.activate(@__DIR__)
Pkg.instantiate()

using ArgParse
using CSV
using DataFrames
using Plots
using IDRBindingDataset:
                         BINDING_REGION_FLANK,
                         PDB_CONTACT_MIN_MAPPING_IDENTITY,
                         ENTRY_STATE_MUTATION,
                         PDB_LABEL_MAX_RESOLUTION,
                         _AGGREGATED_LABELS_COLUMN_DEFINITIONS,
                         _parse_label_vector,
                         _relpath_from_repo,
                         _write_artifact_readme,
                         _write_csv_gz,
                         build_aggregated_labels_table,
                         QUALITY_NO_ORDER_REASONS,
                         structure_quality_lookup,
                         build_dataset_entries,
                         read_final_dataset_csv,
                         remove_files

const REPO_ROOT = normpath(joinpath(@__DIR__, ".."))
const DEFAULT_DATASET_PATH = normpath(joinpath(
    REPO_ROOT, "data", "dataset", "cluster_dataset_labels.csv.gz"))
const DEFAULT_UNIPROT_PATH = normpath(joinpath(
    REPO_ROOT, "data", "derived", "uniprot_binding_sites", "uniprot_binding_sites.csv.gz"))
const DEFAULT_CONTACTS_PATH = normpath(joinpath(
    REPO_ROOT, "data", "derived", "pdb_contacts", "pdb_contacts.csv.gz"))
# Structure quality of 20_structure_quality.jl: verdict per PDB entry.
const DEFAULT_STRUCTURE_QUALITY_PATH = normpath(joinpath(
    REPO_ROOT, "data", "derived", "structure_quality", "structure_quality.csv.gz"))
const DEFAULT_OUTPUT_DIR = normpath(joinpath(
    REPO_ROOT, "data", "derived", "aggregated_labels"))
const DEFAULT_OUTPUT_FILENAME = "aggregated_labels.csv.gz"
const DEFAULT_PDB_LOG_FILENAME = "aggregated_labels_pdb_log.csv.gz"
# Dataset entries (canonical + mutations) read by scripts 22 to 26.
const DEFAULT_ENTRIES_FILENAME = "dataset_entries.csv.gz"
# Binding labels on [0, 1]: 0 grey, 1 red (white = not covered).
const BINDING_COLORS = cgrad([:grey80, :red])

"""
    parse_command_line(args)

Parse command-line options for the aggregated-label script.
"""
function parse_command_line(args)
    settings = ArgParseSettings(
        description = """
Aggregate DisProt labels, UniProt binding sites (18_uniprot_binding_sites.jl)
and heteromeric PDB contacts (19_pdb_contacts.jl) into residue-level binding
labels. One row per entry with at least one used PDB entry, keyed by
`protein_disprot_id`, `protein_id` and `entry_id`: the `canonical` entry
(PDB entries identical to UniProt on the DisProt binding region ±
`--binding_flank` residues) and one `mutation` entry per set of
mutations seen there in PDB structures (`details`, e.g. `L27P;A30G`;
`sequence` carrying the mutations). PDB entries below `--min_identity` are
mutations as well, carrying every variant of their construct:
those carrying exactly the same ones share an entry
(`<protein_id>_mutation_<n>`, `details` = all their variants,
`observed_positions`, `identity_to_canonical`) when they observe at least
`--mutation_min_binding_residues` DisProt binding residues
(`--no_mutations` to discard them). `variant_region` says where the variants
sit (`binding`, `disorder`, `order`, `complete`).
`dataset_entries.csv.gz` lists every
dataset protein (canonical) plus the mutations, with
their sequence: scripts 22 to 26 analyse each entry as a protein of its own.

PDB entries are filtered here: status (`ok`, plus homo-oligomers with
`--keep_pdb_without_partner`) and quality (`--max_resolution`,
`--drop_no_resolution`, `--drop_no_info`) and PDB/UniProt sequence identity
(`--min_identity` overall; mutated residues outside the DisProt binding
region ± `--binding_flank` are not counted). Redundant PDB entries of one
entry (exactly the same contacts on DisProt binding residues, label `2`) are
counted once: the one with the most observed residues, then the best resolution
(`--keep_duplicates` to count them all); PDB entries with different contacts
are all kept. PDB contacts only give a binding vote
on DisProt binding residues (label `2`; `--pdb_binding_scope disorder` for all
DisProt disordered residues, labels `1`/`2`).

Run from repository root:
  julia scripts/21_aggregated_labels.jl

Complete example:
  julia scripts/21_aggregated_labels.jl --dataset_path data/dataset/cluster_dataset_labels.csv.gz --uniprot_binding_sites_path data/derived/uniprot_binding_sites/uniprot_binding_sites.csv.gz --pdb_contacts_path data/derived/pdb_contacts/pdb_contacts.csv.gz --max_resolution 5.0 --min_identity 0.95 --binding_flank 3 --plot_dir data/scratch/plots/aggregated_labels --output_dir data/derived/aggregated_labels

The script activates and instantiates `scripts/Project.toml` internally.
""",
    )

    @add_arg_table! settings begin
        "--dataset_path"
        help = "Input final dataset CSV (gzip)."
        arg_type = String
        default = DEFAULT_DATASET_PATH
        "--uniprot_binding_sites_path"
        help = "Input UniProt binding sites CSV (gzip) from 18_uniprot_binding_sites.jl."
        arg_type = String
        default = DEFAULT_UNIPROT_PATH
        "--pdb_contacts_path"
        help = "Input PDB contacts CSV (gzip) from 19_pdb_contacts.jl."
        arg_type = String
        default = DEFAULT_CONTACTS_PATH
        "--structure_quality_path"
        help = "Structure quality table of 20_structure_quality.jl: its verdict decides whether a PDB entry is kept, in place of --max_resolution, for every entry it covers. Empty to use --max_resolution alone. The default file is used when it exists."
        arg_type = String
        default = DEFAULT_STRUCTURE_QUALITY_PATH
        "--keep_quality_not_evaluable"
        help = "Keep every structure the review could not judge, whatever the reason (by default only those it did not judge for want of ordered residues are kept; the others are dropped with the reason `quality_not_evaluable`)."
        action = :store_true
        "--drop_without_order_residues"
        help = "Drop the structures the review did not judge for want of ordered residues (kept by default: that is what a construct covering only a disordered region looks like)."
        action = :store_true
        "--max_resolution"
        help = "Use PDB entries with resolution strictly below this value (Å); only for the entries the structure quality table does not cover."
        arg_type = Float64
        default = PDB_LABEL_MAX_RESOLUTION
        "--drop_no_resolution"
        help = "Do not use PDB entries without resolution (e.g. NMR)."
        action = :store_true
        "--drop_no_info"
        help = "Do not use PDB entries absent from the PDB quality table."
        action = :store_true
        "--min_identity"
        help = "Do not use PDB entries whose PDB/UniProt sequence identity is below this value."
        arg_type = Float64
        default = PDB_CONTACT_MIN_MAPPING_IDENTITY
        "--no_mutations"
        help = "Discard the PDB entries below --min_identity instead of grouping them into mutations."
        action = :store_true
        "--mutation_min_binding_residues"
        help = "DisProt binding residues (label 2) an mutation below the identity filter must observe."
        arg_type = Int
        default = 1
        "--pdb_binding_scope"
        help = "Residues where PDB contacts give a binding vote: `binding` (DisProt label 2) or `disorder` (DisProt labels 1 and 2)."
        arg_type = String
        default = "binding"
        range_tester = in(("binding", "disorder"))
        "--keep_duplicates"
        help = "Count every PDB entry, even those with exactly the same contacts on DisProt binding residues."
        action = :store_true
        "--binding_flank"
        help = "Mutations on DisProt binding residues extended by this many residues on each side define mutation entries (other mutated residues are not counted)."
        arg_type = Int
        default = BINDING_REGION_FLANK
        "--keep_pdb_without_partner"
        help = "Also use PDB entries without heteromeric partner (observed residues, no contact)."
        action = :store_true
        "--plot_dir"
        help = "Directory for one PNG per protein (empty: no plots)."
        arg_type = String
        default = ""
        "--output_dir"
        help = "Output directory for the CSV files and their README."
        arg_type = String
        default = DEFAULT_OUTPUT_DIR
    end

    parsed = parse_args(args, settings)
    (
        dataset_path = normpath(parsed["dataset_path"]),
        uniprot_binding_sites_path = normpath(parsed["uniprot_binding_sites_path"]),
        pdb_contacts_path = normpath(parsed["pdb_contacts_path"]),
        structure_quality_path = isempty(strip(parsed["structure_quality_path"])) ?
                                 nothing : normpath(parsed["structure_quality_path"]),
        keep_quality_not_evaluable = parsed["keep_quality_not_evaluable"],
        drop_without_order_residues = parsed["drop_without_order_residues"],
        max_resolution = Float64(parsed["max_resolution"]),
        keep_no_resolution = !parsed["drop_no_resolution"],
        keep_no_info = !parsed["drop_no_info"],
        keep_pdb_without_partner = parsed["keep_pdb_without_partner"],
        min_identity = Float64(parsed["min_identity"]),
        binding_flank = parsed["binding_flank"],
        remove_duplicates = !parsed["keep_duplicates"],
        pdb_binding_scope = Symbol(parsed["pdb_binding_scope"]),
        group_mutations = !parsed["no_mutations"],
        mutation_min_binding_residues = parsed["mutation_min_binding_residues"],
        plot_dir = isempty(parsed["plot_dir"]) ? nothing : normpath(parsed["plot_dir"]),
        output_dir = normpath(parsed["output_dir"])
    )
end

"""
    plot_protein_labels(row, output_path)

Draw the binding tracks of one aggregated-labels row on the `[0, 1]` scale
(white = not covered): DisProt binding (`1` on binding residues, `0` on the
other disordered residues), `Label_Uniprot_binding` and `Label_PDB_binding`.
"""
function plot_protein_labels(row, output_path::AbstractString)
    disprot = _parse_label_vector(row.disprot)
    tracks = [
        "DisProt binding" => [d == 2 ? 1.0 : d == 1 ? 0.0 : NaN for d in disprot],
        (row.has_uniprot ? "Label_Uniprot_binding" :
         "Label_Uniprot_binding (no annotation)") =>
            _parse_label_vector(row.Label_Uniprot_binding),
        "Label_PDB_binding ($(row.n_pdb) PDB)" =>
            _parse_label_vector(row.Label_PDB_binding)
    ]
    matrix = permutedims(reduce(hcat, last.(tracks)))
    n_tracks, n_positions = size(matrix)
    figure = heatmap(1:n_positions, 1:n_tracks, matrix;
        c = BINDING_COLORS, clims = (0, 1), colorbar = true,
        colorbar_title = "binding (0 grey · 1 red)",
        yflip = true, yticks = (1:n_tracks, first.(tracks)), ytickfontsize = 8,
        xlabel = "UniProt position",
        title = "$(row.protein_disprot_id) / $(row.entry_id)   (white = not covered)",
        size = (clamp(3n_positions, 1000, 3200), 160 + 40n_tracks),
        left_margin = 45Plots.mm, bottom_margin = 8Plots.mm, right_margin = 8Plots.mm,
        background_color_inside = :white, framestyle = :box)
    hline!(figure, collect(0.5:1:(n_tracks + 0.5)); color = :white, lw = 2, label = false)
    savefig(figure, output_path)
    nothing
end

function main()
    options = parse_command_line(ARGS)
    output_path = joinpath(options.output_dir, DEFAULT_OUTPUT_FILENAME)
    pdb_log_path = joinpath(options.output_dir, DEFAULT_PDB_LOG_FILENAME)
    entries_path = joinpath(options.output_dir, DEFAULT_ENTRIES_FILENAME)
    readme_path = joinpath(options.output_dir, "README.md")
    remove_files([output_path, pdb_log_path, entries_path, readme_path])

    dataset = read_final_dataset_csv(options.dataset_path)
    uniprot = DataFrame(CSV.File(options.uniprot_binding_sites_path;
        types = Dict(:protein_disprot_id => String, :protein_id => String,
            :residues_binding_in_uniprot => String)))
    contacts = DataFrame(CSV.File(options.pdb_contacts_path;
        types = Dict(:protein_disprot_id => String, :protein_id => String,
            :PDB => String, :status => String, :quality_category => String,
            :resolution => Float64, :identity => Float64, :mismatch_positions => String,
            :mutations => String, :partner_sequences => String,
            :resolved_positions => String,
            :contact_positions => String)))

    # Structure quality (script 20): its verdict replaces the resolution filter
    # for the PDB entries it covers.
    quality = nothing
    if options.structure_quality_path !== nothing
        if isfile(options.structure_quality_path)
            quality_table = DataFrame(CSV.File(options.structure_quality_path;
                stringtype = String))
            quality = structure_quality_lookup(quality_table)
            n_no_order = count(in(QUALITY_NO_ORDER_REASONS), quality_table.reason)
            println("Structure quality read from $(options.structure_quality_path): ",
                "$(length(quality)) PDB entries (",
                "$(count(==("discarded"), quality_table.verdict)) discarded, ",
                "$(count(==("not_evaluable"), quality_table.verdict)) not evaluable",
                options.keep_quality_not_evaluable ? ", all kept here; " : "; ",
                "$(n_no_order) not judged for want of ordered residues",
                options.drop_without_order_residues ? ", dropped here)" : ", kept here)")
        else
            println("Structure quality table not found ",
                "($(options.structure_quality_path)): the resolution filter alone ",
                "decides (run 20_structure_quality.jl first).")
        end
    end

    result = build_aggregated_labels_table(dataset, uniprot, contacts;
        max_resolution = options.max_resolution,
        structure_quality = quality,
        quality_drop_reasons = options.drop_without_order_residues ?
                               QUALITY_NO_ORDER_REASONS : (),
        quality_accept_not_evaluable = options.keep_quality_not_evaluable,
        keep_no_resolution = options.keep_no_resolution,
        keep_no_info = options.keep_no_info,
        keep_pdb_without_partner = options.keep_pdb_without_partner,
        min_identity = options.min_identity, binding_flank = options.binding_flank,
        remove_duplicates = options.remove_duplicates,
        pdb_binding_scope = options.pdb_binding_scope,
        group_mutations = options.group_mutations,
        mutation_min_binding_residues = options.mutation_min_binding_residues)
    table, pdb_log = result.table, result.pdb_log

    _write_csv_gz(table, output_path)
    _write_csv_gz(pdb_log, pdb_log_path)
    entries = build_dataset_entries(dataset, table)
    _write_csv_gz(entries, entries_path)
    n_mutation_entries = count(==(ENTRY_STATE_MUTATION), entries.state)

    if options.plot_dir !== nothing
        mkpath(options.plot_dir)
        for row in eachrow(table)
            try
                plot_protein_labels(row,
                    joinpath(options.plot_dir, "$(row.protein_disprot_id)_$(row.entry_id).png"))
            catch err
                println("Plot failed for $(row.protein_disprot_id): $(sprint(showerror, err))")
            end
        end
    end

    reason_counts = sort!(combine(groupby(pdb_log, :reason), nrow => :n), :reason)
    _write_artifact_readme(readme_path;
        title = "Residue Binding Labels Aggregated Per DisProt Protein",
        description = """
One row per entry with at least one used PDB entry: the `canonical` entry of a
DisProt protein (PDB entries identical to UniProt on the DisProt binding region
± $(options.binding_flank) residues) and one `mutation` entry per
set of mutations seen there in PDB structures (`details`; `sequence` carries
them).
$(options.group_mutations ? "PDB entries below the identity filter are mutations as well, carrying every variant of their construct: those carrying exactly the same ones share an entry, when they observe at least $(options.mutation_min_binding_residues) DisProt binding residue(s)." : "PDB entries below the identity filter are discarded.") Every mutation is numbered (`<protein_id>_mutation_<n>`) and carries `variant_region` (`binding`, `disorder`, `order` or `complete`), `observed_positions` and `identity_to_canonical`.
Each vector column
has one value per residue of the UniProt sequence (`NaN` = not covered).
PDB evidence counts, for each residue, the used PDB entries where it is
observed (`pdb_N`) and the fraction where it contacts a heteromeric partner
(`Label_PDB_binding`); contacts only give a binding vote on
$(options.pdb_binding_scope == :binding ? "DisProt binding residues (label `2`)" :
  "DisProt disordered residues (labels `1`/`2`)"). Combined final labels are computed in a later step.
`$(DEFAULT_PDB_LOG_FILENAME)` records, for every protein/PDB pair of the
contacts table, the entry it goes to, whether it was used and why
(`duplicate`: exactly the same contacts on DisProt binding residues as the kept
PDB entry `duplicate_of`). `$(DEFAULT_ENTRIES_FILENAME)` is the dataset with
one row per entry (all dataset proteins as `canonical`, plus the
`mutation` entries with their sequence), read by scripts 22 to 26.
""",
        script_relpath = _relpath_from_repo(joinpath(@__DIR__, "21_aggregated_labels.jl")),
        inputs = vcat(["Dataset" => _relpath_from_repo(options.dataset_path),
                "UniProt binding sites" =>
                    _relpath_from_repo(options.uniprot_binding_sites_path),
                "PDB contacts" => _relpath_from_repo(options.pdb_contacts_path)],
            quality === nothing ? Pair{String, String}[] :
            ["Structure quality" =>
             _relpath_from_repo(options.structure_quality_path)]),
        outputs = vcat(
            [
                DEFAULT_OUTPUT_FILENAME => "$(nrow(table)) entries ($(count(==("canonical"), table.state)) canonical, $(count(==(ENTRY_STATE_MUTATION), table.state)) mutations)",
                DEFAULT_PDB_LOG_FILENAME => "$(nrow(pdb_log)) protein/PDB pairs",
                DEFAULT_ENTRIES_FILENAME => "$(nrow(entries)) entries ($(n_mutation_entries) mutations)"],
            ["PDB pairs: $(row.reason)" => row.n for row in eachrow(reason_counts)]),
        parameters = vcat(
            quality === nothing ? Pair{String, Any}[] :
            Pair{String, Any}["Structure quality (script 20)" => "verdict of the B-factor / Q-score review (central 90 %, one-sided) in place of the resolution filter for the $(length(quality)) PDB entries it covers",
                "Structures the review could not judge" => options.keep_quality_not_evaluable ?
                                                          "all kept" :
                                                          "kept when no ordered residue to judge, dropped otherwise",
                "Structures without an ordered residue" => options.drop_without_order_residues ?
                                                           "dropped" : "kept"],
            Pair{String, Any}["Maximum resolution (Å, strict)" => options.max_resolution,
            "Use PDB without resolution" => options.keep_no_resolution,
            "Use PDB absent from quality table" => options.keep_no_info,
            "Use PDB without heteromeric partner" => options.keep_pdb_without_partner,
            "Minimum PDB/UniProt identity" => options.min_identity,
            "Mutation entries from DisProt binding residues ± (residues)" =>
                options.binding_flank,
            "Remove duplicate PDB entries" => options.remove_duplicates,
            "Mutations (PDB below the identity filter)" =>
                options.group_mutations,
            "Mutations: minimum DisProt binding residues observed" =>
                options.mutation_min_binding_residues,
            "PDB binding vote on" =>
                options.pdb_binding_scope == :binding ?
                "DisProt binding residues (label 2)" :
                "DisProt disordered residues (labels 1/2)"]),
        columns = _AGGREGATED_LABELS_COLUMN_DEFINITIONS)

    println("PDB pairs per reason:")
    for row in eachrow(reason_counts)
        println("  ", rpad(row.reason, 34), row.n)
    end
    println("Aggregated labels written to $(output_path) (entries=$(nrow(table)): canonical=$(count(==("canonical"), table.state)), mutations=$(count(==(ENTRY_STATE_MUTATION), table.state)); PDB pairs used=$(count(pdb_log.used))/$(nrow(pdb_log))).")
    println("Dataset entries written to $(entries_path) (entries=$(nrow(entries)), mutations=$(n_mutation_entries)).")
    nothing
end

main()
