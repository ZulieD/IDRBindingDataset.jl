#!/usr/bin/env julia

import Pkg
Pkg.activate(@__DIR__)
Pkg.instantiate()

using ArgParse
using CSV
using DataFrames
using IDRBindingDataset:
                         FINAL_LABEL_SOURCES,
                         _FINAL_LABELS_COLUMN_DEFINITIONS,
                         _FINAL_LABEL_SOURCES_COLUMN_DEFINITIONS,
                         _relpath_from_repo,
                         _write_artifact_readme,
                         _write_csv_gz,
                         build_final_labels_table,
                         SLIM_SINGLE_WEIGHT,
                         read_final_dataset_csv,
                         remove_files

const REPO_ROOT = normpath(joinpath(@__DIR__, ".."))
# Dataset entries of 22_chemical_shift_labels.jl: every dataset protein
# (canonical) plus the mutation entries seen in PDB structures (script 20) or
# BMRB entities (script 22), each with its sequence.
const DEFAULT_DATASET_PATH = normpath(joinpath(
    REPO_ROOT, "data", "derived", "chemical_shift_labels", "dataset_entries.csv.gz"))
const DEFAULT_UNIPROT_PATH = normpath(joinpath(
    REPO_ROOT, "data", "derived", "uniprot_binding_sites", "uniprot_binding_sites.csv.gz"))
const DEFAULT_AGGREGATED_PATH = normpath(joinpath(
    REPO_ROOT, "data", "derived", "aggregated_labels", "aggregated_labels.csv.gz"))
const DEFAULT_CHEMICAL_SHIFT_PATH = normpath(joinpath(
    REPO_ROOT, "data", "derived", "chemical_shift_labels", "chemical_shift_labels.csv.gz"))
const DEFAULT_SLIM_PATH = normpath(joinpath(
    REPO_ROOT, "data", "scratch", "elm", "slim_labels", "slim_labels.csv.gz"))
const DEFAULT_OUTPUT_DIR = normpath(joinpath(REPO_ROOT, "data", "derived", "final_labels"))
const DEFAULT_OUTPUT_FILENAME = "final_labels.csv.gz"
const DEFAULT_SOURCES_FILENAME = "final_labels_sources.csv.gz"

"""
    parse_command_line(args)

Parse command-line options for the final-label script.
"""
function parse_command_line(args)
    settings = ArgParseSettings(
        description = """
Combine the five binding evidence sources into final residue labels, one row
per dataset entry keyed by `protein_disprot_id`, `protein_id` and `entry_id`
(canonical protein or mutation of 20_aggregated_labels.jl /
22_chemical_shift_labels.jl; PDB, chemical shift and SLiM labels are read for
the entry, UniProt sites give no vote on variant residues):
DisProt labels, UniProt binding sites (18_uniprot_binding_sites.jl), PDB
contacts (`Label_PDB_binding`, 20_aggregated_labels.jl) and chemical shifts
(`Label_chemical_shift_disorder` and `Label_chemical_shift_binding`,
22_chemical_shift_labels.jl) and ELM short linear motifs (`Label_SLiM`,
23_slim_motifs.jl).

Per residue, disorder and binding are aggregated separately (two labels in
[0, 1], no combined [0, 2] label; only DisProt and NMR vote on disorder):
  Label_aggregate_all_disorder d = mean disorder vote of DisProt (0/1) and NMR
                               (0.5 when DisProt says disordered and NMR ordered)
  Label_aggregate_all_binding  b = x / n over the n binding sources covering the
                               residue (1/5 each when all five cover it), on d > 0

Run from repository root:
  julia scripts/24_final_labels.jl

Complete example:
  julia scripts/24_final_labels.jl --dataset_path data/derived/chemical_shift_labels/dataset_entries.csv.gz --uniprot_binding_sites_path data/derived/uniprot_binding_sites/uniprot_binding_sites.csv.gz --aggregated_labels_path data/derived/aggregated_labels/aggregated_labels.csv.gz --chemical_shift_labels_path data/derived/chemical_shift_labels/chemical_shift_labels.csv.gz --slim_labels_path data/scratch/elm/slim_labels/slim_labels.csv.gz --output_dir data/derived/final_labels

The script activates and instantiates `scripts/Project.toml` internally.
""",
    )

    @add_arg_table! settings begin
        "--dataset_path"
        help = "Dataset entries CSV (gzip) from 22_chemical_shift_labels.jl (or 20_aggregated_labels.jl; the final dataset CSV also works: canonical entries only)."
        arg_type = String
        default = DEFAULT_DATASET_PATH
        "--uniprot_binding_sites_path"
        help = "Input UniProt binding sites CSV (gzip) from 18_uniprot_binding_sites.jl."
        arg_type = String
        default = DEFAULT_UNIPROT_PATH
        "--aggregated_labels_path"
        help = "Input aggregated labels CSV (gzip) from 20_aggregated_labels.jl."
        arg_type = String
        default = DEFAULT_AGGREGATED_PATH
        "--chemical_shift_labels_path"
        help = "Input chemical shift labels CSV (gzip) from 22_chemical_shift_labels.jl."
        arg_type = String
        default = DEFAULT_CHEMICAL_SHIFT_PATH
        "--slim_labels_path"
        help = "Input SLiM labels CSV (gzip) from 23_slim_motifs.jl."
        arg_type = String
        default = DEFAULT_SLIM_PATH
        "--slim_weight"
        help = "Single weight of the SLiM vote in the binding label (e.g. $(SLIM_SINGLE_WEIGHT) for 1/5, the share of one source among five): SLiM then keeps that weight wherever it votes and the other covering sources share the rest. Empty (default): SLiM counts as one source among the covering ones."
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
        aggregated_labels_path = normpath(parsed["aggregated_labels_path"]),
        chemical_shift_labels_path = normpath(parsed["chemical_shift_labels_path"]),
        slim_labels_path = normpath(parsed["slim_labels_path"]),
        slim_weight = isempty(strip(parsed["slim_weight"])) ? nothing :
                      parse(Float64, strip(parsed["slim_weight"])),
        output_dir = normpath(parsed["output_dir"])
    )
end

"""
    read_string_csv(path, columns)

Read a derived CSV with `columns` forced to `String`.
"""
function read_string_csv(path::AbstractString, columns)
    DataFrame(CSV.File(path; types = Dict(column => String for column in columns)))
end

function main()
    options = parse_command_line(ARGS)
    output_path = joinpath(options.output_dir, DEFAULT_OUTPUT_FILENAME)
    sources_path = joinpath(options.output_dir, DEFAULT_SOURCES_FILENAME)
    readme_path = joinpath(options.output_dir, "README.md")
    remove_files([output_path, sources_path, readme_path])

    dataset = read_final_dataset_csv(options.dataset_path)
    uniprot = read_string_csv(options.uniprot_binding_sites_path,
        [:protein_disprot_id, :protein_id, :residues_binding_in_uniprot])
    aggregated = read_string_csv(options.aggregated_labels_path,
        [:protein_disprot_id, :protein_id, :entry_id, :Label_PDB_binding])
    chemical_shift = read_string_csv(options.chemical_shift_labels_path,
        [:protein_disprot_id, :protein_id, :entry_id, :Label_chemical_shift_binding])

    slim = read_string_csv(options.slim_labels_path,
        [:protein_disprot_id, :protein_id, :entry_id, :Label_SLiM])

    result = build_final_labels_table(dataset, uniprot, aggregated, chemical_shift,
        slim; slim_weight = options.slim_weight)
    table, sources = result.table, result.sources
    _write_csv_gz(table, output_path)
    _write_csv_gz(sources, sources_path)

    n_mutations = count(==("mutation"), table.state)
    source_counts = [name => count(s -> name in split(s, ";"), sources.sources)
                     for name in FINAL_LABEL_SOURCES]
    combination_counts = sort!(combine(groupby(sources, :sources), nrow => :n), :n;
        rev = true)
    coverage = [
        "Disordered residues (d > 0)" => sum(sources.n_disordered),
        "DisProt / NMR disorder disagreement (0 < d < 1)" =>
            sum(sources.n_partial_disorder),
        "Disordered for NMR only" => sum(sources.n_nmr_only_disorder),
        "Disordered residues, DisProt only binding source" => sum(sources.n_1_source),
        "Disordered residues, 2 sources" => sum(sources.n_2_sources),
        "Disordered residues, 3 sources" => sum(sources.n_3_sources),
        "Disordered residues, 4 sources" => sum(sources.n_4_sources),
        "Disordered residues, 5 sources" => sum(sources.n_5_sources)]

    _write_artifact_readme(readme_path;
        title = "Final Residue Binding Labels (DisProt, UniProt, PDB, Chemical Shift, SLiM)",
        description = """
One row per dataset entry: the `canonical` entry of each protein and its
`mutation` entries (`details`: variants seen in PDB structures,
script 20, or BMRB entities, script 22, on the DisProt binding region ± flank,
or every variant of a construct below the identity filter; structures and
entities carrying exactly the same variants share an entry, `variant_region`
says where they sit); PDB and chemical shift labels computed for the entry, SLiM instances
of the protein; UniProt binding sites give no vote on variant residues. Each vector column has one value per residue of the UniProt
sequence. Disorder `d` is the mean disorder vote of DisProt (`0`/`1`)
and NMR (`Label_chemical_shift_disorder`, when evaluable). On residues with
`d > 0`, binding `b = x / n` where `n` is the number of sources covering the
residue and `x` the sum of their binding votes: DisProt (`1` if labelled binding), UniProt (`1` inside a binding
site only; elsewhere UniProt is not counted in `n`), PDB (`Label_PDB_binding`,
fraction of used PDB entries in contact with a heteromeric partner), chemical
shift (`Label_chemical_shift_binding`, fraction of free/bound pairs calling the
residue binding) and SLiM (`Label_SLiM`, `1` inside a true-positive ELM
instance, `0` on the other DisProt disordered residues).
$(options.slim_weight === nothing ? "Each covering source weighs the same (`1/5` when all five cover the residue)" : "SLiM keeps a single weight of $(options.slim_weight) wherever it votes and the other covering sources share the rest (`--slim_weight`)"); residues with `d = 0` get no binding value. Disorder and binding are
two separate labels in `[0, 1]`: an NMR ordered call lowers `d`, never `b`
(no combined `[0, 2]` label). `$(DEFAULT_SOURCES_FILENAME)` lists, per entry, the sources
available, DisProt/NMR disorder disagreements and how many disordered residues
are covered by 1 to 5 binding sources.
""",
        script_relpath = _relpath_from_repo(joinpath(@__DIR__, "24_final_labels.jl")),
        inputs = ["Dataset" => _relpath_from_repo(options.dataset_path),
            "UniProt binding sites" =>
                _relpath_from_repo(options.uniprot_binding_sites_path),
            "Aggregated labels (PDB)" => _relpath_from_repo(options.aggregated_labels_path),
            "Chemical shift labels" =>
                _relpath_from_repo(options.chemical_shift_labels_path),
            "SLiM labels" => _relpath_from_repo(options.slim_labels_path)],
        outputs = vcat(
            [
                DEFAULT_OUTPUT_FILENAME => "$(nrow(table)) entries ($(n_mutations) mutations)",
                DEFAULT_SOURCES_FILENAME => "$(nrow(sources)) entries"],
            ["Entries with source $(name)" => n for (name, n) in source_counts],
            coverage),
        parameters = [
            "Source weighting" => options.slim_weight === nothing ?
                                 "equal, 1/n over the sources covering the residue" :
                                 "SLiM at a single weight of $(options.slim_weight); the other covering sources share $(1 - options.slim_weight)",
            "Final label" => "disorder + binding"],
        columns = vcat(_FINAL_LABELS_COLUMN_DEFINITIONS,
            ["($(DEFAULT_SOURCES_FILENAME)) $(column)" => definition
             for (column, definition) in _FINAL_LABEL_SOURCES_COLUMN_DEFINITIONS]))

    println("Final labels written to $(output_path) (entries=$(nrow(table)), mutations=$(n_mutations)).")
    println("Entries per source:")
    for (name, n) in source_counts
        println("  ", rpad(name, 16), n)
    end
    println("Entries per source combination:")
    for row in eachrow(combination_counts)
        println("  ", rpad(row.sources, 40), row.n)
    end
    println("Disordered residues per number of covering sources:")
    for (label, n) in coverage
        println("  ", rpad(label, 50), n)
    end
    nothing
end

main()
