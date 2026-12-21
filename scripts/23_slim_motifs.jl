#!/usr/bin/env julia

import Pkg
Pkg.activate(@__DIR__)
Pkg.instantiate()

using ArgParse
using CSV
using DataFrames
using IDRBindingDataset:
                         SLIM_DEFAULT_ELM_TYPES,
                         SLIM_DEFAULT_INSTANCE_LOGIC,
                         _SLIM_LABELS_COLUMN_DEFINITIONS,
                         _parse_label_vector,
                         _parse_excluded_instance_logic,
                         _relpath_from_repo,
                         _write_artifact_readme,
                         _write_csv_gz,
                         build_slim_labels_table,
                         MOMAP_DEFAULT_LOGIC,
                         MOMAP_DEFAULT_RELIABILITY,
                         MOMAP_DEFAULT_WINDOW,
                         momap_experimental_instances,
                         read_momap_instances,
                         read_final_dataset_csv,
                         remove_files

const REPO_ROOT = normpath(joinpath(@__DIR__, ".."))
# Dataset entries of 22_chemical_shift_labels.jl: every dataset protein
# (canonical) plus the mutations seen in PDB structures (script 20) or
# BMRB entities (script 22), each with its sequence.
const DEFAULT_DATASET_PATH = normpath(joinpath(
    REPO_ROOT, "data", "derived", "chemical_shift_labels", "dataset_entries.csv.gz"))
const DEFAULT_INSTANCES_PATH = normpath(joinpath(
    REPO_ROOT, "data", "scratch", "elm", "instances.tsv"))
# ELM classes index (regexes), to search the instances on variant sequences.
const DEFAULT_ELMS_INDEX_PATH = normpath(joinpath(
    REPO_ROOT, "data", "scratch", "elm", "elms_index.tsv"))
# MoMaP instances export (`Motif Instances` of http://www.momap.net.cn),
# merged with the ELM instances when the file is there.
const DEFAULT_MOMAP_PATH = normpath(joinpath(
    REPO_ROOT, "data", "raw", "momap", "momap_instances.tdt"))
# ELM-derived data stays in scratch (not versioned), like 13_mapping_elm_motifs.jl.
const DEFAULT_OUTPUT_DIR = normpath(joinpath(
    REPO_ROOT, "data", "scratch", "elm", "slim_labels"))
const DEFAULT_OUTPUT_FILENAME = "slim_labels.csv.gz"

"""
    parse_command_line(args)

Parse command-line options for the SLiM label script.
"""
function parse_command_line(args)
    settings = ArgParseSettings(
        description = """
Short linear motif (SLiM) evidence from ELM for each dataset entry, keyed by
`protein_disprot_id`, `protein_id` and `entry_id` (canonical protein or
mutation). Only annotated ELM instances validated as true positives
(`InstanceLogic`, see `--instance_logic`) are used; ELM class regexes are not
used to find new motifs (too many chance matches). Instances are searched on
the sequence of each entry: an mutation keeps an instance of
its protein that none of its variants touches, and an instance touched by a
variant only if the ELM class regex (`--elms_index_path`) still matches the
entry sequence over it (`instances_lost` otherwise; substitutions to X, modified
or unknown residues, are ignored unless `--x_breaks_motif`). `Label_SLiM` is 1 inside an instance
lying entirely in a DisProt disordered region (labels 1 or 2), 0 on the other
DisProt disordered residues and NaN on ordered residues. No disorder
information. Used as the fifth source of 24_final_labels.jl.

Input: ELM `instances.tsv` and `elms_index.tsv` downloaded by 11_download_elm.jl. The output stays
in data/scratch/elm (ELM-derived data is not versioned).

Run from repository root:
  julia scripts/23_slim_motifs.jl

Complete example:
  julia scripts/23_slim_motifs.jl --dataset_path data/derived/chemical_shift_labels/dataset_entries.csv.gz --instances_path data/scratch/elm/instances.tsv --elms_index_path data/scratch/elm/elms_index.tsv --elm_types LIG,DOC,DEG --instance_logic "true positive" --output_dir data/scratch/elm/slim_labels

The script activates and instantiates `scripts/Project.toml` internally.
""",
    )

    @add_arg_table! settings begin
        "--dataset_path"
        help = "Dataset entries CSV (gzip) from 22_chemical_shift_labels.jl (or 20_aggregated_labels.jl; the final dataset CSV also works: canonical entries only)."
        arg_type = String
        default = DEFAULT_DATASET_PATH
        "--instances_path"
        help = "ELM instances TSV (11_download_elm.jl)."
        arg_type = String
        default = DEFAULT_INSTANCES_PATH
        "--elms_index_path"
        help = "ELM classes index TSV with the class regexes (11_download_elm.jl), used to test the instances on the sequences of the mutations."
        arg_type = String
        default = DEFAULT_ELMS_INDEX_PATH
        "--momap_path"
        help = "MoMaP instances export (.tdt, gzip accepted) merged with the ELM instances; empty to use ELM only. The default file is used when it exists."
        arg_type = String
        default = DEFAULT_MOMAP_PATH
        "--momap_logic"
        help = "Comma-separated curator_assessment_logic values kept (MoMaP); a row is kept when at least one of its assessments is one of them."
        arg_type = String
        default = join(MOMAP_DEFAULT_LOGIC, ",")
        "--momap_reliability"
        help = "Comma-separated curator_assessment_reliability values kept (MoMaP; certain, likely, inconclusive, unlikely)."
        arg_type = String
        default = join(MOMAP_DEFAULT_RELIABILITY, ",")
        "--momap_window"
        help = "Residues of tolerance on each bound when a MoMaP instance is matched to an ELM instance (the ELM boundaries are then kept)."
        arg_type = Int
        default = MOMAP_DEFAULT_WINDOW
        "--momap_keep_pdb_only"
        help = "Keep the MoMaP instances whose only source is PDB (dropped by default)."
        action = :store_true
        "--x_breaks_motif"
        help = "Count substitutions to X (modified / unknown residue) as changes that can break a motif."
        action = :store_true
        "--elm_types"
        help = "ELM class types used, comma-separated among LIG, DOC, DEG, MOD, CLV, TRG."
        arg_type = String
        default = join(SLIM_DEFAULT_ELM_TYPES, ",")
        "--instance_logic"
        help = "Comma-separated InstanceLogic values kept (ELM: true positive, false positive, true negative, unknown)."
        arg_type = String
        default = join(SLIM_DEFAULT_INSTANCE_LOGIC, ",")
        "--output_dir"
        help = "Output directory for the CSV and its README."
        arg_type = String
        default = DEFAULT_OUTPUT_DIR
    end

    parsed = parse_args(args, settings)
    (
        dataset_path = normpath(parsed["dataset_path"]),
        instances_path = normpath(parsed["instances_path"]),
        elms_index_path = normpath(parsed["elms_index_path"]),
        momap_path = isempty(strip(parsed["momap_path"])) ? nothing :
                     normpath(parsed["momap_path"]),
        momap_logic = Tuple(strip.(split(parsed["momap_logic"], ","; keepempty = false))),
        momap_reliability = Tuple(strip.(split(parsed["momap_reliability"], ",";
            keepempty = false))),
        momap_window = parsed["momap_window"],
        momap_keep_pdb_only = parsed["momap_keep_pdb_only"],
        ignore_x = !parsed["x_breaks_motif"],
        elm_types = Tuple(uppercase.(strip.(split(parsed["elm_types"], ",";
            keepempty = false)))),
        instance_logic = _parse_excluded_instance_logic(parsed["instance_logic"]),
        output_dir = normpath(parsed["output_dir"])
    )
end

"Read an ELM TSV (comment lines start with `#`) with all columns as strings."
function read_elm_tsv(path::AbstractString)
    DataFrame(CSV.File(path; delim = '\t',
        comment = "#", types = String))
end

function main()
    options = parse_command_line(ARGS)
    output_path = joinpath(options.output_dir, DEFAULT_OUTPUT_FILENAME)
    readme_path = joinpath(options.output_dir, "README.md")
    remove_files([output_path, readme_path])

    dataset = read_final_dataset_csv(options.dataset_path)
    instances = read_elm_tsv(options.instances_path)
    elm_index = read_elm_tsv(options.elms_index_path)

    # MoMaP instances, merged with the ELM ones when the export is there.
    momap = nothing
    if options.momap_path !== nothing
        if isfile(options.momap_path)
            momap = momap_experimental_instances(read_momap_instances(options.momap_path);
                logic = options.momap_logic, reliability = options.momap_reliability,
                keep_pdb_only = options.momap_keep_pdb_only)
        else
            println("MoMaP export not found ($(options.momap_path)): ELM instances only.")
        end
    end

    table = build_slim_labels_table(dataset, instances;
        elm_types = options.elm_types, instance_logic = options.instance_logic,
        elm_index = elm_index, momap_instances = momap,
        momap_window = options.momap_window, ignore_x = options.ignore_x)
    _write_csv_gz(table, output_path)

    with_instances = count(>(0), table.n_instances)
    n_slim_residues = sum(
        count(==(1.0), _parse_label_vector(label)) for label in table.Label_SLiM;
        init = 0)
    _write_artifact_readme(readme_path;
        title = momap === nothing ?
                "Short Linear Motif (SLiM) Residue Labels From ELM" :
                "Short Linear Motif (SLiM) Residue Labels From ELM and MoMaP",
        description = """
One row per dataset entry (canonical protein or mutation of
scripts 20 and 22). Instances are searched on the sequence of each entry: a
variant entry keeps the instances of its protein that none of its variants
touches, and an instance touched by a variant only if the ELM class regex still
matches the entry sequence over it (`instances_lost` otherwise; X residues
$(options.ignore_x ? "not examined" : "counted")). `Label_SLiM` has one value per residue of the
UniProt sequence: `1` inside an annotated instance of the protein
(`InstanceLogic` $(join(options.instance_logic, ", "))) lying entirely in a
DisProt disordered region (labels `1` or `2`); `0` on the other DisProt
disordered residues; `NaN` on ordered residues. Class regexes are only
used to test the annotated instances on variant sequences.
$(momap === nothing ? "" : "The curated MoMaP instances (true positive, certain assessment, real UniProt entry, PDB not their only source) are merged with the ELM ones: a MoMaP instance within ± " * string(options.momap_window) * " residues of an ELM instance of the same protein on both bounds is that motif and keeps the curated ELM boundaries; the other MoMaP instances are added as `MoMaP_<specificity_id>` with their consensus as regex; the ELM instances without a MoMaP counterpart are kept.")
Only ELM classes of types $(join(options.elm_types, ", ")) are used. There is
no disorder information in this source. ELM-derived data: kept in scratch, not
versioned.
""",
        script_relpath = _relpath_from_repo(joinpath(@__DIR__, "23_slim_motifs.jl")),
        inputs = vcat(["Dataset" => _relpath_from_repo(options.dataset_path),
                "ELM instances" => _relpath_from_repo(options.instances_path),
                "ELM classes index" => _relpath_from_repo(options.elms_index_path)],
            momap === nothing ? Pair{String, String}[] :
            ["MoMaP instances" => _relpath_from_repo(options.momap_path)]),
        outputs = [DEFAULT_OUTPUT_FILENAME => "$(nrow(table)) entries",
            "Entries with a motif instance in a disordered region" => with_instances,
            "Annotated instances" => sum(table.n_instances; init = 0),
            "Entries losing an instance (variant breaks the motif)" =>
                count(!ismissing, table.instances_lost),
            "SLiM residues (label 1)" => n_slim_residues],
        parameters = vcat(["ELM class types" => join(options.elm_types, ","),
            "Kept InstanceLogic" => join(options.instance_logic, ", "),
                "X residues" => options.ignore_x ? "not examined" : "can break a motif"],
            momap === nothing ? Pair{String, String}[] :
            ["MoMaP curator_assessment_logic" => join(options.momap_logic, ", "),
                "MoMaP curator_assessment_reliability" => join(options.momap_reliability,
                    ", "),
                "MoMaP instances kept" => string(nrow(momap)),
                "MoMaP sources" => options.momap_keep_pdb_only ? "all" :
                                   "PDB as only source dropped",
                "MoMaP / ELM match" => "± $(options.momap_window) residues on each bound (ELM boundaries kept)"]),
        columns = _SLIM_LABELS_COLUMN_DEFINITIONS)

    println("SLiM labels written to $(output_path) (entries=$(nrow(table))).")
    println("  entries with an ELM instance in a disordered region: $(with_instances)")
    println("  annotated instances: $(sum(table.n_instances; init = 0)), SLiM residues: $(n_slim_residues)")
    nothing
end

main()
