#!/usr/bin/env julia

import Pkg
Pkg.activate(@__DIR__)
Pkg.instantiate()

using ArgParse
using CSV
using DataFrames
using IDRBindingDataset:
                         _decode_residue_labels,
                         _format_label_vector,
                         _parse_label_vector,
                         _relpath_from_repo,
                         _require_columns,
                         _write_artifact_readme,
                         _write_csv_gz,
                         read_final_dataset_csv,
                         remove_files,
                         utc_now_iso8601

const REPO_ROOT = normpath(joinpath(@__DIR__, ".."))
# Initial dataset (15_final_dataset.jl): one row per DisProt protein with its
# sequence and its DisProt residue labels (0 ordered, 1 disordered,
# 2 disordered binding).
const DEFAULT_DATASET_PATH = normpath(joinpath(
    REPO_ROOT, "data", "dataset", "cluster_dataset_labels.csv.gz"))
# Final labels (25_final_labels.jl): one row per entry (canonical + mutations)
# with the two aggregated labels.
const DEFAULT_FINAL_LABELS_PATH = normpath(joinpath(
    REPO_ROOT, "data", "derived", "final_labels", "final_labels.csv.gz"))
# The final dataset is stored next to the initial one, in data/dataset: its
# own documentation is FINAL_LABELS.md (data dictionary, inputs, how to
# reproduce) and FINAL_LABELS_PIPELINE.md (the steps that built the labels),
# beside the README.md of the initial dataset, which this script never
# rewrites.
const DEFAULT_OUTPUT_DIR = normpath(joinpath(REPO_ROOT, "data", "dataset"))
const DEFAULT_OUTPUT_FILENAME = "dataset_final_labels.csv.gz"
const RESIDUES_FILENAME = "dataset_final_labels_residues.csv.gz"
const README_FILENAME = "FINAL_LABELS.md"
const PIPELINE_FILENAME = "FINAL_LABELS_PIPELINE.md"

"""
Steps that turn the initial dataset into the final labels: script, what it
adds to the labels, and the folder holding its output and the README with the
parameters of the run. Steps 01 to 16 (the initial dataset) are documented in
`data/dataset/README.md`.
"""
const PIPELINE_STEPS = [
    ("17", "17_disprot_pdb_mapping.jl",
        "maps every dataset protein to the PDB entries covering it (SIFTS)",
        "data/derived/disprot_pdb_mapping"),
    ("18", "18_uniprot_binding_sites.jl",
        "reads the binding sites annotated by UniProt for each protein",
        "data/derived/uniprot_binding_sites"),
    ("19", "19_pdb_contacts.jl",
        "per PDB entry, the residues of the protein in contact (< 6 Å, heavy atoms) with a partner chain, the residues its structures resolve, their mismatches with the UniProt sequence and the identity of the mapping",
        "data/derived/pdb_contacts"),
    ("20", "20_structure_quality.jl",
        "reviews the structures at or above 3 Å with the measure of their method (Cα B-factors for X-ray, Q-scores of the wwPDB validation reports for cryo-EM) and gives the verdict that keeps or drops them",
        "data/derived/structure_quality"),
    ("21", "21_aggregated_labels.jl",
        "aggregates DisProt, UniProt and the PDB contacts of the structures kept into one row per entry, and builds the entries (canonical protein and mutations)",
        "data/derived/aggregated_labels"),
    ("22", "22_disprot_bmrb_mapping.jl",
        "maps the proteins to the BMRB entities and their chemical shift lists",
        "data/derived/disprot_bmrb_mapping"),
    ("23", "23_chemical_shift_labels.jl",
        "NMR labels: disorder from the secondary chemical shifts, binding from the free / bound comparisons; adds the mutations seen in the BMRB constructs",
        "data/derived/chemical_shift_labels"),
    ("24", "24_slim_motifs.jl",
        "short linear motifs annotated on the sequence of each entry (ELM instances merged with the curated MoMaP ones)",
        "data/scratch/elm/slim_labels"),
    ("25", "25_final_labels.jl",
        "aggregates the sources into the two labels of this dataset: disorder (DisProt, NMR) and binding (DisProt, UniProt, PDB, NMR, SLiM)",
        "data/derived/final_labels"),
    ("26", "26_plot_final_labels.jl",
        "per-protein figures of the labels and of the entries whose variants change them",
        "data/derived/final_labels/plots"),
    ("27", "27_dataset_final_labels.jl",
        "joins the final labels to the initial dataset on `protein_id`: this table",
        "data/dataset")
]

const _COLUMN_DEFINITIONS = [
    DEFAULT_OUTPUT_FILENAME => "one row per entry of the final labels joined to the initial dataset on `protein_id`: the DisProt labels of the protein next to the two aggregated labels",
    "protein_disprot_id / protein_id" => "DisProt identifier and UniProt accession of the protein (join key)",
    "entry_id / state / details" => "entry of the final labels: `canonical` (UniProt sequence) or `mutation` (`<protein_id>_mutation_<n>`, variants in `details`); the DisProt labels and the sequence are always those of the canonical protein",
    "n_positions / sequence / residue_labels" => "length of the UniProt sequence, the sequence itself (`--no_sequence` to leave it out) and the DisProt labels of the initial dataset as a vector (`[0,1,2,...]`: 0 ordered, 1 disordered, 2 disordered binding)",
    "Label_aggregate_all_disorder" => "`d` in `[0, 1]` per residue: aggregated disorder label of the pipeline (DisProt and NMR)",
    "Label_aggregate_all_binding" => "`b` in `[0, 1]` per residue on the residues with `d > 0`, `NaN` elsewhere: aggregated binding label of the pipeline (DisProt, UniProt, PDB, NMR, SLiM)",
    "n_disordered_disprot / n_binding_disprot" => "residues DisProt calls disordered (label 1 or 2) and disordered binding (label 2)",
    "n_disordered_final / n_binding_final" => "residues with `d > 0` and with `b > 0` in the aggregated labels",
    "n_binding_new" => "residues with `b > 0` that DisProt does not call binding (label != 2): what the other sources add",
    "n_binding_lost" => "residues DisProt calls binding (label 2) with `b` empty (`NaN`, `d = 0` after the NMR vote)",
    PIPELINE_FILENAME => "the steps (scripts 17 to 27) that built these labels, the evidence behind each label and the counts of the run",
    RESIDUES_FILENAME => "with `--residues`: one row per residue and per entry (`position` on the UniProt numbering, `residue` the amino acid, `disprot_label` 0/1/2, `disorder` and `binding` the aggregated labels, `binding` empty where `d = 0`)"
]

"""
Join the initial dataset and the final labels of the pipeline: one table with
`protein_id`, the DisProt labels of the protein and the two aggregated labels
of the pipeline, per entry (canonical protein and mutations).

The DisProt labels come from `cluster_dataset_labels.csv.gz`
(15_final_dataset.jl) and the aggregated labels from `final_labels.csv.gz`
(25_final_labels.jl); the join key is `protein_id`. A mutation entry keeps the
DisProt labels and the sequence of its canonical protein: its variants are in
`details`, and `state` tells the two apart (`--canonical_only` to keep the
canonical entries alone).

With `--residues`, a second table gives one row per residue (long format, for
training or plotting) instead of the label vectors.

Run from repository root:
  julia scripts/27_dataset_final_labels.jl

Complete example:
  julia scripts/27_dataset_final_labels.jl --canonical_only --residues --output_dir data/dataset
"""
function parse_command_line(args)
    settings = ArgParseSettings(description = "Join the initial dataset (DisProt labels) and the final aggregated labels of the pipeline.")
    @add_arg_table! settings begin
        "--dataset_path"
        help = "Initial dataset CSV (gzip) with residue_labels (15_final_dataset.jl)."
        arg_type = String
        default = DEFAULT_DATASET_PATH
        "--final_labels_path"
        help = "Final labels CSV (gzip) of 25_final_labels.jl."
        arg_type = String
        default = DEFAULT_FINAL_LABELS_PATH
        "--canonical_only"
        help = "Keep the canonical entries only (one row per protein)."
        action = :store_true
        "--residues"
        help = "Also write the long table, one row per residue and per entry."
        action = :store_true
        "--no_sequence"
        help = "Leave the sequence out of the joined table (kept by default)."
        action = :store_true
        "--output_dir"
        help = "Output directory of the final dataset and its documentation (data/dataset, next to the initial dataset)."
        arg_type = String
        default = DEFAULT_OUTPUT_DIR
    end
    parsed = parse_args(args, settings)
    (; dataset_path = normpath(parsed["dataset_path"]),
        final_labels_path = normpath(parsed["final_labels_path"]),
        canonical_only = parsed["canonical_only"], residues = parsed["residues"],
        with_sequence = !parsed["no_sequence"],
        output_dir = normpath(parsed["output_dir"]))
end

"""
    write_pipeline_markdown(path, table, options; residues)

`FINAL_LABELS_PIPELINE.md`: the steps that built the labels of this dataset
(`PIPELINE_STEPS`), the evidence each label aggregates, and the counts of this
run. The parameters actually used are in the README of every folder listed.
"""
function write_pipeline_markdown(path::AbstractString, table::AbstractDataFrame,
        options; residues::Int = 0)
    lines = String["# Final Labels: Pipeline Steps", "",
        "- Generated (UTC): `$(utc_now_iso8601())`",
        "- Script: `$(_relpath_from_repo(@__FILE__))`",
        "- Initial dataset: `$(_relpath_from_repo(options.dataset_path))`",
        "- Final labels: `$(_relpath_from_repo(options.final_labels_path))`",
        "- This dataset: `$(_relpath_from_repo(joinpath(options.output_dir, DEFAULT_OUTPUT_FILENAME)))`",
        "",
        "The initial dataset (steps 01 to 16: DisProt regions, clustering, splits,",
        "ELM motif clusters) is documented in `README.md`. The labels joined here are",
        "built from it by the steps below; the README of each folder gives the",
        "parameters of the run that produced it.", "",
        "## Steps", "",
        "| Step | Script | What it adds to the labels | Output |",
        "|---|---|---|---|"]
    for (number, script, role, folder) in PIPELINE_STEPS
        push!(lines, "| $(number) | `scripts/$(script)` | $(role) | `$(folder)/` |")
    end
    append!(lines,
        ["",
            "## Evidence behind the two labels", "",
            "- `Label_aggregate_all_disorder` (`d`): mean disorder vote of DisProt",
            "  (`0` / `1`) and of NMR, when the secondary chemical shifts can decide.",
            "  `0.5` means DisProt calls the residue disordered and NMR ordered.",
            "- `Label_aggregate_all_binding` (`b`): mean binding vote of the sources",
            "  covering the residue, on the residues with `d > 0` only, so that an NMR",
            "  ordered call lowers `d` and not `b`. Sources: DisProt (`0` / `1`),",
            "  UniProt (`1` inside its binding sites, not counted elsewhere), the PDB",
            "  contacts of the structures kept by step 20, the NMR free / bound",
            "  comparisons, and the SLiM instances. `NaN` where `d = 0`: the residue is",
            "  not considered disordered, so no binding label is computed.", "",
            "## Entries", "",
            "A protein has a `canonical` entry (the UniProt sequence) and one",
            "`mutation` entry per set of variants seen in the PDB structures or the",
            "BMRB constructs that were used (`details`, `<protein_id>_mutation_<n>`).",
            "A mutation entry carries the DisProt labels and the sequence of its",
            "canonical protein, since DisProt annotates the UniProt sequence.", "",
            "## This run", "",
            "- Entries: `$(nrow(table))` (`$(count(==("canonical"), table.state))` canonical, `$(length(unique(table.protein_id)))` proteins)",
            "- DisProt binding residues (label 2): `$(sum(table.n_binding_disprot))`",
            "- Residues with an aggregated binding label (`b > 0`): `$(sum(table.n_binding_final))`",
            "- Of which DisProt does not call binding: `$(sum(table.n_binding_new))`",
            "- DisProt binding residues left empty (`NaN`, `d = 0`): `$(sum(table.n_binding_lost))`"])
    residues == 0 ||
        push!(lines, "- Residue-level rows (`$(RESIDUES_FILENAME)`): `$(residues)`")
    append!(lines,
        ["", "## Reproducibility", "", "Run from repository root:", "", "```bash",
            "julia scripts/27_dataset_final_labels.jl", "```", "",
            "Complete example:", "", "```bash",
            "julia scripts/27_dataset_final_labels.jl" *
            " --dataset_path $(_relpath_from_repo(options.dataset_path))" *
            " --final_labels_path $(_relpath_from_repo(options.final_labels_path))" *
            (options.canonical_only ? " --canonical_only" : "") *
            (options.residues ? " --residues" : "") *
            (options.with_sequence ? "" : " --no_sequence") *
            " --output_dir $(_relpath_from_repo(options.output_dir))", "```", ""])
    write(path, join(lines, "\n"))
    path
end

function main(args = ARGS)
    options = parse_command_line(args)
    mkpath(options.output_dir)

    dataset = read_final_dataset_csv(options.dataset_path)
    _require_columns(dataset, [:protein_id, :protein_disprot_id, :residue_labels],
        "dataset")
    final_labels = DataFrame(CSV.File(options.final_labels_path; stringtype = String))
    _require_columns(final_labels,
        [:protein_id, :entry_id, :state, :details, :Label_aggregate_all_disorder,
            :Label_aggregate_all_binding],
        "final_labels (rerun 25_final_labels.jl)")
    options.canonical_only &&
        (final_labels = final_labels[final_labels.state .== "canonical", :])

    has_sequence = "sequence" in names(dataset)
    protein = Dict(String(row.protein_id) => row for row in eachrow(dataset))
    println("Dataset proteins: $(nrow(dataset)); final label entries: ",
        "$(nrow(final_labels)) ($(count(==("canonical"), final_labels.state)) canonical)")

    rows = NamedTuple[]
    residue_rows = NamedTuple[]
    n_missing = 0
    n_mismatch = 0
    for entry in eachrow(final_labels)
        protein_row = get(protein, String(entry.protein_id), nothing)
        if protein_row === nothing
            n_missing += 1
            continue
        end
        disprot = _decode_residue_labels(string(protein_row.residue_labels))
        disorder = _parse_label_vector(string(entry.Label_aggregate_all_disorder))
        binding = _parse_label_vector(string(entry.Label_aggregate_all_binding))
        # The three vectors are on the UniProt numbering of the protein, so a
        # different length means the labels were built on another release.
        if length(disorder) != length(disprot) || length(binding) != length(disprot)
            n_mismatch += 1
            continue
        end
        sequence = (has_sequence && !ismissing(protein_row.sequence)) ?
                   String(protein_row.sequence) : ""
        push!(rows,
            (protein_disprot_id = String(protein_row.protein_disprot_id),
                protein_id = String(entry.protein_id), entry_id = String(entry.entry_id),
                state = String(entry.state),
                details = entry.details,
                n_positions = length(disprot),
                sequence = options.with_sequence ? sequence : missing,
                residue_labels = _format_label_vector(Float64.(disprot)),
                Label_aggregate_all_disorder = String(entry.Label_aggregate_all_disorder),
                Label_aggregate_all_binding = String(entry.Label_aggregate_all_binding),
                n_disordered_disprot = count(>(0), disprot),
                n_binding_disprot = count(==(2), disprot),
                n_disordered_final = count(d -> !isnan(d) && d > 0, disorder),
                n_binding_final = count(b -> !isnan(b) && b > 0, binding),
                n_binding_new = count(i -> !isnan(binding[i]) && binding[i] > 0 &&
                                               disprot[i] != 2, eachindex(binding)),
                n_binding_lost = count(i -> disprot[i] == 2 && isnan(binding[i]),
                    eachindex(binding))))
        options.residues || continue
        for position in eachindex(disprot)
            push!(residue_rows,
                (protein_disprot_id = String(protein_row.protein_disprot_id),
                    protein_id = String(entry.protein_id),
                    entry_id = String(entry.entry_id), state = String(entry.state),
                    position = position,
                    residue = position <= length(sequence) ?
                              string(sequence[position]) : missing,
                    disprot_label = disprot[position],
                    disorder = isnan(disorder[position]) ? missing : disorder[position],
                    binding = isnan(binding[position]) ? missing : binding[position]))
        end
    end
    n_missing == 0 ||
        println("$(n_missing) entries without a dataset protein (skipped): the final ",
            "labels and the dataset do not come from the same run.")
    n_mismatch == 0 ||
        println("$(n_mismatch) entries whose label vectors do not have the length of ",
            "the DisProt labels (skipped).")

    isempty(rows) && error("No entry could be joined: check that " *
          "$(options.final_labels_path) and $(options.dataset_path) come from the " *
          "same run of the pipeline.")
    table = DataFrame(rows)
    options.with_sequence || (table = select(table, Not(:sequence)))
    output_path = joinpath(options.output_dir, DEFAULT_OUTPUT_FILENAME)
    residues_path = joinpath(options.output_dir, RESIDUES_FILENAME)
    readme_path = joinpath(options.output_dir, README_FILENAME)
    pipeline_path = joinpath(options.output_dir, PIPELINE_FILENAME)
    remove_files([output_path, residues_path, readme_path, pipeline_path])
    _write_csv_gz(table, output_path)
    residues = isempty(residue_rows) ? DataFrame() : DataFrame(residue_rows)
    options.residues && _write_csv_gz(residues, residues_path)

    _write_artifact_readme(readme_path;
        title = "Initial Dataset and Final Aggregated Labels, Joined",
        description = """
`protein_id`, the DisProt labels of the protein (`residue_labels`: 0 ordered,
1 disordered, 2 disordered binding) and the two aggregated labels of the
pipeline (`Label_aggregate_all_disorder`, `Label_aggregate_all_binding`), one
row per entry of `final_labels.csv.gz` joined to
`cluster_dataset_labels.csv.gz` on `protein_id`.

A mutation entry carries the DisProt labels and the sequence of its canonical
protein (its variants are in `details`): DisProt annotates the UniProt
sequence, so there is no DisProt label of its own for a variant. Use `state`
to keep the canonical entries alone, or run with `--canonical_only`.

The counts compare the two annotations: `n_binding_new` are the residues the
pipeline calls binding and DisProt does not, `n_binding_lost` the DisProt
binding residues the pipeline leaves empty (`NaN`, the residue is ordered for
NMR, so `d = 0` and no binding label is computed).

The files are written next to the initial dataset, in `data/dataset`:
`$(PIPELINE_FILENAME)` lists the steps that built the labels (scripts 17 to 27,
with the folder and the parameters of each) and `README.md`, which this script
leaves untouched, documents the initial dataset (steps 01 to 16).
""",
        script_relpath = _relpath_from_repo(@__FILE__),
        inputs = ["Initial dataset" => _relpath_from_repo(options.dataset_path),
            "Final labels" => _relpath_from_repo(options.final_labels_path)],
        outputs = vcat(
            [DEFAULT_OUTPUT_FILENAME => "$(nrow(table)) entries ($(count(==("canonical"), table.state)) canonical, $(length(unique(table.protein_id))) proteins)"],
            options.residues ? [RESIDUES_FILENAME => "$(nrow(residues)) residues"] :
            Pair{String, String}[],
            [PIPELINE_FILENAME => "steps 17 to 27 that built the labels"]),
        parameters = ["Join key" => "protein_id",
            "Entries kept" => options.canonical_only ? "canonical only" :
                              "canonical and mutations",
            "Sequence written" => options.with_sequence,
            "Residue-level table" => options.residues,
            "Entries without a dataset protein" => n_missing,
            "Entries with mismatched vector lengths" => n_mismatch],
        columns = _COLUMN_DEFINITIONS)
    write_pipeline_markdown(pipeline_path, table, options;
        residues = options.residues ? nrow(residues) : 0)

    println("Joined labels written to $(output_path) (entries=$(nrow(table)), ",
        "proteins=$(length(unique(table.protein_id))))")
    options.residues &&
        println("Residue-level table written to $(residues_path) (rows=$(nrow(residues)))")
    println("Documentation written to $(readme_path) and $(pipeline_path)")
    if nrow(table) > 0
        println("DisProt binding residues: $(sum(table.n_binding_disprot)); ",
            "aggregated binding residues: $(sum(table.n_binding_final)) ",
            "(new: $(sum(table.n_binding_new)), DisProt binding left empty: ",
            "$(sum(table.n_binding_lost)))")
    end
    nothing
end

main()
