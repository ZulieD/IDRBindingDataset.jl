#!/usr/bin/env julia

import Pkg
Pkg.activate(@__DIR__)
Pkg.instantiate()

using ArgParse
using CSV
using DataFrames
using Base.Threads: @threads, nthreads
using IDRBindingDataset:
                         MMCIF_EXTENSIONS,
                         QSCORE_DEFAULT_ATTRIBUTE,
                         RCSB_MMCIF_DOWNLOAD_URL,
                         STRUCTURE_QUALITY_CENTRAL_HIGH,
                         STRUCTURE_QUALITY_CENTRAL_LOW,
                         STRUCTURE_QUALITY_MAX_RESOLUTION,
                         STRUCTURE_QUALITY_MIN_ORDER_RESIDUES,
                         _STRUCTURE_QUALITY_COLUMN_DEFINITIONS,
                         _dataset_residue_labels_by_protein,
                         _find_pdb_entry_file,
                         _load_first_model_heavy_atoms,
                         _pdb_entry_id,
                         _quality_method_group,
                         _read_sifts_residue_records,
                         _relpath_from_repo,
                         _require_columns,
                         _sifts_xml_path,
                         _write_artifact_readme,
                         _write_csv_gz,
                         bfactor_entries,
                         download_to_file_with_retries,
                         read_final_dataset_csv,
                         read_validation_qscores,
                         remove_files,
                         structure_order_median_z,
                         structure_quality_decision,
                         structure_quality_metric,
                         structure_quality_reference,
                         structure_quality_verdict

const REPO_ROOT = normpath(joinpath(@__DIR__, ".."))
const DEFAULT_DATASET_PATH = normpath(joinpath(
    REPO_ROOT, "data", "dataset", "cluster_dataset_labels.csv.gz"))
# Contacts of 19_pdb_contacts.jl: one row per (protein, PDB entry) pair.
const DEFAULT_PDB_CONTACTS_PATH = normpath(joinpath(
    REPO_ROOT, "data", "derived", "pdb_contacts", "pdb_contacts.csv.gz"))
const DEFAULT_OUTPUT_DIR = normpath(joinpath(
    REPO_ROOT, "data", "derived", "structure_quality"))
const DEFAULT_DOWNLOAD_DIR = normpath(joinpath(
    REPO_ROOT, "data", "scratch", "structure_quality_files"))
const DEFAULT_OUTPUT_FILENAME = "structure_quality.csv.gz"
const REFERENCE_FILENAME = "reference_intervals.csv.gz"
const README_FILENAME = "README.md"

const RCSB_VALIDATION_URL = "https://files.rcsb.org/pub/pdb/validation_reports/%m/%s/%s_validation.xml.gz"

"""
    _validation_xml_path(pdb; validation_dirs, download_dir, logger)

wwPDB validation XML of `pdb` (`1abc_validation.xml.gz`): in each directory of
`validation_dirs` (flat, or the wwPDB mirror layouts `ab/1abc/`, `ab/`,
`1abc/`), else in `download_dir`, else downloaded from RCSB into
`download_dir` (no download when `nothing`).
"""
function _validation_xml_path(pdb::AbstractString; validation_dirs = String[],
        download_dir = nothing, logger::Function = println)::Union{Nothing, String}
    entry = lowercase(_pdb_entry_id(pdb))
    middle = entry[2:min(3, end)]
    name = entry * "_validation.xml.gz"
    candidates = String[]
    for dir in validation_dirs
        append!(candidates, [joinpath(dir, name), joinpath(dir, middle, entry, name),
            joinpath(dir, middle, name), joinpath(dir, entry, name)])
    end
    download_dir === nothing || push!(candidates, joinpath(download_dir, name))
    for path in candidates
        isfile(path) && filesize(path) > 0 && return path
    end
    download_dir === nothing && return nothing
    mkpath(download_dir)
    destination = joinpath(download_dir, name)
    url = replace(RCSB_VALIDATION_URL, "%m" => middle, "%s" => entry)
    try
        download_to_file_with_retries(url, destination; logger = logger,
            log_success = false, delays = ExponentialBackOff(n = 2))
        isfile(destination) && filesize(destination) > 0 && return destination
    catch error
        logger("$(uppercase(entry)) validation report download failed: $(sprint(showerror, error))")
    end
    nothing
end

"""
    _mmcif_path(pdb; mmcif_dirs, download_dir, logger)

mmCIF file of `pdb` in `mmcif_dirs` (then `download_dir`), else downloaded
from RCSB into `download_dir` (no download when `nothing`).
"""
function _mmcif_path(pdb::AbstractString; mmcif_dirs = String[], download_dir = nothing,
        logger::Function = println)::Union{Nothing, String}
    entry = _pdb_entry_id(pdb)
    dirs = download_dir === nothing ? collect(mmcif_dirs) :
           vcat(collect(mmcif_dirs), [String(download_dir)])
    path = _find_pdb_entry_file(dirs, entry, MMCIF_EXTENSIONS)
    path === nothing || return path
    download_dir === nothing && return nothing
    mkpath(download_dir)
    destination = joinpath(download_dir, entry * ".cif")
    try
        download_to_file_with_retries(
            replace(RCSB_MMCIF_DOWNLOAD_URL, "%s" => uppercase(entry)), destination;
            logger = logger, log_success = false, delays = ExponentialBackOff(n = 2))
        isfile(destination) && filesize(destination) > 0 && return destination
    catch error
        logger("$(uppercase(entry)).cif download failed: $(sprint(showerror, error))")
    end
    nothing
end

"""
Review the PDB entries of the contacts table that are at or above the
resolution threshold, with the measure of their own method, and write the
verdict used by 21_aggregated_labels.jl.

Rules (T = --max_resolution, 3 Å):
1. no resolution (NMR, ...): kept, `validated_no_resolution`;
2. resolution < T: kept, `validated_resolution`;
3. resolution >= T and cryo-EM: Q-score review (wwPDB validation reports);
4. resolution >= T and X-ray (or another method): B-factor review (Cα B of the
   coordinates).

Review: the median normalized value of the ORDERED residues (DisProt label 0)
of the structure, normalized inside the structure (z-score over the polymer
residues of the complex after the median/MAD outlier removal of Smith et al.
2003), is compared to the central 90 % ([p5, p95]) of the same median over the
validated structures of the same method, one side only: a structure is
discarded when its B-factors are ABOVE p95 (ordered residues more mobile than
the reference) or when its Q-scores are BELOW p5 (ordered residues less well
resolved than the reference). The disordered and binding residues are expected
to be mobile or weakly resolved and are not looked at.

Run from repository root:
  julia scripts/20_structure_quality.jl

Complete example:
  julia +1.12 --threads=8 scripts/20_structure_quality.jl --max_resolution 3.0 --mmcif_dir /alpha/database/pdb/mmcif_files --sifts_xml_dir /alpha/database/sift_new-2025-10-27/sift_files --validation_dir /alpha/database/pdb/validation_reports
"""
function parse_command_line(args)
    settings = ArgParseSettings(description = "Structure quality of the PDB contacts: B-factor review of the low-resolution X-ray structures and Q-score review of the low-resolution cryo-EM structures.")
    @add_arg_table! settings begin
        "--dataset_path"
        help = "Final dataset CSV (gzip) with residue_labels."
        arg_type = String
        default = DEFAULT_DATASET_PATH
        "--pdb_contacts_path"
        help = "Contacts table of 19_pdb_contacts.jl (status `ok` rows are reviewed)."
        arg_type = String
        default = DEFAULT_PDB_CONTACTS_PATH
        "--max_resolution"
        help = "Resolution (Å, strict) below which a structure is kept without review."
        arg_type = Float64
        default = STRUCTURE_QUALITY_MAX_RESOLUTION
        "--min_order_residues"
        help = "Ordered residues (DisProt label 0) a structure needs for its median."
        arg_type = Int
        default = STRUCTURE_QUALITY_MIN_ORDER_RESIDUES
        "--scope"
        help = "`all`: measure every structure, the validated ones giving the reference; `review`: only the structures at or above the threshold (then --reference_path must give the reference)."
        arg_type = String
        default = "all"
        "--reference_path"
        help = "Reference intervals of an earlier run (reference_intervals.csv.gz), used instead of the validated structures of this run."
        arg_type = String
        default = ""
        "--qscore_attribute"
        help = "Per-residue Q-score attribute of the validation XML `ModelledSubgroup` (any `Q_score`-like name is tried otherwise)."
        arg_type = String
        default = QSCORE_DEFAULT_ATTRIBUTE
        "--mmcif_dir"
        help = "Directory with mmCIF files (repeatable; searched before downloading)."
        arg_type = String
        action = :append_arg
        "--validation_dir"
        help = "Directory with wwPDB validation XML files (repeatable)."
        arg_type = String
        action = :append_arg
        "--sifts_xml_dir"
        help = "Directory with SIFTS XML files (repeatable)."
        arg_type = String
        action = :append_arg
        "--download_dir"
        help = "Directory where the missing structures, validation reports and SIFTS files are downloaded."
        arg_type = String
        default = DEFAULT_DOWNLOAD_DIR
        "--no_download"
        help = "Do not download anything: the structures without a local file are `not_evaluable`."
        action = :store_true
        "--output_dir"
        help = "Output directory for the CSV files and their README."
        arg_type = String
        default = DEFAULT_OUTPUT_DIR
    end
    parsed = parse_args(args, settings)
    for key in ("mmcif_dir", "validation_dir", "sifts_xml_dir")
        parsed[key] = something(parsed[key], String[])
    end
    parsed["scope"] in ("all", "review") || error("--scope must be `all` or `review`")
    (; dataset_path = normpath(parsed["dataset_path"]),
        pdb_contacts_path = normpath(parsed["pdb_contacts_path"]),
        max_resolution = parsed["max_resolution"],
        min_order_residues = parsed["min_order_residues"],
        scope = parsed["scope"],
        reference_path = isempty(strip(parsed["reference_path"])) ? nothing :
                         normpath(parsed["reference_path"]),
        qscore_attribute = parsed["qscore_attribute"],
        mmcif_dirs = parsed["mmcif_dir"], validation_dirs = parsed["validation_dir"],
        sifts_xml_dirs = parsed["sifts_xml_dir"],
        download_dir = parsed["no_download"] ? nothing : normpath(parsed["download_dir"]),
        output_dir = normpath(parsed["output_dir"]))
end

"Measure of one structure: `(status, z_order, n_order, n_complex_residues, reference)`."
function measure_structure(row, labels, metric::AbstractString, options;
        logger::Function = println)
    sifts = _sifts_xml_path(row.PDB; sifts_xml_dirs = options.sifts_xml_dirs,
        download_dir = options.download_dir === nothing ? nothing :
                       joinpath(options.download_dir, "sifts_xml"), logger = logger)
    sifts === nothing && return (status = "no_sifts",)
    records = _read_sifts_residue_records(sifts)
    if metric == "qscore"
        validation = _validation_xml_path(row.PDB;
            validation_dirs = options.validation_dirs,
            download_dir = options.download_dir === nothing ? nothing :
                           joinpath(options.download_dir, "validation_reports"),
            logger = logger)
        validation === nothing && return (status = "no_validation_report",)
        parsed = read_validation_qscores(validation; attribute = options.qscore_attribute)
        parsed.attribute === nothing && return (status = "no_qscore",)
        # A high Q-score is a well resolved residue: the best copy is the highest.
        return structure_order_median_z(parsed.entries, row, records, labels;
            min_residues = options.min_order_residues, best = :max)
    end
    path = _mmcif_path(row.PDB; mmcif_dirs = options.mmcif_dirs,
        download_dir = options.download_dir === nothing ? nothing :
                       joinpath(options.download_dir, "structures"), logger = logger)
    path === nothing && return (status = "no_structure_file",)
    # A low B-factor is a well ordered residue: the best copy is the lowest.
    structure_order_median_z(bfactor_entries(_load_first_model_heavy_atoms(path)), row,
        records, labels; min_residues = options.min_order_residues, best = :min)
end

function main(args = ARGS)
    options = parse_command_line(args)
    mkpath(options.output_dir)

    dataset = read_final_dataset_csv(options.dataset_path)
    labels_by_protein = _dataset_residue_labels_by_protein(dataset)
    contacts = DataFrame(CSV.File(options.pdb_contacts_path; stringtype = String,
        types = Dict(:resolution => Float64, :PDB => String)))
    _require_columns(contacts,
        [:protein_disprot_id, :protein_id, :PDB, :method, :resolution, :status, :chains,
            :partner_chains], "pdb_contacts (rerun 19_pdb_contacts.jl)")
    contacts = contacts[contacts.status .== "ok", :]
    contacts.PDB = lowercase.(contacts.PDB)
    decisions = [structure_quality_decision(row.method, row.resolution;
                     max_resolution = options.max_resolution) for row in eachrow(contacts)]
    metrics = structure_quality_metric.(decisions)
    reviewed = count(!isempty, metrics)
    println("Structures of the contacts table (status ok): $(nrow(contacts)) ",
        "($(length(unique(contacts.protein_id))) proteins); reviewed at >= ",
        "$(options.max_resolution) Å: $(reviewed) ",
        "($(count(==("qscore"), metrics)) cryo-EM, $(count(==("bfactor"), metrics)) others)")

    # Measures. With --scope all the validated structures are measured too:
    # they are the reference the reviewed ones are compared to.
    selected = [i
                for i in 1:nrow(contacts)
                if !isempty(metrics[i]) ||
                   (options.scope == "all" && decisions[i] == "validated_resolution")]
    println("Measuring $(length(selected)) structures ($(options.scope); ",
        "$(nthreads()) threads; ",
        options.download_dir === nothing ? "no download" :
        "missing files downloaded to $(options.download_dir)", ")...")
    results = Vector{Any}(nothing, nrow(contacts))
    log_lock = ReentrantLock()
    logger(message) = lock(() -> println(message), log_lock)
    done = Threads.Atomic{Int}(0)
    @threads :dynamic for i in selected
        row = contacts[i, :]
        labels = get(labels_by_protein, String(row.protein_id), nothing)
        # A validated structure is measured with the metric its method would be
        # reviewed with, so that it joins the right reference.
        metric = isempty(metrics[i]) ?
                 (_quality_method_group(row.method) == "em" ? "qscore" : "bfactor") :
                 metrics[i]
        results[i] = try
            labels === nothing ? (status = "no_protein",) :
            measure_structure(row, labels, metric, options; logger = logger)
        catch error
            logger("$(row.protein_id)/$(row.PDB): $(sprint(showerror, error))")
            (status = "read_error",)
        end
        n = Threads.atomic_add!(done, 1) + 1
        n % 100 == 0 && logger("  $(n)/$(length(selected)) structures")
    end

    rows = NamedTuple[]
    for i in 1:nrow(contacts)
        row = contacts[i, :]
        result = results[i]
        status = result === nothing ? "not_read" : result.status
        read_ok = status == "read"
        reference = read_ok ? result.reference : nothing
        # The metric of a validated structure says which reference it belongs to.
        metric = isempty(metrics[i]) ?
                 (status == "not_read" ? "" :
                  _quality_method_group(row.method) == "em" ? "qscore" : "bfactor") :
                 metrics[i]
        push!(rows,
            (protein_disprot_id = String(row.protein_disprot_id),
                protein_id = String(row.protein_id), PDB = String(row.PDB),
                method = coalesce(row.method, "missing"),
                method_group = _quality_method_group(row.method),
                resolution = row.resolution, decision = decisions[i], metric = metric,
                status = status,
                n_order = read_ok ? result.n_order : missing,
                z_order = read_ok ? result.z_order : missing,
                n_complex_residues = read_ok ? result.n_complex_residues : missing,
                mean_reference = reference === nothing ? missing : reference.mean,
                sd_reference = reference === nothing ? missing : reference.sd,
                outlier_fraction = (reference === nothing || reference.n == 0) ? missing :
                                   reference.n_outliers / reference.n))
    end
    table = DataFrame(rows)

    reference_intervals = options.reference_path === nothing ?
                          structure_quality_reference(table) :
                          DataFrame(CSV.File(options.reference_path; stringtype = String,
        types = Dict(:median => Float64, :low => Float64, :high => Float64)))
    if options.scope == "review" && options.reference_path === nothing
        println("--scope review without --reference_path: no validated structure was ",
            "measured, so every reviewed structure is not_evaluable.")
    end
    verdicts = [structure_quality_verdict(row, reference_intervals)
                for row in eachrow(table)]
    table.verdict = first.(verdicts)
    table.reason = last.(verdicts)

    output_path = joinpath(options.output_dir, DEFAULT_OUTPUT_FILENAME)
    reference_path = joinpath(options.output_dir, REFERENCE_FILENAME)
    readme_path = joinpath(options.output_dir, README_FILENAME)
    remove_files([output_path, reference_path, readme_path])
    _write_csv_gz(table, output_path)
    _write_csv_gz(reference_intervals, reference_path)

    review = table[endswith.(table.decision, "_review"), :]
    discarded = review[review.verdict .== "discarded", :]
    not_evaluable = review[review.verdict .== "not_evaluable", :]
    # Proteins that lose every structure they had: no accepted one left.
    lost = setdiff(Set(discarded.protein_id),
        Set(table.protein_id[table.verdict .== "accepted"]))
    _write_artifact_readme(readme_path;
        title = "Structure Quality of the PDB Contacts (B-factors and Q-scores)",
        description = """
A PDB entry of `pdb_contacts.csv.gz` without a resolution (NMR, ...) or with a
resolution below $(options.max_resolution) Å is kept as it is. At or above that resolution it is
reviewed with the measure of its own method: Cα B-factors of the coordinates
for X-ray (and the other methods), per-residue Q-scores of the wwPDB
validation reports for cryo-EM (Pintilie et al. 2020; the B-factors of a
cryo-EM model are often meaningless, Wlodawer et al. 2017). Both are
normalized inside the structure (z-score over the polymer residues of the
complex after the median/MAD outlier removal of Smith et al. 2003), as raw
values are not comparable between structures (Carugo 2018, 2022).

Only the ORDERED residues (DisProt label 0) are looked at: the disordered and
binding residues are expected to be mobile or weakly resolved, so they say
nothing about the quality of the model. The median normalized value of the
ordered residues of the structure is compared to the central 90 %
(`[p5, p95]`) of the same median over the validated structures of the same
method, ONE SIDE ONLY: a structure is discarded when its B-factors are above
p95 (ordered residues more mobile than the reference) or when its Q-scores are
below p5 (ordered residues less well resolved than the reference). A structure
whose measure cannot be read, or with fewer than $(options.min_order_residues) measured ordered residues,
is `not_evaluable` and is dropped by 21_aggregated_labels.jl unless
`--keep_quality_not_evaluable` is given.
""",
        script_relpath = _relpath_from_repo(@__FILE__),
        inputs = ["Dataset" => _relpath_from_repo(options.dataset_path),
            "PDB contacts" => _relpath_from_repo(options.pdb_contacts_path)],
        outputs = [DEFAULT_OUTPUT_FILENAME => "$(nrow(table)) structures ($(count(==("accepted"), table.verdict)) accepted, $(nrow(discarded)) discarded, $(nrow(not_evaluable)) not evaluable)",
            "Reviewed structures" => "$(nrow(review)) at >= $(options.max_resolution) Å",
            "Proteins losing every structure" => length(lost),
            REFERENCE_FILENAME => "$(nrow(reference_intervals)) measures"],
        parameters = ["Resolution threshold (Å, strict)" => options.max_resolution,
            "Minimum ordered residues" => options.min_order_residues,
            "Reference interval" => "central 90 % ([p$(round(Int, 100 * STRUCTURE_QUALITY_CENTRAL_LOW)), p$(round(Int, 100 * STRUCTURE_QUALITY_CENTRAL_HIGH))]) of the validated structures of the same method",
            "Side tested" => "B-factors: above p95 discarded; Q-scores: below p5 discarded",
            "Structures measured" => options.scope,
            "Q-score attribute" => options.qscore_attribute,
            "Outlier rule (modified Z)" => "Smith et al. 2003",
            "Missing files downloaded" => options.download_dir !== nothing],
        columns = _STRUCTURE_QUALITY_COLUMN_DEFINITIONS)

    println("\nReference intervals (validated structures):")
    show(stdout, MIME("text/plain"), reference_intervals)
    println("\n\nVerdict of the reviewed structures:")
    show(stdout, MIME("text/plain"),
        sort!(combine(groupby(review, [:metric, :verdict, :reason]), nrow => :structures)))
    println()
    println("\nStructure quality written to $(output_path) ",
        "(reviewed=$(nrow(review)), discarded=$(nrow(discarded)), ",
        "not evaluable=$(nrow(not_evaluable)), proteins losing every structure=$(length(lost))).")
    nothing
end

main()
