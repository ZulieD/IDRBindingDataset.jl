#!/home/julie.daniel/.julia/juliaup/julia-1.12.7+0.x64.linux.gnu/bin/julia

#SBATCH --job-name=annex_qscore_analysis
#SBATCH --nodelist=node48
#SBATCH --time=24:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=16
#SBATCH --output=annex_qscore.o%j.out

import Pkg
Pkg.activate("scripts")
Pkg.instantiate()

using ArgParse
using CSV
using DataFrames
using Plots
using Statistics
using Base.Threads: @threads, nthreads
# Annex: everything specific to this analysis is defined in this file; only
# existing (internal) helpers of the package are reused.
using IDRBindingDataset:
                         _dataset_residue_labels_by_protein,
                         _parse_residue_ranges,
                         _pdb_entry_id,
                         _pdb_to_uniprot_positions,
                         _read_sifts_residue_records,
                         _relpath_from_repo,
                         _require_columns,
                         _sifts_xml_path,
                         _write_artifact_readme,
                         _write_csv_gz,
                         download_to_file_with_retries,
                         read_final_dataset_csv,
                         SIFTSResidueRecord

const REPO_ROOT = "/stockage/EQUIPES/AMIG/MEMBERS/julie.daniel/IDRBindingDataset.jl"
const DERIVED = joinpath(REPO_ROOT, "data", "derived")
const DEFAULT_DATASET_PATH = normpath(joinpath(
    REPO_ROOT, "data", "dataset", "cluster_dataset_labels.csv.gz"))
const DEFAULT_PDB_CONTACTS_PATH = joinpath(DERIVED, "pdb_contacts", "pdb_contacts.csv.gz")
const DEFAULT_PDB_LOG_PATH = joinpath(DERIVED, "aggregated_labels",
    "aggregated_labels_pdb_log.csv.gz")
const DEFAULT_SCRATCH_DIR = normpath(joinpath(REPO_ROOT, "data", "scratch"))
const DEFAULT_OUTPUT_DIR = joinpath(DEFAULT_SCRATCH_DIR, "qscore_analysis")

# ===========================================================================
# Parameters
# ===========================================================================

"Outlier rule of Smith et al. (2003): modified Z `0.6745 |Q - median| / MAD > 3.5`."
const OUTLIER_MODIFIED_Z = 3.5

"""
Expected average Q-score of a protein model at resolution `R` (Å): linear fit
of Pintilie et al. (2020) over EMDB map/model pairs, `Qe = -0.1775 R + 1.1192`.
"""
const QE_SLOPE = -0.1775
const QE_INTERCEPT = 1.1192
expected_qscore(resolution) = QE_SLOPE * resolution + QE_INTERCEPT

"""
Quality decisions (one per `pdb_contacts` row), with `T` = `--resolution_threshold`:

- `validated_resolution`: resolution < T (any method);
- `validated_no_resolution`: no resolution (NMR, ...);
- `qscore_review`: resolution >= T and cryo-EM: kept or discarded by the
  Q-score rule chosen with this analysis;
- `other_low_resolution`: resolution >= T and X-ray (or another method):
  decided by the B-factor annex, not counted here.
"""
const QUALITY_DECISIONS = ("validated_resolution", "validated_no_resolution",
    "qscore_review", "other_low_resolution")

"DisProt residue labels of the target chain."
const LABEL_NAMES = ("order", "disorder", "disorder_binding")
const LABEL_COLORS = Dict("order" => :grey40, "disorder" => :goldenrod,
    "disorder_binding" => :red)
"Targets of the rule failures: one per label (z rules) + the expected-Q test."
const FAILURE_TARGETS = (LABEL_NAMES..., "order_vs_expected")

"Resolution bins (Å, lower bound included) of the summaries."
const RESOLUTION_BINS = [(0.0, 2.5), (2.5, 3.0), (3.0, 3.5), (3.5, 4.0), (4.0, 4.5),
    (4.5, 5.0), (5.0, Inf)]
_bin_label(bin) = isfinite(bin[2]) ? "$(bin[1])-$(bin[2])" : ">=$(bin[1])"
function resolution_bin(resolution)
    ismissing(resolution) && return "none"
    for bin in RESOLUTION_BINS
        bin[1] <= resolution < bin[2] && return _bin_label(bin)
    end
    "none"
end

"Polymer residue names kept for the complex reference (ligands and waters excluded)."
const POLYMER_RESNAMES = Set([
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU",
    "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL", "MSE", "SEC",
    "PYL", "UNK", "A", "C", "G", "U", "DA", "DC", "DG", "DT", "DU"])

# ===========================================================================
# References
# ===========================================================================

const REFERENCES = """
- Pintilie G, Zhang K, Su Z, Li S, Schmid MF, Chiu W (2020). Measurement of
  atom resolvability in cryo-EM maps with Q-scores. Nat Methods 17:328-334.
  (Q-score definition; average Q vs resolution, expected Q = -0.1775 R + 1.1192)
- Pintilie G, Chiu W (2021). Validation, analysis and annotation of cryo-EM
  structures. Acta Cryst D77:1142-1152. (per-residue Q-scores, B-factor annotation)
- Pintilie G et al. (2025). Q-score as a reliability measure for protein,
  nucleic acid and small-molecule atomic coordinate models derived from 3DEM
  maps. Acta Cryst D81. (statistics over ~10 000 EMDB/PDB entries, Q relative
  to entries at similar resolution)
- wwPDB (2022). Improved EM validation with Q-score. (per-residue Q-scores in
  the wwPDB EM validation reports since September 2022)
- Lawson CL et al. (2021). Cryo-EM model validation recommendations based on
  outcomes of the 2019 EMDataResource challenge. Nat Methods 18:156-164.
- Wlodawer A, Li M, Dauter Z (2017). High-resolution cryo-EM maps and models -
  a crystallographer's perspective. Structure 25:1589-1597. (atomic B-factors
  of cryo-EM models are often meaningless: Q-score used instead)
- Kucukelbir A, Sigworth FJ, Tagare HD (2014). Quantifying the local resolution
  of cryo-EM density maps. Nat Methods 11:63-65. (local resolution, map side)
- Smith DK, Radivojac P, Obradovic Z, Dunker AK, Zhu G (2003). Improved amino
  acid flexibility parameters. Protein Sci 12:1060-1072. (median/MAD outlier
  removal, modified Z > 3.5, reused for the per-structure normalization)
"""

# ===========================================================================
# wwPDB validation reports (per-residue Q-scores)
# ===========================================================================

const RCSB_VALIDATION_URL = "https://files.rcsb.org/pub/pdb/validation_reports/%m/%s/%s_validation.xml.gz"

"""
    _validation_xml_path(pdb; validation_dirs, download_dir, logger)

wwPDB validation XML of `pdb` (`1abc_validation.xml.gz`): in each directory of
`validation_dirs` (flat, `ab/1abc/` wwPDB mirror layout, `ab/` or `1abc/`),
else in `download_dir`, else downloaded from RCSB into `download_dir` (no
download when `nothing`).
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
    catch err
        logger("$(uppercase(entry)) validation report download failed: $(sprint(showerror, err))")
    end
    nothing
end

_read_text(path::AbstractString) = endswith(path, ".gz") ?
                                   read(pipeline(`gzip -dc $path`), String) :
                                   read(path, String)

const _SUBGROUP_REGEX = r"<ModelledSubgroup\b([^>]*)>"
const _ATTRIBUTE_REGEX = r"([A-Za-z_][\w.\-]*)\s*=\s*\"([^\"]*)\""
const _QSCORE_NAME_REGEX = r"^q_?score$"i

"Q-score attribute of a `ModelledSubgroup`: `attribute`, else any `Q_score`/`qscore`-like name."
function _qscore_key(attrs::AbstractDict, attribute::AbstractString)
    haskey(attrs, attribute) && return attribute
    for name in keys(attrs)
        occursin(_QSCORE_NAME_REGEX, name) && return name
    end
    nothing
end

"""
    read_validation_qscores(path; attribute = "Q_score")

Per-residue Q-scores of the first model of a wwPDB validation XML
(`ModelledSubgroup` elements: author `chain`, `resnum` + `icode`, `resname`;
the first alternate location is kept). The residue Q-score of the report is
the average over its atoms. Returns `(residues, attribute)`, `attribute`
being `nothing` when the report has no Q-scores (no map, older report).
"""
function read_validation_qscores(path::AbstractString; attribute::AbstractString = "Q_score")
    text = _read_text(path)
    residues = NamedTuple{(:chain, :number, :resname, :q),
        Tuple{String, String, String, Float64}}[]
    seen = Set{Tuple{String, String}}()
    used = nothing
    first_model = nothing
    for m in eachmatch(_SUBGROUP_REGEX, text)
        attrs = Dict{String, String}(String(a[1]) => String(a[2])
        for a in eachmatch(_ATTRIBUTE_REGEX, m.captures[1]))
        model = strip(get(attrs, "model", "1"))
        first_model === nothing && (first_model = model)
        model == first_model || continue
        name = _qscore_key(attrs, attribute)
        name === nothing && continue
        used === nothing && (used = name)
        value = tryparse(Float64, strip(attrs[name]))
        value === nothing && continue
        chain = String(strip(get(attrs, "chain", "")))
        number = String(strip(get(attrs, "resnum", "")) * strip(get(attrs, "icode", "")))
        key = (chain, number)
        key in seen && continue
        push!(seen, key)
        push!(residues, (chain = chain, number = number,
            resname = uppercase(String(strip(get(attrs, "resname", "")))), q = value))
    end
    (residues = residues, attribute = used)
end

# ===========================================================================
# Q-score normalization
# ===========================================================================

"""
    method_group(method)::String

`xray`, `em`, `nmr`, `other` or `missing` from the PDB method text
(`X-RAY DIFFRACTION`, `ELECTRON MICROSCOPY`, `SOLUTION NMR`, ...).
"""
function method_group(method)::String
    (ismissing(method) || isempty(strip(string(method)))) && return "missing"
    text = uppercase(string(method))
    text == "MISSING" && return "missing"
    occursin("NMR", text) && return "nmr"
    (occursin("MICROSCOPY", text) || text == "EM" || occursin("CRYO", text)) &&
        return "em"
    occursin("X-RAY", text) && return "xray"
    "other"
end

"""
    robust_reference(values; cutoff = OUTLIER_MODIFIED_Z)

Mean and standard deviation of `values` after removing the outliers of Smith
et al. (2003): modified Z `0.6745 |Q - median| / MAD > cutoff`. Returns
`(mean, sd, n, n_outliers)`; `sd` is `NaN` when undefined (fewer than 3
values or all Q-scores equal).
"""
function robust_reference(values::AbstractVector{<:Real}; cutoff::Real = OUTLIER_MODIFIED_Z)
    n = length(values)
    n < 3 && return (mean = NaN, sd = NaN, n = n, n_outliers = 0)
    med = median(values)
    mad = median(abs.(values .- med))
    kept = mad > 0 ? values[0.6745 .* abs.(values .- med) ./ mad .<= cutoff] : values
    length(kept) < 3 && (kept = values)
    sd = std(kept)
    (mean = mean(kept), sd = sd > 1e-6 ? sd : NaN, n = n, n_outliers = n - length(kept))
end

function _z(value, reference)
    (ismissing(value) || isnan(reference.sd)) ? missing :
    (value - reference.mean) / reference.sd
end

# ===========================================================================
# Quality decision
# ===========================================================================

"""
    quality_decision(method, resolution; threshold)

Rules: resolution < `threshold` validated; no resolution validated; resolution
>= `threshold` Q-score review for cryo-EM, `other_low_resolution` otherwise
(X-ray: B-factor annex).
"""
function quality_decision(method, resolution; threshold::Real)::String
    ismissing(resolution) && return "validated_no_resolution"
    resolution < threshold && return "validated_resolution"
    method_group(method) == "em" ? "qscore_review" : "other_low_resolution"
end

# ===========================================================================
# Per-structure Q-scores
# ===========================================================================

function _split_chains(value)
    ismissing(value) || isempty(strip(string(value))) ? String[] :
    String.(split(string(value), ";"))
end

"""
    analyse_structure(row, labels; validation, sifts, attribute)

Q-scores of every residue of the target chains mapped to UniProt (SIFTS): raw
Q, z-score over the complex (all polymer residues of the target + partner
chains) and over the residue's own chain, both after Smith et al. (2003)
outlier removal, and DisProt label. High Q / high z = well resolved.
"""
function analyse_structure(row, labels::AbstractVector{<:Integer};
        validation::AbstractString, sifts::AbstractString, attribute::AbstractString)
    parsed = read_validation_qscores(validation; attribute = attribute)
    parsed.attribute === nothing && return (status = "no_qscore",)
    records = _read_sifts_residue_records(sifts)
    targets = _split_chains(row.chains)
    chains = Set(vcat(targets, _split_chains(row.partner_chains)))
    polymer = [r for r in parsed.residues if r.resname in POLYMER_RESNAMES]
    complex_values = Float64[r.q for r in polymer if r.chain in chains]
    complex_ref = robust_reference(complex_values)
    chain_refs = Dict(chain => robust_reference(Float64[r.q
                                               for r in polymer if r.chain == chain])
    for chain in targets)
    out = NamedTuple[]
    for chain in targets
        mapping = _pdb_to_uniprot_positions(get(records, chain, SIFTSResidueRecord[]),
            String(row.protein_id))
        for r in polymer
            r.chain == chain || continue
            position = get(mapping, r.number, 0)
            1 <= position <= length(labels) || continue
            push!(out,
                (protein_disprot_id = String(row.protein_disprot_id),
                    protein_id = String(row.protein_id), PDB = lowercase(String(row.PDB)),
                    chain = chain, pdb_residue_number = r.number, pdb_residue = r.resname,
                    position = position, residue_label = Int(labels[position]),
                    label_name = LABEL_NAMES[labels[position] + 1], q = r.q,
                    z_complex = _z(r.q, complex_ref),
                    z_chain = _z(r.q, chain_refs[chain])))
        end
    end
    (status = isnan(complex_ref.sd) ? "no_qscore_spread" : "read", residues = out,
        reference = complex_ref, attribute = parsed.attribute,
        n_complex_residues = length(complex_values),
        q_complex_mean = isempty(complex_values) ? missing : mean(complex_values),
        q_complex_median = isempty(complex_values) ? missing : median(complex_values))
end

"""
    mark_best_copy!(residues)

Add `best_copy`: one residue per (structure, UniProt position), the copy
(target chain) with the highest `z_complex` (best resolved) when the protein
is present several times. Statistics use the best copies.
"""
function mark_best_copy!(residues::DataFrame)
    residues.best_copy = falses(nrow(residues))
    nrow(residues) == 0 && return residues
    order_rows = sortperm(collect(zip(residues.protein_id, residues.PDB, residues.position,
        coalesce.(.-residues.z_complex, Inf))))
    seen = Set{Tuple{String, String, Int}}()
    for i in order_rows
        key = (residues.protein_id[i], residues.PDB[i], residues.position[i])
        key in seen && continue
        push!(seen, key)
        residues.best_copy[i] = true
    end
    residues
end

"""
    structure_metrics(best, labels; min_residues, resolution)

Per-structure statistics of the best-copy residues, per DisProt label:
observed count, coverage (fraction of the label's residues inside the observed
UniProt span that have coordinates), median normalized Q (`z_<label>`), median
raw Q (`q_<label>`); differences of the label medians (`dz_*`); expected Q at
the resolution, `dq_order` = median Q of the ordered residues - expected Q,
and fraction of ordered residues below the expected Q. A label median is
missing with fewer than `min_residues` observed residues of that label.
"""
function structure_metrics(best::AbstractDataFrame, labels; min_residues::Integer,
        resolution)
    observed = best.position
    span = isempty(observed) ? (1:0) : (minimum(observed):maximum(observed))
    metrics = Dict{Symbol, Any}()
    for (label, name) in enumerate(LABEL_NAMES)
        rows = best[best.residue_label .== label - 1, :]
        in_span = count(p -> labels[p] == label - 1, span)
        z = collect(skipmissing(rows.z_complex))
        q = Float64.(rows.q)
        metrics[Symbol("n_", name)] = nrow(rows)
        metrics[Symbol("coverage_", name)] = in_span == 0 ? missing : nrow(rows) / in_span
        metrics[Symbol("z_", name)] = length(z) >= min_residues ? median(z) : missing
        metrics[Symbol("q_", name)] = length(q) >= min_residues ? median(q) : missing
    end
    difference(a, b) = (ismissing(a) || ismissing(b)) ? missing : a - b
    metrics[:dz_binding_order] = difference(metrics[:z_disorder_binding], metrics[:z_order])
    metrics[:dz_disorder_order] = difference(metrics[:z_disorder], metrics[:z_order])
    metrics[:dz_binding_disorder] = difference(metrics[:z_disorder_binding],
        metrics[:z_disorder])
    expected = ismissing(resolution) ? missing : expected_qscore(resolution)
    metrics[:q_expected] = expected
    metrics[:dq_order] = difference(metrics[:q_order], expected)
    order = best[best.residue_label .== 0, :]
    metrics[:fraction_order_below_expected] = (nrow(order) == 0 || ismissing(expected)) ?
                                              missing :
                                              count(<(expected), order.q) / nrow(order)
    metrics
end

const STRUCTURE_METRIC_COLUMNS = vcat(
    [Symbol(p, name)
     for name in LABEL_NAMES for p in ("n_", "coverage_", "z_", "q_")],
    [:dz_binding_order, :dz_disorder_order, :dz_binding_disorder, :q_expected,
        :dq_order, :fraction_order_below_expected])

# ===========================================================================
# Reference intervals and Q-score rules
# ===========================================================================

"""
    qscore_rules(margins, expected_margins)

Rules compared. Relative rules (metric `z`), built for each label on the
distribution of the per-structure medians `z_<label>` of the validated cryo-EM
structures:

- `quartiles`: [Q1, Q3] (50 % of the reference structures);
- `median_pm_<m>`: [median - m, median + m] for each margin `m` (z units);
- `central_90`: [p5, p95] (90 % of the reference structures).

Absolute rules (metric `dq`, ordered residues only, one-sided): the median Q
of the ordered residues compared to the expected Q at the map resolution
(Pintilie et al. 2020):

- `expected_p5`: `dq_order` >= p5 of the reference `dq_order`;
- `expected_minus_<m>`: `dq_order` >= -m.
"""
function qscore_rules(margins, expected_margins)
    vcat(
        [(id = "quartiles", kind = :quantiles, metric = :z, low = 0.25, high = 0.75,
            description = "Q1-Q3 of the reference")],
        [(id = "median_pm_$(m)", kind = :margin, metric = :z, low = Float64(m),
             high = Float64(m), description = "reference median ± $(m)")
         for m in margins],
        [(id = "central_90", kind = :quantiles, metric = :z, low = 0.05, high = 0.95,
            description = "p5-p95 of the reference"),
            (id = "expected_p5", kind = :expected_quantile, metric = :dq, low = 0.05,
                high = Inf, description = "Q order - expected Q >= p5 of the reference")],
        [(id = "expected_minus_$(m)", kind = :expected_margin, metric = :dq,
             low = Float64(m), high = Inf, description = "Q order >= expected Q - $(m)")
         for m in expected_margins])
end

_rule_labels(rule) = rule.metric == :z ? LABEL_NAMES : ("order",)
_rule_column(rule, name) = rule.metric == :z ? Symbol("z_", name) : :dq_order

"Validated cryo-EM structures (resolution < threshold) with Q-scores read."
_reference(structures) = structures[(structures.decision .== "validated_resolution") .& (structures.qscore_status .== "read"), :]

"""
    reference_intervals(structures, rules)

For each rule and label: number of reference structures (validated cryo-EM,
Q-scores read, label median available), their median, and the interval.
"""
function reference_intervals(structures::AbstractDataFrame, rules)
    reference = _reference(structures)
    rows = NamedTuple[]
    for rule in rules, name in _rule_labels(rule)
        values = Float64.(collect(skipmissing(reference[!, _rule_column(rule, name)])))
        center = isempty(values) ? missing : median(values)
        if isempty(values) && rule.kind != :expected_margin
            push!(rows,
                (rule = rule.id, metric = String(rule.metric), label_name = name,
                    n_reference = 0, median = missing, low = missing, high = missing))
            continue
        end
        low, high = if rule.kind == :quantiles
            (quantile(values, rule.low), quantile(values, rule.high))
        elseif rule.kind == :margin
            (center - rule.low, center + rule.high)
        elseif rule.kind == :expected_quantile
            (quantile(values, rule.low), Inf)
        else
            (-rule.low, Inf)
        end
        push!(rows,
            (rule = rule.id, metric = String(rule.metric), label_name = name,
                n_reference = length(values), median = center, low = low, high = high))
    end
    DataFrame(rows)
end

"""
    evaluate_structure(row, intervals, rule; one_sided)

`(result, failures)`: each tested value is compared to the reference interval
of the rule; `result` is `accepted` (all inside), `discarded` (at least one
outside) or `not_evaluable` (no value, Q-scores not read); `failures` lists
`label:low` / `label:high` (`order_vs_expected:low` for the expected-Q rules).
With `one_sided`, only `order:low` and `order_vs_expected:low` discard (a
disordered region better resolved than usual is kept); all failures are still
listed.
"""
function evaluate_structure(row, intervals::AbstractDataFrame, rule; one_sided::Bool = false)
    row.qscore_status == "read" || return ("not_evaluable", "")
    failures = String[]
    tested = 0
    for name in _rule_labels(rule)
        value = row[_rule_column(rule, name)]
        ismissing(value) && continue
        interval = intervals[(intervals.rule .== rule.id) .& (intervals.label_name .== name), :]
        (nrow(interval) == 1 && !ismissing(interval.low[1])) || continue
        target = rule.metric == :z ? name : "order_vs_expected"
        tested += 1
        value < interval.low[1] && push!(failures, "$(target):low")
        value > interval.high[1] && push!(failures, "$(target):high")
    end
    tested == 0 && return ("not_evaluable", "")
    counted = one_sided ?
              filter(f -> f in ("order:low", "order_vs_expected:low"), failures) :
              failures
    (isempty(counted) ? "accepted" : "discarded", join(failures, ";"))
end

"""
    rule_effects(structures, contacts, labels_by_protein, rules)

Per rule, applied to the Q-score review structures (validated ones always
kept, `not_evaluable` review structures discarded, `other_low_resolution`
left to the B-factor annex and not counted): review structures accepted /
discarded / not evaluable; review proteins accepted (>= 1 review structure
accepted) / filtered out (none), and among the filtered-out ones those lost
from the PDB labels entirely (no validated structure); the same rule applied
to the validated reference structures (calibration: fraction that would
pass); and the dataset totals (structures, proteins, residues with
coordinates per DisProt label). Baselines `keep_all_review` / `drop_all_review`.
"""
function rule_effects(structures::AbstractDataFrame, contacts::AbstractDataFrame,
        labels_by_protein, rules)
    resolved = Dict{Tuple{String, String}, Vector{Set{Tuple{String, Int}}}}()
    for r in eachrow(contacts)
        labels = get(labels_by_protein, String(r.protein_id), nothing)
        sets = [Set{Tuple{String, Int}}() for _ in LABEL_NAMES]
        if labels !== nothing && !ismissing(r.resolved_positions)
            for p in _parse_residue_ranges(string(r.resolved_positions))
                1 <= p <= length(labels) && push!(sets[labels[p] + 1], (r.protein_id, p))
            end
        end
        resolved[(String(r.protein_id), lowercase(String(r.PDB)))] = sets
    end
    keys_of(rows) = [(r.protein_id, r.PDB) for r in eachrow(rows)]
    validated = structures[startswith.(structures.decision, "validated"), :]
    validated_proteins = Set(validated.protein_id)
    review = structures[structures.decision .== "qscore_review", :]
    review_proteins = unique(review.protein_id)
    reference = _reference(structures)
    function row_for(rule_id, description, accepted_mask, not_evaluable, reference_pass)
        kept = vcat(keys_of(validated), keys_of(review[accepted_mask, :]))
        sets = [reduce(union, (resolved[k][i] for k in kept);
                    init = Set{Tuple{String, Int}}())
                for i in eachindex(LABEL_NAMES)]
        accepted_proteins = Set(review.protein_id[accepted_mask])
        filtered = setdiff(Set(review_proteins), accepted_proteins)
        (rule = rule_id, description = description,
            review_structures = nrow(review), review_accepted = count(accepted_mask),
            review_discarded = nrow(review) - count(accepted_mask) - not_evaluable,
            review_not_evaluable = not_evaluable,
            review_proteins = length(review_proteins),
            review_proteins_accepted = length(accepted_proteins),
            review_proteins_filtered_out = length(filtered),
            proteins_lost_from_pdb = length(setdiff(filtered, validated_proteins)),
            reference_structures = nrow(reference),
            reference_pass_fraction = reference_pass,
            dataset_structures = length(kept), dataset_proteins = length(unique(first.(kept))),
            resolved_order = length(sets[1]), resolved_disorder = length(sets[2]),
            resolved_disorder_binding = length(sets[3]))
    end
    rows = NamedTuple[]
    push!(rows, row_for(
        "keep_all_review", "all review structures kept", trues(nrow(review)),
        0, missing))
    push!(rows, row_for("drop_all_review", "all review structures discarded",
        falses(nrow(review)), 0, missing))
    for rule in rules
        results = review[!, Symbol("rule_", rule.id)]
        reference_results = reference[!, Symbol("rule_", rule.id)]
        pass = isempty(reference_results) ? missing :
               count(==("accepted"), reference_results) / length(reference_results)
        push!(rows,
            row_for(rule.id, rule.description, results .== "accepted",
                count(==("not_evaluable"), results), pass))
    end
    DataFrame(rows)
end

"""
    failure_table(structures, rules)

Per rule, structure group (review / reference) and failure target (label or
`order_vs_expected`, side `low` / `high`): number of structures failing on it.
"""
function failure_table(structures::AbstractDataFrame, rules)
    rows = NamedTuple[]
    groups = (("review", structures.decision .== "qscore_review"),
        ("reference",
            (structures.decision .== "validated_resolution") .&
            (structures.qscore_status .== "read")))
    for rule in rules, (group, mask) in groups, name in FAILURE_TARGETS,
        side in ("low", "high")

        failures = structures[mask, Symbol("failures_", rule.id)]
        push!(rows,
            (rule = rule.id, group = group, target = name, side = side,
                structures = count(f -> "$(name):$(side)" in split(f, ";"), failures)))
    end
    DataFrame(rows)
end

# ===========================================================================
# Global tables
# ===========================================================================

"""
    resolution_bin_table(best, structures)

Per resolution bin and DisProt label (best copies of the structures read):
residues, structures, quartiles of z and of raw Q, median expected Q.
"""
function resolution_bin_table(best::AbstractDataFrame, structures::AbstractDataFrame)
    resolution = Dict((r.protein_id, r.PDB) => r.resolution for r in eachrow(structures))
    rows = NamedTuple[]
    data = DataFrame(label_name = best.label_name, z = best.z_complex, q = best.q,
        key = collect(zip(best.protein_id, best.PDB)))
    data.resolution = [get(resolution, k, missing) for k in data.key]
    data.bin = resolution_bin.(data.resolution)
    data = data[.!ismissing.(data.z), :]
    for bin in vcat(_bin_label.(RESOLUTION_BINS), ["none"]), name in LABEL_NAMES

        sub = data[(data.bin .== bin) .& (data.label_name .== name), :]
        nrow(sub) == 0 && continue
        z = Float64.(sub.z)
        q = Float64.(sub.q)
        expected = collect(skipmissing(sub.resolution))
        push!(rows,
            (resolution_bin = bin, label_name = name, residues = nrow(sub),
                structures = length(unique(sub.key)), z_q25 = quantile(z, 0.25),
                z_median = median(z), z_q75 = quantile(z, 0.75),
                q_q25 = quantile(q, 0.25), q_median = median(q),
                q_q75 = quantile(q, 0.75),
                q_expected_median = isempty(expected) ? missing :
                                    median(expected_qscore.(expected))))
    end
    DataFrame(rows)
end

# ===========================================================================
# Plots
# ===========================================================================

const PLOT_DEFAULTS = (framestyle = :box, left_margin = 8Plots.mm,
    bottom_margin = 8Plots.mm, titlefontsize = 10)

const DECISION_COLORS = Dict("validated_resolution" => :steelblue,
    "validated_no_resolution" => :lightblue, "qscore_review" => :darkorange,
    "other_low_resolution" => :grey50)

function plot_decisions(structures, threshold, path)
    counts = [count(==(d), structures.decision) for d in QUALITY_DECISIONS]
    bars = bar(collect(QUALITY_DECISIONS), counts; legend = false,
        color = [DECISION_COLORS[d] for d in QUALITY_DECISIONS], xrotation = 20,
        ylabel = "structures", title = "Quality decision (resolution threshold $(threshold) Å)",
        bottom_margin = 14Plots.mm)
    for (i, c) in enumerate(counts)
        annotate!(bars, i - 0.5, c, text(string(c), 8, :center, :bottom))
    end
    histogram = plot(; title = "Resolution per method", xlabel = "resolution (Å)",
        ylabel = "structures", legend = :topright)
    for group in sort(unique(structures.method_group))
        values = collect(skipmissing(structures.resolution[structures.method_group .== group]))
        isempty(values) && continue
        stephist!(histogram, clamp.(values, 0, 8); bins = 0:0.25:8, linewidth = 2,
            label = "$(group) (n = $(length(values)))")
    end
    vline!(
        histogram, [threshold]; color = :black, linestyle = :dash, label = "$(threshold) Å")
    savefig(plot(bars, histogram; layout = (1, 2), size = (1300, 500), PLOT_DEFAULTS...),
        path)
end

function plot_label_vs_resolution(bins_table, threshold, path)
    order = [_bin_label(b) for b in RESOLUTION_BINS]
    present = filter(b -> b in bins_table.resolution_bin, order)
    isempty(present) && return nothing
    x = Dict(b => i for (i, b) in enumerate(present))
    panels = []
    for (column, low, high, ylabel, title) in (
        (:z_median, :z_q25, :z_q75, "z (complex)", "Normalized Q-score per label"),
        (:q_median, :q_q25, :q_q75, "Q-score", "Raw Q-score per label"))
        panel = plot(;
            xticks = (1:length(present), present), xlabel = "resolution bin (Å)",
            ylabel = ylabel, title = title * " (median, IQR)", legend = :topright)
        for name in LABEL_NAMES
            rows = bins_table[bins_table.label_name .== name, :]
            rows = rows[[b in present for b in rows.resolution_bin], :]
            nrow(rows) == 0 && continue
            xs = [x[b] for b in rows.resolution_bin]
            plot!(panel, xs, rows[!, column];
                ribbon = (
                    rows[!, column] .- rows[!, low], rows[!, high] .- rows[!, column]),
                fillalpha = 0.15, marker = :circle, linewidth = 2,
                color = LABEL_COLORS[name], label = name)
        end
        if column == :q_median
            expected = [begin
                            v = collect(skipmissing(bins_table.q_expected_median[bins_table.resolution_bin .== b]))
                            isempty(v) ? NaN : mean(v)
                        end
                        for b in present]
            plot!(panel, 1:length(present), expected; color = :black, linestyle = :dot,
                linewidth = 2, label = "expected Q (Pintilie 2020)")
        end
        cut = findfirst(
            b -> parse(Float64, split(replace(b, ">=" => ""), "-")[1]) >= threshold,
            present)
        cut === nothing || vline!(panel, [cut - 0.5]; color = :black, linestyle = :dash,
            label = "$(threshold) Å")
        push!(panels, panel)
    end
    savefig(plot(panels...; layout = (1, 2), size = (1400, 520), PLOT_DEFAULTS...), path)
end

function plot_contrasts(structures, threshold, path)
    read = structures[(structures.qscore_status .== "read") .& .!ismissing.(structures.resolution), :]
    nrow(read) == 0 && return nothing
    panels = []
    for (column, title, ylabel) in (
        (:dz_binding_order, "z binding - z order", "difference of medians (z)"),
        (:dz_disorder_order, "z disorder - z order", "difference of medians (z)"),
        (:dz_binding_disorder, "z binding - z disorder", "difference of medians (z)"),
        (:dq_order, "Q order - expected Q", "Q difference"))
        rows = read[.!ismissing.(read[!, column]), :]
        panel = plot(; title = title * " (per structure)", xlabel = "resolution (Å)",
            ylabel = ylabel, legend = false)
        nrow(rows) > 0 && scatter!(panel, rows.resolution, rows[!, column];
            markersize = 4, markerstrokewidth = 0, alpha = 0.7,
            color = [DECISION_COLORS[d] for d in rows.decision])
        hline!(panel, [0.0]; color = :grey50)
        vline!(panel, [threshold]; color = :black, linestyle = :dash)
        push!(panels, panel)
    end
    savefig(plot(panels...; layout = (1, 4), size = (2100, 480), PLOT_DEFAULTS...), path)
end

const MARGIN_COLORS = [:purple, :teal, :olive, :brown]

function plot_reference_intervals(structures, intervals, rules, path)
    read = structures[structures.qscore_status .== "read", :]
    panels = []
    for name in LABEL_NAMES
        column = Symbol("z_", name)
        panel = plot(;
            title = "Median z per structure: $(name)", xlabel = "median z (complex)",
            ylabel = "structures", legend = :topright, legendfontsize = 7)
        quartiles = intervals[(intervals.rule .== "quartiles") .& (intervals.label_name .== name), :]
        if nrow(quartiles) == 1 && !ismissing(quartiles.low[1])
            vspan!(
                panel, [quartiles.low[1], quartiles.high[1]]; color = :grey70, alpha = 0.3,
                label = "Q1-Q3 reference")
            vline!(panel, [quartiles.median[1]]; color = :black, linewidth = 2,
                label = "median reference")
        end
        for (decision, label) in (("validated_resolution", "reference (EM < threshold)"),
            ("qscore_review", "review (EM >= threshold)"))
            values = Float64.(collect(skipmissing(read[read.decision .== decision, column])))
            isempty(values) && continue
            stephist!(
                panel, values; bins = 25, linewidth = 2, color = DECISION_COLORS[decision],
                label = "$(label), n = $(length(values))")
        end
        for (k, rule) in enumerate(filter(r -> r.kind == :margin, rules))
            row = intervals[(intervals.rule .== rule.id) .& (intervals.label_name .== name), :]
            (nrow(row) == 1 && !ismissing(row.low[1])) || continue
            vline!(panel, [row.low[1], row.high[1]]; linestyle = :dash,
                color = MARGIN_COLORS[mod1(k, length(MARGIN_COLORS))],
                label = "median ± $(rule.low)")
        end
        row = intervals[(intervals.rule .== "central_90") .& (intervals.label_name .== name), :]
        nrow(row) == 1 && !ismissing(row.low[1]) &&
            vline!(panel, [row.low[1], row.high[1]]; linestyle = :dot, color = :black,
                linewidth = 2, label = "p5 / p95 reference")
        push!(panels, panel)
    end
    panel = plot(; title = "Q order - expected Q per structure", xlabel = "dq_order",
        ylabel = "structures", legend = :topright, legendfontsize = 7)
    for (decision, label) in (("validated_resolution", "reference (EM < threshold)"),
        ("qscore_review", "review (EM >= threshold)"))
        values = Float64.(collect(skipmissing(read[read.decision .== decision, :dq_order])))
        isempty(values) && continue
        stephist!(panel, values; bins = 25, linewidth = 2, color = DECISION_COLORS[decision],
            label = "$(label), n = $(length(values))")
    end
    for (k, rule) in enumerate(filter(r -> r.metric == :dq, rules))
        row = intervals[intervals.rule .== rule.id, :]
        (nrow(row) == 1 && !ismissing(row.low[1])) || continue
        vline!(panel, [row.low[1]]; linestyle = :dash,
            color = MARGIN_COLORS[mod1(k, length(MARGIN_COLORS))], label = rule.id)
    end
    vline!(panel, [0.0]; color = :black, label = "expected Q")
    push!(panels, panel)
    savefig(plot(panels...; layout = (1, 4), size = (2300, 520), PLOT_DEFAULTS...), path)
end

"Bars of several series side by side per category, with the value on top."
function grouped_bars!(panel, categories, series; width = 0.8)
    n = length(series)
    w = width / n
    for (k, (name, values, color)) in enumerate(series)
        x = collect(1:length(categories)) .- width / 2 .+ (k - 0.5) * w
        bar!(panel, x, values; bar_width = w, color = color, label = name, linewidth = 0)
        for (xi, v) in zip(x, values)
            annotate!(panel, xi, v, text(string(v), 7, :center, :bottom))
        end
    end
    plot!(panel; xticks = (1:length(categories), categories), xrotation = 20)
end

function plot_rule_effects(effects, path)
    rows = effects[.!in.(effects.rule, Ref(("keep_all_review", "drop_all_review"))), :]
    nrow(rows) == 0 && return nothing
    categories = rows.rule
    proteins = plot(;
        title = "Proteins with review structures (n = $(rows.review_proteins[1]))\n" *
                "accepted: >= 1 review structure kept; filtered out: none kept",
        ylabel = "proteins", legend = :outertop, legend_columns = -1)
    grouped_bars!(proteins, categories,
        [
            ("accepted", rows.review_proteins_accepted, :seagreen),
            ("filtered out", rows.review_proteins_filtered_out, :firebrick),
            ("of which lost from PDB", rows.proteins_lost_from_pdb, :darkred)])
    structures = plot(; title = "Review structures (n = $(rows.review_structures[1]))",
        ylabel = "structures", legend = :outertop, legend_columns = -1)
    grouped_bars!(structures, categories,
        [("accepted", rows.review_accepted, :seagreen),
            ("discarded", rows.review_discarded, :firebrick),
            ("not evaluable", rows.review_not_evaluable, :grey60)])
    pass = coalesce.(rows.reference_pass_fraction, 0.0)
    calibration = bar(categories, 100 .* pass; color = :steelblue, legend = false,
        xrotation = 20, ylims = (0, 105), ylabel = "% of reference structures",
        title = "Same rule on the validated EM reference structures (n = $(rows.reference_structures[1]))")
    for (i, v) in enumerate(pass)
        annotate!(calibration, i - 0.5, 100v, text("$(round(Int, 100v)) %", 8, :center, :bottom))
    end
    savefig(
        plot(proteins, structures, calibration; layout = (1, 3), size = (2200, 600),
            bottom_margin = 14Plots.mm, top_margin = 8Plots.mm, PLOT_DEFAULTS...),
        path)
end

function plot_failures(failures, rules, path)
    panels = []
    categories = ["$(n) $(s)" for n in FAILURE_TARGETS for s in ("low", "high")]
    for rule in rules
        panel = plot(; title = "$(rule.id): structures failing per target and side",
            ylabel = "structures", legend = :outertop, legend_columns = -1, titlefontsize = 9)
        series = []
        for (group, color) in (("review", :darkorange), ("reference", :steelblue))
            rows = failures[(failures.rule .== rule.id) .& (failures.group .== group), :]
            values = [sum(rows.structures[(rows.target .== n) .& (rows.side .== s)])
                      for n in FAILURE_TARGETS for s in ("low", "high")]
            push!(series, (group, values, color))
        end
        grouped_bars!(panel, categories, series)
        push!(panels, panel)
    end
    savefig(
        plot(panels...; layout = (length(panels), 1), size = (1300, 380length(panels)),
            bottom_margin = 10Plots.mm, PLOT_DEFAULTS...),
        path)
end

const TRACK_COLORS = cgrad([:grey60, :gold, :red], 3; categorical = true)

"""
Profile of one structure along UniProt: raw Q per label with the expected Q at
the map resolution (top), z with the reference quartiles (band) and median
(dashed) of each label (middle), DisProt labels (bottom).
"""
function plot_structure(summary, best::AbstractDataFrame, labels, intervals, rules, path)
    window = max(1, minimum(best.position) - 10):min(length(labels),
        maximum(best.position) + 10)
    xlims = (first(window) - 0.5, last(window) + 0.5)
    fmt(x) = ismissing(x) ? "NA" : string(round(x; digits = 2))
    verdict(r) = "$(r.id): $(summary[Symbol("rule_", r.id)])" *
                 (isempty(summary[Symbol("failures_", r.id)]) ? "" :
                  " ($(replace(summary[Symbol("failures_", r.id)], ";" => ", ")))")
    verdicts = join(
        [join(verdict.(chunk), "  |  ")
         for chunk in Iterators.partition(rules, 3)], "\n")
    raw = plot(; ylabel = "Q-score", legend = :outerright, legendfontsize = 7,
        titlefontsize = 8, xlims = xlims,
        title = "$(summary.protein_disprot_id) / $(summary.protein_id) - $(summary.PDB) " *
                "($(summary.method_group), $(coalesce(summary.resolution, "NA")) Å, " *
                "$(summary.decision); expected Q $(fmt(summary.q_expected)))\n" *
                "median Q order $(fmt(summary.q_order)), disorder $(fmt(summary.q_disorder)), " *
                "binding $(fmt(summary.q_disorder_binding)); dq order $(fmt(summary.dq_order))\n" *
                verdicts)
    for name in LABEL_NAMES
        rows = best[best.label_name .== name, :]
        nrow(rows) == 0 && continue
        scatter!(raw, rows.position, rows.q; markersize = 3, markerstrokewidth = 0,
            color = LABEL_COLORS[name], label = name)
    end
    ismissing(summary.q_expected) ||
        hline!(raw, [summary.q_expected]; color = :black, linestyle = :dot, linewidth = 2,
            label = "expected Q")
    profile = plot(; ylabel = "z (complex)", legend = false, xlims = xlims)
    for name in LABEL_NAMES
        row = intervals[(intervals.rule .== "quartiles") .& (intervals.label_name .== name), :]
        nrow(row) == 1 && !ismissing(row.low[1]) || continue
        hspan!(
            profile, [row.low[1], row.high[1]]; color = LABEL_COLORS[name], alpha = 0.12,
            label = "")
        hline!(profile, [row.median[1]]; color = LABEL_COLORS[name], linestyle = :dash,
            label = "")
    end
    for name in LABEL_NAMES
        rows = best[(best.label_name .== name) .& .!ismissing.(best.z_complex), :]
        nrow(rows) == 0 && continue
        scatter!(profile, rows.position, rows.z_complex; markersize = 3,
            markerstrokewidth = 0, color = LABEL_COLORS[name], label = name)
    end
    hline!(profile, [0.0]; color = :grey50, label = "")
    track = heatmap(collect(window), 1:1, reshape(Float64.(labels[window]), 1, :);
        c = TRACK_COLORS, clims = (-0.5, 2.5), colorbar = false,
        yticks = (1:1, ["DisProt 0/1/2"]), xlabel = "UniProt position", xlims = xlims)
    figure = plot(raw, profile, track; layout = grid(3, 1; heights = [0.45, 0.4, 0.15]),
        size = (clamp(5length(window), 1100, 2400), 900), left_margin = 10Plots.mm,
        top_margin = 4Plots.mm, bottom_margin = 6Plots.mm, framestyle = :box, link = :x)
    savefig(figure, path)
end

"""
Example profiles: review structures accepted by the quartiles, accepted only by
the central 90 %, discarded even by the central 90 %, discarded by the
expected-Q rule (p5); and reference structures. Most observed residues first.
"""
function example_plots(structures, best, labels_by_protein, intervals, rules, examples_dir,
        n_examples)
    nrow(best) == 0 && return 0
    grouped = Dict((first(g.protein_id), first(g.PDB)) => DataFrame(g)
    for g in groupby(best, [:protein_id, :PDB]))
    read = structures[structures.qscore_status .== "read", :]
    read.n_observed = read.n_order .+ read.n_disorder .+ read.n_disorder_binding
    review = read[read.decision .== "qscore_review", :]
    sets = (
        "review_accepted_quartiles" => review[review.rule_quartiles .== "accepted", :],
        "review_accepted_central_90_only" =>
            review[(review.rule_quartiles .!= "accepted") .& (review.rule_central_90 .== "accepted"), :],
        "review_discarded_central_90" => review[review.rule_central_90 .== "discarded", :],
        "review_discarded_expected_p5" => review[review.rule_expected_p5 .== "discarded", :],
        "reference_validated" => read[read.decision .== "validated_resolution", :])
    n_written = 0
    for (folder, rows) in sets
        nrow(rows) == 0 && continue
        rows = first(sort(rows, order(:n_observed; rev = true)), n_examples)
        mkpath(joinpath(examples_dir, folder))
        for summary in eachrow(rows)
            key = (summary.protein_id, summary.PDB)
            haskey(grouped, key) || continue
            plot_structure(summary, grouped[key], labels_by_protein[summary.protein_id],
                intervals, rules,
                joinpath(examples_dir, folder,
                    "$(summary.protein_disprot_id)_$(summary.protein_id)_$(summary.PDB).png"))
            n_written += 1
        end
    end
    n_written
end

# ===========================================================================
# Column definitions
# ===========================================================================

const _COLUMN_DEFINITIONS = [
    "structures.csv.gz" => "one row per `pdb_contacts` row (status `ok`) with its quality decision, Q-score statistics when read, and the result of each Q-score rule",
    "decision" => "`validated_resolution` (resolution < threshold), `validated_no_resolution` (no resolution, e.g. NMR), `qscore_review` (cryo-EM >= threshold: decided by the Q-score rule), `other_low_resolution` (X-ray or other >= threshold: B-factor annex)",
    "qscore_status" => "`read`, `not_read` (not cryo-EM, or --qscore_scope review on a validated structure), `no_validation_report`, `no_qscore` (report without Q-scores), `no_qscore_spread` (sd undefined), `no_sifts`, `no_protein`, `read_error`",
    "qscore_attribute" => "name of the Q-score attribute read in the validation XML",
    "mean_q_complex / median_q_complex / dq_complex" => "mean and median raw Q of the complex (target + partner polymer chains); `dq_complex` = mean Q - expected Q",
    "mean_q_reference / sd_q_reference / outlier_fraction" => "normalization reference: mean and sd of the complex Q after Smith et al. (2003) outlier removal, and fraction removed",
    "n_<label> / coverage_<label>" => "best-copy residues observed per DisProt label (`order` 0, `disorder` 1, `disorder_binding` 2) and fraction of the label's residues inside the observed UniProt span that have coordinates",
    "z_<label> / q_<label>" => "median normalized Q (z over the complex, high = better resolved than the rest of the complex) and median raw Q of the label; missing with < --min_label_residues residues",
    "dz_binding_order / dz_disorder_order / dz_binding_disorder" => "differences of the label medians (z)",
    "q_expected / dq_order / fraction_order_below_expected" => "expected average Q at the map resolution (-0.1775 R + 1.1192, Pintilie et al. 2020), median Q of the ordered residues minus expected Q, fraction of ordered residues below the expected Q",
    "rule_<rule>" => "`accepted`, `discarded` or `not_evaluable`; computed for the reference structures too (calibration)",
    "failures_<rule>" => "targets outside the interval and side: `order:low`, `disorder_binding:high`, `order_vs_expected:low`, ... (listed even when --one_sided ignores them)",
    "residues.csv.gz" => "one row per residue of the target chains mapped to UniProt (structures read); `best_copy` marks the copy used in the statistics (highest z when several target chains)",
    "q / z_complex / z_chain" => "residue Q-score of the wwPDB validation report (average over its atoms), z-score over the complex and over the residue's chain",
    "resolution_bins.csv.gz" => "per resolution bin and label: residues, structures, quartiles of z and raw Q, median expected Q",
    "reference_intervals.csv.gz" => "per rule and label: metric (`z` or `dq`), reference structures (validated cryo-EM read), median and interval [low, high]",
    "rule_effects.csv.gz" => "per rule: review structures accepted / discarded / not evaluable, review proteins accepted / filtered out / lost from the PDB labels, fraction of reference structures that would pass, dataset structures, proteins and residues with coordinates per label (validated + accepted EM review); baselines keep_all_review / drop_all_review",
    "rule_failures.csv.gz" => "per rule, group (review / reference), target and side: structures outside the interval",
    "classification_template.csv" => "Q-score review structures with label medians, rule results and empty `decision_qscore` / `comment` columns"
]

# ===========================================================================
# Command line
# ===========================================================================

"""
Annex: structure quality rules of the PDB contacts and global analysis of the
Q-scores, to choose a Q-score limit for the low-resolution cryo-EM structures.

Rules (T = --resolution_threshold, 3 Å):
1. resolution < T: validated;
2. no resolution (NMR, ...): validated;
3. resolution >= T and cryo-EM: Q-score review;
4. resolution >= T and X-ray: B-factor annex (not decided here).

Q-score review: per-residue Q-scores are read from the wwPDB validation
reports. For each DisProt label (order 0, disorder 1, disorder binding 2), the
per-structure median of the normalized Q (z-score over the complex after
median/MAD outlier removal) is compared to the distribution of the same median
in the validated cryo-EM structures (reference, read with --qscore_scope all).
Intervals compared: quartiles, median ± margin (--median_margin), central 90 %.
Absolute rules: median Q of the ordered residues vs the expected Q at the
map resolution (p5 of the reference, or --expected_margin). The same tests on
the reference structures show how strict each rule is.

Run from repository root:
  julia scripts/annex_qscore_analysis.jl

Complete example:
  julia +1.12 --threads=8 scripts/annex_qscore_analysis.jl --dataset_path data/dataset/cluster_dataset_labels.csv.gz --pdb_contacts_path data/derived/pdb_contacts/pdb_contacts.csv.gz --resolution_threshold 3.0 --sifts_xml_dir /alpha/database/sift_new-2025-10-27/sift_files --n_examples 12 --output_dir data/scratch/qscore_analysis
"""
function parse_command_line(args)
    settings = ArgParseSettings(description = "Annex: structure quality rules and Q-score analysis of the cryo-EM PDB contacts.")
    @add_arg_table! settings begin
        "--dataset_path"
        help = "Final dataset CSV (gzip) with residue_labels."
        arg_type = String
        default = DEFAULT_DATASET_PATH
        "--pdb_contacts_path"
        help = "Contacts table of 19_pdb_contacts.jl (status `ok` rows are analysed)."
        arg_type = String
        default = DEFAULT_PDB_CONTACTS_PATH
        "--pdb_log_path"
        help = "Optional PDB log of 20_aggregated_labels.jl, with --only_used."
        arg_type = String
        default = DEFAULT_PDB_LOG_PATH
        "--only_used"
        help = "Only the structures used by script 20 (reason `used` in the PDB log)."
        action = :store_true
        "--resolution_threshold"
        help = "Validated below this resolution (Å, strict); at or above: EM Q-score review."
        arg_type = Float64
        default = 3.0
        "--qscore_scope"
        help = "`all`: read the Q-scores of every cryo-EM structure (validated ones as reference); `review`: only the Q-score review structures."
        arg_type = String
        default = "all"
        "--min_label_residues"
        help = "Minimum observed residues of a label for its median / contrasts in a structure."
        arg_type = Int
        default = 3
        "--median_margin"
        help = "Margin (z units) of the `median ± margin` rule (repeatable). Default: 0.25 and 0.5."
        arg_type = Float64
        action = :append_arg
        "--expected_margin"
        help = "Margin (Q units) of the `expected_minus_<m>` rule (repeatable). Default: 0.05 and 0.1."
        arg_type = Float64
        action = :append_arg
        "--one_sided"
        help = "Discard only on `order:low` / `order_vs_expected:low` (ordered residues worse resolved than the reference)."
        action = :store_true
        "--qscore_attribute"
        help = "Per-residue Q-score attribute of the validation XML `ModelledSubgroup` (any `Q_score`-like name is tried otherwise)."
        arg_type = String
        default = "Q_score"
        "--validation_dir"
        help = "Directory with wwPDB validation XML files `1abc_validation.xml.gz` (repeatable; flat or `ab/1abc/` layout)."
        arg_type = String
        action = :append_arg
        "--sifts_xml_dir"
        help = "Directory with SIFTS XML files (repeatable)."
        arg_type = String
        action = :append_arg
        "--no_download"
        help = "Do not download missing validation reports / SIFTS: those structures are skipped."
        action = :store_true
        "--n_examples"
        help = "Profile plots per example folder."
        arg_type = Int
        default = 12
        "--output_dir"
        help = "Output directory."
        arg_type = String
        default = DEFAULT_OUTPUT_DIR
    end
    parsed = parse_args(args, settings)
    for key in ("validation_dir", "sifts_xml_dir")
        parsed[key] = something(parsed[key], String[])
    end
    margins = something(parsed["median_margin"], Float64[])
    parsed["median_margin"] = isempty(margins) ? [0.25, 0.5] : sort!(unique(margins))
    expected = something(parsed["expected_margin"], Float64[])
    parsed["expected_margin"] = isempty(expected) ? [0.05, 0.1] : sort!(unique(expected))
    parsed["qscore_scope"] in ("all", "review") ||
        error("--qscore_scope must be `all` or `review`")
    parsed
end

# ===========================================================================
# Main
# ===========================================================================

function main(args = ARGS)
    options = parse_command_line(args)
    output_dir = normpath(options["output_dir"])
    mkpath(output_dir)
    threshold = options["resolution_threshold"]
    min_residues = options["min_label_residues"]

    dataset = read_final_dataset_csv(options["dataset_path"])
    labels_by_protein = _dataset_residue_labels_by_protein(dataset)
    contacts = DataFrame(CSV.File(options["pdb_contacts_path"]; stringtype = String,
        types = Dict(:resolution => Float64, :PDB => String)))
    _require_columns(contacts,
        [:protein_disprot_id, :protein_id, :PDB, :method, :resolution, :status,
            :chains, :partner_chains, :resolved_positions],
        "pdb_contacts")
    contacts = contacts[contacts.status .== "ok", :]
    contacts.PDB = lowercase.(contacts.PDB)
    if options["only_used"]
        log = DataFrame(CSV.File(options["pdb_log_path"]; stringtype = String))
        used = Set((String(r.protein_id), lowercase(String(r.PDB)))
        for r in eachrow(log) if coalesce(r.reason, "") == "used")
        contacts = contacts[[(r.protein_id, r.PDB) in used for r in eachrow(contacts)], :]
    end
    contacts.method_group = method_group.(contacts.method)
    contacts.decision = [quality_decision(r.method, r.resolution; threshold = threshold)
                         for r in eachrow(contacts)]
    println("Structures (pdb_contacts status ok): $(nrow(contacts)) ",
        "($(length(unique(contacts.protein_id))) proteins)")
    show(stdout, MIME("text/plain"),
        sort!(combine(groupby(contacts, [:decision, :method_group]), nrow => :structures,
            :protein_id => (x -> length(unique(x))) => :proteins)))
    println()

    # Q-scores.
    download_dir = options["no_download"] ? nothing :
                   joinpath(DEFAULT_SCRATCH_DIR, "qscore_analysis_files")
    readable(i) = contacts.method_group[i] == "em" &&
                  !ismissing(contacts.resolution[i]) &&
                  (options["qscore_scope"] == "all" ||
                   contacts.decision[i] == "qscore_review")
    selected = filter(readable, 1:nrow(contacts))
    println("\nReading the Q-scores of $(length(selected)) cryo-EM structures ",
        "($(options["qscore_scope"]); $(nthreads()) threads; ",
        download_dir === nothing ? "no download" :
        "missing files downloaded to $(download_dir)",
        ")...")
    results = Vector{Any}(nothing, nrow(contacts))
    lock_log = ReentrantLock()
    logger(message) = lock(() -> println(message), lock_log)
    done = Threads.Atomic{Int}(0)
    @threads :dynamic for i in selected
        row = contacts[i, :]
        labels = get(labels_by_protein, String(row.protein_id), nothing)
        results[i] = try
            if labels === nothing
                (status = "no_protein",)
            else
                validation = _validation_xml_path(row.PDB;
                    validation_dirs = options["validation_dir"],
                    download_dir = download_dir === nothing ? nothing :
                                   joinpath(download_dir, "validation_reports"),
                    logger = logger)
                if validation === nothing
                    (status = "no_validation_report",)
                else
                    sifts = _sifts_xml_path(
                        row.PDB; sifts_xml_dirs = options["sifts_xml_dir"],
                        download_dir = download_dir === nothing ? nothing :
                                       joinpath(download_dir, "sifts_xml"),
                        logger = logger)
                    if sifts === nothing
                        (status = "no_sifts",)
                    else
                        analyse_structure(row, labels; validation = validation,
                            sifts = sifts, attribute = options["qscore_attribute"])
                    end
                end
            end
        catch err
            logger("$(row.protein_id)/$(row.PDB): $(sprint(showerror, err))")
            (status = "read_error",)
        end
        n = Threads.atomic_add!(done, 1) + 1
        n % 100 == 0 && logger("  $(n)/$(length(selected)) structures")
    end

    residue_rows = NamedTuple[]
    for result in results
        result !== nothing && result.status == "read" &&
            append!(residue_rows, result.residues)
    end
    residues = DataFrame(residue_rows)
    if nrow(residues) == 0
        residues = DataFrame(protein_disprot_id = String[], protein_id = String[],
            PDB = String[], chain = String[], position = Int[], residue_label = Int[],
            label_name = String[], q = Float64[], z_complex = Union{Missing, Float64}[],
            z_chain = Union{Missing, Float64}[])
    end
    mark_best_copy!(residues)
    best = residues[residues.best_copy, :]
    best_by_structure = Dict((first(g.protein_id), first(g.PDB)) => DataFrame(g)
    for g in groupby(best, [:protein_id, :PDB]))

    summary_rows = NamedTuple[]
    for i in 1:nrow(contacts)
        row = contacts[i, :]
        result = results[i]
        status = result === nothing ? "not_read" : result.status
        key = (String(row.protein_id), row.PDB)
        metrics = Dict{Symbol, Any}(c => missing for c in STRUCTURE_METRIC_COLUMNS)
        if status == "read" && haskey(best_by_structure, key)
            merge!(metrics,
                structure_metrics(best_by_structure[key], labels_by_protein[key[1]];
                    min_residues = min_residues, resolution = row.resolution))
        end
        read_ok = status == "read"
        reference = read_ok ? result.reference : nothing
        expected = ismissing(row.resolution) ? missing : expected_qscore(row.resolution)
        q_mean = read_ok ? result.q_complex_mean : missing
        push!(summary_rows,
            (protein_disprot_id = String(row.protein_disprot_id), protein_id = key[1],
                PDB = key[2], method = coalesce(row.method, "missing"),
                method_group = row.method_group, resolution = row.resolution,
                decision = row.decision, qscore_status = status,
                qscore_attribute = read_ok ? result.attribute : missing,
                n_complex_residues = read_ok ? result.n_complex_residues : missing,
                mean_q_complex = q_mean,
                median_q_complex = read_ok ? result.q_complex_median : missing,
                dq_complex = (ismissing(q_mean) || ismissing(expected)) ? missing :
                             q_mean - expected,
                mean_q_reference = reference === nothing ? missing : reference.mean,
                sd_q_reference = reference === nothing ? missing : reference.sd,
                outlier_fraction = reference === nothing || reference.n == 0 ? missing :
                                   reference.n_outliers / reference.n,
                (c => metrics[c] for c in STRUCTURE_METRIC_COLUMNS)...))
    end
    structures = DataFrame(summary_rows)
    bins_table = resolution_bin_table(best, structures)
    rules = qscore_rules(options["median_margin"], options["expected_margin"])
    intervals = reference_intervals(structures, rules)
    for rule in rules
        evaluations = [evaluate_structure(r, intervals, rule; one_sided = options["one_sided"])
                       for r in eachrow(structures)]
        structures[!, Symbol("rule_", rule.id)] = first.(evaluations)
        structures[!, Symbol("failures_", rule.id)] = last.(evaluations)
    end
    effects = rule_effects(structures, contacts, labels_by_protein, rules)
    failures = failure_table(structures, rules)

    # Outputs.
    _write_csv_gz(residues, joinpath(output_dir, "residues.csv.gz"))
    _write_csv_gz(structures, joinpath(output_dir, "structures.csv.gz"))
    _write_csv_gz(bins_table, joinpath(output_dir, "resolution_bins.csv.gz"))
    _write_csv_gz(intervals, joinpath(output_dir, "reference_intervals.csv.gz"))
    _write_csv_gz(effects, joinpath(output_dir, "rule_effects.csv.gz"))
    _write_csv_gz(failures, joinpath(output_dir, "rule_failures.csv.gz"))
    template = structures[structures.decision .== "qscore_review",
        vcat(
            [:protein_disprot_id, :protein_id, :PDB, :method, :resolution,
                :qscore_status, :mean_q_complex, :q_expected, :q_order, :q_disorder,
                :q_disorder_binding, :dq_order, :z_order, :z_disorder, :z_disorder_binding],
            [Symbol(p, r.id) for r in rules for p in ("rule_", "failures_")])]
    template.decision_qscore = fill("", nrow(template))
    template.comment = fill("", nrow(template))
    CSV.write(joinpath(output_dir, "classification_template.csv"), template)
    plot_dir = joinpath(output_dir, "plots")
    mkpath(plot_dir)
    plot_decisions(structures, threshold, joinpath(plot_dir, "quality_decisions.png"))
    if nrow(best) > 0
        plot_label_vs_resolution(bins_table, threshold,
            joinpath(plot_dir, "qscore_by_label_vs_resolution.png"))
        plot_contrasts(structures, threshold, joinpath(plot_dir, "label_contrasts_vs_resolution.png"))
        plot_reference_intervals(structures, intervals, rules,
            joinpath(plot_dir, "reference_intervals.png"))
        plot_rule_effects(effects, joinpath(plot_dir, "rule_effects.png"))
        plot_failures(failures, rules, joinpath(plot_dir, "rule_failures_by_target.png"))
    end
    n_examples = example_plots(structures, best, labels_by_protein, intervals, rules,
        joinpath(output_dir, "examples"), options["n_examples"])

    # Terminal summary.
    println("\nQ-score status:")
    show(stdout, MIME("text/plain"),
        sort!(combine(groupby(structures, [:decision, :qscore_status]), nrow =>
            :structures)))
    println("\n\nReference intervals (validated cryo-EM):")
    show(stdout, MIME("text/plain"), intervals; allrows = true)
    println("\n\nEffect of each rule on the Q-score review structures:")
    show(stdout, MIME("text/plain"),
        effects[
            :, [:rule, :review_accepted, :review_discarded, :review_not_evaluable,
                :review_proteins_accepted, :review_proteins_filtered_out,
                :proteins_lost_from_pdb, :reference_pass_fraction, :resolved_disorder_binding]];
        allrows = true, allcols = true)
    println()

    _write_artifact_readme(joinpath(output_dir, "README.md");
        title = "Annex: structure quality rules and Q-score analysis of the cryo-EM PDB contacts",
        description = """
Quality rules (T = $(threshold) Å): resolution < T validated; no resolution
(NMR) validated; cryo-EM at resolution >= T sent to a Q-score review; X-ray at
resolution >= T left to the B-factor annex. Per-residue Q-scores (Pintilie et
al. 2020) are read from the wwPDB EM validation reports. Q-score review: for
each DisProt label (order, disorder, disorder binding), the median normalized
Q of the structure (z-score over the complex after median/MAD outlier removal)
is compared to the distribution of the same median in the validated cryo-EM
structures ($(options["qscore_scope"]) structures read); the median Q of the
ordered residues is also compared to the expected Q at the map resolution
(-0.1775 R + 1.1192). Rules compared: quartiles, median ± $(join(options["median_margin"], " / ")),
central 90 %, expected Q (p5 of the reference, - $(join(options["expected_margin"], " / ")));
$(options["one_sided"] ? "one-sided: only ordered residues worse resolved than the reference discard" : "two-sided: any label outside its interval discards").
The same tests on the reference structures give the strictness of each rule.

## References

$(REFERENCES)
""",
        script_relpath = _relpath_from_repo(@__FILE__),
        inputs = ["Dataset" => _relpath_from_repo(options["dataset_path"]),
            "PDB contacts" => _relpath_from_repo(options["pdb_contacts_path"])],
        outputs = ["structures.csv.gz" => "$(nrow(structures)) structures",
            "residues.csv.gz" => "$(nrow(residues)) residues",
            "resolution_bins.csv.gz" => "$(nrow(bins_table)) rows",
            "reference_intervals.csv.gz" => "$(nrow(intervals)) rows",
            "rule_effects.csv.gz" => "$(nrow(effects)) rules",
            "rule_failures.csv.gz" => "$(nrow(failures)) rows",
            "classification_template.csv" => "$(nrow(template)) review structures",
            "examples/" => "$(n_examples) profile plots"],
        parameters = ["Resolution threshold (Å, strict)" => threshold,
            "Q-scores read" => options["qscore_scope"],
            "Q-score attribute" => options["qscore_attribute"],
            "Minimum residues per label" => min_residues,
            "Median margins (z)" => join(options["median_margin"], ", "),
            "Expected-Q margins (Q)" => join(options["expected_margin"], ", "),
            "One-sided" => options["one_sided"],
            "Expected Q" => "$(QE_SLOPE) R + $(QE_INTERCEPT)",
            "Outlier rule (modified Z)" => OUTLIER_MODIFIED_Z,
            "Only structures used by script 20" => options["only_used"],
            "Missing files downloaded" => !options["no_download"]],
        columns = _COLUMN_DEFINITIONS)
    println("\nOutputs written to $(output_dir).")
    nothing
end

main()
