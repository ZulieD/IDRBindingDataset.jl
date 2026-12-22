using DataFrames
using CodecZlib
using Statistics

# ---------------------------------------------------------------------------
# Structure quality of the PDB contacts (20_structure_quality.jl).
#
# A structure whose resolution is below `STRUCTURE_QUALITY_MAX_RESOLUTION`, or
# that has no resolution at all (NMR), is kept as it is. At or above that
# resolution the structure is reviewed with the measure of its own method:
#
# - X-ray (and the other diffraction methods): Cα B-factors of the
#   coordinates. A high B-factor means a mobile / poorly defined residue, so
#   only the upper bound of the reference is a defect.
# - cryo-EM: per-residue Q-scores of the wwPDB validation reports (Pintilie et
#   al. 2020). A low Q-score means a residue that the map does not support, so
#   only the lower bound of the reference is a defect.
#
# Both measures are normalized inside each structure (z-score over the polymer
# residues of the complex after the median/MAD outlier removal of Smith et al.
# 2003), because raw B-factors and raw Q-scores are not comparable between
# structures. The review looks at the ORDERED residues only (DisProt label 0):
# the disordered and binding residues are expected to be mobile or weakly
# resolved, so they say nothing about the quality of the model. The median
# normalized value of the ordered residues of the structure is compared to the
# central 90 % ([p5, p95]) of the same median over the validated structures of
# the same method, one-sided: above p95 for the B-factors, below p5 for the
# Q-scores.
#
# References: Karplus & Schulz 1985; Parthasarathy & Murthy 1997; Smith et al.
# 2003 (normalization after median/MAD outlier removal); Carugo 2018, 2022
# (B-factors depend on the resolution: normalize before comparing); Wlodawer et
# al. 2017 (B-factors of cryo-EM models are often meaningless, hence the
# Q-score); Pintilie et al. 2020, 2025 and wwPDB 2022 (Q-score).
# ---------------------------------------------------------------------------

"Resolution (Å, strict) below which a structure is kept without review."
const STRUCTURE_QUALITY_MAX_RESOLUTION = 3.0

"Ordered residues a structure needs for its median to be computed."
const STRUCTURE_QUALITY_MIN_ORDER_RESIDUES = 3

"Outlier rule of Smith et al. (2003): modified Z `0.6745 |x - median| / MAD`."
const STRUCTURE_QUALITY_OUTLIER_Z = 3.5

"Central 90 % of the reference: `[p5, p95]` of the per-structure medians."
const STRUCTURE_QUALITY_CENTRAL_LOW = 0.05
const STRUCTURE_QUALITY_CENTRAL_HIGH = 0.95

"Quality decisions of a structure (`decision` column)."
const STRUCTURE_QUALITY_DECISIONS = ("validated_resolution", "validated_no_resolution",
    "bfactor_review", "qscore_review")

"Reviewed measures (`metric` column): B-factors for X-ray, Q-scores for cryo-EM."
const STRUCTURE_QUALITY_METRICS = ("bfactor", "qscore")

"""
    _quality_method_group(method)::String

`xray`, `em`, `nmr`, `other` or `missing` from the PDB method text
(`X-RAY DIFFRACTION`, `ELECTRON MICROSCOPY`, `SOLUTION NMR`, ...).
"""
function _quality_method_group(method)::String
    (ismissing(method) || isempty(strip(string(method)))) && return "missing"
    text = uppercase(string(method))
    text == "MISSING" && return "missing"
    occursin("NMR", text) && return "nmr"
    (occursin("MICROSCOPY", text) || text == "EM" || occursin("CRYO", text)) && return "em"
    occursin("X-RAY", text) && return "xray"
    "other"
end

"""
    structure_quality_decision(method, resolution; max_resolution)

`validated_no_resolution` (no resolution: NMR, ...), `validated_resolution`
(resolution < `max_resolution`), `qscore_review` (cryo-EM at or above it) or
`bfactor_review` (X-ray and the other methods at or above it).
"""
function structure_quality_decision(method, resolution;
        max_resolution::Real = STRUCTURE_QUALITY_MAX_RESOLUTION)::String
    ismissing(resolution) && return "validated_no_resolution"
    resolution < max_resolution && return "validated_resolution"
    _quality_method_group(method) == "em" ? "qscore_review" : "bfactor_review"
end

"Measure reviewed for a decision: `qscore`, `bfactor` or `` (validated)."
function structure_quality_metric(decision::AbstractString)::String
    decision == "qscore_review" ? "qscore" : decision == "bfactor_review" ? "bfactor" : ""
end

"""
    _quality_robust_reference(values; cutoff = STRUCTURE_QUALITY_OUTLIER_Z)

Mean and standard deviation of `values` after removing the outliers of Smith
et al. (2003): modified Z `0.6745 |x - median| / MAD > cutoff` (Iglewicz &
Hoaglin). Returns `(mean, sd, n, n_outliers)`; `sd` is `NaN` when undefined
(fewer than 3 values, or all values equal).
"""
function _quality_robust_reference(values::AbstractVector{<:Real};
        cutoff::Real = STRUCTURE_QUALITY_OUTLIER_Z)
    n = length(values)
    n < 3 && return (mean = NaN, sd = NaN, n = n, n_outliers = 0)
    med = median(values)
    mad = median(abs.(values .- med))
    kept = mad > 0 ? values[0.6745 .* abs.(values .- med) ./ mad .<= cutoff] : values
    length(kept) < 3 && (kept = values)
    deviation = std(kept)
    (mean = mean(kept), sd = deviation > 1e-6 ? deviation : NaN, n = n,
        n_outliers = n - length(kept))
end

"Chains of a `;`-separated cell of the contacts table."
function _quality_split_chains(value)
    (ismissing(value) || isempty(strip(string(value)))) ? String[] :
    String.(split(string(value), ";"))
end

"""
    structure_order_median_z(entries, row, records, labels;
        min_residues = STRUCTURE_QUALITY_MIN_ORDER_RESIDUES, best = :max)

Median normalized value of the ORDERED residues (DisProt label 0) of one
structure. `entries` are the measured polymer residues of the first model,
`(chain, number, value)` with the author chain and the PDB residue number as
written in SIFTS (`resnum` + insertion code); `row` is the contacts row
(`protein_id`, `chains`, `partner_chains`), `records` the SIFTS residue
records by chain and `labels` the DisProt labels of the protein.

The reference of the z-score is the complex (target + partner chains) after
the outlier removal of `_quality_robust_reference`. When the protein is
present in several target chains, the best copy of each UniProt position is
kept: the highest z with `best = :max` (Q-scores: high = well resolved), the
lowest with `best = :min` (B-factors: low = well ordered).

Returns `(status, z_order, n_order, n_complex_residues, reference)`; `status`
is `read`, `no_reference` (fewer than 3 measured residues in the complex, or
no spread) or `no_order_residues`, and `z_order` is `missing` with fewer than
`min_residues` ordered residues.
"""
function structure_order_median_z(entries, row, records::AbstractDict,
        labels::AbstractVector{<:Integer};
        min_residues::Integer = STRUCTURE_QUALITY_MIN_ORDER_RESIDUES,
        best::Symbol = :max)
    best in (:max, :min) || throw(ArgumentError("best must be :max or :min."))
    targets = _quality_split_chains(row.chains)
    chains = Set(vcat(targets, _quality_split_chains(row.partner_chains)))
    complex_values = Float64[entry.value for entry in entries if entry.chain in chains]
    reference = _quality_robust_reference(complex_values)
    isnan(reference.sd) && return (status = "no_reference", z_order = missing, n_order = 0,
        n_complex_residues = length(complex_values), reference = reference)
    by_position = Dict{Int, Float64}()
    for chain in targets
        mapping = _pdb_to_uniprot_positions(get(records, chain, SIFTSResidueRecord[]),
            String(row.protein_id))
        for entry in entries
            entry.chain == chain || continue
            position = get(mapping, entry.number, 0)
            1 <= position <= length(labels) || continue
            labels[position] == _RESIDUE_LABEL_ORDERED || continue
            z = (entry.value - reference.mean) / reference.sd
            previous = get(by_position, position, nothing)
            if previous === nothing || (best === :max ? z > previous : z < previous)
                by_position[position] = z
            end
        end
    end
    n_order = length(by_position)
    n_order == 0 && return (status = "no_order_residues", z_order = missing, n_order = 0,
        n_complex_residues = length(complex_values), reference = reference)
    (status = "read",
        z_order = n_order >= min_residues ? median(collect(values(by_position))) : missing,
        n_order = n_order, n_complex_residues = length(complex_values),
        reference = reference)
end

# ---------------------------------------------------------------------------
# B-factors of the coordinates (X-ray)
# ---------------------------------------------------------------------------

_quality_parse_number(value)::Union{Missing, Float64} = value isa Real ? Float64(value) :
                                                        something(
    tryparse(Float64, strip(string(value))), missing)

"""
    bfactor_entries(residues)

`(chain, number, value)` of every polymer residue of `residues` (MIToS
residues of the first model) with a Cα B-factor: the per-residue value used by
Karplus & Schulz (1985), Smith et al. (2003) and Seoane & Carbone (2021).
"""
function bfactor_entries(residues)
    entries = NamedTuple{(:chain, :number, :value), Tuple{String, String, Float64}}[]
    for residue in residues
        _is_polymer_residue(residue) || continue
        index = findfirst(atom -> strip(atom.atom) == "CA", residue.atoms)
        index === nothing && continue
        value = _quality_parse_number(residue.atoms[index].B)
        ismissing(value) && continue
        push!(entries, (chain = String(residue.id.chain),
            number = String(residue.id.number), value = Float64(value)))
    end
    entries
end

# ---------------------------------------------------------------------------
# Q-scores of the wwPDB validation reports (cryo-EM)
# ---------------------------------------------------------------------------

"Per-residue Q-score attribute of a `ModelledSubgroup` element."
const QSCORE_DEFAULT_ATTRIBUTE = "Q_score"

const _SUBGROUP_REGEX = r"<ModelledSubgroup\b([^>]*)>"
const _ATTRIBUTE_REGEX = r"([A-Za-z_][\w.\-]*)\s*=\s*\"([^\"]*)\""
const _QSCORE_NAME_REGEX = r"^q_?score$"i

"Q-score attribute of a `ModelledSubgroup`: `attribute`, else a `Q_score`-like name."
function _qscore_key(attributes::AbstractDict, attribute::AbstractString)
    haskey(attributes, attribute) && return attribute
    for name in keys(attributes)
        occursin(_QSCORE_NAME_REGEX, name) && return name
    end
    nothing
end

"""
    read_validation_qscores(path; attribute = QSCORE_DEFAULT_ATTRIBUTE)

Per-residue Q-scores of the first model of a wwPDB validation XML
(`1abc_validation.xml.gz`): `(entries, attribute)` with `entries` the
`(chain, number, value)` of its `ModelledSubgroup` elements (author `chain`,
`resnum` + `icode`, first alternate location kept) and `attribute` the name
read, `nothing` when the report carries no Q-score (no map, older report).
The Q-score of a residue in the report is the average over its atoms.
"""
function read_validation_qscores(path::AbstractString;
        attribute::AbstractString = QSCORE_DEFAULT_ATTRIBUTE)
    text = endswith(path, ".gz") ? String(transcode(GzipDecompressor, read(path))) :
           read(path, String)
    entries = NamedTuple{(:chain, :number, :value), Tuple{String, String, Float64}}[]
    seen = Set{Tuple{String, String}}()
    used = nothing
    first_model = nothing
    for matched in eachmatch(_SUBGROUP_REGEX, text)
        attributes = Dict{String, String}(String(a[1]) => String(a[2])
        for a in eachmatch(_ATTRIBUTE_REGEX, matched.captures[1]))
        model = strip(get(attributes, "model", "1"))
        first_model === nothing && (first_model = model)
        model == first_model || continue
        name = _qscore_key(attributes, attribute)
        name === nothing && continue
        used === nothing && (used = name)
        value = tryparse(Float64, strip(attributes[name]))
        value === nothing && continue
        chain = String(strip(get(attributes, "chain", "")))
        number = String(strip(get(attributes, "resnum", "")) *
                        strip(get(attributes, "icode", "")))
        (chain, number) in seen && continue
        push!(seen, (chain, number))
        push!(entries, (chain = chain, number = number, value = value))
    end
    (entries = entries, attribute = used)
end

# ---------------------------------------------------------------------------
# Reference of the validated structures and verdict of a reviewed structure
# ---------------------------------------------------------------------------

"""
    structure_quality_reference(structures;
        low = STRUCTURE_QUALITY_CENTRAL_LOW, high = STRUCTURE_QUALITY_CENTRAL_HIGH)

Central 90 % of `z_order` over the validated structures (`decision`
`validated_resolution`, `status` `read`) of each measure: one row per metric
of `STRUCTURE_QUALITY_METRICS` with `n_reference`, `median`, `low` (p5) and
`high` (p95). The reference of a metric is built on the structures whose
method would be reviewed with that metric (X-ray for `bfactor`, cryo-EM for
`qscore`), so each measure is compared to its own kind of structure.
"""
function structure_quality_reference(structures::AbstractDataFrame;
        low::Real = STRUCTURE_QUALITY_CENTRAL_LOW,
        high::Real = STRUCTURE_QUALITY_CENTRAL_HIGH)::DataFrame
    _require_columns(structures, [:decision, :status, :metric, :z_order], "structures")
    rows = NamedTuple[]
    for metric in STRUCTURE_QUALITY_METRICS
        reference = structures[(structures.decision .== "validated_resolution") .&
                               (structures.status .== "read") .&
                               (structures.metric .== metric), :]
        measured = Float64.(collect(skipmissing(reference.z_order)))
        push!(rows,
            (metric = metric, n_reference = length(measured),
                median = isempty(measured) ? missing : median(measured),
                low = isempty(measured) ? missing : quantile(measured, low),
                high = isempty(measured) ? missing : quantile(measured, high)))
    end
    DataFrame(rows)
end

"""
    structure_quality_verdict(row, reference)

`(verdict, reason)` of one structure. A validated structure is `accepted`
(`validated_resolution` / `validated_no_resolution`). A reviewed structure is
compared to the central 90 % of its measure on one side only: `discarded` when
its median normalized B-factor of the ordered residues is above p95
(`bfactor_above_p95`: ordered residues more mobile than in the validated X-ray
structures) or when its median normalized Q-score is below p5
(`qscore_below_p5`: ordered residues less well resolved than in the validated
cryo-EM structures), `accepted` (`<metric>_inside_central_90`) otherwise. It is `not_evaluable` when its measure could not be read (`status`), when the
reference is empty (`no_reference_structures`), or when the review had nothing
to judge: no ordered residue at all (`no_order_residues`) or fewer than
`STRUCTURE_QUALITY_MIN_ORDER_RESIDUES` of them (`too_few_order_residues`).
Those last two reasons are the ones 21_aggregated_labels.jl keeps anyway
(`QUALITY_NO_ORDER_REASONS`), since that is what a construct covering only a
disordered region looks like.
"""
function structure_quality_verdict(row, reference::AbstractDataFrame)
    startswith(row.decision, "validated") && return ("accepted", row.decision)
    # Nothing to judge: the structure resolves no ordered residue, or too few
    # of them. The verdict stays `not_evaluable` -- the review did not judge
    # this structure -- and the reason says why, so that
    # 21_aggregated_labels.jl can keep it as an exception
    # (`QUALITY_NO_ORDER_REASONS`).
    if ismissing(row.z_order)
        row.status == "read" && return ("not_evaluable", "too_few_order_residues")
        return ("not_evaluable", row.status)
    end
    bounds = reference[reference.metric .== row.metric, :]
    (nrow(bounds) == 1 && !ismissing(bounds.low[1])) ||
        return ("not_evaluable", "no_reference_structures")
    if row.metric == "bfactor"
        row.z_order > bounds.high[1] && return ("discarded", "bfactor_above_p95")
    else
        row.z_order < bounds.low[1] && return ("discarded", "qscore_below_p5")
    end
    ("accepted", "$(row.metric)_inside_central_90")
end

"""
    structure_quality_lookup(table)

`(protein_id, PDB) => (verdict, reason)` of a structure quality table, the PDB
identifiers in lowercase, for `build_aggregated_labels_table`.
"""
function structure_quality_lookup(table::AbstractDataFrame)
    _require_columns(table, [:protein_id, :PDB, :verdict, :reason], "structure_quality")
    Dict{Tuple{String, String}, Tuple{String, String}}((String(row.protein_id),
        lowercase(String(row.PDB))) => (String(row.verdict), String(row.reason))
    for row in eachrow(table))
end

"""
    _pdb_quality_reason(row, quality; max_resolution, keep_no_resolution, keep_no_info)

Reason to drop one PDB entry of the contacts table, `nothing` when it is kept.
With a `quality` lookup (`structure_quality_lookup`) covering the entry, the
verdict of 20_structure_quality.jl decides: `low_quality_bfactor` /
`low_quality_qscore` for a `discarded` structure (its reason is the measure
that failed) and `quality_not_evaluable` when its measure could not be read.
A `not_evaluable` structure is kept when its reason is in `accept_reasons`
(by default `QUALITY_NO_ORDER_REASONS`: the review had no ordered residue to
judge) or when `accept_not_evaluable`; `drop_reasons` drops the entries of a
reason whatever their verdict.
Without it, the resolution filter of `_passes_pdb_quality` decides, as before.
"""
function _pdb_quality_reason(row, quality::Union{Nothing, AbstractDict};
        max_resolution::Real = PDB_LABEL_MAX_RESOLUTION,
        keep_no_resolution::Bool = true,
        keep_no_info::Bool = true,
        accept_reasons = QUALITY_NO_ORDER_REASONS,
        accept_not_evaluable::Bool = false,
        drop_reasons = ())::Union{Nothing, String}
    if quality !== nothing
        found = get(quality, (String(row.protein_id), lowercase(String(row.PDB))), nothing)
        if found !== nothing
            verdict, reason = found
            reason in drop_reasons && return "quality_$(reason)"
            verdict == "accepted" && return nothing
            verdict == "discarded" &&
                return reason == "qscore_below_p5" ? "low_quality_qscore" :
                       "low_quality_bfactor"
            # `not_evaluable`: the review did not judge this structure. It is
            # kept when its reason is one of the exceptions (by default, the
            # review had no ordered residue to judge).
            (accept_not_evaluable || reason in accept_reasons) && return nothing
            return "quality_not_evaluable"
        end
    end
    _passes_pdb_quality(row.quality_category, row.resolution;
        max_resolution = max_resolution, keep_no_resolution = keep_no_resolution,
        keep_no_info = keep_no_info) ? nothing : "low_quality"
end

"""
Reasons of a `not_evaluable` structure that 21_aggregated_labels.jl keeps
anyway: the review had nothing to judge, because the structure resolves no
ordered residue or fewer than `STRUCTURE_QUALITY_MIN_ORDER_RESIDUES` of them.
They are the default `accept_reasons` of `_pdb_quality_reason`; pass them as
`drop_reasons` instead (`--drop_without_order_residues` of
21_aggregated_labels.jl) to require a measure.
"""
const QUALITY_NO_ORDER_REASONS = ("no_order_residues", "too_few_order_residues")

"Definitions of the columns of `structure_quality.csv.gz` (README of script 21)."
const _STRUCTURE_QUALITY_COLUMN_DEFINITIONS = [
    "structure_quality.csv.gz" => "one row per PDB entry of the contacts table (status `ok`): its quality decision, the measure reviewed, the median normalized value of its ordered residues and the verdict used by 21_aggregated_labels.jl",
    "decision" => "`validated_resolution` (resolution < threshold), `validated_no_resolution` (no resolution, e.g. NMR), `bfactor_review` (X-ray or another method at or above the threshold), `qscore_review` (cryo-EM at or above it)",
    "metric" => "measure reviewed: `bfactor` (Cα B-factors of the coordinates), `qscore` (per-residue Q-scores of the wwPDB validation report) or empty for a validated structure",
    "status" => "`read` (measured; `z_order` is empty when the ordered residues are too few), `not_read` (validated structure outside `--scope all`), `no_structure_file`, `no_validation_report`, `no_qscore` (report without Q-scores), `no_reference` (fewer than 3 measured residues in the complex, or no spread), `no_order_residues`, `no_sifts`, `no_protein`, `read_error`",
    "n_order / z_order" => "ordered residues (DisProt label 0) of the target chains with a measured value, and the median of their normalized value (z-score over the complex after the median/MAD outlier removal of Smith et al. 2003); `z_order` is empty with fewer than `--min_order_residues` of them (`too_few_order_residues`, kept by 21_aggregated_labels.jl)",
    "n_complex_residues / mean_reference / sd_reference / outlier_fraction" => "residues of the complex (target + partner chains) used as normalization reference, its mean and standard deviation after the outlier removal, and the fraction removed",
    "verdict / reason" => "`accepted`, `discarded` or `not_evaluable`, and why: `bfactor_above_p95` (ordered residues more mobile than the validated X-ray structures), `qscore_below_p5` (less well resolved than the validated cryo-EM structures), `<metric>_inside_central_90`, `no_order_residues` / `too_few_order_residues` (not judged for want of ordered residues, as for a construct covering only a disordered region: 21_aggregated_labels.jl keeps those), the `status` of a structure whose measure could not be read, or its `decision` when it is validated",
    "reference_intervals.csv.gz" => "per measure: validated structures with a median (`n_reference`), their median and the central 90 % `[low, high]` = `[p5, p95]` compared to the reviewed structures (B-factors: `high` only; Q-scores: `low` only)"
]
