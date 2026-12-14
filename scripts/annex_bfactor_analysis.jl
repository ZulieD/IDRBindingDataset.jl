#!/home/julie.daniel/.julia/juliaup/julia-1.12.7+0.x64.linux.gnu/bin/julia

#SBATCH --job-name=annex_variant_analysis
#SBATCH --nodelist=node48
#SBATCH --time=48:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=16
#SBATCH --output=annex.o%j.out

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
                         _find_pdb_entry_file,
                         _is_hydrogen,
                         _is_polymer_residue,
                         _load_first_model_heavy_atoms,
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
                         MIToS,
                         MMCIF_EXTENSIONS,
                         RCSB_MMCIF_DOWNLOAD_URL,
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
const DEFAULT_OUTPUT_DIR = joinpath(DEFAULT_SCRATCH_DIR, "bfactor_analysis")

# ===========================================================================
# Parameters
# ===========================================================================

"Outlier rule of Smith et al. (2003): modified Z `0.6745 |B - median| / MAD > 3.5`."
const OUTLIER_MODIFIED_Z = 3.5

"""
Quality decisions (one per `pdb_contacts` row), with `T` = `--resolution_threshold`:

- `validated_resolution`: resolution < T (any method);
- `validated_no_resolution`: no resolution (NMR, ...);
- `discarded_em`: resolution >= T and cryo-EM;
- `bfactor_review`: resolution >= T and X-ray (or another diffraction method):
  kept or discarded by the B-factor rule chosen with this analysis.
"""
const QUALITY_DECISIONS = ("validated_resolution", "validated_no_resolution",
    "discarded_em", "bfactor_review")

"DisProt residue labels of the target chain."
const LABEL_NAMES = ("order", "disorder", "disorder_binding")
const LABEL_COLORS = Dict("order" => :grey40, "disorder" => :goldenrod,
    "disorder_binding" => :red)

"Resolution bins (Å, lower bound included) of the summaries."
const RESOLUTION_BINS = [(0.0, 1.5), (1.5, 2.0), (2.0, 2.5), (2.5, 3.0), (3.0, 3.5),
    (3.5, 4.0), (4.0, Inf)]
_bin_label(bin) = isfinite(bin[2]) ? "$(bin[1])-$(bin[2])" : ">=$(bin[1])"
function resolution_bin(resolution)
    ismissing(resolution) && return "none"
    for bin in RESOLUTION_BINS
        bin[1] <= resolution < bin[2] && return _bin_label(bin)
    end
    "none"
end

# ===========================================================================
# References
# ===========================================================================

const REFERENCES = """
- Karplus PA, Schulz GE (1985). Prediction of chain flexibility in proteins.
  Naturwissenschaften 72:212-213. (normalized B-factors, Cα)
- Parthasarathy S, Murthy MRN (1997). Analysis of temperature factor
  distribution in high-resolution protein structures. Protein Sci 6:2561-2567.
  (B' = (B - mean) / sd on Cα, per structure)
- Smith DK, Radivojac P, Obradovic Z, Dunker AK, Zhu G (2003). Improved amino
  acid flexibility parameters. Protein Sci 12:1060-1072. (Cα B-factors,
  per-chain normalization after median/MAD outlier removal, modified Z > 3.5)
- Radivojac P et al. (2004). Protein flexibility and intrinsic disorder.
  Protein Sci 13:71-80. (high-B ordered residues: normalized Cα B >= 2;
  structures <= 2 Å, R <= 20 %)
- Linding R et al. (2003). Protein disorder prediction: implications for
  structural proteomics. Structure 11:1453-1459. ("hot loops": coils with
  high B-factors as a disorder definition)
- Piovesan D, Tosatto SCE (2018). Mobi 2.0: an improved method to define
  intrinsic disorder, mobility and linear binding regions in protein
  structures. Bioinformatics 34:122-123. (missing residues, high temperature
  factors, NMR mobility)
- Carugo O (2018). How large B-factors can be in protein crystal structures.
  BMC Bioinformatics 19:61. (B-factors depend on resolution and solvent
  content; atoms above ~100 Å² are not supported by the density)
- Carugo O (2022). B-factor accuracy in protein crystal structures. Acta Cryst
  D78:69-74. (error ~6 Å² at low temperature, ~9 Å² at room temperature:
  normalize before comparing structures)
- Sun Z, Liu Q, Qu G, Feng Y, Reetz MT (2019). Utility of B-factors in protein
  science. Chem Rev 119:1626-1665. (review, normalization, pitfalls)
- Wlodawer A, Li M, Dauter Z (2017). High-resolution cryo-EM maps and models -
  a crystallographer's perspective. Structure 25:1589-1597. (atomic B-factors
  of cryo-EM models are often meaningless)
- Seoane B, Carbone A (2021). The complexity of protein interactions
  unravelled from structural disorder. PLoS Comput Biol 17:e1008546. ("soft
  disorder": per-chain z-score of Cα B >= 1, also 0.5, 2, 3 tested)
- Mlynek G, Djinović-Carugo K, Carugo O (2024). B-factor rescaling for protein
  crystal structure analyses. Crystals 14:443. (Z-score, Z-score without
  outliers, MAD, Karplus-Schulz and ratio rescaling; alternate conformations
  and atom selection have little effect; TLS B-factors not comparable)
"""

# ===========================================================================
# Structures (same search order as annex_variant_analysis.jl)
# ===========================================================================

const PDB_FORMAT_EXTENSIONS = (".pdb", ".pdb.gz", ".ent", ".ent.gz")
const RCSB_PDB_DOWNLOAD_URL = "https://files.rcsb.org/download/%s.pdb"

"""
    _find_pdb_format_file(dirs, pdb)::Union{Nothing,String}

First local PDB-format file of `pdb` in `dirs`: `1abc.pdb(.gz)` or the wwPDB
mirror name `pdb1abc.ent(.gz)`, in each directory or its middle-letters
subdirectory (`ab/`), lowercase or uppercase.
"""
function _find_pdb_format_file(dirs, pdb::AbstractString)::Union{Nothing, String}
    entry = _pdb_entry_id(pdb)
    names = unique([entry, uppercase(entry), "pdb" * entry, "PDB" * uppercase(entry)])
    middles = unique([lowercase(entry[2:min(3, end)]), uppercase(entry[2:min(3, end)])])
    for dir in dirs, extension in PDB_FORMAT_EXTENSIONS, name in names
        path = joinpath(dir, name * extension)
        isfile(path) && return path
        for middle in middles
            path = joinpath(dir, middle, name * extension)
            isfile(path) && return path
        end
    end
    nothing
end

"""
    _structure_file(pdb; mmcif_dirs, pdb_dirs, download_dir, logger)

Coordinates of `pdb`: local mmCIF, else local PDB-format file, else RCSB
download (mmCIF, then .pdb) into `download_dir` (no download when `nothing`).
Returns `(path, format)` (`:cif` / `:pdb`) or `nothing`.
"""
function _structure_file(pdb::AbstractString; mmcif_dirs = String[], pdb_dirs = String[],
        download_dir = nothing, logger::Function = println)
    entry = _pdb_entry_id(pdb)
    local_dirs = download_dir === nothing ? String[] : [String(download_dir)]
    path = _find_pdb_entry_file(vcat(collect(mmcif_dirs), local_dirs), entry,
        MMCIF_EXTENSIONS)
    path === nothing || return (path, :cif)
    path = _find_pdb_format_file(vcat(collect(pdb_dirs), local_dirs), entry)
    path === nothing || return (path, :pdb)
    download_dir === nothing && return nothing
    for (url, extension, format) in ((RCSB_MMCIF_DOWNLOAD_URL, ".cif", :cif),
        (RCSB_PDB_DOWNLOAD_URL, ".pdb", :pdb))
        destination = joinpath(download_dir, entry * extension)
        try
            download_to_file_with_retries(replace(url, "%s" => uppercase(entry)),
                destination; logger = logger, log_success = false,
                delays = ExponentialBackOff(n = 2))
            isfile(destination) && filesize(destination) > 0 &&
                return (destination, format)
        catch err
            logger("$(uppercase(entry))$(extension) download failed: $(sprint(showerror, err))")
        end
    end
    nothing
end

"First model, hydrogens removed, author chains (mmCIF) or PDB-format file."
function _load_structure(path::AbstractString, format::Symbol)
    format === :cif && return _load_first_model_heavy_atoms(path)
    residues = MIToS.PDB.read_file(path, MIToS.PDB.PDBFile)
    isempty(residues) && return MIToS.PDB.PDBResidue[]
    model = first(residues).id.model
    output = MIToS.PDB.PDBResidue[]
    for residue in residues
        residue.id.model == model || continue
        atoms = filter(!_is_hydrogen, residue.atoms)
        isempty(atoms) || push!(output, MIToS.PDB.PDBResidue(residue.id, atoms))
    end
    output
end

# ===========================================================================
# B-factor normalization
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

_parse_b(value)::Union{Missing, Float64} = value isa Real ? Float64(value) :
                                           something(
    tryparse(Float64, strip(string(value))),
    missing)

"""
    residue_bfactor(residue)

`(b_ca, b_mean, occupancy_ca, n_atoms)`: Cα B-factor (the per-residue value
used by Karplus & Schulz 1985, Smith et al. 2003, Seoane & Carbone 2021), mean
B-factor of the heavy atoms, Cα occupancy. Missing values when absent.
"""
function residue_bfactor(residue)
    ca = findfirst(atom -> strip(atom.atom) == "CA", residue.atoms)
    values = collect(skipmissing(_parse_b(atom.B) for atom in residue.atoms))
    b_ca = ca === nothing ? missing : _parse_b(residue.atoms[ca].B)
    occupancy = ca === nothing ? missing : Float64(residue.atoms[ca].occupancy)
    (b_ca = b_ca, b_mean = isempty(values) ? missing : mean(values),
        occupancy_ca = occupancy, n_atoms = length(residue.atoms))
end

"""
    robust_reference(values; cutoff = OUTLIER_MODIFIED_Z)

Mean and standard deviation of `values` after removing the outliers of Smith
et al. (2003): modified Z `0.6745 |B - median| / MAD > cutoff` (Iglewicz &
Hoaglin). Returns `(mean, sd, n, n_outliers)`; `sd` is `NaN` when undefined
(fewer than 3 values or all B-factors equal).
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

"""
    bfactor_bounds(values; min_residues = 3, min_fraction = 0.01)

Detect B-factors bounded by the refinement: a maximum (cap, e.g. 50 or 100 Å²)
or a minimum (floor, e.g. 2 or 3 Å²) shared by at least `min_residues` and
`min_fraction` of the residues; also the most repeated value (`b_mode`), which
reveals plateaus that are not the minimum or maximum (Carugo 2018: atoms not supported by the
density can reach arbitrary or capped values). Returns `(b_max, n_at_max,
capped, b_min, n_at_min, floored, b_mode, n_at_mode)`.
"""
function bfactor_bounds(values::AbstractVector{<:Real}; min_residues::Integer = 3,
        min_fraction::Real = 0.01)
    isempty(values) && return (b_max = NaN, n_at_max = 0, capped = false, b_min = NaN,
        n_at_min = 0, floored = false, b_mode = NaN, n_at_mode = 0)
    high, low = maximum(values), minimum(values)
    n_high = count(v -> abs(v - high) < 0.005, values)
    n_low = count(v -> abs(v - low) < 0.005, values)
    bounded(n) = n >= min_residues && n / length(values) >= min_fraction
    counts = Dict{Float64, Int}()
    for v in values
        counts[round(v; digits = 2)] = get(counts, round(v; digits = 2), 0) + 1
    end
    mode, n_mode = reduce((a, b) -> a[2] >= b[2] ? a : b, collect(counts))
    (b_max = high, n_at_max = n_high,
        capped = high > low && bounded(n_high), b_min = low,
        n_at_min = n_low, floored = high > low && bounded(n_low), b_mode = mode,
        n_at_mode = n_mode)
end

function _bounds_label(bounds)
    bounds.capped && bounds.floored ? "capped_and_floored" :
    bounds.capped ? "capped" : bounds.floored ? "floored" : "none"
end

# ===========================================================================
# Quality decision
# ===========================================================================

"""
    quality_decision(method, resolution; threshold)

Rules: resolution < `threshold` validated; no resolution validated; resolution
>= `threshold` discarded for cryo-EM, B-factor review otherwise (X-ray, other
diffraction methods).
"""
function quality_decision(method, resolution; threshold::Real)::String
    ismissing(resolution) && return "validated_no_resolution"
    resolution < threshold && return "validated_resolution"
    method_group(method) == "em" ? "discarded_em" : "bfactor_review"
end

# ===========================================================================
# Per-structure B-factors
# ===========================================================================

function _split_chains(value)
    ismissing(value) || isempty(strip(string(value))) ? String[] :
    String.(split(string(value), ";"))
end

"""
    analyse_structure(row, labels; path, format, sifts)

Cα B-factors of every residue of the target chains mapped to UniProt (SIFTS):
raw B, z-score over the complex (all polymer residues with a Cα of the target
+ partner chains) and over the residue's own chain, both after Smith et al.
(2003) outlier removal, and DisProt label.
"""
function analyse_structure(row, labels::AbstractVector{<:Integer}; path::AbstractString,
        format::Symbol, sifts::AbstractString)
    residues = _load_structure(path, format)
    records = _read_sifts_residue_records(sifts)
    targets = _split_chains(row.chains)
    chains = Set(vcat(targets, _split_chains(row.partner_chains)))
    polymer = [r for r in residues if _is_polymer_residue(r)]
    b_of = Dict(r.id => residue_bfactor(r) for r in polymer)
    complex_values = Float64[b_of[r.id].b_ca
                             for r in polymer
                             if r.id.chain in chains && !ismissing(b_of[r.id].b_ca)]
    complex_ref = robust_reference(complex_values)
    bounds = bfactor_bounds(complex_values)
    at_bound(b) = !ismissing(b) && ((bounds.capped && abs(b - bounds.b_max) < 0.005) ||
                   (bounds.floored && abs(b - bounds.b_min) < 0.005))
    chain_refs = Dict(chain => robust_reference(Float64[b_of[r.id].b_ca
                                               for r in polymer
                                               if r.id.chain == chain &&
                          !ismissing(b_of[r.id].b_ca)])
    for chain in targets)
    out = NamedTuple[]
    for chain in targets
        mapping = _pdb_to_uniprot_positions(get(records, chain, SIFTSResidueRecord[]),
            String(row.protein_id))
        for residue in polymer
            residue.id.chain == chain || continue
            position = get(mapping, residue.id.number, 0)
            1 <= position <= length(labels) || continue
            b = b_of[residue.id]
            push!(out,
                (protein_disprot_id = String(row.protein_disprot_id),
                    protein_id = String(row.protein_id), PDB = lowercase(String(row.PDB)),
                    chain = chain, pdb_residue_number = residue.id.number,
                    pdb_residue = residue.id.name,
                    position = position, residue_label = Int(labels[position]),
                    label_name = LABEL_NAMES[labels[position] + 1], b_ca = b.b_ca,
                    b_mean = b.b_mean, occupancy_ca = b.occupancy_ca,
                    b_at_bound = at_bound(b.b_ca),
                    z_complex = _z(b.b_ca, complex_ref),
                    z_chain = _z(b.b_ca, chain_refs[chain])))
        end
    end
    (residues = out, reference = complex_ref, bounds = bounds,
        n_complex_residues = length(complex_values))
end

"""
    mark_best_copy!(residues)

Add `best_copy`: one residue per (structure, UniProt position), the copy
(target chain) with the lowest `z_complex` when the protein is present
several times. Statistics use the best copies.
"""
function mark_best_copy!(residues::DataFrame)
    residues.best_copy = falses(nrow(residues))
    nrow(residues) == 0 && return residues
    order_rows = sortperm(collect(zip(residues.protein_id, residues.PDB, residues.position,
        coalesce.(residues.z_complex, Inf))))
    seen = Set{Tuple{String, String, Int}}()
    for i in order_rows
        key = (residues.protein_id[i], residues.PDB[i], residues.position[i])
        key in seen && continue
        push!(seen, key)
        residues.best_copy[i] = true
    end
    residues
end

_median_or_missing(x) = isempty(x) ? missing : median(x)

"""
    structure_metrics(best, labels; min_residues)

Per-structure statistics of the best-copy residues, per DisProt label:
observed count, coverage (fraction of the label's residues inside the observed
UniProt span that have coordinates), median normalized Cα B (`z_<label>`),
median raw B; differences of the label medians (`dz_*`). A label median is
missing with fewer than `min_residues` observed residues of that label.
"""
function structure_metrics(best::AbstractDataFrame, labels; min_residues::Integer)
    observed = best.position
    span = isempty(observed) ? (1:0) : (minimum(observed):maximum(observed))
    metrics = Dict{Symbol, Any}()
    for (label, name) in enumerate(LABEL_NAMES)
        rows = best[best.residue_label .== label - 1, :]
        in_span = count(p -> labels[p] == label - 1, span)
        z = collect(skipmissing(rows.z_complex))
        b = collect(skipmissing(rows.b_ca))
        enough = length(z) >= min_residues
        metrics[Symbol("n_", name)] = nrow(rows)
        metrics[Symbol("coverage_", name)] = in_span == 0 ? missing : nrow(rows) / in_span
        metrics[Symbol("z_", name)] = enough ? median(z) : missing
        metrics[Symbol("b_", name)] = enough ? median(b) : missing
    end
    difference(a, b) = (ismissing(a) || ismissing(b)) ? missing : a - b
    metrics[:dz_binding_order] = difference(metrics[:z_disorder_binding], metrics[:z_order])
    metrics[:dz_disorder_order] = difference(metrics[:z_disorder], metrics[:z_order])
    metrics[:dz_binding_disorder] = difference(metrics[:z_disorder_binding],
        metrics[:z_disorder])
    binding = best[best.residue_label .== 2, :]
    metrics[:fraction_binding_at_bound] = nrow(binding) == 0 ? missing :
                                          count(binding.b_at_bound) / nrow(binding)
    metrics
end

const STRUCTURE_METRIC_COLUMNS = vcat(
    [Symbol(p, name)
     for name in LABEL_NAMES for p in ("n_", "coverage_", "z_", "b_")],
    [:dz_binding_order, :dz_disorder_order, :dz_binding_disorder,
        :fraction_binding_at_bound])

# ===========================================================================
# Reference intervals and B-factor rules
# ===========================================================================

"""
    bfactor_rules(margins)

Intervals compared, built for each label on the distribution of the
per-structure medians `z_<label>` of the validated X-ray structures:

- `quartiles`: [Q1, Q3] (50 % of the reference structures);
- `median_pm_<m>`: [median - m, median + m] for each margin `m` (z units);
- `central_90`: [p5, p95] (90 % of the reference structures).
"""
function bfactor_rules(margins)
    vcat(
        [(id = "quartiles", kind = :quantiles, low = 0.25, high = 0.75,
            description = "Q1-Q3 of the reference")],
        [(id = "median_pm_$(m)", kind = :margin, low = m, high = m,
             description = "reference median ± $(m)") for m in margins],
        [(id = "central_90", kind = :quantiles, low = 0.05, high = 0.95,
            description = "p5-p95 of the reference")])
end

"""
    reference_intervals(structures, rules)

For each rule and label: number of reference structures (validated X-ray,
B-factors read, label median available), their median, and the interval.
"""
function reference_intervals(structures::AbstractDataFrame, rules)
    reference = structures[(structures.decision .== "validated_resolution") .& (structures.bfactor_status .== "read"), :]
    rows = NamedTuple[]
    for rule in rules, name in LABEL_NAMES

        values = Float64.(collect(skipmissing(reference[!, Symbol("z_", name)])))
        if isempty(values)
            push!(rows,
                (rule = rule.id, label_name = name, n_reference = 0, median = missing,
                    low = missing, high = missing))
            continue
        end
        center = median(values)
        low, high = rule.kind == :quantiles ?
                    (quantile(values, rule.low), quantile(values, rule.high)) :
                    (center - rule.low, center + rule.high)
        push!(rows,
            (rule = rule.id, label_name = name, n_reference = length(values),
                median = center, low = low, high = high))
    end
    DataFrame(rows)
end

"""
    evaluate_structure(row, intervals, rule_id)

`(result, failures)`: each label with a median is compared to the reference
interval of the rule; `result` is `accepted` (all tested labels inside),
`discarded` (at least one outside) or `not_evaluable` (no label median, B-factors
not read); `failures` lists `label:low` / `label:high`.
"""
function evaluate_structure(row, intervals::AbstractDataFrame, rule_id::AbstractString)
    row.bfactor_status == "read" || return ("not_evaluable", "")
    failures = String[]
    tested = 0
    for name in LABEL_NAMES
        value = row[Symbol("z_", name)]
        ismissing(value) && continue
        interval = intervals[(intervals.rule .== rule_id) .& (intervals.label_name .== name), :]
        (nrow(interval) == 1 && !ismissing(interval.low[1])) || continue
        tested += 1
        value < interval.low[1] && push!(failures, "$(name):low")
        value > interval.high[1] && push!(failures, "$(name):high")
    end
    tested == 0 && return ("not_evaluable", "")
    (isempty(failures) ? "accepted" : "discarded", join(failures, ";"))
end

"""
    rule_effects(structures, contacts, labels_by_protein, rules)

Per rule, applied to the B-factor review structures (validated ones always
kept, `discarded_em` never, `not_evaluable` review structures discarded):
review structures accepted / discarded / not evaluable; review proteins
accepted (>= 1 review structure accepted) / filtered out (none), and among
the filtered-out ones those lost from the PDB labels entirely (no validated
structure); the same rule applied to the validated reference structures
(calibration: fraction that would pass); and the dataset totals (structures,
proteins, residues with coordinates per DisProt label). Baselines
`keep_all_review` / `drop_all_review`.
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
    review = structures[structures.decision .== "bfactor_review", :]
    review_proteins = unique(review.protein_id)
    reference = structures[(structures.decision .== "validated_resolution") .& (structures.bfactor_status .== "read"), :]
    function row_for(rule_id, description, accepted_mask, not_evaluable, reference_pass)
        kept = vcat(keys_of(validated), keys_of(review[accepted_mask, :]))
        sets = [reduce(union, (resolved[k][i] for k in kept); init = Set{Tuple{
                    String, Int}}())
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

Per rule, structure group (review / reference) and failure (`label:low` /
`label:high`): number of structures failing on it.
"""
function failure_table(structures::AbstractDataFrame, rules)
    rows = NamedTuple[]
    groups = (("review", structures.decision .== "bfactor_review"),
        ("reference",
            (structures.decision .== "validated_resolution") .&
            (structures.bfactor_status .== "read")))
    for rule in rules, (group, mask) in groups, name in LABEL_NAMES, side in ("low", "high")
        failures = structures[mask, Symbol("failures_", rule.id)]
        push!(rows,
            (rule = rule.id, group = group, label_name = name, side = side,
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
residues, structures, quartiles of z and of raw B.
"""
function resolution_bin_table(best::AbstractDataFrame, structures::AbstractDataFrame)
    resolution = Dict((r.protein_id, r.PDB) => r.resolution for r in eachrow(structures))
    rows = NamedTuple[]
    data = DataFrame(label_name = best.label_name, z = best.z_complex, b = best.b_ca,
        key = collect(zip(best.protein_id, best.PDB)))
    data.bin = [resolution_bin(get(resolution, k, missing)) for k in data.key]
    data = data[.!ismissing.(data.z), :]
    for bin in vcat(_bin_label.(RESOLUTION_BINS), ["none"]), name in LABEL_NAMES

        sub = data[(data.bin .== bin) .& (data.label_name .== name), :]
        nrow(sub) == 0 && continue
        z = Float64.(sub.z)
        b = Float64.(collect(skipmissing(sub.b)))
        push!(rows,
            (resolution_bin = bin, label_name = name, residues = nrow(sub),
                structures = length(unique(sub.key)), z_q25 = quantile(z, 0.25),
                z_median = median(z), z_q75 = quantile(z, 0.75),
                b_q25 = quantile(b, 0.25), b_median = median(b),
                b_q75 = quantile(b, 0.75)))
    end
    DataFrame(rows)
end

# ===========================================================================
# Plots
# ===========================================================================

const PLOT_DEFAULTS = (framestyle = :box, left_margin = 8Plots.mm,
    bottom_margin = 8Plots.mm, titlefontsize = 10)

const DECISION_COLORS = Dict("validated_resolution" => :steelblue,
    "validated_no_resolution" => :lightblue, "discarded_em" => :grey50,
    "bfactor_review" => :darkorange)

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
        (:z_median, :z_q25, :z_q75, "z (complex)", "Normalized Cα B-factor per label"),
        (:b_median, :b_q25, :b_q75, "B (Å²)", "Raw Cα B-factor per label"))
        panel = plot(;
            xticks = (1:length(present), present), xlabel = "resolution bin (Å)",
            ylabel = ylabel, title = title * " (median, IQR)", legend = :topleft)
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
    read = structures[(structures.bfactor_status .== "read") .& .!ismissing.(structures.resolution), :]
    nrow(read) == 0 && return nothing
    panels = []
    for (column, title) in ((:dz_binding_order, "z binding - z order"),
        (:dz_disorder_order, "z disorder - z order"),
        (:dz_binding_disorder, "z binding - z disorder"))
        rows = read[.!ismissing.(read[!, column]), :]
        panel = plot(; title = title * " (per structure)", xlabel = "resolution (Å)",
            ylabel = "difference of medians (z)", legend = false)
        nrow(rows) > 0 && scatter!(panel, rows.resolution, rows[!, column];
            markersize = 4, markerstrokewidth = 0, alpha = 0.7,
            color = [DECISION_COLORS[d] for d in rows.decision])
        hline!(panel, [0.0]; color = :grey50)
        vline!(panel, [threshold]; color = :black, linestyle = :dash)
        push!(panels, panel)
    end
    savefig(plot(panels...; layout = (1, 3), size = (1600, 480), PLOT_DEFAULTS...), path)
end

const MARGIN_COLORS = [:purple, :teal, :olive, :brown]

function plot_reference_intervals(structures, intervals, rules, path)
    read = structures[structures.bfactor_status .== "read", :]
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
        for (decision, label) in (("validated_resolution", "reference (< threshold)"),
            ("bfactor_review", "review (X-ray >= threshold)"))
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
    savefig(plot(panels...; layout = (1, 3), size = (1800, 520), PLOT_DEFAULTS...), path)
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
        title = "Same rule on the validated reference structures (n = $(rows.reference_structures[1]))")
    for (i, v) in enumerate(pass)
        annotate!(calibration, i - 0.5, 100v, text("$(round(Int, 100v)) %", 8, :center, :bottom))
    end
    savefig(
        plot(proteins, structures, calibration; layout = (1, 3), size = (2000, 600),
            bottom_margin = 14Plots.mm, top_margin = 8Plots.mm, PLOT_DEFAULTS...),
        path)
end

function plot_failures(failures, rules, path)
    panels = []
    categories = ["$(n) $(s)" for n in LABEL_NAMES for s in ("low", "high")]
    for rule in rules
        panel = plot(; title = "$(rule.id): structures failing per label and side",
            ylabel = "structures", legend = :outertop, legend_columns = -1, titlefontsize = 9)
        series = []
        for (group, color) in (("review", :darkorange), ("reference", :steelblue))
            rows = failures[(failures.rule .== rule.id) .& (failures.group .== group), :]
            values = [sum(rows.structures[(rows.label_name .== n) .& (rows.side .== s)])
                      for n in LABEL_NAMES for s in ("low", "high")]
            push!(series, (group, values, color))
        end
        grouped_bars!(panel, categories, series)
        push!(panels, panel)
    end
    savefig(
        plot(panels...; layout = (length(panels), 1), size = (1200, 380length(panels)),
            bottom_margin = 10Plots.mm, PLOT_DEFAULTS...),
        path)
end

const TRACK_COLORS = cgrad([:grey60, :gold, :red], 3; categorical = true)

"""
Profile of one structure: z along UniProt per label, with the reference
quartiles (band) and median (dashed) of each label; DisProt labels below.
"""
function plot_structure(summary, best::AbstractDataFrame, labels, intervals, rules, path)
    window = max(1, minimum(best.position) - 10):min(length(labels),
        maximum(best.position) + 10)
    fmt(x) = ismissing(x) ? "NA" : string(round(x; digits = 2))
    verdict(r) = "$(r.id): $(summary[Symbol("rule_", r.id)])" *
                 (isempty(summary[Symbol("failures_", r.id)]) ? "" :
                  " ($(replace(summary[Symbol("failures_", r.id)], ";" => ", ")))")
    verdicts = join(
        [join(verdict.(chunk), "  |  ")
         for chunk in Iterators.partition(rules, 2)], "\n")
    profile = plot(; ylabel = "z (complex)", legend = :outerbottom, legend_columns = -1,
        legendfontsize = 7, titlefontsize = 8,
        title = "$(summary.protein_disprot_id) / $(summary.protein_id) - $(summary.PDB) " *
                "($(summary.method_group), $(coalesce(summary.resolution, "NA")) Å, " *
                "$(summary.decision); B bounds $(coalesce(summary.bfactor_bounds, "NA")))\n" *
                "median z order $(fmt(summary.z_order)), disorder $(fmt(summary.z_disorder)), " *
                "binding $(fmt(summary.z_disorder_binding))\n" * verdicts,
        xlims = (first(window) - 0.5, last(window) + 0.5))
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
    bounded = best[best.b_at_bound .& .!ismissing.(best.z_complex), :]
    nrow(bounded) > 0 &&
        scatter!(profile, bounded.position, bounded.z_complex; markersize = 7,
            markershape = :xcross, color = :black, label = "B at cap/floor")
    hline!(profile, [0.0]; color = :grey50, label = "")
    track = heatmap(collect(window), 1:1, reshape(Float64.(labels[window]), 1, :);
        c = TRACK_COLORS, clims = (-0.5, 2.5), colorbar = false,
        yticks = (1:1, ["DisProt 0/1/2"]), xlabel = "UniProt position",
        xlims = (first(window) - 0.5, last(window) + 0.5))
    figure = plot(profile, track; layout = grid(2, 1; heights = [0.85, 0.15]),
        size = (clamp(5length(window), 1000, 2400), 640), left_margin = 10Plots.mm, top_margin = 4Plots.mm,
        bottom_margin = 6Plots.mm, framestyle = :box, link = :x)
    savefig(figure, path)
end

"""
Example profiles: review structures accepted by the quartiles, accepted only by
the central 90 %, discarded even by the central 90 %; and reference structures.
Most observed residues first.
"""
function example_plots(structures, best, labels_by_protein, intervals, rules, examples_dir,
        n_examples)
    nrow(best) == 0 && return 0
    grouped = Dict((first(g.protein_id), first(g.PDB)) => DataFrame(g)
    for g in groupby(best, [:protein_id, :PDB]))
    read = structures[structures.bfactor_status .== "read", :]
    read.n_observed = read.n_order .+ read.n_disorder .+ read.n_disorder_binding
    review = read[read.decision .== "bfactor_review", :]
    sets = (
        "review_accepted_quartiles" => review[review.rule_quartiles .== "accepted", :],
        "review_accepted_central_90_only" =>
            review[(review.rule_quartiles .!= "accepted") .& (review.rule_central_90 .== "accepted"), :],
        "review_discarded_central_90" => review[review.rule_central_90 .== "discarded", :],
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
    "structures.csv.gz" => "one row per `pdb_contacts` row (status `ok`) with its quality decision, B-factor statistics when read, and the result of each B-factor rule",
    "decision" => "`validated_resolution` (resolution < threshold), `validated_no_resolution` (no resolution, e.g. NMR), `discarded_em` (cryo-EM >= threshold), `bfactor_review` (X-ray or other diffraction >= threshold: decided by the B-factor rule)",
    "bfactor_status" => "`read`, `not_read` (EM, NMR, or --bfactor_scope review on a validated structure), `no_structure_file`, `no_sifts`, `no_protein`, `no_bfactor` (sd undefined, flat B-factors), `read_error`",
    "mean_b_complex / sd_b_complex / outlier_fraction" => "normalization reference: mean and sd of the Cα B of the complex (target + partner chains) after Smith et al. (2003) outlier removal, and fraction removed",
    "bfactor_bounds / b_max / n_at_b_max / b_min / n_at_b_min" => "`capped` / `floored` / `capped_and_floored` / `none`: maximum or minimum Cα B shared by >= 3 residues and >= 1 % of the complex (refinement limits): censored values",
    "b_mode / fraction_at_b_mode" => "most repeated Cα B value (0.01 Å²) and its fraction: a high fraction reveals B-factors fixed or restrained by the refinement",
    "n_<label> / coverage_<label>" => "best-copy residues observed per DisProt label (`order` 0, `disorder` 1, `disorder_binding` 2) and fraction of the label's residues inside the observed UniProt span that have coordinates",
    "z_<label> / b_<label>" => "median normalized Cα B (z over the complex) and median raw Cα B (Å²) of the label; missing with < --min_label_residues residues",
    "dz_binding_order / dz_disorder_order / dz_binding_disorder" => "differences of the label medians (z)",
    "rule_<rule>" => "`accepted` (every label with a median inside the reference interval of the rule), `discarded` (at least one outside) or `not_evaluable` (B-factors not read or no label median); computed for the reference structures too (calibration)",
    "failures_<rule>" => "labels outside the interval and side: `order:high`, `disorder_binding:low`, ...",
    "residues.csv.gz" => "one row per residue of the target chains mapped to UniProt (structures read); `best_copy` marks the copy used in the statistics (lowest z when several target chains)",
    "b_ca / b_mean / occupancy_ca / b_at_bound" => "Cα B (Å²), mean heavy-atom B, Cα occupancy, B at the cap/floor",
    "z_complex / z_chain" => "z-score of the Cα B over the complex and over the residue's chain",
    "resolution_bins.csv.gz" => "per resolution bin and label: residues, structures, quartiles of z and raw B",
    "reference_intervals.csv.gz" => "per rule and label: reference structures (validated X-ray read), median and interval [low, high] of their per-structure median z",
    "rule_effects.csv.gz" => "per rule: review structures accepted / discarded / not evaluable, review proteins accepted / filtered out / lost from the PDB labels, fraction of reference structures that would pass, dataset structures, proteins and residues with coordinates per label; baselines keep_all_review / drop_all_review",
    "rule_failures.csv.gz" => "per rule, group (review / reference), label and side: structures outside the interval",
    "classification_template.csv" => "B-factor review structures with label medians, rule results and empty `decision_bfactor` / `comment` columns"
]

# ===========================================================================
# Command line
# ===========================================================================

"""
Annex: structure quality rules of the PDB contacts and global analysis of the
B-factors, to choose a B-factor limit for the low-resolution X-ray structures.

Rules (T = --resolution_threshold, 3 Å):
1. resolution < T: validated;
2. no resolution (NMR, ...): validated;
3. resolution >= T and cryo-EM: discarded;
4. resolution >= T and X-ray: B-factor review.

B-factor review: for each DisProt label (order 0, disorder 1, disorder binding
2), the per-structure median of the normalized Cα B-factor (z-score over the
complex after median/MAD outlier removal, Smith et al. 2003) is compared to
the distribution of the same median in the validated X-ray structures
(reference, read with --bfactor_scope all). A structure is accepted when every
label with a median is inside the reference interval, discarded when one is
outside. Intervals compared: quartiles (Q1-Q3), median ± margin
(--median_margin), central 90 % (p5-p95). The same test on the reference
structures shows how strict each interval is.

Run from repository root:
  julia scripts/annex_bfactor_analysis.jl

Complete example:
  julia +1.12 --threads=8 scripts/annex_bfactor_analysis.jl --dataset_path data/dataset/cluster_dataset_labels.csv.gz --pdb_contacts_path data/derived/pdb_contacts/pdb_contacts.csv.gz --resolution_threshold 3.0 --mmcif_dir /alpha/database/pdb/mmcif_files --sifts_xml_dir /alpha/database/sift_new-2025-10-27/sift_files --n_examples 12 --output_dir data/scratch/bfactor_analysis
"""
function parse_command_line(args)
    settings = ArgParseSettings(description = "Annex: structure quality rules and B-factor analysis of the PDB contacts.")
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
        help = "Validated below this resolution (Å, strict); at or above: EM discarded, X-ray B-factor review."
        arg_type = Float64
        default = 3.0
        "--bfactor_scope"
        help = "`all`: read the B-factors of every X-ray structure (validated ones as reference); `review`: only the B-factor review structures."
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
        "--mmcif_dir"
        help = "Directory with mmCIF files (repeatable; searched first)."
        arg_type = String
        action = :append_arg
        "--pdb_dir"
        help = "Directory with PDB-format files (repeatable; when no mmCIF is found)."
        arg_type = String
        action = :append_arg
        "--sifts_xml_dir"
        help = "Directory with SIFTS XML files (repeatable)."
        arg_type = String
        action = :append_arg
        "--no_download"
        help = "Do not download missing structures / SIFTS: those structures are skipped."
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
    for key in ("mmcif_dir", "pdb_dir", "sifts_xml_dir")
        parsed[key] = something(parsed[key], String[])
    end
    margins = something(parsed["median_margin"], Float64[])
    parsed["median_margin"] = isempty(margins) ? [0.25, 0.5] : sort!(unique(margins))
    parsed["bfactor_scope"] in ("all", "review") ||
        error("--bfactor_scope must be `all` or `review`")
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

    # B-factors.
    download_dir = options["no_download"] ? nothing :
                   joinpath(DEFAULT_SCRATCH_DIR, "bfactor_analysis_structures")
    readable(i) = !(contacts.method_group[i] in ("em", "nmr")) &&
                  !ismissing(contacts.resolution[i]) &&
                  (options["bfactor_scope"] == "all" ||
                   contacts.decision[i] == "bfactor_review")
    selected = filter(readable, 1:nrow(contacts))
    println("\nReading the B-factors of $(length(selected)) structures ",
        "($(options["bfactor_scope"]); $(nthreads()) threads; ",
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
                found = _structure_file(row.PDB; mmcif_dirs = options["mmcif_dir"],
                    pdb_dirs = options["pdb_dir"],
                    download_dir = download_dir === nothing ? nothing :
                                   joinpath(download_dir, "structures"),
                    logger = logger)
                if found === nothing
                    (status = "no_structure_file",)
                else
                    sifts = _sifts_xml_path(
                        row.PDB; sifts_xml_dirs = options["sifts_xml_dir"],
                        download_dir = download_dir === nothing ? nothing :
                                       joinpath(download_dir, "sifts_xml"),
                        logger = logger)
                    if sifts === nothing
                        (status = "no_sifts",)
                    else
                        analysis = analyse_structure(row, labels; path = found[1],
                            format = found[2], sifts = sifts)
                        (status = isnan(analysis.reference.sd) ? "no_bfactor" : "read",
                            analysis...)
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
        residues = DataFrame(protein_id = String[], PDB = String[], position = Int[],
            z_complex = Union{Missing, Float64}[], residue_label = Int[],
            label_name = String[], aa = String[], b_ca = Union{Missing, Float64}[],
            b_at_bound = Bool[], protein_disprot_id = String[])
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
                structure_metrics(best_by_structure[key],
                    labels_by_protein[key[1]]; min_residues = min_residues))
        end
        reference = status == "read" ? result.reference : nothing
        bounds = status == "read" ? result.bounds : nothing
        push!(summary_rows,
            (protein_disprot_id = String(row.protein_disprot_id), protein_id = key[1],
                PDB = key[2], method = coalesce(row.method, "missing"),
                method_group = row.method_group, resolution = row.resolution,
                decision = row.decision, bfactor_status = status,
                n_complex_residues = status == "read" ? result.n_complex_residues : missing,
                mean_b_complex = reference === nothing ? missing : reference.mean,
                sd_b_complex = reference === nothing ? missing : reference.sd,
                outlier_fraction = reference === nothing || reference.n == 0 ? missing :
                                   reference.n_outliers / reference.n,
                bfactor_bounds = bounds === nothing ? missing : _bounds_label(bounds),
                b_max = bounds === nothing ? missing : bounds.b_max,
                n_at_b_max = bounds === nothing ? missing : bounds.n_at_max,
                b_min = bounds === nothing ? missing : bounds.b_min,
                n_at_b_min = bounds === nothing ? missing : bounds.n_at_min,
                b_mode = bounds === nothing ? missing : bounds.b_mode,
                fraction_at_b_mode = bounds === nothing || result.n_complex_residues == 0 ?
                                     missing :
                                     bounds.n_at_mode / result.n_complex_residues,
                (c => metrics[c] for c in STRUCTURE_METRIC_COLUMNS)...))
    end
    structures = DataFrame(summary_rows)
    bins_table = resolution_bin_table(best, structures)
    rules = bfactor_rules(options["median_margin"])
    intervals = reference_intervals(structures, rules)
    for rule in rules
        evaluations = [evaluate_structure(r, intervals, rule.id)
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
    template = structures[structures.decision .== "bfactor_review",
        vcat(
            [:protein_disprot_id, :protein_id, :PDB, :method, :resolution,
                :bfactor_status, :bfactor_bounds, :fraction_at_b_mode, :z_order,
                :z_disorder, :z_disorder_binding],
            [Symbol(p, r.id) for r in rules for p in ("rule_", "failures_")])]
    template.decision_bfactor = fill("", nrow(template))
    template.comment = fill("", nrow(template))
    CSV.write(joinpath(output_dir, "classification_template.csv"), template)
    plot_dir = joinpath(output_dir, "plots")
    mkpath(plot_dir)
    plot_decisions(structures, threshold, joinpath(plot_dir, "quality_decisions.png"))
    if nrow(best) > 0
        plot_label_vs_resolution(bins_table, threshold,
            joinpath(plot_dir, "bfactor_by_label_vs_resolution.png"))
        plot_contrasts(structures, threshold, joinpath(plot_dir, "label_contrasts_vs_resolution.png"))
        plot_reference_intervals(structures, intervals, rules,
            joinpath(plot_dir, "reference_intervals.png"))
        plot_rule_effects(effects, joinpath(plot_dir, "rule_effects.png"))
        plot_failures(failures, rules, joinpath(plot_dir, "rule_failures_by_label.png"))
    end
    n_examples = example_plots(structures, best, labels_by_protein, intervals, rules,
        joinpath(output_dir, "examples"), options["n_examples"])

    # Terminal summary.
    println("\nB-factor status:")
    show(stdout, MIME("text/plain"),
        sort!(combine(groupby(structures, [:decision, :bfactor_status]), nrow =>
            :structures)))
    println("\n\nReference intervals of the per-structure median z (validated X-ray):")
    show(stdout, MIME("text/plain"), intervals; allrows = true)
    println("\n\nEffect of each rule on the B-factor review structures:")
    show(stdout, MIME("text/plain"),
        effects[
            :, [:rule, :review_accepted, :review_discarded, :review_not_evaluable,
                :review_proteins_accepted, :review_proteins_filtered_out,
                :proteins_lost_from_pdb, :reference_pass_fraction, :resolved_disorder_binding]];
        allrows = true, allcols = true)
    println()

    _write_artifact_readme(joinpath(output_dir, "README.md");
        title = "Annex: structure quality rules and B-factor analysis of the PDB contacts",
        description = """
Quality rules (T = $(threshold) Å): resolution < T validated; no resolution
(NMR) validated; resolution >= T discarded for cryo-EM and sent to a B-factor
review for X-ray. B-factor review: for each DisProt label (order, disorder,
disorder binding), the median normalized Cα B-factor of the structure (z-score
over the complex after median/MAD outlier removal, Smith et al. 2003) is
compared to the distribution of the same median in the validated X-ray
structures ($(options["bfactor_scope"]) structures read). Accepted if every
label with a median is inside the reference interval, discarded otherwise.
Intervals compared: quartiles, median ± $(join(options["median_margin"], " / ")),
central 90 % (`reference_intervals`, `rule_effects`, `rule_failures`); the same
test on the reference structures gives the strictness of each interval.
Cryo-EM and NMR B-factors are not comparable to X-ray ones and are not read.
B-factors bounded by the refinement (cap / floor) are flagged.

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
            "B-factors read" => options["bfactor_scope"],
            "Minimum residues per label" => min_residues,
            "Median margins (z)" => join(options["median_margin"], ", "),
            "Outlier rule (modified Z)" => OUTLIER_MODIFIED_Z,
            "Only structures used by script 20" => options["only_used"],
            "Missing structures downloaded" => !options["no_download"]],
        columns = _COLUMN_DEFINITIONS)
    println("\nOutputs written to $(output_dir).")
    nothing
end

main()
