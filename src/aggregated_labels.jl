using DataFrames

# ---------------------------------------------------------------------------
# Residue-level binding labels aggregated per DisProt protein.
#
# Combines three sources for each dataset protein:
# - DisProt residue labels (`residue_labels` of the final dataset),
# - UniProt binding sites (`uniprot_binding_sites.csv.gz`, script 18),
# - heteromeric PDB contacts (`pdb_contacts.csv.gz`, script 19).
#
# PDB evidence: N = number of used PDB entries where a residue is observed
# (`pdb_N`), x = number of those where it contacts a partner chain, p_pdb = x / N.
# By default the PDB binding vote is only given on DisProt binding residues
# (label 2); with `pdb_binding_scope = :disorder` on all DisProt disordered
# residues (labels 1 or 2).
# Redundant entries are removed first: two used entries are duplicates when
# their partners in contact are the same (same partner chain sequences, k-mer
# test as for homo-chains) and their observed regions of the protein overlap
# (>= `duplicate_min_overlap` of the smaller one); only the entry with the most
# observed residues, then the best resolution, is kept.
# Per-source labels are written here; combined final labels are computed later.
#
# Thresholds are project choices (not taken from a reference), kept as named
# constants and exposed as keyword arguments.
# ---------------------------------------------------------------------------
const PDB_LABEL_MAX_RESOLUTION = 5.0      # PDB used if resolution < this (Å)
const PDB_DUPLICATE_MIN_OVERLAP = 0.5     # overlap of observed regions for duplicates

"""
    _same_partners(a, b; min_fraction = PDB_CONTACT_HOMO_KMER_MIN_FRACTION)::Bool

`true` when two partner sets (vectors of partner chain sequences) are the same:
every sequence of each set matches a sequence of the other set (k-mer fraction
of the shorter against the longer at least `min_fraction`, so that partially
observed copies of the same chain match). Two empty sets are the same.
"""
function _same_partners(a::AbstractVector{<:AbstractString},
        b::AbstractVector{<:AbstractString};
        min_fraction::Real = PDB_CONTACT_HOMO_KMER_MIN_FRACTION)::Bool
    matches(x, y) = length(x) <= length(y) ? _kmer_fraction(x, y) >= min_fraction :
                    _kmer_fraction(y, x) >= min_fraction
    all(x -> any(y -> matches(x, y), b), a) && all(y -> any(x -> matches(x, y), a), b)
end

"""
    _remove_duplicate_pdbs(rows, n_positions; min_overlap = PDB_DUPLICATE_MIN_OVERLAP)

Split used contacts `rows` of one protein into `(kept, duplicate_of)`: entries
are visited from the most observed residues (mismatches excluded) to the
fewest, then by resolution (missing last) and PDB code; an entry is a duplicate
of an already kept entry with the same partners (`_same_partners` on
`partner_sequences`) whose observed region overlaps at least `min_overlap` of
the smaller region. `duplicate_of` maps a dropped PDB code to the kept one.
"""
function _remove_duplicate_pdbs(rows, n_positions::Integer;
        min_overlap::Real = PDB_DUPLICATE_MIN_OVERLAP)
    entries = map(rows) do row
        mismatches = Set(_parse_residue_ranges(row.mismatch_positions))
        observed = Set(p
        for p in _parse_residue_ranges(row.resolved_positions)
        if 1 <= p <= n_positions && !(p in mismatches))
        partners = ismissing(row.partner_sequences) ? String[] :
                   String.(split(row.partner_sequences, ";"; keepempty = false))
        resolution = ismissing(row.resolution) || isnan(row.resolution) ? Inf :
                     Float64(row.resolution)
        (row = row, observed = observed, partners = partners, resolution = resolution)
    end
    sort!(entries; by = e -> (-length(e.observed), e.resolution, String(e.row.PDB)))
    kept = eltype(entries)[]
    duplicate_of = Dict{String, String}()
    for entry in entries
        index = findfirst(kept) do other
            smaller = min(length(entry.observed), length(other.observed))
            smaller > 0 &&
                length(intersect(entry.observed, other.observed)) >=
                min_overlap * smaller &&
                _same_partners(entry.partners, other.partners)
        end
        if index === nothing
            push!(kept, entry)
        else
            duplicate_of[String(entry.row.PDB)] = String(kept[index].row.PDB)
        end
    end
    ([entry.row for entry in kept], duplicate_of)
end

"""
    _passes_pdb_quality(category, resolution; max_resolution, keep_no_resolution, keep_no_info)

Return `true` when one PDB entry passes the quality filter. `category` is the
`quality_category` of the contacts table (`resolved`, `no_resolution`, `absent`).
"""
function _passes_pdb_quality(
        category::AbstractString,
        resolution;
        max_resolution::Real = PDB_LABEL_MAX_RESOLUTION,
        keep_no_resolution::Bool = true,
        keep_no_info::Bool = true
)::Bool
    category == "resolved" && return !ismissing(resolution) && resolution < max_resolution
    category == "no_resolution" ? keep_no_resolution : keep_no_info
end

"""
    _source_labels(disprot, in_idr, covered, score)

Per-source labels where disorder comes from DisProt (`in_idr`) restricted to
residues `covered` by the source and labelled in DisProt (`NaN` elsewhere).
`score[p]` in `[0, 1]` is the binding strength given by the source.

Returns `(label, disorder, binding)`:
- `label`: `0` ordered, `1 + score` disordered
- `disorder`: `0` / `1`
- `binding`: `score` on disordered residues, `NaN` otherwise
"""
function _source_labels(
        disprot::AbstractVector{Float64},
        in_idr::AbstractVector{Bool},
        covered::AbstractVector{Bool},
        score::AbstractVector{Float64}
)
    n_positions = length(disprot)
    label, disorder, binding = fill(NaN, n_positions), fill(NaN, n_positions),
    fill(NaN, n_positions)
    for position in 1:n_positions
        (covered[position] && !isnan(disprot[position])) || continue
        disorder[position] = Float64(in_idr[position])
        if in_idr[position]
            binding[position] = score[position]
            label[position] = 1.0 + score[position]
        else
            label[position] = 0.0
        end
    end
    (label = label, disorder = disorder, binding = binding)
end

"""
    _format_label_vector(values)::String

Encode a numeric vector as `"[0.0,1.5,NaN]"` (3 decimal digits).
"""
function _format_label_vector(values::AbstractVector{<:Real})::String
    "[" *
    join((isnan(v) ? "NaN" : string(round(Float64(v); digits = 3)) for v in values),
        ",") * "]"
end

"""
    _parse_label_vector(text)::Vector{Float64}

Parse a vector written by `_format_label_vector` (`"[0.0,1.5,NaN]"`).
"""
function _parse_label_vector(text::AbstractString)::Vector{Float64}
    inner = strip(strip(text), ['[', ']'])
    isempty(inner) && return Float64[]
    [parse(Float64, strip(token)) for token in split(inner, ",")]
end

"""
    _empty_aggregated_labels_table()

Return the empty output table (schema) of `build_aggregated_labels_table`.
"""
function _empty_aggregated_labels_table()::DataFrame
    DataFrame(protein_disprot_id = String[], protein_id = String[], n_pdb = Int[],
        pdb_ids = String[], has_uniprot = Bool[], disprot = String[], uniprot = String[],
        pdb_N = String[], Label_PDB = String[],
        Label_PDB_disorder = String[], Label_PDB_binding = String[],
        Label_Uniprot = String[], Label_Uniprot_disorder = String[],
        Label_Uniprot_binding = String[])
end

"""
    _protein_aggregated_labels_row(protein_disprot_id, protein_id, residue_labels,
        uniprot_positions, pdb_rows)

Aggregate one protein. `pdb_rows` are the contacts-table rows of the PDB
entries kept for this protein. The PDB binding vote is given on DisProt binding
residues (`pdb_binding_scope = :binding`, label `2`) or on all DisProt
disordered residues (`:disorder`, labels `1`/`2`); other disordered residues
get `Label_PDB = 1` and no `Label_PDB_binding`. Returns `nothing` when no PDB
entry has an observed residue.
"""
function _protein_aggregated_labels_row(
        protein_disprot_id::AbstractString,
        protein_id::AbstractString,
        residue_labels::AbstractVector{<:Integer},
        uniprot_positions::AbstractVector{<:Integer},
        pdb_rows;
        pdb_binding_scope::Symbol = :binding
)
    pdb_binding_scope in (:binding, :disorder) || throw(ArgumentError(
        "pdb_binding_scope must be :binding or :disorder, got $(pdb_binding_scope)."))
    n_positions = length(residue_labels)
    disprot = Float64.(residue_labels)
    in_idr = [label in (_RESIDUE_LABEL_DISORDERED, _RESIDUE_LABEL_BINDING)
              for label in residue_labels]
    in_scope = pdb_binding_scope == :binding ?
               [label == _RESIDUE_LABEL_BINDING for label in residue_labels] : in_idr

    pdb_n, pdb_x = zeros(Int, n_positions), zeros(Int, n_positions)
    used_pdbs = String[]
    for row in pdb_rows
        # Mismatched (mutated) residues are not counted.
        mismatches = Set(_parse_residue_ranges(row.mismatch_positions))
        resolved = filter(p -> 1 <= p <= n_positions && !(p in mismatches),
            _parse_residue_ranges(row.resolved_positions))
        isempty(resolved) && continue
        contacts = Set(p
        for p in _parse_residue_ranges(row.contact_positions)
        if 1 <= p <= n_positions && in_scope[p])
        for position in resolved
            pdb_n[position] += 1
            position in contacts && (pdb_x[position] += 1)
        end
        push!(used_pdbs, uppercase(row.PDB))
    end
    isempty(used_pdbs) && return nothing

    has_uniprot = !isempty(uniprot_positions)
    uniprot = has_uniprot ? zeros(n_positions) : fill(NaN, n_positions)
    for position in uniprot_positions
        1 <= position <= n_positions && (uniprot[position] = 2.0)
    end

    pdb_p = [n > 0 ? x / n : NaN for (n, x) in zip(pdb_n, pdb_x)]
    pdb_labels = _source_labels(disprot, in_idr, pdb_n .> 0,
        [isnan(p) ? 0.0 : p for p in pdb_p])
    # Disordered residues outside the scope: disordered (1), no PDB binding vote.
    for position in 1:n_positions
        (in_idr[position] && !in_scope[position] && pdb_n[position] > 0) || continue
        pdb_labels.label[position] = 1.0
        pdb_labels.binding[position] = NaN
    end
    uniprot_labels = _source_labels(disprot, in_idr, fill(has_uniprot, n_positions),
        [Float64(u == 2.0) for u in uniprot])

    (protein_disprot_id = String(protein_disprot_id), protein_id = String(protein_id),
        n_pdb = length(used_pdbs), pdb_ids = join(sort!(used_pdbs), ";"),
        has_uniprot = has_uniprot, disprot = _format_label_vector(disprot),
        uniprot = _format_label_vector(uniprot),
        pdb_N = _format_label_vector(Float64.(pdb_n)),
        Label_PDB = _format_label_vector(pdb_labels.label),
        Label_PDB_disorder = _format_label_vector(pdb_labels.disorder),
        Label_PDB_binding = _format_label_vector(pdb_labels.binding),
        Label_Uniprot = _format_label_vector(uniprot_labels.label),
        Label_Uniprot_disorder = _format_label_vector(uniprot_labels.disorder),
        Label_Uniprot_binding = _format_label_vector(uniprot_labels.binding))
end

"""
    build_aggregated_labels_table(dataset, uniprot_binding_sites, pdb_contacts;
        max_resolution = PDB_LABEL_MAX_RESOLUTION, keep_no_resolution = true,
        keep_no_info = true, keep_pdb_without_partner = false,
        min_identity = PDB_CONTACT_MIN_MAPPING_IDENTITY,
        binding_flank = BINDING_REGION_FLANK, remove_duplicates = true,
        duplicate_min_overlap = PDB_DUPLICATE_MIN_OVERLAP,
        pdb_binding_scope = :binding)

Aggregate DisProt labels, UniProt binding sites (`build_uniprot_binding_sites_table`)
and PDB contacts (`build_pdb_contacts_table`) into one row per DisProt protein.

PDB entries are used when their `status` is `ok` (or `no_heteromeric_partner`
with `keep_pdb_without_partner = true`, counting observed residues without
contact) and they pass the quality filter (`resolution < max_resolution`;
entries without resolution or absent from the quality table are kept unless
`keep_no_resolution` / `keep_no_info` are `false`). Entries whose PDB/UniProt
sequence `identity` is below `min_identity`, or with a mismatched residue on the
DisProt binding region extended by `binding_flank` residues on each side, are
not used; other mismatched residues are not counted. With `remove_duplicates`,
entries with the same partners in contact and overlapping observed regions are
counted once (`_remove_duplicate_pdbs`): the one with the most observed
residues, then the best resolution.
PDB contacts are only counted on DisProt binding residues (label `2`;
`pdb_binding_scope = :binding`, default) or on all DisProt disordered residues
(`:disorder`, labels `1`/`2`).

Only proteins with at least one used PDB entry are returned. Returns
`(table, pdb_log)` where `pdb_log` gives, for every contacts row, whether the
entry was used and why (`used`, `status:<status>`, `low_quality`,
`low_identity`, `mutation_in_binding_region`, `no_resolved_position`,
`duplicate`), with `duplicate_of` the kept entry for duplicates.
"""
function build_aggregated_labels_table(
        dataset::AbstractDataFrame,
        uniprot_binding_sites::AbstractDataFrame,
        pdb_contacts::AbstractDataFrame;
        max_resolution::Real = PDB_LABEL_MAX_RESOLUTION,
        keep_no_resolution::Bool = true,
        keep_no_info::Bool = true,
        keep_pdb_without_partner::Bool = false,
        min_identity::Real = PDB_CONTACT_MIN_MAPPING_IDENTITY,
        binding_flank::Integer = BINDING_REGION_FLANK,
        remove_duplicates::Bool = true,
        duplicate_min_overlap::Real = PDB_DUPLICATE_MIN_OVERLAP,
        pdb_binding_scope::Symbol = :binding
)
    _require_columns(dataset, [:protein_id, :protein_disprot_id, :residue_labels], "dataset")
    _require_columns(uniprot_binding_sites, [:protein_id, :residues_binding_in_uniprot],
        "uniprot_binding_sites")
    _require_columns(pdb_contacts,
        [:protein_disprot_id, :protein_id, :PDB, :status, :quality_category, :resolution,
            :identity, :mismatch_positions, :resolved_positions, :contact_positions,
            :partner_sequences],
        "pdb_contacts (rerun 19_pdb_contacts.jl if `mismatch_positions` or `partner_sequences` is missing)")

    labels_by_protein = _dataset_residue_labels_by_protein(dataset)
    uniprot_by_protein = Dict(String(row.protein_id) =>
                                  _parse_residue_ranges(row.residues_binding_in_uniprot)
    for row in eachrow(uniprot_binding_sites))
    usable_statuses = keep_pdb_without_partner ? ("ok", "no_heteromeric_partner") : ("ok",)

    pdb_log = DataFrame(protein_disprot_id = String[], protein_id = String[],
        PDB = String[], used = Bool[], reason = String[],
        duplicate_of = Union{Missing, String}[])
    table = _empty_aggregated_labels_table()

    for protein_rows in groupby(DataFrame(pdb_contacts), :protein_id; sort = true)
        protein_id = String(first(protein_rows.protein_id))
        protein_disprot_id = String(first(protein_rows.protein_disprot_id))
        labels = get(labels_by_protein, protein_id, nothing)
        labels === nothing && continue

        protected = _binding_region_mask(labels; flank = binding_flank)
        kept = DataFrameRow[]
        for row in eachrow(protein_rows)
            mismatches = filter(p -> 1 <= p <= length(labels),
                _parse_residue_ranges(row.mismatch_positions))
            reason = if !(row.status in usable_statuses)
                "status:$(row.status)"
            elseif !_passes_pdb_quality(row.quality_category, row.resolution;
                max_resolution = max_resolution, keep_no_resolution = keep_no_resolution,
                keep_no_info = keep_no_info)
                "low_quality"
            elseif ismissing(row.identity) || isnan(row.identity) ||
                   row.identity < min_identity
                "low_identity"
            elseif any(p -> protected[p], mismatches)
                "mutation_in_binding_region"
            elseif ismissing(row.resolved_positions)
                "no_resolved_position"
            else
                "used"
            end
            push!(pdb_log, (protein_disprot_id, protein_id, String(row.PDB),
                reason == "used", reason, missing))
            reason == "used" && push!(kept, row)
        end
        if remove_duplicates && length(kept) > 1
            kept, duplicate_of = _remove_duplicate_pdbs(kept, length(labels);
                min_overlap = duplicate_min_overlap)
            for log_index in (nrow(pdb_log) - nrow(protein_rows) + 1):nrow(pdb_log)
                kept_pdb = get(duplicate_of, pdb_log.PDB[log_index], nothing)
                kept_pdb === nothing && continue
                pdb_log.used[log_index] = false
                pdb_log.reason[log_index] = "duplicate"
                pdb_log.duplicate_of[log_index] = kept_pdb
            end
        end

        aggregated = _protein_aggregated_labels_row(protein_disprot_id, protein_id, labels,
            get(uniprot_by_protein, protein_id, Int[]), kept;
            pdb_binding_scope = pdb_binding_scope)
        aggregated === nothing || push!(table, aggregated)
    end

    sort!(table, [:protein_disprot_id, :protein_id])
    sort!(pdb_log, [:protein_disprot_id, :protein_id, :PDB])
    (table = table, pdb_log = pdb_log)
end

"""
    _AGGREGATED_LABELS_COLUMN_DEFINITIONS

Data dictionary of the table returned by `build_aggregated_labels_table`.
Vector columns are written as `[v1,v2,...]` with one value per residue of the
UniProt sequence (`NaN` = not covered).
"""
const _AGGREGATED_LABELS_COLUMN_DEFINITIONS = [
    "protein_disprot_id" => "DisProt identifier of the dataset protein (key shared with the other derived CSVs)",
    "protein_id" => "UniProt accession of the dataset protein",
    "n_pdb" => "number of PDB entries used (status and quality filters passed, at least one observed residue)",
    "pdb_ids" => "PDB entries used (`;`-separated)",
    "has_uniprot" => "`true` when the protein has UniProt binding sites on disordered residues",
    "disprot" => "DisProt residue labels (`0`/`1`/`2`)",
    "uniprot" => "UniProt track: `2` in a binding site, `0` elsewhere, `NaN` if no UniProt annotation",
    "pdb_N" => "number of used PDB entries where the residue is observed",
    "Label_PDB" => "`0` ordered, `1 + p_pdb` on DisProt binding residues (all disordered residues with `--pdb_binding_scope disorder`), `1` on the other disordered residues; residues observed in at least one used PDB",
    "Label_PDB_disorder" => "`0`/`1` DisProt disorder on residues observed in at least one used PDB",
    "Label_PDB_binding" => "`p_pdb` on DisProt binding residues (all disordered residues with `--pdb_binding_scope disorder`) observed in at least one used PDB: fraction of the `pdb_N` used PDB entries where the residue contacts a heteromeric partner chain; `NaN` elsewhere",
    "Label_Uniprot" => "`0` ordered, `1` disordered, `2` disordered in a UniProt binding site; `NaN` if no UniProt annotation",
    "Label_Uniprot_disorder" => "`0`/`1` DisProt disorder; `NaN` if no UniProt annotation",
    "Label_Uniprot_binding" => "`0`/`1` UniProt binding site on disordered residues; `NaN` if no UniProt annotation"
]
