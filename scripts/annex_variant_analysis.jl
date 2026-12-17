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
# Annex: everything specific to this analysis is defined in this file; only
# existing (internal) helpers of the package are reused.
using IDRBindingDataset:
                         _alignment_variants,
                         _bmrb_entities,
                         _bmrb_target_entity,
                         _cached_bmrb_json,
                         _dataset_residue_labels_by_protein,
                         _decode_residue_labels,
                         _entry_id,
                         _entry_state,
                         _find_pdb_entry_file,
                         _format_variant,
                         _is_hydrogen,
                         _is_polymer_residue,
                         _load_first_model_heavy_atoms,
                         _parse_residue_ranges,
                         _parse_variants,
                         _pdb_entry_id,
                         _pdb_to_uniprot_positions,
                         _read_sifts_residue_records,
                         _relpath_from_repo,
                         _require_columns,
                         _RESIDUE_LABEL_BINDING,
                         _RESIDUE_LABEL_DISORDERED,
                         _sifts_xml_path,
                         _write_artifact_readme,
                         _write_csv_gz,
                         BINDING_REGION_FLANK,
                         BMRB_API_URL,
                         download_to_file_with_retries,
                         ENTRY_STATE_CANONICAL,
                         MIToS,
                         MMCIF_EXTENSIONS,
                         parse_bmrb_entry,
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
const DEFAULT_BMRB_MAPPING_PATH = joinpath(DERIVED, "disprot_bmrb_mapping",
    "disprot_bmrb_mapping.csv.gz")
const DEFAULT_BMRB_CACHE_DIR = normpath(joinpath(REPO_ROOT, "data", "scratch", "bmrb_cache"))
const DEFAULT_SCRATCH_DIR = normpath(joinpath(REPO_ROOT, "data", "scratch"))
# Annex analysis: not versioned.
const DEFAULT_OUTPUT_DIR = normpath(joinpath(REPO_ROOT, "data", "scratch",
    "variant_analysis"))

# PDB pairs past the status and quality filters of script 20 (the identity rule
# is what the simulation varies).
const SIMULATED_PDB_REASONS = ("used", "duplicate", "low_identity", "ambiguous_mutation")

const CLASS_COLORS = Dict("modified_residue" => :purple, "cys_engineering" => :goldenrod,
    "phosphomimetic" => :darkorange, "to_alanine" => :steelblue,
    "conservative" => :seagreen, "non_conservative" => :firebrick,
    "deletion" => :gray40, "insertion" => :black)

# ===========================================================================
# Analysis functions
# ===========================================================================

# ---------------------------------------------------------------------------
# Analysis of the sequence differences between the structures / NMR constructs
# and UniProt (annex, not used by the labels).
#
# Scripts 20 and 22 turn the differences on the DisProt binding region ±
# flank into mutation entries and simply drop the other mismatched residues
# (a structure or construct below the identity threshold is not used at all).
# These functions describe every difference so that a rule can be chosen:
#   - what changed: modified residue (X), cysteine engineering (C -> S/A/V),
#     phosphomimetic (S/T/Y -> D/E), alanine, conservative / non-conservative
#     substitution, deletion, insertion;
#   - where: region (binding, flank, disordered, ordered), distance in
#     sequence to the nearest DisProt binding residue, distance to the end of
#     the observed segment (expression tags, cloning artefacts at the termini),
#     contact with a partner and, from the structure, 3D distances to the
#     DisProt binding residues and to the partner chains;
#   - how much data alternative rules (identity threshold, flank, artefacts
#     ignored) keep.
# ---------------------------------------------------------------------------

"Regions of a variant relative to the DisProt labels (see `_variant_region`)."
const VARIANT_REGIONS = ("binding", "flank", "disordered", "ordered")

"Classes of a variant (see `_variant_change_class`)."
const VARIANT_CHANGE_CLASSES = ("modified_residue", "cys_engineering", "phosphomimetic",
    "to_alanine", "conservative", "non_conservative", "deletion", "insertion")

"A variant this close (residues) to the end of an observed segment is terminal."
const VARIANT_TERMINUS_WINDOW = 3

# Physico-chemical groups: a substitution inside a group is conservative.
const _CONSERVATIVE_GROUPS = ("ILVM", "FWY", "KRH", "DE", "NQ", "AGST", "C", "P")

_residue_group(residue::Char) = findfirst(group -> residue in group, _CONSERVATIVE_GROUPS)

"""
    _variant_change_class(kind, reference, observed)::String

Class of a variant (`kind` from `_parse_variants`): `deletion`, `insertion`,
`modified_residue` (observed `X`: non-standard residue such as a
phosphorylated, sulfated or unknown residue), `cys_engineering` (C -> S/A/V),
`phosphomimetic` (S/T/Y -> D/E), `to_alanine`, `conservative` (same
physico-chemical group: ILVM, FWY, KRH, DE, NQ, AGST) or `non_conservative`.
"""
function _variant_change_class(kind::Symbol, reference::Char, observed::AbstractString)::String
    kind == :deletion && return "deletion"
    kind == :insertion && return "insertion"
    residue = only(observed)
    residue == 'X' && return "modified_residue"
    reference == 'C' && residue in ('S', 'A', 'V') && return "cys_engineering"
    reference in ('S', 'T', 'Y') && residue in ('D', 'E') && return "phosphomimetic"
    residue == 'A' && return "to_alanine"
    group = _residue_group(reference)
    group !== nothing && group == _residue_group(residue) ? "conservative" :
    "non_conservative"
end

"""
    _variant_region(position, residue_labels; flank = BINDING_REGION_FLANK)::String

`binding` on a DisProt binding residue (label `2`), `flank` within `flank`
residues of one, otherwise `disordered` (label `1`) or `ordered` (label `0`).
"""
function _variant_region(position::Integer, residue_labels::AbstractVector{<:Integer};
        flank::Integer = BINDING_REGION_FLANK)::String
    label = residue_labels[position]
    label == _RESIDUE_LABEL_BINDING && return "binding"
    window = max(1, position - flank):min(length(residue_labels), position + flank)
    any(==(_RESIDUE_LABEL_BINDING), view(residue_labels, window)) && return "flank"
    label == _RESIDUE_LABEL_DISORDERED ? "disordered" : "ordered"
end

"""
    _distance_to_binding(position, binding_positions)::Union{Missing, Int}

Distance in sequence (residues) to the nearest DisProt binding residue
(`0` on one); `missing` when the protein has none.
"""
_distance_to_binding(position::Integer, binding_positions)::Union{
    Missing, Int} = isempty(binding_positions) ?
                    missing :
                    minimum(abs(position - b)
for b in binding_positions)

"""
    _segment_terminus_distance(position, observed)::Union{Missing, Int}

Distance (residues) from `position` to the nearest end of the contiguous
observed segment containing it (`observed`: sorted UniProt positions); `0` on
the first or last observed residue, `missing` when `position` is not observed.
"""
function _segment_terminus_distance(position::Integer,
        observed::AbstractVector{<:Integer})::Union{Missing, Int}
    index = searchsortedfirst(observed, position)
    (index > length(observed) || observed[index] != position) && return missing
    first_index, last_index = index, index
    while first_index > 1 && observed[first_index - 1] == observed[first_index] - 1
        first_index -= 1
    end
    while last_index < length(observed) &&
          observed[last_index + 1] == observed[last_index] + 1
        last_index += 1
    end
    min(position - observed[first_index], observed[last_index] - position)
end

"""
    _variant_rows(ids, variants, residue_labels, observed; contacts, flank,
        terminus_window)

One named tuple per variant of one structure or construct (`ids`: identifier
columns), with its class and position descriptors.
"""
function _variant_rows(
        ids::NamedTuple, variants, residue_labels::AbstractVector{<:Integer},
        observed::AbstractVector{<:Integer}; contacts = nothing,
        flank::Integer = BINDING_REGION_FLANK,
        terminus_window::Integer = VARIANT_TERMINUS_WINDOW)
    binding = findall(==(_RESIDUE_LABEL_BINDING), residue_labels)
    n = length(residue_labels)
    rows = NamedTuple[]
    for v in variants
        1 <= v.position <= n || continue
        terminus = _segment_terminus_distance(v.position, observed)
        push!(rows,
            merge(ids,
                (variant = _format_variant(v), kind = String(v.kind),
                    position = v.position,
                    reference = v.kind == :insertion ? missing : string(v.reference),
                    observed = v.kind == :deletion ? missing : v.observed,
                    change_class = _variant_change_class(v.kind, v.reference, v.observed),
                    region = _variant_region(v.position, residue_labels; flank = flank),
                    residue_label = Int(residue_labels[v.position]),
                    distance_to_binding = _distance_to_binding(v.position, binding),
                    terminus_distance = terminus,
                    at_terminus = !ismissing(terminus) && terminus <= terminus_window,
                    in_contact = contacts === nothing ? missing : v.position in contacts,
                    n_variants_record = length(variants))))
    end
    rows
end

"""
    build_pdb_variant_table(dataset, pdb_contacts; pdb_log = nothing,
        flank = BINDING_REGION_FLANK, terminus_window = VARIANT_TERMINUS_WINDOW)

One row per difference between a PDB structure and UniProt (`mutations`
column of `build_pdb_contacts_table`, every region), with the structure
metadata (`status`, `identity`, `resolution`, script 20 `reason` and
`entry_id` from `pdb_log`) and the descriptors of `_variant_rows`.
"""
function build_pdb_variant_table(dataset::AbstractDataFrame,
        pdb_contacts::AbstractDataFrame; pdb_log = nothing,
        flank::Integer = BINDING_REGION_FLANK,
        terminus_window::Integer = VARIANT_TERMINUS_WINDOW)::DataFrame
    _require_columns(pdb_contacts,
        [:protein_disprot_id, :protein_id, :PDB, :status,
            :identity, :mutations, :resolved_positions, :contact_positions],
        "pdb_contacts (rerun 19_pdb_contacts.jl if `mutations` is missing)")
    labels_by_protein = _dataset_residue_labels_by_protein(dataset)
    log_by_pair = pdb_log === nothing ? Dict() :
                  Dict((String(r.protein_id), lowercase(String(r.PDB))) => r
    for r in eachrow(pdb_log))
    rows = NamedTuple[]
    for row in eachrow(pdb_contacts)
        ismissing(row.mutations) && continue
        labels = get(labels_by_protein, String(row.protein_id), nothing)
        labels === nothing && continue
        logged = get(log_by_pair, (String(row.protein_id), lowercase(String(row.PDB))),
            nothing)
        ids = (source = "pdb", protein_disprot_id = String(row.protein_disprot_id),
            protein_id = String(row.protein_id), record_id = String(row.PDB),
            status = String(row.status),
            reason = logged === nothing ? missing : String(logged.reason),
            entry_id = logged === nothing || ismissing(logged.entry_id) ? missing :
                       String(logged.entry_id),
            identity = Float64(row.identity),
            resolution = hasproperty(row, :resolution) && !ismissing(row.resolution) ?
                         Float64(row.resolution) : missing)
        observed = sort!(_parse_residue_ranges(row.resolved_positions))
        contacts = Set(_parse_residue_ranges(row.contact_positions))
        append!(rows,
            _variant_rows(ids, _parse_variants(row.mutations), labels, observed;
                contacts = contacts, flank = flank, terminus_window = terminus_window))
    end
    isempty(rows) ? DataFrame() : DataFrame(rows)
end

"""
    build_nmr_variant_table(dataset, bmrb_mapping, entry_json;
        flank = BINDING_REGION_FLANK, terminus_window = VARIANT_TERMINUS_WINDOW)

One row per difference between a BMRB protein entity and UniProt (every
region; BMRB entries mapped to canonical proteins with `status = ok`, one
alignment per protein and BMRB entry). `entry_json(bmrb_id)` returns the
parsed BMRB entry (cache of scripts 21-22). The aligned UniProt range plays the
role of the observed segment; expression tags outside the alignment are not
variants.
"""
function build_nmr_variant_table(dataset::AbstractDataFrame,
        bmrb_mapping::AbstractDataFrame, entry_json::Function;
        flank::Integer = BINDING_REGION_FLANK,
        terminus_window::Integer = VARIANT_TERMINUS_WINDOW,
        logger::Function = println)::DataFrame
    proteins = Dict(String(r.protein_id) => r
    for r in eachrow(dataset)
    if _entry_state(r) == ENTRY_STATE_CANONICAL && !ismissing(r.sequence))
    mapping = filter(r -> coalesce(r.status, "") == "ok", DataFrame(bmrb_mapping))
    "entry_id" in names(mapping) &&
        filter!(r -> _entry_id(r) == String(r.protein_id), mapping)
    rows = NamedTuple[]
    for group in groupby(mapping, [:protein_id, :bmrb_id]; sort = true)
        row = first(group)
        protein = get(proteins, String(row.protein_id), nothing)
        protein === nothing && continue
        sequence = uppercase(string(protein.sequence))
        labels = _decode_residue_labels(string(protein.residue_labels))
        try
            entities = _bmrb_entities(parse_bmrb_entry(entry_json(string(row.bmrb_id))))
            target = _bmrb_target_entity(entities, sequence)
            target === nothing && continue
            index, alignment = target
            variants = _alignment_variants(entities.sequence[index], sequence,
                alignment.mapping, trues(length(sequence)))
            isempty(variants) && continue
            ids = (source = "nmr", protein_disprot_id = String(row.protein_disprot_id),
                protein_id = String(row.protein_id), record_id = string(row.bmrb_id),
                status = String(row.status), reason = missing, entry_id = missing,
                identity = ismissing(row.entity_identity) ? NaN :
                           Float64(row.entity_identity),
                resolution = missing)
            first_u, last_u = extrema(values(alignment.mapping))
            append!(rows,
                _variant_rows(ids, variants, labels, collect(first_u:last_u);
                    flank = flank, terminus_window = terminus_window))
        catch err
            logger("BMRB $(row.bmrb_id) ($(row.protein_id)): $(sprint(showerror, err))")
        end
    end
    isempty(rows) ? DataFrame() : DataFrame(rows)
end

"""
    _is_artefact(row, mode)::Bool

Whether a variant row is ignored (treated as identical to UniProt) by an
artefact `mode`: `:none`; `:modified` (modified residues, `X`); `:terminal`
(`:modified` plus variants within `VARIANT_TERMINUS_WINDOW` residues of the
end of the observed segment); `:engineered` (`:terminal` plus cysteine
engineering).
"""
function _is_artefact(row, mode::Symbol)::Bool
    mode == :none && return false
    modified = row.change_class == "modified_residue"
    mode == :modified && return modified
    terminal = modified || coalesce(row.at_terminus, false)
    mode == :terminal && return terminal
    mode == :engineered && return terminal || row.change_class == "cys_engineering"
    throw(ArgumentError("Unknown artefact mode $(mode)."))
end

"""
    summarize_variant_records(variants)

One row per structure / construct with variants: counts per region and per
artefact type, identity, and `identity_without_artefacts`, the identity if
modified and terminal variants were counted as identical (approximation:
`1 - (1 - identity) * (1 - n_artefacts / n_variants)`).
"""
function summarize_variant_records(variants::AbstractDataFrame)::DataFrame
    nrow(variants) == 0 && return DataFrame()
    combine(groupby(variants, [:source, :protein_disprot_id, :protein_id, :record_id];
        sort = true)) do group
        n = nrow(group)
        artefacts = count(row -> _is_artefact(row, :terminal), eachrow(group))
        identity = first(group.identity)
        (status = first(group.status), reason = first(group.reason),
            entry_id = first(group.entry_id), identity = identity,
            n_variants = n,
            n_binding = count(==("binding"), group.region),
            n_flank = count(==("flank"), group.region),
            n_disordered = count(==("disordered"), group.region),
            n_ordered = count(==("ordered"), group.region),
            n_modified = count(==("modified_residue"), group.change_class),
            n_terminal = count(coalesce.(group.at_terminus, false)),
            n_engineered = count(==("cys_engineering"), group.change_class),
            n_in_contact = count(coalesce.(group.in_contact, false)),
            identity_without_artefacts = isnan(identity) ? NaN :
                                         1 - (1 - identity) * (1 - artefacts / n),
            main_class = _main_class(group))
    end
end

# Most frequent class among the variants outside the binding region (the
# binding ones when there are none), for the visual gallery.
function _main_class(group)::String
    outside = group[group.region .!= "binding", :]
    classes = nrow(outside) > 0 ? outside.change_class : group.change_class
    counts = Dict(c => count(==(c), classes) for c in unique(classes))
    first(sort!(collect(counts); by = p -> (-p[2], p[1])))[1]
end

"""
    simulate_variant_rules(variants, records; min_identities, flanks, artefact_modes)

What alternative rules keep, for the structures / constructs of `records`
(rows with `source`, `protein_id`, `record_id`, `identity`; e.g. the PDB pairs
past the status and quality filters). For each rule (overall identity
threshold, flank around DisProt binding residues, artefacts ignored, see
`_is_artefact`), counts the records kept, the canonical / mutation records,
the distinct mutation entries (protein + variant set) and the mismatched
residues dropped (variants outside binding ± flank that are not artefacts).
Identities are corrected as in `summarize_variant_records`.
"""
function simulate_variant_rules(variants::AbstractDataFrame, records::AbstractDataFrame;
        min_identities = (0.8, 0.85, 0.9, 0.95),
        flanks = (0, 1, 3, 5),
        artefact_modes = (:none, :modified, :terminal, :engineered))::DataFrame
    by_record = nrow(variants) == 0 ? Dict() :
                Dict((String(first(g.source)), String(first(g.protein_id)),
                         String(first(g.record_id))) => g
    for g in groupby(variants, [:source, :protein_id, :record_id]))
    results = NamedTuple[]
    for mode in artefact_modes, flank in flanks, min_identity in min_identities
        kept = canonical = mutation = dropped = recovered = 0
        entries = Set{Tuple{String, String}}()
        for record in eachrow(records)
            key = (String(record.source), String(record.protein_id),
                String(record.record_id))
            group = get(by_record, key, nothing)
            identity = Float64(record.identity)
            if group === nothing
                (isnan(identity) || identity >= min_identity) || continue
                kept += 1
                canonical += 1
                continue
            end
            artefact = [_is_artefact(row, mode) for row in eachrow(group)]
            fraction = count(artefact) / nrow(group)
            corrected = 1 - (1 - identity) * (1 - fraction)
            corrected >= min_identity || continue
            kept += 1
            recovered += count(artefact)
            protected = [!a && !ismissing(row.distance_to_binding) &&
                             row.distance_to_binding <= flank
                         for (a, row) in zip(artefact, eachrow(group))]
            dropped += count(.!artefact .& .!protected)
            if any(protected)
                mutation += 1
                push!(entries, (key[2], join(sort(group.variant[protected]), ";")))
            else
                canonical += 1
            end
        end
        push!(results,
            (artefacts = String(mode), flank = flank, min_identity = min_identity,
                records_kept = kept, canonical_records = canonical,
                mutation_records = mutation, mutation_entries = length(entries),
                residues_dropped = dropped, artefact_residues_kept = recovered))
    end
    DataFrame(results)
end

"""
    PDB_FORMAT_EXTENSIONS

Extensions of the legacy PDB-format files searched when no mmCIF is available
(`1abc.pdb`, `pdb1abc.ent.gz`, ...).
"""
const PDB_FORMAT_EXTENSIONS = (".pdb", ".pdb.gz", ".ent", ".ent.gz")

"""
    RCSB_PDB_DOWNLOAD_URL

RCSB URL of the legacy PDB-format file (absent for large entries).
"""
const RCSB_PDB_DOWNLOAD_URL = "https://files.rcsb.org/download/%s.pdb"

"""
    _find_pdb_format_file(dirs, pdb)::Union{Nothing,String}

Return the first local PDB-format file of `pdb` in `dirs`: `1abc.pdb(.gz)` or
the wwPDB mirror name `pdb1abc.ent(.gz)`, directly in each directory or in its
middle-letters subdirectory (`ab/`), in lowercase or uppercase.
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
    _variant_structure_file(pdb; mmcif_dirs, pdb_dirs, download_dir, logger,
        downloader)::Union{Nothing,Tuple{String,Symbol}}

Find the coordinates of `pdb` for the annex variant analysis, in this order:
local mmCIF (`mmcif_dirs`, then `download_dir`), local PDB-format file
(`pdb_dirs`, then `download_dir`), RCSB mmCIF download, RCSB PDB-format
download (downloads only when `download_dir` is given). Returns `(path, format)`
with `format` `:cif` or `:pdb`, or `nothing` when no file could be obtained
(the structure is then skipped).
"""
function _variant_structure_file(pdb::AbstractString; mmcif_dirs = String[],
        pdb_dirs = String[], download_dir = nothing, logger::Function = println,
        downloader::Function = download_to_file_with_retries)::Union{
        Nothing, Tuple{String, Symbol}}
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
            downloader(replace(url, "%s" => uppercase(entry)), destination;
                logger = logger, log_success = false,
                delays = ExponentialBackOff(n = 2))
            isfile(destination) && filesize(destination) > 0 &&
                return (destination, format)
        catch err
            logger("$(uppercase(entry))$(extension) download failed: $(sprint(showerror, err))")
        end
    end
    nothing
end

"""
    _load_structure_heavy_atoms(path, format)

First model of a mmCIF (`:cif`, author chains, see
`_load_first_model_heavy_atoms`) or PDB-format (`:pdb`) file, hydrogens removed.
"""
function _load_structure_heavy_atoms(path::AbstractString, format::Symbol)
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

"""
    VARIANT_STRUCTURE_STATUSES

Values of `structure_status` in the annex variant analysis (PDB rows only):

- `read`: the residue was found in the structure and the distances computed;
- `residue_not_observed`: structure read, but the residue has no coordinates
  (or no SIFTS mapping);
- `no_structure_file`: neither mmCIF nor PDB file found or downloadable;
- `no_sifts`: no SIFTS XML (PDB to UniProt numbering) found or downloadable;
- `no_contact_row`: no chains for this structure in pdb_contacts (or protein
  absent from the dataset);
- `read_error`: the files exist but could not be read (see the log).
"""
const VARIANT_STRUCTURE_STATUSES = ("read", "residue_not_observed", "no_structure_file",
    "no_sifts", "no_contact_row", "read_error")

"""
    pdb_variant_structure_distances(variants, pdb_contacts, dataset;
        mmcif_dirs, pdb_dirs = String[], sifts_xml_dirs, download_dir = nothing,
        logger = println, downloader = download_to_file_with_retries)

3D position of the PDB variants: for each variant row, the PDB residue name
(`pdb_residue`, e.g. `SEP` for a modified residue), the minimal heavy-atom
distance to a DisProt binding residue of the same chain
(`distance_3d_binding`, other positions only) and to a partner chain
(`distance_3d_partner`).

Coordinates come from a local mmCIF, else a local PDB-format file, else an RCSB
download (mmCIF, then .pdb) into `download_dir/structures`; SIFTS XML from
`sifts_xml_dirs` else a download into `download_dir/sifts_xml`. When a file
cannot be obtained, the structure is skipped: the distances stay `missing` and
`structure_status` / `structure_file` say why (see `VARIANT_STRUCTURE_STATUSES`).
NMR rows keep `missing` everywhere. One row per variant row (same order).
"""
function pdb_variant_structure_distances(variants::AbstractDataFrame,
        pdb_contacts::AbstractDataFrame, dataset::AbstractDataFrame;
        mmcif_dirs = String[], pdb_dirs = String[], sifts_xml_dirs = String[],
        download_dir = nothing, logger::Function = println,
        downloader::Function = download_to_file_with_retries)::DataFrame
    labels_by_protein = _dataset_residue_labels_by_protein(dataset)
    contacts_by_pair = Dict((String(r.protein_id), lowercase(String(r.PDB))) => r
    for r in eachrow(pdb_contacts))
    n = nrow(variants)
    result = DataFrame(
        pdb_residue = Vector{Union{Missing, String}}(missing, n),
        distance_3d_binding = Vector{Union{Missing, Float64}}(missing, n),
        distance_3d_partner = Vector{Union{Missing, Float64}}(missing, n),
        structure_status = Vector{Union{Missing, String}}(missing, n),
        structure_file = Vector{Union{Missing, String}}(missing, n))
    n == 0 && return result
    structure_dir = download_dir === nothing ? nothing :
                    joinpath(download_dir, "structures")
    sifts_dir = download_dir === nothing ? nothing : joinpath(download_dir, "sifts_xml")
    groups = Dict{Tuple{String, String}, Vector{Int}}()
    for i in findall(==("pdb"), variants.source)
        push!(get!(groups, (variants.protein_id[i], lowercase(variants.record_id[i])), Int[]), i)
    end
    for (index, ((protein_id, pdb), rows)) in enumerate(sort!(collect(groups)))
        index % 50 == 0 && logger("  $(index)/$(length(groups)) structures")
        contact_row = get(contacts_by_pair, (protein_id, pdb), nothing)
        labels = get(labels_by_protein, protein_id, nothing)
        if contact_row === nothing || labels === nothing || ismissing(contact_row.chains)
            result.structure_status[rows] .= "no_contact_row"
            continue
        end
        entry = _pdb_entry_id(pdb)
        found = _variant_structure_file(entry; mmcif_dirs = mmcif_dirs,
            pdb_dirs = pdb_dirs, download_dir = structure_dir, logger = logger,
            downloader = downloader)
        if found === nothing
            result.structure_status[rows] .= "no_structure_file"
            logger("$(protein_id)/$(pdb): no mmCIF/PDB file, structure skipped")
            continue
        end
        path, format = found
        result.structure_file[rows] .= String(format)
        sifts = _sifts_xml_path(entry; sifts_xml_dirs = sifts_xml_dirs,
            download_dir = sifts_dir, logger = logger)
        if sifts === nothing
            result.structure_status[rows] .= "no_sifts"
            logger("$(protein_id)/$(pdb): no SIFTS XML, structure skipped")
            continue
        end
        try
            residues = _load_structure_heavy_atoms(path, format)
            records = _read_sifts_residue_records(sifts)
            chains = split(String(contact_row.chains), ";")
            partners = ismissing(contact_row.partner_chains) ? String[] :
                       split(String(contact_row.partner_chains), ";")
            # UniProt position => residue (first target chain where observed).
            by_position = Dict{Int, Any}()
            for chain in chains
                mapping = _pdb_to_uniprot_positions(
                    get(records, chain, SIFTSResidueRecord[]), protein_id)
                for residue in residues
                    residue.id.chain == chain || continue
                    position = get(mapping, residue.id.number, 0)
                    position > 0 && !haskey(by_position, position) &&
                        (by_position[position] = residue)
                end
            end
            partner_residues = [r
                                for r in residues
                                if r.id.chain in partners && _is_polymer_residue(r)]
            binding = [p
                       for p in keys(by_position)
                       if 1 <= p <= length(labels) && labels[p] == _RESIDUE_LABEL_BINDING]
            for i in rows
                residue = get(by_position, variants.position[i], nothing)
                if residue === nothing
                    result.structure_status[i] = "residue_not_observed"
                    continue
                end
                result.structure_status[i] = "read"
                result.pdb_residue[i] = residue.id.name
                others = [by_position[p] for p in binding if p != variants.position[i]]
                isempty(others) ||
                    (result.distance_3d_binding[i] = minimum(MIToS.PDB.distance(residue, b)
                    for b in others))
                isempty(partner_residues) ||
                    (result.distance_3d_partner[i] = minimum(MIToS.PDB.distance(residue, p)
                    for p in partner_residues))
            end
        catch err
            result.structure_status[rows] .= "read_error"
            logger("$(protein_id)/$(pdb): $(sprint(showerror, err))")
        end
    end
    result
end

"""
    _VARIANT_COLUMN_DEFINITIONS

Data dictionary of the variant table of the annex variant analysis.
"""
const _VARIANT_COLUMN_DEFINITIONS = [
    "source" => "`pdb` (structure, script 19) or `nmr` (BMRB entity, scripts 21-22)",
    "protein_disprot_id" => "DisProt identifier of the protein",
    "protein_id" => "UniProt accession of the protein",
    "record_id" => "PDB entry or BMRB entry",
    "status" => "status of the record (script 19 for PDB, script 21 for BMRB)",
    "reason" => "PDB: what script 20 did with the structure (`used`, `duplicate`, `low_identity`, ...)",
    "entry_id" => "PDB: entry the structure went to in script 20 (canonical or mutation entry)",
    "identity" => "overall identity of the record with UniProt (PDB: observed residues; NMR: aligned entity)",
    "resolution" => "PDB resolution (Å)",
    "variant" => "difference with UniProt (`L37A`, `L40del`, `40_41insGG`)",
    "kind" => "`substitution`, `deletion` or `insertion`",
    "position" => "UniProt position (residue after which an insertion sits)",
    "reference" => "UniProt residue",
    "observed" => "residue(s) of the record (`X`: non-standard residue)",
    "change_class" => "`modified_residue` (X), `cys_engineering` (C -> S/A/V), `phosphomimetic` (S/T/Y -> D/E), `to_alanine`, `conservative` (same group ILVM, FWY, KRH, DE, NQ, AGST), `non_conservative`, `deletion`, `insertion`",
    "region" => "`binding` (DisProt label 2), `flank` (within the flank of a binding residue), `disordered` (label 1), `ordered` (label 0)",
    "residue_label" => "DisProt label of the position (0, 1, 2)",
    "distance_to_binding" => "distance in sequence (residues) to the nearest DisProt binding residue (0 on one)",
    "terminus_distance" => "distance (residues) to the nearest end of the observed segment (PDB: contiguous observed residues; NMR: aligned range)",
    "at_terminus" => "`terminus_distance` within the terminus window (expression tag / cloning artefact candidate)",
    "in_contact" => "PDB: the residue contacts a partner chain (script 19)",
    "n_variants_record" => "variants of the same record",
    "pdb_residue" => "PDB residue name at the position (structure analysis; e.g. `SEP`, `TPO`, `PTR` for modified residues)",
    "distance_3d_binding" => "minimal heavy-atom distance (Å) to another DisProt binding residue of the same chain (structure analysis)",
    "structure_status" => "PDB, with --structures: `read`, `residue_not_observed`, `no_structure_file` (no mmCIF/PDB obtained: 3D skipped), `no_sifts`, `no_contact_row` or `read_error`",
    "structure_file" => "PDB, with --structures: format of the coordinates read (`cif` or `pdb`)",
    "distance_3d_partner" => "minimal heavy-atom distance (Å) to a partner chain (structure analysis)",
    "filter_failures" => "rules of the candidate filter that the difference fails: `contact`, `binding_distance`, `disorder_class` (empty: acceptable)",
    "filter_pass" => "the difference passes every applicable rule of the candidate filter",
    "n_failing_variants / failed_rules" => "candidate filter, per record: differences that fail at least one rule and the rules failed",
    "filter_pass (records)" => "candidate filter: every difference of the record passes (a record without difference passes)"
]

# ---------------------------------------------------------------------------
# Candidate acceptance rules (annex): all-or-nothing filter per record
# ---------------------------------------------------------------------------
#
# Rules proposed to decide which structures / constructs may enter the next
# analysis. Every difference of a record is tested; a record is kept only when
# all of its differences pass every applicable rule (one failing residue
# discards the whole structure / construct). A record without any difference
# passes trivially.
#
#   1. contact           no difference on a disordered residue (DisProt label
#                        1 or 2) in contact with a partner chain (< 6 A
#                        between heavy atoms, the cutoff of the
#                        `contact_positions` of 19_pdb_contacts.jl; with
#                        --structures, `distance_3d_partner` is used as well).
#                        Only the contacts of the disordered region count: a
#                        difference on an ordered residue (label 0) never
#                        fails this rule, even in contact with a partner.
#                        PDB only: a BMRB construct has no partner
#                        coordinates, the rule is not applicable there.
#   2. binding_distance  within 30 residues (in sequence) of a DisProt binding
#                        residue (label 2), only a conservative substitution
#                        is allowed; a difference on a binding residue is at
#                        distance 0 and follows the same rule. Not applicable
#                        to a protein without binding residue.
#   3. disorder_class    on a disordered residue (DisProt label 1, and label 2
#                        which is disordered as well), only deletion,
#                        insertion, conservative and non-conservative
#                        substitutions are allowed (modified residues,
#                        cysteine engineering, phosphomimetics and
#                        substitutions to alanine are not).
#
# An ordered residue (label 0) is not restricted by class: only rules 1 and 2
# apply to it. The same class rule can be applied there as well by adding
# `order_class` to `rules` (`FILTER_ORDER_CLASSES`); the sweep gives what it
# would change (`with_order_class`).

"Identifiers of the candidate filter rules (see the section comment)."
const FILTER_RULES = ("contact", "binding_distance", "disorder_class")

"Heavy-atom distance (A) to a partner chain under which no difference is allowed."
const FILTER_CONTACT_DISTANCE = 6.0

"Distance in sequence (residues) to a DisProt binding residue under which only `FILTER_BINDING_CLASSES` are allowed."
const FILTER_BINDING_DISTANCE = 30

"Change classes allowed within `FILTER_BINDING_DISTANCE` residues of a DisProt binding residue."
const FILTER_BINDING_CLASSES = ("conservative",)

"Change classes allowed on a disordered residue (DisProt label 1 or 2)."
const FILTER_DISORDER_CLASSES = ("deletion", "insertion", "conservative",
    "non_conservative")

"Change classes allowed on an ordered residue (DisProt label 0), with the optional `order_class` rule."
const FILTER_ORDER_CLASSES = ("deletion", "insertion", "conservative", "non_conservative")

"`binding_distance` thresholds of the sensitivity sweep (rule 2)."
const FILTER_BINDING_DISTANCES = (0, 3, 5, 10, 20, 30, 50)

"""
    variant_filter_failures(row; rules = FILTER_RULES,
        contact_distance = FILTER_CONTACT_DISTANCE,
        binding_distance = FILTER_BINDING_DISTANCE,
        binding_classes = FILTER_BINDING_CLASSES,
        disorder_classes = FILTER_DISORDER_CLASSES,
        order_classes = FILTER_ORDER_CLASSES)::Vector{String}

Rules of the candidate filter that one difference fails (see the section
comment); an empty vector means the difference is acceptable. `rules`
restricts the rules evaluated (sensitivity analysis).
"""
function variant_filter_failures(row; rules = FILTER_RULES,
        contact_distance::Real = FILTER_CONTACT_DISTANCE,
        binding_distance::Real = FILTER_BINDING_DISTANCE,
        binding_classes = FILTER_BINDING_CLASSES,
        disorder_classes = FILTER_DISORDER_CLASSES,
        order_classes = FILTER_ORDER_CLASSES)::Vector{String}
    failures = String[]
    # 1. In contact with a partner chain, on a disordered residue (PDB only):
    # the contacts of the ordered part of the protein are not relevant here.
    if "contact" in rules && row.residue_label >= _RESIDUE_LABEL_DISORDERED
        contact = hasproperty(row, :in_contact) && coalesce(row.in_contact, false)
        close_to_partner = hasproperty(row, :distance_3d_partner) &&
                           !ismissing(row.distance_3d_partner) &&
                           row.distance_3d_partner < contact_distance
        (contact || close_to_partner) && push!(failures, "contact")
    end
    # 2. Close in sequence to a DisProt binding residue: conservative only.
    if "binding_distance" in rules && !ismissing(row.distance_to_binding) &&
       row.distance_to_binding < binding_distance &&
       !(row.change_class in binding_classes)
        push!(failures, "binding_distance")
    end
    # 3-4. Change class allowed in the region (label 2 is disordered as well).
    if row.residue_label >= _RESIDUE_LABEL_DISORDERED
        "disorder_class" in rules && !(row.change_class in disorder_classes) &&
            push!(failures, "disorder_class")
    else
        "order_class" in rules && !(row.change_class in order_classes) &&
            push!(failures, "order_class")
    end
    failures
end

"Key of a record: source, protein and record identifier (PDB entries lowercased)."
_record_key(source, protein_id, record_id) = (String(source), String(protein_id),
    lowercase(String(record_id)))

"""
    apply_variant_filter(variants, records; rules = FILTER_RULES, kwargs...)

Apply the candidate filter to every difference of `variants` and to every
record of `records` (`source`, `protein_id`, `record_id`, ...: the structures /
constructs that reach this stage, including those without any difference).

Returns `(variants, records, rules_table)`:

- `variants`: a copy of `variants` with `filter_failures` (`;`-separated rules
  that the difference fails) and `filter_pass`;
- `records`: a copy of `records` with `n_variants`, `n_failing_variants`,
  `failed_rules` and `filter_pass` (a record without difference passes);
- `rules_table`: differences and records failing each rule, per source.
"""
function apply_variant_filter(variants::AbstractDataFrame, records::AbstractDataFrame;
        rules = FILTER_RULES, kwargs...)
    failures = nrow(variants) == 0 ? Vector{String}[] :
               [variant_filter_failures(row; rules = rules, kwargs...)
                for row in eachrow(variants)]
    out_variants = copy(variants)
    out_variants.filter_failures = join.(failures, ";")
    out_variants.filter_pass = isempty(failures) ? Bool[] : isempty.(failures)

    # Per record: failing differences and the rules they fail.
    by_record = Dict{Tuple{String, String, String}, Vector{Int}}()
    for i in 1:nrow(variants)
        key = _record_key(variants.source[i], variants.protein_id[i],
            variants.record_id[i])
        push!(get!(by_record, key, Int[]), i)
    end
    out_records = copy(records)
    n_variants = zeros(Int, nrow(records))
    n_failing = zeros(Int, nrow(records))
    failed_rules = fill("", nrow(records))
    for (i, record) in enumerate(eachrow(records))
        indices = get(by_record,
            _record_key(record.source, record.protein_id, record.record_id), Int[])
        n_variants[i] = length(indices)
        bad = [j for j in indices if !isempty(failures[j])]
        n_failing[i] = length(bad)
        failed_rules[i] = join(sort(unique(vcat(failures[bad]...))), ";")
    end
    out_records.n_variants = n_variants
    out_records.n_failing_variants = n_failing
    out_records.failed_rules = failed_rules
    out_records.filter_pass = n_failing .== 0

    # Counts per rule and per source.
    rows = NamedTuple[]
    for source in sort(unique(records.source))
        variant_mask = nrow(variants) == 0 ? Bool[] : variants.source .== source
        record_mask = records.source .== source
        for rule in vcat(collect(rules), "any")
            fails(list) = rule == "any" ? !isempty(list) : rule in list
            n_differences = count(fails, failures[variant_mask])
            n_records = count(r -> rule == "any" ? !r.filter_pass :
                              rule in split(r.failed_rules, ";"),
                eachrow(out_records[record_mask, :]))
            push!(rows,
                (source = source, rule = rule, differences = sum(variant_mask),
                    differences_failing = n_differences,
                    records = count(record_mask),
                    records_failing = n_records))
        end
    end
    (variants = out_variants, records = out_records, rules_table = DataFrame(rows))
end

"""
    sweep_variant_filter(variants, records; binding_distances = FILTER_BINDING_DISTANCES,
        kwargs...)

Records kept per source for several `binding_distance` thresholds (rule 2, the
other rules unchanged) and for each rule set of a leave-one-out analysis (all
rules, each rule removed in turn, each rule alone).
"""
function sweep_variant_filter(variants::AbstractDataFrame, records::AbstractDataFrame;
        binding_distances = FILTER_BINDING_DISTANCES, kwargs...)::DataFrame
    rows = NamedTuple[]
    sets = vcat(["all" => collect(FILTER_RULES)],
        ["with_order_class" => vcat(collect(FILTER_RULES), "order_class")],
        ["without_$(rule)" => [r for r in FILTER_RULES if r != rule]
         for rule in FILTER_RULES],
        ["only_$(rule)" => [rule] for rule in FILTER_RULES],
        ["none" => String[]])
    for (name, rule_set) in sets, distance in binding_distances
        # The distance only changes rule 2.
        (distance == FILTER_BINDING_DISTANCE || "binding_distance" in rule_set) || continue
        result = apply_variant_filter(variants, records; rules = rule_set,
            binding_distance = distance, kwargs...)
        for source in sort(unique(records.source))
            mask = result.records.source .== source
            kept = result.records[mask, :]
            push!(rows,
                (rule_set = name, binding_distance = distance, source = source,
                    records = count(mask), records_kept = count(kept.filter_pass),
                    records_filtered_out = count(.!kept.filter_pass),
                    records_without_difference = count(kept.n_variants .== 0),
                    proteins_kept = length(unique(kept.protein_id[kept.filter_pass])),
                    proteins = length(unique(kept.protein_id))))
        end
    end
    DataFrame(rows)
end

"Plots of the candidate filter: records kept, rules failed, sensitivity to rule 2."
function filter_plots(record_table, rules_table, sweep, plot_dir)
    mkpath(plot_dir)
    sources = sort(unique(record_table.source))
    kept = [count(record_table.filter_pass[record_table.source .== s]) for s in sources]
    out = [count(.!record_table.filter_pass[record_table.source .== s]) for s in sources]
    panel1 = plot(; title = "Records kept by the candidate filter",
        ylabel = "records", framestyle = :box, legend = :topleft,
        ylims = (0, 1.2 * max(maximum(kept .+ out), 1)))
    bar!(panel1, 1:length(sources), kept .+ out; fillrange = kept, color = :firebrick,
        label = "filtered out", linecolor = :white)
    bar!(panel1, 1:length(sources), kept; color = :seagreen, label = "kept",
        linecolor = :white)
    for (i, (k, o)) in enumerate(zip(kept, out))
        annotate!(panel1, i, k / 2, text(string(k), 8, :white, :center))
        annotate!(panel1, i, k + o / 2, text(string(o), 8, :white, :center))
    end
    xticks!(panel1, 1:length(sources), uppercase.(sources))

    labels = [r for r in FILTER_RULES]
    failing = Dict(source => [only(rules_table[(rules_table.source .== source) .&
                                               (rules_table.rule .== rule),
                                      :differences_failing]) for rule in labels]
    for source in sources)
    panel2 = plot(; title = "Differences failing each rule", ylabel = "differences",
        framestyle = :box, legend = :topleft, xrotation = 20,
        ylims = (0, 1.2 * max(maximum(maximum.(values(failing)); init = 0), 1)))
    width = 0.8 / max(length(sources), 1)
    for (k, source) in enumerate(sources)
        values = failing[source]
        x = (1:length(labels)) .- 0.4 .+ (k - 0.5) * width
        bar!(panel2, x, values; bar_width = width, label = uppercase(source),
            linecolor = :white)
        for (xi, v) in zip(x, values)
            annotate!(panel2, xi, v, text(string(v), 7, :center, :bottom))
        end
    end
    xticks!(panel2, 1:length(labels), labels)

    panel3 = plot(; title = "Rule 2: records kept per distance to a binding residue",
        xlabel = "distance to a DisProt binding residue below which only " *
                 "$(join(FILTER_BINDING_CLASSES, " / ")) is allowed (residues)",
        ylabel = "records kept", framestyle = :box, legend = :topright)
    for source in sources
        rows = sort(sweep[(sweep.rule_set .== "all") .& (sweep.source .== source), :],
            :binding_distance)
        nrow(rows) == 0 && continue
        plot!(panel3, rows.binding_distance, rows.records_kept; marker = :circle,
            label = uppercase(source))
    end
    vline!(panel3, [FILTER_BINDING_DISTANCE]; color = :black, ls = :dash,
        label = "$(FILTER_BINDING_DISTANCE) residues")
    savefig(plot(panel1, panel2, panel3; layout = (1, 3), size = (1600, 480),
            bottom_margin = 12Plots.mm, left_margin = 8Plots.mm, titlefontsize = 9),
        joinpath(plot_dir, "candidate_filter.png"))
    nothing
end

"Terminal summary of the candidate filter."
function print_filter_summary(record_table, rules_table, sweep, variant_table)
    println("\n", "="^70, "\nCandidate filter (all the differences of a record must pass)\n", "="^70)
    println("Rules: 1. no difference on a disordered residue in contact (< $(FILTER_CONTACT_DISTANCE) A) with a partner (PDB only)")
    println("       2. within $(FILTER_BINDING_DISTANCE) residues of a DisProt binding residue: only $(join(FILTER_BINDING_CLASSES, ", "))")
    println("       3. disordered residues (label 1-2): only $(join(FILTER_DISORDER_CLASSES, ", "))")
    println("       (ordered residues, label 0: no restriction by class; see the")
    println("        `with_order_class` row of the leave-one-out for that variant)")
    for source in sort(unique(record_table.source))
        rows = record_table[record_table.source .== source, :]
        with = rows[rows.n_variants .> 0, :]
        kept = count(rows.filter_pass)
        println("\n", uppercase(source), ": ", nrow(rows), " records considered, ",
            nrow(rows) - nrow(with), " without any difference")
        println("  kept          ", lpad(kept, 7), "  (",
            round(100kept / max(nrow(rows), 1); digits = 1), " %)")
        println("  filtered out  ", lpad(nrow(rows) - kept, 7), "  (",
            round(100 * (nrow(rows) - kept) / max(nrow(rows), 1); digits = 1), " %)")
        nrow(with) > 0 && println("  of the records with at least one difference: ",
            count(with.filter_pass), " / ", nrow(with), " kept")
        proteins = length(unique(rows.protein_id))
        proteins_kept = length(unique(rows.protein_id[rows.filter_pass]))
        println("  proteins with at least one record kept: ", proteins_kept, " / ",
            proteins, " (", proteins - proteins_kept, " lose every record)")
        println("  differences failing each rule (a difference can fail several):")
        for row in eachrow(rules_table[rules_table.source .== source, :])
            println("    ", rpad(row.rule, 18), lpad(row.differences_failing, 8),
                " differences   ", lpad(row.records_failing, 7), " records")
        end
        if "reason" in names(rows)
            filtered = rows[.!rows.filter_pass .& .!ismissing.(rows.reason), :]
            nrow(filtered) > 0 && print_counts("  Script 20 reason of the records filtered out:",
                filtered.reason)
        end
    end
    println("\nSensitivity (records kept):")
    show(stdout, MIME("text/plain"),
        unstack(sweep[sweep.rule_set .== "all", :], :binding_distance, :source,
            :records_kept); allrows = true, allcols = true)
    println("\nLeave-one-out at $(FILTER_BINDING_DISTANCE) residues (records kept):")
    show(stdout, MIME("text/plain"),
        unstack(sweep[sweep.binding_distance .== FILTER_BINDING_DISTANCE, :],
            :rule_set, :source, :records_kept); allrows = true, allcols = true)
    println()
    nothing
end

# ===========================================================================
# Script
# ===========================================================================

"""
Annex (not part of the label pipeline): describe every sequence difference
between the PDB structures / BMRB constructs and UniProt, in every region, to
choose a rule for the differences outside the DisProt binding region (label 2).
Scripts 20 and 22 turn the differences on the binding region ± flank into
mutation entries, drop the other mismatched residues and do not use a record
below the identity threshold.

For each difference (PDB: `mutations` column of 19_pdb_contacts.jl; NMR:
re-alignment of the BMRB entities of the BMRB cache):
- what changed: modified residue (X), cysteine engineering (C -> S/A/V),
  phosphomimetic (S/T/Y -> D/E), alanine, conservative / non-conservative
  substitution, deletion, insertion;
- where: region (binding, flank, disordered, ordered), distance in sequence to
  the nearest DisProt binding residue, distance to the end of the observed
  segment (expression tags, cloning artefacts), contact with a partner and,
  with `--structures`, 3D distances to the DisProt binding residues and to the
  partner chains and the PDB residue name (e.g. SEP, TPO, PTR for modified
  residues). Coordinates: local mmCIF (`--mmcif_dir`), else local .pdb
  (`--pdb_dir`), else RCSB download (mmCIF, then .pdb; disabled with
  `--no_download`); PDB to UniProt numbering from SIFTS XML. A structure whose
  files cannot be obtained is skipped (3D columns `missing`, reason in
  `structure_status`);
- how much data alternative rules keep (identity threshold, flank, artefacts
  treated as identical): `rule_simulation.csv.gz`.

Outputs (data/scratch/variant_analysis):
- `variants.csv.gz`: one row per difference;
- `records.csv.gz`: one row per structure / construct with differences;
- `rule_simulation.csv.gz`: records kept, mutation entries and residues dropped
  per rule;
- `classification_template.csv`: records with differences outside the
  binding region, with empty `decision` / `comment` columns to fill;
- `candidate_filter_records.csv.gz`, `candidate_filter_rules.csv.gz` and
  `candidate_filter_sweep.csv.gz`: candidate acceptance rules (no difference on
  a disordered residue in contact with a partner, only conservative changes
  within 30 residues of a DisProt binding residue,
  and on a disordered residue only deletion, insertion, conservative or
  non-conservative changes, so no modified residue, cysteine engineering,
  phosphomimetic or substitution to alanine), a record being kept only when all
  of its differences pass;
- `plots/`: summary figures; `examples/<class>/`: per-record tracks for the
  visual classification (DisProt labels, observed segment, contacts,
  differences coloured by class).

Run from repository root:
  julia scripts/annex_variant_analysis.jl

Complete example:
  julia --threads=8 scripts/annex_variant_analysis.jl --dataset_path data/dataset/cluster_dataset_labels.csv.gz --pdb_contacts_path data/derived/pdb_contacts/pdb_contacts.csv.gz --pdb_log_path data/derived/aggregated_labels/aggregated_labels_pdb_log.csv.gz --bmrb_mapping_path data/derived/disprot_bmrb_mapping/disprot_bmrb_mapping.csv.gz --bmrb_cache_dir data/scratch/bmrb_cache --structures --mmcif_dir /alpha/database/pdb/mmcif_files --sifts_xml_dir /alpha/database/sift_new-2025-10-27/sift_files --binding_flank 3 --terminus_window 3 --n_examples 12 --output_dir data/scratch/variant_analysis
"""
function parse_command_line(args)
    settings = ArgParseSettings(description = "Analyse the PDB / BMRB differences with UniProt (annex).")
    @add_arg_table! settings begin
        "--dataset_path"
        help = "Final dataset CSV (gzip) or dataset entries (canonical rows used)."
        arg_type = String
        default = DEFAULT_DATASET_PATH
        "--pdb_contacts_path"
        help = "Contacts table of 19_pdb_contacts.jl (with `mutations`)."
        arg_type = String
        default = DEFAULT_PDB_CONTACTS_PATH
        "--pdb_log_path"
        help = "PDB log of 20_aggregated_labels.jl (reason, entry)."
        arg_type = String
        default = DEFAULT_PDB_LOG_PATH
        "--bmrb_mapping_path"
        help = "BMRB mapping of 21_disprot_bmrb_mapping.jl."
        arg_type = String
        default = DEFAULT_BMRB_MAPPING_PATH
        "--bmrb_cache_dir"
        help = "BMRB entry cache of scripts 21-22 (missing entries are downloaded)."
        arg_type = String
        default = DEFAULT_BMRB_CACHE_DIR
        "--no_nmr"
        help = "Skip the BMRB constructs."
        action = :store_true
        "--structures"
        help = "Read the PDB structures for 3D distances and residue names (slower)."
        action = :store_true
        "--mmcif_dir"
        help = "Directory with mmCIF files (repeatable; searched first)."
        arg_type = String
        action = :append_arg
        "--pdb_dir"
        help = "Directory with PDB-format files, 1abc.pdb(.gz) or pdb1abc.ent(.gz) (repeatable; used when no mmCIF is found)."
        arg_type = String
        action = :append_arg
        "--sifts_xml_dir"
        help = "Directory with SIFTS XML files (repeatable)."
        arg_type = String
        action = :append_arg
        "--no_download"
        help = "Do not download missing structures (RCSB mmCIF, then .pdb) / SIFTS XML: those structures are skipped."
        action = :store_true
        "--binding_flank"
        help = "Residues around DisProt binding residues counted as flank."
        arg_type = Int
        default = BINDING_REGION_FLANK
        "--terminus_window"
        help = "A difference this close to the end of the observed segment is terminal."
        arg_type = Int
        default = VARIANT_TERMINUS_WINDOW
        "--n_examples"
        help = "Track plots per class (records with the most differences outside the binding region)."
        arg_type = Int
        default = 12
        "--output_dir"
        help = "Output directory."
        arg_type = String
        default = DEFAULT_OUTPUT_DIR
    end
    parsed = parse_args(args, settings)
    parsed["mmcif_dir"] = something(parsed["mmcif_dir"], String[])
    parsed["sifts_xml_dir"] = something(parsed["sifts_xml_dir"], String[])
    parsed["pdb_dir"] = something(parsed["pdb_dir"], String[])
    parsed
end

read_table(path, types) = DataFrame(CSV.File(path; types = types, stringtype = String))

# ---------------------------------------------------------------------------
# Plots
# ---------------------------------------------------------------------------

"Stacked bars: one bar per `categories`, one segment per change class."
function stacked_class_bars(table, column, categories; title, xlabel)
    classes = [c for c in VARIANT_CHANGE_CLASSES if c in table.change_class]
    figure = plot(; title = title, xlabel = xlabel, ylabel = "differences",
        legend = :outerright, size = (1000, 450), bottom_margin = 8Plots.mm,
        left_margin = 6Plots.mm, framestyle = :box)
    bottom = zeros(length(categories))
    for class in classes
        counts = [count(
                      i -> table.change_class[i] == class && table[i, column] == category,
                      1:nrow(table)) for category in categories]
        top = bottom .+ counts
        bar!(figure, 1:length(categories), top; fillrange = bottom,
            color = CLASS_COLORS[class], label = class, linecolor = :white)
        bottom = top
    end
    xticks!(figure, 1:length(categories), string.(categories))
    figure
end

"Bin a distance for the histograms."
function distance_bin(d, edges, labels)
    ismissing(d) && return "none"
    index = findfirst(edge -> d <= edge, edges)
    index === nothing ? last(labels) : labels[index]
end

function summary_plots(variants, records, rules, plot_dir; structures)
    mkpath(plot_dir)
    for source in unique(variants.source)
        table = variants[variants.source .== source, :]
        savefig(
            stacked_class_bars(table, :region, collect(VARIANT_REGIONS);
                title = "$(uppercase(source)): differences per region and class",
                xlabel = "region (DisProt labels)"),
            joinpath(plot_dir, "$(source)_class_by_region.png"))

        edges = [0, 3, 10, 30, 100]
        labels = ["0 (binding)", "1-3", "4-10", "11-30", "31-100", "> 100"]
        table.distance_bin = [distance_bin(d, edges, labels)
                              for d in table.distance_to_binding]
        savefig(
            stacked_class_bars(table, :distance_bin, vcat(labels, ["none"]);
                title = "$(uppercase(source)): distance in sequence to the nearest DisProt binding residue",
                xlabel = "residues"),
            joinpath(plot_dir, "$(source)_distance_to_binding.png"))

        terminus_labels = ["0", "1", "2", "3", "4-10", "> 10"]
        table.terminus_bin = [distance_bin(d, [0, 1, 2, 3, 10], terminus_labels)
                              for d in table.terminus_distance]
        savefig(
            stacked_class_bars(table, :terminus_bin, vcat(terminus_labels, ["none"]);
                title = "$(uppercase(source)): distance to the end of the observed segment (tags, cloning artefacts)",
                xlabel = "residues"),
            joinpath(plot_dir, "$(source)_terminus_distance.png"))

        substitutions = table[table.kind .== "substitution", :]
        if nrow(substitutions) > 0
            amino = collect("ACDEFGHIKLMNPQRSTVWY")
            observed = vcat(amino, ['X'])
            matrix = [count(
                          i -> substitutions.reference[i] == string(r) &&
                               substitutions.observed[i] == string(o),
                          1:nrow(substitutions)) for r in amino, o in observed]
            savefig(
                heatmap(string.(observed), string.(amino), log10.(matrix .+ 1);
                    c = :viridis, colorbar_title = "log10(count + 1)",
                    xlabel = "observed residue", ylabel = "UniProt residue",
                    title = "$(uppercase(source)): substitutions", size = (800, 700)),
                joinpath(plot_dir, "$(source)_substitution_matrix.png"))
        end
    end

    # Identity of the PDB pairs with differences: used vs low identity, before
    # and after counting modified / terminal differences as identical.
    pdb = records[records.source .== "pdb", :]
    if nrow(pdb) > 0
        figure = plot(; title = "PDB pairs with differences: identity",
            xlabel = "identity", ylabel = "pairs", size = (900, 450), framestyle = :box)
        bins = 0.5:0.01:1.0
        histogram!(figure, pdb.identity; bins = bins, alpha = 0.5, label = "identity")
        histogram!(figure, pdb.identity_without_artefacts; bins = bins, alpha = 0.5,
            label = "modified / terminal counted as identical")
        vline!(figure, [0.9, 0.95]; color = :black, ls = :dash, label = "0.90 / 0.95")
        savefig(figure, joinpath(plot_dir, "pdb_identity.png"))
    end

    # Rule simulation: records kept and residues dropped (flank = 3 if present).
    for source in unique(rules.source)
        table = rules[rules.source .== source, :]
        flank = 3 in table.flank ? 3 : first(table.flank)
        table = table[table.flank .== flank, :]
        kept = plot(; title = "$(uppercase(source)): records kept (flank $(flank))",
            xlabel = "minimal identity", ylabel = "records", framestyle = :box)
        dropped = plot(; title = "residues dropped", xlabel = "minimal identity",
            ylabel = "mismatched residues", framestyle = :box)
        for mode in unique(table.artefacts)
            rows = sort(table[table.artefacts .== mode, :], :min_identity)
            plot!(
                kept, rows.min_identity, rows.records_kept; marker = :circle, label = mode)
            plot!(dropped, rows.min_identity, rows.residues_dropped; marker = :circle,
                label = mode)
        end
        savefig(
            plot(kept, dropped; layout = (1, 2), size = (1200, 450),
                bottom_margin = 8Plots.mm, left_margin = 6Plots.mm),
            joinpath(plot_dir, "$(source)_rule_simulation.png"))
    end

    if structures && "distance_3d_binding" in names(variants)
        table = variants[
            (variants.source .== "pdb") .& .!ismissing.(variants.distance_3d_binding) .& .!ismissing.(variants.distance_to_binding), :]
        if nrow(table) > 0
            figure = plot(; title = "PDB: distance to the DisProt binding residues",
                xlabel = "sequence distance + 1 (residues)", ylabel = "3D distance (Å)",
                xscale = :log10, legend = :outerright, size = (1000, 500),
                bottom_margin = 8Plots.mm, left_margin = 8Plots.mm, framestyle = :box)
            for class in VARIANT_CHANGE_CLASSES
                rows = table[table.change_class .== class, :]
                nrow(rows) == 0 && continue
                scatter!(figure, rows.distance_to_binding .+ 1, rows.distance_3d_binding;
                    color = CLASS_COLORS[class], label = class, markersize = 3,
                    markerstrokewidth = 0, alpha = 0.7)
            end
            hline!(figure, [6.0]; color = :black, ls = :dash, label = "6 Å (contact)")
            savefig(figure, joinpath(plot_dir, "pdb_distance_3d_vs_sequence.png"))
        end
    end
    nothing
end

const TRACK_COLORS = cgrad([:grey60, :gold, :red, :lightsteelblue, :darkorchid4], 5;
    categorical = true)

"Track plot of one record: DisProt labels, observed segment, contacts, differences."
function plot_record(record, variants, labels, observed, contacts, output_path)
    positions = vcat(variants.position, collect(observed))
    window = max(1, minimum(positions) - 15):min(length(labels), maximum(positions) + 15)
    # 4 rows (the last one, for the difference markers, stays empty) so that
    # each heatmap row is centred on its y tick.
    matrix = fill(NaN, 4, length(window))
    for (j, p) in enumerate(window)
        matrix[1, j] = labels[p]
        p in observed && (matrix[2, j] = 3)
        p in contacts && (matrix[3, j] = 4)
    end
    figure = heatmap(collect(window), 1:4, matrix; c = TRACK_COLORS, clims = (-0.5, 4.5),
        colorbar = false, yflip = true,
        yticks = (1:4, ["DisProt (0/1/2)", "observed", "contact", "differences"]),
        ylims = (0.5, 4.6), xlabel = "UniProt position",
        title = "$(record.protein_disprot_id) / $(record.protein_id) - $(record.record_id) " *
                "($(record.source); identity $(round(record.identity; digits = 3)); " *
                "$(coalesce(record.reason, "")))",
        size = (clamp(4length(window), 900, 3000), 330), left_margin = 30Plots.mm,
        bottom_margin = 8Plots.mm, framestyle = :box, titlefontsize = 10)
    for class in unique(variants.change_class)
        rows = variants[variants.change_class .== class, :]
        scatter!(figure, rows.position, fill(4, nrow(rows)); color = CLASS_COLORS[class],
            markersize = 6, markerstrokewidth = 0, label = class, legend = :outerright)
    end
    if nrow(variants) <= 25
        for row in eachrow(variants)
            annotate!(figure, row.position, 4.45, text(row.variant, 6, :black, rotation = 45))
        end
    end
    savefig(figure, output_path)
    nothing
end

function example_plots(variants, records, dataset, contacts_table, examples_dir, n_examples)
    labels_by_protein = Dict(String(r.protein_id) => _decode_residue_labels(
                                 string(r.residue_labels))
    for r in eachrow(dataset))
    contacts_by_pair = Dict((String(r.protein_id), lowercase(String(r.PDB))) => r
    for r in eachrow(contacts_table))
    outside = records[(records.n_variants .- records.n_binding) .> 0, :]
    sort!(outside, order(:n_variants; rev = true))
    n_written = 0
    for class in unique(outside.main_class)
        folder = joinpath(examples_dir, class)
        mkpath(folder)
        for record in first(eachrow(outside[outside.main_class .== class, :]), n_examples)
            rows = variants[
                (variants.source .== record.source) .& (variants.protein_id .== record.protein_id) .& (variants.record_id .== record.record_id), :]
            labels = labels_by_protein[record.protein_id]
            if record.source == "pdb"
                contact_row = contacts_by_pair[(record.protein_id,
                    lowercase(record.record_id))]
                observed = Set(_parse_residue_ranges(contact_row.resolved_positions))
                contacts = Set(_parse_residue_ranges(contact_row.contact_positions))
            else
                observed = Set{Int}()
                contacts = Set{Int}()
            end
            plot_record(record, rows, labels, observed, contacts,
                joinpath(folder,
                    "$(record.protein_disprot_id)_$(record.protein_id)_" *
                    "$(record.source)_$(record.record_id).png"))
            n_written += 1
        end
    end
    n_written
end

# ---------------------------------------------------------------------------

function print_counts(title, values)
    println(title)
    total = length(values)
    for value in sort(unique(values); by = v -> -count(==(v), values))
        n = count(==(value), values)
        println("  ", rpad(string(value), 22), lpad(n, 7), "  (",
            round(100n / max(total, 1); digits = 1), " %)")
    end
end

function main()
    options = parse_command_line(ARGS)
    output_dir = normpath(options["output_dir"])
    mkpath(output_dir)
    dataset = read_final_dataset_csv(options["dataset_path"])
    if "state" in names(dataset)
        dataset = dataset[coalesce.(dataset.state, "canonical") .== "canonical", :]
    end
    flank, window = options["binding_flank"], options["terminus_window"]

    # PDB differences.
    contacts = read_table(options["pdb_contacts_path"],
        Dict(:protein_disprot_id => String, :protein_id => String, :PDB => String,
            :status => String, :identity => Float64, :resolution => Float64,
            :chains => String, :partner_chains => String, :mutations => String,
            :mismatch_positions => String, :resolved_positions => String,
            :contact_positions => String))
    pdb_log = isfile(options["pdb_log_path"]) ?
              read_table(options["pdb_log_path"],
        Dict(:protein_id => String, :PDB => String, :reason => String,
            :entry_id => String)) : nothing
    variants = build_pdb_variant_table(dataset, contacts; pdb_log = pdb_log,
        flank = flank, terminus_window = window)
    println("PDB differences: ", nrow(variants))

    if options["structures"]
        download_dir = options["no_download"] ? nothing :
                       joinpath(DEFAULT_SCRATCH_DIR, "variant_analysis_structures")
        println("Reading the structures for the 3D distances (mmCIF, else .pdb; ",
            download_dir === nothing ? "no download" :
            "missing files downloaded to $(download_dir)",
            ")...")
        distances = pdb_variant_structure_distances(variants, contacts, dataset;
            mmcif_dirs = normpath.(options["mmcif_dir"]),
            pdb_dirs = normpath.(options["pdb_dir"]),
            sifts_xml_dirs = normpath.(options["sifts_xml_dir"]),
            download_dir = download_dir)
        variants = hcat(variants, distances)
        println("Structure status (PDB differences):")
        show(stdout,
            sort!(combine(
                groupby(variants[variants.source .== "pdb", :],
                    [:structure_status, :structure_file]),
                nrow => :differences,
                :record_id => (x -> length(unique(x))) => :structures));
            allrows = true)
        println()
    end

    # NMR differences.
    records_nmr = DataFrame(source = String[], protein_disprot_id = String[],
        protein_id = String[], record_id = String[], reason = Union{Missing, String}[],
        entry_id = Union{Missing, String}[], identity = Float64[])
    if !options["no_nmr"] && isfile(options["bmrb_mapping_path"])
        mapping = read_table(options["bmrb_mapping_path"],
            Dict(:protein_disprot_id => String, :protein_id => String,
                :entry_id => String, :bmrb_id => String, :status => String,
                :entity_identity => Float64))
        cache_dir = normpath(options["bmrb_cache_dir"])
        mkpath(cache_dir)
        entry_json(id) = _cached_bmrb_json(joinpath(cache_dir, "entry_$(id).json"),
            "$(BMRB_API_URL)/entry/$(id)")
        nmr = build_nmr_variant_table(dataset, mapping, entry_json; flank = flank,
            terminus_window = window)
        println("NMR differences: ", nrow(nmr))
        nrow(nmr) > 0 && (variants = vcat(variants, nmr; cols = :union))
        ok = unique(
            mapping[coalesce.(mapping.status, "") .== "ok",
                [:protein_disprot_id, :protein_id, :bmrb_id, :entity_identity]],
            [:protein_id, :bmrb_id])
        records_nmr = DataFrame(source = "nmr",
            protein_disprot_id = ok.protein_disprot_id, protein_id = ok.protein_id,
            record_id = ok.bmrb_id, reason = missing, entry_id = missing,
            identity = coalesce.(ok.entity_identity, NaN))
    end

    records = summarize_variant_records(variants)

    # Rule simulation: PDB pairs past the status / quality filters, NMR entries.
    pdb_records = DataFrame(source = String[], protein_disprot_id = String[],
        protein_id = String[], record_id = String[], reason = Union{Missing, String}[],
        entry_id = Union{Missing, String}[], identity = Float64[])
    if pdb_log !== nothing
        identity = Dict((String(r.protein_id), lowercase(String(r.PDB))) => r.identity
        for r in eachrow(contacts))
        past = pdb_log[in.(pdb_log.reason, Ref(SIMULATED_PDB_REASONS)), :]
        pdb_records = DataFrame(source = "pdb",
            protein_disprot_id = past.protein_disprot_id, protein_id = past.protein_id,
            record_id = past.PDB, reason = past.reason, entry_id = past.entry_id,
            identity = [coalesce(get(identity, (p, lowercase(e)), NaN), NaN)
                        for (p, e) in zip(past.protein_id, past.PDB)])
    end
    rules = vcat([begin
                      table = simulate_variant_rules(
                          variants[variants.source .== source, :], recs)
                      insertcols!(table, 1, :source => source)
                  end
                  for (source, recs) in (("pdb", pdb_records), ("nmr", records_nmr))
                  if nrow(recs) > 0]...)

    # Candidate filter: all the differences of a record must pass every rule.
    all_records = vcat(pdb_records, records_nmr; cols = :union)
    # Fallback: a source without record list (no PDB log, ...) is represented by
    # the records that have at least one difference.
    for source in setdiff(unique(variants.source), unique(all_records.source))
        rows = unique(variants[variants.source .== source,
                [:source, :protein_disprot_id, :protein_id, :record_id, :identity]],
            [:protein_id, :record_id])
        all_records = vcat(all_records, rows; cols = :union)
    end
    filtered = apply_variant_filter(variants, all_records)
    variants = filtered.variants
    filter_records = filtered.records
    filter_rules = filtered.rules_table
    filter_sweep = sweep_variant_filter(variants, all_records)

    template = records[(records.n_variants .- records.n_binding) .> 0, :]
    template = hcat(template,
        DataFrame(decision = fill("", nrow(template)), comment = fill("", nrow(template))))

    _write_csv_gz(variants, joinpath(output_dir, "variants.csv.gz"))
    _write_csv_gz(records, joinpath(output_dir, "records.csv.gz"))
    _write_csv_gz(rules, joinpath(output_dir, "rule_simulation.csv.gz"))
    _write_csv_gz(filter_records, joinpath(output_dir, "candidate_filter_records.csv.gz"))
    _write_csv_gz(filter_rules, joinpath(output_dir, "candidate_filter_rules.csv.gz"))
    _write_csv_gz(filter_sweep, joinpath(output_dir, "candidate_filter_sweep.csv.gz"))
    CSV.write(joinpath(output_dir, "classification_template.csv"), template)
    summary_plots(variants, records, rules, joinpath(output_dir, "plots");
        structures = options["structures"])
    filter_plots(filter_records, filter_rules, filter_sweep,
        joinpath(output_dir, "plots"))
    n_examples = example_plots(variants, records, dataset, contacts,
        joinpath(output_dir, "examples"), options["n_examples"])

    # Terminal summary.
    for source in unique(variants.source)
        table = variants[variants.source .== source, :]
        println(
            "\n", "="^70, "\n", uppercase(source), ": ", nrow(table), " differences in ",
            nrow(unique(table[:, [:protein_id, :record_id]])), " records\n", "="^70)
        print_counts("Region:", table.region)
        print_counts("Class:", table.change_class)
        outside = table[table.region .!= "binding", :]
        print_counts("Class outside the binding region:", outside.change_class)
        println("Terminal (<= $(window) residues from the end of the observed segment): ",
            count(coalesce.(table.at_terminus, false)))
        if source == "pdb"
            println("In contact with a partner: ", count(coalesce.(table.in_contact, false)))
            "pdb_residue" in names(table) && print_counts("PDB residue name of the X:",
                collect(skipmissing(table.pdb_residue[table.change_class .== "modified_residue"])))
        end
    end
    print_filter_summary(filter_records, filter_rules, filter_sweep, variants)
    println("\nRule simulation (flank $(flank)):")
    show(stdout, MIME("text/plain"),
        rules[rules.flank .== flank, :]; allrows = true, allcols = true)
    println()

    _write_artifact_readme(joinpath(output_dir, "README.md");
        title = "Annex: differences between PDB / BMRB records and UniProt",
        description = """
Every sequence difference between the PDB structures (script 19, `mutations`)
or the BMRB protein entities (scripts 21-22, re-aligned) and UniProt, in every
region, to choose a rule for the differences outside the DisProt binding
region. `records.csv.gz` summarises each structure / construct,
`rule_simulation.csv.gz` gives what alternative rules keep (identity threshold,
flank, artefacts treated as identical: `none`, `modified` = X, `terminal` =
X + within $(window) residues of the end of the observed segment, `engineered`
= terminal + cysteine engineering; identity corrected as
`1 - (1 - identity) * (1 - artefacts / differences)`), and
`classification_template.csv` lists the records with differences outside the
binding region with empty `decision` / `comment` columns. `plots/` holds the
summary figures and `examples/<class>/` the per-record tracks.

`candidate_filter_*.csv.gz` apply the candidate acceptance rules: no difference
on a disordered residue in contact (< $(FILTER_CONTACT_DISTANCE) A) with a
partner chain (PDB only; the contacts of the ordered part do not count), only
$(join(FILTER_BINDING_CLASSES, " / ")) changes within
$(FILTER_BINDING_DISTANCE) residues of a DisProt binding residue, and only $(join(FILTER_DISORDER_CLASSES, " / ")) changes on a
disordered residue (DisProt label 1 or 2; an ordered residue is not restricted
by class). A record is kept only when all of its differences pass every
applicable rule; a record without difference passes.
`candidate_filter_sweep.csv.gz` gives the sensitivity to the distance of rule 2,
what each rule costs on its own (leave-one-out) and what applying the class
rule to the ordered residues as well would change (`with_order_class`).
""",
        script_relpath = _relpath_from_repo(@__FILE__),
        inputs = ["Dataset" => _relpath_from_repo(options["dataset_path"]),
            "PDB contacts" => _relpath_from_repo(options["pdb_contacts_path"]),
            "PDB log" => _relpath_from_repo(options["pdb_log_path"]),
            "BMRB mapping" => _relpath_from_repo(options["bmrb_mapping_path"])],
        outputs = ["variants.csv.gz" => "$(nrow(variants)) differences",
            "records.csv.gz" => "$(nrow(records)) records",
            "rule_simulation.csv.gz" => "$(nrow(rules)) rules",
            "classification_template.csv" => "$(nrow(template)) records",
            "candidate_filter_records.csv.gz" =>
                "$(count(filter_records.filter_pass)) / $(nrow(filter_records)) records kept",
            "candidate_filter_rules.csv.gz" => "differences and records failing each rule",
            "candidate_filter_sweep.csv.gz" => "$(nrow(filter_sweep)) rule sets / thresholds",
            "examples/" => "$(n_examples) track plots"],
        parameters = ["Binding flank (residues)" => flank,
            "Terminus window (residues)" => window,
            "Structures read" => options["structures"],
            "Missing structures downloaded" =>
                options["structures"] && !options["no_download"]],
        columns = _VARIANT_COLUMN_DEFINITIONS)
    println("\nOutputs written to $(output_dir).")
    nothing
end

main()
