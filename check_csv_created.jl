#!/home/julie.daniel/.julia/juliaup/julia-1.12.7+0.x64.linux.gnu/bin/julia

#=
#SBATCH --nodelist=node48
#SBATCH --time=10:00:00
#SBATCH --mem=50G
#SBATCH --cpus-per-task=1
#SBATCH --output=check_csv_created.jl.o%j.out
=#
import Pkg; Pkg.activate("scripts"); Pkg.instantiate()

# Check the CSVs created by the pipeline: print example rows of every table
# (DisProt, PDB mapping, UniProt, PDB contacts, aggregated labels, dataset
# entries, BMRB mapping, chemical shift labels, SLiMs, final labels), count rows
# per category (quality_category, status, reason, state, used), count missing
# values, summarise the structure quality review (B-factors of the
# low-resolution X-ray structures, Q-scores of the low-resolution cryo-EM ones:
# verdict per measure, reference intervals, distance of the discarded
# structures to the tested bound, proteins losing every structure and the PDB
# entries dropped for that reason), the free / bound NMR shift lists (kept,
# compared, rejected and why), the canonical / mutation entries (proteins with variants,
# entries per protein, variants, region of the variants, origin PDB / NMR,
# residue-level comparison of a few variants with their canonical entry) and
# the mutations below the identity filter (constructs carrying
# exactly the same variants: variants, covered positions, identity to the
# canonical sequence, origin PDB / NMR, filtered candidates and why,
# examples), the origin of the SLiM instances (ELM / MoMaP) and those lost by the variant
# entries (motif broken on their sequence), and checks that every Label_*
# column is a separate disorder or binding label in [0, 1].
#
# The rows shown are the first rows WITHOUT missing value, so that every column
# is filled; when a table has fewer complete rows, the rows with the fewest
# missing values are shown after them.
#
# Run from the repository root:
#   julia +1.12 --project=scripts check_csv_created.jl          # 5 rows / examples
#   julia +1.12 --project=scripts check_csv_created.jl 10       # 10 rows / examples

using CSV
using DataFrames
using Statistics: mean, median
using IDRBindingDataset: _parse_variants, _parse_label_vector

const N_ROWS = isempty(ARGS) ? 5 : parse(Int, ARGS[1])
const MAX_CELL_WIDTH = 40   # long cells (label vectors) are cut at this width
# PDB/UniProt (and BMRB entity) identity filter of the pipeline: below it a
# construct is an mutation of its own, never the canonical entry.
const MIN_IDENTITY = 0.95
# Columns whose values are categories: the number of rows per value is printed.
const CATEGORY_COLUMNS = [
    "quality_category", "status", "reason", "state", "used", "sources"]

const CSV_FILES = [
    "DisProt (final dataset)" => "data/dataset/cluster_dataset_labels.csv.gz",
    "DisProt -> PDB mapping" => "data/derived/disprot_pdb_mapping/disprot_pdb_mapping.csv.gz",
    "UniProt binding sites" => "data/derived/uniprot_binding_sites/uniprot_binding_sites.csv.gz",
    "PDB contacts" => "data/derived/pdb_contacts/pdb_contacts.csv.gz",
    "Aggregated labels" => "data/derived/aggregated_labels/aggregated_labels.csv.gz",
    "Aggregated labels PDB log" => "data/derived/aggregated_labels/aggregated_labels_pdb_log.csv.gz",
    "Dataset entries (PDB mutations, script 21)" => "data/derived/aggregated_labels/dataset_entries.csv.gz",
    "DisProt -> BMRB mapping" => "data/derived/disprot_bmrb_mapping/disprot_bmrb_mapping.csv.gz",
    "Chemical shift labels" => "data/derived/chemical_shift_labels/chemical_shift_labels.csv.gz",
    "Chemical shift lists" => "data/derived/chemical_shift_labels/chemical_shift_lists.csv.gz",
    "Chemical shift free/bound comparisons" => "data/derived/chemical_shift_labels/chemical_shift_comparisons.csv.gz",
    "Dataset entries (PDB + NMR mutations, script 23)" => "data/derived/chemical_shift_labels/dataset_entries.csv.gz",
    "SLiM labels (ELM)" => "data/scratch/elm/slim_labels/slim_labels.csv.gz",
    "Final labels" => "data/derived/final_labels/final_labels.csv.gz",
    "Final label sources" => "data/derived/final_labels/final_labels_sources.csv.gz"
]

const BMRB_MAPPING_PATH = "data/derived/disprot_bmrb_mapping/disprot_bmrb_mapping.csv.gz"
const CS_LISTS_PATH = "data/derived/chemical_shift_labels/chemical_shift_lists.csv.gz"
const CS_COMPARISONS_PATH = "data/derived/chemical_shift_labels/chemical_shift_comparisons.csv.gz"
const CS_LABELS_PATH = "data/derived/chemical_shift_labels/chemical_shift_labels.csv.gz"
const STRUCTURE_QUALITY_PATH = "data/derived/structure_quality/structure_quality.csv.gz"
const QUALITY_REFERENCE_PATH = "data/derived/structure_quality/reference_intervals.csv.gz"
const AGGREGATED_PATH = "data/derived/aggregated_labels/aggregated_labels.csv.gz"
const PDB_LOG_PATH = "data/derived/aggregated_labels/aggregated_labels_pdb_log.csv.gz"
const SLIM_PATH = "data/scratch/elm/slim_labels/slim_labels.csv.gz"
const FINAL_PATH = "data/derived/final_labels/final_labels.csv.gz"
const FINAL_SOURCES_PATH = "data/derived/final_labels/final_labels_sources.csv.gz"
# Dataset entries: the file of script 23 (PDB + NMR mutations) when
# it exists, otherwise the one of script 21 (PDB mutations only).
const ENTRIES_PATHS = ["data/derived/chemical_shift_labels/dataset_entries.csv.gz",
    "data/derived/aggregated_labels/dataset_entries.csv.gz"]
# Criteria that can reject a comparison; field and spectrometer are information only.
const CS_CRITERIA = ["pH", "temperature", "ionic", "buffer", "solvent", "window"]
const CS_INFO_CRITERIA = ["field", "spectrometer"]

"Print the number of rows per value of the category columns present in `table`."
function show_category_counts(table::DataFrame)
    for column in CATEGORY_COLUMNS
        column in names(table) || continue
        counts = sort!(combine(groupby(table, column), nrow => :n), :n; rev = true)
        println("Rows per `", column, "`:")
        for row in eachrow(counts)
            value = coalesce(row[column], "missing")
            println("  ", rpad(value, 32), lpad(row.n, 8), "  (",
                round(100 * row.n / nrow(table); digits = 1), " %)")
        end
    end
end

"Print how many rows have at least one missing value, and missing counts per column."
function show_missing_summary(table::DataFrame)
    n_missing_per_row = [count(ismissing, row) for row in eachrow(table)]
    n_rows_with_missing = count(>(0), n_missing_per_row)
    println("Rows with at least one missing value: ", n_rows_with_missing, " / ",
        nrow(table), " (complete rows: ", nrow(table) - n_rows_with_missing, ")")
    columns_with_missing = [(name, count(ismissing, table[!, name]))
                            for name in names(table)]
    filter!(pair -> last(pair) > 0, columns_with_missing)
    if isempty(columns_with_missing)
        println("No missing value in any column.")
    else
        println("Missing values per column:")
        for (name, n) in columns_with_missing
            println("  ", rpad(name, 32), n)
        end
    end
    n_missing_per_row
end

"Print `label: n` lines with percentages of `total`."
function print_counts(pairs, total)
    for (label, n) in pairs
        println("  ", rpad(label, 46), lpad(n, 8),
            total > 0 ? "  ($(round(100 * n / total; digits = 1)) %)" : "")
    end
end

"""
Structures reviewed by 20_structure_quality.jl (B-factors of the low-resolution
X-ray structures, Q-scores of the low-resolution cryo-EM ones) and what the
review filters out: verdict per measure, distance of the discarded structures
to the tested bound, proteins that lose every structure, and the PDB entries
21_aggregated_labels.jl dropped for that reason.
"""
function show_structure_quality_summary()
    println("\n", "="^80, "\nStructure quality (B-factors and Q-scores)\n", "="^80)
    quality = read_text_csv(STRUCTURE_QUALITY_PATH)
    if quality === nothing
        println("No $(STRUCTURE_QUALITY_PATH): run 20_structure_quality.jl.")
        return
    end
    number(x) = (ismissing(x) || isempty(strip(string(x)))) ? NaN :
                something(tryparse(Float64, string(x)), NaN)
    digits3(x) = isnan(x) ? "NA" : string(round(x; digits = 3))

    println("Structures: ", nrow(quality), " (",
        length(unique(quality.protein_id)), " proteins)")
    println("\nQuality decision:")
    print_counts([decision => count(==(decision), quality.decision)
                  for decision in sort(unique(quality.decision))], nrow(quality))

    reference = read_text_csv(QUALITY_REFERENCE_PATH)
    if reference !== nothing
        println("\nReference intervals (central 90 % of the validated structures of",
            " the same method):")
        for row in eachrow(reference)
            println("  ", rpad(row.metric, 10), "n = ", lpad(row.n_reference, 6),
                "  median ", rpad(digits3(number(row.median)), 8),
                "  [p5 ", digits3(number(row.low)), ", p95 ",
                digits3(number(row.high)), "]  ",
                row.metric == "bfactor" ? "p95 tested (above = discarded)" :
                "p5 tested (below = discarded)")
        end
    end

    reviewed = quality[endswith.(quality.decision, "_review"), :]
    println("\nReviewed structures (at or above the resolution threshold): ",
        nrow(reviewed), " / ", nrow(quality))
    for metric in sort(unique(reviewed.metric))
        rows = reviewed[reviewed.metric .== metric, :]
        println("\n  ", metric, " (", nrow(rows), " structures, ",
            length(unique(rows.protein_id)), " proteins):")
        print_counts([verdict => count(==(verdict), rows.verdict)
                      for verdict in ("accepted", "discarded", "not_evaluable")],
            nrow(rows))
        println("  reason:")
        print_counts([reason => count(==(reason), rows.reason)
                      for reason in sort(unique(rows.reason))], nrow(rows))
        # Distance of the discarded structures to the bound they failed.
        discarded = rows[rows.verdict .== "discarded", :]
        bound = reference === nothing ? nothing :
                reference[reference.metric .== metric, :]
        if nrow(discarded) > 0 && bound !== nothing && nrow(bound) == 1
            limit = number(metric == "bfactor" ? bound.high[1] : bound.low[1])
            gaps = sort(filter(!isnan,
                [abs(number(z) - limit) for z in discarded.z_order]))
            isempty(gaps) || println("  distance to the bound (z): median ",
                digits3(gaps[(length(gaps) + 1) ÷ 2]), ", max ", digits3(last(gaps)))
            # Worst structures: the highest z for the B-factors, the lowest for
            # the Q-scores.
            worst = sort(discarded,
                order(:z_order; by = number, rev = metric == "bfactor"))
            println("  worst structures (protein, PDB, median z of the ordered residues):")
            for row in eachrow(first(worst, 10))
                println("    ", rpad(row.protein_id, 12), rpad(row.PDB, 6),
                    "z_order = ", rpad(digits3(number(row.z_order)), 9),
                    "n_order = ", rpad(coalesce(row.n_order, "NA"), 6),
                    coalesce(row.resolution, "NA"), " Å ", row.method_group)
            end
        end
    end

    discarded = reviewed[reviewed.verdict .== "discarded", :]
    if nrow(discarded) > 0
        accepted = Set(quality.protein_id[quality.verdict .== "accepted"])
        lost = setdiff(Set(discarded.protein_id), accepted)
        println("\nProteins with a discarded structure: ",
            length(unique(discarded.protein_id)),
            "; of which losing every structure: ", length(lost))
        isempty(lost) || println("  ", join(first(sort(collect(lost)), 10), ", "),
            length(lost) > 10 ? ", ..." : "")
    end

    # What 21_aggregated_labels.jl did with them.
    log = read_text_csv(PDB_LOG_PATH)
    if log !== nothing && "reason" in names(log)
        reasons = ["low_quality_bfactor", "low_quality_qscore", "quality_not_evaluable",
            "low_quality"]
        println("\nPDB log of 21_aggregated_labels.jl (", nrow(log), " rows):")
        print_counts([reason => count(==(reason), log.reason) for reason in reasons],
            nrow(log))
        dropped = log[in.(coalesce.(log.reason, ""), Ref(Set(reasons))), :]
        if nrow(dropped) > 0
            used = Set(log.protein_id[coalesce.(log.reason, "") .== "used"])
            println("Proteins with a PDB entry dropped by the quality review: ",
                length(unique(dropped.protein_id)),
                "; of which without any used PDB entry left: ",
                length(setdiff(Set(dropped.protein_id), used)))
        end
    end
end

"Free / bound shift lists from the BMRB mapping to the chemical-shift labels."
function show_nmr_summary()
    println("\n", "="^80, "\nNMR free / bound summary\n", "="^80)
    if isfile(BMRB_MAPPING_PATH)
        mapping = DataFrame(CSV.File(BMRB_MAPPING_PATH; types = String))
        listed = mapping[coalesce.(mapping.status, "") .== "ok", :]
        println("Shift lists at the start (BMRB mapping, status = ok): ", nrow(listed))
        print_counts(
            [string(coalesce(state, "missing")) => count(isequal(state), listed.state)
             for state in unique(listed.state)],
            nrow(listed))
    else
        println("BMRB mapping not found: ", BMRB_MAPPING_PATH)
    end
    if !isfile(CS_LISTS_PATH)
        println("Chemical shift lists not found: ", CS_LISTS_PATH)
        return
    end
    lists = DataFrame(CSV.File(CS_LISTS_PATH; types = String))
    for state in ("free", "bound")
        rows = lists[coalesce.(lists.state, "") .== state, :]
        n_used = count(==("true"), rows.used)
        println("\n", uppercase(state), " shift lists: ", nrow(rows), " at the start, ",
            n_used, state == "free" ? " used for disorder" :
                    " compared with a free state (pair used)")
        reasons = sort!(
            combine(groupby(rows[rows.used .!= "true", :], :reason), nrow => :n),
            :n; rev = true)
        nrow(reasons) == 0 || println("  set aside:")
        print_counts([row.reason => row.n for row in eachrow(reasons)], nrow(rows))
    end
    other = lists[.!in.(coalesce.(lists.state, ""), Ref(("free", "bound"))), :]
    nrow(other) == 0 || (println("\nOther shift lists (never used):");
        print_counts(
            [string(r.reason) => r.n
             for r in eachrow(combine(groupby(other, :reason), nrow => :n))],
            nrow(other)))

    isfile(CS_COMPARISONS_PATH) || return
    comparisons = DataFrame(CSV.File(CS_COMPARISONS_PATH; types = String))
    rejected = comparisons[comparisons.accepted .!= "true", :]
    println("\nBound x free comparisons: ", nrow(comparisons), " (accepted: ",
        nrow(comparisons) - nrow(rejected), ", rejected: ", nrow(rejected), ")")
    println("Rejected comparisons per criterion (one comparison can differ on several):")
    print_counts(
        ["different $(c)" => count(==("different"), rejected[!, c])
         for c in CS_CRITERIA if c in names(rejected)],
        nrow(rejected))
    println("Criteria not deposited (unknown) in all comparisons:")
    print_counts(
        ["unknown $(c)" => count(==("unknown"), comparisons[!, c])
         for c in CS_CRITERIA if c in names(comparisons)],
        nrow(comparisons))
    println("Information only (never used to accept or reject), all comparisons:")
    print_counts(
        vcat(
            ["different $(c)" => count(==("different"), comparisons[!, c])
             for c in CS_INFO_CRITERIA if c in names(comparisons)],
            ["unknown $(c)" => count(==("unknown"), comparisons[!, c])
             for c in CS_INFO_CRITERIA if c in names(comparisons)]),
        nrow(comparisons))
end

# ---------------------------------------------------------------------------
# Canonical / mutation entries
# ---------------------------------------------------------------------------

"Read a CSV with every column as text, or `nothing` when the file is missing."
read_text_csv(path) = isfile(path) ? DataFrame(CSV.File(path; types = String)) : nothing

const MUTATION = "mutation"

"""
`true` for an mutation (`state` column, or `entry_id` different
from `protein_id`).
"""
function is_mutation(row)
    "state" in names(parent(row)) ? coalesce(row.state, "") == MUTATION :
    coalesce(row.entry_id, row.protein_id) != row.protein_id
end

"Kind of the entry of a log row: canonical or mutations (from `entry_id`)."
function entry_kind(row)
    coalesce(row.entry_id, "") == row.protein_id ? "canonical" : "mutations"
end

"Number of mutations per protein, as a sorted `protein => n` vector."
function mutation_entries_per_protein(entries)
    mutants = entries[coalesce.(entries.state, "") .== MUTATION, :]
    counts = combine(groupby(mutants, [:protein_disprot_id, :protein_id]), nrow => :n,
        :details => (d -> join(d, " | ")) => :details)
    sort!(counts, [:n, :protein_id]; rev = [true, false])
end

"Print the distribution of `values` (`1, 2, …, last+`)."
function print_distribution(values, total; last = 5, unit = "")
    for k in 1:last
        n = k < last ? count(==(k), values) : count(>=(k), values)
        label = k < last ? "$(k)$(unit)" : "$(k)+$(unit)"
        print_counts([label => n], total)
    end
end

"`aa` of the entry at UniProt `position`: substituted residue, `-` if deleted."
function entry_residue(sequence, variants, position)
    for v in variants
        v.position == position || continue
        v.kind == :substitution && return v.observed
        v.kind == :deletion && return "-"
    end
    string(sequence[position])
end

"Format a label value (3 digits, `.` for NaN)."
fmt(x) = isnan(x) ? "." : string(round(x; digits = 2))

"Parsed vector of `column` for `entry_id` in `table` (`nothing` when absent)."
function entry_vector(table, entry_id, column)
    (table === nothing || !(column in names(table))) && return nothing
    index = findfirst(==(entry_id), coalesce.(table.entry_id, ""))
    index === nothing && return nothing
    value = table[index, column]
    ismissing(value) ? nothing : _parse_label_vector(value)
end

"Residue-level comparison of an mutation with its canonical entry."
function show_mutation_example(entry, canonical, tables)
    variants = _parse_variants(entry.details)
    labels = [parse(Int, c) for c in canonical.residue_labels]
    n = length(labels)
    positions = sort!(unique!(vcat([max(1, v.position - 3):min(n, v.position + 4)
                                    for v in variants]...)))
    println("\n", entry.protein_disprot_id, " / ", entry.entry_id, "   variants: ",
        entry.details)
    println("  entry sequence length ", length(entry.sequence), " (UniProt ",
        length(canonical.sequence), ")",
        any(v -> v.kind == :insertion, variants) ?
        "; insertions: " * join(
            ["after $(v.position): $(v.observed)"
             for v in variants if v.kind == :insertion], ", ") :
        "")
    tracks = [
        ("disorder", tables.final, "Label_aggregate_all_disorder"),
        ("NMR dis", tables.chemical_shift, "Label_chemical_shift_disorder"),
        ("binding", tables.final, "Label_aggregate_all_binding"),
        ("PDB bind", tables.aggregated, "Label_PDB_binding"),
        ("NMR bind", tables.chemical_shift, "Label_chemical_shift_binding"),
        ("SLiM", tables.slim, "Label_SLiM")]
    header = rpad("pos", 6) * rpad("UniProt", 8) * rpad("entry", 7) * rpad("DisProt", 8) *
             join([rpad(name * " can/mut", 18) for (name, _, _) in tracks])
    println("  ", header)
    canonical_vectors = [entry_vector(t, String(canonical.entry_id), c)
                         for (_, t, c) in tracks]
    mutant_vectors = [entry_vector(t, String(entry.entry_id), c) for (_, t, c) in tracks]
    for p in positions
        aa = entry_residue(canonical.sequence, variants, p)
        changed = aa != string(canonical.sequence[p])
        cells = [rpad(
                     (c === nothing ? "none" : fmt(c[p])) * " / " *
                     (m === nothing ? "none" : fmt(m[p])), 18)
                 for (c, m) in zip(canonical_vectors, mutant_vectors)]
        println("  ", rpad(p, 6), rpad(canonical.sequence[p], 8),
            rpad(aa * (changed ? " *" : ""), 7), rpad(labels[p], 8), join(cells))
    end
end

"Summary of the canonical / mutation entries along the pipeline."
function show_mutation_summary()
    println("\n", "="^80, "\nCanonical / mutation entries\n", "="^80)
    path = findfirst(isfile, ENTRIES_PATHS)
    if path === nothing
        println("Dataset entries not found: ", join(ENTRIES_PATHS, ", "))
        return
    end
    entries = read_text_csv(ENTRIES_PATHS[path])
    println("Dataset entries: ", ENTRIES_PATHS[path])
    canonical = entries[coalesce.(entries.state, "") .== "canonical", :]
    mutants = entries[coalesce.(entries.state, "") .== MUTATION, :]
    println("Entries: ", nrow(entries), " (canonical: ", nrow(canonical),
        ", mutation: ", nrow(mutants), ")")

    # Region of the variants (variant_region column).
    if nrow(mutants) > 0 && "variant_region" in names(mutants)
        println("\nRegion of the variants (variant_region):")
        print_counts(
            [region => count(==(region), coalesce.(mutants.variant_region, ""))
             for region in ("binding", "disorder", "order", "complete")], nrow(mutants))
    end

    # Proteins with mutations.
    per_protein = mutation_entries_per_protein(entries)
    n_proteins = length(unique(canonical.protein_id))
    println(
        "\nProteins with at least one mutation: ", nrow(per_protein), " / ",
        n_proteins, " (", round(100 * nrow(per_protein) / max(n_proteins, 1); digits = 1),
        " %)")
    if nrow(per_protein) > 0
        println("Mutations per protein (proteins with variants): mean ",
            round(mean(per_protein.n); digits = 2), ", median ", median(per_protein.n),
            ", max ", maximum(per_protein.n))
        println("Mean over all proteins: ", round(nrow(mutants) / max(n_proteins, 1);
            digits = 3))
        print_distribution(per_protein.n, nrow(per_protein); unit = " mutations")
        println("Proteins with the most mutations:")
        for row in first(eachrow(per_protein), 10)
            details = length(row.details) > 90 ? first(row.details, 87) * "..." :
                      row.details
            println("  ", rpad("$(row.protein_disprot_id) / $(row.protein_id)", 24),
                lpad(row.n, 4), "  ", details)
        end
    end

    # Variants of the mutations.
    if nrow(mutants) > 0
        variants = [_parse_variants(d) for d in mutants.details]
        all_variants = reduce(vcat, variants)
        n_variants = length.(variants)
        println(
            "\nVariants per mutation: mean ", round(mean(n_variants); digits = 2),
            ", median ", median(n_variants), ", max ", maximum(n_variants))
        print_distribution(n_variants, nrow(mutants); last = 4, unit = " variant(s)")
        println("Variants by kind (", length(all_variants), " in total):")
        print_counts(
            [
                "substitutions" => count(v -> v.kind == :substitution, all_variants),
                "  of which to X (modified / unknown residue)" =>
                    count(v -> v.kind == :substitution && v.observed == "X", all_variants),
                "deletions" => count(v -> v.kind == :deletion, all_variants),
                "insertions" => count(v -> v.kind == :insertion, all_variants)],
            length(all_variants))
        println("Mutations with an indel: ",
            count(vs -> any(v -> v.kind != :substitution, vs), variants))
        on_binding = 0
        for (row, vs) in zip(eachrow(mutants), variants)
            labels = row.residue_labels
            on_binding += count(
                v -> 1 <= v.position <= length(labels) &&
                     labels[v.position] == '2', vs)
        end
        println("Variants on a DisProt binding residue (label 2): ", on_binding, " / ",
            length(all_variants), " (others on the ± flank)")
    end

    # Origin of the mutations.
    aggregated = read_text_csv(AGGREGATED_PATH)
    chemical_shift = read_text_csv(CS_LABELS_PATH)
    mutation_ids(t) = t === nothing || !("state" in names(t)) ? Set{String}() :
                      Set(String.(t.entry_id[coalesce.(t.state, "") .== MUTATION]))
    pdb_ids, nmr_ids = mutation_ids(aggregated), mutation_ids(chemical_shift)
    println("\nOrigin of the mutations:")
    print_counts(
        [
            "PDB only (script 21)" => length(setdiff(pdb_ids, nmr_ids)),
            "NMR only (script 23)" => length(setdiff(nmr_ids, pdb_ids)),
            "PDB and NMR (same variants)" => length(intersect(pdb_ids, nmr_ids))],
        length(union(pdb_ids, nmr_ids)))

    # PDB entries used per entry type.
    pdb_log = read_text_csv(PDB_LOG_PATH)
    if pdb_log !== nothing && "entry_id" in names(pdb_log)
        kind(row) = ismissing(row.entry_id) ? "no entry (filtered)" : entry_kind(row)
        pdb_log.entry_kind = [kind(row) for row in eachrow(pdb_log)]
        println("\nPDB log: reason per entry type")
        counts = sort!(combine(groupby(pdb_log, [:entry_kind, :reason]), nrow => :n),
            [:entry_kind, order(:n; rev = true)])
        print_counts(["$(r.entry_kind): $(r.reason)" => r.n for r in eachrow(counts)],
            nrow(pdb_log))
        if aggregated !== nothing && "state" in names(aggregated)
            for state in ("canonical", MUTATION)
                n_pdb = parse.(Int, aggregated.n_pdb[coalesce.(aggregated.state, "") .== state])
                isempty(n_pdb) && continue
                println("PDB entries used per ", state, " entry: mean ",
                    round(mean(n_pdb); digits = 2), ", max ", maximum(n_pdb))
            end
        end
    end

    # NMR shift lists per entry type.
    lists = read_text_csv(CS_LISTS_PATH)
    if lists !== nothing && "entry_id" in names(lists)
        used = lists[coalesce.(lists.used, "") .== "true", :]
        println("\nNMR shift lists used, per entry type:")
        print_counts(
            ["$(kind) $(state)" => count(
                 r -> coalesce(r.state, "") == state && entry_kind(r) == kind,
                 eachrow(used))
             for kind in ("canonical", "mutations")
             for state in ("free", "bound")],
            nrow(used))
        if chemical_shift !== nothing && "state" in names(chemical_shift)
            for state in ("canonical", MUTATION)
                rows = chemical_shift[coalesce.(chemical_shift.state, "") .== state, :]
                println("Chemical shift labels, ", state, " entries: ", nrow(rows),
                    " (with a free/bound pair: ",
                    count(n -> parse(Int, n) > 0, rows.n_pairs), ")")
            end
        end
    end

    # Final labels of the mutations.
    final = read_text_csv(FINAL_PATH)
    sources = read_text_csv(FINAL_SOURCES_PATH)
    if sources !== nothing && "state" in names(sources)
        rows = sources[coalesce.(sources.state, "") .== MUTATION, :]
        println("\nFinal labels: ", nrow(rows),
            " mutations; source combinations:")
        combos = sort!(combine(groupby(rows, :sources), nrow => :n), :n; rev = true)
        print_counts([string(r.sources) => r.n for r in eachrow(combos)], nrow(rows))
    end

    # Residue-level examples: mutations with PDB or NMR labels first.
    nrow(mutants) == 0 && return
    tables = (final = final, aggregated = aggregated, chemical_shift = chemical_shift,
        slim = read_text_csv(SLIM_PATH))
    canonical_by_protein = Dict(String(r.protein_id) => r for r in eachrow(canonical))
    with_evidence = union(pdb_ids, nmr_ids)
    example_order = sortperm([(!(String(r.entry_id) in intersect(pdb_ids, nmr_ids)),
                                  !(String(r.entry_id) in with_evidence), String(r.entry_id))
                              for r in eachrow(mutants)])
    println("\nExamples (positions ± 3 around the variants; `*` = residue changed;",
        " values canonical / mutation, `.` = not covered, `none` = no row):")
    for index in first(example_order, N_ROWS)
        entry = mutants[index, :]
        haskey(canonical_by_protein, entry.protein_id) || continue
        show_mutation_example(entry, canonical_by_protein[entry.protein_id], tables)
    end
end

"Covered UniProt positions of an `observed_positions` value (`\"5-74;80-90\"`)."
function observed_set(value)
    ismissing(value) && return Int[]
    positions = Int[]
    for part in split(value, ";")
        bounds = parse.(Int, split(strip(part), "-"))
        append!(positions, first(bounds):last(bounds))
    end
    positions
end

"""
Summary of the mutations below the PDB/UniProt (or BMRB entity)
identity filter along the pipeline: the former "orthologue" constructs, now
mutations like the others, kept apart here because their identity
to the canonical sequence is the information that distinguishes them.
"""
function show_low_identity_summary()
    println("\n", "="^80,
        "\nMutations below the identity filter\n", "="^80)
    path = findfirst(isfile, ENTRIES_PATHS)
    if path === nothing
        println("Dataset entries not found: ", join(ENTRIES_PATHS, ", "))
        return
    end
    entries = read_text_csv(ENTRIES_PATHS[path])
    if !("identity_to_canonical" in names(entries))
        println("No identity_to_canonical column: dataset entries made before",
            " the mutations.")
        return
    end
    # Mutations whose identity to the canonical sequence is below
    # the filter of the pipeline (0.95): the constructs of another species or
    # of a distant isoform.
    parse_identity(x) = ismissing(x) || isempty(strip(string(x))) ? NaN :
                        parse(Float64, string(x))
    columns(row) = names(parent(row))
    is_low(row) = "identity_to_canonical" in columns(row) &&
                  coalesce(row.state, "") == MUTATION &&
                  parse_identity(row.identity_to_canonical) < MIN_IDENTITY
    low_identity_entries = entries[[is_low(r) for r in eachrow(entries)], :]
    canonical = entries[coalesce.(entries.state, "") .== "canonical", :]
    n_proteins = length(unique(canonical.protein_id))
    println("Mutations with an identity < ", MIN_IDENTITY, ": ",
        nrow(low_identity_entries), " / ",
        count(==(MUTATION), coalesce.(entries.state, "")), " mutations")

    if nrow(low_identity_entries) > 0
        per_protein = combine(
            groupby(low_identity_entries, [:protein_disprot_id, :protein_id]),
            nrow => :n)
        println("Proteins with at least one of them: ", nrow(per_protein), " / ",
            n_proteins, " (",
            round(100 * nrow(per_protein) / max(n_proteins, 1); digits = 1), " %)")
        print_distribution(per_protein.n, nrow(per_protein); last = 3,
            unit = " such entries")

        # Variants (substitutions vs UniProt) and covered positions.
        variants = [_parse_variants(coalesce(d, "")) for d in low_identity_entries.details]
        n_variants = length.(variants)
        observed = [observed_set(o) for o in low_identity_entries.observed_positions]
        n_observed = length.(observed)
        # Identity to the canonical sequence on the covered positions: the
        # `identity_to_canonical` column (recomputed for older files).
        identity = "identity_to_canonical" in names(low_identity_entries) ?
                   [parse(Float64, x) for x in low_identity_entries.identity_to_canonical] :
                   [(o - v) / max(o, 1) for (o, v) in zip(n_observed, n_variants)]
        println("\nSubstitutions per entry: mean ",
            round(mean(n_variants); digits = 2), ", median ", median(n_variants),
            ", max ", maximum(n_variants))
        println("Covered UniProt positions per entry: mean ",
            round(mean(n_observed); digits = 1), ", median ", median(n_observed))
        println("Identity to UniProt on the covered positions: mean ",
            round(mean(identity); digits = 3), ", min ",
            round(minimum(identity); digits = 3))
        print_counts(
            [
                "identity >= 0.95 (low identity from the rest of the construct)" =>
                    count(>=(0.95), identity),
                "0.80 <= identity < 0.95" => count(i -> 0.80 <= i < 0.95, identity),
                "0.50 <= identity < 0.80" => count(i -> 0.50 <= i < 0.80, identity),
                "identity < 0.50" => count(<(0.50), identity)],
            nrow(low_identity_entries))
        coverage = Float64[]
        n_binding_covered = Int[]
        on_binding = 0
        for (row, positions, vs) in zip(eachrow(low_identity_entries), observed, variants)
            labels = row.residue_labels
            binding = [p for p in eachindex(labels) if labels[p] == '2']
            covered = count(in(Set(positions)), binding)
            push!(n_binding_covered, covered)
            push!(coverage, isempty(binding) ? NaN : covered / length(binding))
            on_binding += count(
                v -> 1 <= v.position <= length(labels) &&
                     labels[v.position] == '2', vs)
        end
        println("DisProt binding residues (label 2) covered per entry: mean ",
            round(mean(n_binding_covered); digits = 1), "; fraction of the binding",
            " residues of the protein: mean ",
            round(mean(filter(!isnan, coverage)); digits = 2))
        println("Substitutions on a DisProt binding residue: ", on_binding, " / ",
            sum(n_variants))
    end

    # Origin: script 21 (PDB) / script 23 (NMR).
    aggregated = read_text_csv(AGGREGATED_PATH)
    chemical_shift = read_text_csv(CS_LABELS_PATH)
    low_ids(t) = t === nothing || !("identity_to_canonical" in names(t)) ?
                 Set{String}() :
                 Set(String.(t.entry_id[[is_low(r) for r in eachrow(t)]]))
    pdb_ids, nmr_ids = low_ids(aggregated), low_ids(chemical_shift)
    println("\nOrigin of these entries:")
    print_counts(
        [
            "PDB only (script 21)" => length(setdiff(pdb_ids, nmr_ids)),
            "NMR only (script 23)" => length(setdiff(nmr_ids, pdb_ids)),
            "PDB and NMR (exactly the same variants)" =>
                length(intersect(pdb_ids, nmr_ids))],
        length(union(pdb_ids, nmr_ids)))

    # Identity to the canonical sequence, per entry (lowest first).
    if nrow(low_identity_entries) > 0
        origin(id) = id in pdb_ids ? (id in nmr_ids ? "PDB+NMR" : "PDB") :
                     id in nmr_ids ? "NMR" : "?"
        table = DataFrame(protein_disprot_id = low_identity_entries.protein_disprot_id,
            entry_id = low_identity_entries.entry_id,
            origin = [origin(String(id)) for id in low_identity_entries.entry_id],
            n_covered = n_observed, n_variants = n_variants,
            identity_pct = round.(100 .* identity; digits = 1))
        println("
Identity to the canonical sequence per origin (%):")
        for group in groupby(table, :origin; sort = true)
            println("  ", rpad(first(group.origin), 10), lpad(nrow(group), 5),
                " entries: mean ", round(mean(group.identity_pct); digits = 1),
                ", median ", median(group.identity_pct),
                ", min ", minimum(group.identity_pct))
        end
        sort!(table, [:identity_pct, :entry_id])
        println("Entries with the lowest identity (identity_to_canonical",
            " column of the dataset entries; all entries in the CSV):")
        show(stdout, first(table, 2N_ROWS); allrows = true, summary = false,
            eltypes = false)
        println()
    end

    # Candidates below the identity filter and what became of them.
    pdb_log = read_text_csv(PDB_LOG_PATH)
    if pdb_log !== nothing && "entry_id" in names(pdb_log)
        rows = pdb_log[
            [occursin(r"mutations|low_identity", coalesce(r.reason, ""))
             for r in eachrow(pdb_log)], :]
        println("\nPDB log (low-identity candidates and what became of them):")
        counts = sort!(combine(groupby(rows, :reason), nrow => :n), :n; rev = true)
        print_counts([string(r.reason) => r.n for r in eachrow(counts)], nrow(rows))
    end
    lists = read_text_csv(CS_LISTS_PATH)
    if lists !== nothing && "entry_id" in names(lists)
        rows = lists[
            [occursin(r"mutations|low_entity_identity", coalesce(r.reason, ""))
             for r in eachrow(lists)], :]
        println("NMR shift lists (low-identity candidates):")
        counts = sort!(combine(groupby(rows, [:reason, :state]), nrow => :n), :n;
            rev = true)
        print_counts(["$(r.reason) ($(r.state))" => r.n for r in eachrow(counts)],
            nrow(rows))
        if chemical_shift !== nothing && "state" in names(chemical_shift)
            nmr = chemical_shift[[is_low(r) for r in eachrow(chemical_shift)], :]
            println("Chemical shift labels, low-identity entries: ", nrow(nmr),
                " (with a free/bound pair: ",
                count(n -> parse(Int, n) > 0, nmr.n_pairs), ")")
        end
    end

    # Final labels.
    final = read_text_csv(FINAL_PATH)
    sources = read_text_csv(FINAL_SOURCES_PATH)
    if sources !== nothing && "state" in names(sources)
        low_ids_all = union(pdb_ids, nmr_ids)
        rows = sources[[String(coalesce(r.entry_id, "")) in low_ids_all
                        for r in eachrow(sources)], :]
        println("\nFinal labels: ", nrow(rows),
            " low-identity entries; source combinations:")
        combos = sort!(combine(groupby(rows, :sources), nrow => :n), :n; rev = true)
        print_counts([string(r.sources) => r.n for r in eachrow(combos)], nrow(rows))
    end

    # Examples: PDB + NMR first, then NMR, then PDB; the first 4 substitutions.
    nrow(low_identity_entries) == 0 && return
    tables = (final = final, aggregated = aggregated, chemical_shift = chemical_shift,
        slim = read_text_csv(SLIM_PATH))
    canonical_by_protein = Dict(String(r.protein_id) => r for r in eachrow(canonical))
    example_order = sortperm([(!(String(r.entry_id) in intersect(pdb_ids, nmr_ids)),
                                  !(String(r.entry_id) in nmr_ids), String(r.entry_id))
                              for r in eachrow(low_identity_entries)])
    println("\nExamples (positions ± 3 around the first 4 substitutions; `*` = residue",
        " changed; values canonical / mutation, `.` = not covered):")
    for index in first(example_order, N_ROWS)
        entry = low_identity_entries[index, :]
        haskey(canonical_by_protein, entry.protein_id) || continue
        all_variants = split(coalesce(entry.details, ""), ";")
        println("\n", entry.entry_id, ": ", length(all_variants),
            " substitution(s), covered positions ", entry.observed_positions)
        shown = (protein_disprot_id = entry.protein_disprot_id,
            entry_id = entry.entry_id, sequence = entry.sequence,
            details = join(first(all_variants, 4), ";"))
        show_mutation_example(shown, canonical_by_protein[entry.protein_id], tables)
    end
end

for (name, path) in CSV_FILES
    println("\n", "="^80, "\n", name, "  (", path, ")\n", "="^80)
    if !isfile(path)
        println("File not found.")
        continue
    end
    # Every column read as text: keeps label strings such as "0000" intact.
    table = DataFrame(CSV.File(path; types = String))
    println(nrow(table), " rows × ", ncol(table), " columns")
    show_category_counts(table)
    n_missing_per_row = show_missing_summary(table)

    # Complete rows first (stable sort keeps file order among equals).
    order = sortperm(n_missing_per_row; alg = MergeSort)
    examples = table[order[1:min(N_ROWS, nrow(table))], :]
    n_complete = count(i -> n_missing_per_row[i] == 0, order[1:nrow(examples)])
    println("\nExample rows (", n_complete, " without missing value",
        n_complete < nrow(examples) ? ", then rows with the fewest missing values" : "",
        "):")
    show(stdout, examples; allcols = true, truncate = MAX_CELL_WIDTH)
    println()
end

"""
Disorder and binding labels are separate, in [0, 1]: list the `Label_*` columns
of each table with their range (no combined [0, 2] label must remain).
"""
function show_label_ranges()
    println(
        "\n", "="^80, "\nLabel columns (separate disorder / binding labels in [0, 1])\n",
        "="^80)
    for (name, path) in CSV_FILES
        table = read_text_csv(path)
        table === nothing && continue
        columns = filter(c -> startswith(c, "Label_"), names(table))
        isempty(columns) && continue
        println(name, ":")
        for column in columns
            values = Float64[]
            for cell in table[!, column]
                ismissing(cell) && continue
                append!(values, filter(!isnan, _parse_label_vector(cell)))
            end
            range = isempty(values) ? "no value" :
                    "min $(minimum(values)), max $(maximum(values))"
            flag = !isempty(values) && (minimum(values) < 0 || maximum(values) > 1) ?
                   "  <-- outside [0, 1]" : ""
            println("  ", rpad(column, 32), range, flag)
        end
    end
end

"""
Origin of the motif instances of the SLiM table (ELM, or MoMaP without an ELM
counterpart) and whether 24_slim_motifs.jl was given the MoMaP export: without
it the table holds ELM instances only, and a count of zero MoMaP instances
says nothing about MoMaP itself.
"""
function show_slim_sources(slim)
    "instances" in names(slim) || return
    # 24_slim_motifs.jl records the MoMaP parameters in the README beside its
    # CSV: no such line means it ran on ELM alone.
    readme = joinpath(dirname(SLIM_PATH), "README.md")
    momap_lines = isfile(readme) ?
                  [strip(line) for line in eachline(readme) if occursin("MoMaP", line)] :
                  String[]
    if isempty(momap_lines)
        println("MoMaP: NOT merged into this table. 24_slim_motifs.jl ran without",
            " --momap_path, or no file was found at that path, so the instances",
            " below come from ELM only. This says nothing about what MoMaP",
            " annotates: rerun script 24 with --momap_path <export .tdt> to merge it.")
    else
        println("MoMaP merged by 24_slim_motifs.jl (from its README):")
        for line in momap_lines
            println("  ", line)
        end
    end

    # Instances of each entry, by origin: a MoMaP instance without an ELM
    # counterpart is named MoMaP_<specificity_id>, the others keep their
    # ELMIdentifier (a MoMaP instance matching an ELM one is that ELM
    # instance, with the curated ELM boundaries).
    instances = [String(strip(motif))
                 for row in eachrow(slim)
                 if !ismissing(row.instances)
                 for motif in split(String(row.instances), ";"; keepempty = false)]
    is_momap(motif) = startswith(motif, "MoMaP_")
    n_momap = count(is_momap, instances)
    entries_with = count(
        row -> !ismissing(row.instances) && occursin("MoMaP_", String(row.instances)),
        eachrow(slim))
    classes = unique([first(split(motif, ":")) for motif in instances if is_momap(motif)])
    println("\nInstances kept, summed over the ", nrow(slim), " entries: ",
        length(instances), " (ELM: ", length(instances) - n_momap,
        "; MoMaP without an ELM counterpart: ", n_momap, " in ", length(classes),
        " classes, on ", entries_with, " entries)")
    if n_momap == 0 && !isempty(momap_lines)
        println("  No MoMaP-only instance in the table although MoMaP was merged:",
            " either every MoMaP instance of a dataset protein matched an ELM",
            " instance (within the window, ELM boundaries kept), or none lies",
            " entirely in a DisProt disordered region of a dataset protein.",
            " The log of script 24 gives the counts before these two filters.")
    end
    isempty(classes) || println("  MoMaP classes: ",
        join(first(sort(classes), 10), ", "), length(classes) > 10 ? ", ..." : "")
end

"""
SLiM instances searched on the sequence of each entry: instances of the protein
that mutations lose because their variants break the motif.
"""
function show_slim_variants()
    slim = read_text_csv(SLIM_PATH)
    (slim === nothing || !("instances_lost" in names(slim))) && return
    println("\n", "="^80, "\nSLiM instances: origin and variant sequences\n", "="^80)
    show_slim_sources(slim)
    println()
    for state in (MUTATION,)
        rows = slim[coalesce.(slim.state, "") .== state, :]
        lost = rows[.!ismissing.(rows.instances_lost), :]
        n_lost = sum(length(split(x, ";")) for x in lost.instances_lost; init = 0)
        println(
            rpad("$(state) entries", 20), nrow(rows), "; losing at least one instance: ",
            nrow(lost), " (", n_lost, " instances lost)")
        for row in first(eachrow(lost), N_ROWS)
            println("  ", rpad(row.entry_id, 28), rpad(coalesce(row.details, ""), 30),
                "lost: ", row.instances_lost)
        end
    end
end

show_structure_quality_summary()
show_nmr_summary()
show_mutation_summary()
show_low_identity_summary()
show_slim_variants()
show_label_ranges()
