# Builds the "Dataset" page and the table index of the "Manipulation" page from
# the CSV files of `data/dataset` and `data/derived` and their README files.
#
#   docs/src/dataset.md          : one section per table (path, rows, columns, provenance)
#   docs/src/assets/tables.json  : the same information for the explorer
#   docs/src/data/               : copies of the tables, served with the site
#
# Called by docs/make.jl before makedocs; both outputs are generated, not edited.

using CodecZlib

const REPO_ROOT = normpath(joinpath(@__DIR__, ".."))
const DATA_FOLDERS = ["data/dataset", "data/derived"]

# Folder (relative to data/derived) -> evidence source shown in the explorer
const SOURCE_OF_FOLDER = Dict(
    "uniprot_binding_sites" => "UniProt",
    "disprot_pdb_mapping" => "PDB",
    "pdb" => "PDB",
    "pdb_contacts" => "PDB",
    "structure_quality" => "PDB",
    "aggregated_labels" => "PDB",
    "disprot_bmrb_mapping" => "BMRB",
    "chemical_shift_labels" => "BMRB",
    "elm" => "ELM",
    "final_labels" => "Final labels",
    "comparison" => "Final labels",
    "clustering" => "Dataset",
    "fixed" => "Dataset",
)

# Script of the folders whose README does not name it
const SCRIPT_OF_FOLDER = Dict(
    "pdb" => "scripts/08_pdb_release_dates.jl",
    "clustering" => "scripts/09_clustering.jl",
    "fixed" => "scripts/10_fixed_labels.jl",
)

# Columns that no README describes in a "Columns" or "Data Dictionary" section
const EXTRA_DESCRIPTIONS = Dict(
    "global_representative_id" => "representative protein of the global cluster (DIAMOND, identity >= 30 % and mutual coverage >= 80 %)",
    "local_representative_id" => "representative protein of the local cluster (identity >= 80 % on ungapped alignments of >= 10 residues)",
    "final_cluster_id" => "final cluster: transitive closure of the global and local clusters; splits are assigned per final cluster",
    "protein_has_idr_binding_annotation" => "`true` when DisProt annotates at least one disordered binding residue (label `2`)",
    "protein_oldest_pdb_release_date" => "release date of the oldest PDB entry mapped to the protein (empty without PDB entry)",
    "protein_has_pdb_structure" => "`true` when at least one PDB entry is mapped to the protein (SIFTS)",
    "protein_has_missing_pdb_release_date" => "`true` when a mapped PDB entry has no release date (the cluster is then assigned to training)",
    "protein_in_caid2" => "`true` when the protein is in the CAID-2 binding reference set",
    "protein_in_caid3" => "`true` when the protein is in the CAID-3 binding reference set",
    "protein_in_af2_training_set" => "`true` when a PDB entry of the protein was released on or before the AlphaFold 2 training cutoff (2018-04-30)",
    "cluster_in_af2_training_set" => "`true` when a protein of the final cluster is in the AlphaFold 2 training set",
    "cluster_in_caid2" => "`true` when a protein of the final cluster is in CAID-2",
    "cluster_in_caid3" => "`true` when a protein of the final cluster is in CAID-3",
    "cluster_fixed_dataset_label" => "fixed label of the cluster: `training`, `caid` or `missing` (see `data/derived/fixed/README.md`)",
    "position" => "residue position on the UniProt numbering",
    "residue" => "amino acid at this position",
    "disprot_label" => "DisProt label of the residue: `0` ordered, `1` disordered, `2` disordered binding",
    "disorder" => "aggregated disorder label `d` of the residue, in `[0, 1]`",
    "binding" => "aggregated binding label `b` of the residue, in `[0, 1]`; empty where `d = 0`",
    "acc" => "UniProt accession",
    "pdb" => "PDB entry mapped to the accession",
    "pdb_release_date" => "initial release date of the PDB entry (RCSB)",
    "pdb_lookup_classification" => "result of the RCSB lookup: `current`, `obsolete` or `invalid_or_not_found`",
    "rcsb_http_status" => "HTTP status of the RCSB request",
    "rcsb_status" => "status of the entry at the RCSB (e.g. `REMOVED`)",
    "rcsb_status_code" => "status code of the entry at the RCSB (e.g. `OBS`)",
    "replacement_pdb" => "entry that supersedes an obsolete PDB entry",
    "method_group" => "group of methods the structure is compared within: `xray`, `em`, `nmr` or `other`",
    "n_reference" => "validated structures with a median, used as reference",
    "median" => "median of the reference structures",
    "low" => "p5 of the reference structures (lower bound of the central 90 %)",
    "high" => "p95 of the reference structures (upper bound of the central 90 %)",
    "used" => "`true` when the row was used to build the labels",
    "duplicate_of" => "kept PDB entry with exactly the same contacts on DisProt binding residues",
)

# Columns whose meaning depends on the file
const EXTRA_FILE_DESCRIPTIONS = Dict(
    ("chemical_shift_comparisons.csv.gz", c) => "comparison of the two samples on this criterion: `same`, `different` or `unknown`"
    for c in ("pH", "temperature", "ionic", "buffer", "solvent", "window"))
for c in ("field", "spectrometer")
    EXTRA_FILE_DESCRIPTIONS[("chemical_shift_comparisons.csv.gz", c)] =
        "`same`, `different` or `unknown`, for information only (never used to accept or select a comparison)"
end
merge!(EXTRA_FILE_DESCRIPTIONS, Dict(
    ("chemical_shift_comparisons.csv.gz", "bound_bmrb_id") => "BMRB entry of the bound-state list",
    ("chemical_shift_comparisons.csv.gz", "bound_shift_list_id") => "shift list of the bound state",
    ("chemical_shift_comparisons.csv.gz", "free_bmrb_id") => "BMRB entry of the free-state list",
    ("chemical_shift_comparisons.csv.gz", "free_shift_list_id") => "shift list of the free state",
    ("chemical_shift_comparisons.csv.gz", "free_buffer") => "buffering species of the free sample",
    ("chemical_shift_comparisons.csv.gz", "bound_buffer") => "buffering species of the bound sample",
    ("chemical_shift_comparisons.csv.gz", "accepted") => "`true` when no required criterion differs",
    ("chemical_shift_comparisons.csv.gz", "selected") => "`true` when the pair is used for the binding label",
    ("chemical_shift_comparisons.csv.gz", "n_common") => "residues observed in both lists (selected pairs)",
    ("chemical_shift_comparisons.csv.gz", "n_binding") => "residues called binding by the pair (selected pairs)",
    ("chemical_shift_comparisons.csv.gz", "csp_threshold_disorder") => "CSP threshold used on disordered residues",
    ("chemical_shift_comparisons.csv.gz", "csp_threshold_order") => "CSP threshold used on ordered residues",
    ("chemical_shift_lists.csv.gz", "n_residues") => "residues of the list that could be evaluated",
    ("chemical_shift_lists.csv.gz", "disorder_method") => "how disorder was called: `secondary_shifts` or `hn_window`",
    ("chemical_shift_lists.csv.gz", "n_binding") => "residues called binding (bound lists used in a pair)",
))

const SOURCE_ORDER = ["Dataset", "Final labels", "UniProt", "PDB", "BMRB", "ELM", "Other"]

source_of(relpath) = begin
    parts = splitpath(dirname(relpath))
    parts[2] == "dataset" ? "Dataset" : get(SOURCE_OF_FOLDER, parts[end], "Other")
end

# ---------------------------------------------------------------- README parsing

"""
Bullets of the column sections of a README, as (key, description) pairs.
Accepted forms: "- `col`: text", "- `a / b`: text", "- `(file.csv.gz) col`: text",
with continuation lines indented.
"""
function readme_bullets(path)
    bullets = Tuple{String,String}[]
    in_section = false
    current = nothing
    for line in eachline(path)
        if startswith(line, "#")
            in_section = occursin(r"^##+\s+(Columns|Data Dictionary)"i, line)
            current = nothing
            continue
        end
        in_section || continue
        m = match(r"^\s*-\s+`([^`]+)`\s*:\s*(.*)$", line)
        if m !== nothing
            push!(bullets, (m[1], m[2]))
            current = length(bullets)
        elseif current !== nothing && startswith(line, "  ") && !isempty(strip(line))
            k, v = bullets[current]
            bullets[current] = (k, v * " " * strip(line))
        else
            current = nothing
        end
    end
    bullets
end

readme_field(path, pattern) = begin
    for line in eachline(path)
        m = match(pattern, line)
        m === nothing || return String(m[1])
    end
    nothing
end

readme_title(path) = begin
    for line in eachline(path)
        startswith(line, "# ") && return strip(line[3:end])
    end
    nothing
end

"""
Descriptions found in the README files of a folder:
`file` (description of a whole file), `col` (column -> text, any file of the folder)
and `filecol` ((file, column) -> text).
"""
function folder_docs(folder)
    docs = (file = Dict{String,String}(), col = Dict{String,String}(),
        filecol = Dict{Tuple{String,String},String}(),
        owncol = Dict{Tuple{String,String},String}(),   # (file, col) from the README writing the file
        script = Dict{String,String}(), title = Dict{String,String}())
    isdir(folder) || return docs
    readmes = sort(filter(f -> endswith(f, ".md"), readdir(folder; join = true)))
    for readme in readmes
        script = something(readme_field(readme, r"Generated by:\s*`([^`]+)`"),
            readme_field(readme, r"^\s*julia\s+(scripts/\S+\.jl)\s*$"), "")
        title = something(readme_title(readme), "")
        outputs = String[]   # files this README declares in its Outputs / Artifacts
        in_outputs = false
        for line in eachline(readme)
            if startswith(line, "#")
                in_outputs = occursin(r"^##+\s+(Outputs?|Artifacts?|Columns)"i, line)
                continue
            end
            in_outputs || continue
            for m in eachmatch(r"([A-Za-z0-9_]+\.csv\.gz)", line)
                push!(outputs, m[1])
            end
        end
        outputs = unique(outputs)
        for f in outputs
            isempty(script) || get!(docs.script, f, script)
            isempty(title) || get!(docs.title, f, title)
        end
        for (key, text) in readme_bullets(readme)
            m = match(r"^\((\S+\.csv\.gz)\)\s+(.+)$", key)
            if m !== nothing
                docs.filecol[(m[1], m[2])] = text
            elseif endswith(key, ".csv.gz")
                get!(docs.file, basename(key), text)
            else
                for col in strip.(split(key, "/"))
                    get!(docs.col, col, text)
                    for f in outputs
                        get!(docs.owncol, (f, col), text)
                    end
                end
            end
        end
    end
    docs
end

# ---------------------------------------------------------------- CSV scanning

function csv_summary(path)
    open(GzipDecompressorStream, path) do io
        header = ""
        rows = 0
        for line in eachline(io)
            if isempty(header)
                startswith(line, "#") && continue
                header = line
            else
                rows += !isempty(line)
            end
        end
        cols = [strip(c, ['"', ' ', '\ufeff']) for c in split(header, ",")]
        (columns = String.(cols), rows = rows)
    end
end

human_size(bytes) = bytes < 1024^2 ? string(round(Int, bytes / 1024), " kB") :
                    string(round(bytes / 1024^2; digits = 1), " MB")

json_string(s) = "\"" * replace(String(s), "\\" => "\\\\", "\"" => "\\\"", "\n" => " ",
    "\r" => " ", "\t" => " ") * "\""

# ---------------------------------------------------------------- main

function collect_tables()
    tables = []
    for top in DATA_FOLDERS
        root = joinpath(REPO_ROOT, top)
        isdir(root) || continue
        for (dir, _, files) in walkdir(root)
            csvs = sort(filter(f -> endswith(f, ".csv.gz"), files))
            isempty(csvs) && continue
            docs = folder_docs(dir)
            for f in csvs
                full = joinpath(dir, f)
                rel = relpath(full, REPO_ROOT)
                summary = csv_summary(full)
                columns = [(name = c,
                    description = get(docs.filecol, (f, c), get(EXTRA_FILE_DESCRIPTIONS, (f, c),
                        get(docs.owncol, (f, c), get(docs.col, c, "")))))
                           for c in summary.columns]
                push!(tables, (
                    path = replace(rel, '\\' => '/'),
                    name = replace(f, ".csv.gz" => ""),
                    group = top == "data/dataset" ? "dataset" : "derived",
                    source = source_of(rel),
                    title = get(docs.title, f, ""),
                    description = get(docs.file, f, ""),
                    script = get(docs.script, f, get(SCRIPT_OF_FOLDER, basename(dir), "")),
                    rows = summary.rows,
                    bytes = filesize(full),
                    columns = columns,
                ))
            end
        end
    end
    # Tables sharing a file name are named after their folder too
    for (i, t) in enumerate(tables)
        if count(u -> u.name == t.name, tables) > 1
            tables[i] = merge(t, (name = basename(dirname(t.path)) * "/" * t.name,))
        end
    end
    # Columns left without a description borrow one from another table
    known = copy(EXTRA_DESCRIPTIONS)
    for t in tables, c in t.columns
        isempty(c.description) || get!(known, c.name, c.description)
    end
    map(tables) do t
        merge(t, (columns = [(name = c.name,
            description = isempty(c.description) ? get(known, c.name, "") : c.description)
                             for c in t.columns],))
    end
end

function write_json(path, tables)
    open(path, "w") do io
        println(io, "[")
        for (i, t) in enumerate(tables)
            cols = join(["{\"name\":$(json_string(c.name)),\"description\":$(json_string(c.description))}"
                         for c in t.columns], ",")
            print(io, "{\"path\":$(json_string(t.path)),\"name\":$(json_string(t.name)),",
                "\"group\":$(json_string(t.group)),\"source\":$(json_string(t.source)),",
                "\"title\":$(json_string(t.title)),\"description\":$(json_string(t.description)),",
                "\"script\":$(json_string(t.script)),\"rows\":$(t.rows),\"bytes\":$(t.bytes),",
                "\"columns\":[$cols]}")
            println(io, i < length(tables) ? "," : "")
        end
        println(io, "]")
    end
end

md_cell(s) = isempty(s) ? "—" : replace(s, "|" => "\\|", "\n" => " ")

function write_markdown(path, tables, repo_url, branch)
    open(path, "w") do io
        println(io, """
        # Dataset

        Every table of the dataset is a gzip-compressed CSV file stored in the repository.
        The files under `data/dataset` are the final dataset; the files under
        `data/derived` are the intermediate tables of the pipeline, kept for provenance.
        All tables share the keys `protein_id` (UniProt accession) and, for most of them,
        `protein_disprot_id` (DisProt identifier); the entry-level tables add `entry_id`
        (`<protein_id>` for the canonical sequence, `<protein_id>_mutation_<n>` for a
        mutated construct).

        Each table below links to the file on this site (**download**) and to its folder
        on GitHub, where a `README.md` documents how it was generated. To combine
        several tables, filter them and download the result, use the
        [Manipulation](manipulation.md) page.

        This page is generated from the files and their README files by
        `docs/generate_data_pages.jl` when the documentation is built.

        ```@contents
        Pages = ["dataset.md"]
        Depth = 2:3
        ```
        """)
        for (group, heading) in [("dataset", "Final dataset (`data/dataset`)"),
            ("derived", "Derived tables (`data/derived`)")]
            println(io, "## ", heading, "\n")
            for t in filter(t -> t.group == group, tables)
                println(io, "### `", basename(t.path), "`\n")
                isempty(t.title) || println(io, "*", t.title, "*\n")
                isempty(t.description) || println(io, t.description, "\n")
                folder = dirname(t.path)
                println(io, "- **Path:** `", t.path, "` — [download](data/",
                    replace(t.path, r"^data/" => ""), ") · [folder on GitHub](",
                    repo_url, "/tree/", branch, "/", folder, ")")
                println(io, "- **Size:** ", string(t.rows), " rows, ",
                    length(t.columns), " columns, ", human_size(t.bytes), " compressed")
                println(io, "- **Evidence source:** ", t.source)
                isempty(t.script) || println(io, "- **Generated by:** `", t.script, "`")
                println(io, "\n| Column | Description |\n|:--|:--|")
                for c in t.columns
                    println(io, "| `", c.name, "` | ", md_cell(c.description), " |")
                end
                println(io)
            end
        end
    end
end

function generate_data_pages(; repo_url, branch = "main")
    tables = collect_tables()
    sort!(tables; by = t -> (t.group != "dataset",
        something(findfirst(==(t.source), SOURCE_ORDER), length(SOURCE_ORDER) + 1), t.path))
    mkpath(joinpath(@__DIR__, "src", "assets"))
    write_json(joinpath(@__DIR__, "src", "assets", "tables.json"), tables)
    write_markdown(joinpath(@__DIR__, "src", "dataset.md"), tables, repo_url, branch)
    @info "Dataset page generated" tables = length(tables)
    tables
end

"""
Copies the tables into `docs/src/data` (ignored by git): Documenter copies them to the
built site, where the download links and the Manipulation page read them.
"""
function copy_data_to_src(tables)
    rm(joinpath(@__DIR__, "src", "data"); force = true, recursive = true)
    for t in tables
        target = joinpath(@__DIR__, "src", "data", replace(t.path, r"^data/" => ""))
        mkpath(dirname(target))
        cp(joinpath(REPO_ROOT, t.path), target; force = true)
    end
end
