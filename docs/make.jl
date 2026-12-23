using IDRBindingDataset
using Documenter

# Repository the site belongs to: the one running the GitHub Action (a fork or the
# main repository), diegozea/IDRBindingDataset.jl when built locally.
const GITHUB_REPO = get(ENV, "GITHUB_REPOSITORY", "diegozea/IDRBindingDataset.jl")
const REPO_URL = "https://github.com/" * GITHUB_REPO
const SITE_URL = "https://" * lowercase(first(split(GITHUB_REPO, "/"))) * ".github.io/" *
                 last(split(GITHUB_REPO, "/"))

# Dataset page, table index of the Manipulation page and copies of the CSV files
include("generate_data_pages.jl")
tables = generate_data_pages(; repo_url = REPO_URL, branch = "main")
copy_data_to_src(tables)

DocMeta.setdocmeta!(IDRBindingDataset, :DocTestSetup, :(using IDRBindingDataset); recursive = true)

makedocs(;
    modules = [IDRBindingDataset],
    authors = "Diego Javier Zea <diegozea@gmail.com> and Julie Liliane Daniel",
    repo = Remotes.GitHub(String.(split(GITHUB_REPO, "/"))...),
    sitename = "IDRBindingDataset.jl",
    warnonly = [:missing_docs],   # signale les docstrings absentes sans arrêter la construction
    format = Documenter.HTML(;
        canonical = SITE_URL,
        edit_link = "main",
        assets = ["assets/explorer.css", "assets/explorer.js"],
        size_threshold_ignore = ["api.md", "dataset.md"]
    ),
    pages = [
        "Home" => "index.md",
        "Dataset" => "dataset.md",
        "Manipulation" => "manipulation.md",
        "Workflows" => [
            "Raw Data Workflow" => "raw_data.md",
            "ELM Motif Workflow" => "elm_motifs.md"
        ],
        "API reference" => "api.md"
    ]
)

deploydocs(;
    repo = "github.com/" * GITHUB_REPO,
    devbranch = "docs_website",
    # The CSV files are copied in every build: keep a single commit on gh-pages
    # so that the branch does not grow with each deployment.
    forcepush = true
)
