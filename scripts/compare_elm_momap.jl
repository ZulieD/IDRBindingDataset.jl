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
#
# compare_elm_momap.jl — comparaison ELM / MoMaP et masque de specificite par residu.
#
# Sans dependance : Base uniquement.
#
#   julia compare_elm_momap.jl --momap momap_instances.tsv \
#        [--elm elm_instances.tsv] [--tol 1] [--out comparison]
#
# Q1  bornes : les instances que MoMaP attribue a ELM ont-elles les memes bornes ?
# Q2  apport net de MoMaP (instances, proteines, classes, residus)
# Q3  union ou deux entrees -> comptage residu par residu
# Q4  positions joker du consensus (KxxKxxx) et residus X
#
# Sorties dans --out :
#   momap_specificity.tsv     une ligne par instance : coeur, padding, masque
#   momap_residue_labels.tsv  format long, une ligne par residu, avec un poids
#   boundary_mismatch.tsv     instances ELM dont les bornes different (si --elm)
#   summary.json
#

const AA = collect("ACDEFGHIKLMNPQRSTVWY")
const HASH_ACC = r"^[0-9a-f]{32}$"

# ---------------------------------------------------------------- lecture ---

strip_quotes(s::AbstractString) =
    (length(s) >= 2 && first(s) == '"' && last(s) == '"') ? String(s[2:end-1]) : String(s)

"""
    read_table(path; header_prefix) -> Vector{Dict{String,String}}

Lit un TSV en sautant les lignes de commentaire qui precedent l'en-tete.
`header_prefix` identifie la ligne de colonnes.
"""
function read_table(path::AbstractString; header_prefix::AbstractString)
    lines = readlines(path)
    hi = findfirst(l -> startswith(l, header_prefix), lines)
    hi === nothing && error("ligne d'en-tete commencant par '$header_prefix' introuvable dans $path")
    hdr = String.(strip_quotes.(split(lines[hi], '\t')))
    rows = Vector{Dict{String,String}}()
    for l in @view lines[hi+1:end]
        isempty(strip(l)) && continue
        startswith(l, '#') && continue
        f = String.(strip_quotes.(split(l, '\t')))
        length(f) < length(hdr) && append!(f, fill("", length(hdr) - length(f)))
        push!(rows, Dict(hdr[i] => f[i] for i in eachindex(hdr)))
    end
    return rows
end

read_momap(path) = read_table(path; header_prefix = "instance_id\t")

"""
    read_elm(path) -> Vector{Dict{String,String}}

Normalise les noms de colonnes d'ELM (l'export officiel et les miroirs type
DisCanVis ne nomment pas l'accession de la meme facon).
"""
function read_elm(path::AbstractString)
    lines = readlines(path)
    hi = findfirst(l -> occursin("ELMIdentifier", l), lines)
    hi === nothing && error("colonne ELMIdentifier introuvable dans $path")
    rows = read_table(path; header_prefix = String(split(lines[hi], '\t')[1]))
    alias = Dict("Accession" => "elm_acc", "ELM_Accession" => "elm_acc",
                 "ELMIdentifier" => "elm_class", "ELMType" => "elm_type",
                 "Primary_Acc" => "acc", "Start" => "start", "End" => "end",
                 "References" => "refs", "Methods" => "methods",
                 "InstanceLogic" => "logic", "Organism" => "organism", "PDB" => "pdb")
    out = Vector{Dict{String,String}}()
    for r in rows
        d = Dict{String,String}()
        for (k, v) in r
            d[get(alias, k, k)] = v
        end
        if !haskey(d, "acc") || isempty(d["acc"])
            raw = get(d, "Accessions", get(d, "Protein ID", ""))
            d["acc"] = isempty(raw) ? "" : String(first(split(raw)))
        end
        d["acc"] = String(first(split(d["acc"], '-')))   # retire le suffixe isoforme
        push!(out, d)
    end
    return out
end

intor(s, default = 0) = (v = tryparse(Int, strip(s)); v === nothing ? default : v)

# ------------------------------------------------------- masque par position ---

const RXCACHE = Dict{String,Union{Regex,Nothing}}()

function getrx(pat::AbstractString)
    key = String(pat)
    get!(RXCACHE, key) do
        try
            Regex(key)
        catch
            nothing
        end
    end
end

"""
    specificity(seq, consensus)

Localise le consensus dans `seq`, puis determine pour chaque position du coeur
l'ensemble des acides amines qui preservent l'appariement au meme endroit et
sur la meme longueur.

Le sondage par substitution est volontairement agnostique a la syntaxe du
consensus : il traite correctement les jokers `.`, les classes negatives
`[^P]`, les quantificateurs `{0,2}` et les alternations `(..WG.)|(.GW..)`,
qu'un parseur de regex ecrit a la main alignerait mal.

Rend `nothing` si le consensus est invalide ou ne s'apparie pas.
"""
function specificity(seq::AbstractString, consensus::AbstractString)
    (isempty(seq) || isempty(consensus) || !isascii(seq)) && return nothing
    rx = getrx(consensus)
    rx === nothing && return nothing
    m = match(rx, seq)
    m === nothing && return nothing
    a = m.offset
    len = length(m.match)
    len == 0 && return nothing
    buf = collect(seq)
    allowed = Vector{Set{Char}}(undef, len)
    for k in 1:len
        i = a + k - 1
        orig = buf[i]
        ok = Set{Char}()
        for aa in AA
            buf[i] = aa
            m2 = match(rx, String(buf))
            if m2 !== nothing && m2.offset == a && length(m2.match) == len
                push!(ok, aa)
            end
        end
        buf[i] = orig
        allowed[k] = ok
    end
    return (core_start = a, core_len = len, allowed = allowed)
end

poskind(n::Int) = n <= 1 ? :fixe : n <= 8 ? :determinant : n <= 19 ? :faible : :joker
kindchar(k::Symbol) = k === :fixe ? 'F' : k === :determinant ? 'D' : k === :faible ? '-' : 'x'

maskstring(allowed) = String([kindchar(poskind(length(s))) for s in allowed])

"Contenu informationnel normalise dans [0, 1] : 1 = position fixe, 0 = joker."
function infocontent(n::Int)
    n <= 0 && return 0.0
    return clamp(log2(20 / n) / log2(20), 0.0, 1.0)
end

# ------------------------------------------------------------- utilitaires ---

residues(s::Int, e::Int) = Set(s:e)

function jaccard(a::Set{Int}, b::Set{Int})
    u = length(union(a, b))
    return u == 0 ? 0.0 : length(intersect(a, b)) / u
end

median_of(v) = isempty(v) ? NaN : (s = sort(collect(v)); n = length(s);
    isodd(n) ? float(s[(n + 1) ÷ 2]) : (s[n ÷ 2] + s[n ÷ 2 + 1]) / 2)

usable(r) = occursin("true positive", r["curator_assessment_logic"]) &&
            occursin("certain", r["curator_assessment_reliability"]) &&
            r["motif_species_scientific"] != "Synthetic" &&
            match(HASH_ACC, r["motif_protein_uniprot_accession"]) === nothing

function write_tsv(path, header, rows)
    open(path, "w") do io
        println(io, join(header, '\t'))
        for r in rows
            println(io, join(r, '\t'))
        end
    end
end

function write_json(path, d)
    open(path, "w") do io
        println(io, "{")
        ks = collect(keys(d))
        for (i, k) in enumerate(ks)
            v = d[k]
            s = v isa AbstractString ? "\"$v\"" : (v isa AbstractFloat ? string(round(v, digits = 4)) : string(v))
            println(io, "  \"$k\": $s", i == length(ks) ? "" : ",")
        end
        println(io, "}")
    end
end

# ------------------------------------------------------------------- Q1-Q4 ---

"""
    boundary_comparison(elm, momap; tol)

Apparie chaque instance ELM a l'instance MoMaP la plus recouvrante sur la meme
proteine, parmi celles qui citent ELM comme source.
"""
function boundary_comparison(elm, momap; tol::Int = 0)
    idx = Dict{String,Vector{Dict{String,String}}}()
    for m in momap
        occursin("ELM", m["sources"]) || continue
        push!(get!(idx, m["motif_protein_uniprot_accession"], Dict{String,String}[]), m)
    end
    exact = Vector{Any}(); within = Vector{Any}(); shifted = Vector{Any}(); unmatched = 0
    for e in elm
        cands = get(idx, e["acc"], Dict{String,String}[])
        es, ee = intor(e["start"], -1), intor(e["end"], -2)
        es > ee && continue
        re_ = residues(es, ee)
        best = nothing; bestj = 0.0
        for m in cands
            ms, me = intor(m["motif_start_residue_number"]), intor(m["motif_end_residue_number"])
            ms > me && continue
            j = jaccard(re_, residues(ms, me))
            if j > bestj
                best, bestj = m, j
            end
        end
        if best === nothing || bestj == 0.0
            unmatched += 1
            continue
        end
        ds = intor(best["motif_start_residue_number"]) - es
        de = intor(best["motif_end_residue_number"]) - ee
        rec = (elm = e, momap = best, ds = ds, de = de, j = bestj)
        if ds == 0 && de == 0
            push!(exact, rec)
        elseif abs(ds) <= tol && abs(de) <= tol
            push!(within, rec)
        else
            push!(shifted, rec)
        end
    end
    return exact, within, shifted, unmatched
end

# --------------------------------------------------------------------- main ---

function parseargs(args)
    opts = Dict("elm" => "", "momap" => "", "tol" => "0",
                "logic" => "true positive", "out" => "comparison")
    i = 1
    while i <= length(args)
        a = args[i]
        startswith(a, "--") || error("argument inattendu : $a")
        k = a[3:end]
        if occursin('=', k)
            kk, vv = split(k, '=', limit = 2)
            haskey(opts, String(kk)) || error("option inconnue : --$kk")
            opts[String(kk)] = String(vv); i += 1
        else
            haskey(opts, k) || error("option inconnue : --$k")
            i + 1 <= length(args) || error("valeur manquante pour --$k")
            opts[k] = args[i+1]; i += 2
        end
    end
    isempty(opts["momap"]) && error("--momap est obligatoire")
    return opts
end

function main(args = ARGS)
    opts = parseargs(args)
    outdir = opts["out"]; mkpath(outdir)
    tol = intor(opts["tol"])

    momap = read_momap(opts["momap"])
    nelmsrc = count(r -> occursin("ELM", r["sources"]), momap)
    println("MoMaP : $(length(momap)) instances, $nelmsrc citant ELM")

    # ---------------- Q4 + masques ----------------
    spec_rows = Vector{Vector{String}}()
    res_rows  = Vector{Vector{String}}()
    nmatched = 0; nfailed = 0
    padn = Int[]; padc = Int[]
    kindcount = Dict(:fixe => 0, :determinant => 0, :faible => 0, :joker => 0)

    for r in momap
        seq  = r["motif_sequence"]
        cons = r["specificity_consensus"]
        rs   = intor(r["motif_start_residue_number"])
        sp   = specificity(seq, cons)
        if sp === nothing
            nfailed += 1
            push!(spec_rows, [r["instance_id"], r["motif_protein_uniprot_accession"],
                              r["specificity_id"], string(rs), r["motif_end_residue_number"],
                              "", "", "", "", "", "0", "0", "0", "false", r["sources"]])
            continue
        end
        nmatched += 1
        cs = rs + sp.core_start - 1
        ce = cs + sp.core_len - 1
        pn = sp.core_start - 1
        pc = length(seq) - (sp.core_start + sp.core_len - 1)
        push!(padn, pn); push!(padc, pc)
        kinds = [poskind(length(s)) for s in sp.allowed]
        for k in kinds
            kindcount[k] += 1
        end
        push!(spec_rows, [r["instance_id"], r["motif_protein_uniprot_accession"],
                          r["specificity_id"], string(rs), r["motif_end_residue_number"],
                          string(cs), string(ce), string(pn), string(pc),
                          maskstring(sp.allowed), string(length(kinds)),
                          string(count(k -> k === :fixe || k === :determinant, kinds)),
                          string(count(==(:joker), kinds)), "true", r["sources"]])
        for (k, s) in enumerate(sp.allowed)
            n = length(s)
            push!(res_rows, [r["motif_protein_uniprot_accession"], string(cs + k - 1),
                             r["instance_id"], r["specificity_id"],
                             string(seq[sp.core_start+k-1]), string(n),
                             string(poskind(n)),
                             string(round(infocontent(n), digits = 4)), r["sources"]])
        end
    end

    write_tsv(joinpath(outdir, "momap_specificity.tsv"),
              ["instance_id", "acc", "class", "region_start", "region_end",
               "core_start", "core_end", "pad_n", "pad_c", "mask",
               "n_pos", "n_determinant", "n_joker", "consensus_matched", "sources"],
              spec_rows)
    write_tsv(joinpath(outdir, "momap_residue_labels.tsv"),
              ["acc", "position", "instance_id", "class", "residue",
               "n_allowed", "kind", "info_content", "sources"],
              res_rows)

    totpos = sum(values(kindcount))
    println("\n== Q4  positions du consensus ==")
    println("  consensus apparie      : $nmatched / $(nmatched + nfailed)  (echecs $nfailed)")
    if !isempty(padn)
        println("  padding N-term mediane : $(median_of(padn))")
        println("  padding C-term mediane : $(median_of(padc))")
    end
    for k in (:fixe, :determinant, :faible, :joker)
        v = kindcount[k]
        println("  $(rpad(string(k), 12)) : $(lpad(v, 7))  ($(round(100 * v / max(totpos, 1), digits = 1)) %)")
    end
    xs = filter(r -> occursin('X', r["motif_sequence"]), momap)
    println("  instances avec un X    : $(length(xs)) ; dont citant ELM : ",
            count(r -> occursin("ELM", r["sources"]), xs),
            " ; dont accession hash : ",
            count(r -> match(HASH_ACC, r["motif_protein_uniprot_accession"]) !== nothing, xs))

    # ---------------- Q2 / Q3 ----------------
    keep = filter(usable, momap)
    mm_res = Dict{String,Set{Int}}()
    for r in keep
        s, e = intor(r["motif_start_residue_number"]), intor(r["motif_end_residue_number"])
        s > e && continue
        union!(get!(mm_res, r["motif_protein_uniprot_accession"], Set{Int}()), residues(s, e))
    end
    withelm = count(r -> occursin("ELM", r["sources"]), keep)
    println("\n== Q2/Q3  apport net ==")
    println("  instances retenues (true positive + certain + non synthetique) : $(length(keep))")
    println("    citant ELM      : $withelm")
    println("    sans ELM        : $(length(keep) - withelm)")
    println("  proteines MoMaP   : $(length(mm_res))")
    println("  residus MoMaP     : $(sum(length, values(mm_res); init = 0))")

    summary = Dict{String,Any}(
        "momap_instances" => length(momap),
        "momap_citing_elm" => nelmsrc,
        "consensus_matched" => nmatched,
        "consensus_failed" => nfailed,
        "positions_total" => totpos,
        "positions_joker" => kindcount[:joker],
        "positions_determinant" => kindcount[:fixe] + kindcount[:determinant],
        "usable_instances" => length(keep),
        "usable_citing_elm" => withelm,
        "residues_momap" => sum(length, values(mm_res); init = 0),
        "x_instances" => length(xs),
    )

    # ---------------- Q1 ----------------
    if !isempty(opts["elm"])
        elm = read_elm(opts["elm"])
        if !isempty(opts["logic"])
            elm = filter(e -> occursin(opts["logic"], get(e, "logic", "")), elm)
        end
        println("\nELM : $(length(elm)) instances (filtre logic='$(opts["logic"])')")
        exact, within, shifted, unmatched = boundary_comparison(elm, momap; tol = tol)
        n = max(length(elm), 1)
        pct(x) = round(100 * x / n, digits = 1)
        println("\n== Q1  bornes des instances communes ==")
        println("  bornes identiques        : $(lpad(length(exact), 5))  ($(pct(length(exact))) %)")
        println("  identiques a +/-$tol       : $(lpad(length(within), 5))  ($(pct(length(within))) %)")
        println("  chevauchantes, decalees  : $(lpad(length(shifted), 5))  ($(pct(length(shifted))) %)")
        println("  sans instance MoMaP      : $(lpad(unmatched, 5))  ($(pct(unmatched)) %)")
        diff = vcat(within, shifted)
        if !isempty(diff)
            println("  decalage start mediane   : $(median_of([r.ds for r in diff]))")
            println("  decalage end   mediane   : $(median_of([r.de for r in diff]))")
            println("  Jaccard residus mediane  : $(median_of([r.j for r in diff]))")
            counts = Dict{Tuple{Int,Int},Int}()
            for r in diff
                counts[(r.ds, r.de)] = get(counts, (r.ds, r.de), 0) + 1
            end
            println("  couples (dstart, dend) les plus frequents :")
            for (k, v) in first(sort(collect(counts), by = last, rev = true), 10)
                println("     $k : $v")
            end
        end
        write_tsv(joinpath(outdir, "boundary_mismatch.tsv"),
                  ["acc", "elm_acc", "elm_class", "elm_start", "elm_end",
                   "momap_instance_id", "momap_class", "momap_start", "momap_end",
                   "d_start", "d_end", "jaccard", "momap_sources"],
                  [[r.elm["acc"], get(r.elm, "elm_acc", ""), get(r.elm, "elm_class", ""),
                    r.elm["start"], r.elm["end"], r.momap["instance_id"],
                    r.momap["specificity_id"], r.momap["motif_start_residue_number"],
                    r.momap["motif_end_residue_number"], string(r.ds), string(r.de),
                    string(round(r.j, digits = 3)), r.momap["sources"]] for r in diff])

        # recouvrement residu par residu
        elm_res = Dict{String,Set{Int}}()
        for e in elm
            s, t = intor(e["start"], -1), intor(e["end"], -2)
            s > t && continue
            union!(get!(elm_res, e["acc"], Set{Int}()), residues(s, t))
        end
        allelm = sum(length, values(elm_res); init = 0)
        allmm  = sum(length, values(mm_res); init = 0)
        inter  = sum((length(intersect(elm_res[a], mm_res[a]))
                      for a in intersect(keys(elm_res), keys(mm_res))); init = 0)
        println("\n  residus ELM $allelm | MoMaP $allmm | intersection $inter | union $(allelm + allmm - inter)")
        println("  nouveaux residus apportes par MoMaP : $(allmm - inter)")
        println("  residus ELM absents de MoMaP        : $(allelm - inter)")
        println("  nouvelles proteines                 : $(length(setdiff(keys(mm_res), keys(elm_res))))")

        # methodes experimentales : ELM seul expose ce champ
        meth = Dict{String,Int}()
        for e in elm, m in split(get(e, "methods", ""), ';')
            s = strip(m)
            isempty(s) && continue
            meth[String(s)] = get(meth, String(s), 0) + 1
        end
        if !isempty(meth)
            println("\n== methodes experimentales (ELM uniquement) ==")
            for (k, v) in first(sort(collect(meth), by = last, rev = true), 15)
                println("  $(lpad(v, 5))  $k")
            end
            println("  ($(length(meth)) methodes distinctes ; MoMaP n'expose pas ce champ)")
        end

        merge!(summary, Dict{String,Any}(
            "elm_instances" => length(elm),
            "boundaries_exact" => length(exact),
            "boundaries_within_tol" => length(within),
            "boundaries_shifted" => length(shifted),
            "elm_unmatched" => unmatched,
            "residues_elm" => allelm,
            "residues_intersection" => inter,
            "residues_union" => allelm + allmm - inter,
            "elm_methods_distinct" => length(meth),
        ))
    end

    write_json(joinpath(outdir, "summary.json"), summary)
    println("\nEcrit dans $outdir/ : momap_specificity.tsv, momap_residue_labels.tsv, summary.json",
            isempty(opts["elm"]) ? "" : ", boundary_mismatch.tsv")
    return nothing
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
