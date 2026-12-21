using TestItems

@testitem "Final residue labels average the covering sources" begin
    using Test
    using IDRBindingDataset: _final_residue_labels, _uniprot_binding_vector

    # UniProt is an added value: 1 inside its binding sites, NaN (not counted)
    # elsewhere; nothing without binding site.
    @test isequal(_uniprot_binding_vector([2], 4), [NaN, 1.0, NaN, NaN])
    @test _uniprot_binding_vector(Int[], 4) === nothing

    # Residue 1 ordered, 2-5 disordered, 5 is a DisProt binding residue.
    residue_labels = [0, 1, 1, 1, 2]
    uniprot = [NaN, 1.0, NaN, NaN, NaN]
    pdb = [NaN, 0.5, NaN, 0.0, 1.0]
    nmr = [1.0, NaN, NaN, NaN, 1.0]

    # Without NMR disorder, disorder is DisProt only.
    # 2: DisProt 0, UniProt 1, PDB 0.5 -> 1.5 / 3; 3: DisProt 0 only -> 0 / 1;
    # 4: DisProt 0, PDB 0 -> 0 / 2; 5: DisProt, PDB and NMR 1 (no UniProt
    # site: not counted) -> 3 / 3.
    labels = _final_residue_labels(residue_labels, [uniprot, pdb, nmr])
    @test isequal(labels.binding, [NaN, 0.5, 0.0, 0.0, 1.0])
    @test !haskey(labels, :label)        # no combined [0, 2] label
    @test labels.disorder == [0.0, 1.0, 1.0, 1.0, 1.0]
    @test labels.n_sources == [0, 3, 1, 2, 3]

    # DisProt alone: binding 1 on binding residues, 0 on the other disordered ones.
    alone = _final_residue_labels(residue_labels, [nothing, nothing, nothing])
    @test alone.disorder == [0.0, 1.0, 1.0, 1.0, 1.0]
    @test isequal(alone.binding, [NaN, 0.0, 0.0, 0.0, 1.0])

    # NMR disorder: residue 1 ordered in DisProt but disordered for NMR (d = 0.5,
    # binding read from DisProt and NMR); residue 3 disordered in DisProt but
    # ordered for NMR (d = 0.5); residue 4 not evaluable by NMR (d = 1).
    nmr_disorder = [1.0, 1.0, 0.0, NaN, 1.0]
    with_nmr = _final_residue_labels(residue_labels, [uniprot, pdb, nmr];
        nmr_disorder = nmr_disorder)
    @test with_nmr.disorder == [0.5, 1.0, 0.5, 1.0, 1.0]
    @test with_nmr.binding ≈ [0.5, 0.5, 0.0, 0.0, 1.0]
    # Separate aggregation: NMR calling residue 3 ordered lowers d only, the
    # binding of 3 is unchanged (same as without NMR disorder).
    @test with_nmr.binding[3] == labels.binding[3]

    # Ordered for every disorder source: d = 0, no binding value.
    ordered = _final_residue_labels([0], [[1.0]]; nmr_disorder = [0.0])
    @test ordered.disorder == [0.0]
    @test isnan(only(ordered.binding))

    @test_throws DimensionMismatch _final_residue_labels(residue_labels, [zeros(3)])
    @test_throws DimensionMismatch _final_residue_labels(residue_labels, [nothing];
        nmr_disorder = zeros(3))
end

@testitem "Final labels table combines DisProt, UniProt, PDB and chemical shifts" begin
    using Test
    using IDRBindingDataset.DataFrames
    using IDRBindingDataset: build_final_labels_table, _parse_label_vector

    dataset = DataFrame(protein_id = ["P2", "P1"], protein_disprot_id = ["DP2", "DP1"],
        residue_labels = ["012", "0112"])
    uniprot = DataFrame(protein_id = ["P1", "P2"],
        residues_binding_in_uniprot = ["2", missing])
    aggregated = DataFrame(protein_id = ["P1"],
        Label_PDB_binding = ["[NaN,0.5,0.0,NaN]"])
    nmr = DataFrame(protein_id = ["P1", "P2"],
        Label_chemical_shift_disorder = ["[NaN,0.0,1.0,1.0]", "[NaN,NaN,NaN]"],
        Label_chemical_shift_binding = ["[NaN,NaN,1.0,1.0]", "[NaN,NaN,NaN]"])

    # SLiM (synthetic input): motif on P1 residue 3, 0 on residues 2 and 4; P2 has
    # no motif (0 on its disordered residues).
    slim = DataFrame(protein_id = ["P1", "P2"],
        Label_SLiM = ["[NaN,0.0,1.0,0.0]", "[NaN,0.0,0.0]"])

    result = build_final_labels_table(dataset, uniprot, aggregated, nmr, slim)
    table = result.table

    @test names(table) == ["protein_disprot_id", "protein_id", "entry_id", "state",
        "details", "Label_aggregate_all_disorder", "Label_aggregate_all_binding"]
    @test table.protein_disprot_id == ["DP1", "DP2"]

    # P1 residue 2: disordered in DisProt, ordered for NMR (d = 0.5); binding
    # DisProt 0, UniProt 1, PDB 0.5, SLiM 0 -> 1.5/4. Residue 3: d = 1; DisProt 0,
    # PDB 0, NMR 1, SLiM 1 -> 2/4 (no UniProt site: not counted). Residue 4:
    # d = 1; DisProt 1, NMR 1, SLiM 0 -> 2/3.
    @test _parse_label_vector(table.Label_aggregate_all_disorder[1]) ==
          [0.0, 0.5, 1.0, 1.0]
    @test isequal(_parse_label_vector(table.Label_aggregate_all_binding[1]),
        [NaN, 0.375, 0.5, 0.667])

    # P2: DisProt and SLiM 0 (no motif): the DisProt binding residue drops to 1/2.
    @test _parse_label_vector(table.Label_aggregate_all_disorder[2]) == [0.0, 1.0, 1.0]
    @test isequal(_parse_label_vector(table.Label_aggregate_all_binding[2]),
        [NaN, 0.0, 0.5])

    sources = result.sources
    @test sources.sources == ["disprot;uniprot;pdb;chemical_shift;slim", "disprot"]
    @test sources.n_disordered == [3, 2]
    @test sources.n_partial_disorder == [1, 0]
    @test sources.n_nmr_only_disorder == [0, 0]
    @test sources.n_2_sources == [0, 2]
    @test sources.n_3_sources == [1, 0]
    @test sources.n_4_sources == [2, 0]
    @test sources.n_5_sources == [0, 0]
    @test sources.n_1_source == [0, 0]
end

@testitem "Final labels of mutation entries" begin
    using Test
    using IDRBindingDataset.DataFrames
    using IDRBindingDataset: build_final_labels_table, _parse_label_vector

    # Canonical P1 and its mutation entry T3G (same DisProt labels).
    entries = DataFrame(protein_id = ["P1", "P1"], protein_disprot_id = ["DP1", "DP1"],
        entry_id = ["P1", "P1_mutation_1"],
        state = ["canonical", "mutation"],
        details = Union{Missing, String}[missing, "T3G"], sequence = ["MKTA", "MKGA"],
        residue_labels = ["0122", "0122"])
    uniprot = DataFrame(protein_id = ["P1"], residues_binding_in_uniprot = ["3"])
    # PDB labels per entry: no contact (canonical), contacts (mutation).
    aggregated = DataFrame(
        protein_id = ["P1", "P1"], entry_id = ["P1", "P1_mutation_1"],
        Label_PDB_binding = ["[NaN,NaN,0.0,0.0]", "[NaN,NaN,1.0,1.0]"])
    nmr = DataFrame(protein_id = String[], Label_chemical_shift_disorder = String[],
        Label_chemical_shift_binding = String[])
    slim = DataFrame(protein_id = ["P1", "P1"], entry_id = ["P1", "P1_mutation_1"],
        Label_SLiM = fill("[NaN,0.0,0.0,0.0]", 2))

    result = build_final_labels_table(entries, uniprot, aggregated, nmr, slim)
    table = result.table
    @test table.entry_id == ["P1", "P1_mutation_1"]
    @test table.state == ["canonical", "mutation"]
    # Canonical, residue 3: DisProt 1, UniProt 1, PDB 0, SLiM 0 -> 2/4; residue 4:
    # DisProt 1, PDB 0, SLiM 0 -> 1/3.
    @test isequal(_parse_label_vector(table.Label_aggregate_all_binding[1]),
        [NaN, 0.0, 0.5, 0.333])
    # Mutation, residue 3 (mutated): DisProt 1, PDB 1, SLiM 0 (UniProt no vote)
    # -> 2/3; residue 4: DisProt 1, PDB 1, SLiM 0 -> 2/3.
    @test isequal(_parse_label_vector(table.Label_aggregate_all_binding[2]),
        [NaN, 0.0, 0.667, 0.667])
    # The only UniProt site is mutated: UniProt does not cover the mutation entry.
    @test result.sources.sources == ["disprot;uniprot;pdb", "disprot;pdb"]
end

@testitem "Single SLiM weight in the binding label" begin
    using Test
    using IDRBindingDataset: _final_residue_labels, SLIM_SINGLE_WEIGHT

    @test SLIM_SINGLE_WEIGHT == 1 / 5
    # One disordered residue (DisProt label 1, so a binding vote of 0) with a
    # SLiM instance on it and no other source: SLiM is half of the label.
    slim = [1.0]
    equal = _final_residue_labels([1], [nothing, nothing, nothing, slim])
    @test equal.binding ≈ [0.5]
    @test equal.n_sources == [2]
    # With a single weight of 1/5, SLiM keeps that weight and DisProt the rest.
    fixed = _final_residue_labels([1], [nothing, nothing, nothing, slim];
        slim_weight = SLIM_SINGLE_WEIGHT)
    @test fixed.binding ≈ [0.2]
    @test fixed.n_sources == [2]
    # With PDB (binding) on top: 1/5 for SLiM, 4/5 for the mean of DisProt (0)
    # and PDB (1).
    with_pdb = _final_residue_labels([1], [nothing, [1.0], nothing, slim];
        slim_weight = SLIM_SINGLE_WEIGHT)
    @test with_pdb.binding ≈ [0.2 * 1 + 0.8 * 0.5]
    @test with_pdb.n_sources == [3]
    # Where SLiM does not vote, the label does not change.
    without = [NaN]
    @test _final_residue_labels([1], [nothing, [1.0], nothing, without];
        slim_weight = SLIM_SINGLE_WEIGHT).binding ≈
          _final_residue_labels([1], [nothing, [1.0], nothing, without]).binding
    @test_throws ArgumentError _final_residue_labels([1],
        [nothing, nothing, nothing, slim]; slim_weight = 1.5)
end
