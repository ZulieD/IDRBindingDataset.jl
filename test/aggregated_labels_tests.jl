using TestItems

@testitem "PDB quality filter for aggregation" begin
    using Test
    using IDRBindingDataset: _passes_pdb_quality

    @test _passes_pdb_quality("resolved", 2.0)
    @test !_passes_pdb_quality("resolved", 6.0)
    @test !_passes_pdb_quality("resolved", 5.0)
    @test _passes_pdb_quality("resolved", 6.0; max_resolution = 8.0)
    @test _passes_pdb_quality("no_resolution", missing)
    @test !_passes_pdb_quality("no_resolution", missing; keep_no_resolution = false)
    @test _passes_pdb_quality("absent", missing)
    @test !_passes_pdb_quality("absent", missing; keep_no_info = false)
end

@testitem "Per-source labels and label vectors" begin
    using Test
    using IDRBindingDataset: _source_labels, _format_label_vector, _parse_label_vector

    disprot = [0.0, 1.0, 2.0, 1.0]
    in_idr = [false, true, true, true]
    pdb = _source_labels(disprot, in_idr, [true, true, false, true], [0.0, 0.5, 0.0, 0.0])
    @test isequal(pdb.label, [0.0, 1.5, NaN, 1.0])
    @test isequal(pdb.disorder, [0.0, 1.0, NaN, 1.0])
    @test isequal(pdb.binding, [NaN, 0.5, NaN, 0.0])
    @test all(isnan, _source_labels(disprot, in_idr, fill(false, 4), zeros(4)).label)

    @test _format_label_vector([0.0, 1.23456, NaN]) == "[0.0,1.235,NaN]"
    @test isequal(_parse_label_vector("[0.0,1.235,NaN]"), [0.0, 1.235, NaN])
    @test _parse_label_vector("[]") == Float64[]
end

@testitem "Aggregated labels combine DisProt, UniProt and PDB contacts" begin
    using Test
    using IDRBindingDataset.DataFrames
    using IDRBindingDataset: build_aggregated_labels_table, _parse_label_vector

    # P1: residues 1-2 ordered, 3-6 disordered, 5 is a DisProt binding residue.
    dataset = DataFrame(protein_id = ["P1", "P2"], protein_disprot_id = ["DP1", "DP2"],
        residue_labels = ["001121", "012"])
    uniprot = DataFrame(protein_id = ["P1", "P2"],
        residues_binding_in_uniprot = ["3", missing])
    contacts = DataFrame(
        protein_disprot_id = ["DP1", "DP1", "DP1", "DP1", "DP2"],
        protein_id = ["P1", "P1", "P1", "P1", "P2"],
        PDB = ["1aaa", "2bbb", "3ccc", "4ddd", "5eee"],
        status = ["ok", "ok", "no_heteromeric_partner", "ok", "no_mmcif"],
        quality_category = ["resolved", "no_resolution", "resolved", "resolved", "absent"],
        resolution = [2.0, missing, 2.0, 8.0, missing],
        identity = [1.0, 0.95, 1.0, 1.0, NaN],
        mismatch_positions = Union{Missing, String}[
            missing, missing, missing, missing, missing],
        # Different partners: 1aaa and 2bbb are not duplicates.
        partner_sequences = Union{Missing, String}[
            "PEPTIDEKLMNQRST", "WWYYWWYYWWYY", missing, "GGHHGGHHGGHH", missing],
        # 1aaa: contacts on 1 (ordered, ignored) and 4; 2bbb: no contact.
        resolved_positions = ["1-4", "3-6", "1-6", "1-6", missing],
        contact_positions = ["1;4", missing, missing, "5", missing])

    result = build_aggregated_labels_table(dataset, uniprot, contacts)
    table = result.table

    @test table.protein_disprot_id == ["DP1"]
    @test only(table.n_pdb) == 2
    @test only(table.pdb_ids) == "1AAA;2BBB"
    @test only(table.has_uniprot)
    @test _parse_label_vector(only(table.pdb_N)) == [1, 1, 2, 2, 1, 1]
    for removed in ("pdb_proba", "rate", "final_label", "order_disorder",
        "disorder_binding")
        @test !(removed in names(table))
    end
    # Default: PDB binding vote only on DisProt binding residues (5): the contact
    # of 1aaa on residue 4 (label 1) is not counted; 4 keeps Label_PDB = 1.
    @test isequal(_parse_label_vector(only(table.Label_PDB_binding)),
        [NaN, NaN, NaN, NaN, 0.0, NaN])
    @test isequal(_parse_label_vector(only(table.Label_PDB)),
        [0.0, 0.0, 1.0, 1.0, 1.0, 1.0])
    # All disordered residues (labels 1/2).
    disorder_scope = build_aggregated_labels_table(dataset, uniprot, contacts;
        pdb_binding_scope = :disorder).table
    @test isequal(_parse_label_vector(only(disorder_scope.Label_PDB_binding)),
        [NaN, NaN, 0.0, 0.5, 0.0, 0.0])
    @test isequal(_parse_label_vector(only(disorder_scope.Label_PDB)),
        [0.0, 0.0, 1.0, 1.5, 1.0, 1.0])
    @test_throws ArgumentError build_aggregated_labels_table(dataset, uniprot, contacts;
        pdb_binding_scope = :all)
    @test isequal(_parse_label_vector(only(table.Label_Uniprot)),
        [0.0, 0.0, 2.0, 1.0, 1.0, 1.0])
    @test isequal(_parse_label_vector(only(table.Label_Uniprot_binding)),
        [NaN, NaN, 1.0, 0.0, 0.0, 0.0])

    @test result.pdb_log.reason ==
          [
        "used", "used", "status:no_heteromeric_partner", "low_quality", "status:no_mmcif"]

    # A doubtful PDB/UniProt mapping (identity < 0.95) is not used.
    low_identity = copy(contacts)
    low_identity.identity[2] = 0.85
    filtered = build_aggregated_labels_table(dataset, uniprot, low_identity)
    @test only(filtered.table.pdb_ids) == "1AAA"
    @test filtered.pdb_log.reason[2] == "low_identity"
    relaxed = build_aggregated_labels_table(dataset, uniprot, low_identity;
        min_identity = 0.8)
    @test only(relaxed.table.n_pdb) == 2

    # Mutations: DisProt binding residue 5, protected region 2-6 (± 3 residues).
    # 1aaa mutated on 1 (outside): used, residue 1 not counted.
    mutated = copy(contacts)
    mutated.mismatch_positions[1] = "1"
    outside = build_aggregated_labels_table(dataset, uniprot, mutated)
    @test outside.pdb_log.reason[1] == "used"
    @test _parse_label_vector(only(outside.table.pdb_N)) == [0, 1, 2, 2, 1, 1]
    # 1aaa mutated on 6 (binding region flank): not used.
    mutated.mismatch_positions[1] = "6"
    inside = build_aggregated_labels_table(dataset, uniprot, mutated)
    @test inside.pdb_log.reason[1] == "mutation_in_binding_region"
    @test only(inside.table.pdb_ids) == "2BBB"
    # Without flank, 6 is outside the protected region.
    no_flank = build_aggregated_labels_table(dataset, uniprot, mutated; binding_flank = 0)
    @test no_flank.pdb_log.reason[1] == "used"

    with_homomers = build_aggregated_labels_table(dataset, uniprot, contacts;
        keep_pdb_without_partner = true, max_resolution = 10.0).table
    @test only(with_homomers.n_pdb) == 4
end

@testitem "Partner sets and duplicate PDB entries" begin
    using Test
    using IDRBindingDataset: _same_partners

    full = "MKTAYIAKQRQISFVKSHFSRQ"
    partial = "AYIAKQRQISFV"              # same chain, partially observed
    @test _same_partners([full], [partial])
    @test _same_partners([partial, "acgtacgt"], ["acgtacgt", full])
    @test !_same_partners([full], [full, "acgtacgt"])    # extra partner
    @test !_same_partners([full], ["WWWWWWWWWWWW"])
    @test _same_partners(String[], String[])
end

@testitem "Duplicate PDB entries are counted once" begin
    using Test
    using IDRBindingDataset.DataFrames
    using IDRBindingDataset: build_aggregated_labels_table, _parse_label_vector

    dataset = DataFrame(protein_id = ["P1"], protein_disprot_id = ["DP1"],
        residue_labels = ["0111111111"])
    uniprot = DataFrame(protein_id = ["P1"],
        residues_binding_in_uniprot = Union{Missing, String}[missing])
    partner = "PEPTIDEKLMNQRSTVWY"
    contacts = DataFrame(protein_disprot_id = fill("DP1", 5),
        protein_id = fill("P1", 5), PDB = ["1aaa", "2bbb", "3ccc", "4ddd", "5eee"],
        status = fill("ok", 5), quality_category = fill("resolved", 5),
        resolution = [2.5, 1.5, 2.0, 2.0, 2.0], identity = fill(1.0, 5),
        mismatch_positions = Union{Missing, String}[missing, missing, missing,
            missing, missing],
        # 1aaa and 2bbb: same partner (2bbb partially observed), same region 2-8:
        # 2bbb has the better resolution. 3ccc: same partner, region 2-6 inside 2-8.
        # 4ddd: same partner, other region (9-10: no overlap). 5eee: other partner.
        partner_sequences = [partner, partner[3:15], partner, partner, "WWYYWWYYWWYY"],
        resolved_positions = ["2-8", "2-8", "2-6", "9-10", "2-10"],
        contact_positions = ["3-4", "3-4", "3", "9", "8"])

    result = build_aggregated_labels_table(dataset, uniprot, contacts)
    log = result.pdb_log
    @test log.reason == ["duplicate", "used", "duplicate", "used", "used"]
    @test log.duplicate_of[1] == "2bbb"
    @test log.duplicate_of[3] == "2bbb"
    @test ismissing(log.duplicate_of[2]) && ismissing(log.duplicate_of[5])
    @test only(result.table.pdb_ids) == "2BBB;4DDD;5EEE"
    # 2-8: 2bbb and 5eee; 9-10: 4ddd and 5eee.
    @test _parse_label_vector(only(result.table.pdb_N)) == [0, 2, 2, 2, 2, 2, 2, 2, 2, 2]

    all_entries = build_aggregated_labels_table(dataset, uniprot, contacts;
        remove_duplicates = false)
    @test all(all_entries.pdb_log.used)
    @test only(all_entries.table.n_pdb) == 5
end
