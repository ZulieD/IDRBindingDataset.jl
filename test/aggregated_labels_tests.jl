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
    using IDRBindingDataset: build_aggregated_labels_table, build_dataset_entries,
                             _parse_label_vector

    # P1: residues 1-2 ordered, 3-6 disordered, 5 is a DisProt binding residue.
    dataset = DataFrame(protein_id = ["P1", "P2"], protein_disprot_id = ["DP1", "DP2"],
        sequence = ["MKTAYI", "MKT"], residue_labels = ["001121", "012"])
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
        mutations = Union{Missing, String}[missing, missing, missing, missing, missing],
        # 1aaa: contacts on 1 (ordered, ignored) and 4; 2bbb: no contact.
        resolved_positions = ["1-4", "3-6", "1-6", "1-6", missing],
        contact_positions = ["1;4", missing, missing, "5", missing])
    # 1aaa and 2bbb have the same (no) contacts on the binding residue 5: they
    # are duplicates; these checks count both.
    build(contacts; kwargs...) = build_aggregated_labels_table(dataset, uniprot, contacts;
        remove_duplicates = false, kwargs...)

    result = build(contacts)
    table = result.table

    @test table.protein_disprot_id == ["DP1"]
    @test only(table.entry_id) == "P1"
    @test only(table.state) == "canonical"
    @test ismissing(only(table.details))
    @test only(table.sequence) == "MKTAYI"
    @test only(table.n_pdb) == 2
    @test only(table.pdb_ids) == "1AAA;2BBB"
    @test only(table.has_uniprot)
    @test _parse_label_vector(only(table.pdb_N)) == [1, 1, 2, 2, 1, 1]
    # Default: PDB binding vote only on DisProt binding residues (5): the contact
    # of 1aaa on residue 4 (label 1) is not counted; 4 keeps Label_PDB = 1.
    @test isequal(_parse_label_vector(only(table.Label_PDB_binding)),
        [NaN, NaN, NaN, NaN, 0.0, NaN])
    @test isequal(_parse_label_vector(only(table.Label_PDB)),
        [0.0, 0.0, 1.0, 1.0, 1.0, 1.0])
    # All disordered residues (labels 1/2).
    disorder_scope = build(contacts; pdb_binding_scope = :disorder).table
    @test isequal(_parse_label_vector(only(disorder_scope.Label_PDB_binding)),
        [NaN, NaN, 0.0, 0.5, 0.0, 0.0])
    @test_throws ArgumentError build(contacts; pdb_binding_scope = :all)
    @test isequal(_parse_label_vector(only(table.Label_Uniprot)),
        [0.0, 0.0, 2.0, 1.0, 1.0, 1.0])
    @test isequal(_parse_label_vector(only(table.Label_Uniprot_binding)),
        [NaN, NaN, 1.0, 0.0, 0.0, 0.0])

    @test result.pdb_log.reason ==
          [
        "used", "used", "status:no_heteromeric_partner", "low_quality", "status:no_mmcif"]
    @test isequal(result.pdb_log.entry_id, ["P1", "P1", missing, missing, missing])
    # Duplicates removed (default): 2bbb (same number of observed residues, no
    # resolution) is a duplicate of 1aaa.
    deduplicated = build_aggregated_labels_table(dataset, uniprot, contacts)
    @test deduplicated.pdb_log.reason[1:2] == ["used", "duplicate"]
    @test deduplicated.pdb_log.duplicate_of[2] == "1aaa"

    # A doubtful PDB/UniProt mapping (identity < 0.95) is not used.
    low_identity = copy(contacts)
    low_identity.identity[2] = 0.85
    filtered = build(low_identity)
    @test only(filtered.table.pdb_ids) == "1AAA"
    @test filtered.pdb_log.reason[2] == "low_identity"
    @test only(build(low_identity; min_identity = 0.8).table.n_pdb) == 2

    # Mutations: DisProt binding residue 5, protected region 2-6 (± 3 residues).
    # 1aaa mutated on 1 (outside): canonical entry, residue 1 not counted.
    mutated = copy(contacts)
    mutated.mismatch_positions[1] = "1"
    mutated.mutations[1] = "M1A"
    outside = build(mutated)
    @test outside.pdb_log.reason[1] == "used"
    @test outside.pdb_log.entry_id[1] == "P1"
    @test _parse_label_vector(only(outside.table.pdb_N)) == [0, 1, 2, 2, 1, 1]

    # 1aaa mutated on the binding residue 5 (in contact): a mutation entry.
    mutated.mismatch_positions[1] = "5"
    mutated.mutations[1] = "Y5W"
    mutated.resolved_positions[1] = "1-6"
    mutated.contact_positions[1] = "5"
    inside = build(mutated)
    @test inside.pdb_log.reason[1] == "used"
    @test inside.pdb_log.entry_id[1] == "P1_Y5W"
    @test inside.table.entry_id == ["P1", "P1_Y5W"]
    @test inside.table.state == ["canonical", "mutation"]
    @test isequal(inside.table.details, [missing, "Y5W"])
    @test inside.table.sequence == ["MKTAYI", "MKTAWI"]
    @test inside.table.pdb_ids == ["2BBB", "1AAA"]
    mutant = inside.table[2, :]
    # The mutated residue is counted for the mutation entry (contact on 5).
    @test _parse_label_vector(mutant.pdb_N) == [1, 1, 1, 1, 1, 1]
    @test isequal(_parse_label_vector(mutant.Label_PDB_binding),
        [NaN, NaN, NaN, NaN, 1.0, NaN])
    # UniProt gives no vote on the mutated residue.
    @test isequal(_parse_label_vector(mutant.uniprot), [0.0, 0.0, 2.0, 0.0, NaN, 0.0])
    @test isequal(_parse_label_vector(mutant.Label_Uniprot),
        [0.0, 0.0, 2.0, 1.0, NaN, 1.0])

    # Dataset entries: both canonical proteins and the mutation entry.
    entries = build_dataset_entries(dataset, inside.table)
    @test names(entries)[1:5] == ["protein_disprot_id", "protein_id", "entry_id",
        "state", "details"]
    @test entries.entry_id == ["P1", "P1_Y5W", "P2"]
    @test entries.sequence == ["MKTAYI", "MKTAWI", "MKT"]
    @test entries.residue_labels == ["001121", "001121", "012"]

    # Without flank, a mutation on 6 is outside the protected region.
    mutated.mismatch_positions[1] = "6"
    mutated.mutations[1] = "I6P"
    no_flank = build(mutated; binding_flank = 0)
    @test no_flank.pdb_log.entry_id[1] == "P1"
    @test build(mutated).pdb_log.entry_id[1] == "P1_I6P"

    # Two residues observed at one mutated position: not used.
    mutated.mismatch_positions[1] = "5"
    mutated.mutations[1] = "Y5F;Y5W"
    @test build(mutated).pdb_log.reason[1] == "ambiguous_mutation"

    with_homomers = build(contacts; keep_pdb_without_partner = true,
        max_resolution = 10.0).table
    @test only(with_homomers.n_pdb) == 4
end

@testitem "Duplicate PDB entries: same contacts on DisProt binding residues" begin
    using Test
    using IDRBindingDataset.DataFrames
    using IDRBindingDataset: build_aggregated_labels_table, _parse_label_vector

    # Binding residues 6-9.
    dataset = DataFrame(protein_id = ["P1"], protein_disprot_id = ["DP1"],
        sequence = ["MKTAYIAKQR"], residue_labels = ["0111122221"])
    uniprot = DataFrame(protein_id = ["P1"],
        residues_binding_in_uniprot = Union{Missing, String}[missing])
    contacts = DataFrame(protein_disprot_id = fill("DP1", 5),
        protein_id = fill("P1", 5), PDB = ["1aaa", "2bbb", "3ccc", "4ddd", "5eee"],
        status = fill("ok", 5), quality_category = fill("resolved", 5),
        resolution = [2.5, 1.5, 2.0, 2.0, 1.0], identity = fill(1.0, 5),
        mismatch_positions = Union{Missing, String}[missing, missing, missing,
            missing, missing],
        mutations = Union{Missing, String}[missing, missing, missing, missing, missing],
        # Binding contacts: 1aaa and 2bbb {6, 7} (1aaa also contacts 3, not a
        # binding residue), same observed length: 2bbb has the better
        # resolution. 3ccc {6, 7, 8}: different, kept. 4ddd and 5eee: no binding
        # contact; 4ddd has more observed residues.
        resolved_positions = ["2-8", "2-8", "5-10", "1-4", "1-3"],
        contact_positions = ["3;6-7", "6-7", "6-8", "2", missing])

    result = build_aggregated_labels_table(dataset, uniprot, contacts)
    log = result.pdb_log
    @test log.reason == ["duplicate", "used", "used", "used", "duplicate"]
    @test log.duplicate_of[1] == "2bbb"
    @test log.duplicate_of[5] == "4ddd"
    @test all(ismissing, log.duplicate_of[2:4])
    @test only(result.table.pdb_ids) == "2BBB;3CCC;4DDD"
    @test _parse_label_vector(only(result.table.pdb_N)) == [1, 2, 2, 2, 2, 2, 2, 2, 1, 1]

    all_entries = build_aggregated_labels_table(dataset, uniprot, contacts;
        remove_duplicates = false)
    @test all(all_entries.pdb_log.used)
    @test only(all_entries.table.n_pdb) == 5
end
