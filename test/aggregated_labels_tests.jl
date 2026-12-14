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
    using IDRBindingDataset: _source_binding, _format_label_vector, _parse_label_vector

    in_idr = [false, true, true, true]
    # Binding only on covered disordered residues, in [0, 1].
    @test isequal(_source_binding(in_idr, [true, true, false, true], [0.0, 0.5, 0.0, 0.0]),
        [NaN, 0.5, NaN, 0.0])
    @test all(isnan, _source_binding(in_idr, fill(false, 4), zeros(4)))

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
    # of 1aaa on residue 4 (label 1) is not counted. Binding labels only (no
    # [0, 2] label, no PDB / UniProt disorder copied from DisProt).
    @test isequal(_parse_label_vector(only(table.Label_PDB_binding)),
        [NaN, NaN, NaN, NaN, 0.0, NaN])
    @test isempty(intersect(names(table),
        ["Label_PDB", "Label_PDB_disorder", "Label_Uniprot", "Label_Uniprot_disorder"]))
    @test ismissing(only(table.identity_to_canonical))
    # All disordered residues (labels 1/2).
    disorder_scope = build(contacts; pdb_binding_scope = :disorder).table
    @test isequal(_parse_label_vector(only(disorder_scope.Label_PDB_binding)),
        [NaN, NaN, 0.0, 0.5, 0.0, 0.0])
    @test_throws ArgumentError build(contacts; pdb_binding_scope = :all)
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

    # A PDB/UniProt identity < 0.95 is not used for the canonical entry: without
    # orthologues it is discarded...
    low_identity = copy(contacts)
    low_identity.identity[2] = 0.85
    filtered = build(low_identity; orthologues = false)
    @test only(filtered.table.pdb_ids) == "1AAA"
    @test filtered.pdb_log.reason[2] == "low_identity"
    @test only(build(low_identity; min_identity = 0.8).table.n_pdb) == 2
    # ... with orthologues (default) it gives an orthologue entry (it observes
    # the DisProt binding residue 5).
    orthologue = build(low_identity)
    @test orthologue.table.entry_id == ["P1", "P1_orthologue_1"]
    @test orthologue.table.state == ["canonical", "orthologue"]
    @test orthologue.table.pdb_ids == ["1AAA", "2BBB"]
    @test isequal(orthologue.table.observed_positions, [missing, "3-6"])
    @test ismissing(orthologue.table.identity_to_canonical[1])
    @test orthologue.pdb_log.reason[2] == "used"
    @test orthologue.pdb_log.entry_id[2] == "P1_orthologue_1"
    # Not observing any binding residue: discarded.
    no_binding = copy(low_identity)
    no_binding.resolved_positions[2] = "1-3"
    @test build(no_binding).pdb_log.reason[2] == "orthologue_no_binding_coverage"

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
    @test isequal(_parse_label_vector(mutant.Label_Uniprot_binding),
        [NaN, NaN, 1.0, 0.0, NaN, 0.0])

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

@testitem "Orthologue signatures and entries" begin
    using Test
    using IDRBindingDataset.DataFrames
    using IDRBindingDataset: _orthologue_signature, _orthologue_compatible,
                             _orthologue_merge, _orthologue_details,
                             _orthologue_observed_positions, _covers_binding,
                             _group_orthologues, _orthologue_entry_id,
                             build_dataset_entries, ORTHOLOGUE_MIN_OVERLAP

    sequence = "MKTAYIAKQRDEFGHLNSWV"
    @test ORTHOLOGUE_MIN_OVERLAP == 5
    @test _orthologue_entry_id("P1", 2) == "P1_orthologue_2"
    # a: covers 1-14 with K2R, A7G; b: covers 5-20 with A7G (overlap 5-14).
    a = _orthologue_signature(sequence, 1:14; details = "K2R;A7G")
    b = _orthologue_signature(sequence, 5:20; details = "A7G")
    @test a.residues[2] == 'R' && a.residues[7] == 'G' && a.residues[3] == 'T'
    # Identical on their overlap: compatible; positions covered by only one of
    # them are not compared.
    @test _orthologue_compatible(a, b)
    # Different residue on the overlap: not compatible.
    c = _orthologue_signature(sequence, 5:20; details = "A7S")
    @test !_orthologue_compatible(a, c)
    # A deletion where the other has a residue: not compatible.
    d = _orthologue_signature(sequence, 4:16; details = "I6del")
    @test !_orthologue_compatible(b, d)
    # Too small an overlap: not compared, so not compatible.
    f = _orthologue_signature(sequence, 12:20)
    @test !_orthologue_compatible(a, f)                  # 12-14: 3 positions
    @test _orthologue_compatible(a, f; min_overlap = 3)
    # Insertions: compared only when both know them (not a PDB).
    e = _orthologue_signature(sequence, 1:14; details = "K2R;A7G;4_5insGG")
    @test !_orthologue_compatible(a, e)
    pdb = _orthologue_signature(sequence, 1:14; details = "K2R;A7G",
        knows_insertions = false)
    @test _orthologue_compatible(pdb, e)

    merged = _orthologue_merge(a, b)
    @test sort!(collect(keys(merged.residues))) == collect(1:20)
    @test _orthologue_details(sequence, merged) == "K2R;A7G"
    @test _orthologue_details(sequence, e) == "K2R;4_5insGG;A7G"
    @test _orthologue_observed_positions(merged) == "1-20"
    @test _orthologue_observed_positions(d) == "4-16"
    @test _orthologue_details(sequence, d) == "I6del"

    # DisProt binding residues 5-6.
    labels = [0, 0, 1, 1, 2, 2, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]
    @test _covers_binding(a, labels)
    @test !_covers_binding(f, labels)
    @test !_covers_binding(a, labels; min_residues = 3)

    # Grouping: a and b together (compatible), c alone.
    grouping = _group_orthologues([a, c, b])
    @test grouping.groups == [[1, 3], [2]]
    @test _orthologue_details(sequence, grouping.merged[1]) == "K2R;A7G"

    # Entries: an orthologue row becomes an entry; a later table updates it.
    dataset = DataFrame(protein_id = ["P1"], protein_disprot_id = ["DP1"],
        sequence = [sequence], residue_labels = [join(labels)])
    pdb_table = DataFrame(protein_id = ["P1"], entry_id = ["P1_orthologue_1"],
        state = ["orthologue"], details = ["A7G"], observed_positions = ["5-20"])
    entries = build_dataset_entries(dataset, pdb_table)
    @test entries.entry_id == ["P1", "P1_orthologue_1"]
    @test entries.state == ["canonical", "orthologue"]
    @test entries.sequence[2] == "MKTAYIGKQRDEFGHLNSWV"
    @test isequal(entries.observed_positions, [missing, "5-20"])
    # Identity on the 16 covered positions, 1 substitution.
    @test isequal(entries.identity_to_canonical, [missing, round(15 / 16; digits = 3)])
    @test names(entries)[1:7] ==
          ["protein_disprot_id", "protein_id", "entry_id", "state", "details",
        "observed_positions", "identity_to_canonical"]
    nmr_table = DataFrame(protein_id = ["P1"], entry_id = ["P1_orthologue_1"],
        state = ["orthologue"], details = ["K2R;A7G"], observed_positions = ["1-20"])
    updated = build_dataset_entries(entries, nmr_table)
    @test nrow(updated) == 2
    @test updated.details[2] == "K2R;A7G"
    @test updated.sequence[2] == "MRTAYIGKQRDEFGHLNSWV"
    @test updated.observed_positions[2] == "1-20"
    @test updated.identity_to_canonical[2] == 0.9
end

@testitem "PDB orthologue entries" begin
    using Test
    using IDRBindingDataset.DataFrames
    using IDRBindingDataset: build_aggregated_labels_table, build_dataset_entries,
                             _parse_label_vector

    # P1: 20 residues, 5-6 DisProt binding, 3-4 and 7 disordered.
    sequence = "MKTAYIAKQRDEFGHLNSWV"
    dataset = DataFrame(protein_id = ["P1"], protein_disprot_id = ["DP1"],
        sequence = [sequence], residue_labels = ["00112210000000000000"])
    uniprot = DataFrame(protein_id = ["P1"], residues_binding_in_uniprot = ["2;5"])
    n = 5
    contacts = DataFrame(protein_disprot_id = fill("DP1", n), protein_id = fill("P1", n),
        PDB = ["1aaa", "2bbb", "3ccc", "4ddd", "5eee"], status = fill("ok", n),
        quality_category = fill("resolved", n), resolution = fill(2.0, n),
        # 1aaa canonical; 2bbb, 3ccc, 4ddd, 5eee below the identity filter.
        identity = [1.0, 0.7, 0.75, 0.7, 0.8],
        mismatch_positions = Union{Missing, String}[missing, "2;7", "7", "7", "18"],
        # 2bbb (1-12) and 3ccc (5-16) are identical on their overlap 5-12 (A7G);
        # 4ddd (4-12) has A7S; 5eee (14-20) overlaps none enough and observes no
        # DisProt binding residue.
        mutations = Union{Missing, String}[missing, "K2R;A7G", "A7G", "A7S", "S18T"],
        resolved_positions = ["1-20", "1-12", "5-16", "4-12", "14-20"],
        contact_positions = ["5", "5;6", "5", "6", missing])
    result = build_aggregated_labels_table(dataset, uniprot, contacts;
        remove_duplicates = false)
    table = result.table
    @test table.entry_id == ["P1", "P1_orthologue_1", "P1_orthologue_2"]
    @test table.state == ["canonical", "orthologue", "orthologue"]
    # Orthologue 1 (2bbb + 3ccc): all their substitutions, observed 1-16.
    @test table.details[2] == "K2R;A7G"
    @test table.observed_positions[2] == "1-16"
    # Identity to UniProt on the 16 observed positions (K2R, A7G).
    @test table.identity_to_canonical[2] == 0.875
    @test table.identity_to_canonical[3] == round(8 / 9; digits = 3)
    @test table.sequence[2] == "MRTAYIGKQRDEFGHLNSWV"
    @test table.pdb_ids[2] == "2BBB;3CCC"
    @test table.details[3] == "A7S"
    @test table.pdb_ids[3] == "4DDD"
    # Substituted residues are counted in the orthologue (no mismatch dropped).
    pdb_n = _parse_label_vector(table.pdb_N[2])
    @test pdb_n[7] == 2 && pdb_n[2] == 1 && pdb_n[15] == 1 && pdb_n[10] == 2
    # PDB binding vote on DisProt binding residues: 5 in both, 6 in 2bbb only.
    @test _parse_label_vector(table.Label_PDB_binding[2])[5:6] == [1.0, 0.5]
    # UniProt: no vote on the substituted residue 2 of the orthologue.
    @test isnan(_parse_label_vector(table.uniprot[2])[2])
    @test _parse_label_vector(table.uniprot[2])[5] == 2.0
    log = result.pdb_log
    @test log.reason == ["used", "used", "used", "used", "orthologue_no_binding_coverage"]
    @test isequal(log.entry_id,
        ["P1", "P1_orthologue_1", "P1_orthologue_1", "P1_orthologue_2", missing])

    # The dataset entries carry the orthologue entries.
    entries = build_dataset_entries(dataset, table)
    @test entries.state == ["canonical", "orthologue", "orthologue"]
    @test entries.sequence[3] == "MKTAYISKQRDEFGHLNSWV"

    # Without orthologues: low_identity, as before.
    without = build_aggregated_labels_table(dataset, uniprot, contacts;
        remove_duplicates = false, orthologues = false)
    @test without.table.entry_id == ["P1"]
    @test count(==("low_identity"), without.pdb_log.reason) == 4
end
