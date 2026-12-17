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

    # A PDB/UniProt identity < 0.95 is not used for the canonical entry:
    # without engineering mutations it is discarded...
    low_identity = copy(contacts)
    low_identity.identity[2] = 0.85
    low_identity.mismatch_positions[2] = "3"
    low_identity.mutations[2] = "T3S"
    filtered = build(low_identity; engineering = false)
    @test only(filtered.table.pdb_ids) == "1AAA"
    @test filtered.pdb_log.reason[2] == "low_identity"
    # Above the filter, its variant on the binding region makes it an entry of
    # its own, so both structures are used.
    @test sum(build(low_identity; min_identity = 0.8).table.n_pdb) == 2
    # ... with them (default) it gives an engineering mutation (it observes the
    # DisProt binding residue 5).
    engineering = build(low_identity)
    @test engineering.table.entry_id == ["P1", "P1_engineering_1"]
    @test engineering.table.state == ["canonical", "engineering_mutation"]
    @test engineering.table.pdb_ids == ["1AAA", "2BBB"]
    @test isequal(engineering.table.details, [missing, "T3S"])
    @test isequal(engineering.table.observed_positions, [missing, "3-6"])
    @test ismissing(engineering.table.identity_to_canonical[1])
    @test engineering.pdb_log.reason[2] == "used"
    @test engineering.pdb_log.entry_id[2] == "P1_engineering_1"
    # Not observing any binding residue: discarded.
    no_binding = copy(low_identity)
    no_binding.resolved_positions[2] = "1-3"
    @test build(no_binding).pdb_log.reason[2] == "engineering_no_binding_coverage"

    # Mutations: DisProt binding residue 5, protected region 2-6 (± 3 residues).
    # 1aaa mutated on 1 (outside): canonical entry, residue 1 not counted.
    mutated = copy(contacts)
    mutated.mismatch_positions[1] = "1"
    mutated.mutations[1] = "M1A"
    outside = build(mutated)
    @test outside.pdb_log.reason[1] == "used"
    @test outside.pdb_log.entry_id[1] == "P1"
    @test _parse_label_vector(only(outside.table.pdb_N)) == [0, 1, 2, 2, 1, 1]

    # 1aaa mutated on the binding residue 5 (in contact): an engineering mutation.
    mutated.mismatch_positions[1] = "5"
    mutated.mutations[1] = "Y5W"
    mutated.resolved_positions[1] = "1-6"
    mutated.contact_positions[1] = "5"
    inside = build(mutated)
    @test inside.pdb_log.reason[1] == "used"
    @test inside.pdb_log.entry_id[1] == "P1_engineering_1"
    @test inside.table.entry_id == ["P1", "P1_engineering_1"]
    @test inside.table.state == ["canonical", "engineering_mutation"]
    @test isequal(inside.table.variant_region, [missing, "binding"])
    @test isequal(inside.table.details, [missing, "Y5W"])
    @test inside.table.sequence == ["MKTAYI", "MKTAWI"]
    @test inside.table.pdb_ids == ["2BBB", "1AAA"]
    mutant = inside.table[2, :]
    # The mutated residue is counted for the entry (contact on 5).
    @test _parse_label_vector(mutant.pdb_N) == [1, 1, 1, 1, 1, 1]
    @test isequal(_parse_label_vector(mutant.Label_PDB_binding),
        [NaN, NaN, NaN, NaN, 1.0, NaN])
    # UniProt gives no vote on the mutated residue.
    @test isequal(_parse_label_vector(mutant.uniprot), [0.0, 0.0, 2.0, 0.0, NaN, 0.0])
    @test isequal(_parse_label_vector(mutant.Label_Uniprot_binding),
        [NaN, NaN, 1.0, 0.0, NaN, 0.0])

    # Dataset entries: both canonical proteins and the engineering mutation.
    entries = build_dataset_entries(dataset, inside.table)
    @test names(entries)[1:5] == ["protein_disprot_id", "protein_id", "entry_id",
        "state", "details"]
    @test entries.entry_id == ["P1", "P1_engineering_1", "P2"]
    @test entries.sequence == ["MKTAYI", "MKTAWI", "MKT"]
    @test entries.residue_labels == ["001121", "001121", "012"]

    # Without flank, a mutation on 6 is outside the protected region.
    mutated.mismatch_positions[1] = "6"
    mutated.mutations[1] = "I6P"
    no_flank = build(mutated; binding_flank = 0)
    @test no_flank.pdb_log.entry_id[1] == "P1"
    @test build(mutated).pdb_log.entry_id[1] == "P1_engineering_1"
    @test build(mutated).table.details[2] == "I6P"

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

@testitem "Engineering mutations: variants, region and identity" begin
    using Test
    using IDRBindingDataset.DataFrames
    using IDRBindingDataset: _normalize_details, _variant_region, _variant_identity,
                             _covers_binding, _engineering_entry_id,
                             _engineering_entry_number, _engineering_registry,
                             _merge_position_ranges, build_dataset_entries,
                             VARIANT_REGIONS

    sequence = "MKTAYIAKQRDEFGHLNSWV"
    # DisProt: binding 5-6, disordered 3-4 and 7, ordered elsewhere.
    labels = [0, 0, 1, 1, 2, 2, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]
    @test _engineering_entry_id("P1", 2) == "P1_engineering_2"
    @test _engineering_entry_number("P1_engineering_2") == 2
    @test _engineering_entry_number("P1") == 0

    # The variants are the key of an entry: same variants, same key.
    @test _normalize_details("A7G;K2R") == "K2R;A7G"
    @test _normalize_details("K2R;A7G") == "K2R;A7G"
    @test ismissing(_normalize_details(missing))

    # Where the variants sit (`complete`: more than one region).
    @test _variant_region("A5G", labels) == "binding"
    @test _variant_region("A5G;I6V", labels) == "binding"
    @test _variant_region("T3S;A7G", labels) == "disorder"
    @test _variant_region("S18T", labels) == "order"
    @test _variant_region("A5G;S18T", labels) == "complete"
    @test _variant_region("A7G;S18T", labels) == "complete"
    @test ismissing(_variant_region(missing, labels))
    @test all(in(VARIANT_REGIONS),
        [_variant_region(d, labels) for d in ("A5G", "T3S", "S18T", "A5G;S18T")])

    # Identity on the covered positions; insertions are not counted.
    @test _variant_identity("K2R;A7G", "1-16") == 0.875
    @test _variant_identity("A7G", "5-20") == round(15 / 16; digits = 3)
    @test _variant_identity("4_5insGG", "1-20") == 1.0
    @test ismissing(_variant_identity("A7G", missing))
    @test _merge_position_ranges("1-12", "5-16") == "1-16"
    @test _merge_position_ranges("1-3", missing, "10") == "1-3;10"
    @test ismissing(_merge_position_ranges(missing))

    # A construct must be aligned on the binding region (labels 5-6).
    @test _covers_binding(1:14, labels)
    @test !_covers_binding(12:20, labels)
    @test !_covers_binding(1:14, labels; min_residues = 3)

    # Entries: an engineering row becomes an entry, its covered positions grow
    # when another source carrying exactly the same variants joins it.
    dataset = DataFrame(protein_id = ["P1"], protein_disprot_id = ["DP1"],
        sequence = [sequence], residue_labels = [join(labels)])
    pdb_table = DataFrame(protein_id = ["P1"], entry_id = ["P1_engineering_1"],
        state = ["engineering_mutation"], details = ["A7G"],
        observed_positions = ["5-20"])
    entries = build_dataset_entries(dataset, pdb_table)
    @test entries.entry_id == ["P1", "P1_engineering_1"]
    @test entries.state == ["canonical", "engineering_mutation"]
    @test entries.sequence[2] == "MKTAYIGKQRDEFGHLNSWV"
    @test isequal(entries.observed_positions, [missing, "5-20"])
    @test isequal(entries.variant_region, [missing, "disorder"])
    # Identity on the 16 covered positions, 1 substitution.
    @test isequal(entries.identity_to_canonical, [missing, round(15 / 16; digits = 3)])
    @test names(entries)[1:8] ==
          ["protein_disprot_id", "protein_id", "entry_id", "state", "details",
        "variant_region", "observed_positions", "identity_to_canonical"]

    # The registry gives the entry of a set of variants and the last number.
    registry = _engineering_registry(entries)
    @test registry["P1"].ids == Dict("A7G" => "P1_engineering_1")
    @test registry["P1"].n_max == 1

    # Same variants: the entry grows (positions 1-20 covered).
    nmr_table = DataFrame(protein_id = ["P1"], entry_id = ["P1_engineering_1"],
        state = ["engineering_mutation"], details = ["A7G"],
        observed_positions = ["1-10"])
    updated = build_dataset_entries(entries, nmr_table)
    @test nrow(updated) == 2
    @test updated.observed_positions[2] == "1-20"
    @test updated.identity_to_canonical[2] == 0.95
    # Other variants: another entry.
    other = DataFrame(protein_id = ["P1"], entry_id = ["P1_engineering_2"],
        state = ["engineering_mutation"], details = ["K2R;A7G"],
        observed_positions = ["1-20"])
    two = build_dataset_entries(entries, other)
    @test two.entry_id == ["P1", "P1_engineering_1", "P1_engineering_2"]
    @test two.sequence[3] == "MRTAYIGKQRDEFGHLNSWV"
    @test two.variant_region[3] == "complete"      # K2R ordered, A7G disordered
end

@testitem "PDB engineering mutations" begin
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
        mismatch_positions = Union{Missing, String}[missing, "2;7", "2;7", "7", "18"],
        # 2bbb (1-12) and 3ccc (5-16) carry exactly the same variants: same
        # entry. 4ddd (4-12) carries another one (A7S): its own entry. 5eee
        # (14-20) observes no DisProt binding residue.
        mutations = Union{Missing, String}[missing, "K2R;A7G", "A7G;K2R", "A7S", "S18T"],
        resolved_positions = ["1-20", "1-12", "5-16", "4-12", "14-20"],
        contact_positions = ["5", "5;6", "5", "6", missing])
    result = build_aggregated_labels_table(dataset, uniprot, contacts;
        remove_duplicates = false)
    table = result.table
    @test table.entry_id == ["P1", "P1_engineering_1", "P1_engineering_2"]
    @test table.state == ["canonical", "engineering_mutation", "engineering_mutation"]
    # Entry 1 (2bbb + 3ccc, same variants): observed positions of both.
    @test table.details[2] == "K2R;A7G"
    @test table.observed_positions[2] == "1-16"
    @test table.variant_region[2] == "complete"   # K2R ordered, A7G disordered
    # Identity to UniProt on the 16 observed positions (K2R, A7G).
    @test table.identity_to_canonical[2] == 0.875
    @test table.identity_to_canonical[3] == round(8 / 9; digits = 3)
    @test table.sequence[2] == "MRTAYIGKQRDEFGHLNSWV"
    @test table.pdb_ids[2] == "2BBB;3CCC"
    # Entry 2 (4ddd): another variant, so another entry.
    @test table.details[3] == "A7S"
    @test table.pdb_ids[3] == "4DDD"
    @test table.variant_region[3] == "disorder"
    @test table.observed_positions[3] == "4-12"
    # Substituted residues are counted in the entry (no mismatch dropped).
    pdb_n = _parse_label_vector(table.pdb_N[2])
    @test pdb_n[7] == 2 && pdb_n[2] == 1 && pdb_n[15] == 1 && pdb_n[10] == 2
    # PDB binding vote on DisProt binding residues: 5 in both, 6 in 2bbb only.
    @test _parse_label_vector(table.Label_PDB_binding[2])[5:6] == [1.0, 0.5]
    # UniProt: no vote on the substituted residue 2 of the entry.
    @test isnan(_parse_label_vector(table.uniprot[2])[2])
    @test _parse_label_vector(table.uniprot[2])[5] == 2.0
    log = result.pdb_log
    @test log.reason == ["used", "used", "used", "used", "engineering_no_binding_coverage"]
    @test isequal(log.entry_id,
        ["P1", "P1_engineering_1", "P1_engineering_1", "P1_engineering_2", missing])

    # The dataset entries carry the engineering mutations.
    entries = build_dataset_entries(dataset, table)
    @test entries.state == ["canonical", "engineering_mutation", "engineering_mutation"]
    @test entries.sequence[3] == "MKTAYISKQRDEFGHLNSWV"

    # Without them: low_identity, as before.
    without = build_aggregated_labels_table(dataset, uniprot, contacts;
        remove_duplicates = false, engineering = false)
    @test without.table.entry_id == ["P1"]
    @test count(==("low_identity"), without.pdb_log.reason) == 4
end
