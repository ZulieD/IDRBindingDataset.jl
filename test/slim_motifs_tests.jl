using TestItems

@testitem "ELM class type" begin
    using Test
    using IDRBindingDataset: _elm_type

    @test _elm_type("LIG_SH3_3") == "LIG"
    @test _elm_type("DOC_MAPK_1") == "DOC"
end

@testitem "SLiM labels from true-positive ELM instances in disordered regions" begin
    using Test
    using IDRBindingDataset.DataFrames
    using IDRBindingDataset: build_slim_labels_table, _parse_label_vector

    # P1: ordered 1-4, disordered 5-8, binding 9-15, ordered 16-18.
    dataset = DataFrame(protein_id = ["P1", "P2"], protein_disprot_id = ["DP1", "DP2"],
        sequence = ["MKTAYIAKRPLPPLAAAA", "MAAA"],
        residue_labels = ["000011112222222000", "0011"])
    elm_instances = DataFrame(
        ELMIdentifier = ["DOC_a", "LIG_b", "LIG_c", "MOD_d", "LIG_e", "DEG_f", "LIG_g"],
        Primary_Acc = ["P1", "P1", "P1", "P1", "P1", "P1", "P2"],
        Accessions = ["P1", "P1", "P1", "P1", "P1", "P1", "P2 Q9"],
        Start = ["11", "5", "9", "9", "15", "2", "3"],
        End = ["13", "7", "12", "12", "17", "4", "4"],
        InstanceLogic = ["true positive", "true positive", "false positive",
            "true positive", "true positive", "unknown", "true positive"])

    table = build_slim_labels_table(dataset, elm_instances; logger = _ -> nothing)
    @test names(table) == ["protein_disprot_id", "protein_id", "entry_id", "state",
        "details", "n_instances",
        "instances", "instances_lost", "slim_positions", "Label_SLiM"]
    p1 = table[1, :]
    # Kept: DOC_a 11-13 (binding region) and LIG_b 5-7 (disordered, label 1).
    # Removed: LIG_c false positive, MOD_d type not selected, LIG_e straddles
    # an ordered residue (16-17), DEG_f unknown InstanceLogic (and ordered).
    @test p1.n_instances == 2
    @test p1.instances == "LIG_b:5-7;DOC_a:11-13"
    @test p1.slim_positions == "5-7;11-13"
    label = _parse_label_vector(p1.Label_SLiM)
    @test all(==(1.0), label[[5:7; 11:13]])         # instances
    @test all(==(0.0), label[[8:10; 14:15]])        # disordered, no instance
    @test all(isnan, label[[1:4; 16:18]])           # ordered: not considered

    # P2: instance 3-4 in the disordered region (labels 1).
    p2 = table[2, :]
    @test p2.instances == "LIG_g:3-4"
    @test isequal(_parse_label_vector(p2.Label_SLiM), [NaN, NaN, 1.0, 1.0])

    # Other InstanceLogic values and ELM types can be selected.
    with_fp = build_slim_labels_table(dataset, elm_instances;
        instance_logic = ("true positive", "false positive"), logger = _ -> nothing)
    @test with_fp.instances[1] == "LIG_b:5-7;LIG_c:9-12;DOC_a:11-13"
    with_mod = build_slim_labels_table(dataset, elm_instances;
        elm_types = ("MOD",), logger = _ -> nothing)
    @test with_mod.instances[1] == "MOD_d:9-12"
    @test with_mod.n_instances[2] == 0
    @test isequal(_parse_label_vector(with_mod.Label_SLiM[2]), [NaN, NaN, 0.0, 0.0])

    # Mutation entry (P12A), without the ELM classes index: it gets the
    # instances of its protein (no sequence check).
    entries = DataFrame(protein_id = ["P1", "P1"], protein_disprot_id = ["DP1", "DP1"],
        entry_id = ["P1_engineering_1", "P1"],
        state = ["engineering_mutation", "canonical"],
        details = [missing, missing], sequence = [
            "MKTAYIAKRPLAPLAAAA", "MKTAYIAKRPLPPLAAAA"],
        residue_labels = fill("000011112222222000", 2))
    entries.details = Union{Missing, String}["P12A", missing]
    mutant = build_slim_labels_table(entries, elm_instances; logger = _ -> nothing)
    @test mutant.entry_id == ["P1", "P1_engineering_1"]
    @test isequal(mutant.details, [missing, "P12A"])
    @test mutant.instances == ["LIG_b:5-7;DOC_a:11-13", "LIG_b:5-7;DOC_a:11-13"]
    @test _parse_label_vector(mutant.Label_SLiM[2])[11:13] == [1.0, 1.0, 1.0]

    # With the class regexes, instances are searched on the entry sequence:
    # P12A breaks DOC_a (LP. on 11-13, LAP in the mutant); LIG_b (5-7) is not
    # touched and kept.
    elm_index = DataFrame(ELMIdentifier = ["DOC_a", "LIG_b"], Regex = ["LP.", "Y.A"])
    checked = build_slim_labels_table(entries, elm_instances; elm_index = elm_index,
        logger = _ -> nothing)
    @test checked.instances == ["LIG_b:5-7;DOC_a:11-13", "LIG_b:5-7"]
    @test isequal(checked.instances_lost, [missing, "DOC_a:11-13"])
    @test _parse_label_vector(checked.Label_SLiM[2])[11:13] == [0.0, 0.0, 0.0]
    # A substitution keeping the motif (P13S: LPS still matches LP.) keeps it.
    entries.entry_id[1] = "P1_P13S"
    entries.details[1] = "P13S"
    entries.sequence[1] = "MKTAYIAKRPLPSLAAAA"
    @test build_slim_labels_table(entries, elm_instances; elm_index = elm_index,
        logger = _ -> nothing).instances[2] == "LIG_b:5-7;DOC_a:11-13"
    # Substitution to X (modified residue): ignored by default, counted with
    # ignore_x = false.
    entries.entry_id[1] = "P1_P12X"
    entries.details[1] = "P12X"
    entries.sequence[1] = "MKTAYIAKRPLXPLAAAA"
    @test build_slim_labels_table(entries, elm_instances; elm_index = elm_index,
        logger = _ -> nothing).instances[2] == "LIG_b:5-7;DOC_a:11-13"
    @test build_slim_labels_table(entries, elm_instances; elm_index = elm_index,
        ignore_x = false, logger = _ -> nothing).instances_lost[2] == "DOC_a:11-13"
    # Orthologue entries are tested the same way.
    entries.entry_id[1] = "P1_engineering_2"
    entries.details[1] = "P12A"
    entries.sequence[1] = "MKTAYIAKRPLAPLAAAA"
    engineering = build_slim_labels_table(entries, elm_instances; elm_index = elm_index,
        logger = _ -> nothing)
    @test engineering.instances_lost[2] == "DOC_a:11-13"
end

@testitem "Variant sequences and instances on them" begin
    using Test
    using IDRBindingDataset: _variant_sequence, _entry_keeps_instance, _parse_variants

    canonical = "MKTAYIAKRP"
    # Substitution, deletion and insertion; index of each UniProt residue.
    sequence, index = _variant_sequence(canonical,
        _parse_variants("K2R;A4del;6_7insGG"))
    @test sequence == "MRTYIGGAKRP"
    @test index == [1, 2, 3, 0, 4, 5, 8, 9, 10, 11]
    variants = _parse_variants("A4del")
    sequence, index = _variant_sequence(canonical, variants)
    # Not touched: kept without regex; touched: needs a match over 3-5.
    @test _entry_keeps_instance(nothing, sequence, index, variants, 6, 8)
    @test !_entry_keeps_instance(nothing, sequence, index, variants, 3, 5)
    @test _entry_keeps_instance(r"TY", sequence, index, variants, 3, 5)
    @test !_entry_keeps_instance(r"TAY", sequence, index, variants, 3, 5)
    # Entirely deleted.
    @test !_entry_keeps_instance(r".", sequence, index, variants, 4, 4)
end
