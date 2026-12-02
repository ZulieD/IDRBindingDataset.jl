using TestItems

@testitem "ELM regex matches inside DisProt binding regions" begin
    using Test
    using IDRBindingDataset: _regex_matches_in_region, _elm_type, _region_length,
                             _chance_match_confidence

    @test _elm_type("LIG_SH3_3") == "LIG"
    @test _elm_type("DOC_MAPK_1") == "DOC"

    sequence = "MAPPLPPKAAPPLPPK"
    classes = [(identifier = "LIG_SH3_test", regex = r"P..P", probability = 0.01),
        (identifier = "LIG_Nterm", regex = r"^MA", probability = NaN)]
    in_region = [i in 2:8 for i in 1:length(sequence)]
    # P..P at 3-6 and 4-7 (overlapping) are inside 2-8; 11-14 and 12-15 are
    # outside; ^MA (1-2) starts before the region.
    @test _regex_matches_in_region(sequence, classes, in_region) ==
          [("LIG_SH3_test", 3, 6), ("LIG_SH3_test", 4, 7)]
    @test isempty(_regex_matches_in_region(sequence, classes, falses(length(sequence))))

    @test _region_length(in_region, 5) == 7
    @test _region_length(in_region, 1) == 0
    @test _chance_match_confidence(0.01, 50) ≈ exp(-0.5)
    @test _chance_match_confidence(NaN, 50) == 1.0
    @test _chance_match_confidence(0.0001, 10) > _chance_match_confidence(0.01, 10)
end

@testitem "SLiM labels from ELM instances and regexes" begin
    using Test
    using IDRBindingDataset.DataFrames
    using IDRBindingDataset: build_slim_labels_table, _parse_label_vector

    # P1: binding region 9-14 contains "RPLPPL" (LIG regex R.LP.L at 9-14).
    dataset = DataFrame(protein_id = ["P1", "P2"], protein_disprot_id = ["DP1", "DP2"],
        sequence = ["MKTAYIAKRPLPPLAAAA", "MAAA"],
        residue_labels = ["000011112222220000", "0011"])
    elm_index = DataFrame(ELMIdentifier = ["LIG_test", "MOD_test", "DOC_rare"],
        Regex = ["R.LP.L", "AA", "WWWW"], Probability = ["0.001", "0.1", "0.2"])
    elm_instances = DataFrame(
        ELMIdentifier = ["DOC_rare", "LIG_test", "MOD_test", "LIG_test"],
        Primary_Acc = ["P1", "P1", "P1", "P2"], Accessions = ["P1", "P1", "P1", "P2 Q9"],
        Start = ["6", "16", "5", "1"], End = ["8", "17", "8", "9"],
        InstanceLogic = ["true positive", "false positive", "true positive",
            "true positive"])

    table = build_slim_labels_table(dataset, elm_instances, elm_index;
        logger = _ -> nothing)
    @test names(table) == ["protein_disprot_id", "protein_id", "n_instances", "instances",
        "n_regex_matches", "regex_matches", "slim_positions", "Label_SLiM"]
    p1 = table[1, :]
    # Instances: DOC_rare 6-8 kept (disordered residues 5-14); LIG_test false positive and MOD_test (type
    # not selected) removed. Regex: LIG_test at 9-14; MOD "AA" not used.
    @test p1.instances == "DOC_rare:6-8"
    # Regex confidence exp(-0.001 * 6) in the binding region 9-14 (6 residues).
    weight = round(exp(-0.001 * 6); digits = 3)
    @test p1.regex_matches == "LIG_test:9-14=$(weight)"
    @test p1.slim_positions == "6-14"
    label = _parse_label_vector(p1.Label_SLiM)
    @test all(==(1.0), label[6:8])              # instance
    @test all(==(weight), label[9:14])          # regex match
    @test label[5] == 0.0                       # disordered, no motif
    @test all(isnan, label[[1:4; 15:18]])       # ordered

    # An instance on ordered residues (2-4), or straddling the border (3-6), is not used.
    for (start, stop) in (("2", "4"), ("3", "6"))
        ordered = copy(elm_instances)
        ordered.Start[1], ordered.End[1] = start, stop
        result = build_slim_labels_table(dataset, ordered, elm_index;
            logger = _ -> nothing)
        @test result.n_instances[1] == 0
        @test result.slim_positions[1] == "9-14"
        @test result.regex_matches[1] == "LIG_test:9-14=$(weight)"
    end

    # P2: instance outside the sequence (1-9 on 4 residues) is ignored.
    p2 = table[2, :]
    @test p2.n_instances == 0 && ismissing(p2.slim_positions)
    @test isequal(_parse_label_vector(p2.Label_SLiM), [NaN, NaN, 0.0, 0.0])

    # max_probability skips permissive classes; elm_types selects class types.
    strict = build_slim_labels_table(dataset, elm_instances, elm_index;
        max_probability = 0.0001, logger = _ -> nothing)
    @test strict.n_regex_matches[1] == 0
    with_mod = build_slim_labels_table(dataset, elm_instances, elm_index;
        elm_types = ("MOD",), logger = _ -> nothing)
    @test with_mod.instances[1] == "MOD_test:5-8"
    @test with_mod.n_regex_matches[1] == 0          # no "AA" in the binding region

    # Without weighting, a regex match counts 1.
    unweighted = build_slim_labels_table(dataset, elm_instances, elm_index;
        weight_by_probability = false, logger = _ -> nothing)
    @test all(==(1.0), _parse_label_vector(unweighted.Label_SLiM[1])[9:14])

    # A permissive class (high probability) in the same region counts less.
    permissive = copy(elm_index)
    permissive.Probability[1] = "0.2"
    low = build_slim_labels_table(dataset, elm_instances, permissive;
        logger = _ -> nothing)
    @test _parse_label_vector(low.Label_SLiM[1])[9] == round(exp(-0.2 * 6); digits = 3)
end
