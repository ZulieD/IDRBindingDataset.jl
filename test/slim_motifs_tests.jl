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

    # P1: disordered 5-15, binding region 9-15 (7 residues) contains "RPLPPL"
    # (LIG regex R.LP.L at 9-14).
    dataset = DataFrame(protein_id = ["P1", "P2"], protein_disprot_id = ["DP1", "DP2"],
        sequence = ["MKTAYIAKRPLPPLAAAA", "MAAA"],
        residue_labels = ["000011112222222000", "0011"])
    elm_index = DataFrame(ELMIdentifier = ["LIG_test", "MOD_test", "DOC_rare"],
        Regex = ["R.LP.L", "AA", "WWWW"], Probability = ["0.001", "0.1", "0.2"])
    elm_instances = DataFrame(
        ELMIdentifier = ["DOC_rare", "LIG_test", "MOD_test", "LIG_test"],
        Primary_Acc = ["P1", "P1", "P1", "P2"], Accessions = ["P1", "P1", "P1", "P2 Q9"],
        Start = ["11", "16", "9", "1"], End = ["13", "17", "12", "9"],
        InstanceLogic = ["true positive", "false positive", "true positive",
            "true positive"])

    table = build_slim_labels_table(dataset, elm_instances, elm_index;
        logger = _ -> nothing)
    @test names(table) == ["protein_disprot_id", "protein_id", "n_instances", "instances",
        "n_regex_matches", "regex_matches", "slim_positions", "Label_SLiM"]
    p1 = table[1, :]
    # Instances: DOC_rare 11-13 kept (binding region); LIG_test false positive and
    # MOD_test (type not selected) removed. Regex: LIG_test at 9-14; MOD "AA" not used.
    @test p1.instances == "DOC_rare:11-13"
    # Regex confidence exp(-0.001 * 7) in the binding region 9-15 (7 residues).
    weight = round(exp(-0.001 * 7); digits = 3)
    @test p1.regex_matches == "LIG_test:9-14=$(weight)"
    @test p1.slim_positions == "9-14"
    label = _parse_label_vector(p1.Label_SLiM)
    @test all(==(1.0), label[11:13])            # instance
    @test all(==(weight), label[[9, 10, 14]])   # regex match only
    @test label[15] == 0.0                      # binding residue, no motif
    @test all(isnan, label[[1:8; 16:18]])       # outside the binding region

    # Instances outside the binding region (disordered 6-8, ordered 2-4) or
    # straddling its border (7-10) are not used.
    for (start, stop) in (("6", "8"), ("2", "4"), ("7", "10"))
        outside = copy(elm_instances)
        outside.Start[1], outside.End[1] = start, stop
        result = build_slim_labels_table(dataset, outside, elm_index;
            logger = _ -> nothing)
        @test result.n_instances[1] == 0
        @test result.slim_positions[1] == "9-14"
    end

    # P2: no binding region (instance 1-9 is also outside the sequence).
    p2 = table[2, :]
    @test p2.n_instances == 0 && ismissing(p2.slim_positions)
    @test all(isnan, _parse_label_vector(p2.Label_SLiM))

    # max_probability skips permissive classes; elm_types selects class types.
    strict = build_slim_labels_table(dataset, elm_instances, elm_index;
        max_probability = 0.0001, logger = _ -> nothing)
    @test strict.n_regex_matches[1] == 0
    with_mod = build_slim_labels_table(dataset, elm_instances, elm_index;
        elm_types = ("MOD",), logger = _ -> nothing)
    @test with_mod.instances[1] == "MOD_test:9-12"
    @test with_mod.n_regex_matches[1] == 0          # "AA" (15-16) leaves the region

    # Without weighting, a regex match counts 1.
    unweighted = build_slim_labels_table(dataset, elm_instances, elm_index;
        weight_by_probability = false, logger = _ -> nothing)
    @test all(==(1.0), _parse_label_vector(unweighted.Label_SLiM[1])[9:14])

    # A permissive class (high probability) in the same region counts less.
    permissive = copy(elm_index)
    permissive.Probability[1] = "0.2"
    low = build_slim_labels_table(dataset, elm_instances, permissive;
        logger = _ -> nothing)
    @test _parse_label_vector(low.Label_SLiM[1])[9] == round(exp(-0.2 * 7); digits = 3)
end
