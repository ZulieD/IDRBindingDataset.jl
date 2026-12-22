@testitem "Structure quality: decisions and reference" begin
    using Test
    using IDRBindingDataset.DataFrames
    using IDRBindingDataset: STRUCTURE_QUALITY_MAX_RESOLUTION, _quality_method_group,
                             _quality_robust_reference, structure_quality_decision,
                             structure_quality_metric, structure_quality_reference

    @test _quality_method_group("X-RAY DIFFRACTION") == "xray"
    @test _quality_method_group("ELECTRON MICROSCOPY") == "em"
    @test _quality_method_group("SOLUTION NMR") == "nmr"
    @test _quality_method_group(missing) == "missing"

    # No resolution: kept. Below the threshold: kept. Above: reviewed with the
    # measure of the method.
    @test structure_quality_decision("SOLUTION NMR", missing) == "validated_no_resolution"
    @test structure_quality_decision("X-RAY DIFFRACTION", 2.0) == "validated_resolution"
    @test structure_quality_decision("X-RAY DIFFRACTION", STRUCTURE_QUALITY_MAX_RESOLUTION) ==
          "bfactor_review"
    @test structure_quality_decision("ELECTRON MICROSCOPY", 3.5) == "qscore_review"
    @test structure_quality_decision("ELECTRON MICROSCOPY", 3.5; max_resolution = 4.0) ==
          "validated_resolution"
    @test structure_quality_metric("qscore_review") == "qscore"
    @test structure_quality_metric("bfactor_review") == "bfactor"
    @test structure_quality_metric("validated_resolution") == ""

    # The outlier removal of Smith et al. (2003) drops the extreme value.
    reference = _quality_robust_reference([10.0, 11.0, 10.5, 9.5, 10.2, 400.0])
    @test reference.n_outliers == 1
    @test reference.mean ≈ 10.24 atol=0.01
    # Fewer than three values, or no spread: no reference.
    @test isnan(_quality_robust_reference([1.0, 2.0]).sd)
    @test isnan(_quality_robust_reference(fill(3.0, 10)).sd)

    # Reference intervals: central 90 % of the validated structures of each
    # measure (the reviewed ones are not part of their own reference).
    structures = DataFrame(
        decision = vcat(fill("validated_resolution", 21), ["bfactor_review"]),
        status = fill("read", 22), metric = vcat(fill("bfactor", 21), ["bfactor"]),
        z_order = vcat(Float64.(0:20) ./ 10, [9.9]))
    intervals = structure_quality_reference(structures)
    @test intervals.metric == ["bfactor", "qscore"]
    @test intervals.n_reference == [21, 0]
    @test intervals.median[1] ≈ 1.0
    @test intervals.low[1] ≈ 0.1
    @test intervals.high[1] ≈ 1.9
    @test ismissing(intervals.low[2])
end

@testitem "Structure quality: one-sided verdicts" begin
    using Test
    using IDRBindingDataset.DataFrames
    using IDRBindingDataset: structure_quality_lookup, structure_quality_verdict

    reference = DataFrame(metric = ["bfactor", "qscore"], n_reference = [50, 40],
        median = [0.0, 0.0], low = [-1.0, -1.0], high = [1.0, 1.0])
    row(; decision = "bfactor_review", metric = "bfactor", z_order = 0.0,
        status = "read") = (decision = decision, metric = metric, z_order = z_order,
        status = status)

    # Validated structures are kept whatever their measure.
    @test structure_quality_verdict(row(; decision = "validated_resolution",
        z_order = 5.0), reference) == ("accepted", "validated_resolution")
    @test first(structure_quality_verdict(
        row(; decision = "validated_no_resolution", metric = "", z_order = missing,
            status = "not_read"), reference)) == "accepted"

    # B-factors: only the upper bound is a defect (mobile ordered residues).
    @test structure_quality_verdict(row(; z_order = 1.5), reference) ==
          ("discarded", "bfactor_above_p95")
    @test structure_quality_verdict(row(; z_order = -3.0), reference) ==
          ("accepted", "bfactor_inside_central_90")
    # Q-scores: only the lower bound is a defect (poorly resolved residues).
    qscore(z) = row(; decision = "qscore_review", metric = "qscore", z_order = z)
    @test structure_quality_verdict(qscore(-1.5), reference) ==
          ("discarded", "qscore_below_p5")
    @test structure_quality_verdict(qscore(3.0), reference) ==
          ("accepted", "qscore_inside_central_90")
    # Nothing measured: not evaluable.
    @test structure_quality_verdict(
        row(; z_order = missing, status = "no_validation_report"), reference) ==
          ("not_evaluable", "no_validation_report")
    # Nothing to judge: no ordered residue, or too few of them. The verdict
    # stays not_evaluable and the reason says why (21_aggregated_labels.jl
    # keeps those).
    @test structure_quality_verdict(
        row(; z_order = missing, status = "no_order_residues"), reference) ==
          ("not_evaluable", "no_order_residues")
    @test structure_quality_verdict(
        row(; z_order = missing, status = "read"), reference) ==
          ("not_evaluable", "too_few_order_residues")
    empty_reference = DataFrame(metric = ["bfactor"], n_reference = [0],
        median = [missing], low = [missing], high = [missing])
    @test structure_quality_verdict(row(), empty_reference) ==
          ("not_evaluable", "no_reference_structures")

    lookup = structure_quality_lookup(DataFrame(protein_id = ["P1", "P2"],
        PDB = ["1ABC", "2bcd"], verdict = ["accepted", "discarded"],
        reason = ["bfactor_inside_central_90", "qscore_below_p5"]))
    @test lookup[("P1", "1abc")] == ("accepted", "bfactor_inside_central_90")
    @test lookup[("P2", "2bcd")] == ("discarded", "qscore_below_p5")
end

@testitem "Structure quality: reason to drop a PDB entry" begin
    using Test
    using IDRBindingDataset: QUALITY_NO_ORDER_REASONS, _pdb_quality_reason,
                             structure_order_median_z

    entry(chain, number, value) = (chain = chain, number = string(number),
        value = Float64(value))
    row = (protein_id = "P1", chains = "A", partner_chains = "B")
    @test_throws ArgumentError structure_order_median_z([entry("A", 1, 10.0)], row,
        Dict{String, Any}(), [0, 0, 0]; best = :other)

    # The verdict of script 20 replaces the resolution filter for the entries
    # the table covers.
    quality = Dict(("P1", "1abc") => ("accepted", "bfactor_inside_central_90"),
        ("P1", "2bcd") => ("discarded", "bfactor_above_p95"),
        ("P1", "3cde") => ("discarded", "qscore_below_p5"),
        ("P1", "4def") => ("not_evaluable", "no_validation_report"),
        ("P1", "5efg") => ("not_evaluable", "no_order_residues"),
        ("P1", "6fgh") => ("not_evaluable", "too_few_order_residues"))
    contacts_row(pdb; resolution = 3.5, category = "resolved") = (protein_id = "P1",
        PDB = pdb, resolution = resolution, quality_category = category)
    @test _pdb_quality_reason(contacts_row("1ABC"), quality) === nothing
    @test _pdb_quality_reason(contacts_row("2BCD"), quality) == "low_quality_bfactor"
    @test _pdb_quality_reason(contacts_row("3CDE"), quality) == "low_quality_qscore"
    @test _pdb_quality_reason(contacts_row("4DEF"), quality) == "quality_not_evaluable"
    # Not judged for want of ordered residues: kept as an exception, unless
    # those reasons are dropped on purpose.
    @test _pdb_quality_reason(contacts_row("5EFG"), quality) === nothing
    @test _pdb_quality_reason(contacts_row("6FGH"), quality) === nothing
    @test _pdb_quality_reason(contacts_row("5EFG"), quality;
        drop_reasons = QUALITY_NO_ORDER_REASONS) == "quality_no_order_residues"
    @test _pdb_quality_reason(contacts_row("5EFG"), quality; accept_reasons = ()) ==
          "quality_not_evaluable"
    @test _pdb_quality_reason(contacts_row("1ABC"), quality;
        drop_reasons = QUALITY_NO_ORDER_REASONS) === nothing
    # Every unjudged structure kept (--keep_quality_not_evaluable).
    @test _pdb_quality_reason(contacts_row("4DEF"), quality;
        accept_not_evaluable = true) === nothing
    # An entry the table does not cover falls back to the resolution filter.
    @test _pdb_quality_reason(contacts_row("9ZZZ"), quality) == "low_quality"
    @test _pdb_quality_reason(contacts_row("9ZZZ"; resolution = 1.5), quality) === nothing
    @test _pdb_quality_reason(contacts_row("9ZZZ"; resolution = 1.5), nothing) === nothing
    @test _pdb_quality_reason(contacts_row("9ZZZ"; category = "no_resolution"),
        nothing) === nothing
    @test _pdb_quality_reason(contacts_row("9ZZZ"; category = "no_resolution"), nothing;
        keep_no_resolution = false) == "low_quality"
end

@testitem "Structure quality: Q-scores of a validation report" begin
    using Test
    using IDRBindingDataset: QSCORE_DEFAULT_ATTRIBUTE, read_validation_qscores

    xml = """
    <wwPDB-validation-information>
      <ModelledSubgroup model="1" chain="A" resnum="10" resname="ALA" Q_score="0.85"/>
      <ModelledSubgroup model="1" chain="A" resnum="11" icode="A" resname="SER" Q_score="0.40"/>
      <ModelledSubgroup model="1" chain="A" resnum="11" icode="A" resname="SER" altcode="B" Q_score="0.10"/>
      <ModelledSubgroup model="1" chain="B" resnum="10" resname="GLY" Q_score="0.60"/>
      <ModelledSubgroup model="2" chain="A" resnum="10" resname="ALA" Q_score="0.99"/>
      <ModelledSubgroup model="1" chain="A" resnum="12" resname="LEU"/>
    </wwPDB-validation-information>
    """
    path = joinpath(mktempdir(), "1abc_validation.xml")
    write(path, xml)
    parsed = read_validation_qscores(path)
    @test parsed.attribute == QSCORE_DEFAULT_ATTRIBUTE
    # First model only, first alternate location only, residues without a
    # Q-score skipped; the insertion code is part of the residue number.
    @test [(e.chain, e.number, e.value) for e in parsed.entries] ==
          [("A", "10", 0.85), ("A", "11A", 0.40), ("B", "10", 0.60)]
    # A report without Q-scores (older report, no map).
    without = joinpath(mktempdir(), "2bcd_validation.xml")
    write(without, """<a><ModelledSubgroup model="1" chain="A" resnum="1"/></a>""")
    @test read_validation_qscores(without).attribute === nothing
end
