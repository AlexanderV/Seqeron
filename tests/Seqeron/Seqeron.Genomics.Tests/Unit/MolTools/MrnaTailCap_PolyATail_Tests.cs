// MRNA-TAIL-CAP-001 - poly(A) tail design: builder, template encoding, analysis (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/MRNA-TAIL-CAP-001-Evidence.md
// TestSpec: tests/TestSpecs/MRNA-TAIL-CAP-001.md
// Oracle:   tools/review/oracles/B32/mrna_tail_cap_oracle.py (TestData/MrnaTailCap/mrna_tail_cap_oracle.jsonl.gz; Biopython 1.89 + rule re-implementation)
// Source: EP 3 167 059 B1 (A30L70, linker GCATATGACT). https://data.epo.org/publication-server/rest/v1.2/patents/EP3167059NWB1/document.html
//         BioNTech BNT162b2 3.2.S.1.2 (UK FOI 22-1116), A30L70 nt 4159..4268.
//         Trepotec Z et al. (2019) RNA 25:507. https://doi.org/10.1261/rna.069286.118
//         Holtkamp S et al. (2006) Blood 108:4009. https://doi.org/10.1182/blood-2006-04-015024

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

[TestFixture]
public class MrnaTailCap_PolyATail_Tests
{
    private const string P = "TAATACGACTCACTATA";

    private static List<JsonElement> RowsOfKind(string kind) =>
        Helpers.OracleData.ReadRows("mrna_tail_cap_oracle.jsonl")
            .Where(r => r.GetProperty("kind").GetString() == kind).ToList();

    private static JsonElement Build(string id) => RowsOfKind("tail_build").Single(r => r.GetProperty("id").GetString() == id);

    private static JsonElement Analyze(string id) => RowsOfKind("tail_analyze").Single(r => r.GetProperty("id").GetString() == id);

    private static string Str(JsonElement row, string name) => row.GetProperty(name).GetString()!;

    private static string[] Codes(PolyATailReport r) => r.Issues.Select(i => i.Code).OrderBy(c => c, StringComparer.Ordinal).ToArray();

    private static string[] ExpectedCodes(JsonElement row) =>
        row.GetProperty("issues").EnumerateArray().Select(e => e.GetString()!).OrderBy(c => c, StringComparer.Ordinal).ToArray();

    private static string BuildFromRow(JsonElement row)
    {
        int[] segs = row.GetProperty("segments").EnumerateArray().Select(e => e.GetInt32()).ToArray();
        string[] spacers = row.GetProperty("spacers").EnumerateArray().Select(e => e.GetString()!).ToArray();
        return MrnaTailCap.BuildSegmentedPolyATail(segs, spacers);
    }

    private static string ReverseComplement(string dna) =>
        new(dna.Reverse().Select(c => c switch { 'A' => 'T', 'T' => 'A', 'C' => 'G', 'G' => 'C', _ => c }).ToArray());

    private static void AssertTailMatchesRow(JsonElement row)
    {
        string id = Str(row, "id");
        PolyATailReport r = MrnaTailCap.AnalyzeTail(Str(row, "tail"));
        Assert.That(r.Length, Is.EqualTo(row.GetProperty("length").GetInt32()), $"{id}: length (oracle)");
        Assert.That(Codes(r), Is.EqualTo(ExpectedCodes(row)), $"{id}: issue code set (oracle, Evidence D)");
        if (!row.TryGetProperty("aRuns", out JsonElement runs)) return;
        Assert.That(r.ARuns, Is.EqualTo(runs.EnumerateArray().Select(e => e.GetInt32()).ToArray()), $"{id}: A-run lengths (oracle)");
        Assert.That(r.LongestARun, Is.EqualTo(row.GetProperty("longestARun").GetInt32()), $"{id}: longest A run (oracle)");
        Assert.That(r.HasOpenThreePrimeEnd, Is.EqualTo(row.GetProperty("terminalA").GetBoolean()), $"{id}: open 3' end (oracle)");
        JsonElement[] elems = row.GetProperty("nonAElements").EnumerateArray().ToArray();
        Assert.That(r.NonAElements, Has.Count.EqualTo(elems.Length), $"{id}: non-A element count (oracle)");
        for (int i = 0; i < elems.Length; i++)
        {
            Assert.That(r.NonAElements[i].Start, Is.EqualTo(elems[i].GetProperty("start").GetInt32()), $"{id}: element {i} start (1-based)");
            Assert.That(r.NonAElements[i].Length, Is.EqualTo(elems[i].GetProperty("length").GetInt32()), $"{id}: element {i} length");
            Assert.That(r.NonAElements[i].Sequence, Is.EqualTo(Str(elems[i], "sequence")), $"{id}: element {i} sequence");
        }
    }

    #region constants

    // M9 / INV-6 - the BNT162b2 linker: GCAUAUGACU, 2G 2C 3U 3A, no run of 4 A (EP3167059 [0026]).
    [Test]
    public void Bnt162b2Linker_Composition_AndNoFourARun()
    {
        string l = MrnaTailCap.Bnt162b2Linker;

        Assert.That(l, Is.EqualTo("GCAUAUGACU"), "S6 (5): linker GCATATGACT in RNA spelling");
        Assert.That(l.Count(c => c == 'G'), Is.EqualTo(2), "S6 (5): 2 G");
        Assert.That(l.Count(c => c == 'C'), Is.EqualTo(2), "S6 (5): 2 C");
        Assert.That(l.Count(c => c == 'U'), Is.EqualTo(3), "S6 (5): 3 U");
        Assert.That(l.Count(c => c == 'A'), Is.EqualTo(3), "S6 (5): 3 A");
        Assert.That(l, Does.Not.Contain("AAAA"), "S6 [0026]: not more than 3 consecutive A");
    }

    #endregion

    #region BuildPolyATail / BuildSegmentedPolyATail / BuildBnt162b2PolyATail

    // M9 - A30 + linker + A70 = 110 nt, equals the oracle row (FOI 22-1116: nt 4159..4268 = 110).
    [Test]
    public void BuildBnt162b2PolyATail_EqualsOracleA30L70()
    {
        string tail = MrnaTailCap.BuildBnt162b2PolyATail();

        Assert.That(tail, Is.EqualTo(Str(Build("bnt162b2-A30L70"), "rna")), "oracle row bnt162b2-A30L70 (S6 (5), S5 (4))");
        Assert.That(tail, Has.Length.EqualTo(4268 - 4159 + 1), "S5 (4): 110 nt");
        Assert.That(tail, Is.EqualTo(new string('A', 30) + "GCAUAUGACU" + new string('A', 70)), "A30 + linker + A70");
    }

    // M10 / INV-1 - segmented formats of Trepotec 2019 (126, 132, 121 nt) and the plain A120.
    [TestCase("trepotec-A120", 120)]
    [TestCase("trepotec-2x60_6", 126)]
    [TestCase("trepotec-3x40_6", 132)]
    [TestCase("trepotec-2x60_1C", 121)]
    [TestCase("trepotec-2x60_1G", 121)]
    [TestCase("trepotec-2x60_1U", 121)]
    [TestCase("bnt162b2-A30L70", 110)]
    public void BuildSegmentedPolyATail_EqualsOracleRows(string id, int length)
    {
        JsonElement row = Build(id);

        string tail = BuildFromRow(row);

        Assert.That(tail, Is.EqualTo(Str(row, "rna")), $"{id}: oracle string (S7 (2))");
        Assert.That(tail, Has.Length.EqualTo(length), $"{id}: INV-1 sum of segments and spacers");
        Assert.That(row.GetProperty("length").GetInt32(), Is.EqualTo(length), $"{id}: oracle length");
    }

    // M10 - a single spacer is reused between all segments (3x40 with one AUGCAU spacer).
    [Test]
    public void BuildSegmentedPolyATail_OneSpacerReused()
    {
        string tail = MrnaTailCap.BuildSegmentedPolyATail(new[] { 40, 40, 40 }, new[] { "AUGCAU" });

        Assert.That(tail, Is.EqualTo(Str(Build("trepotec-3x40_6"), "rna")), "S7 (2): 3 x 40 A with 6-nt spacers (132 nt)");
    }

    // M10 - one segment, no spacers = homopolymer.
    [Test]
    public void BuildSegmentedPolyATail_SingleSegment_NoSpacers_IsHomopolymer()
    {
        string tail = MrnaTailCap.BuildSegmentedPolyATail(new[] { 120 }, Array.Empty<string>());

        Assert.That(tail, Is.EqualTo(new string('A', 120)), "S8/S7: A120 reference tail");
    }

    // M10 - BuildPolyATail(n) = A_n; A120 is the reference length (Holtkamp 2006).
    [TestCase(1)]
    [TestCase(12)]
    [TestCase(120)]
    public void BuildPolyATail_ReturnsAn(int n)
    {
        string tail = MrnaTailCap.BuildPolyATail(n);

        Assert.That(tail, Is.EqualTo(new string('A', n)), "S8: poly(A) of length n, RNA alphabet");
    }

    // M16 - invalid builder arguments.
    [TestCase(0)]
    [TestCase(-1)]
    public void BuildPolyATail_NonPositiveLength_Throws(int n)
    {
        Assert.That(() => MrnaTailCap.BuildPolyATail(n), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(), "input contract: a tail has at least one A");
    }

    [Test]
    public void BuildSegmentedPolyATail_InvalidArguments_Throw()
    {
        Assert.That(() => MrnaTailCap.BuildSegmentedPolyATail(new[] { 60, -1 }, new[] { "G" }), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(), "negative segment");
        Assert.That(() => MrnaTailCap.BuildSegmentedPolyATail(new[] { 60, 0 }, new[] { "G" }), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(), "empty segment (S7 (2): segments are runs of A)");
        Assert.That(() => MrnaTailCap.BuildSegmentedPolyATail(Array.Empty<int>(), Array.Empty<string>()), NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "empty segment list");
        Assert.That(() => MrnaTailCap.BuildSegmentedPolyATail(new[] { 40, 40, 40 }, new[] { "G", "C", "U" }), NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "spacer count must be 1 or segments-1");
        Assert.That(() => MrnaTailCap.BuildSegmentedPolyATail(new[] { 40, 40 }, new[] { "G", "C" }), NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "2 spacers for 2 segments");
        Assert.That(() => MrnaTailCap.BuildSegmentedPolyATail(new[] { 60, 60 }, new[] { "GXG" }), NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "spacer with a non-ACGU character");
    }

    [Test]
    public void BuildSegmentedPolyATail_NullArguments_Throw()
    {
        Assert.That(() => MrnaTailCap.BuildSegmentedPolyATail(null!, new[] { "G" }), NUnit.Framework.Throws.TypeOf<ArgumentNullException>());
        Assert.That(() => MrnaTailCap.BuildSegmentedPolyATail(new[] { 60, 60 }, null!), NUnit.Framework.Throws.TypeOf<ArgumentNullException>());
    }

    #endregion

    #region ToCodingStrandDna / ToTemplateStrandDna

    // M11 / INV-2 - coding strand has T for U; template strand is the reverse complement (poly(T) 5'->3').
    [Test]
    public void TemplateEncoding_A30L70_HandComputation()
    {
        string rna = MrnaTailCap.BuildBnt162b2PolyATail();

        string coding = MrnaTailCap.ToCodingStrandDna(rna);
        string template = MrnaTailCap.ToTemplateStrandDna(rna);

        Assert.That(coding, Is.EqualTo(new string('A', 30) + "GCATATGACT" + new string('A', 70)), "U -> T (S6 (5): GCATATGACT)");
        Assert.That(template, Is.EqualTo(new string('T', 70) + "AGTCATATGC" + new string('T', 30)),
            "reverse complement of A30 GCATATGACT A70 = T70 AGTCATATGC T30 (hand computation, Evidence section C (3))");
    }

    [TestCase("bnt162b2-A30L70")]
    [TestCase("trepotec-A120")]
    [TestCase("trepotec-2x60_6")]
    [TestCase("trepotec-3x40_6")]
    [TestCase("trepotec-2x60_1C")]
    [TestCase("trepotec-2x60_1G")]
    [TestCase("trepotec-2x60_1U")]
    public void TemplateEncoding_EqualsOracle(string id)
    {
        JsonElement row = Build(id);
        string rna = Str(row, "rna");

        Assert.That(MrnaTailCap.ToCodingStrandDna(rna), Is.EqualTo(Str(row, "codingStrandDna")), $"{id}: coding strand (Biopython oracle)");
        Assert.That(MrnaTailCap.ToTemplateStrandDna(rna), Is.EqualTo(Str(row, "templateStrandDna")), $"{id}: template strand (Biopython reverse complement)");
    }

    // S4 / INV-2 / INV-1 - on every oracle tail_build row.
    [Test]
    public void TemplateEncoding_Invariants_HoldOnAllBuildRows()
    {
        foreach (JsonElement row in RowsOfKind("tail_build"))
        {
            string id = Str(row, "id");
            string rna = BuildFromRow(row);

            string coding = MrnaTailCap.ToCodingStrandDna(rna);
            string template = MrnaTailCap.ToTemplateStrandDna(rna);

            Assert.That(coding, Does.Not.Contain("U"), $"{id}: INV-2 no U in DNA");
            Assert.That(template, Has.Length.EqualTo(coding.Length), $"{id}: INV-2 equal lengths");
            Assert.That(ReverseComplement(template), Is.EqualTo(coding), $"{id}: INV-2 Watson-Crick complementarity");
            Assert.That(rna.Length, Is.EqualTo(row.GetProperty("segments").EnumerateArray().Sum(e => e.GetInt32()) + SpacerTotal(row)),
                $"{id}: INV-1 length = segments + spacers");
        }
    }

    private static int SpacerTotal(JsonElement row)
    {
        int segs = row.GetProperty("segments").GetArrayLength();
        string[] spacers = row.GetProperty("spacers").EnumerateArray().Select(e => e.GetString()!).ToArray();
        if (spacers.Length == 0) return 0;
        return spacers.Length == 1 ? spacers[0].Length * (segs - 1) : spacers.Sum(s => s.Length);
    }

    [Test]
    public void TemplateEncoding_NullArguments_Throw()
    {
        Assert.That(() => MrnaTailCap.ToCodingStrandDna(null!), NUnit.Framework.Throws.TypeOf<ArgumentNullException>());
        Assert.That(() => MrnaTailCap.ToTemplateStrandDna(null!), NUnit.Framework.Throws.TypeOf<ArgumentNullException>());
    }

    #endregion

    #region AnalyzeTail(string)

    // M12 - BNT162b2 tail (RNA and DNA spelling).
    [TestCase("t1-bnt162b2")]
    [TestCase("t8-DNA-input")]
    public void AnalyzeTail_Bnt162b2_LengthRunsLinkerAndOpenEnd(string id)
    {
        JsonElement row = Analyze(id);

        PolyATailReport r = MrnaTailCap.AnalyzeTail(Str(row, "tail"));

        Assert.That(r.Length, Is.EqualTo(110), "S5 (4): 110 nt");
        Assert.That(r.LongestARun, Is.EqualTo(70), "S6 (5): A70");
        Assert.That(r.NonAElements, Has.Count.EqualTo(1), "one linker element");
        Assert.That(r.NonAElements[0].Start, Is.EqualTo(31), "A30 then the linker (1-based)");
        Assert.That(r.NonAElements[0].Length, Is.EqualTo(10));
        Assert.That(r.NonAElements[0].Sequence, Is.EqualTo("GCAUAUGACU"), "S6 (5)");
        Assert.That(r.HasOpenThreePrimeEnd, Is.True, "S6 [0034]: tail ends in A");
        Assert.That(Codes(r), Is.EqualTo(new[] { "LENGTH_BELOW_120" }), "S8: A120 is the reference length; nothing else flagged");
        Assert.That(r.Issues.Single().Severity, Is.EqualTo(IssueSeverity.Info));
        AssertTailMatchesRow(row);
    }

    // M13 - homopolymers: A120 (above the 70 stability reference), A100, A64, A5.
    [TestCase("t2-A120", "LONGEST_A_RUN_ABOVE_70")]
    [TestCase("t11-A100", "LENGTH_BELOW_120,LONGEST_A_RUN_ABOVE_70")]
    [TestCase("t3-A64", "LENGTH_BELOW_120")]
    [TestCase("t4-A5", "LENGTH_BELOW_120,LONGEST_A_RUN_BELOW_12")]
    public void AnalyzeTail_Homopolymers_IssueSets(string id, string expected)
    {
        JsonElement row = Analyze(id);

        PolyATailReport r = MrnaTailCap.AnalyzeTail(Str(row, "tail"));

        Assert.That(Codes(r), Is.EqualTo(expected.Split(',')), $"{id}: S6 (2) / S7 (3, 4) / S8; Evidence A1 for 70");
        Assert.That(r.NonAElements, Is.Empty, $"{id}: homopolymer has no non-A element");
        Assert.That(r.ARuns, Is.EqualTo(new[] { r.Length }), $"{id}: one A run");
        AssertTailMatchesRow(row);
    }

    // S3 - the length info is present for A30L70 and absent for A120; A120 gets only the A>70 warning.
    [Test]
    public void AnalyzeTail_LengthInfo_PresentBelow120_AbsentAt120()
    {
        PolyATailReport a30l70 = MrnaTailCap.AnalyzeTail(MrnaTailCap.BuildBnt162b2PolyATail());
        PolyATailReport a120 = MrnaTailCap.AnalyzeTail(MrnaTailCap.BuildPolyATail(120));

        Assert.That(Codes(a30l70), Does.Contain("LENGTH_BELOW_120"), "S8: A120 reference");
        Assert.That(Codes(a120), Does.Not.Contain("LENGTH_BELOW_120"));
        Assert.That(Codes(a120), Is.EqualTo(new[] { "LONGEST_A_RUN_ABOVE_70" }), "oracle t2-A120");
    }

    // M14 - masked (non-A) 3' end (Holtkamp 2006; EP3167059 [0034]-[0035]).
    [Test]
    public void AnalyzeTail_MaskedThreePrimeEnd()
    {
        JsonElement row = Analyze("t5-masked-end");

        PolyATailReport r = MrnaTailCap.AnalyzeTail(Str(row, "tail"));

        Assert.That(Codes(r), Does.Contain("MASKED_3_PRIME_END"), "S8: unmasked end translated better");
        Assert.That(r.HasOpenThreePrimeEnd, Is.False);
        Assert.That(r.NonAElements[^1].Start, Is.EqualTo(111), "GCUAGC after A30 L A70 starts at 111");
        Assert.That(r.NonAElements[^1].Sequence, Is.EqualTo("GCUAGC"));
        Assert.That(Codes(r), Does.Contain("NON_A_ELEMENT_OUTSIDE_21_80"), "S6 [0020]: element at 111 is outside 21..80 (A2)");
        Assert.That(Codes(r), Does.Contain("NON_A_ELEMENT_FOLLOWED_BY_FEWER_THAN_20_A"), "S6 [0022]: 0 A after the element");
        AssertTailMatchesRow(row);
    }

    // M15 - linker position and flank rules, corpus rows t9, t10, t13, t14 and the Trepotec spacer t12.
    [TestCase("t9-early-linker")]
    [TestCase("t10-late-linker")]
    [TestCase("t13-short-after")]
    [TestCase("t14-two-linkers")]
    [TestCase("t12-trepotec-2x60_6")]
    public void AnalyzeTail_LinkerPositionAndFlankRules_MatchOracle(string id)
    {
        AssertTailMatchesRow(Analyze(id));
    }

    // M15 - explicit expectations (EP3167059 [0020]-[0022], A2).
    [Test]
    public void AnalyzeTail_LinkerTooEarly_OutsideWindowAndShortFlank()
    {
        PolyATailReport r = MrnaTailCap.AnalyzeTail(Str(Analyze("t9-early-linker"), "tail"));

        Assert.That(r.NonAElements.Single().Start, Is.EqualTo(11), "A10 then the linker");
        Assert.That(Codes(r), Is.EqualTo(new[] { "LONGEST_A_RUN_ABOVE_70", "NON_A_ELEMENT_OUTSIDE_21_80", "NON_A_ELEMENT_PRECEDED_BY_FEWER_THAN_20_A" }),
            "S6 [0020]-[0021]; oracle t9");
    }

    [Test]
    public void AnalyzeTail_LinkerTooLate_OutsideWindow()
    {
        PolyATailReport r = MrnaTailCap.AnalyzeTail(Str(Analyze("t10-late-linker"), "tail"));

        Assert.That(r.NonAElements.Single().Start, Is.EqualTo(86), "A85 then the linker");
        Assert.That(Codes(r), Is.EqualTo(new[] { "LONGEST_A_RUN_ABOVE_70", "NON_A_ELEMENT_OUTSIDE_21_80" }), "S6 [0020]; oracle t10");
    }

    [Test]
    public void AnalyzeTail_TwoLinkers_TwoElements_NoFlankWarning()
    {
        PolyATailReport r = MrnaTailCap.AnalyzeTail(Str(Analyze("t14-two-linkers"), "tail"));

        Assert.That(r.NonAElements.Select(e => e.Start), Is.EqualTo(new[] { 31, 71 }), "oracle t14: A30 L A30 L A30");
        Assert.That(Codes(r), Is.EqualTo(new[] { "LENGTH_BELOW_120" }), "both elements inside 21..80 with 30 A on each side");
    }

    // M15 / S1 / INV-3 - Trepotec spacer AUGCAU: its A's merge with the neighbouring A segments (ASSUMPTION A-API).
    [Test]
    public void AnalyzeTail_TrepotecSpacerWithA_MergesIntoNeighbouringRuns()
    {
        PolyATailReport r = MrnaTailCap.AnalyzeTail(MrnaTailCap.BuildSegmentedPolyATail(new[] { 60, 60 }, new[] { "AUGCAU" }));

        Assert.That(r.Length, Is.EqualTo(126), "S7 (2): 2 x 60 + 6");
        Assert.That(r.NonAElements.Single().Start, Is.EqualTo(62), "oracle t12: spacer A joins the first run, element UGCAU starts at 62");
        Assert.That(r.NonAElements.Single().Sequence, Is.EqualTo("UGCAU"));
        Assert.That(r.Issues, Is.Empty, "oracle t12: Trepotec 2x60_6 passes every rule");
    }

    // S1 - single G spacer between 2 x 60 A (S7: 0 % recombination): element G at 61, 60 A on each side, no flank warning.
    [Test]
    public void AnalyzeTail_SingleGSpacer_RoundTrip()
    {
        string tail = MrnaTailCap.BuildSegmentedPolyATail(new[] { 60, 60 }, new[] { "G" });

        PolyATailReport r = MrnaTailCap.AnalyzeTail(tail);

        Assert.That(r.Length, Is.EqualTo(121), "INV-3 / INV-1");
        PolyAElement e = r.NonAElements.Single();
        Assert.That(e.Start, Is.EqualTo(61), "60 A then G");
        Assert.That(e.Length, Is.EqualTo(1));
        Assert.That(e.Sequence, Is.EqualTo("G"));
        Assert.That(r.ARuns, Is.EqualTo(new[] { 60, 60 }), "two 60-A runs");
        Assert.That(Codes(r), Is.Empty, "S7 (3): inside 21..80 with 60 A each side, length >= 120");
    }

    // M16 - empty and invalid input are Errors.
    [Test]
    public void AnalyzeTail_Empty_ErrorEmptyTail()
    {
        PolyATailReport r = MrnaTailCap.AnalyzeTail("");

        Assert.That(Codes(r), Is.EqualTo(new[] { "EMPTY_TAIL" }), "oracle t6-empty");
        Assert.That(r.Issues.Single().Severity, Is.EqualTo(IssueSeverity.Error));
        Assert.That(r.Length, Is.EqualTo(0));
        AssertTailMatchesRow(Analyze("t6-empty"));
    }

    [Test]
    public void AnalyzeTail_InvalidCharacters_ErrorInvalidCharacter()
    {
        JsonElement row = Analyze("t7-invalid");

        PolyATailReport r = MrnaTailCap.AnalyzeTail(Str(row, "tail"));

        Assert.That(Codes(r), Is.EqualTo(new[] { "INVALID_CHARACTER" }), "oracle t7-invalid: characters other than A, C, G, U/T");
        Assert.That(r.Issues.Single().Severity, Is.EqualTo(IssueSeverity.Error));
        AssertTailMatchesRow(row);
    }

    [Test]
    public void AnalyzeTail_Null_Throws()
    {
        Assert.That(() => MrnaTailCap.AnalyzeTail(null!), NUnit.Framework.Throws.TypeOf<ArgumentNullException>());
    }

    // INV-5 - T/U spelling and case do not change the report.
    [Test]
    public void AnalyzeTail_CaseAndThymineSpelling_DoNotChangeReport()
    {
        string rna = MrnaTailCap.BuildBnt162b2PolyATail();

        PolyATailReport upper = MrnaTailCap.AnalyzeTail(rna);
        PolyATailReport dna = MrnaTailCap.AnalyzeTail(rna.Replace('U', 'T'));
        PolyATailReport lower = MrnaTailCap.AnalyzeTail(rna.ToLowerInvariant());

        foreach (PolyATailReport r in new[] { dna, lower })
        {
            Assert.That(r.Length, Is.EqualTo(upper.Length), "INV-5");
            Assert.That(r.ARuns, Is.EqualTo(upper.ARuns), "INV-5");
            Assert.That(r.LongestARun, Is.EqualTo(upper.LongestARun), "INV-5");
            Assert.That(r.NonAElements.Select(e => (e.Start, e.Length, e.Sequence)), Is.EqualTo(upper.NonAElements.Select(e => (e.Start, e.Length, e.Sequence))),
                "INV-5: element strings reported in upper-case RNA spelling");
            Assert.That(Codes(r), Is.EqualTo(Codes(upper)), "INV-5");
        }
    }

    // INV-3 / S4 - the sum of A-run lengths equals the number of A; elements cover every non-A position.
    [Test]
    public void AnalyzeTail_Coverage_Invariant_OnBuildRows()
    {
        foreach (JsonElement row in RowsOfKind("tail_build"))
        {
            string id = Str(row, "id");
            string tail = BuildFromRow(row);

            PolyATailReport r = MrnaTailCap.AnalyzeTail(tail);

            Assert.That(r.Length, Is.EqualTo(tail.Length), $"{id}: INV-3 length");
            Assert.That(r.ARuns.Sum(), Is.EqualTo(tail.Count(c => c == 'A')), $"{id}: INV-3 every A lies in exactly one run");
            var covered = new HashSet<int>();
            foreach (PolyAElement e in r.NonAElements)
                for (int i = e.Start; i < e.Start + e.Length; i++)
                    Assert.That(covered.Add(i), Is.True, $"{id}: INV-3 elements do not overlap");
            for (int i = 1; i <= tail.Length; i++)
                if (tail[i - 1] != 'A')
                    Assert.That(covered, Does.Contain(i), $"{id}: INV-3 non-A position {i} belongs to an element");
        }
    }

    // C1 - corpus guard: every oracle tail_analyze row.
    [Test]
    public void AnalyzeTail_AllOracleRows_Match()
    {
        List<JsonElement> rows = RowsOfKind("tail_analyze");

        Assert.That(rows, Has.Count.EqualTo(14), "TestSpec section 4: 14 tail_analyze rows");
        foreach (JsonElement row in rows)
            AssertTailMatchesRow(row);
    }

    // C2 - A_n L A70: the leading-flank warnings disappear exactly at n = 20 (EP3167059 [0020]-[0021]).
    [Test]
    public void AnalyzeTail_LeadingARun_ThresholdAt20()
    {
        for (int n = 1; n <= 25; n++)
        {
            PolyATailReport r = MrnaTailCap.AnalyzeTail(new string('A', n) + MrnaTailCap.Bnt162b2Linker + new string('A', 70));
            string[] codes = Codes(r);

            Assert.That(codes.Contains("NON_A_ELEMENT_PRECEDED_BY_FEWER_THAN_20_A"), Is.EqualTo(n < 20), $"n={n}: S6 [0021] fewer than 20 A before");
            Assert.That(codes.Contains("NON_A_ELEMENT_OUTSIDE_21_80"), Is.EqualTo(n < 20), $"n={n}: S6 [0020] element must start at >= 21 (A2)");
        }
    }

    #endregion

    #region AnalyzeTemplate(string, CapAnalogue?, int)

    // S2 - start and tail of a template: promoter + AG start + body + A30L70 tail.
    [Test]
    public void AnalyzeTemplate_StartAndTail_Combined()
    {
        string tail = MrnaTailCap.ToCodingStrandDna(MrnaTailCap.BuildBnt162b2PolyATail());
        string template = P + "AGGCCACCATGGCT" + tail;

        TailCapTemplateReport r = MrnaTailCap.AnalyzeTemplate(template, MrnaTailCap.CleanCapAG, 110);

        Assert.That(r.Start.IsCompatible, Is.True, "S1 (2): AG start with CleanCap AG");
        Assert.That(r.Start.Issues, Is.Empty);
        Assert.That(r.Tail.Length, Is.EqualTo(110), "tail length from the caller (A3)");
        Assert.That(r.Tail.NonAElements.Single().Sequence, Is.EqualTo("GCAUAUGACU"), "S6 (5)");
        Assert.That(Codes(r.Tail), Is.EqualTo(new[] { "LENGTH_BELOW_120" }), "oracle t1-bnt162b2");
        Assert.That(r.Tail.HasOpenThreePrimeEnd, Is.True);
    }

    // S2 - a template whose last nucleotide is not A gives the masked-end warning (Holtkamp 2006; EP3167059 [0034]).
    [Test]
    public void AnalyzeTemplate_NonAEnd_MaskedEndWarning()
    {
        string tail = new string('A', 109) + "C";
        string template = P + "AGGCCACC" + tail;

        TailCapTemplateReport r = MrnaTailCap.AnalyzeTemplate(template, MrnaTailCap.CleanCapAG, 110);

        Assert.That(r.Tail.HasOpenThreePrimeEnd, Is.False, "S8: last nucleotide C is not A");
        Assert.That(Codes(r.Tail), Does.Contain("MASKED_3_PRIME_END"), "S8, S6 [0034]");
    }

    [Test]
    public void AnalyzeTemplate_NullTemplate_Throws()
    {
        Assert.That(() => MrnaTailCap.AnalyzeTemplate(null!, MrnaTailCap.CleanCapAG, 110), NUnit.Framework.Throws.TypeOf<ArgumentNullException>());
    }

    #endregion
}
