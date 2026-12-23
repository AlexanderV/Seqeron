// MRNA-TAIL-CAP-001 - 5' cap compatibility of the IVT transcription start (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/MRNA-TAIL-CAP-001-Evidence.md
// TestSpec: tests/TestSpecs/MRNA-TAIL-CAP-001.md
// Oracle:   tools/review/oracles/B32/mrna_tail_cap_oracle.py (TestData/MrnaTailCap/mrna_tail_cap_oracle.jsonl.gz; Biopython 1.89 parsed records + rule re-implementation)
// Source: Sikorski PJ et al. (2020) NAR 48:1607. https://doi.org/10.1093/nar/gkaa032
//         TriLink CleanCap Reagent AG insert N-7113. https://www.trilinkbiotech.com/media/productattach/n/7/n7113_insert_v3.pdf
//         BioNTech BNT162b2 3.2.S.1.2 (UK FOI 22-1116). https://assets.publishing.service.gov.uk/media/65e702542f2b3bd5107cd85f/FOI_22-1116_-_attachment.pdf
//         Imburgio D et al. (2000) Biochemistry 39:10419. https://doi.org/10.1021/bi000365w
//         Kuzmine I et al. (2003) JBC 278:2819. https://doi.org/10.1074/jbc.M208405200
//         Grudzien-Nogalska E et al. (2007) RNA 13:1745. https://doi.org/10.1261/rna.701307
//         NCBI nuccore OR134577.1, PP544446.1 (T7 promoter, AG, 53-nt 5'-UTR to ATG)

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

[TestFixture]
public class MrnaTailCap_AnalyzeTranscriptionStart_Tests
{
    private const string P = "TAATACGACTCACTATA";

    private static List<JsonElement> StartRows() =>
        Helpers.OracleData.ReadRows("mrna_tail_cap_oracle.jsonl")
            .Where(r => r.GetProperty("kind").GetString() == "start").ToList();

    private static JsonElement Row(string id) =>
        StartRows().Single(r => r.GetProperty("id").GetString() == id);

    private static CapAnalogue? Analogue(JsonElement row)
    {
        if (row.GetProperty("analogue").ValueKind == JsonValueKind.Null) return null;
        return row.GetProperty("analogue").GetString() switch
        {
            "Arca" => MrnaTailCap.Arca,
            "CleanCapAG" => MrnaTailCap.CleanCapAG,
            "CleanCapAG3OMe" => MrnaTailCap.CleanCapAG3OMe,
            "Bnt162b2Analogue" => MrnaTailCap.Bnt162b2Analogue,
            "TrinucleotideGG" => MrnaTailCap.Trinucleotide('G', true),
            "TrinucleotideUG" => MrnaTailCap.Trinucleotide('T', true),
            "TrinucleotideCG" => MrnaTailCap.Trinucleotide('C', true),
            var other => throw new InvalidOperationException($"unknown oracle analogue {other}"),
        };
    }

    private static CapStartAnalysis Run(JsonElement row) =>
        MrnaTailCap.AnalyzeTranscriptionStart(row.GetProperty("template").GetString()!, Analogue(row));

    private static CapType ParseCapType(string s) => Enum.Parse<CapType>(s);

    private static string[] Codes(CapStartAnalysis a) => a.Issues.Select(i => i.Code).OrderBy(c => c, StringComparer.Ordinal).ToArray();

    private static void AssertMatchesRow(JsonElement row)
    {
        string id = row.GetProperty("id").GetString()!;
        CapStartAnalysis a = Run(row);
        Assert.That(a.PromoterIndex, Is.EqualTo(row.GetProperty("promoterIndex").GetInt32()), $"{id}: promoter index (oracle)");
        Assert.That(a.Initiator, Is.EqualTo(row.GetProperty("initiator").GetString()), $"{id}: initiator +1+2 (oracle)");
        Assert.That(a.CapType, Is.EqualTo(ParseCapType(row.GetProperty("capType").GetString()!)), $"{id}: cap type (oracle)");
        Assert.That(a.IsCompatible, Is.EqualTo(row.GetProperty("compatible").GetBoolean()), $"{id}: compatible (oracle)");
        Assert.That(Codes(a), Is.EqualTo(row.GetProperty("issues").EnumerateArray().Select(e => e.GetString()!).OrderBy(c => c, StringComparer.Ordinal).ToArray()),
            $"{id}: issue code set (oracle, Evidence B)");
    }

    #region CapAnalogue statics and Trinucleotide

    // M1 - cap types (Sikorski 2020 Cap0 = m7GpppN, Cap1 = m7GpppNm) and required initiators (TriLink N-7113: 5' AG 3'; ARCA: G).
    [Test]
    public void Analogues_CapTypesAndRequiredInitiators()
    {
        Assert.That(MrnaTailCap.Arca.CapType, Is.EqualTo(CapType.Cap0), "S2/S11: ARCA m2 7,3'-O GpppG yields Cap0");
        Assert.That(MrnaTailCap.Arca.RequiredInitiator, Is.EqualTo("G"), "S11: ARCA needs G as first transcribed nucleotide");
        Assert.That(MrnaTailCap.Arca.Notation, Is.EqualTo("m2 7,3'-O GpppG"), "S2: ARCA notation");

        Assert.That(MrnaTailCap.CleanCapAG.CapType, Is.EqualTo(CapType.Cap1), "S1: CleanCap AG gives Cap 1");
        Assert.That(MrnaTailCap.CleanCapAG.RequiredInitiator, Is.EqualTo("AG"), "S1: template must start 5' AG 3'");
        Assert.That(MrnaTailCap.CleanCapAG.Notation, Is.EqualTo("m7GpppAmG"), "Evidence A-table (S1 (2), S2 (3))");

        Assert.That(MrnaTailCap.CleanCapAG3OMe.CapType, Is.EqualTo(CapType.Cap1), "S1: CleanCap AG (3' OMe) gives Cap 1");
        Assert.That(MrnaTailCap.CleanCapAG3OMe.RequiredInitiator, Is.EqualTo("AG"), "S1: template must start 5' AG 3'");

        Assert.That(MrnaTailCap.Bnt162b2Analogue.CapType, Is.EqualTo(CapType.Cap1), "S5 (1): cap1 analogue");
        Assert.That(MrnaTailCap.Bnt162b2Analogue.RequiredInitiator, Is.EqualTo("AG"), "S5 (2): ApG moiety initiates at the second position");
        Assert.That(MrnaTailCap.Bnt162b2Analogue.Notation, Is.EqualTo("m2 7,3'-O Gppp(m1 2'-O)ApG"), "S5 (1): verbatim notation");
    }

    // M1 / INV-7 - trinucleotide m7GpppN(m)pG: Cap1 with 2'-O-Me, Cap0 without; initiator N + G.
    [Test]
    public void Trinucleotide_AWith2OMe_IsCap1_AndWithout_IsCap0()
    {
        CapAnalogue withMe = MrnaTailCap.Trinucleotide('A', true);
        CapAnalogue without = MrnaTailCap.Trinucleotide('A', false);

        Assert.That(withMe.CapType, Is.EqualTo(CapType.Cap1), "S2: m7GpppAmpG = Cap1");
        Assert.That(without.CapType, Is.EqualTo(CapType.Cap0), "S2: m7GpppApG = Cap0");
        Assert.That(withMe.RequiredInitiator, Is.EqualTo("AG"), "S2 (3): m7GpppN(m)pG, second nucleotide G");
        Assert.That(without.RequiredInitiator, Is.EqualTo("AG"), "S2 (3)");
        Assert.That(withMe.FirstNucleotide, Is.EqualTo('A'), "INV-7");
    }

    // S5 / INV-7 - generic trinucleotides: initiator is FirstNucleotide + G.
    [TestCase('G', false, "GG", CapType.Cap0)]
    [TestCase('G', true, "GG", CapType.Cap1)]
    [TestCase('C', true, "CG", CapType.Cap1)]
    [TestCase('T', true, "TG", CapType.Cap1)]
    public void Trinucleotide_Initiator_IsFirstNucleotidePlusG(char n, bool with2OMe, string initiator, CapType cap)
    {
        CapAnalogue a = MrnaTailCap.Trinucleotide(n, with2OMe);

        Assert.That(a.RequiredInitiator, Is.EqualTo(initiator), "INV-7 / S2 (3): m7GpppN(m)pG");
        Assert.That(a.CapType, Is.EqualTo(cap), "S2 (1)");
        Assert.That(a.FirstNucleotide, Is.EqualTo(n));
    }

    // S5 - an invalid first nucleotide is rejected.
    [TestCase('X')]
    [TestCase('N')]
    [TestCase('1')]
    public void Trinucleotide_InvalidNucleotide_Throws(char n)
    {
        Assert.That(() => MrnaTailCap.Trinucleotide(n, true), NUnit.Framework.Throws.InstanceOf<ArgumentException>(),
            "S2 (3): N must be one of A, C, G, U");
    }

    #endregion

    #region AnalyzeTranscriptionStart(string, CapAnalogue?)

    // M2 - CleanCap AG with the 5' AG 3' initiating sequence is compatible (TriLink N-7113).
    [Test]
    public void AnalyzeTranscriptionStart_CleanCapAG_AgStart_CompatibleNoIssues()
    {
        CapStartAnalysis a = MrnaTailCap.AnalyzeTranscriptionStart(P + "AGGCCACC", MrnaTailCap.CleanCapAG);

        Assert.That(a.Initiator, Is.EqualTo("AG"), "S1 (2): +1+2 = AG");
        Assert.That(a.IsCompatible, Is.True, "S1 (2)");
        Assert.That(a.CapType, Is.EqualTo(CapType.Cap1), "S1 (1)");
        Assert.That(a.Issues, Is.Empty, "oracle s1-AG-cleancap");
        AssertMatchesRow(Row("s1-AG-cleancap"));
    }

    // M3 - CleanCap AG on a standard GGG start: initiator mismatch plus GGG slippage.
    [Test]
    public void AnalyzeTranscriptionStart_CleanCapAG_GggStart_MismatchAndSlippage()
    {
        CapStartAnalysis a = MrnaTailCap.AnalyzeTranscriptionStart(P + "GGGCCACC", MrnaTailCap.CleanCapAG);

        Assert.That(a.IsCompatible, Is.False, "S1 (2): template must start with AG for CleanCap AG");
        Assert.That(Codes(a), Is.EqualTo(new[] { "INITIATOR_MISMATCH", "START_GGG_SLIPPAGE" }), "S1 (2), S9 (GGG slippage); oracle s2-GG-cleancap");
        Assert.That(a.Issues.Single(i => i.Code == "INITIATOR_MISMATCH").Severity, Is.EqualTo(IssueSeverity.Error), "TestSpec issue codes: INITIATOR_MISMATCH is an Error");
        Assert.That(a.Issues.Single(i => i.Code == "START_GGG_SLIPPAGE").Severity, Is.EqualTo(IssueSeverity.Warning), "TestSpec issue codes: START_GGG_SLIPPAGE is a Warning");
        AssertMatchesRow(Row("s2-GG-cleancap"));
    }

    // M4 - ARCA needs G first (Grudzien-Nogalska 2007, Sikorski 2020); AG start is a mismatch.
    [Test]
    public void AnalyzeTranscriptionStart_Arca_PlusOneRule()
    {
        CapStartAnalysis ggg = MrnaTailCap.AnalyzeTranscriptionStart(P + "GGGCCACC", MrnaTailCap.Arca);
        CapStartAnalysis gga = MrnaTailCap.AnalyzeTranscriptionStart(P + "GGACCACC", MrnaTailCap.Arca);
        CapStartAnalysis ag = MrnaTailCap.AnalyzeTranscriptionStart(P + "AGGCCACC", MrnaTailCap.Arca);

        Assert.That(ggg.IsCompatible, Is.True, "S11: G first nucleotide");
        Assert.That(Codes(ggg), Is.EqualTo(new[] { "START_GGG_SLIPPAGE" }), "S9; oracle s3-GGG-arca");
        Assert.That(gga.IsCompatible, Is.True, "S11");
        Assert.That(gga.Issues, Is.Empty, "oracle s12-GGA-arca");
        Assert.That(ag.IsCompatible, Is.False, "S11: ARCA requires G at +1");
        Assert.That(Codes(ag), Is.EqualTo(new[] { "INITIATOR_MISMATCH" }), "oracle s4-AG-arca");
        Assert.That(ggg.CapType, Is.EqualTo(CapType.Cap0), "S2");
        foreach (string id in new[] { "s3-GGG-arca", "s12-GGA-arca", "s4-AG-arca" })
            AssertMatchesRow(Row(id));
    }

    // M5 - published templates (NCBI OR134577.1, PP544446.1 excerpts): T7 promoter, AG start, 53-nt 5'-UTR (FOI 22-1116).
    [TestCase("record-OR134577.1")]
    [TestCase("record-PP544446.1")]
    public void AnalyzeTranscriptionStart_PublishedBnt162b2Template_AgStartCompatible(string id)
    {
        JsonElement row = Row(id);
        string template = row.GetProperty("template").GetString()!;

        CapStartAnalysis a = MrnaTailCap.AnalyzeTranscriptionStart(template, MrnaTailCap.Bnt162b2Analogue);

        Assert.That(a.PromoterIndex, Is.EqualTo(0), $"{id}: record starts with the T7 promoter (S12)");
        Assert.That(a.Initiator, Is.EqualTo("AG"), $"{id}: S12 shows AG at +1+2");
        Assert.That(a.IsCompatible, Is.True, $"{id}: S5 (2)");
        Assert.That(a.Issues, Is.Empty, $"{id}: oracle");
        Assert.That(row.GetProperty("utrLength").GetInt32(), Is.EqualTo(53), "S5 (3): 5'-UTR = nucleotides 1..53");
        Assert.That(template.Length - P.Length - "ATG".Length, Is.EqualTo(53), $"{id}: +1 .. before ATG is 53 nt");
        Assert.That(template, Does.EndWith("ATG"), $"{id}: excerpt ends at the start codon");
        AssertMatchesRow(row);
    }

    // M6 - without an analogue the start rules still warn (Imburgio 2000, Kuzmine 2003).
    [TestCase("s5-GGG-uncapped", "START_GGG_SLIPPAGE")]
    [TestCase("s6-CGG-uncapped", "START_NOT_PURINE")]
    [TestCase("s7-AGG-uncapped", "START_AG_WITHOUT_AG_CAP")]
    public void AnalyzeTranscriptionStart_NoAnalogue_Warnings(string id, string code)
    {
        JsonElement row = Row(id);

        CapStartAnalysis a = Run(row);

        Assert.That(Codes(a), Is.EqualTo(new[] { code }), $"{id}: S9 (purine at +1, GGG slippage) / S10 (AG templates start at +2 G)");
        Assert.That(a.Issues.Single().Severity, Is.EqualTo(IssueSeverity.Warning), $"{id}: warning only");
        Assert.That(a.IsCompatible, Is.True, $"{id}: no Error issue");
        Assert.That(a.CapType, Is.EqualTo(CapType.None), $"{id}: no analogue = no cap");
        AssertMatchesRow(row);
    }

    // M7 - pyrimidine first nucleotide of a trinucleotide: capping 54-60 % vs 80-90 % for purines (Sikorski 2020 Table 3).
    [Test]
    public void AnalyzeTranscriptionStart_UgTrinucleotide_LowCappingWarning()
    {
        CapStartAnalysis a = MrnaTailCap.AnalyzeTranscriptionStart(P + "TGGCCACC", MrnaTailCap.Trinucleotide('T', true));

        Assert.That(a.IsCompatible, Is.True, "S2 (4)");
        Assert.That(Codes(a), Is.EqualTo(new[] { "LOW_CAPPING_PYRIMIDINE_FIRST" }), "S2 Table 3: m7GpppUmpG 56 %; oracle s8-UG-trinucleotide");
        Assert.That(a.Issues.Single().Severity, Is.EqualTo(IssueSeverity.Warning));
        AssertMatchesRow(Row("s8-UG-trinucleotide"));
    }

    // M8 - no promoter: Error, index -1.
    [Test]
    public void AnalyzeTranscriptionStart_NoPromoter_ErrorAndIndexMinusOne()
    {
        CapStartAnalysis a = Run(Row("s9-no-promoter"));

        Assert.That(a.PromoterIndex, Is.EqualTo(-1), "no TAATACGACTCACTATA in the template (S1)");
        Assert.That(a.IsCompatible, Is.False);
        Assert.That(a.Issues.Single().Code, Is.EqualTo("NO_T7_PROMOTER"));
        Assert.That(a.Issues.Single().Severity, Is.EqualTo(IssueSeverity.Error));
        AssertMatchesRow(Row("s9-no-promoter"));
    }

    // M8 - fewer than two nucleotides after the promoter.
    [Test]
    public void AnalyzeTranscriptionStart_OneNucleotideAfterPromoter_TooShort()
    {
        CapStartAnalysis a = Run(Row("s10-too-short"));

        Assert.That(a.IsCompatible, Is.False, "the +1+2 initiator needs two nucleotides (S1 (2))");
        Assert.That(Codes(a), Is.EqualTo(new[] { "START_TOO_SHORT" }));
        Assert.That(a.Issues.Single().Severity, Is.EqualTo(IssueSeverity.Error));
        AssertMatchesRow(Row("s10-too-short"));
    }

    // M8 / INV-5 - lower-case template is read as upper case.
    [Test]
    public void AnalyzeTranscriptionStart_LowerCase_SameAsUpperCase()
    {
        CapStartAnalysis lower = Run(Row("s11-lowercase"));
        CapStartAnalysis upper = MrnaTailCap.AnalyzeTranscriptionStart(P + "AGGCCACC", MrnaTailCap.CleanCapAG3OMe);

        Assert.That(lower.IsCompatible, Is.True, "INV-5: case-insensitive");
        Assert.That(lower.Initiator, Is.EqualTo("AG"));
        Assert.That(lower.PromoterIndex, Is.EqualTo(upper.PromoterIndex), "INV-5");
        Assert.That(Codes(lower), Is.EqualTo(Codes(upper)), "INV-5");
        AssertMatchesRow(Row("s11-lowercase"));
    }

    // INV-5 - U read as T (RNA spelling of the template).
    [Test]
    public void AnalyzeTranscriptionStart_RnaSpelling_SameAsDna()
    {
        CapStartAnalysis rna = MrnaTailCap.AnalyzeTranscriptionStart((P + "AGGCCACC").Replace('T', 'U'), MrnaTailCap.CleanCapAG);

        Assert.That(rna.PromoterIndex, Is.EqualTo(0), "Evidence B: U accepted and read as T");
        Assert.That(rna.IsCompatible, Is.True);
        Assert.That(rna.Issues, Is.Empty);
    }

    // M8 - GG trinucleotide on GGA start.
    [Test]
    public void AnalyzeTranscriptionStart_GgTrinucleotide_GgaStart_Compatible()
    {
        CapStartAnalysis a = Run(Row("s13-GG-trinucleotide"));

        Assert.That(a.IsCompatible, Is.True, "S2 (3): m7GpppGmpG needs GG");
        Assert.That(a.Issues, Is.Empty);
        Assert.That(a.CapType, Is.EqualTo(CapType.Cap1), "S2 (1)");
        AssertMatchesRow(Row("s13-GG-trinucleotide"));
    }

    // M8 / INV-8 - the first promoter occurrence defines +1; text before it is ignored.
    [Test]
    public void AnalyzeTranscriptionStart_PromoterNotAtStart_IndexIsFirstOccurrence()
    {
        CapStartAnalysis a = Run(Row("s14-promoter-not-first"));

        Assert.That(a.PromoterIndex, Is.EqualTo(4), "INV-8: 'CCCC' + promoter, 0-based index 4");
        Assert.That(a.Initiator, Is.EqualTo("AG"));
        Assert.That(a.IsCompatible, Is.True);
        AssertMatchesRow(Row("s14-promoter-not-first"));
    }

    // INV-8 - with two promoters the first defines +1.
    [Test]
    public void AnalyzeTranscriptionStart_TwoPromoters_FirstDefinesStart()
    {
        string template = P + "AGGCC" + P + "GGGCC";

        CapStartAnalysis a = MrnaTailCap.AnalyzeTranscriptionStart(template, MrnaTailCap.CleanCapAG);

        Assert.That(a.PromoterIndex, Is.EqualTo(0), "INV-8 (ASSUMPTION A-API)");
        Assert.That(a.Initiator, Is.EqualTo("AG"));
        Assert.That(a.Issues, Is.Empty);
    }

    // INV-4 - IsCompatible is true iff no Error issue (all oracle start rows).
    [Test]
    public void AnalyzeTranscriptionStart_IsCompatible_IffNoErrorIssue()
    {
        foreach (JsonElement row in StartRows())
        {
            CapStartAnalysis a = Run(row);
            Assert.That(a.IsCompatible, Is.EqualTo(a.Issues.All(i => i.Severity != IssueSeverity.Error)),
                $"{row.GetProperty("id").GetString()}: INV-4");
        }
    }

    // M8 / M16 - null template.
    [Test]
    public void AnalyzeTranscriptionStart_NullTemplate_Throws()
    {
        Assert.That(() => MrnaTailCap.AnalyzeTranscriptionStart(null!, MrnaTailCap.Arca), NUnit.Framework.Throws.TypeOf<ArgumentNullException>());
    }

    // C1 - corpus guard: every oracle start row.
    [Test]
    public void AnalyzeTranscriptionStart_AllOracleStartRows_Match()
    {
        List<JsonElement> rows = StartRows();

        Assert.That(rows, Has.Count.EqualTo(16), "TestSpec section 4: 16 start rows");
        foreach (JsonElement row in rows)
            AssertMatchesRow(row);
    }

    #endregion
}
