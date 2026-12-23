// ONCO-ACTION-001 — protein alteration names (OncoKB annotation rules, audit A11)
// Evidence: docs/Evidence/ONCO-ACTION-001-Evidence.md   TestSpec: tests/TestSpecs/ONCO-ACTION-001.md
// Expected values: the published tests of oncokb/oncokb @d9ef663 — test_annotate_alterations.tsv, AnnotateAlterationTest,
// AlterationUtilsTest, FusionUtilsTest — unless a test says otherwise.

using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_ProteinAlterations_Tests
{
    #region Published annotation tables

    [TestCase("N505I", "missense_variant", "N", "I", 505, 505)]
    [TestCase("E323_D324delinsKN", "missense_variant", null, null, 323, 324)]
    [TestCase("814_852mis", "missense_variant", null, null, 814, 852)]
    [TestCase("IK744KI", "missense_variant", "IK", "KI", 744, 745)]
    [TestCase("Q58_Q59insL", "inframe_insertion", null, null, 58, 59)]
    [TestCase("58_Q59insL", "inframe_insertion", null, null, 58, 59)]
    [TestCase("Q58_59insL", "inframe_insertion", null, null, 58, 59)]
    [TestCase("58_59insL", "inframe_insertion", null, null, 58, 59)]
    [TestCase("P68_C77dup", "inframe_insertion", null, null, 68, 77)]
    [TestCase("P68_77dup", "inframe_insertion", null, null, 68, 77)]
    [TestCase("68_C77dup", "inframe_insertion", null, null, 68, 77)]
    [TestCase("68_77dup", "inframe_insertion", null, null, 68, 77)]
    [TestCase("T599delinsIP", "inframe_insertion", "T", null, 599, 599)]
    [TestCase("599delinsIP", "inframe_insertion", null, null, 599, 599)]
    [TestCase("599delins", "NA", null, null, 599, 599)]
    [TestCase("599delins2", "inframe_insertion", null, null, 599, 599)]
    [TestCase("I744KI", "inframe_insertion", "I", "KI", 744, 744)]
    [TestCase("M1ext-1", "inframe_insertion", null, null, 1, 1)]
    [TestCase("1ext-1", "inframe_insertion", null, null, 1, 1)]
    [TestCase("1ext", "inframe_insertion", null, null, 1, 1)]
    [TestCase("C359del", "inframe_deletion", "C", null, 359, 359)]
    [TestCase("359del", "inframe_deletion", null, null, 359, 359)]
    [TestCase("1459_1468del", "inframe_deletion", null, null, 1459, 1468)]
    [TestCase("A1459_D1468del", "inframe_deletion", null, null, 1459, 1468)]
    [TestCase("1459_D1468del", "inframe_deletion", null, null, 1459, 1468)]
    [TestCase("A1459_1468del", "inframe_deletion", null, null, 1459, 1468)]
    [TestCase("D1161_S1172delinsE", "inframe_deletion", null, null, 1161, 1172)]
    [TestCase("D1161_1172delinsE", "inframe_deletion", null, null, 1161, 1172)]
    [TestCase("1161_S1172delinsE", "inframe_deletion", null, null, 1161, 1172)]
    [TestCase("1161_1172delinsE", "inframe_deletion", null, null, 1161, 1172)]
    [TestCase("S859Afs*12", "frameshift_variant", "S", null, 859, 859)]
    [TestCase("859Afs*12", "frameshift_variant", null, null, 859, 859)]
    [TestCase("S859fs*12", "frameshift_variant", "S", null, 859, 859)]
    [TestCase("G314fs", "frameshift_variant", "G", null, 314, 314)]
    [TestCase("314fs", "frameshift_variant", null, null, 314, 314)]
    [TestCase("S330_S352fs", "frameshift_variant", null, null, 330, 352)]
    [TestCase("330_S352fs", "frameshift_variant", null, null, 330, 352)]
    [TestCase("S330_352fs", "frameshift_variant", null, null, 330, 352)]
    [TestCase("330_352fs", "frameshift_variant", null, null, 330, 352)]
    [TestCase("W143_A314trunc", "feature_truncation", null, null, 143, 314)]
    [TestCase("W143_314trunc", "feature_truncation", null, null, 143, 314)]
    [TestCase("143_A314trunc", "feature_truncation", null, null, 143, 314)]
    [TestCase("422_605trunc", "feature_truncation", null, null, 422, 605)]
    [TestCase("Truncating Mutations", "feature_truncation", null, null, -1, 100000)]
    [TestCase("596_619splice", "splice_region_variant", null, null, 596, 619)]
    [TestCase("X1429_splice", "splice_region_variant", null, null, 1429, 1429)]
    [TestCase("1429_splice", "splice_region_variant", null, null, 1429, 1429)]
    [TestCase("M1I", "start_lost", "M", "I", 1, 1)]
    [TestCase("1I", "start_lost", null, "I", 1, 1)]
    [TestCase("M1?", "start_lost", "M", "?", 1, 1)]
    [TestCase("A149*", "stop_gained", "A", "*", 149, 149)]
    [TestCase("149*", "stop_gained", null, "*", 149, 149)]
    [TestCase("*149*", "stop_lost", "*", "*", 149, 149)]
    [TestCase("*757Kext*36", "stop_lost", "*", null, 757, 757)]
    [TestCase("757Kext*36", "stop_lost", null, null, 757, 757)]
    [TestCase("*757ext*36", "stop_lost", "*", null, 757, 757)]
    [TestCase("*757Kext*", "stop_lost", "*", null, 757, 757)]
    [TestCase("*757Kext*?", "stop_lost", "*", null, 757, 757)]
    [TestCase("K24K", "synonymous_variant", "K", "K", 24, 24)]
    [TestCase("449_514mut", "any", null, null, 449, 514)]
    [TestCase("D399", "NA", "D", null, 399, 399)]
    [TestCase("MCUR1-AKT1 fusion", "NA", null, null, -1, 100000)]
    [TestCase("Fusions", "NA", null, null, -1, 100000)]
    [TestCase("Deletion", "NA", null, null, -1, 100000)]
    [TestCase("Amplification", "NA", null, null, -1, 100000)]
    [TestCase("Oncogenic Mutations", "NA", null, null, -1, 100000)]
    [TestCase("Oncogenic Mutations {excluding V600}", "NA", null, null, -1, 100000)]
    public void ParseProteinAlteration_PublishedTable(
        string alteration, string consequence, string? reference, string? variant, int start, int end)
    {
        // As in the published test, the table is read in the given and in lower case.
        foreach (string spelling in new[] { alteration, alteration.ToLowerInvariant() })
        {
            AssertParsed(ParseProteinAlteration("GENE", spelling), consequence, reference, variant, start, end);
        }
    }

    [TestCase("449_514mut", 449, 514, 449, 514, null, null, "any")]
    [TestCase("1003mut", 1003, 1003, 1003, 1003, null, null, "any")]
    [TestCase("Y1003mut", 1003, 1003, 1003, 1003, "Y", null, "any")]
    [TestCase("V600E", 600, 600, 600, 600, "V", "E", "missense_variant")]
    [TestCase("F53_Q53delinsL", 53, 53, 53, 53, null, null, "missense_variant")]
    [TestCase("D842_I843delinsIM", 842, 843, 842, 843, null, null, "missense_variant")]
    [TestCase("IK744KI", 744, 745, 744, 745, "IK", "KI", "missense_variant")]
    [TestCase("D286_L292trunc", 286, 292, 286, 292, null, null, "feature_truncation")]
    [TestCase("Truncating Mutations", -1, 100000, -1, 100000, null, null, "feature_truncation")]
    [TestCase("N457Mfs*22", 457, 457, 457, 457, "N", null, "frameshift_variant")]
    [TestCase("*1069Ffs*5", 1069, 1069, 1069, 1069, "*", null, "frameshift_variant")]
    [TestCase("I327Rfs*", 327, 327, 327, 327, "I", null, "frameshift_variant")]
    [TestCase("T417_D419delinsI", 417, 419, 417, 419, null, null, "inframe_deletion")]
    [TestCase("V600delinsYM", 600, 600, 600, 600, "V", null, "inframe_insertion")]
    [TestCase("I744_K745delinsKIPVAI", 744, 745, 744, 745, null, null, "inframe_insertion")]
    [TestCase("762_823ins", 762, 823, 762, 823, null, null, "inframe_insertion")]
    [TestCase("V561_I562insER", 561, 562, 561, 562, null, null, "inframe_insertion")]
    [TestCase("R78_G79ins23", 78, 79, 78, 79, null, null, "inframe_insertion")]
    [TestCase("IK744KIPVAI", 744, 745, 744, 745, "IK", "KIPVAI", "inframe_insertion")]
    [TestCase("IKG744KIPVAI", 744, 746, 744, 746, "IKG", "KIPVAI", "inframe_insertion")]
    [TestCase("E102_I103del", 102, 103, 102, 103, null, null, "inframe_deletion")]
    [TestCase("IK744K", 744, 745, 744, 745, "IK", "K", "inframe_deletion")]
    [TestCase("V559_E561del", 559, 561, 559, 561, null, null, "inframe_deletion")]
    [TestCase("G12delG", 12, 12, 12, 12, "G", null, "inframe_deletion")]
    [TestCase("G106_R108delGNR", 106, 108, 106, 108, null, null, "inframe_deletion")]
    [TestCase("P68_C77dup", 68, 77, 68, 77, null, null, "inframe_insertion")]
    [TestCase("M1I", 1, 1, 1, 1, "M", "I", "start_lost")]
    [TestCase("M1?", 1, 1, 1, 1, "M", "?", "start_lost")]
    [TestCase("BCR::ABL1 Fusion", -1, 100000, -1, 100000, null, null, "NA")]
    [TestCase("BCR-ABL1 Fusion", -1, 100000, -1, 100000, null, null, "NA")]
    [TestCase("Oncogenic Mutations", -1, 100000, -1, 100000, null, null, "NA")]
    [TestCase("V600", 600, 600, 600, 600, "V", null, "NA")]
    [TestCase("X405_splice", 405, 405, 405, 405, null, null, "splice_region_variant")]
    [TestCase("405_splice", 405, 405, 405, 405, null, null, "splice_region_variant")]
    [TestCase("405splice", 405, 405, 405, 405, null, null, "splice_region_variant")]
    [TestCase("X405_A500splice", 405, 500, 405, 500, null, null, "splice_region_variant")]
    [TestCase("X405_A500_splice", 405, 500, 405, 500, null, null, "splice_region_variant")]
    [TestCase("405_500_splice", 405, 500, 405, 500, null, null, "splice_region_variant")]
    [TestCase("405_500splice", 405, 500, 405, 500, null, null, "splice_region_variant")]
    [TestCase("*1136=", 1136, 1136, 1136, 1136, "*", "*", "stop_retained_variant")]
    [TestCase("L838=", 838, 838, 838, 838, "L", "L", "synonymous_variant")]
    [TestCase("R2109*", 2109, 2109, 2109, 2109, "R", "*", "stop_gained")]
    [TestCase("*959Qext*14", 959, 959, 959, 959, "*", null, "stop_lost")]
    [TestCase("*110Gext*17", 110, 110, 110, 110, "*", null, "stop_lost")]
    [TestCase("*315TextALGT*", 315, 315, 315, 315, "*", null, "stop_lost")]
    [TestCase("*327Aext*?", 327, 327, 327, 327, "*", null, "stop_lost")]
    [TestCase("*151*", 151, 151, 151, 151, "*", "*", "stop_lost")]
    [TestCase("327Aext*?", 327, 327, 327, 327, null, null, "stop_lost")]
    [TestCase("G500G", 500, 500, 500, 500, "G", "G", "synonymous_variant")]
    [TestCase("V105_E109delinsG", 109, 109, 105, 109, null, null, "inframe_deletion")]
    [TestCase("P191del", 191, 192, 191, 191, "P", null, "inframe_deletion")]
    [TestCase("Oncogenic Mutations", 10, 50, 10, 50, null, null, "NA")]
    public void ParseProteinAlteration_WithSuppliedPosition_PublishedTable(
        string alteration, int start, int end, int expectedStart, int expectedEnd, string? reference, string? variant, string consequence)
    {
        var parsed = ParseProteinAlteration("GENE", alteration, proteinStart: start, proteinEnd: end);

        AssertParsed(parsed, consequence, reference, variant, expectedStart, expectedEnd);
    }

    private static void AssertParsed(
        ProteinAlteration parsed, string consequence, string? reference, string? variant, int start, int end) =>
        Assert.Multiple(() =>
        {
            Assert.That(parsed.Consequence, Is.EqualTo(consequence));
            Assert.That(parsed.ReferenceResidues, Is.EqualTo(reference));
            Assert.That(parsed.VariantResidues, Is.EqualTo(variant));
            Assert.That(parsed.ProteinStart, Is.EqualTo(start));
            Assert.That(parsed.ProteinEnd, Is.EqualTo(end));
        });

    #endregion

    #region Normalized spelling

    [TestCase("v600_v601delinsEb", "V600_V601delinsEB")]
    [TestCase("v600_v601DeLInSeb", "V600_V601delinsEB")]
    [TestCase("a23INsbc", "A23insBC")]
    [TestCase("v600_sPLIce", "V600_splice")]
    [TestCase("v600_v601MIS", "V600_V601mis")]
    [TestCase("l747rfs*13", "L747Rfs*13")]
    [TestCase("v600dup", "V600dup")]
    [TestCase("m1EXT-5", "M1ext-5")]
    [TestCase("*327aext*?", "*327Aext*?")]
    [TestCase("w24=", "W24=")]
    [TestCase("v600e", "V600E")]
    [TestCase("v600 {excluding V600E; V600K}", "V600 {excluding V600E; V600K}")]
    [TestCase("v600 (excluding V600E and V600K)", "V600 (excluding V600E and V600K)")]
    [TestCase("Fusions", "Fusions")]
    public void ParseProteinAlteration_NormalizesSpelling(string alteration, string expected)
    {
        var parsed = ParseProteinAlteration("BRAF", alteration);

        Assert.That(parsed.Alteration, Is.EqualTo(expected));
        Assert.That(parsed.Name, Is.EqualTo(expected));
    }

    [TestCase("1_2772TRUNC", "Truncating Mutations", "1_2772trunc")]
    [TestCase("v600 {excluding V600E; V600K}", "V600 (excluding V600E and V600K)", "V600 {excluding V600E; V600K}")]
    [TestCase("5:g.1295228G>A", "5:g.1295228G>A {c.-124C>T}", "5:g.1295228G>A")]
    public void ParseProteinAlteration_KeepsADifferentName(string alteration, string name, string expected)
    {
        var parsed = ParseProteinAlteration("BRAF", alteration, name);

        Assert.That(parsed.Alteration, Is.EqualTo(expected));
        Assert.That(parsed.Name, Is.EqualTo(name));
    }

    // annotateAlteration: "p." removed, gain/loss renamed, an empty name taken from the consequence (rules read, no published table).
    [TestCase("p.V600E", null, "V600E", "missense_variant")]
    [TestCase("Gain", null, "Amplification", "NA")]
    [TestCase("loss", null, "Deletion", "NA")]
    [TestCase("", "Splice_Site", "splice mutation", "splice_region_variant")]
    [TestCase("", "5'Flank", "Promoter", "upstream_gene_variant")]
    [TestCase("truncating mutation", null, "truncating mutation", "feature_truncation")]
    public void ParseProteinAlteration_NamedAlterations(string alteration, string? consequence, string expected, string expectedConsequence)
    {
        var parsed = ParseProteinAlteration("GENE", alteration, consequence: consequence);

        Assert.That(parsed.Alteration, Is.EqualTo(expected));
        Assert.That(parsed.Consequence, Is.EqualTo(expectedConsequence));
    }

    [TestCase("V2147483648E")]
    [TestCase("V2147483648_splice")]
    [TestCase("V2147483648_V2147483649del")]
    [TestCase("V2147483648fs*4")]
    [TestCase("*2147483648Aext*?")]
    public void ParseProteinAlteration_PositionBeyondInteger_IsNoProteinChange(string alteration) =>
        AssertParsed(ParseProteinAlteration("GENE", alteration), "NA", null, null, UnpositionedProteinStart, UnpositionedProteinEnd);

    [Test]
    public void ParseProteinAlteration_WithoutReferenceResidue_EndIsNotBeforeStart()
    {
        // The reference program returns end = 599 for "600E" (start + 0 - 1); declared deviation.
        AssertParsed(ParseProteinAlteration("GENE", "600E"), "NA", null, "E", 600, 600);
    }

    #endregion

    #region Supplied consequence (annotateAlteration, FindRelevantAlterationsIndependentTest)

    [TestCase("W583del", "splice_region_variant", "splice_region_variant")] // testGetRelevantAlterations
    [TestCase("X1010_splice", "splice_donor_variant", "splice_donor_variant")]
    [TestCase("X1010_splice", "missense_mutation", "missense_variant")]
    [TestCase("V600E", "any", "missense_variant")]
    [TestCase("V600E", "protein_altering_variant", "missense_variant")]
    [TestCase("V600", "Missense_Mutation", "NA")]
    [TestCase("V600E", "Nonsense_Mutation", "stop_gained")]
    [TestCase("V600E", "my_term", "my_term")]
    public void ParseProteinAlteration_SuppliedConsequence(string alteration, string supplied, string expected) =>
        Assert.That(ParseProteinAlteration("GENE", alteration, consequence: supplied).Consequence, Is.EqualTo(expected));

    #endregion

    #region Residue alterations (testIsPositionVariant)

    [TestCase("E17", true)]
    [TestCase("E17*", false)]
    [TestCase("EE17*", false)]
    [TestCase("EE17", false)]
    [TestCase("17", false)]
    [TestCase("E", false)]
    [TestCase("", false)]
    [TestCase("E17A", false)]
    [TestCase("E17AA", false)]
    [TestCase("EE17AA", false)]
    [TestCase("L747Rfs*13", false)]
    public void IsResidue_MatchesPublishedTest(string alteration, bool expected) =>
        Assert.That(ParseProteinAlteration("AKT1", alteration).IsResidue, Is.EqualTo(expected));

    #endregion

    #region Fusion names and exclusion clauses

    private static readonly HashSet<string> KnownGenes = new() { "BRAF", "H1-4", "COX10-AS1", "HLA-A", "ROS1" };

    // The rules of FusionUtils.normalizeSeparator with the examples of its documentation.
    [TestCase("BCR-ABL1 fusion", "BCR::ABL1 fusion")]
    [TestCase("BCR::ABL1 Fusion", "BCR::ABL1 Fusion")]
    [TestCase("H1-4-BRAF Fusion", "H1-4::BRAF Fusion")]
    [TestCase("H1-4 Fusion", "H1-4 Fusion")]
    [TestCase("COX10-AS1 Fusion", "COX10-AS1 Fusion")]
    [TestCase("X-Y-BRAF Fusion", "X-Y-BRAF Fusion")]
    [TestCase("BCR-ABL1", "BCR-ABL1")]
    [TestCase("Fusions", "Fusions")]
    public void NormalizeFusionName_RewritesOneSeparator(string name, string expected) =>
        Assert.That(NormalizeFusionName(name, KnownGenes.Contains), Is.EqualTo(expected));

    [Test]
    public void GetExcludedAlterations_ReadsTheClause()
    {
        static string[] Excluded(string alteration) => GetExcludedAlterations("BRAF", alteration).Select(a => a.Alteration).ToArray();

        Assert.Multiple(() =>
        {
            Assert.That(Excluded("V600 {excluding V600E; V600K}"), Is.EqualTo(new[] { "V600E", "V600K" }));
            Assert.That(Excluded("V600 (exclude V600E/K)"), Is.EqualTo(new[] { "V600E", "V600K" }));
            Assert.That(Excluded("Fusions{excluding  AKAP9::BRAF Fusion}"), Is.EqualTo(new[] { "AKAP9::BRAF Fusion" }));
            Assert.That(Excluded("V600E"), Is.Empty);
            Assert.That(Excluded("5:g.1295228G>A {c.-124C>T}"), Is.Empty);
        });
    }

    #endregion

    // AlterationUtilsTest.testIsSameFrameshiftVariant, both argument orders.
    [TestCase("N105Efs*4", "N105Tfs*4", false)]
    [TestCase("N105Efs*4", "N105fs*?", false)]
    [TestCase("N105Efs*4", "N105Efs*5", false)]
    [TestCase("N105Efs*4", "A105Efs*4", false)]
    [TestCase("N305Efs*4", "N306Efs*4", false)]
    [TestCase("N305Efs*4", "N305Efs*4", true)]
    [TestCase("N105Efs*4", "105Efs*4", true)]
    [TestCase("N105Efs*4", "105fs*4", true)]
    [TestCase("105Efs*4", "N105fs*4", true)]
    [TestCase("N105Efs*4", "N105fs*4", true)]
    [TestCase("N105Efs*4", "N105E", false)]
    public void IsSameFrameshift_MatchesPublishedTest(string first, string second, bool expected)
    {
        Assert.That(IsSameFrameshift(first, second), Is.EqualTo(expected));
        Assert.That(IsSameFrameshift(second, first), Is.EqualTo(expected));
    }

    [Test]
    public void ParseProteinAlteration_Null_Throws()
    {
        Assert.Throws<ArgumentNullException>(() => ParseProteinAlteration(null!, "V600E"));
        Assert.Throws<ArgumentNullException>(() => ParseProteinAlteration("BRAF", null!));
        Assert.Throws<ArgumentNullException>(() => NormalizeFusionName(null!));
        Assert.Throws<ArgumentNullException>(() => GetExcludedAlterations("BRAF", null!));
    }
}
