using NUnit.Framework;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// find_promoter_elements_by_matrix — delegation to <c>MotifFinder.FindPromoterElementsByMatrix</c>.
/// Expected values: Biopython pssm.search at threshold_fpr(1e-3) with the JASPAR Bucher matrices,
/// locked in MotifFinder_PwmStrandsAndThresholds_Tests; cutoff "native": EPD SSA FindM with the EPD-page
/// Bucher weights and cut-offs (2026-12-22), locked in MotifFinder_BucherNative_Tests.
/// </summary>
[TestFixture]
public class FindPromoterElementsByMatrixTests
{
    private const string Promoter =
        "GGGGCTATAAAAGGGGGTGGGGGCGCGTTCGTCCTCACTCTCTTCCGCATCGCTGTCTGCGAGGGCCAGCCAATCAGCGCCCCGCCCATTGGCTGGGCGGAGCC";

    [Test]
    public void FindPromoterElementsByMatrix_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnalysisTools.FindPromoterElementsByMatrix(Promoter));
        Assert.Throws<ArgumentException>(() => AnalysisTools.FindPromoterElementsByMatrix(""));
        Assert.Throws<ArgumentException>(() => AnalysisTools.FindPromoterElementsByMatrix("ACGU"));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.FindPromoterElementsByMatrix(Promoter, 1.5));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.FindPromoterElementsByMatrix(Promoter, double.NaN));
    }

    [Test]
    public void FindPromoterElementsByMatrix_Fpr1e3_EqualsBiopythonSearch()
    {
        var items = AnalysisTools.FindPromoterElementsByMatrix(Promoter, 1e-3).Items;
        int n = Promoter.Length;
        var expected = new (string Id, int Pos, string Strand, double Score)[]
        {
            ("POL012.1", 4, "+", 14.674918174743652),
            ("POL002.1", 34, "+", 6.793403148651123),
            ("POL004.1", 64, "+", 12.077281951904297),
            ("POL004.1", n - 19, "-", 12.315014839172363),
            ("POL003.1", 11, "+", 13.369436264038086),
            ("POL003.1", 17, "+", 8.659268379211426),
            ("POL003.1", n - 28, "-", 13.07020378112793),
        };
        Assert.That(items.Select(h => (h.MatrixId, h.Position, h.Strand)), Is.EqualTo(expected.Select(e => (e.Id, e.Pos, e.Strand))));
        Assert.That(items.Select(h => h.Score), Is.EqualTo(expected.Select(e => e.Score)).Within(1e-5));
        Assert.That(items.First(h => h.MatrixId == "POL012.1").Threshold, Is.EqualTo(7.042753822501211).Within(1e-9));
    }

    [Test]
    public void FindPromoterElementsByMatrix_SingleStrand_EqualsLibrary()
    {
        var items = AnalysisTools.FindPromoterElementsByMatrix(Promoter, 1e-3, bothStrands: false).Items;
        var lib = global::Seqeron.Genomics.Analysis.MotifFinder.FindPromoterElementsByMatrix(
            new global::Seqeron.Genomics.Core.DnaSequence(Promoter), 1e-3, bothStrands: false).ToArray();
        Assert.That(items, Has.Length.EqualTo(5));
        Assert.That(items.Select(h => (h.Name, h.MatrixId, h.Position, h.Strand, h.Sequence, h.Score, h.Threshold)),
            Is.EqualTo(lib.Select(h => (h.Name, h.MatrixId, h.Position, h.Strand.ToString(), h.Sequence, h.Score, h.Threshold))));
    }

    [Test]
    public void FindPromoterElementsByMatrix_Native_EqualsFindM()
    {
        var items = AnalysisTools.FindPromoterElementsByMatrix(Promoter, cutoff: "native").Items;
        // EPD SSA FindM (all matches; CCAAT/GC both strands), 1-based coordinate of position 0:
        // TATA 8, Initiator 37/49/68/76/88, CCAAT 72+/90-, GC 18+/84-.
        var expected = new (string Name, int Pos, string Strand, double Score, double Threshold)[]
        {
            ("TATA Box", 4, "+", -0.91, -8.16),
            ("Cap Signal", 34, "+", -0.59, -3.75),
            ("Cap Signal", 46, "+", -2.64, -3.75),
            ("Cap Signal", 65, "+", -3.34, -3.75),
            ("Cap Signal", 73, "+", -1.78, -3.75),
            ("Cap Signal", 85, "+", -2.87, -3.75),
            ("CCAAT Box", 64, "+", -2.03, -4.54),
            ("CCAAT Box", 85, "-", -1.86, -4.54),
            ("GC Box", 11, "+", -3.88, -4.90),
            ("GC Box", 76, "-", -2.69, -4.90),
        };
        Assert.That(items.Select(h => (h.Name, h.Position, h.Strand, h.Score, h.Threshold)), Is.EqualTo(expected));
    }

    [Test]
    public void FindPromoterElementsByMatrix_NativeWithTss_EqualsLibrary()
    {
        // TSS at index 36: TATA position 0 (index 7) at −29, cap hit 34 position 0 at +1, GC hit 11 position 0
        // (index 17) at −19 — in their EPD preferred regions; the CCAAT hits lie downstream of −57.
        var items = AnalysisTools.FindPromoterElementsByMatrix(Promoter, cutoff: "native", transcriptionStartSite: 36).Items;
        var lib = global::Seqeron.Genomics.Analysis.MotifFinder.FindPromoterElementsByNativeCutoff(
            new global::Seqeron.Genomics.Core.DnaSequence(Promoter), 36).ToArray();
        Assert.That(items.Select(h => (h.Name, h.Position, h.Strand)),
            Is.EqualTo(new[] { ("TATA Box", 4, "+"), ("Cap Signal", 34, "+"), ("GC Box", 11, "+") }));
        Assert.That(items.Select(h => (h.Name, h.MatrixId, h.Position, h.Strand, h.Sequence, h.Score, h.Threshold)),
            Is.EqualTo(lib.Select(h => (h.Name, h.MatrixId, h.Position, h.Strand.ToString(), h.Sequence, h.Score, h.Threshold))));
    }

    [Test]
    public void FindPromoterElementsByMatrix_CutoffOption_Validated()
    {
        Assert.That(AnalysisTools.FindPromoterElementsByMatrix(Promoter, 1e-3, cutoff: "FPR").Items,
            Is.EqualTo(AnalysisTools.FindPromoterElementsByMatrix(Promoter, 1e-3).Items));
        Assert.Throws<ArgumentException>(() => AnalysisTools.FindPromoterElementsByMatrix(Promoter, cutoff: "bucher"));
        Assert.Throws<ArgumentException>(() => AnalysisTools.FindPromoterElementsByMatrix(Promoter, transcriptionStartSite: 36));
    }
}
