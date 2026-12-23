using NUnit.Framework;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// Tests for the <c>predict_transmembrane_helices</c> MCP tool.
/// Expected values from ProteinMotifFinder's own unit test
/// (ProteinMotifFinder_PredictTransmembraneHelices_Tests, D10-L20-D10 -> segment 5..34,
/// peak KD(L)=3.8), NOT the wrapper output.
/// </summary>
[TestFixture]
public class PredictTransmembraneHelicesTests
{
    private const double PrintedScore = 0.0005 + 1e-9;   // TopPred prints scores with 3 decimals
    private const double PrintedValue = 0.005 + 1e-9;    // and distances and probabilities with 2

    [Test]
    public void PredictTransmembraneHelices_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnalysisTools.PredictTransmembraneHelices("LLLLLLLLLLLLLLLLLLLL"));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictTransmembraneHelices(""));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictTransmembraneHelices(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.PredictTransmembraneHelices("LLLL", 0));
    }

    [Test]
    public void PredictTransmembraneHelices_Binding_InvokesSuccessfully()
    {
        // D10 - L20 - D10, window 19, threshold 1.6 -> one segment 5..34, peak 3.8.
        string sequence = new string('D', 10) + new string('L', 20) + new string('D', 10);
        var segments = AnalysisTools.PredictTransmembraneHelices(sequence).Items;
        Assert.Multiple(() =>
        {
            Assert.That(segments, Has.Length.EqualTo(1));
            Assert.That(segments[0].Start, Is.EqualTo(5));
            Assert.That(segments[0].End, Is.EqualTo(34));
            Assert.That(segments[0].Score, Is.EqualTo(3.8).Within(1e-10));
        });
    }

    // Maltose-binding protein signal peptide with its first 40 mature residues; toppred 1.10 on this sequence prints
    // segment 8-28 (1.629), DARGLYS -4, N-out, loops 1-7 (3 K+R, EXT) and 29-67 (7 K+R, CYT), DNCHARGE 3.
    [Test]
    public void PredictTransmembraneHelices_TopPred_ReturnsRankedTopologies()
    {
        const string sequence = "MKIKTGARILALSALTTMMFSASALAKIEEGKLVIWINGDKGYNGLAEVGKKFEKDTGIKVTVEHPD";

        var result = AnalysisTools.PredictTransmembraneHelices(sequence, method: "toppred");

        Assert.Multiple(() =>
        {
            Assert.That(result.Items.Select(i => (i.Start, i.End)), Is.EqualTo(new[] { (7, 27) }));
            Assert.That(result.Items[0].Score, Is.EqualTo(1.629).Within(0.00051));
            Assert.That(result.Topologies, Has.Length.EqualTo(1));
            Assert.That(result.Topologies![0].ChargeBias, Is.EqualTo(-4));
            Assert.That(result.Topologies[0].NTerminus, Is.EqualTo("Extracytoplasmic"));
            Assert.That(result.Topologies[0].NTerminalChargeDifference, Is.EqualTo(3));
            Assert.That(result.Topologies[0].Loops.Select(l => (l.Start, l.End, l.LysArgCount, l.Side)),
                Is.EqualTo(new[] { (0, 6, 3, "Extracytoplasmic"), (28, 66, 7, "Cytoplasmic") }));
        });
    }

    [Test]
    public void PredictTransmembraneHelices_Method_IsValidated()
    {
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictTransmembraneHelices("LLLLL", method: "tmhmm"));
        Assert.That(AnalysisTools.PredictTransmembraneHelices("LLLLL").Topologies, Is.Null);
    }

    // P02945 BACR_HALSA.
    private const string Bacteriorhodopsin =
        "MLELLPTAVEGVSQAQITGRPEWIWLALGTALMGLGTLYFLVKGMGVSDPDAKKFYAITTLVPAIAFTMYLSMLLGYGLTMVPFGGEQNP" +
        "IYWARYADWLFTTPLLLLDLALLVDADQGTILALVGADGIMIGTGLVGALTKVYSYRFVWWAISTAAMLYILYVLFFGFTSKAESMRPEV" +
        "ASTFKVLRNVTVVLWSAYPVVWLIGSEGAGIVPLNIETLLFMVLDVSAKVGFGLILLRSRAIFGEAEAPEPSAGDGAAATSD";

    // toppred 1.10 -c 1.95 -p 1.2 -d 5 -n 13 -q 3 -s 40 (GES scale) prints these segments and topologies.
    [Test]
    public void PredictTransmembraneHelices_TopPredParameters_MatchTopPred()
    {
        var result = AnalysisTools.PredictTransmembraneHelices(
            Bacteriorhodopsin, method: "toppred", certainCutoff: 1.95, putativeCutoff: 1.2, coreWindow: 13, wedgeWindow: 3,
            minSegmentSpacing: 5, criticalLoopLength: 40);

        Assert.Multiple(() =>
        {
            Assert.That(result.Items.Select(i => (i.Start + 1, i.End + 1, i.IsCertain)), Is.EqualTo(new (int, int, bool?)[]
            {
                (23, 41, true), (58, 76, true), (119, 137, false), (153, 171, true), (189, 207, false),
            }));
            Assert.That(result.Items.Select(i => i.Score), Is.EqualTo(new[] { 1.967, 1.995, 1.373, 2.075, 1.513 }).Within(PrintedScore));
            Assert.That(result.Items.Select(i => i.Probability!.Value), Is.EqualTo(new[] { 1, 1, 0.23, 1, 0.42 }).Within(PrintedValue));
            Assert.That(result.Topologies!.Select(t => t.ChargeBias), Is.EqualTo(new[] { -6, -4, -2, 0 }));
            Assert.That(result.Topologies!.Select(t => t.CytExtDifference), Is.EqualTo(new[] { 0.91, 1.37, -0.69, -0.23 }).Within(PrintedValue));
            Assert.That(result.Topologies![0].Segments.Select(s => s.IsCertain), Is.EqualTo(new bool?[] { true, true, true, false }));
            Assert.That(result.Topologies![0].Loops.Select(l => l.CytExtDistance),
                Is.EqualTo(new[] { -0.01, 1.21, 0.58, 0.45, 0.33 }).Within(PrintedValue));
            Assert.That(result.TopologyCount, Is.EqualTo(4));
            Assert.That(result.TopologiesTruncated, Is.False);
        });
    }

    // toppred -H GVH-scale -c 0.2 -p 0.1, and -H KD-scale -c 1.6 -p 1.2 -d 3 (with the default -d 2 it also finds 120-140).
    [TestCase("GVH", 0.2, 0.1, 2, new[] { 23, 56, 119, 151 })]
    [TestCase("kd", 1.6, 1.2, 3, new[] { 23, 56, 97, 151, 186, 218 })]
    [TestCase("KD", 1.6, 1.2, 2, new[] { 23, 56, 97, 120, 151, 186, 218 })]
    public void PredictTransmembraneHelices_TopPredScale_MatchesTopPred(
        string scale, double certain, double putative, int spacing, int[] starts)
    {
        var result = AnalysisTools.PredictTransmembraneHelices(
            Bacteriorhodopsin, method: "toppred", scale: scale, certainCutoff: certain, putativeCutoff: putative, minSegmentSpacing: spacing);

        Assert.That(result.Items.Select(i => i.Start + 1), Is.EqualTo(starts));
    }

    // Five putative segments and no certain one (toppred -c 5): 2^5 - 1 non-empty subsets.
    [Test]
    public void PredictTransmembraneHelices_TopPred_ReportsTruncation()
    {
        string sequence = string.Concat(Enumerable.Repeat("AAAAAAAAASSSAAAAAAAAADDDDD", 5));

        var first = AnalysisTools.PredictTransmembraneHelices(sequence, method: "toppred", certainCutoff: 5);
        var all = AnalysisTools.PredictTransmembraneHelices(sequence, method: "toppred", certainCutoff: 5, maxTopologies: 31);

        Assert.Multiple(() =>
        {
            Assert.That((first.Topologies!.Length, first.TopologyCount, first.TopologiesTruncated), Is.EqualTo((16, (int?)31, (bool?)true)));
            Assert.That((all.Topologies!.Length, all.TopologyCount, all.TopologiesTruncated), Is.EqualTo((31, (int?)31, (bool?)false)));
        });
    }

    [Test]
    public void PredictTransmembraneHelices_TopPredParameters_AreValidated()
    {
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictTransmembraneHelices("LLLLL", method: "toppred", scale: "HW"));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.PredictTransmembraneHelices("LLLLL", method: "toppred", maxTopologies: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.PredictTransmembraneHelices("LLLLL", method: "toppred", certainCutoff: 0.5));
        var kyteDoolittle = AnalysisTools.PredictTransmembraneHelices(new string('L', 20));
        Assert.That(kyteDoolittle.TopologyCount, Is.Null);
        Assert.That(kyteDoolittle.Items[0].IsCertain, Is.Null);
    }

    // Residue 2 of bacteriorhodopsin is Leu: the prokaryotic rule gives no N-terminal charge and ranks the 7-helix topology
    // (bias -5) first; toppred -e adds the charge and the 6-helix topology (bias 4) ranks first.
    [Test]
    public void PredictTransmembraneHelices_TopPred_ForwardsEukaryote()
    {
        var prokaryotic = AnalysisTools.PredictTransmembraneHelices(Bacteriorhodopsin, method: "toppred").Topologies![0];
        var eukaryotic = AnalysisTools.PredictTransmembraneHelices(Bacteriorhodopsin, method: "toppred", eukaryote: true).Topologies![0];

        Assert.Multiple(() =>
        {
            Assert.That((prokaryotic.ChargeBias, prokaryotic.Segments.Length), Is.EqualTo((-5, 7)));
            Assert.That((eukaryotic.ChargeBias, eukaryotic.Segments.Length), Is.EqualTo((4, 6)));
        });
    }

    [Test]
    public void PredictTransmembraneHelices_NaNThreshold_IsRejected() =>
        Assert.That(() => AnalysisTools.PredictTransmembraneHelices(new string('L', 20), threshold: double.NaN),
            Throws.InstanceOf<ArgumentOutOfRangeException>().With.Property("ParamName").EqualTo("threshold"));
}
