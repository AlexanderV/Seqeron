using NUnit.Framework;
using Seqeron.Genomics.Analysis;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// predict_compositional_bias_flps (audit R6-A2). Expected text = output of the unmodified fLPS.c (gcc -O2) on the same input; the library tests
/// (DisorderPredictor_Flps_Tests) lock 130 sequences x 17 option sets.
/// </summary>
[TestFixture]
public class CompositionalBiasFlpsMcpTests
{
    private const string PolyS50 = "polyS\tSINGLE\t1\t1\t50\t50\t7.884e-58\t{S}\npolyS\tWHOLE\t1\t1\t50\t50\t7.884e-58\t{S}\n";

    [Test]
    public void PredictCompositionalBiasFlps_FastaInput_ReproducesTheProgramText_AndDelegates()
    {
        string fasta = ">polyS\n" + new string('S', 50) + "\n";
        var tool = AnalysisTools.PredictCompositionalBiasFlps(fasta);
        Assert.That(tool.Output, Is.EqualTo(PolyS50));
        var item = tool.Sequences.Single();
        Assert.That((item.Name, item.Length), Is.EqualTo(("polyS", 50)));
        Assert.That(item.Single.Single().Signature, Is.EqualTo("S"));
        Assert.That(item.Single.Single().Log10PValue, Is.EqualTo(DisorderPredictor.DetectCompositionalBias("polyS", new string('S', 50)).Single[0].Log10PValue));
        Assert.That(item.Whole.Single().End, Is.EqualTo(50));
        Assert.That(item.Multiple, Is.Empty);
    }

    [Test]
    public void PredictCompositionalBiasFlps_Options_AreForwarded()
    {
        string s = new('S', 50);
        var masked = AnalysisTools.PredictCompositionalBiasFlps(s, outputFormat: "masked");
        Assert.That(masked.Output, Is.EqualTo(">\t1{S}50=7.884e-58 \n" + new string('X', 50) + "\n"));
        var single = AnalysisTools.PredictCompositionalBiasFlps(s, singleResidueOnly: true);
        Assert.That(single.Sequences.Single().Whole, Is.Empty);
        var equal = AnalysisTools.PredictCompositionalBiasFlps(s, background: "equal");
        Assert.That(equal.Sequences.Single().Single.Single().Log10PValue, Is.EqualTo(50 * Math.Log10(0.05)).Within(1e-12));
        var user = AnalysisTools.PredictCompositionalBiasFlps(s, background: "user", userComposition: "S\t0.2\n");
        Assert.That(user.Sequences.Single().Single.Single().Log10PValue, Is.EqualTo(50 * Math.Log10(0.2)).Within(1e-12));
        var d = AnalysisTools.PredictCompositionalBiasFlps(s, outputFormat: "long", headerFooter: true);
        Assert.That(d.Output, Does.StartWith("## long format\n").And.EndWith("\t#SINGLE=1\t#WHOLE=1\t\n"));
    }

    [Test]
    public void PredictCompositionalBiasFlps_BadArguments_Throw()
    {
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictCompositionalBiasFlps(""));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictCompositionalBiasFlps("SSSS", outputFormat: "x"));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictCompositionalBiasFlps("SSSS", background: "x"));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictCompositionalBiasFlps("SSSS", background: "user"));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.PredictCompositionalBiasFlps("SSSS", pValueThreshold: 0));
    }
}
