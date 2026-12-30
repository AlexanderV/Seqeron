using System.Globalization;
using System.Text;
using NUnit.Framework;
using Seqeron.Genomics.Tests.Helpers;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// predict_dynamine and predict_ronn (audit R5-A6b). Expected values are those of the oracles locked by the library tests
/// (DisorderPredictor_DynaMine_Tests: the b2bTools 3.0.9 DynaMine Predictor; DisorderPredictor_Ronn_Tests: BioJava ORonnModel compiled from source).
/// </summary>
[TestFixture]
public class DisorderDynaMineRonnMcpTests
{
    private static string[][] Rows(string name) =>
        Encoding.UTF8.GetString(Mc2SyntheticFiles.ResourceBytes(name)).Split('\n').Where(l => l.Length > 0 && l[0] != '#' && l[0] != '@').Select(l => l.TrimEnd('\r').Split('\t')).ToArray();

    private static double[] Csv(string text) => text.Split(',').Select(v => double.Parse(v, CultureInfo.InvariantCulture)).ToArray();

    [Test]
    public void PredictDynaMine_AllTypes_MatchTheReference()
    {
        var rows = Rows("dynamine_oracle.tsv").Where(r => r[0] == "s40").ToArray();
        var result = AnalysisTools.PredictDynaMine(rows[0][1]);
        Assert.That(result.Tracks.Select(t => t.Type), Is.EqualTo(new[] { "Backbone", "Sidechain", "PPII", "Coil", "Sheet", "Helix" }));
        foreach (var track in result.Tracks)
        {
            var row = rows.Single(r => string.Equals(r[2], track.Type, StringComparison.OrdinalIgnoreCase));
            Assert.That(track.Window, Is.EqualTo(int.Parse(row[3], CultureInfo.InvariantCulture)));
            Assert.That(track.Values, Is.EqualTo(Csv(row[4])).Within(1e-12), track.Type);
        }
    }

    [Test]
    public void PredictDynaMine_SingleType_AndForcedWindow()
    {
        var one = AnalysisTools.PredictDynaMine("MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRV", "ppII");
        Assert.That(one.Tracks, Has.Length.EqualTo(1));
        Assert.That(one.Tracks[0].Type, Is.EqualTo("PPII"));
        Assert.That(one.Tracks[0].Window, Is.EqualTo(25));
        var forced = AnalysisTools.PredictDynaMine("MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRV", "coil", 38);
        Assert.That(forced.Tracks.Single().Window, Is.EqualTo(38));
    }

    [Test]
    public void PredictDynaMine_Errors()
    {
        Assert.Catch<ArgumentException>(() => AnalysisTools.PredictDynaMine(""));
        Assert.Catch<ArgumentException>(() => AnalysisTools.PredictDynaMine("MKTA"));
        Assert.Catch<ArgumentException>(() => AnalysisTools.PredictDynaMine("MKTAYIAK", "nope"));
        Assert.Catch<ArgumentException>(() => AnalysisTools.PredictDynaMine("MKTAYIAK", "backbone", 4));
    }

    [Test]
    public void PredictRonn_MatchesTheBioJavaReference_AndReportsRegions()
    {
        foreach (var r in Rows("ronn_oracle.tsv").Where(r => r[0] is "r25" or "rdis" && r[2] == "0.53"))
        {
            var result = AnalysisTools.PredictRonn(r[1]);
            Assert.That(result.Scores, Is.EqualTo(Csv(r[3])).Within(2e-6), r[0]);
            Assert.That(result.Disordered.Length, Is.EqualTo(result.Scores.Length));
        }
        var dis = AnalysisTools.PredictRonn("MSEEEEDDDKKKPPSSGGSSEEDDKKKEEPPGGSSNNQQEEDDPPSSKKRRGGEEDD");
        Assert.That(dis.Regions, Is.Not.Empty);
        Assert.That(dis.Regions.All(s => s.Start < s.End && Enumerable.Range(s.Start, s.End - s.Start).All(i => dis.Disordered[i])));
    }

    [Test]
    public void PredictRonn_Prior_And_Errors()
    {
        const string seq = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRV";
        var half = AnalysisTools.PredictRonn(seq, 0.5);
        var seventy = AnalysisTools.PredictRonn(seq, 0.7);
        Assert.That(seventy.Scores.Zip(half.Scores, (a, b) => a > b).All(x => x));
        Assert.Catch<ArgumentException>(() => AnalysisTools.PredictRonn(""));
        Assert.Catch<ArgumentException>(() => AnalysisTools.PredictRonn("MKTAYIAKQRQISFVKSHF"));
        Assert.Catch<ArgumentException>(() => AnalysisTools.PredictRonn(seq, 1.0));
    }
}
