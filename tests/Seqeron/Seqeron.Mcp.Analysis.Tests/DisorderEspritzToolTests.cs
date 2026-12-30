using System.Globalization;
using NUnit.Framework;
using Seqeron.Genomics.Analysis;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// B15 audit R4-A3.1 (F156): MCP binding of the ESpritz networks (predict_espritz). The scores are locked to the BRNN 3.01 library compiled from source
/// (<c>espritz_driver_oracle.tsv</c>, synthetic ensembles of the real model format, 1e-9) for the sequences of that oracle; the states use the MobiDB-lite thresholds of the flavour.
/// </summary>
[TestFixture]
public class DisorderEspritzToolTests
{
    private string _root = string.Empty;
    private Dictionary<string, (string Sequence, double[] Scores)> _oracle = [];

    [OneTimeSetUp]
    public void BuildEspritzDirectory()
    {
        string src = Path.Combine(AppContext.BaseDirectory, "TestData", "Disorder", "espritz");
        _root = Path.Combine(Path.GetTempPath(), "seqeron-espritz-tool-" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(Path.Combine(_root, "model_definition"));
        File.Copy(Path.Combine(src, "synA.model"), Path.Combine(_root, "a.model"));
        File.Copy(Path.Combine(src, "synB.model"), Path.Combine(_root, "b.model"));
        File.Copy(Path.Combine(src, "atchley.txt"), Path.Combine(_root, "atchley"));
        foreach (var f in new[] { "D", "N", "X" })
            File.WriteAllText(Path.Combine(_root, "model_definition", "ensemble" + f), "2\n./a.model\n./b.model\n");

        _oracle = File.ReadLines(Path.Combine(src, "espritz_driver_oracle.tsv"))
            .Where(l => l.StartsWith("synthetic\t", StringComparison.Ordinal)).Select(l => l.Split('\t'))
            .GroupBy(r => r[1])
            .ToDictionary(
                g => g.Key,
                g =>
                {
                    var rows = g.OrderBy(r => int.Parse(r[2], CultureInfo.InvariantCulture)).ToArray();
                    return (string.Concat(rows.Select(r => r[3])), rows.Select(r => double.Parse(r[4], CultureInfo.InvariantCulture)).ToArray());
                });
    }

    [OneTimeTearDown]
    public void DeleteEspritzDirectory() => Directory.Delete(_root, recursive: true);

    [TestCase("asyn")]
    [TestCase("disorderedMix")]
    [TestCase("random160")]
    [TestCase("withXUBZ")]
    [TestCase("single")]
    public void PredictEspritz_ScoresEqualTheBrnnLibrary_AndStatesUseTheFlavourThreshold(string name)
    {
        var (sequence, expected) = _oracle[name];
        foreach (var flavor in new[] { "D", "N", "X" })
        {
            var result = AnalysisTools.PredictEspritz(sequence, flavor, _root);
            double threshold = DisorderPredictor.EspritzThreshold(Enum.Parse<DisorderPredictor.EspritzFlavor>(flavor));
            Assert.That(result.Flavor, Is.EqualTo(flavor));
            Assert.That(result.Threshold, Is.EqualTo(threshold));
            Assert.That(result.Scores, Has.Length.EqualTo(sequence.Length));
            for (int i = 0; i < sequence.Length; i++)
            {
                Assert.That(result.Scores[i], Is.EqualTo(expected[i]).Within(1e-9), $"{name} {flavor} residue {i}");
                Assert.That(result.States[i], Is.EqualTo(expected[i] > threshold), $"{name} {flavor} state {i}");
            }
        }
    }

    [Test]
    public void PredictEspritz_Thresholds_AreTheMobiDbLiteValues()
    {
        var (sequence, _) = _oracle["asyn"];
        Assert.That(AnalysisTools.PredictEspritz(sequence, "D", _root).Threshold, Is.EqualTo(0.5072));
        Assert.That(AnalysisTools.PredictEspritz(sequence, "n", _root).Threshold, Is.EqualTo(0.3089));
        Assert.That(AnalysisTools.PredictEspritz(sequence, " X ", _root).Threshold, Is.EqualTo(0.1434));
    }

    [Test]
    public void PredictEspritz_UsesTheServerVariableWhenNoDirectoryIsGiven_AndRejectsBadArguments()
    {
        var (sequence, expected) = _oracle["disorderedMix"];
        string? previous = Environment.GetEnvironmentVariable("SEQERON_ESPRITZ_DATA");
        try
        {
            Environment.SetEnvironmentVariable("SEQERON_ESPRITZ_DATA", _root);
            Assert.That(AnalysisTools.PredictEspritz(sequence).Scores[3], Is.EqualTo(expected[3]).Within(1e-9));
            Environment.SetEnvironmentVariable("SEQERON_ESPRITZ_DATA", null);
            var ex = Assert.Throws<ArgumentException>(() => AnalysisTools.PredictEspritz(sequence));
            Assert.That(ex!.ParamName, Is.EqualTo("espritzDirectory"));
        }
        finally
        {
            Environment.SetEnvironmentVariable("SEQERON_ESPRITZ_DATA", previous);
        }

        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictEspritz("", "D", _root));
        Assert.That(Assert.Throws<ArgumentException>(() => AnalysisTools.PredictEspritz(sequence, "Q", _root))!.ParamName, Is.EqualTo("flavor"));
        Assert.That(Assert.Throws<ArgumentException>(() => AnalysisTools.PredictEspritz(sequence, "1", _root))!.ParamName, Is.EqualTo("flavor"));
        Assert.That(Assert.Throws<ArgumentException>(() => AnalysisTools.PredictEspritz(sequence, "D", Path.Combine(_root, "missing")))!.ParamName, Is.EqualTo("espritzDirectory"));
    }
}
