using System.Globalization;
using NUnit.Framework;
using Seqeron.Genomics.Analysis;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// B15 audit R6-A7 (A7.2, F240-F246): MCP bindings of EFoldMine, PSIPRED (single sequence), DisoMine and DISOPRED 3.1. The tools delegate to the library; the values are the
/// oracle rows of the library tests: the unmodified b2bTools 3.0.9 code (<c>disomine_oracle.tsv</c>), PSIPRED 4.1 and DISOPRED 3.1 programs compiled from their source
/// (<c>psipred_oracle.tsv</c>, <c>Disopred3/oracle</c>), with the synthetic networks / data of the test suite in place of the third-party files.
/// </summary>
[TestFixture]
public class DisorderDisoMinePsipredDisopredToolTests
{
    private SyntheticDisorderTables _tables = null!;
    private static string TestData(params string[] parts) => Path.Combine([AppContext.BaseDirectory, "TestData", "Disorder", .. parts]);

    [OneTimeSetUp]
    public void Setup() => _tables = new SyntheticDisorderTables();

    [OneTimeTearDown]
    public void Teardown() => _tables.Dispose();

    private static double[] Values(string csv) => csv.Split(',').Select(v => double.Parse(v, CultureInfo.InvariantCulture)).ToArray();

    private static List<string[]> Rows(string file) =>
        File.ReadLines(TestData(file)).Where(l => l.Length > 0 && l[0] != '#').Select(l => l.Split('\t')).ToList();

    [Test]
    public void PredictEFoldMine_EqualsTheB2bToolsRows_AndCallsAtTheReferenceThreshold()
    {
        var rows = Rows("disomine_oracle.tsv").Where(r => r[0] == "efoldmine").ToList();
        Assert.That(rows, Has.Count.EqualTo(6));
        foreach (var r in rows)
        {
            var result = AnalysisTools.PredictEFoldMine(r[3]);
            var expected = Values(r[4]);
            Assert.That(result.Threshold, Is.EqualTo(0.169));
            Assert.That(result.Scores, Has.Length.EqualTo(expected.Length));
            for (int i = 0; i < expected.Length; i++)
            {
                Assert.That(result.Scores[i], Is.EqualTo(expected[i]).Within(1e-9), $"{r[2]} residue {i}");
                Assert.That(result.EarlyFolding[i], Is.EqualTo(expected[i] >= 0.169), $"{r[2]} call {i}");
            }
        }
    }

    [Test]
    public void PredictPsipredSingle_EqualsThePsipredProgramsOnTheSyntheticNetworks()
    {
        foreach (var r in Rows("psipred_oracle.tsv").Where(x => x[0] == "synthetic" && x[3] == "1" && x[4] == "1.0" && x[5] == "1.0"))
        {
            var result = AnalysisTools.PredictPsipredSingle(r[2], _tables.Psipred, 1);
            Assert.That(result.Sequence, Is.EqualTo(r[2].ToUpperInvariant()));
            Assert.That(result.States, Is.EqualTo(r[6]), r[1]);
            Assert.That(result.Coil, Is.EqualTo(Values(r[7])), r[1]);
            Assert.That(result.Helix, Is.EqualTo(Values(r[8])), r[1]);
            Assert.That(result.Strand, Is.EqualTo(Values(r[9])), r[1]);
        }
    }

    [Test]
    public void PredictPsipredSingle_Iterations_AreForwarded()
    {
        var row = Rows("psipred_oracle.tsv").First(x => x[0] == "synthetic" && x[1] == "p60" && x[3] == "3" && x[4] == "1.0" && x[5] == "1.0");
        var result = AnalysisTools.PredictPsipredSingle(row[2], _tables.Psipred, 3);
        Assert.That(result.States, Is.EqualTo(row[6]));
        Assert.That(result.Helix, Is.EqualTo(Values(row[8])));
    }

    [Test]
    public void PredictDisoMine_EqualsTheB2bToolsRowsOnTheSyntheticPsipredNetworks()
    {
        var rows = Rows("disomine_oracle.tsv").Where(r => r[0] == "disomine" && r[1] == "synthetic").ToList();
        Assert.That(rows, Has.Count.EqualTo(5));
        foreach (var r in rows)
        {
            var expected = Values(r[4]);
            var result = AnalysisTools.PredictDisoMine(r[3], _tables.Psipred);
            Assert.That(result.Scores, Has.Length.EqualTo(expected.Length));
            for (int i = 0; i < expected.Length; i++)
                Assert.That(result.Scores[i], Is.EqualTo(expected[i]).Within(5e-6), $"{r[2]} residue {i}");
        }
    }

    private static (string[] Diso, string[] Pb) Q14Rows()
    {
        string root = TestData("Disopred3", "oracle");
        string[] ReadRows(string file) => File.ReadAllLines(Path.Combine(root, file)).Where(l => !l.StartsWith('#') && l.Trim().Length > 0).ToArray();
        return (ReadRows("q14.diso"), ReadRows("q14.pbdat"));
    }

    [Test]
    public void PredictDisopred3_SingleSequenceProfile_EqualsTheProgramsPipeline()
    {
        var (diso, pb) = Q14Rows();
        var result = AnalysisTools.PredictDisopred3("MKTAYIAKQRQISF", null, _tables.Disopred3Data, _tables.Disopred3Library);
        Assert.That(result.Sequence, Is.EqualTo("MKTAYIAKQRQISF"));
        Assert.That(result.DisorderScore, Has.Length.EqualTo(14));
        for (int i = 0; i < 14; i++)
        {
            var d = diso[i].Split(' ', StringSplitOptions.RemoveEmptyEntries);
            var p = pb[i].Split(' ', StringSplitOptions.RemoveEmptyEntries);
            Assert.That(result.DisorderScore[i], Is.EqualTo(double.Parse(d[3], CultureInfo.InvariantCulture)), $"residue {i + 1}");
            Assert.That(result.Disordered[i], Is.EqualTo(d[2] == "*"));
            Assert.That(result.ProteinBindingStates[i].ToString(), Is.EqualTo(p[2]));
            if (p[3] == "NA") Assert.That(result.ProteinBindingScore[i], Is.Null);
            else Assert.That(result.ProteinBindingScore[i], Is.EqualTo(double.Parse(p[3], CultureInfo.InvariantCulture)));
        }
    }

    [Test]
    public void PredictDisopred3_PsiBlastProfileText_IsUsedInPlaceOfTheSequence()
    {
        string mtx = File.ReadAllText(TestData("Disopred3", "mtx", "q30n.mtx"));
        var result = AnalysisTools.PredictDisopred3("ignored", mtx, _tables.Disopred3Data, _tables.Disopred3Library, falsePositiveRate: 5, proteinBinding: true);
        var expected = File.ReadAllLines(TestData("Disopred3", "oracle", "q30n.diso")).Where(l => !l.StartsWith('#') && l.Trim().Length > 0)
            .Select(l => l.Split(' ', StringSplitOptions.RemoveEmptyEntries)).ToArray();
        Assert.That(result.Sequence, Has.Length.EqualTo(30));
        Assert.That(result.DisorderScore, Is.EqualTo(expected.Select(e => double.Parse(e[3], CultureInfo.InvariantCulture))));
        Assert.That(result.Disordered, Is.EqualTo(expected.Select(e => e[2] == "*")));
    }

    [Test]
    public void PredictDisopred3_WithoutProteinBinding_HasNoBindingStates_AndTheRateChangesOnlyTheDisopred2Call()
    {
        var a = AnalysisTools.PredictDisopred3("GSHMLEDPAKRQLLKAVGDGSWTEELQKHY", null, _tables.Disopred3Data, _tables.Disopred3Library, 1, false);
        var b = AnalysisTools.PredictDisopred3("GSHMLEDPAKRQLLKAVGDGSWTEELQKHY", null, _tables.Disopred3Data, _tables.Disopred3Library, 10, false);
        Assert.That(a.ProteinBindingStates, Is.Empty);
        Assert.That(a.DisorderScore, Is.EqualTo(b.DisorderScore));
        Assert.That(b.Disopred2Disordered.Count(x => x), Is.GreaterThanOrEqualTo(a.Disopred2Disordered.Count(x => x)));
    }

    [Test]
    public void Tools_RejectBadArguments()
    {
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictEFoldMine(""));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictEFoldMine("MKTAY"));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictPsipredSingle("", _tables.Psipred));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictPsipredSingle("MKTA", _tables.Psipred));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictPsipredSingle("MKTAYIAK", Path.Combine(_tables.Psipred, "absent")));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictDisoMine("", _tables.Psipred));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictDisoMine("MKTAYIAKQRQISFVKSHF", _tables.Psipred));      // 19 residues
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictDisoMine("MKTAYIAKQRQISFVKSHFS", Path.Combine(_tables.Psipred, "absent")));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictDisopred3(null, null, _tables.Disopred3Data, _tables.Disopred3Library));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictDisopred3("MKTAYIAKQRQIS", null, _tables.Disopred3Data, _tables.Disopred3Library));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictDisopred3(null, "not a profile", _tables.Disopred3Data, _tables.Disopred3Library));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.PredictDisopred3("MKTAYIAKQRQISF", null, _tables.Disopred3Data, _tables.Disopred3Library, 11));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictDisopred3("MKTAYIAKQRQISF", null, Path.Combine(_tables.Disopred3Data, "absent"), _tables.Disopred3Library));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictDisopred3("MKTAYIAKQRQISF", null, _tables.Disopred3Data, Path.Combine(_tables.Disopred3Data, "absent")));
    }

    [Test]
    public void ThirdPartyDirectories_AreRequired_WhenNoEnvironmentVariableIsSet()
    {
        Assume.That(Environment.GetEnvironmentVariable("SEQERON_PSIPRED_DATA"), Is.Null.Or.Empty);
        Assume.That(Environment.GetEnvironmentVariable("SEQERON_DISOPRED_DATA"), Is.Null.Or.Empty);
        Assume.That(Environment.GetEnvironmentVariable("SEQERON_DISOPRED_LIB"), Is.Null.Or.Empty);
        var e1 = Assert.Throws<ArgumentException>(() => AnalysisTools.PredictPsipredSingle("MKTAYIAK"));
        Assert.That(e1!.Message, Does.Contain("SEQERON_PSIPRED_DATA"));
        var e2 = Assert.Throws<ArgumentException>(() => AnalysisTools.PredictDisoMine("MKTAYIAKQRQISFVKSHFS"));
        Assert.That(e2!.Message, Does.Contain("SEQERON_PSIPRED_DATA"));
        var e3 = Assert.Throws<ArgumentException>(() => AnalysisTools.PredictDisopred3("MKTAYIAKQRQISF", null, _tables.Disopred3Data));
        Assert.That(e3!.Message, Does.Contain("SEQERON_DISOPRED_LIB"));
        var e4 = Assert.Throws<ArgumentException>(() => AnalysisTools.PredictDisopred3("MKTAYIAKQRQISF", null, null, _tables.Disopred3Library));
        Assert.That(e4!.Message, Does.Contain("SEQERON_DISOPRED_DATA"));
    }
}
