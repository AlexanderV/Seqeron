using System.Globalization;
using System.Text;
using NUnit.Framework;
using Seqeron.Genomics.Analysis;
using Seqeron.Genomics.Tests.Helpers;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// predict_foldindex, predict_metapredict_all, percent_disorder, predict_disorder_metapredict_fasta, predict_plddt_fasta (audit R5-A6 / R5-A10).
/// Expected values are those of the oracles locked by the library tests (DisorderPredictor_FoldIndex_Tests: the FoldIndex block of sherlocc.pl;
/// DisorderPredictor_MetapredictBatch_Tests: the unmodified metapredict 3.1.1 meta.predict_all / percent_disorder / predict_*_fasta on the synthetic networks).
/// </summary>
[TestFixture]
public class DisorderMetapredictBatchMcpTests
{
    private SyntheticDisorderTables? _tables;

    [OneTimeSetUp]
    public void WriteTables() => _tables = new SyntheticDisorderTables();

    [OneTimeTearDown]
    public void DeleteTables() => _tables?.Dispose();

    private static string[][] Rows(string name) =>
        Encoding.UTF8.GetString(Mc2SyntheticFiles.ResourceBytes(name)).Split('\n').Where(l => l.Length > 0 && l[0] != '#').Select(l => l.TrimEnd('\r').Split('\t')).ToArray();

    private static double[] Csv(string text) => text.Split(',').Select(v => double.Parse(v, CultureInfo.InvariantCulture)).ToArray();

    [Test]
    public void PredictFoldIndex_MatchesSherloccOracle_AndMapsNaToNull()
    {
        foreach (var r in Rows("foldindex_sherlocc_oracle.tsv").Where(r => r[1] is "51" or "5"))
        {
            var result = AnalysisTools.PredictFoldIndex(r[2], int.Parse(r[1]), sherloccRounding: true);
            var expected = r[3].Split(',');
            Assert.That(result.Scores, Has.Length.EqualTo(expected.Length));
            for (int i = 0; i < expected.Length; i++)
            {
                if (expected[i] == "na") Assert.That(result.Scores[i], Is.Null, $"{r[0]}:{r[1]}[{i}]");
                else Assert.That(result.Scores[i], Is.EqualTo(double.Parse(expected[i], CultureInfo.InvariantCulture)).Within(1e-12), $"{r[0]}:{r[1]}[{i}]");
            }
        }
        var poly = AnalysisTools.PredictFoldIndex(new string('E', 60));
        Assert.That(poly.Window, Is.EqualTo(51));
        Assert.That(poly.Unfolded.Select(u => (u.Start, u.End)), Is.EqualTo(new[] { (25, 35) }));
    }

    [Test]
    public void PredictIsUnstruct_MatchesCompiledReference_AndMapsOptions()
    {
        foreach (var r in Rows("isunstruct_oracle.tsv").Where(r => r[0] is "his_tag_ubq" or "p53_TAD"))
        {
            string option = r[1] switch { "0" => "none", "1" => "hisTagOnly", _ => "all" };
            var result = AnalysisTools.PredictIsUnstruct(r[2], option);
            var expected = r[3].Split(',').Select(p => p.Split(':')).ToArray();
            for (int i = 0; i < expected.Length; i++)
            {
                double plp = double.Parse(expected[i][0], CultureInfo.InvariantCulture);
                Assert.That(result.Probabilities[i], Is.EqualTo(plp).Within(1e-12), $"{r[0]}:{r[1]}[{i}]");
                Assert.That(result.InPattern[i], Is.EqualTo(expected[i][1] == "1"));
                Assert.That(result.Unstructured[i], Is.EqualTo(plp > 0.5));
            }
        }
        Assert.Catch<ArgumentException>(() => AnalysisTools.PredictIsUnstruct(""));
        Assert.Catch<ArgumentException>(() => AnalysisTools.PredictIsUnstruct("MKV", "most"));
    }

    [Test]
    public void PredictFoldIndex_Errors()
    {
        Assert.Catch<ArgumentException>(() => AnalysisTools.PredictFoldIndex(""));
        Assert.Catch<ArgumentException>(() => AnalysisTools.PredictFoldIndex("MKVX", 3));
        Assert.Catch<ArgumentException>(() => AnalysisTools.PredictFoldIndex("MKV", 0));
    }

    [Test]
    public void PredictMetapredictAll_MatchesOracleRow()
    {
        var row = Rows("metapredict_synth_all_oracle.tsv").First(r => r[0] == "asyn");
        var all = AnalysisTools.PredictMetapredictAll(row[1], _tables!.Metapredict);
        var expected = new[] { 2, 3, 4, 5, 6 }.Select(i => Csv(row[i])).ToArray();
        var actual = new[] { all.PlddtV1, all.PlddtV2, all.DisorderV1, all.DisorderV2, all.DisorderV3 };
        for (int k = 0; k < 5; k++)
        {
            Assert.That(actual[k], Has.Length.EqualTo(expected[k].Length));
            for (int i = 0; i < expected[k].Length; i++) Assert.That(actual[k][i], Is.EqualTo(expected[k][i]).Within(1.1e-4), $"net {k}[{i}]");
        }
        Assert.Catch<ArgumentException>(() => AnalysisTools.PredictMetapredictAll("", _tables.Metapredict));
        Assert.Catch<ArgumentException>(() => AnalysisTools.PredictMetapredictAll("MKV", Path.Combine(_tables.Metapredict, "absent")));
    }

    [Test]
    public void PercentDisorder_MatchesOracle_BothModes()
    {
        foreach (var r in Rows("metapredict_synth_percent_oracle.tsv").Where(r => r[0] is "chimera_b" or "asyn"))
        {
            double? thr = r[3] == "default" ? null : double.Parse(r[3], CultureInfo.InvariantCulture);
            var result = AnalysisTools.PercentDisorder(r[4], r[1], _tables!.Metapredict, thr, r[2]);
            Assert.That(result.Percent, Is.EqualTo(double.Parse(r[5], CultureInfo.InvariantCulture)).Within(1e-9), string.Join(":", r.Take(4)));
            Assert.That(result.Mode, Is.EqualTo(r[2]));
        }
        Assert.That(AnalysisTools.PercentDisorder("MKVLAAGIVG", "V1", _tables!.Metapredict).Threshold, Is.EqualTo(0.42));
        Assert.That(AnalysisTools.PercentDisorder("MKVLAAGIVG", "V2", _tables.Metapredict, mode: "DisorderDomains").Mode, Is.EqualTo("disorder_domains"));
    }

    [Test]
    public void PercentDisorder_Errors()
    {
        Assert.Catch<ArgumentException>(() => AnalysisTools.PercentDisorder("", "V2", _tables!.Metapredict));
        Assert.Catch<ArgumentException>(() => AnalysisTools.PercentDisorder("MKV", "V9", _tables!.Metapredict));
        Assert.Catch<ArgumentException>(() => AnalysisTools.PercentDisorder("MKV", "V2", _tables!.Metapredict, mode: "median"));
        Assert.Catch<ArgumentException>(() => AnalysisTools.PercentDisorder("MKV", "V2", _tables!.Metapredict, disorderThreshold: 2.0));
        Assert.Catch<ArgumentException>(() => AnalysisTools.PercentDisorder("MKX", "V2", _tables!.Metapredict));
    }

    private static string Fasta => Encoding.UTF8.GetString(Mc2SyntheticFiles.ResourceBytes("metapredict_synth_fasta.fasta"));

    [Test]
    public void FastaTools_MatchOracle()
    {
        var rows = Rows("metapredict_synth_fasta_oracle.tsv");
        foreach (var v in new[] { "V1", "V3" })
        {
            var result = AnalysisTools.PredictDisorderMetapredictFasta(Fasta, v, _tables!.Metapredict);
            Assert.That(result.Scale, Is.EqualTo("disorder score 0-1"));
            foreach (var r in rows.Where(r => r[1] == v && r[2] == "disorder"))
            {
                var item = result.Records.Single(x => x.Header == r[0]);
                Assert.That(item.Sequence, Is.EqualTo(r[3]));
                var expected = Csv(r[4]);
                for (int i = 0; i < expected.Length; i++) Assert.That(item.Scores[i], Is.EqualTo(expected[i]).Within(1.1e-4), $"{v}:{r[0]}[{i}]");
            }
        }
        var pl = AnalysisTools.PredictPlddtFasta(Fasta, "V2", _tables!.Metapredict);
        Assert.That(pl.Scale, Is.EqualTo("pLDDT 0-100"));
        foreach (var r in rows.Where(r => r[1] == "V2" && r[2] == "pLDDT"))
        {
            var item = pl.Records.Single(x => x.Header == r[0]);
            var expected = Csv(r[4]);
            for (int i = 0; i < expected.Length; i++) Assert.That(item.Scores[i], Is.EqualTo(expected[i]).Within(3e-4), $"pLDDT:{r[0]}[{i}]");
        }
    }

    [Test]
    public void FastaTools_Errors_AndInvalidSequenceActions()
    {
        Assert.Catch<ArgumentException>(() => AnalysisTools.PredictDisorderMetapredictFasta("", "V2", _tables!.Metapredict));
        Assert.Catch<ArgumentException>(() => AnalysisTools.PredictDisorderMetapredictFasta(">a\nAC\n>a\nDE\n", "V2", _tables!.Metapredict));   // duplicate header (protfasta)
        Assert.Catch<ArgumentException>(() => AnalysisTools.PredictDisorderMetapredictFasta(">a\nAC1D\n", "V2", _tables!.Metapredict));        // stays invalid after convert
        Assert.Catch<ArgumentException>(() => AnalysisTools.PredictDisorderMetapredictFasta(">a\nACDE\n", "V2", _tables!.Metapredict, invalidSequenceAction: "explode"));
        Assert.Catch<ArgumentException>(() => AnalysisTools.PredictPlddtFasta(">a\nACDE\n", "V3", _tables!.Metapredict));
        var removed = AnalysisTools.PredictPlddtFasta(">a\nACDE1\n>b\nmkvl\n", "V2", _tables!.Metapredict, "convert-remove");
        Assert.That(removed.Records.Select(r => (r.Header, r.Sequence)), Is.EqualTo(new[] { ("b", "MKVL") }));
    }
}
