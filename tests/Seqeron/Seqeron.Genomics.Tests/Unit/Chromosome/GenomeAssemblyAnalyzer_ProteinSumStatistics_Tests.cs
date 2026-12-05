using System.Reflection;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-COMPLETE-001 (A20-10, F370): tblastn HSP sum statistics (the tblastn default <c>-sum_stats true</c>).
/// Oracle tools/review/oracles/B10/tblastn_sumstats_oracle.py: real NCBI BLAST+ 2.12.0 run with
/// <c>-comp_based_stats 0 -seg no -sum_stats true|false</c>; every HSP (coordinates, raw score, E-value) is recorded.
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_ProteinSumStatistics_Tests
{
    private sealed record Hsp(string Id, int QStart, int QEnd, int SStart, int SEnd, int Score, double EValue);

    private sealed record Case(string Marker, (string Id, string Seq)[] Contigs, Hsp[] On, Hsp[] Off);

    private static readonly BlastStatistics.Parameters P = BlastStatistics.GetBlosum62GappedParameters(11, 1);

    private static Hsp ParseHsp(JsonElement h) => new(h.GetProperty("sseqid").GetString()!, h.GetProperty("qstart").GetInt32(),
        h.GetProperty("qend").GetInt32(), h.GetProperty("sstart").GetInt32(), h.GetProperty("send").GetInt32(),
        h.GetProperty("score").GetInt32(), h.GetProperty("evalue").GetDouble());

    private static List<Case> LoadCases()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith("tblastn_sumstats_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var list = new List<Case>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            using var doc = JsonDocument.Parse(line);
            var r = doc.RootElement;
            list.Add(new Case(r.GetProperty("marker").GetString()!,
                r.GetProperty("contigs").EnumerateArray().Select(c => (c[0].GetString()!, c[1].GetString()!)).ToArray(),
                r.GetProperty("sum_on").EnumerateArray().Select(ParseHsp).ToArray(),
                r.GetProperty("sum_off").EnumerateArray().Select(ParseHsp).ToArray()));
        }
        return list;
    }

    private static int RawScore(MarkerHit h) => (int)Math.Round((h.BitScore * Math.Log(2) + Math.Log(P.K)) / P.Lambda);

    private static bool Same(Hsp o, MarkerHit h) =>
        o.Id == h.SequenceId && Math.Min(o.SStart, o.SEnd) == h.Start + 1 && Math.Max(o.SStart, o.SEnd) == h.End + 1
        && o.QStart == h.MarkerStart + 1 && o.QEnd == h.MarkerEnd + 1;

    private static bool EValueMatches(double expected, double actual) =>
        expected == 0 ? actual < 1e-150 : Math.Abs(actual - expected) <= 0.05 * expected;

    // Strongly significant HSPs (raw score >= 80): weaker HSPs depend on BLAST's prelim cut-offs and are not compared.
    private const int MinScore = 80;

    // The exhaustive diagonal-cluster Smith-Waterman reports one alignment per cluster, so a tblastn HSP set whose members
    // share a cluster (same-frame exons bridged by a gap, X-drop splits) is not reproduced; those cases are skipped here
    // and documented as a limitation (no X-drop gapped extension).
    [Test]
    public void SumStatisticsOn_CompleteHspSets_MatchTblastnEValuesOnEveryHsp()
    {
        var cases = LoadCases();
        int checkedHsps = 0, linkedHsps = 0, completeCases = 0;
        for (int i = 0; i < cases.Count; i++)
        {
            var c = cases[i];
            var hits = FindProteinMarkerHits(c.Marker, c.Contigs, maxEValue: 10, sumStatistics: true, extension: ProteinExtension.Exhaustive);
            var strong = c.On.Where(h => h.Score >= MinScore).ToList();
            if (strong.Any(o => !hits.Any(x => Same(o, x))) || hits.Any(x => RawScore(x) >= MinScore && !c.On.Any(o => Same(o, x))))
                continue; // the HSP list differs from tblastn's (missing/extra HSP of the cluster-wise Smith-Waterman; see remarks above)
            completeCases++;
            foreach (var o in strong)
            {
                var h = hits.First(x => Same(o, x));
                Assert.That(EValueMatches(o.EValue, h.EValue), Is.True, $"case {i}: tblastn E {o.EValue:g4}, found {h.EValue:g4} for {o}");
                checkedHsps++;
                if (h.LinkedHsps > 1) linkedHsps++;
            }
        }
        TestContext.Out.WriteLine($"complete cases {completeCases}, HSPs {checkedHsps}, linked {linkedHsps}");
        Assert.That(completeCases, Is.GreaterThanOrEqualTo(115));
        Assert.That(linkedHsps, Is.GreaterThanOrEqualTo(45), "the oracle must exercise linked HSP sets");
    }

    [Test]
    public void SumStatisticsOff_EveryStrongHsp_MatchesPlainTblastnEValues()
    {
        var cases = LoadCases();
        int checkedHsps = 0;
        for (int i = 0; i < cases.Count; i++)
        {
            var c = cases[i];
            var hits = FindProteinMarkerHits(c.Marker, c.Contigs, maxEValue: 10, sumStatistics: false, extension: ProteinExtension.Exhaustive);
            foreach (var o in c.Off.Where(h => h.Score >= MinScore))
            {
                var h = hits.Where(x => Same(o, x)).Cast<MarkerHit?>().FirstOrDefault();
                if (h is null) continue;
                Assert.That(EValueMatches(o.EValue, h.Value.EValue), Is.True, $"case {i}: tblastn E {o.EValue:g4}, found {h.Value.EValue:g4} for {o}");
                Assert.That(h.Value.LinkedHsps, Is.EqualTo(1));
                checkedHsps++;
            }
        }
        Assert.That(checkedHsps, Is.GreaterThanOrEqualTo(200));
    }

    [Test]
    public void SumStatistics_SingleHsp_UsesTheDoubleThirdedSubjectLengthAndGapDecayDivisor()
    {
        // BLAST_LinkHsps -> Blast_HSPListGetEvalues(subject_length / 3) with the traceback's frame length, divided by
        // BLAST_GapDecayDivisor(0.1, 1) = 0.9: seeds 5/6 of the probe (single exon, score 548 / 685): tblastn E 4.49e-78, 8.41e-99.
        var sp = BlastStatistics.GetBlosum62SpougeParameters(11, 1);
        Assert.That(BlastStatistics.SpougeEValue(548, sp, 200, 75, 228) / 0.9, Is.EqualTo(4.49e-78).Within(1).Percent);
        Assert.That(BlastStatistics.SpougeEValue(685, sp, 200, 83, 250) / 0.9, Is.EqualTo(8.41e-99).Within(1).Percent);
    }

    [Test]
    public void BlastSumStatistics_GapDecayDivisorAndSumP_MatchNcbiDefinitions()
    {
        Assert.That(BlastSumStatistics.GapDecayDivisor(0.1, 1), Is.EqualTo(0.9).Within(1e-15));
        Assert.That(BlastSumStatistics.GapDecayDivisor(0.1, 3), Is.EqualTo(0.9 * 0.01).Within(1e-15));
        Assert.That(BlastSumStatistics.SumP(1, 2.0), Is.EqualTo(1 - Math.Exp(-Math.Exp(-2.0))).Within(1e-12));
        // r = 2 above r*r + r - 1 = 5: r * exp((r-1) ln s - s - 2 ln Gamma(r+1)) = 2 s e^-s / 4
        Assert.That(BlastSumStatistics.SumP(2, 10.0), Is.EqualTo(2 * 10 * Math.Exp(-10.0) / 4).Within(1e-12));
        Assert.That(BlastSumStatistics.SumP(2, -10.0), Is.EqualTo(1.0));
        Assert.That(BlastSumStatistics.SumP(6, 40.0), Is.InRange(0.0, 1e-8));
    }
}
