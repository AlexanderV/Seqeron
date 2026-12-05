using System.Reflection;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-COMPLETE-001 (A20-10 remainder, R3-WP8, F430-F434): the NCBI BLAST+ details that decide which HSPs the tblastn X-drop
/// pipeline reports and that the first port missed - the lookup table always contains the exact query words
/// (<c>blast_aalookup.c s_AddWordHits</c>) and neighbouring words over the whole subject alphabet (stops, X), the query-specific
/// ungapped Karlin-Altschul block (<c>Blast_ScoreBlkKbpUngappedCalc</c>) that sets the ungapped X-drop and the gap trigger, and the
/// hit cut-off score. Oracle values: real tblastn 2.12.0 (<c>-comp_based_stats 0 -seg no -evalue 10</c>), independent numpy/scipy
/// computation of the Karlin-Altschul block (tools/review/oracles/B10/ungapped_karlin_oracle.py).
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_ProteinXDrop_Seeding_Tests
{
    private sealed record Hsp(int QStart, int QEnd, int SStart, int SEnd, int Score, double EValue);

    // A/S-only marker: every 3-mer has a BLOSUM62 self-score of 12 (< T = 13), so the word is its own neighbour only through the
    // "exact matches are always added" rule. tblastn: 5 HSPs.
    private const string LowSelfScoreMarker = "ASSAAAAAAASASSSSSASASAASSSSASAASSAASAASAAAASAASS";
    private const string LowSelfScoreContig = "TCCTTTTAAGAAAAGCTCACACGTAGGGGATCAACCGTTAACCTTCTAATCTATTGTCACGCAAGTTCAGCGGCCGCCGCTGCAGCAGCGAGTGCCTCATCCTCAAGTTCAGCTAGTGCCTCAGCCGCTTCATCATCCTCAGCTTCGGCAGCGTCAAGCGCGGCCAGCGCGGCTTCCGCTGCCGCCGCATCTGCTGCGTCATCCATAACAAGTACCGTCAGGAGTCGATGGGGGACTGTGCGTTGGTCTAGCATGTAGGGGGTC";
    private static readonly Hsp[] LowSelfScoreOn =
    [
        new(1, 48, 61, 204, 192, 2.88e-27), new(4, 46, 197, 69, 64, 9.82e-08), new(1, 45, 194, 60, 61, 2.81e-07),
        new(1, 46, 197, 60, 57, 1.14e-06), new(5, 47, 197, 69, 51, 9.27e-06),
    ];
    private static readonly double[] LowSelfScoreOffE = [9.75e-27, 2.30e-07, 6.41e-07, 2.49e-06, 1.89e-05];

    // W-rich marker whose subject copy has two stop codons (TGA, TAG) in place of W: the neighbour W-W-* scores 11 + 11 - 4 = 18 >= 13.
    private const string StopMarker = "MHWWWWHWWWWMWWWHWWWWMHWWWWHWWWWMWWWHWWWWMHWWWWHWWWWM";
    private const string StopContig = "AACAGCGCAAACCGGCTAACCCGCTCCCTATGTTGTGCGGTCGTGCTCTTAGTAAGGGTAATGCATTGGTGGTGGTGGCATTGGTGGTGGTGAATGTGGTGGTGGCATTGGTGGTGGTGGATGCATTGGTGGTGGTGGCATTGGTGGTGGTAGATGTGGTGGTGGCATTGGTGGTGGTGGATGCACTGGTGGTGGTGGCATTGGTGGTGGTGGATGCAACTCTAGAGGAGATCCTGGGTGACGAACGTGTCGCGATGGTGGTTTATTGCAGTGTTC";
    private static readonly Hsp[] StopOn = [new(1, 52, 61, 216, 482, 1.84e-71), new(1, 45, 121, 264, 253, 1.75e-36)];

    private static bool Same(Hsp o, MarkerHit h) =>
        Math.Min(o.SStart, o.SEnd) == h.Start + 1 && Math.Max(o.SStart, o.SEnd) == h.End + 1
        && o.QStart == h.MarkerStart + 1 && o.QEnd == h.MarkerEnd + 1;

    private static void AssertIdentical(Hsp[] expected, IReadOnlyList<MarkerHit> hits, double[]? eValues = null)
    {
        Assert.That(hits, Has.Count.EqualTo(expected.Length));
        for (int i = 0; i < expected.Length; i++)
        {
            var o = expected[i];
            var h = hits.SingleOrDefault(x => Same(o, x));
            Assert.That(h.SequenceId, Is.Not.Null, $"HSP q{o.QStart}-{o.QEnd} s{o.SStart}-{o.SEnd} reported by tblastn is missing");
            double e = eValues?[i] ?? o.EValue;
            Assert.That(Math.Abs(h.EValue - e), Is.LessThanOrEqualTo(0.05 * e), $"E-value of q{o.QStart}-{o.QEnd}: {h.EValue} vs {e}");
        }
    }

    [Test]
    public void ExactQueryWords_BelowThreshold_AreInTheLookupTable_AsInTblastn()
    {
        var on = FindProteinMarkerHits(LowSelfScoreMarker, [("c0", LowSelfScoreContig)], maxEValue: 10, extension: ProteinExtension.BlastXDrop, compositionBasedStatistics: CompositionBasedStatistics.None);
        AssertIdentical(LowSelfScoreOn, on);
        var off = FindProteinMarkerHits(LowSelfScoreMarker, [("c0", LowSelfScoreContig)], maxEValue: 10, sumStatistics: false, extension: ProteinExtension.BlastXDrop, compositionBasedStatistics: CompositionBasedStatistics.None);
        AssertIdentical(LowSelfScoreOn, off, LowSelfScoreOffE);
    }

    [Test]
    public void ExactQueryWords_BelowThreshold_SeedTheExhaustiveSearchToo()
    {
        var hits = FindProteinMarkerHits(LowSelfScoreMarker, [("c0", LowSelfScoreContig)], maxEValue: 10, compositionBasedStatistics: CompositionBasedStatistics.None);
        var best = hits.OrderByDescending(h => h.BitScore).First();
        Assert.That((best.MarkerStart, best.MarkerEnd, best.Strand), Is.EqualTo((0, 47, '+')));
    }

    [Test]
    public void StopCodonsInTheSubject_AreNeighbouringWords_AsInTblastn()
    {
        var hits = FindProteinMarkerHits(StopMarker, [("c0", StopContig)], maxEValue: 10, extension: ProteinExtension.BlastXDrop, compositionBasedStatistics: CompositionBasedStatistics.None);
        AssertIdentical(StopOn, hits);
    }

    [Test]
    public void UngappedKarlinBlock_OfTheRobinsonComposition_IsTheStandardBlosum62Block()
    {
        // 20 residues in proportion to Robinson-Robinson frequencies (x 1/10 per mille) => lambda 0.3176, K 0.134, H 0.401 (blast_stat.c)
        const string Alphabetical = "ACDEFGHIKLMNPQRSTVWY";
        double[] per = [78.05, 19.25, 53.64, 62.95, 38.56, 73.77, 21.99, 51.42, 57.44, 90.19, 22.43, 44.87, 52.03, 42.64, 51.29, 71.20, 58.41, 64.41, 13.30, 32.16];
        string query = string.Concat(Alphabetical.Select((c, i) => new string(c, (int)Math.Round(per[i] * 10))));
        var b = BlastUngappedKarlin.Compute(query);
        Assert.Multiple(() =>
        {
            Assert.That(b.Lambda, Is.EqualTo(0.3176).Within(2e-4));
            Assert.That(b.K, Is.EqualTo(0.134).Within(1e-3));
            Assert.That(b.H, Is.EqualTo(0.401).Within(1e-3));
        });
    }

    [TestCase(LowSelfScoreMarker, 0.256515, 0.065236, 0.117817, 19, 48)]
    [TestCase(StopMarker, 0.333132, 0.161771, 1.319291, 15, 40)]
    [TestCase("DENAEHGNGHNMHHENYSNELHHHHNMMHHENENECHEEHHHHHHHHHHHHENYHHNHNNKHGENNHHHETHHENNHEHTMHNHNHNICNYCEHHHNEEHHETNHQENEKRPENNERNNNNNNNNNNEEEENHKNHNVENHHNNNNNNNNNENEWHNENIHNHNDENENEHWCNDHNEHPENEHIEEENTHHGHGHHYNNNNNNNNKELQNNNNNNNHFENENEEEEEEEEEEH",
        0.302185, 0.120699, 0.393698, 17, 43)]
    public void UngappedKarlinBlock_OfABiasedQuery_MatchesTheIndependentNumpyScipyComputation(
        string query, double lambda, double k, double h, int xDrop, int gapTrigger)
    {
        // oracle: tools/review/oracles/B10/ungapped_karlin_oracle.py (scipy brentq for lambda, H from the tilted distribution, the
        // Karlin-Altschul random-walk series for K)
        var b = BlastUngappedKarlin.Compute(query);
        Assert.Multiple(() =>
        {
            Assert.That(b.Lambda, Is.EqualTo(lambda).Within(2e-6));
            Assert.That(b.H, Is.EqualTo(h).Within(2e-6));
            Assert.That(b.K, Is.EqualTo(k).Within(0.003 * k)); // the series is truncated at a different term (0.1 %)
        });
        var p = BlastProteinExtension.ComputeParameters(query.Length, 1_000_000, 100_000_000, 1e-80, true, b);
        Assert.That(p.UngappedXDrop, Is.EqualTo(xDrop), "ceil(7 ln2 / lambda_u)");
        Assert.That(p.UngappedCutoff, Is.EqualTo(gapTrigger), "(Int4)((22 ln2 + ln K_u) / lambda_u) when the E-value cut-off is higher");
    }

    [Test]
    public void ParametersWithoutAnUngappedBlock_KeepTheStandardValues()
    {
        var p = BlastProteinExtension.ComputeParameters(200, 1_000_000, 100_000_000, 1e-80, true);
        Assert.That((p.UngappedXDrop, p.UngappedCutoff, p.GappedXDrop, p.FinalXDrop), Is.EqualTo((16, 41, 38, 64)));
    }

    [Test]
    public void HitCutoff_IsTheSmallestSignificantScore_OneAboveTheLargestNonSignificantOne()
    {
        // tblastn 2.12.0 drops an HSP whose score is the largest one that is still NOT significant at -evalue (offsets 0/1/2 relative
        // to BLAST_SpougeEtoS: 138/145/117 identical lists of 150).
        var gapped = BlastStatistics.GetBlosum62GappedParameters(11, 1);
        var spouge = BlastStatistics.GetBlosum62SpougeParameters(11, 1);
        int a = BlastProteinExtension.SpougeEtoS(10, spouge, gapped.Lambda, 200, 100, 400);
        var p = BlastProteinExtension.ComputeParameters(200, 100, 400, 10, sumStatistics: false);
        Assert.That(p.GappedCutoff, Is.EqualTo(a + 1));
        Assert.That(BlastStatistics.SpougeEValue(a, spouge, 200, 100, 400), Is.GreaterThan(10));
        Assert.That(BlastStatistics.SpougeEValue(a + 1, spouge, 200, 100, 400), Is.LessThanOrEqualTo(10));
    }

    private static List<(string Marker, (string Id, string Seq)[] Contigs, Hsp[] Expected)> LoadCbs0()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith("tblastn_cbs_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var list = new List<(string, (string, string)[], Hsp[])>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            using var doc = JsonDocument.Parse(line);
            var r = doc.RootElement;
            var hsps = r.GetProperty("cbs0").EnumerateArray().Select(h => new Hsp(h.GetProperty("qstart").GetInt32(), h.GetProperty("qend").GetInt32(),
                h.GetProperty("sstart").GetInt32(), h.GetProperty("send").GetInt32(), h.GetProperty("score").GetInt32(), h.GetProperty("evalue").GetDouble())).ToArray();
            list.Add((r.GetProperty("marker").GetString()!, r.GetProperty("contigs").EnumerateArray().Select(c => (c[0].GetString()!, c[1].GetString()!)).ToArray(), hsps));
        }
        return list;
    }

    [Test]
    public void CompositionBiasedCorpus_Mode0_HspListsAreMostlyIdenticalToTblastn_AndStrongHspsAreFound()
    {
        // 110 composition-biased cases (tblastn_cbs_oracle.jsonl, -comp_based_stats 0): before this WP 62/110 identical lists and
        // 198/219 strong HSPs (raw >= 80); the remaining differences are weak HSPs and tandem-repeat HSPs (Evidence).
        int identical = 0, strongOk = 0, strongTotal = 0;
        foreach (var (marker, contigs, expected) in LoadCbs0())
        {
            var hits = FindProteinMarkerHits(marker, contigs, maxEValue: 10, extension: ProteinExtension.BlastXDrop, compositionBasedStatistics: CompositionBasedStatistics.None);
            if (expected.Length == hits.Count && expected.All(o => hits.Any(x => Same(o, x)))) identical++;
            foreach (var o in expected.Where(e => e.Score >= 80))
            {
                strongTotal++;
                if (hits.Any(x => Same(o, x))) strongOk++;
            }
        }
        TestContext.Out.WriteLine($"cbs0: identical {identical}/110, strong {strongOk}/{strongTotal}");
        Assert.That(identical, Is.GreaterThanOrEqualTo(83));
        Assert.That(strongOk, Is.GreaterThanOrEqualTo(209));
    }
}
