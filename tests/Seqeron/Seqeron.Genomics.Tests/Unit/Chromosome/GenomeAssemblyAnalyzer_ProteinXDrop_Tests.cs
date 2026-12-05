using System.Reflection;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-COMPLETE-001 (A20-10 remainder, F390): the BLAST+ X-drop HSP pipeline (<see cref="ProteinExtension.BlastXDrop"/>:
/// two-hit ungapped extension, preliminary gapped X-drop 15 bits, traceback X-drop 25 bits, common-endpoint purge,
/// containment) against real tblastn 2.12.0 HSP lists. Corpora: tblastn_sumstats_oracle.jsonl (150 cases, F370) and
/// tblastn_xdrop_oracle.jsonl (130 new cases: multi-exon spliced subjects, tandem repeats, divergent homologs).
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_ProteinXDrop_Tests
{
    private sealed record Hsp(string Id, int QStart, int QEnd, int SStart, int SEnd, int Score, double EValue);

    private sealed record Case(string Marker, (string Id, string Seq)[] Contigs, Hsp[] On, Hsp[] Off);

    private static readonly BlastStatistics.Parameters P = BlastStatistics.GetBlosum62GappedParameters(11, 1);
    private const string OldCorpus = "tblastn_sumstats_oracle.jsonl", NewCorpus = "tblastn_xdrop_oracle.jsonl";

    private static Hsp ParseHsp(JsonElement h) => new(h.GetProperty("sseqid").GetString()!, h.GetProperty("qstart").GetInt32(),
        h.GetProperty("qend").GetInt32(), h.GetProperty("sstart").GetInt32(), h.GetProperty("send").GetInt32(),
        h.GetProperty("score").GetInt32(), h.GetProperty("evalue").GetDouble());

    private static List<Case> LoadCases(string resource)
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith(resource, StringComparison.Ordinal)))!;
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

    private const int Strong = 80;

    private static (int Identical, int Total, int StrongOk, int StrongTotal, int StrongExtra) Compare(string corpus, bool sumStats)
    {
        var cases = LoadCases(corpus);
        int identical = 0, ok = 0, total = 0, extra = 0;
        foreach (var c in cases)
        {
            var expected = sumStats ? c.On : c.Off;
            var hits = FindProteinMarkerHits(c.Marker, c.Contigs, maxEValue: 10, sumStatistics: sumStats, extension: ProteinExtension.BlastXDrop, compositionBasedStatistics: CompositionBasedStatistics.None);
            if (expected.Length == hits.Count && expected.All(o => hits.Any(x => Same(o, x)))) identical++;
            foreach (var o in expected.Where(h => h.Score >= Strong))
            {
                total++;
                var h = hits.Where(x => Same(o, x)).Cast<MarkerHit?>().FirstOrDefault();
                if (h is not null && EValueMatches(o.EValue, h.Value.EValue)) ok++;
            }
            extra += hits.Count(x => RawScore(x) >= Strong && !expected.Any(o => Same(o, x)));
        }
        return (identical, cases.Count, ok, total, extra);
    }

    [TestCase(OldCorpus, 143)]
    [TestCase(NewCorpus, 123)]
    public void SumStatisticsOn_StrongHsps_AreIdenticalToTblastn_AndHspListsMostlyIdentical(string corpus, int minIdenticalLists)
    {
        var (identical, total, ok, strongTotal, extra) = Compare(corpus, sumStats: true);
        TestContext.Out.WriteLine($"{corpus}: identical HSP lists {identical}/{total}; strong HSPs matching coordinates and E-value {ok}/{strongTotal}; extra strong {extra}");
        Assert.That(ok, Is.EqualTo(strongTotal), "every strong tblastn HSP is found with the same coordinates and E-value");
        Assert.That(extra, Is.EqualTo(0), "no strong HSP that tblastn does not report");
        Assert.That(identical, Is.GreaterThanOrEqualTo(minIdenticalLists));
    }

    [TestCase(OldCorpus)]
    [TestCase(NewCorpus)]
    public void SumStatisticsOff_StrongHsps_AreIdenticalToPlainTblastn(string corpus)
    {
        var (identical, total, ok, strongTotal, extra) = Compare(corpus, sumStats: false);
        TestContext.Out.WriteLine($"{corpus} (plain): identical {identical}/{total}; strong {ok}/{strongTotal}");
        Assert.That(ok, Is.EqualTo(strongTotal));
        Assert.That(extra, Is.EqualTo(0));
    }

    [Test]
    public void BlastXDrop_ReproducesCasesWhereExhaustiveSmithWatermanDiffersFromTblastn()
    {
        // F370: 29 of the 150 oracle cases had an HSP list the exhaustive cluster-wise alignment could not reproduce
        // (same-frame exons bridged by one gap, absorbed third exon, extra weak HSP). X-drop segmentation must fix most of them.
        var cases = LoadCases(OldCorpus);
        int exhaustiveOk = 0, xdropOk = 0;
        foreach (var c in cases)
        {
            bool Ident(IReadOnlyList<MarkerHit> hits) => c.On.Length == hits.Count && c.On.All(o => hits.Any(x => Same(o, x)));
            if (Ident(FindProteinMarkerHits(c.Marker, c.Contigs, maxEValue: 10, extension: ProteinExtension.Exhaustive))) exhaustiveOk++;
            if (Ident(FindProteinMarkerHits(c.Marker, c.Contigs, maxEValue: 10, extension: ProteinExtension.BlastXDrop, compositionBasedStatistics: CompositionBasedStatistics.None))) xdropOk++;
        }
        TestContext.Out.WriteLine($"identical lists: exhaustive {exhaustiveOk}/150, X-drop {xdropOk}/150");
        Assert.That(xdropOk, Is.GreaterThan(exhaustiveOk));
    }

    [Test]
    public void Parameters_AreTheNcbiDerivedXDropsAndGapTrigger()
    {
        var p = BlastProteinExtension.ComputeParameters(200, 100, 600, 10, sumStatistics: true);
        // ceil(7 ln2 / 0.3176) = 16; (Int4)(15 ln2 / 0.267) = 38; max((Int4)(25 ln2 / 0.267), 38) = 64; gap trigger (Int4)((22 ln2 + ln 0.134)/0.3176) = 41.
        Assert.That(p.UngappedXDrop, Is.EqualTo(16));
        Assert.That(p.GappedXDrop, Is.EqualTo(38));
        Assert.That(p.FinalXDrop, Is.EqualTo(64));
        Assert.That(p.UngappedCutoff, Is.LessThanOrEqualTo(41));
        Assert.That(BlastProteinExtension.ComputeParameters(200, 100, 600, 1e-300, sumStatistics: false).UngappedCutoff, Is.EqualTo(41),
            "a stringent E-value leaves the gap trigger as the ungapped cut-off");
    }

    [Test]
    public void SpougeEtoS_ReturnsTheLargestScoreWhoseEValueExceedsTheTarget()
    {
        var sp = BlastStatistics.GetBlosum62SpougeParameters(11, 1);
        int s = BlastProteinExtension.SpougeEtoS(10, sp, P.Lambda, 200, 100, 600);
        Assert.That(BlastStatistics.SpougeEValue(s, sp, 200, 100, 600), Is.GreaterThan(10));
        Assert.That(BlastStatistics.SpougeEValue(s + 1, sp, 200, 100, 600), Is.LessThanOrEqualTo(10));
    }

    [Test]
    public void ExactCopy_IsOneHspWithTheSelfScore()
    {
        string marker = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWERVMGDGERQFSTLKSTVEAIWAGIKATEAAVSEEFGLAPFLPDQIHFVHSQELLSRYPDLDAKGRERAIAKDLGAVFLVGIGGKLSDGHRHDVRAPDYDDWSTPSELGHAGLNGDILVWNPVLEDAFELSSMGIRVDADTLKHQLALTGDEDRLELEWHQALLRGEMPQTIGGGIGQSRLTMLLLQLPHIGQVQAGVWPAAVRESVAGLL";
        string dna = string.Concat(marker.Select(a => a switch { 'M' => "ATG", 'K' => "AAA", 'T' => "ACC", 'A' => "GCC", 'Y' => "TAC", 'I' => "ATC", 'Q' => "CAG", 'R' => "CGC", 'S' => "AGC", 'F' => "TTC", 'V' => "GTG", 'H' => "CAC", 'L' => "CTG", 'E' => "GAA", 'G' => "GGC", 'P' => "CCG", 'D' => "GAC", 'N' => "AAC", 'W' => "TGG", 'C' => "TGC", _ => "NNN" }));
        var hits = FindProteinMarkerHits(marker, [("c", "ACGTTGCA" + dna + "TTGACCAG")], extension: ProteinExtension.BlastXDrop, compositionBasedStatistics: CompositionBasedStatistics.None);
        var top = hits.OrderByDescending(h => h.BitScore).First();
        int self = marker.Sum(a => ProteinAligner.Score(a, a));
        Assert.That(RawScore(top), Is.EqualTo(self));
        Assert.That((top.Start, top.End, top.MarkerStart, top.MarkerEnd), Is.EqualTo((8, 8 + dna.Length - 1, 0, marker.Length - 1)));
        Assert.That(hits.Count(h => h.BitScore > 100), Is.EqualTo(1));
    }

    [Test]
    public void BlastXDropIsTheDefaultExtensionMode_ExhaustiveStaysExplicit()
    {
        // R3-WP11 (F460): campaign rule - the default is the mode that reproduces the reference tool; tblastn -comp_based_stats 0
        // lists are identical in 150/150, 130/130 and 105/110 corpus cases (GenomeAssemblyAnalyzer_ProteinXDrop_Cutoff_Tests).
        var cases = LoadCases(OldCorpus).Take(5).ToList();
        foreach (var c in cases)
        {
            var implicitMode = FindProteinMarkerHits(c.Marker, c.Contigs, maxEValue: 10);
            var xdrop = FindProteinMarkerHits(c.Marker, c.Contigs, maxEValue: 10, extension: ProteinExtension.BlastXDrop);
            Assert.That(implicitMode, Is.EqualTo(xdrop));
            Assert.That(AssessProteinCompleteness(c.Contigs, [("g", c.Marker)]),
                Is.EqualTo(AssessProteinCompleteness(c.Contigs, [("g", c.Marker)], extension: ProteinExtension.BlastXDrop)));
        }
        Assert.That(cases.Any(c => !FindProteinMarkerHits(c.Marker, c.Contigs, maxEValue: 10, extension: ProteinExtension.Exhaustive)
            .SequenceEqual(FindProteinMarkerHits(c.Marker, c.Contigs, maxEValue: 10))), Is.True,
            "the exhaustive engine stays available explicitly and differs from the X-drop pipeline on some of these cases");
    }

    [Test]
    public void AssessProteinCompleteness_AcceptsTheXDropMode()
    {
        var c = LoadCases(NewCorpus)[0];
        var result = AssessProteinCompleteness(c.Contigs, [("g", c.Marker)], extension: ProteinExtension.BlastXDrop, compositionBasedStatistics: CompositionBasedStatistics.None);
        Assert.That(result.TotalGenes, Is.EqualTo(1));
        Assert.That(result.Complete + result.Fragmented + result.Missing, Is.EqualTo(1));
    }

    [Test]
    public void PreliminaryEValueReap_RemovesWeakHspsTblastnDrops_AndKeepsEveryOtherListMember()
    {
        // F410: s_Blast_HSPListReapByPrelimEvalue drops preliminary HSPs whose sum-statistics E-value (n = nucleotide length / 3,
        // before the traceback) exceeds -evalue. Before the port the identical lists were 132/150 and 107/130; the 8 extra weak HSPs
        // of the new corpus all had final E 8.4-9.99 (just under the cut-off at the traceback's smaller n).
        var (idOld, totalOld, _, _, _) = Compare(OldCorpus, sumStats: true);
        var (idNew, totalNew, _, _, _) = Compare(NewCorpus, sumStats: true);
        Assert.That(idOld, Is.GreaterThanOrEqualTo(143), $"old corpus {idOld}/{totalOld}");
        Assert.That(idNew, Is.GreaterThanOrEqualTo(123), $"new corpus {idNew}/{totalNew}");
    }

    [Test]
    public void CompositionBiasedCorpus_RecordsTblastnCompBasedStatisticsModes_ThatChangeEveryHspList()
    {
        // The biased corpus (110 cases, tools/review/oracles/B10/tblastn_cbs_oracle.py, real tblastn 2.12.0, -comp_based_stats 0..3)
        // is the end-to-end oracle of the unimplemented composition-based statistics: the modes 1-3 change the HSP list of every case.
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith("tblastn_cbs_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        int cases = 0, differing = 0;
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            using var doc = JsonDocument.Parse(line);
            var r = doc.RootElement;
            cases++;
            foreach (var k in new[] { "cbs0", "cbs1", "cbs2", "cbs3" })
                Assert.That(r.TryGetProperty(k, out _), Is.True, k);
            if (r.GetProperty("cbs0").GetRawText() != r.GetProperty("cbs2").GetRawText()) differing++;
        }
        Assert.That(cases, Is.GreaterThanOrEqualTo(100));
        Assert.That(differing, Is.GreaterThanOrEqualTo(cases - 2), "the tblastn default (mode 2) differs from mode 0 in (almost) every biased case");
    }
}
