using System.Reflection;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-COMPLETE-001 (R3-WP11, F460-F462): the tblastn 2.12.0 cut-off score is NCBI's <c>BLAST_SpougeEtoS</c> evaluated with the
/// constant subject length 3 (F460), and the HSP interval tree keeps the endpoint-deduplication semantics of <c>blast_itree.c</c> (F461).
/// With both, the X-drop pipeline reproduces the full tblastn HSP lists of all three corpora (150/150, 130/130 and 109/110 cases).
/// The weak-HSP appearance thresholds below were measured with the installed tblastn: the lowest <c>-evalue</c> (bisection to 0.03 %,
/// -sum_stats false, -comp_based_stats 0, -seg no) at which a HSP whose ungapped and gapped score is U is reported.
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_ProteinXDrop_Cutoff_Tests
{
    private sealed record Hsp(string Id, int QStart, int QEnd, int SStart, int SEnd);

    private sealed record Case(string Marker, (string Id, string Seq)[] Contigs, Dictionary<string, Hsp[]> Lists);

    private static Hsp ParseHsp(JsonElement h) => new(h.GetProperty("sseqid").GetString()!, h.GetProperty("qstart").GetInt32(),
        h.GetProperty("qend").GetInt32(), h.GetProperty("sstart").GetInt32(), h.GetProperty("send").GetInt32());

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
            var lists = new Dictionary<string, Hsp[]>();
            foreach (var p in r.EnumerateObject())
                if (p.Value.ValueKind == JsonValueKind.Array && p.Name != "contigs")
                    lists[p.Name] = p.Value.EnumerateArray().Select(ParseHsp).ToArray();
            list.Add(new Case(r.GetProperty("marker").GetString()!,
                r.GetProperty("contigs").EnumerateArray().Select(c => (c[0].GetString()!, c[1].GetString()!)).ToArray(), lists));
        }
        return list;
    }

    private static bool Same(Hsp o, MarkerHit h) =>
        o.Id == h.SequenceId && Math.Min(o.SStart, o.SEnd) == h.Start + 1 && Math.Max(o.SStart, o.SEnd) == h.End + 1
        && o.QStart == h.MarkerStart + 1 && o.QEnd == h.MarkerEnd + 1;

    private static bool Identical(Case c, string key, bool sumStatistics)
    {
        var expected = c.Lists[key];
        var hits = FindProteinMarkerHits(c.Marker, c.Contigs, maxEValue: 10, sumStatistics: sumStatistics, extension: ProteinExtension.BlastXDrop, compositionBasedStatistics: CompositionBasedStatistics.None);
        return expected.Length == hits.Count && expected.All(o => hits.Any(x => Same(o, x)));
    }

    // ---------------- F460: the cut-off subject length ----------------

    // (marker length m, database length db = total nt / 3, ungapped = gapped score U, lowest -evalue at which tblastn reports the HSP)
    [TestCase(100, 150, 13, 51.632)]
    [TestCase(100, 150, 15, 23.047)]
    [TestCase(100, 150, 18, 6.552)]
    [TestCase(100, 150, 20, 2.737)]
    [TestCase(107, 147, 15, 23.908)]
    [TestCase(107, 147, 16, 15.8258)]
    [TestCase(107, 147, 20, 2.8441)]
    [TestCase(97, 299, 15, 44.7829)]
    [TestCase(97, 299, 18, 12.7264)]
    [TestCase(97, 299, 20, 5.3162)]
    [TestCase(60, 200, 16, 13.488)]
    [TestCase(200, 300, 16, 56.172)]
    [TestCase(300, 500, 18, 59.027)]
    public void WeakHspAppearsAtTheEValueOfTheScoreAbove_SpougeWithSubjectLength3(int m, long db, int score, double tblastnThreshold)
    {
        var sp = BlastStatistics.GetBlosum62SpougeParameters(11, 1);
        double e = BlastStatistics.SpougeEValue(score + 1, sp, m, 3, db);
        Assert.That(e, Is.EqualTo(tblastnThreshold).Within(0.003 * tblastnThreshold),
            "HSP of score U passes the cut-off iff E_c(U + 1; m, n = 3, db) <= -evalue, i.e. U >= BLAST_SpougeEtoS(evalue, m, 3) (the largest non-significant score)");
    }

    [Test]
    public void UngappedAndGappedCutoff_AreTheLargestNonSignificantScoreAtSubjectLength3()
    {
        // case 13 of the 150-case corpus: the HSP q95-103 (ungapped = gapped score 16, E 8.64 with the real frame length) is reported by tblastn
        // from -evalue 16 on and not at 15: cut-off 17 at -evalue 15, 16 at -evalue 16
        var at15 = BlastProteinExtension.ComputeParameters(107, 147, 147, 15, sumStatistics: false);
        var at16 = BlastProteinExtension.ComputeParameters(107, 147, 147, 16, sumStatistics: false);
        Assert.Multiple(() =>
        {
            Assert.That(at15.UngappedCutoff, Is.EqualTo(17));
            Assert.That(at15.GappedCutoff, Is.EqualTo(17));
            Assert.That(at16.UngappedCutoff, Is.EqualTo(16));
            Assert.That(at16.GappedCutoff, Is.EqualTo(16));
        });
    }

    [Test]
    public void SumStatisticsCutoff_IsTheBlastCutoffsOfSearchSpace9_ThatIsOne()
    {
        // BlastHitSavingParametersUpdate: searchsp = MIN(avg_qlen, avg_subject_length) * avg_subject_length = 3 * 3 -> BLAST_Cutoffs gives 1
        var p = BlastProteinExtension.ComputeParameters(200, 150, 150, 10, sumStatistics: true);
        var plain = BlastProteinExtension.ComputeParameters(200, 150, 150, 10, sumStatistics: false);
        Assert.Multiple(() =>
        {
            Assert.That(p.GappedCutoff, Is.EqualTo(1));
            Assert.That(p.UngappedCutoff, Is.EqualTo(plain.UngappedCutoff), "the ungapped cut-off keeps the Spouge cut-off (cutoff_score_max)");
            Assert.That(plain.GappedCutoff, Is.EqualTo(plain.UngappedCutoff));
        });
    }

    // ---------------- corpora: identical full HSP lists ----------------

    [TestCase("tblastn_endpoint_oracle.jsonl", "cbs0", true, 140)]
    [TestCase("tblastn_endpoint_oracle.jsonl", "cbs0_nosum", false, 140)]
    [TestCase("tblastn_sumstats_oracle.jsonl", "sum_on", true, 150)]
    [TestCase("tblastn_sumstats_oracle.jsonl", "sum_off", false, 150)]
    [TestCase("tblastn_xdrop_oracle.jsonl", "sum_on", true, 130)]
    [TestCase("tblastn_xdrop_oracle.jsonl", "sum_off", false, 130)]
    [TestCase("tblastn_cbs_oracle.jsonl", "cbs0", true, 110)]
    [TestCase("tblastn_cbs_oracle.jsonl", "cbs0_nosum", false, 110)]
    public void BlastXDrop_ReproducesTheFullTblastnHspLists(string corpus, string key, bool sumStatistics, int minIdentical)
    {
        var cases = LoadCases(corpus);
        int identical = cases.Count(c => Identical(c, key, sumStatistics));
        TestContext.Out.WriteLine($"{corpus} {key}: identical full HSP lists {identical}/{cases.Count}");
        Assert.That(identical, Is.GreaterThanOrEqualTo(minIdentical));
        Assert.That(identical * 100.0 / cases.Count, Is.GreaterThanOrEqualTo(95.0), "the campaign threshold for flipping the default");
    }

    // ---------------- R4-WP13 (F640): the cut-off subject length is sourced; the traceback purge ignores the subject frame ----------------

    [Test]
    public void CutoffSubjectLength_IsBlastSeqSrcMinLengthOverCodonLength()
    {
        // bsetup.c BLAST_GapAlignSetUp: BlastSeqSrcGetMinSeqLen / CODON_LENGTH; CSeqDBImpl sets m_MinLength = BLAST_SEQSRC_MINLENGTH (10) for a database without a stored minimum
        Assert.Multiple(() =>
        {
            Assert.That(BlastProteinExtension.BlastSeqSrcMinLength, Is.EqualTo(10));
            Assert.That(BlastProteinExtension.CodonLength, Is.EqualTo(3));
            Assert.That(BlastProteinExtension.CutoffSubjectLength, Is.EqualTo(3));
        });
        // the contigs do not matter: the minimum subject length argument is unused
        var a = BlastProteinExtension.ComputeParameters(137, 12, 572, 10, sumStatistics: false);
        var b = BlastProteinExtension.ComputeParameters(137, 5000, 572, 10, sumStatistics: false);
        Assert.That(a, Is.EqualTo(b));
    }

    // biased corpus case 41 (F477 open item): the weak HSP q118-137 (raw 22) of frame -2 shares its end (query 137, subject aa 120) with the strong HSP q54-137 of frame +1; tblastn 2.12.0 purges it
    // because Blast_HSPListPurgeHSPsWithCommonEndpoints does not compare the subject frame
    [Test]
    public void BiasedCase41_WeakHspSharingItsEndWithAnotherStrandsHsp_IsPurgedLikeTblastn()
    {
        var c = LoadCases("tblastn_cbs_oracle.jsonl")[41];
        Assert.Multiple(() =>
        {
            Assert.That(Identical(c, "cbs0", sumStatistics: true), Is.True, "sum statistics on");
            Assert.That(Identical(c, "cbs0_nosum", sumStatistics: false), Is.True, "sum statistics off");
            var hits = FindProteinMarkerHits(c.Marker, c.Contigs, maxEValue: 1000, sumStatistics: false, extension: ProteinExtension.BlastXDrop, compositionBasedStatistics: CompositionBasedStatistics.None);
            Assert.That(hits.Any(h => h.SequenceId == "c0" && h.MarkerStart + 1 == 118 && h.MarkerEnd + 1 == 137), Is.False, "also at -evalue 1000");
        });
    }

    // ---------------- F461: the HSP tree ----------------

    // composition-biased / repeat-rich cases whose lists differed before the endpoint semantics of the interval tree (tblastn
    // keeps lower-scoring HSPs the old containment test suppressed because the containing HSP shares an endpoint with a better one)
    [TestCase(0)]
    [TestCase(1)]
    [TestCase(3)]
    [TestCase(4)]
    [TestCase(5)]
    [TestCase(17)]
    [TestCase(21)]
    [TestCase(39)]
    [TestCase(49)]
    [TestCase(54)]
    [TestCase(56)]
    [TestCase(60)]
    [TestCase(61)]
    [TestCase(82)]
    [TestCase(84)]
    [TestCase(88)]
    [TestCase(103)]
    // F463: equal-score HSPs with a common start - the purge keeps the one with the larger end (s_QueryOffsetCompareHSPs)
    [TestCase(28)]
    [TestCase(53)]
    [TestCase(72)]
    [TestCase(79)]
    public void CompositionBiasedCases_FixedByTheTreeEndpointRuleAndThePurgeTieBreak_AreIdenticalToTblastn(int index)
    {
        var c = LoadCases("tblastn_cbs_oracle.jsonl")[index];
        Assert.Multiple(() =>
        {
            Assert.That(Identical(c, "cbs0", sumStatistics: true), Is.True, "sum statistics on");
            Assert.That(Identical(c, "cbs0_nosum", sumStatistics: false), Is.True, "sum statistics off");
        });
    }

    // ---------------- the cut-off follows the requested E-value as tblastn -evalue does ----------------

    // (case of tblastn_sumstats_oracle.jsonl, query start of the weak HSP, lowest -evalue at which tblastn 2.12.0 reports it; identical with
    // and without sum statistics for these HSPs)
    [TestCase(7, 83, 8.0498, true)]
    [TestCase(7, 83, 8.0498, false)]
    [TestCase(13, 95, 15.85, true)]
    [TestCase(13, 95, 15.85, false)]
    public void WeakHsp_AppearsAtTheTblastnEValueThreshold_NotAtTheFixedDefault(int index, int qStart, double threshold, bool sumStatistics)
    {
        var c = LoadCases("tblastn_sumstats_oracle.jsonl")[index];
        bool Present(double evalue) => FindProteinMarkerHits(c.Marker, c.Contigs, maxEValue: evalue, sumStatistics: sumStatistics,
            extension: ProteinExtension.BlastXDrop, compositionBasedStatistics: CompositionBasedStatistics.None).Any(h => h.MarkerStart + 1 == qStart);
        Assert.Multiple(() =>
        {
            Assert.That(Present(threshold * 0.99), Is.False, "below the tblastn threshold the HSP is not extended (cut-off score)");
            Assert.That(Present(threshold * 1.01), Is.True);
            Assert.That(Present(threshold * 3), Is.True);
        });
    }
}
