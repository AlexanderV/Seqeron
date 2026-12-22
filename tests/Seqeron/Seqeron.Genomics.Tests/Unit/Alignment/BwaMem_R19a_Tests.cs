// ASSEMBLY-DBG-001 R19a-WP14 (F1450-F1479) - the BWA-MEM single-end aligner (bwa 0.7.17 `mem_align1`) behind the SPAdes BWAIndex (--mp mate-pair mapping, reads shorter than k).
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R19a addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: lh3/bwa tag v0.7.17 (bwamem.c, bwt.c, bntseq.c, ksw.c, kbtree.h, ksort.h, bwa.c bwa_gen_cigar2, utils.h hash_64), ablab/spades tag v3.15.5 assembler/src/common/modules/alignment/bwa_index.cpp, read as text.
// Oracles: the real `bwa index` + `bwa mem -a -Y -t 1` (0.7.17-r1188; tools/review/oracles/B10/bwa_mem_real_oracle.py; bwa_mem_real.jsonl = 21 references / 3,090 reads) and a naive transcription of the ksw DP
//          (tools/review/oracles/B10/bwa_mem_ksw_naive.py) for the hand-checkable kernel values.

using System.Text.Json;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class BwaMem_R19a_Tests
{
    private static string Describe(BwaMemIndex index, IReadOnlyList<string> names, BwaMemRegion r)
    {
        var (rid, off, rev) = index.Locate(r);
        return $"{names[rid]}:{off}:{r.ReferenceEnd - r.ReferenceBegin}:{(rev ? '-' : '+')}:{r.QueryBegin}-{r.QueryEnd}:AS{r.Score}:{(r.Secondary >= 0 ? "sec" : "pri")}";
    }

    private static string DescribeSam(JsonElement s)
        => $"{s.GetProperty("rname").GetString()}:{s.GetProperty("pos").GetInt64()}:{s.GetProperty("span").GetInt64()}:{(s.GetProperty("rev").GetBoolean() ? '-' : '+')}:{s.GetProperty("qb").GetInt32()}-{s.GetProperty("qe").GetInt32()}:AS{s.GetProperty("AS").GetInt32()}:{((s.GetProperty("flag").GetInt32() & 256) != 0 ? "sec" : "pri")}";

    /// <summary>Runs every read of the corpus; returns the number of reads whose output (after the <c>mem_reg2sam</c> filter) differs from the real <c>bwa mem</c>, the number of reads in total and the per-feature counts.</summary>
    private static (int Reads, int Different, int MapqDifferent, int WithSecondary, int WithSupplementary, int Reverse, int Unmapped, int Multi) Run(BwaMemOptions? options)
    {
        int reads = 0, different = 0, mapqDifferent = 0, secondary = 0, supplementary = 0, reverse = 0, unmapped = 0, multi = 0;
        foreach (var row in OracleData.ReadRows("bwa_mem_real.jsonl"))
        {
            var names = row.GetProperty("refs").EnumerateArray().Select(r => r[0].GetString()!).ToList();
            var index = new BwaMemIndex(names, row.GetProperty("refs").EnumerateArray().Select(r => r[1].GetString()!).ToList());
            int ri = 0;
            foreach (var readEl in row.GetProperty("reads").EnumerateArray())
            {
                var sam = row.GetProperty("sam")[ri].EnumerateArray().ToList();
                var regions = index.Align(readEl.GetString()!, options, ri);
                var reported = BwaMemIndex.ReportedRegions(regions, options);
                var got = reported.Select(r => Describe(index, names, r)).OrderBy(x => x, StringComparer.Ordinal).ToList();
                var want = sam.Select(DescribeSam).OrderBy(x => x, StringComparer.Ordinal).ToList();
                reads++;
                if (!got.SequenceEqual(want)) different++;
                else
                {
                    var first = sam.FirstOrDefault(s => (s.GetProperty("flag").GetInt32() & 2304) == 0);
                    if (first.ValueKind == JsonValueKind.Object && reported.Count > 0 && BwaMemIndex.ApproximateMapq(reported[0], options) != first.GetProperty("mapq").GetInt32()) mapqDifferent++;
                }

                if (sam.Any(s => (s.GetProperty("flag").GetInt32() & 256) != 0)) secondary++;
                if (sam.Any(s => (s.GetProperty("flag").GetInt32() & 2048) != 0)) supplementary++;
                if (sam.Any(s => s.GetProperty("rev").GetBoolean())) reverse++;
                if (sam.Count == 0) unmapped++;
                if (sam.Count > 1) multi++;
                ri++;
            }
        }

        return (reads, different, mapqDifferent, secondary, supplementary, reverse, unmapped, multi);
    }

    // ------------------------------------------------------------------ real binary rows
    [Test]
    public void RealBinaryRows_AllAlignmentsAndMapqEqual()
    {
        var r = Run(null);
        TestContext.Out.WriteLine($"reads {r.Reads}: secondary {r.WithSecondary}, supplementary {r.WithSupplementary}, reverse {r.Reverse}, unmapped {r.Unmapped}, several records {r.Multi}");
        Assert.That(r.Reads, Is.EqualTo(3090));
        Assert.That(r.Different, Is.Zero, "reads whose (reference, position, span, strand, query interval, AS, primary/secondary) set differs from bwa mem -a");
        Assert.That(r.MapqDifferent, Is.Zero, "MAPQ of the first record (mem_approx_mapq_se)");
        Assert.That(r.WithSecondary, Is.GreaterThanOrEqualTo(150), "reads with a secondary alignment (repeats)");
        Assert.That(r.WithSupplementary, Is.GreaterThanOrEqualTo(150), "chimeric reads (several chains)");
        Assert.That(r.Reverse, Is.GreaterThanOrEqualTo(1000));
        Assert.That(r.Unmapped, Is.GreaterThanOrEqualTo(50), "reads below the minimal output score");
    }

    private static IEnumerable<TestCaseData> Knobs()
    {
        yield return new TestCaseData(new BwaMemOptions { MinSeedLength = 25 }).SetName("min seed length 25");
        yield return new TestCaseData(new BwaMemOptions { BandWidth = 5 }).SetName("band width 5");
        yield return new TestCaseData(new BwaMemOptions { ZDrop = 1 }).SetName("z-drop 1");
        yield return new TestCaseData(new BwaMemOptions { MaxMemIntv = 0 }).SetName("no third seeding round");
        yield return new TestCaseData(new BwaMemOptions { MismatchPenalty = 2 }).SetName("mismatch penalty 2");
    }

    [TestCaseSource(nameof(Knobs))]
    public void EveryKnobChangesTheRegionsOfRealRows(BwaMemOptions options)
    {
        var r = Run(options);
        TestContext.Out.WriteLine($"{r.Different} of {r.Reads} reads differ from the real run");
        Assert.That(r.Different, Is.GreaterThan(0));
    }

    // ------------------------------------------------------------------ units
    [Test]
    public void Lrand48_MatchesGlibc()
    {
        // glibc lrand48() of a process that never called srand48: 0, 2116118, 89401895, 379337186, 782977366 (ctypes call of libc.so.6); srand48(11): 1609868485, 1074594562, 470884846
        var unseeded = new BwaLrand48();
        Assert.That(Enumerable.Range(0, 5).Select(_ => unseeded.Next()).ToArray(), Is.EqualTo(new long[] { 0, 2116118, 89401895, 379337186, 782977366 }));
        var seeded = new BwaLrand48(11);
        Assert.That(Enumerable.Range(0, 3).Select(_ => seeded.Next()).ToArray(), Is.EqualTo(new long[] { 1609868485, 1074594562, 470884846 }));
    }

    [Test]
    public void Hash64_MatchesUtilsH()
    {
        // hash_64 of bwa utils.h evaluated with 64-bit wrap-around arithmetic (Python transcription): 0, 1, 2, 123456789
        Assert.That(BwaMemIndex.Hash64(0), Is.EqualTo(7654268697807496793UL));
        Assert.That(BwaMemIndex.Hash64(1), Is.EqualTo(2320827452992767577UL));
        Assert.That(BwaMemIndex.Hash64(2), Is.EqualTo(6174653592142994962UL));
        Assert.That(BwaMemIndex.Hash64(123456789), Is.EqualTo(1734215268924325803UL));
    }

    [Test]
    public void KswExtend_HandCheckedCases_EqualTheNaiveDp()
    {
        // (query, target, h0) -> (score, qle, tle, gscore, gtle); values of tools/review/oracles/B10/bwa_mem_ksw_naive.py (unbanded transcription of ksw_extend2)
        static byte[] Enc(string s) => s.Select(c => (byte)"ACGT".IndexOf(c)).ToArray();
        var mat = BwaMemKsw.FillScoreMatrix(1, 4);
        (string Q, string T, int H0, int[] Want)[] cases =
        {
            ("ACGTACGTAC", "ACGTACGTAC", 20, new[] { 30, 10, 10, 30, 10 }),
            ("ACGTACGTACGTACGTACGT", "ACGTACGAACGTACGTACGT", 20, new[] { 35, 20, 20, 35, 20 }),
            ("ACGTACGTACGTACGTACGT", "ACGTACGTACTTGTACGTACGT", 20, new[] { 32, 20, 22, 32, 22 }),
            ("ACGTACGTAAACGTACGTACGT", "ACGTACGTACGTACGTACGT", 20, new[] { 32, 22, 20, 32, 20 }),
            ("ACGTACGTACGTACGT", "ACGTACGTAC", 12, new[] { 22, 10, 10, 10, 10 }),
            ("ACGTACGTACTTTTTTTTTT", "ACGTACGTACGGGGGGGGGG", 12, new[] { 22, 10, 10, 6, 10 }),
        };
        foreach (var (q, t, h0, want) in cases)
        {
            var r = BwaMemKsw.Extend(q.Length, Enc(q), t.Length, Enc(t), 5, mat, 6, 1, 6, 1, 100, 5, 0, h0);
            Assert.That(new[] { r.Score, r.QueryEnd, r.TargetEnd, r.GlobalScore, r.GlobalTargetEnd }, Is.EqualTo(want), $"{q} / {t}");
        }
    }

    [Test]
    public void KswGlobalAndLocalScores_HandCheckedCases()
    {
        static byte[] Enc(string s) => s.Select(c => (byte)"ACGT".IndexOf(c)).ToArray();
        var mat = BwaMemKsw.FillScoreMatrix(1, 4);
        // one mismatch: 9 matches - 4 = 5; one deleted base: 12 matches - (6 + 1) = 5
        Assert.That(BwaMemKsw.GlobalScore(10, Enc("ACGTACGTAC"), 10, Enc("ACGTTCGTAC"), 5, mat, 6, 1, 6, 1, 10), Is.EqualTo(5));
        Assert.That(BwaMemKsw.GlobalScore(12, Enc("ACGTACGTACGT"), 13, Enc("ACGTACGTTACGT"), 5, mat, 6, 1, 6, 1, 10), Is.EqualTo(5));
        // Smith-Waterman: the common ACGTACGT (8) and the TACGT of a gapped ACGT.ACGT (5)
        Assert.That(BwaMemKsw.LocalScore(12, Enc("TTACGTACGTGG"), 12, Enc("CCACGTACGTCC"), 5, mat, 6, 1, 6, 1), Is.EqualTo(8));
        Assert.That(BwaMemKsw.LocalScore(8, Enc("ACGTACGT"), 10, Enc("ACGTTTACGT"), 5, mat, 6, 1, 6, 1), Is.EqualTo(5));
    }

    [Test]
    public void ScoreMatrix_IsTheBwaFillScmat()
    {
        var mat = BwaMemKsw.FillScoreMatrix(1, 4);
        Assert.That(mat, Is.EqualTo(new sbyte[]
        {
            1, -4, -4, -4, -1,
            -4, 1, -4, -4, -1,
            -4, -4, 1, -4, -1,
            -4, -4, -4, 1, -1,
            -1, -1, -1, -1, -1,
        }));
    }

    [Test]
    public void Align_ExactForwardAndReverseReads_ReportTheirPosition()
    {
        var rng = new Random(5);
        string RandomSeq(int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string a = RandomSeq(700), b = RandomSeq(500);
        var index = new BwaMemIndex(new[] { "a", "b" }, new[] { a, b });
        Assert.That(index.ReferenceCount, Is.EqualTo(2));
        Assert.That(index.ForwardLength, Is.EqualTo(1200));
        string read = b.Substring(123, 80);
        var fwd = index.Align(read);
        Assert.That(fwd, Has.Count.EqualTo(1));
        Assert.That(fwd[0].Score, Is.EqualTo(80));
        Assert.That(index.Locate(fwd[0]), Is.EqualTo((1, 123L, false)));
        string rc = new(read.Reverse().Select(c => "TGCA"["ACGT".IndexOf(c)]).ToArray());
        var rev = index.Align(rc);
        Assert.That(index.Locate(rev[0]), Is.EqualTo((1, 123L, true)));
        Assert.That((rev[0].QueryBegin, rev[0].QueryEnd), Is.EqualTo((0, 80)));
        // a read shorter than the minimal seed length (19) has no seed; an ambiguous base ends a seed
        Assert.That(index.Align(a.Substring(10, 18)), Is.Empty);
        Assert.That(BwaMemIndex.ApproximateMapq(fwd[0]), Is.EqualTo(60));
    }

    [Test]
    public void Mapq_UsesTheIntegerCoefficientFactorOfMemOptT()
    {
        // mem_opt_t::mapQ_coef_fac is an int: log(50) = 3.91 is stored as 3. A 100-base region of score 40 without a competitor (sub = min_seed_len * a = 19): identity 0.88,
        // tmp = 3 / ln(100) * identity^2, mapq = int(6.02 * (40 - 19) * tmp^2 + .499) = 32; with the factor 3.91 it would be 55 (the bwa mem 0.7.17 records of the corpus show the integer factor)
        var region = new BwaMemRegion(0, 100, 0, 100, 0, 40, 40, 0, 0, 0, -1, 100, 100, 0f);
        Assert.That(BwaMemIndex.ApproximateMapq(region), Is.EqualTo(32));
        // fewer than 50 bases: tmp = identity^2 (no length term); a competitor at the score gives 0, one below lowers the quality: (40 - 30) * ...
        var shortRegion = new BwaMemRegion(0, 40, 0, 40, 0, 40, 40, 0, 0, 0, -1, 40, 100, 0f);
        Assert.That(BwaMemIndex.ApproximateMapq(shortRegion), Is.EqualTo(60));
        Assert.That(BwaMemIndex.ApproximateMapq(shortRegion with { Sub = 40 }), Is.Zero);
        Assert.That(BwaMemIndex.ApproximateMapq(region with { SubCount = 3 }), Is.EqualTo(32 - (int)(4.343 * Math.Log(4) + .499)));
        Assert.That(BwaMemIndex.ApproximateMapq(region with { FractionRepetitive = 0.5f }), Is.EqualTo((int)(32 * 0.5 + .499)));
    }
}
