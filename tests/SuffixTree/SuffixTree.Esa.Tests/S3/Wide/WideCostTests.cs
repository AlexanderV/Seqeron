using ProductMatch = SuffixTree.Esa.StrandMatch;
using System.Diagnostics;
using System.Globalization;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.Wide;

/// <summary>A sink that does what a caller's sink at least does: counts and keeps a checksum (the checksum of BENCHMARK.md section 4: r * 31 + q * 17 + len).</summary>
internal struct ChecksumSink : IMatchSink
{
    internal long Count;
    internal long Checksum;

    public void Add(long textPosition, long queryPosition, long length)
    {
        Count++;
        Checksum += (textPosition * 31) + (queryPosition * 17) + length;
    }
}

/// <summary>The strand sink of the same kind.</summary>
internal struct StrandChecksumSink : IStrandMatchSink
{
    internal long Count;
    internal long Checksum;

    public void Add(in ProductMatch match)
    {
        Count++;
        Checksum += (match.TextStart * 31) + (match.QueryStart * 17) + match.Length;
    }
}

/// <summary>
/// S3.3, G3 and the registered rows R4 and R16 (measurement; [Explicit], listed in <c>skips.tsv</c>): the wide MEM of the 100 kbp query on <c>dna_10m</c> against the existing `int` MEM on the same index and query, alternating
/// A, B and the null A in one process (7 rounds after 2 warm-up rounds); <c>analysis/s3/s33/run_cost.sh</c> runs it in 3 fresh processes and takes the median of the per-process ratios. Reported beside, not gated: the S2 head's
/// steady figure, the list-returning form, the long-navigator instantiation, and the cost of the span form of the strand overloads against the S3.2 string form. Needs <c>SEQERON_BENCH_DIR</c> with
/// <c>data/dna_10m.txt</c> and <c>queries/dna_10m.memq100k.txt</c>; <c>S33_COST_ROUNDS</c> (default 7) sets the timed rounds.
/// </summary>
[TestFixture]
[Category("Measurement")]
[Explicit("Measurement of rows R4 and R16 (work package S3.3): the benchmark inputs; run with SEQERON_BENCH_DIR=<dir> --filter FullyQualifiedName~WideCostTests")]
public class WideCostTests
{
    private const int WarmUp = 2;
    private const int MinLength = 20;
    private const double HeadSteadySeconds = 0.0589;

    private static int Rounds => int.TryParse(Environment.GetEnvironmentVariable("S33_COST_ROUNDS"), out int r) && r > 0 ? r : 7;

    private static (EsaSuffixTree Tree, string Query) Setup()
    {
        string? dir = Environment.GetEnvironmentVariable("SEQERON_BENCH_DIR");
        Assert.That(dir, Is.Not.Null.And.Not.Empty, "SEQERON_BENCH_DIR must name the benchmark directory");
        byte[] text = File.ReadAllBytes(Path.Combine(dir!, "data", "dna_10m.txt"));
        using PackedDnaText packed = PackedDnaText.Pack(text);
        EsaSuffixTree tree = EsaSuffixTreeFactory.CreateEsa(packed);
        string query = File.ReadAllText(Path.Combine(dir!, "queries", "dna_10m.memq100k.txt")).Trim();
        return (tree, query);
    }

    private static double Median(List<double> v)
    {
        double[] s = [.. v.Order()];
        return s[s.Length / 2];
    }

    private static double Time(Action a)
    {
        long t = Stopwatch.GetTimestamp();
        a();
        return Stopwatch.GetElapsedTime(t).TotalSeconds;
    }

    [Test]
    public void Mem100kbp_OnDna10m_AtMost1_03TimesTheHead()
    {
        (EsaSuffixTree tree, string query) = Setup();
        using (tree)
        {
            long intCount = 0, intChecksum = 0;
            ChecksumSink wide = default;
            void A()
            {
                IReadOnlyList<(int PositionInText, int PositionInQuery, int Length)> m = tree.FindMaximalExactMatches(query, MinLength);
                intCount = m.Count;
                long c = 0;
                foreach ((int r, int q, int len) in m) c += ((long)r * 31) + ((long)q * 17) + len;
                intChecksum = c;
            }

            void B()
            {
                var sink = new ChecksumSink();
                WideMatching.FindMaximalExactMatches(tree, query.AsSpan(), MinLength, ref sink);
                wide = sink;
            }

            void BList() => _ = WideMatching.FindMaximalExactMatchesToList(tree, query.AsSpan(), MinLength);
            void BLong()
            {
                LongWideNavigator nav = WideNavigators.Long(tree.Index);
                var sink = new ChecksumSink();
                WideEngine.Mem<EsaNode64, LongWideNavigator, SpanQuery, ChecksumSink>(ref nav, new SpanQuery(query), MinLength, MatchOrder.TextPosition, ref sink);
            }

            var a = new List<double>();
            var a2 = new List<double>();
            var b = new List<double>();
            var bl = new List<double>();
            var bw = new List<double>();
            for (int round = -WarmUp; round < Rounds; round++)
            {
                double ta, ta2, tb, tl, tw;
                if ((round & 1) == 0) { ta = Time(A); tb = Time(B); ta2 = Time(A); tl = Time(BList); tw = Time(BLong); }
                else { tw = Time(BLong); tl = Time(BList); ta2 = Time(A); tb = Time(B); ta = Time(A); }
                if (round < 0) continue;
                a.Add(ta); a2.Add(ta2); b.Add(tb); bl.Add(tl); bw.Add(tw);
            }

            double ratio = Median(b) / Median(a), nullRatio = Median(a2) / Median(a);
            TestContext.Out.WriteLine(string.Create(CultureInfo.InvariantCulture,
                $"S33-COST ratio_wide_over_int={ratio:F3} null_int_over_int={nullRatio:F3} list_over_int={Median(bl) / Median(a):F3} long_navigator_over_int={Median(bw) / Median(a):F3} " +
                $"int_s={Median(a):F4} wide_s={Median(b):F4} head_steady_s={HeadSteadySeconds} wide_over_head={Median(b) / HeadSteadySeconds:F3} matches_int={intCount} matches_wide={wide.Count} checksum_equal={intChecksum == wide.Checksum} rounds={Rounds}"));
            Assert.That((wide.Count, wide.Checksum), Is.EqualTo((intCount, intChecksum)), "the two walks give the same matches");
            Assert.That(ratio, Is.LessThanOrEqualTo(1.03), "the wide MEM over the `int` MEM on the same index and query");
        }
    }

    [Test]
    public void StrandSpanForm_AgainstTheStringForm()
    {
        (EsaSuffixTree tree, string query) = Setup();
        using (tree)
        {
            StrandAlphabet dna = StrandAlphabet.Dna;
            long stringCount = 0;
            StrandChecksumSink span = default;
            void S() => stringCount = tree.FindMaximalExactMatches(query, MinLength, StrandMode.Both, dna).Count;
            void W()
            {
                var sink = new StrandChecksumSink();
                tree.FindMaximalExactMatches(query.AsSpan(), MinLength, StrandMode.Both, dna, ref sink);
                span = sink;
            }

            var s = new List<double>();
            var w = new List<double>();
            long allocString = 0, allocSpan = 0;
            for (int round = -WarmUp; round < Rounds; round++)
            {
                long before = GC.GetAllocatedBytesForCurrentThread();
                double ts, tw;
                if ((round & 1) == 0)
                {
                    ts = Time(S);
                    allocString = GC.GetAllocatedBytesForCurrentThread() - before;
                    before = GC.GetAllocatedBytesForCurrentThread();
                    tw = Time(W);
                    allocSpan = GC.GetAllocatedBytesForCurrentThread() - before;
                }
                else
                {
                    tw = Time(W);
                    allocSpan = GC.GetAllocatedBytesForCurrentThread() - before;
                    before = GC.GetAllocatedBytesForCurrentThread();
                    ts = Time(S);
                    allocString = GC.GetAllocatedBytesForCurrentThread() - before;
                }

                if (round >= 0) { s.Add(ts); w.Add(tw); }
            }

            TestContext.Out.WriteLine(string.Create(CultureInfo.InvariantCulture,
                $"S33-COST strand_both_span_over_string={Median(w) / Median(s):F3} string_s={Median(s):F4} span_s={Median(w):F4} string_bytes={allocString} span_bytes={allocSpan} matches_string={stringCount} matches_span={span.Count} rounds={Rounds}"));
            Assert.That(span.Count, Is.EqualTo(stringCount));
        }
    }
}
