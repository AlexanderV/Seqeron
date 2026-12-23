using System.Diagnostics;
using System.Globalization;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.Ms;

/// <summary>A sink that goes through an interface (a reference to the interface type: no specialisation), the third form of S3-0 M5.</summary>
internal readonly struct MsInterfaceSink(IMatchingStatisticsSink target) : IMatchingStatisticsSink
{
    public void Add(long queryStart, long length, long lo, long hi) => target.Add(queryStart, length, lo, hi);
}

/// <summary>The target of <see cref="MsInterfaceSink"/>.</summary>
internal sealed class MsSumTarget : IMatchingStatisticsSink
{
    internal long SumLength;
    internal long SumCount;

    public void Add(long queryStart, long length, long lo, long hi)
    {
        SumLength += length;
        SumCount += hi - lo + 1;
    }
}

/// <summary>
/// A copy of the loop of <see cref="MsEngine"/> that writes the array directly (what "a separate array loop" would be): the body is the same line for line, the call of the sink is replaced by the store; the copy exists only to measure the rule
/// of the row R7 (a): a separate array loop is written only if it is at least 5 % faster than <c>Fill</c> at both sizes. It is not product code.
/// </summary>
internal static class MsArrayLoop
{
    internal static void Run<TNav>(ref TNav nav, ReadOnlySpan<char> query, Span<int> ms)
        where TNav : struct, IMsNavigator
    {
        long n = query.Length;
        long s = 0;
        long length = 0;
        MsLocus node = MsLocus.Root(nav.TextLength);
        while (s < n)
        {
            while (s + length < n)
            {
                int symbol = query[(int)(s + length)];
                if (length < node.Depth)
                {
                    if (nav.TextAt(node.Pos + length) != symbol) break;
                }
                else
                {
                    if (!nav.TryChild(in node, symbol, out MsLocus child)) break;
                    node = child;
                }

                length++;
            }

            ms[(int)s] = (int)length;
            if (length == 0)
            {
                s++;
                continue;
            }

            length--;
            if (length == 0)
            {
                node = MsLocus.Root(nav.TextLength);
            }
            else
            {
                nav.Link(in node, length, out MsLocus target);
                node = target;
            }

            s++;
        }
    }
}

/// <summary>
/// S3.4, G3 and the registered rows R4 and R7 (a) (measurement; [Explicit], listed in <c>skips.tsv</c>): the rate of the walk on the 1 % query (a window of the text with 1 % substitutions, 2 x 10^6 symbols), in memory, at 10^7 and 10^8 symbols,
/// through the public <c>Stream</c> with a struct sink that sums the lengths and the counts; alternating in one process (7 rounds after 2 warm-ups, the order rotated): the sink form, the same again (the null), the <c>Fill</c> form, the interface form,
/// and, for the rule of the one loop, a copy of the loop that writes the array directly. <c>analysis/s3/s34/run_cost.sh</c> runs it in 3 fresh processes. Needs <c>SEQERON_BENCH_DIR</c> with <c>data/dna_10m.txt</c> and <c>data/dna_100m.txt</c>.
/// </summary>
[TestFixture]
[Category("Measurement")]
[Explicit("Measurement of rows R4 and R7 (a) (work package S3.4): the benchmark inputs; run with SEQERON_BENCH_DIR=<dir> --filter FullyQualifiedName~MsCostTests")]
public class MsCostTests
{
    private const int WarmUp = 2;
    private const int QueryLength = 2_000_000;

    private static int Rounds => int.TryParse(Environment.GetEnvironmentVariable("S34_COST_ROUNDS"), out int r) && r > 0 ? r : 7;

    private static (EsaSuffixTree Tree, string Query) Setup(string file)
    {
        string? dir = Environment.GetEnvironmentVariable("SEQERON_BENCH_DIR");
        Assert.That(dir, Is.Not.Null.And.Not.Empty, "SEQERON_BENCH_DIR must name the benchmark directory");
        byte[] text = File.ReadAllBytes(Path.Combine(dir!, "data", file));
        using PackedDnaText packed = PackedDnaText.Pack(text);
        EsaSuffixTree tree = EsaSuffixTreeFactory.CreateEsa(packed);
        var rng = new SplitMix64(2);
        int start = (int)(rng.Next() % (ulong)(text.Length - QueryLength));
        var q = new char[QueryLength];
        const string alphabet = "ACGT";
        for (int i = 0; i < q.Length; i++)
        {
            char c = (char)text[start + i];
            if (rng.Next() % 100 == 0)
            {
                char d;
                do d = alphabet[(int)(rng.Next() % 4)];
                while (d == c);
                c = d;
            }

            q[i] = c;
        }

        return (tree, new string(q));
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

    [TestCase("dna_10m.txt", 1.5)]
    [TestCase("dna_100m.txt", 0.8)]
    public void Rate_AtLeast1_5M_At1e7_And0_8M_At1e8(string file, double minMillionSymbolsPerSecond)
    {
        (EsaSuffixTree tree, string query) = Setup(file);
        using (tree)
        {
            var ints = new int[query.Length];
            var longs = new long[query.Length];
            var counts = new long[query.Length];
            MsSumSink sum = default;
            var target = new MsSumTarget();
            void Sink()
            {
                var sink = new MsSumSink();
                MatchingStatistics.Stream(tree, query.AsSpan(), ref sink);
                sum = sink;
            }

            void Fill() => MatchingStatistics.Fill(tree, query.AsSpan(), ints);
            void FillCounts() => MatchingStatistics.Fill(tree, query.AsSpan(), Strand.Forward, null, longs, counts);
            void Interface()
            {
                var sink = new MsInterfaceSink(target);
                MatchingStatistics.Stream(tree, query.AsSpan(), ref sink);
            }

            var a = new List<double>();
            var a2 = new List<double>();
            var f = new List<double>();
            var fc = new List<double>();
            var i = new List<double>();
            for (int round = -WarmUp; round < Rounds; round++)
            {
                double ta, ta2, tf, tfc, ti;
                if ((round & 1) == 0) { ta = Time(Sink); tf = Time(Fill); ta2 = Time(Sink); ti = Time(Interface); tfc = Time(FillCounts); }
                else { tfc = Time(FillCounts); ti = Time(Interface); ta2 = Time(Sink); tf = Time(Fill); ta = Time(Sink); }
                if (round < 0) continue;
                a.Add(ta); a2.Add(ta2); f.Add(tf); fc.Add(tfc); i.Add(ti);
            }

            double rate = query.Length / Median(a) / 1e6;
            string tag = file.Contains("100m", StringComparison.Ordinal) ? "1e8" : "1e7";
            TestContext.Out.WriteLine(string.Create(CultureInfo.InvariantCulture,
                $"S34-COST size={tag} rate_msps={rate:F3} null_rate_msps={query.Length / Median(a2) / 1e6:F3} null_ratio={Median(a2) / Median(a):F3} fill_int_msps={query.Length / Median(f) / 1e6:F3} fill_over_sink={Median(f) / Median(a):F3} " +
                $"fill_counts_msps={query.Length / Median(fc) / 1e6:F3} interface_msps={query.Length / Median(i) / 1e6:F3} interface_over_sink={Median(i) / Median(a):F3} s3_0_reference_msps={(tag == "1e7" ? 5.19 : 2.79)} ratio_to_s3_0={rate / (tag == "1e7" ? 5.19 : 2.79):F3} " +
                $"hours_for_3e9={3e9 / (rate * 1e6) / 3600:F2} mean_ms={sum.SumLength / (double)sum.Starts:F1} rounds={Rounds}"));
            Assert.That(rate, Is.GreaterThanOrEqualTo(minMillionSymbolsPerSecond), $"{tag}: million query symbols per second on the 1 % query");
        }
    }

    /// <summary>The rule of the one loop (G6 (a)): <c>Fill</c> against a copy of the loop that writes the array; the array loop is worth writing only if it is at least 5 % faster at both sizes.</summary>
    [TestCase("dna_10m.txt")]
    [TestCase("dna_100m.txt")]
    public void ArrayLoop_AgainstFill_TheRuleOfTheOneLoop(string file)
    {
        (EsaSuffixTree tree, string query) = Setup(file);
        using (tree)
        {
            var viaFill = new int[query.Length];
            var viaLoop = new int[query.Length];
            void Fill() => MatchingStatistics.Fill(tree, query.AsSpan(), viaFill);
            void Loop()
            {
                NarrowMsNavigator nav = MsNavigators.Narrow(tree.Index);
                MsArrayLoop.Run(ref nav, query.AsSpan(), viaLoop);
            }

            var a = new List<double>();
            var a2 = new List<double>();
            var b = new List<double>();
            for (int round = -WarmUp; round < Rounds; round++)
            {
                double ta, ta2, tb;
                if ((round & 1) == 0) { ta = Time(Fill); tb = Time(Loop); ta2 = Time(Fill); }
                else { ta2 = Time(Fill); tb = Time(Loop); ta = Time(Fill); }
                if (round < 0) continue;
                a.Add(ta); a2.Add(ta2); b.Add(tb);
            }

            string tag = file.Contains("100m", StringComparison.Ordinal) ? "1e8" : "1e7";
            double ratio = Median(a) / Median(b);
            TestContext.Out.WriteLine(string.Create(CultureInfo.InvariantCulture,
                $"S34-COST size={tag} fill_over_array_loop={ratio:F3} null_ratio={Median(a2) / Median(a):F3} fill_s={Median(a):F4} array_loop_s={Median(b):F4} equal={viaFill.AsSpan().SequenceEqual(viaLoop)} array_loop_at_least_5_percent_faster={ratio >= 1.05} rounds={Rounds}"));
            Assert.That(viaLoop, Is.EqualTo(viaFill), "the copy of the loop computes the same lengths");
        }
    }
}
