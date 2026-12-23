using System.Diagnostics;
using System.Globalization;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.Seeds;

/// <summary>A sink that reads every position of every seed through <c>Locate</c> into one reused page: the cost of the positions on top of the seed intervals.</summary>
internal struct SeedPositionsSink(EsaSuffixTree tree, long[] page) : ISeedSink
{
    internal long Seeds;
    internal long Positions;
    internal long Sum;

    public void Add(in Seed seed)
    {
        Seeds++;
        for (long skip = 0; ;)
        {
            int written = MatchingStatistics.Locate(tree, seed.Lo, seed.Hi, skip, page);
            if (written == 0) return;
            for (int i = 0; i < written; i++) Sum += page[i];
            Positions += written;
            skip += written;
        }
    }
}

/// <summary>
/// S3.5, rows R5 (G2, G3) (measurement; [Explicit], listed in <c>skips.tsv</c>): reads per second of seed intervals (no positions) on one thread and on four, at 10^8 symbols in memory, 20,000 reads of 150 symbols with 1 % substitutions, minimum
/// length 19, the other options at their defaults, forward strand; 7 rounds after 2 warm-ups, the order rotated, the null (the same loop twice) and the cost of the positions beside. <c>analysis/s3/s35/run_cost.sh</c> runs it in 3 fresh processes.
/// Needs <c>SEQERON_BENCH_DIR</c> with <c>data/dna_100m.txt</c>.
/// </summary>
[TestFixture]
[Category("Measurement")]
[Explicit("Measurement of row R5 (work package S3.5): the benchmark input; run with SEQERON_BENCH_DIR=<dir> --filter FullyQualifiedName~SeedCostTests")]
public class SeedCostTests
{
    private const int WarmUp = 2;
    private const int Rounds = 7;
    private const int Reads = 20_000;
    private const int Threads = 4;

    private static (EsaSuffixTree Tree, char[][] Reads) Setup()
    {
        string? dir = Environment.GetEnvironmentVariable("SEQERON_BENCH_DIR");
        Assert.That(dir, Is.Not.Null.And.Not.Empty, "SEQERON_BENCH_DIR must name the benchmark directory");
        byte[] text = File.ReadAllBytes(Path.Combine(dir!, "data", "dna_100m.txt"));
        using PackedDnaText packed = PackedDnaText.Pack(text);
        EsaSuffixTree tree = EsaSuffixTreeFactory.CreateEsa(packed);
        var rng = new SplitMix64(SeedReads.Seed);
        var reads = new char[Reads][];
        for (int i = 0; i < Reads; i++)
        {
            reads[i] = new char[SeedReads.Length];
            SeedReads.Next(rng, text.Length, reads[i], (position, destination) =>
            {
                for (int k = 0; k < destination.Length; k++) destination[k] = (char)text[position + k];
            });
        }

        return (tree, reads);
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

    private static SeedSumSink Sweep(EsaSuffixTree tree, char[][] reads, SeedOptions options, int first, int step)
    {
        var sink = new SeedSumSink();
        for (int i = first; i < reads.Length; i += step) SeedFinder.Find(tree, reads[i], options, ref sink);
        return sink;
    }

    private static SeedSumSink OnThreads(EsaSuffixTree tree, char[][] reads, SeedOptions options)
    {
        var sinks = new SeedSumSink[Threads];
        var threads = new Thread[Threads];
        for (int t = 0; t < Threads; t++)
        {
            int id = t;
            threads[t] = new Thread(() => sinks[id] = Sweep(tree, reads, options, id, Threads));
            threads[t].Start();
        }

        foreach (Thread thread in threads) thread.Join();
        var all = new SeedSumSink();
        foreach (SeedSumSink s in sinks)
        {
            all.Seeds += s.Seeds;
            all.SumLength += s.SumLength;
            all.SumCount += s.SumCount;
        }

        return all;
    }

    [Test]
    public void ReadsPerSecondPerThread_AtLeast10000_At1e8()
    {
        (EsaSuffixTree tree, char[][] reads) = Setup();
        using (tree)
        {
            var options = new SeedOptions(19);
            var page = new long[1024];
            SeedSumSink plain = default;
            SeedPositionsSink located = default;
            void Seeds() => plain = Sweep(tree, reads, options, 0, 1);
            void Positions()
            {
                var sink = new SeedPositionsSink(tree, page);
                foreach (char[] read in reads) SeedFinder.Find(tree, read, options, ref sink);
                located = sink;
            }

            // the positions alone: the Locate calls over the seeds that the reads have, collected once
            var kept = new SeedListSink([]);
            foreach (char[] read in reads) SeedFinder.Find(tree, read, options, ref kept);
            long listed = 0;
            void Locate()
            {
                long count = 0;
                foreach (Seed seed in kept.List)
                {
                    for (long skip = 0, written; (written = MatchingStatistics.Locate(tree, seed.Lo, seed.Hi, skip, page)) != 0; skip += written) count += written;
                }

                listed = count;
            }

            Seeds();
            var a = new List<double>();
            var a2 = new List<double>();
            var b = new List<double>();
            var c = new List<double>();
            for (int round = -WarmUp; round < Rounds; round++)
            {
                double ta, ta2, tb, tc;
                if ((round & 1) == 0) { ta = Time(Seeds); tb = Time(Positions); ta2 = Time(Seeds); tc = Time(Locate); }
                else { tc = Time(Locate); ta2 = Time(Seeds); tb = Time(Positions); ta = Time(Seeds); }
                if (round < 0) continue;
                a.Add(ta); a2.Add(ta2); b.Add(tb); c.Add(tc);
            }

            double rate = Reads / Median(a);
            TestContext.Out.WriteLine(string.Create(CultureInfo.InvariantCulture,
                $"S35-COST size=1e8 threads=1 reads_per_s={rate:F0} null_reads_per_s={Reads / Median(a2):F0} null_ratio={Median(a2) / Median(a):F3} with_positions_reads_per_s={Reads / Median(b):F0} with_positions_minus_without_us_per_read={(Median(b) - Median(a)) / Reads * 1e6:F3} locate_us_per_read={Median(c) / Reads * 1e6:F4} " +
                $"seeds_per_read={plain.Seeds / (double)Reads:F2} occurrences_per_read={plain.SumCount / (double)Reads:F2} positions_per_read={located.Positions / (double)Reads:F2} mean_seed_length={plain.SumLength / (double)plain.Seeds:F1} s3_0_reference_reads_per_s=17060 ratio_to_s3_0={rate / 17060:F3} rounds={Rounds}"));
            Assert.That(located.Positions, Is.EqualTo(plain.SumCount), "every occurrence of every seed was read");
            Assert.That(listed, Is.EqualTo(plain.SumCount), "the locate-only arm read them all too");
            Assert.That(rate, Is.GreaterThanOrEqualTo(10_000), "reads per second on one thread");
        }
    }

    [Test]
    public void ReadsPerSecond_FourThreads_AtLeast30000()
    {
        (EsaSuffixTree tree, char[][] reads) = Setup();
        using (tree)
        {
            var options = new SeedOptions(19);
            SeedSumSink one = default, four = default;
            void One() => one = Sweep(tree, reads, options, 0, 1);
            void Four() => four = OnThreads(tree, reads, options);
            Four();
            var a = new List<double>();
            var a2 = new List<double>();
            var s = new List<double>();
            for (int round = -WarmUp; round < Rounds; round++)
            {
                double ta, ta2, ts;
                if ((round & 1) == 0) { ta = Time(Four); ts = Time(One); ta2 = Time(Four); }
                else { ta2 = Time(Four); ts = Time(One); ta = Time(Four); }
                if (round < 0) continue;
                a.Add(ta); a2.Add(ta2); s.Add(ts);
            }

            double rate = Reads / Median(a);
            TestContext.Out.WriteLine(string.Create(CultureInfo.InvariantCulture,
                $"S35-COST size=1e8 threads={Threads} reads_per_s={rate:F0} null_reads_per_s={Reads / Median(a2):F0} null_ratio={Median(a2) / Median(a):F3} one_thread_reads_per_s={Reads / Median(s):F0} factor={Median(s) / Median(a):F2} processors={Environment.ProcessorCount} s3_0_reference_reads_per_s=54279 ratio_to_s3_0={rate / 54279:F3} rounds={Rounds}"));
            Assert.That((four.Seeds, four.SumLength, four.SumCount), Is.EqualTo((one.Seeds, one.SumLength, one.SumCount)), "the threads found what one thread finds");
            Assert.That(rate, Is.GreaterThanOrEqualTo(30_000), "reads per second on four threads");
        }
    }
}
