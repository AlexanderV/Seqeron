using System.Diagnostics;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.Strands;

/// <summary>
/// S3.2, G2 and the registered row R3 (measurement; [Explicit], listed in <c>skips.tsv</c>): the cost of the second strand on the benchmark texts of 10^7 and 10^8 symbols, in memory, by the protocol of S3-0 M14: 10^5 patterns of
/// 20 letters for the count, 10^5 patterns of 8 letters with pages of 64 for locate, 7 rounds after 2 warm-up rounds, the forward arm (the existing member of the interface), the both arm (<see cref="StrandMode.Both"/>, one call) and the
/// null (the forward arm again) alternating in every round; <c>analysis/s3/s32/run_cost.sh</c> runs this test in 3 fresh processes and takes the median of the process medians. Needs <c>SEQERON_BENCH_DIR</c>
/// with <c>data/dna_10m.txt</c> and <c>data/dna_100m.txt</c>; <c>S32_COST_SIZES</c> (default <c>10m,100m</c>) selects the sizes and <c>S32_COST_ROUNDS</c> (default 7) the number of timed rounds.
/// </summary>
[TestFixture]
[Category("Measurement")]
[Explicit("Measurement of row R3 (work package S3.2): the benchmark inputs and minutes of build; run with SEQERON_BENCH_DIR=<dir> --filter FullyQualifiedName~StrandCostTests")]
public class StrandCostTests
{
    private const int Patterns = 100_000;
    private static int Rounds => int.TryParse(Environment.GetEnvironmentVariable("S32_COST_ROUNDS"), out int rounds) && rounds > 0 ? rounds : 7;
    private const int WarmUp = 2;

    private sealed record Figures(string Size, double CountUs, double LocateUs, double CountRatio, double CountNull, double LocateRatio, double LocateNull, double TwoSlicesRatio, double RawTwoSlicesRatio, double LocateWholeRatio, double LocateWholeSameType, double ProductOverInterface, double LocateWholeNull, bool AnswersEqual);

    private static readonly Dictionary<string, EsaSuffixTree> Trees = [];
    private static readonly Dictionary<string, byte[]> Texts = [];
    private static readonly Dictionary<string, Figures> Measured = [];

    private static string[] Sizes => (Environment.GetEnvironmentVariable("S32_COST_SIZES") ?? "10m,100m").Split(',');

    private static string DataFile(string size)
    {
        string? dir = Environment.GetEnvironmentVariable("SEQERON_BENCH_DIR");
        if (string.IsNullOrEmpty(dir)) Assert.Ignore("SEQERON_BENCH_DIR is not set");
        return Path.Combine(dir!, "data", $"dna_{size}.txt");
    }

    private static EsaSuffixTree TreeOf(string size)
    {
        if (Trees.TryGetValue(size, out EsaSuffixTree? tree)) return tree;
        byte[] text = File.ReadAllBytes(DataFile(size));
        using PackedDnaText packed = PackedDnaText.Pack(text);
        tree = EsaSuffixTreeFactory.CreateEsa(packed);
        Trees[size] = tree;
        Texts[size] = text;
        return tree;
    }

    private static char[][] Cut(byte[] text, int count, int length, ulong seed)
    {
        var rng = new SplitMix64(seed);
        var cut = new char[count][];
        for (int i = 0; i < count; i++)
        {
            int at = (int)(rng.Next() % (ulong)(text.Length - length));
            cut[i] = new char[length];
            for (int k = 0; k < length; k++) cut[i][k] = (char)text[at + k];
        }

        return cut;
    }

    private static double Seconds(Action a)
    {
        long t = Stopwatch.GetTimestamp();
        a();
        return Stopwatch.GetElapsedTime(t).TotalSeconds;
    }

    private static double Median(List<double> v)
    {
        double[] s = [.. v.Order()];
        return s.Length % 2 == 1 ? s[s.Length / 2] : 0.5 * (s[(s.Length / 2) - 1] + s[s.Length / 2]);
    }

    private static Figures Of(string size)
    {
        if (!Measured.TryGetValue(size, out Figures? figures)) Measured[size] = figures = Measure(size);
        return figures;
    }

    private static Figures Measure(string size)
    {
        EsaSuffixTree tree = TreeOf(size);
        byte[] text = Texts[size];
        char[][] p20 = Cut(text, Patterns, 20, 5), p8 = Cut(text, Patterns, 8, 6);
        StrandAlphabet dna = StrandAlphabet.Dna;
        var page = new long[64];
        var hits = new StrandHit[64];
        var reverseHits = new StrandHit[64];
        // the "whole answer" arms: spans that hold every hit of a strand (four times the mean number of hits per 8-mer), so that the second strand is really searched and written
        long meanHits = Math.Max(1, text.Length >> 16);
        var wholeForward = new long[Math.Max(64, (int)(4 * meanHits))];
        var wholeForwardHits = new StrandHit[wholeForward.Length];
        var wholeBoth = new StrandHit[2 * wholeForward.Length];
        var cf = new List<double>(); var cb = new List<double>(); var cn = new List<double>();
        var lf = new List<double>(); var lb = new List<double>(); var ln = new List<double>(); var ls = new List<double>(); var lr = new List<double>();
        var wf = new List<double>(); var wp = new List<double>(); var wb = new List<double>(); var wn = new List<double>();
        long sf = 0, sb = 0;
        for (int round = -WarmUp; round < Rounds; round++)
        {
            double a = Seconds(() => { long s = 0; foreach (char[] p in p20) { s += tree.LongCount(p); } sf = s; });
            double b = Seconds(() => { long s = 0; foreach (char[] p in p20) { s += tree.LongCount(p, StrandMode.Both, dna); } sb = s; });
            double a2 = Seconds(() => { long s = 0; foreach (char[] p in p20) { s += tree.LongCount(p); } sf = s; });
            double c = Seconds(() => { long s = 0; foreach (char[] p in p8) s += tree.Locate(p, 0, page); });
            double d = Seconds(() => { long s = 0; foreach (char[] p in p8) s += tree.Locate(p, StrandMode.Both, dna, 0, hits); });
            double c2 = Seconds(() => { long s = 0; foreach (char[] p in p8) s += tree.Locate(p, 0, page); });
            double two = Seconds(() => { long s = 0; foreach (char[] p in p8) { s += tree.Locate(p, StrandMode.Forward, dna, 0, hits); s += tree.Locate(p, StrandMode.Reverse, dna, 0, reverseHits); } });
            double raw = Seconds(() =>
            {
                long s = 0;
                Span<char> rc = stackalloc char[8];
                foreach (char[] p in p8)
                {
                    s += tree.Locate(p, 0, page);
                    dna.ReverseComplement(p, rc);
                    s += tree.Locate(rc, 0, page);
                }
            });
            double e = Seconds(() => { long s = 0; foreach (char[] p in p8) s += tree.Locate(p, 0, wholeForward); });
            double g = Seconds(() => { long s = 0; foreach (char[] p in p8) s += tree.Locate(p, StrandMode.Forward, dna, 0, wholeForwardHits); });
            double f = Seconds(() => { long s = 0; foreach (char[] p in p8) s += tree.Locate(p, StrandMode.Both, dna, 0, wholeBoth); });
            double e2 = Seconds(() => { long s = 0; foreach (char[] p in p8) s += tree.Locate(p, 0, wholeForward); });
            if (round < 0) continue;
            cf.Add(a); cb.Add(b); cn.Add(a2); lf.Add(c); lb.Add(d); ln.Add(c2); ls.Add(two); lr.Add(raw); wf.Add(e); wp.Add(g); wb.Add(f); wn.Add(e2);
        }

        return new Figures(size, Median(cf) / Patterns * 1e6, Median(lf) / Patterns * 1e6, Median(cb) / Median(cf), Median(cn) / Median(cf), Median(lb) / Median(lf), Median(ln) / Median(lf), Median(ls) / Median(lf), Median(lr) / Median(lf),
            Median(wb) / Median(wf), Median(wb) / Median(wp), Median(wp) / Median(wf), Median(wn) / Median(wf), sb >= sf);
    }

    private static void Print(Figures f)
        => TestContext.Out.WriteLine($"S32-COST size={f.Size} count_both_over_forward={f.CountRatio:F3} count_null={f.CountNull:F3} locate_pages64_both_over_forward={f.LocateRatio:F3} locate_pages64_null={f.LocateNull:F3} " +
            $"forward_count_us={f.CountUs:F3} forward_locate_page64_us={f.LocateUs:F3} locate_two_slices_over_forward={f.TwoSlicesRatio:F3} locate_two_raw_calls_over_forward={f.RawTwoSlicesRatio:F3} locate_whole_both_over_forward={f.LocateWholeRatio:F3} locate_whole_both_over_forward_same_type={f.LocateWholeSameType:F3} " +
            $"locate_whole_forward_product_over_interface={f.ProductOverInterface:F3} locate_whole_null={f.LocateWholeNull:F3} answersEqual={f.AnswersEqual} rounds={Rounds} patterns={Patterns} load={File.ReadAllText("/proc/loadavg").Split(' ')[0]}");

    [Test]
    public void BothOverForward_Count_InTheBand_At1e7_And1e8()
    {
        foreach (string size in Sizes)
        {
            Figures f = Of(size);
            Print(f);
            Assert.That(f.AnswersEqual, Is.True, "the count of both strands is at least the count of the forward strand");
            Assert.That(f.CountRatio, Is.InRange(1.8, 2.2), $"count, both / forward, {size}");
        }
    }

    [Test]
    public void BothOverForward_Locate_AtMost2_2_At1e7_And1e8()
    {
        foreach (string size in Sizes)
        {
            Figures f = Of(size);
            Print(f);
            Assert.That(f.LocateRatio, Is.LessThanOrEqualTo(2.2), $"locate, pages of 64, both / forward, {size}");
        }
    }

    [OneTimeTearDown]
    public void Release()
    {
        foreach (EsaSuffixTree t in Trees.Values) t.Dispose();
        Trees.Clear();
        Texts.Clear();
        Measured.Clear();
    }
}
