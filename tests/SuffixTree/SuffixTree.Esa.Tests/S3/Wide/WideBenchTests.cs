using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.Wide;

/// <summary>
/// S3.3, registered row R2 (a) and (b) (explicit, listed in <c>skips.tsv</c>): the 64-bit copies against the `int` code on the benchmark inputs (<c>dna_10m</c>, <c>rep_10m</c>, <c>prot_1m</c> of <c>$SEQERON_BENCH_DIR/data</c>) and on the 12 reference
/// containers of S2 (<c>$S33_REF_DIR</c>, files <c>ref_{kind}_{n}.sesa</c> of the rows of <c>reference_hashes.tsv</c>), with the query families of S3-0: random, windows with 1 % and 10 % substitutions, the text itself, its reverse, a 100 kbp window,
/// for MEM, MUM <c>Both</c> and <c>Reference</c>, the anchors and the LCS members, on the public path, the widened 32-bit instantiation and the long-navigator instantiation. A missing input is a failure, never a skip.
/// </summary>
[TestFixture]
[Category("Wide")]
[Explicit("Heavy (S3.3): the benchmark inputs and the reference containers; run with SEQERON_BENCH_DIR=<dir> S33_REF_DIR=<dir> --filter Category=Wide")]
public class WideBenchTests
{
    private static string BenchFile(string name)
    {
        string? dir = Environment.GetEnvironmentVariable("SEQERON_BENCH_DIR");
        Assert.That(dir, Is.Not.Null.And.Not.Empty, "SEQERON_BENCH_DIR must name the benchmark directory (a missing input is a failure, never a skip)");
        string path = Path.Combine(dir!, "data", name);
        Assert.That(File.Exists(path), Is.True, path);
        return path;
    }

    /// <summary>The query families of S3-0 over <paramref name="text"/> (windows are cut at random places, the letters of a substitution are drawn from the text's own alphabet).</summary>
    internal static IEnumerable<(string Name, string Query)> Queries(string text, ulong seed, int window = 100_000)
    {
        var rng = new SplitMix64(seed);
        char[] alphabet = [.. text.Take(Math.Min(text.Length, 100_000)).Distinct().Order()];
        string Mutate(string s, double rate)
        {
            char[] c = s.ToCharArray();
            for (int i = 0; i < c.Length; i++)
            {
                if (rng.Next() % 1_000_000 < (ulong)(rate * 1_000_000)) c[i] = alphabet[(int)(rng.Next() % (ulong)alphabet.Length)];
            }

            return new string(c);
        }

        int w = Math.Min(window, text.Length);
        string Window() => text.Substring((int)(rng.Next() % (ulong)(text.Length - w + 1)), w);
        yield return ("random", new string(Enumerable.Range(0, w).Select(_ => alphabet[(int)(rng.Next() % (ulong)alphabet.Length)]).ToArray()));
        yield return ("window-1pct", Mutate(Window(), 0.01));
        yield return ("window-10pct", Mutate(Window(), 0.10));
        yield return ("window-100kbp", Window());
        yield return ("text-itself", text);
        yield return ("text-reversed", new string(text.Reverse().ToArray()));
    }

    /// <summary>All the operations of one query on one tree through the three instantiations against the `int` code; prints one line per operation.</summary>
    internal static long CompareAll(EsaSuffixTree tree, string name, string query, int min, string backing)
    {
        long differences = 0;
        void Check(string op, Func<List<WideMatch>> expected, Func<WideVariant, List<WideMatch>> actual)
        {
            List<WideMatch> e = expected();
            foreach (WideVariant v in WideRun.Variants)
            {
                string? d = WideRun.Diff(e, actual(v));
                if (d is not null) differences++;
                TestContext.Out.WriteLine($"S33-REPORT definition=bench-{op} input={name} backing={backing} variant={v} matches={e.Count} differences={(d is null ? 0 : 1)}{(d is null ? string.Empty : " " + d)}");
            }
        }

        Check("mem", () => WideRun.IntMem(tree, query, min), v => WideRun.Mem(tree, query, min, v));
        Check("mum-both", () => WideRun.IntMum(tree, query, min, MumUniqueness.Both), v => WideRun.Mum(tree, query, min, MumUniqueness.Both, v));
        Check("mum-reference", () => WideRun.IntMum(tree, query, min, MumUniqueness.Reference), v => WideRun.Mum(tree, query, min, MumUniqueness.Reference, v));
        Check("anchors", () => WideRun.IntAnchors(tree, query, min), v => WideRun.Anchors(tree, query, min, v));
        var tallies = new Tallies();
        WideChecks.Lcs(tallies, new QueryCase("bench", 0, string.Empty, query, min), tree, backing);
        differences += tallies.Differences;
        TestContext.Out.WriteLine($"S33-REPORT definition=bench-lcs input={name} backing={backing} differences={tallies.Differences}{(tallies.First is null ? string.Empty : " " + tallies.First)}");
        return differences;
    }

    [TestCase("dna_10m.txt", 20)]
    [TestCase("rep_10m.txt", 20)]
    [TestCase("prot_1m.txt", 8)]
    public void MemMumAnchors_EqualTheIntCode_OnTheBenchInputs(string file, int min)
    {
        string path = BenchFile(file);
        string text = File.ReadAllText(path).Trim();
        long differences = 0;
        using (EsaSuffixTree memory = EsaSuffixTree.Build(text))
        {
            foreach ((string name, string query) in Queries(text, 0x33C0DEUL)) differences += CompareAll(memory, $"{file}/{name}", query, min, "memory");
        }

        string work = Path.Combine(Path.GetTempPath(), "esa-s33-" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(work);
        try
        {
            string target = Path.Combine(work, "text.sesa");
            EsaIndexBuilder.Build(IIndexInput.FromTextFile(path), target, new EsaBuildOptions { Threads = 4, Fsync = false });
            using EsaSuffixTree container = SuffixIndexFactory.OpenIndex(target);
            foreach ((string name, string query) in Queries(text, 0x33C0DFUL)) differences += CompareAll(container, $"{file}/{name}", query, min, "container");
        }
        finally
        {
            Directory.Delete(work, true);
        }

        Assert.That(differences, Is.Zero);
    }

    public static IEnumerable<TestCaseData> ReferenceRows()
    {
        foreach (string kind in new[] { "dna", "genome", "rep", "prot" })
        {
            foreach (long n in new[] { 1_000_000L, 10_000_000L, 100_000_000L }) yield return new TestCaseData(kind, n).SetArgDisplayNames($"{kind} {n}");
        }
    }

    [TestCaseSource(nameof(ReferenceRows))]
    public void TheReferenceContainer_Opens_AndEqualsTheIntCode(string kind, long n)
    {
        string? dir = Environment.GetEnvironmentVariable("S33_REF_DIR");
        Assert.That(dir, Is.Not.Null.And.Not.Empty, "S33_REF_DIR must name the directory of the 12 reference containers (a missing input is a failure, never a skip)");
        string path = Path.Combine(dir!, $"ref_{kind}_{n}.sesa");
        Assert.That(File.Exists(path), Is.True, path);
        using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(path);
        Assert.That(tree.TextLength, Is.EqualTo(n));
        int min = kind == "prot" ? 8 : 20;
        string head = tree.Index.TextView.Substring(0, (int)Math.Min(n, 1_000_000));
        long differences = 0;
        int taken = 0;
        foreach ((string name, string query) in Queries(head, 0x33AB00UL + (ulong)n))
        {
            if (name is "text-itself" or "text-reversed") continue;
            differences += CompareAll(tree, $"{kind}_{n}/{name}", query, min, "container");
            taken++;
        }

        differences += CompareAll(tree, $"{kind}_{n}/prefix-1M", head, min, "container");
        Assert.That(taken, Is.EqualTo(4));
        Assert.That(differences, Is.Zero);
    }
}
