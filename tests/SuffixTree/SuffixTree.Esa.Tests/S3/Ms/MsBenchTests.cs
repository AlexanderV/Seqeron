using System.Globalization;
using System.Security.Cryptography;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.Ms;

/// <summary>A sink that compares every event with the three arrays of a reference walk (the interval of an empty match is the root there and is not compared) and counts the differences: nothing grows with the query.</summary>
internal readonly struct MsCompareSink(int[] length, int[] lo, int[] hi, long[] counters) : IMatchingStatisticsSink
{
    public void Add(long queryStart, long referenceLength, long lo0, long hi0)
    {
        counters[0]++;
        int i = (int)queryStart;
        if (length[i] != referenceLength || (referenceLength > 0 && (lo[i] != lo0 || hi[i] != hi0))) counters[1]++;
    }
}

/// <summary>
/// S3.4, G1 and the registered row R2 (d) (measurement; [Explicit], listed in <c>skips.tsv</c>): the walk of the product against the production walk of S3-0 (the suffix-link walk of <c>SuffixTreeAlgorithms</c> and the locus walk of the probe,
/// <see cref="ProbeWalks"/>) on <c>dna_10m</c> and <c>dna_100m</c>, in memory and over the reference containers (<c>ref_dna_10000000.sesa</c>, <c>ref_dna_100000000.sesa</c>, whose SHA-256 is checked against its row of
/// <c>reference_hashes.tsv</c>), 10^7 query symbols each, four families: random, a window of the text with 1 % substitutions, with 10 %, the text itself (its first 10^7 symbols): every <c>(length, lo, hi)</c> equal. Lines <c>S34-REPORT</c> print
/// the counts. Needs <c>SEQERON_BENCH_DIR</c> (the data) and <c>S34_REF_DIR</c> (the reference containers; default <c>$SEQERON_BENCH_DIR/s33/containers</c>).
/// </summary>
[TestFixture]
[Category("Measurement")]
[Explicit("Row R2 (d) of S3.4: the walk against the production walk of S3-0 on dna_10m and dna_100m, in memory and over containers; run with SEQERON_BENCH_DIR=<dir> --filter FullyQualifiedName~MsBenchTests")]
public class MsBenchTests
{
    private const int QueryLength = 10_000_000;

    private static string BenchDir => Environment.GetEnvironmentVariable("SEQERON_BENCH_DIR") ?? throw new InvalidOperationException("SEQERON_BENCH_DIR must name the benchmark directory");

    private static string RefDir => Environment.GetEnvironmentVariable("S34_REF_DIR") ?? Path.Combine(BenchDir, "s33", "containers");

    private static string Mutate(byte[] text, int start, int length, int percent, ulong seed)
    {
        var rng = new SplitMix64(seed);
        var q = new char[length];
        const string alphabet = "ACGT";
        for (int i = 0; i < length; i++)
        {
            char c = (char)text[start + i];
            if (percent > 0 && (int)(rng.Next() % 100) < percent)
            {
                char d;
                do d = alphabet[(int)(rng.Next() % 4)];
                while (d == c);
                c = d;
            }

            q[i] = c;
        }

        return new string(q);
    }

    private static IEnumerable<(string Name, string Query)> Families(byte[] text)
    {
        var rng = new SplitMix64(7);
        const string alphabet = "ACGT";
        yield return ("random", string.Create(QueryLength, rng, static (span, r) =>
        {
            for (int i = 0; i < span.Length; i++) span[i] = alphabet[(int)(r.Next() % 4)];
        }));
        int start = text.Length > QueryLength ? (int)(rng.Next() % (ulong)(text.Length - QueryLength)) : 0;
        yield return ("window1", Mutate(text, start, QueryLength, 1, 11));
        yield return ("window10", Mutate(text, start, QueryLength, 10, 12));
        yield return ("text", Mutate(text, 0, QueryLength, 0, 13));
    }

    private static void CheckTree(string tag, EsaSuffixTree tree, byte[] text, MsTallies tallies)
    {
        EsaIndex index = tree.Index;
        foreach ((string name, string query) in Families(text))
        {
            var length = new int[query.Length];
            var lo = new int[query.Length];
            var hi = new int[query.Length];
            EsaNavigator nav = index.CreateNavigator();
            ProbeWalks.WalkLinks(ref nav, query, length, lo, hi);
            foreach (bool locus in new[] { false, true })
            {
                int[] length2 = new int[query.Length], lo2 = new int[query.Length], hi2 = new int[query.Length];
                int[] l = length, a = lo, b = hi;
                if (locus)
                {
                    ProbeWalks.WalkLocus(index, ref nav, query, length2, lo2, hi2);
                    l = length2;
                    a = lo2;
                    b = hi2;
                    // the probe's two walks against each other first
                    var cross = new long[2];
                    var checkProbe = new MsCompareSink(length, lo, hi, cross);
                    for (int i = 0; i < query.Length; i++) checkProbe.Add(i, l[i], a[i], b[i]);
                    Tally probe = tallies.Of($"probe-A-against-B-{tag}-{name}");
                    probe.Count(1, 1, query.Length);
                    if (cross[1] != 0) probe.Differ($"{tag} {name}: the two walks of the probe differ at {cross[1]} starts");
                }

                var counters = new long[2];
                var sink = new MsCompareSink(l, a, b, counters);
                MatchingStatistics.Stream(tree, query, ref sink);
                Tally t = tallies.Of($"{tag}-{name}-against-{(locus ? "probe-locus-walk" : "production-link-walk")}");
                t.Count(1, 1, (int)counters[0]);
                if (counters[1] != 0) t.Differ($"{tag} {name}: {counters[1]} differences in {counters[0]} starts");

                // the long views over the same index (every index is served by them): the same events
                var longCounters = new long[2];
                var longSink = new MsCompareSink(l, a, b, longCounters);
                LongMsNavigator wide = MsNavigators.Long(index);
                MsEngine.Run<LongMsNavigator, SpanQuery, MsCompareSink>(ref wide, new SpanQuery(query), ref longSink);
                Tally tl = tallies.Of($"{tag}-{name}-long-views-against-{(locus ? "probe-locus-walk" : "production-link-walk")}");
                tl.Count(1, 1, (int)longCounters[0]);
                if (longCounters[1] != 0) tl.Differ($"{tag} {name}: the long views differ at {longCounters[1]} of {longCounters[0]} starts");
            }
        }
    }

    [TestCase("dna_10m.txt", "ref_dna_10000000.sesa")]
    [TestCase("dna_100m.txt", "ref_dna_100000000.sesa")]
    public void Dna10m_Dna100m_MemoryAndContainer_EqualTheProductionWalk(string file, string container)
    {
        byte[] text = File.ReadAllBytes(Path.Combine(BenchDir, "data", file));
        var tallies = new MsTallies();
        string size = file.Contains("100m", StringComparison.Ordinal) ? "1e8" : "1e7";
        using (PackedDnaText packed = PackedDnaText.Pack(text))
        using (EsaSuffixTree memory = EsaSuffixTreeFactory.CreateEsa(packed))
        {
            CheckTree($"{size}-memory", memory, text, tallies);
        }

        string path = Path.Combine(RefDir, container);
        Assert.That(File.Exists(path), Is.True, $"{path}: a missing input is a failure, never a skip");
        if (size == "1e8") Assert.That(Sha256Of(path), Is.EqualTo(ReferenceHash(container)), "the container is the reference container of its row of reference_hashes.tsv");
        using (EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(path))
        {
            CheckTree($"{size}-container", tree, text, tallies);
        }

        tallies.Report("explicit", size);
        Assert.That(tallies.Differences, Is.Zero, tallies.First);
    }

    private static string Sha256Of(string path)
    {
        using FileStream stream = File.OpenRead(path);
        return Convert.ToHexStringLower(SHA256.HashData(stream));
    }

    private static string ReferenceHash(string container)
    {
        string name = Path.GetFileNameWithoutExtension(container);
        string[] parts = name.Split('_');
        string kind = parts[1], n = parts[2];
        foreach (string line in File.ReadLines(Path.Combine(MummerCorpus.RepositoryRoot, "docs", "refactoring", "suffix-tree-upgrade", "analysis", "s1b-handoff", "reference_hashes.tsv")).Skip(1))
        {
            string[] cells = line.Split('\t');
            if (cells[0] == kind && cells[1] == n) return cells[3];
        }

        throw new InvalidOperationException($"no row {kind} {n} in reference_hashes.tsv");
    }
}
