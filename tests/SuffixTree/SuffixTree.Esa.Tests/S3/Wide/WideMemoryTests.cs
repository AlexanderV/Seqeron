using System.Globalization;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.Wide;

/// <summary>
/// S3.3, G4 and the registered row R5 (measurement; [Explicit], listed in <c>skips.tsv</c>): the peak of <c>RssAnon</c> (a sampler thread, every 10 ms) during the wide walk of a 1 % query of 10^7 symbols fed in chunks of 2^20 symbols over an
/// opened container of 10^8 and of 5 x 10^8 symbols, for MEM, MUM <c>Reference</c>, MUM <c>Both</c> and the anchors, at most 320 MB. The containers are those named by <c>S33_CONTAINER_1E8</c> and <c>S33_CONTAINER_5E8</c> (built outside the
/// repository by the public builder); <c>S33_MEM_SIZES</c> (default <c>1e8,5e8</c>) selects the sizes.
/// </summary>
[TestFixture]
[Category("Measurement")]
[Explicit("Measurement of row R5 (work package S3.3): containers of 10^8 and 5 x 10^8 symbols; run with S33_CONTAINER_1E8=<file> S33_CONTAINER_5E8=<file> --filter FullyQualifiedName~WideMemoryTests")]
public class WideMemoryTests
{
    private const int QueryLength = 10_000_000;
    private const int Chunk = 1 << 20;
    private const double LimitMb = 320.0;

    private static char[] Query(EsaSuffixTree tree, ulong seed)
    {
        var rng = new SplitMix64(seed);
        long start = (long)(rng.Next() % (ulong)(tree.TextLength - QueryLength));
        var q = new char[QueryLength];
        EsaText text = tree.Index.TextView;
        for (int from = 0; from < QueryLength; from += 1 << 20) text.CopyTo(start + from, q.AsSpan(from, Math.Min(1 << 20, QueryLength - from)));
        const string alphabet = "ACGT";
        for (int i = 0; i < q.Length; i++)
        {
            if (rng.Next() % 100 == 0) q[i] = alphabet[(int)(rng.Next() % 4)];
        }

        return q;
    }

    [Test]
    public void RssAnon_AtMost320MB_At1e8_And5e8()
    {
        var worst = 0.0;
        foreach (string size in (Environment.GetEnvironmentVariable("S33_MEM_SIZES") ?? "1e8,5e8").Split(','))
        {
            string? path = Environment.GetEnvironmentVariable(size == "1e8" ? "S33_CONTAINER_1E8" : "S33_CONTAINER_5E8");
            Assert.That(path, Is.Not.Null.And.Not.Empty, $"S33_CONTAINER_{size.ToUpperInvariant()} must name the container (a missing input is a failure, never a skip)");
            Assert.That(File.Exists(path), Is.True, path);
            using EsaSuffixTree tree = SuffixIndexFactory.OpenIndex(path!);
            char[] query = Query(tree, 0x33E0UL);
            using var sampler = new WidePeakSampler();
            Assert.That(sampler.ReadMb(), Is.GreaterThanOrEqualTo(0), "RssAnon is readable");
            foreach ((MatchKind kind, MumUniqueness u, string name) in new[] { (MatchKind.MaximalExact, MumUniqueness.Both, "mem"), (MatchKind.MaximalUnique, MumUniqueness.Reference, "mum-reference"), (MatchKind.MaximalUnique, MumUniqueness.Both, "mum-both"), (MatchKind.Anchors, MumUniqueness.Both, "anchors") })
            {
                GC.Collect();
                double before = sampler.ReadMb();
                sampler.Start();
                var sink = new ChecksumSink();
                using (MatchStream stream = MatchStream.Create(tree, kind, 20, u))
                {
                    for (int from = 0; from < query.Length; from += Chunk) stream.Feed(query.AsSpan(from, Math.Min(Chunk, query.Length - from)), ref sink);
                    stream.Finish(ref sink);
                }

                (double peak, long samples) = sampler.Stop();
                worst = Math.Max(worst, peak);
                TestContext.Out.WriteLine(string.Create(CultureInfo.InvariantCulture, $"S33-MEM size={size} kind={name} peakRssAnonMb={peak:F1} samples={samples} beforeMb={before:F1} matches={sink.Count} queryLength={query.Length} limitMb={LimitMb}"));
                Assert.That(peak, Is.LessThanOrEqualTo(LimitMb), $"{size} {name}: the peak of RssAnon (MB)");
            }
        }

        TestContext.Out.WriteLine(string.Create(CultureInfo.InvariantCulture, $"S33-MEM worstPeakRssAnonMb={worst:F1} limitMb={LimitMb}"));
    }
}
