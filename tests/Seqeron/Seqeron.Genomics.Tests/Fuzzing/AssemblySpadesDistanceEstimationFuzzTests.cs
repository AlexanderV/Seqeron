using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Tests.Unit.Alignment;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for ASSEMBLY-DBG-001 R13-WP1 (SPAdes DistanceEstimation, F1000-F1019): random graphs (loops, parallel edges, self-conjugate edges, edges up to 9000 k-mers), random libraries and random
/// raw paired indices never throw (except the documented <c>VERIFY</c> of an insert size that does not exceed k + 2 + deviation), are deterministic, keep the conjugate symmetry of every index
/// (a point (a, b, d) has the point (conj b, conj a, d - |a| + |b|) of the same weight), report <c>ClusteredIndexSize</c> equal to the number of listed points, never increase the number of
/// points through the weight filter, keep every clustered weight at or above the filter threshold, and the scaffolding switch / the improver switch change only their own index.
/// </summary>
[TestFixture]
public class AssemblySpadesDistanceEstimationFuzzTests
{
    private static string Rc(string s) =>
        new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

    private static (List<string> Seqs, int K) RandomGraph(Random rng)
    {
        int k = rng.Next(5, 10);
        int nv = rng.Next(3, 8);
        var verts = new List<string>();
        while (verts.Count < nv)
        {
            string v = new(Enumerable.Range(0, k).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
            if (v != Rc(v) && !verts.Contains(v) && !verts.Contains(Rc(v))) verts.Add(v);
        }

        var seqs = new HashSet<string>();
        int[] lengths = { 1, 2, 5, 20, 90, 300, 1200, 8000, 9000 };
        for (int i = rng.Next(nv, 2 * nv + 3); i > 0; i--)
        {
            string s = verts[rng.Next(nv)], t = verts[rng.Next(nv)];
            if (rng.Next(2) == 0) s = Rc(s);
            if (rng.Next(2) == 0) t = Rc(t);
            int len = lengths[rng.Next(rng.Next(6) == 0 ? lengths.Length : 7)];
            string e = s + new string(Enumerable.Range(0, len).Select(_ => "ACGT"[rng.Next(4)]).ToArray()) + t;
            seqs.Add(e);
            seqs.Add(Rc(e));
        }

        if (rng.Next(5) == 0)
        {
            string x = new(Enumerable.Range(0, k + rng.Next(1, 30)).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
            seqs.Add(x + Rc(x));
        }

        return (seqs.OrderBy(x => x, StringComparer.Ordinal).ToList(), k);
    }

    [Test]
    public void RandomGraphsAndRawIndices_HoldInvariants()
    {
        var rng = new Random(20261217);
        int usableRuns = 0, withPoints = 0, withScaffolding = 0;
        for (int it = 0; it < 120; it++)
        {
            var (seqs, k) = RandomGraph(rng);
            var cov = seqs.Select(_ => 10.0 + rng.Next(40)).ToList();
            for (int i = 0; i < seqs.Count; i++) cov[i] = cov[seqs.IndexOf(Rc(seqs[i]))];
            double mean = rng.Next(150, 900) + rng.NextDouble(), dev = rng.Next(5, 60) + rng.NextDouble();
            var dist = Enumerable.Range((int)(mean - 3 * dev), (int)(6 * dev) + 1).ToDictionary(x => x, x => (long)rng.Next(1, 100));
            var probe = SequenceAssembler_DeBruijnSpadesR13_Tests.Build(seqs, cov, k, mean, dev, 100, dist, Array.Empty<(int, int, int, double)>());
            var edge = probe.Edges.ToDictionary(e => e.Id);
            var raw = new List<(int, int, int, double)>();
            for (int i = rng.Next(0, 40); i > 0; i--)
            {
                int a = rng.Next(seqs.Count), b = rng.Next(seqs.Count);
                int d = rng.Next(-60, (int)mean + 300);
                double w = rng.Next(1, 12);
                raw.Add((a, b, d, w));
                raw.Add((edge[b].Conjugate, edge[a].Conjugate, d - edge[a].Length + edge[b].Length, w));
            }

            var info = SequenceAssembler_DeBruijnSpadesR13_Tests.Build(seqs, cov, k, mean, dev, 100, dist, raw
                .GroupBy(r => (r.Item1, r.Item2, r.Item3)).Select(g => (g.Key.Item1, g.Key.Item2, g.Key.Item3, g.Sum(r => r.Item4))));
            SpadesDistanceEstimationResult got;
            try
            {
                got = SequenceAssembler.EstimateSpadesDistances(info);
            }
            catch (InvalidOperationException)
            {
                Assert.That(mean + Math.Floor(dev), Is.LessThanOrEqualTo(k + 2 + 1), "VERIFY only for insert sizes that do not exceed k + 2 + deviation");
                continue;
            }

            usableRuns++;
            var again = SequenceAssembler.EstimateSpadesDistances(info);
            var lib = got.Libraries.Single();
            Assert.That(again.Libraries.Single().Clustered, Is.EqualTo(lib.Clustered), "deterministic");
            Assert.That(again.Libraries.Single().Scaffolding, Is.EqualTo(lib.Scaffolding));
            Assert.That(lib.ClusteredIndexSize, Is.EqualTo(lib.Clustered.Count));
            Assert.That(lib.ScaffoldingIndexSizeAfterFilter, Is.EqualTo(lib.Scaffolding.Count));
            Assert.That(lib.ClusteredIndexSizeAfterFilter, Is.LessThanOrEqualTo(lib.ClusteredIndexSizeBeforeFilter));
            Assert.That(lib.ScaffoldingIndexSizeAfterFilter, Is.LessThanOrEqualTo(lib.ScaffoldingIndexSizeBeforeFilter));
            Assert.That(lib.ImproverStats, Has.Count.EqualTo(2));
            Assert.That(lib.ImproverStats.All(s => s.Missing >= 0 && s.Contradictional >= 0), Is.True);
            Assert.That(lib.Clustered.All(p => p.Weight >= 2.0 - 1e-6), Is.True, "every clustered weight passes the filter (the improver copies weights of kept points)");
            Assert.That(lib.Scaffolding.All(p => p.Weight >= 0), Is.True);
            foreach (var index in new[] { lib.Clustered, lib.Scaffolding })
            {
                foreach (var p in index)
                {
                    int c1 = edge[p.Second].Conjugate, c2 = edge[p.First].Conjugate;
                    double d = p.Distance - edge[p.First].Length + edge[p.Second].Length;
                    Assert.That(index.Any(q => q.First == c1 && q.Second == c2 && Math.Abs(q.Distance - d) < 1e-3 && Math.Abs(q.Weight - p.Weight) <= 1e-6 * Math.Max(1, p.Weight)), Is.True,
                        $"iteration {it}: conjugate of ({p.First}, {p.Second}, {p.Distance})");
                }
            }

            var noScaffolding = SequenceAssembler.EstimateSpadesDistances(info, new SpadesDistanceEstimationOptions { ScaffoldingIndex = false }).Libraries.Single();
            Assert.That(noScaffolding.Scaffolding, Is.Empty);
            Assert.That(noScaffolding.Clustered, Is.EqualTo(lib.Clustered), "the scaffolding switch does not touch the clustered index");
            var noImprover = SequenceAssembler.EstimateSpadesDistances(info, new SpadesDistanceEstimationOptions { ImprovePairedInfo = false }).Libraries.Single();
            Assert.That(noImprover.ImproverStats, Is.Empty);
            Assert.That(noImprover.Scaffolding, Is.EqualTo(lib.Scaffolding), "the improver does not touch the scaffolding index");
            if (lib.Clustered.Any(p => p.First != p.Second)) withPoints++;
            if (lib.Scaffolding.Any(p => p.First != p.Second)) withScaffolding++;
        }

        Assert.That(usableRuns, Is.GreaterThanOrEqualTo(100));
        Assert.That(withPoints, Is.GreaterThanOrEqualTo(15));
        Assert.That(withScaffolding, Is.GreaterThanOrEqualTo(15));
    }

    [Test]
    public void FullPipeline_RandomPairedReads_NeverThrowsAndMatchesThePairInfoStage()
    {
        var rng = new Random(20261218);
        for (int it = 0; it < 12; it++)
        {
            int rl = rng.Next(40, 70), glen = rng.Next(300, 900), insert = rng.Next(rl + 20, 240);
            string genome = new(Enumerable.Range(0, glen).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
            var reads = new List<string>();
            for (int s = 0; s + insert <= glen; s += rng.Next(2, 7))
            {
                reads.Add(genome.Substring(s, rl));
                reads.Add(Rc(genome.Substring(s + insert - rl, rl)));
            }

            var libs = new[] { new SpadesPairedLibrary(insert, rng.Next(0, 20)) };
            int k = 15 + 2 * rng.Next(0, 3);
            SpadesDistanceEstimationResult? got = null;
            Assert.DoesNotThrow(() => got = SequenceAssembler.AssembleDeBruijnSpadesDistances(reads, new[] { k }, libs), $"iteration {it}");
            var info = SequenceAssembler.AssembleDeBruijnSpadesPairInfo(reads, new[] { k }, libs);
            Assert.That(got!.PairInfo.Libraries.Select(l => l.RawIndex.Count), Is.EqualTo(info.Libraries.Select(l => l.RawIndex.Count)));
            Assert.That(got.Libraries.Count, Is.EqualTo(info.Libraries.Count(l => l.Usable)));
        }
    }
}
