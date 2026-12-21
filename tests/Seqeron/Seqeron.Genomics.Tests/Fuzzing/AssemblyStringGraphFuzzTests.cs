// ASSEMBLY-STRINGGRAPH-001 — fuzz: random (also repetitive, noisy, both-strand, gapped) read sets never throw, are deterministic,
// and every unitig of an error-free read set occurs in the genome (either strand).
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Fuzzing;

[TestFixture]
public class AssemblyStringGraphFuzzTests
{
    private static string Rc(string s) => string.Concat(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }));

    [Test]
    public void AssembleStringGraph_RandomReadSets_NeverThrow_Deterministic_WellFormed()
    {
        var rng = new Random(20_261_203);
        for (int t = 0; t < 400; t++)
        {
            string alphabet = rng.Next(3) == 0 ? "AC" : "ACGT";
            string g = new(Enumerable.Range(0, rng.Next(20, 150)).Select(_ => alphabet[rng.Next(alphabet.Length)]).ToArray());
            var reads = new List<string>();
            int count = rng.Next(0, 30);
            for (int i = 0; i < count; i++)
            {
                int len = rng.Next(1, Math.Min(g.Length, 45) + 1);
                string r = g.Substring(rng.Next(0, g.Length - len + 1), len);
                if (rng.Next(5) == 0) { var a = r.ToCharArray(); a[rng.Next(a.Length)] = 'N'; r = new string(a); }
                if (rng.Next(2) == 0) r = Rc(r);
                reads.Add(r);
            }

            var p = new AssemblyParameters(rng.Next(1, 15), new[] { 1.0, 0.9, 0.0 }[rng.Next(3)], 31, rng.Next(0, 3));
            bool rc = rng.Next(2) == 0, gapped = rng.Next(6) == 0;
            var opt = new StringGraphOptions
            {
                Layout = StringGraphLayout.CompactUnitig,
                Fuzz = rng.Next(0, 12), MinTipLength = rng.Next(0, 80), MaxBubbleDivergence = rng.NextDouble() * 0.3,
                SmallRepeatResolveLength = rng.Next(0, 6), MaxEdges = new[] { 128, 128, 2, 4 }[rng.Next(4)],
                CumulativeIndelLength = rng.Next(2) == 0, MaxBubbleWalks = rng.Next(2, 12), MaxBubbleGapDivergence = rng.NextDouble() * 0.5,
            };
            var r1 = AssembleStringGraph(reads, p, rc, gapped, null, opt);
            var r2 = AssembleStringGraph(reads, p, rc, gapped, null, opt);
            Assert.Multiple(() =>
            {
                Assert.That(r1.Contigs, Is.EqualTo(r2.Contigs));
                Assert.That(r1.TotalReads, Is.EqualTo(reads.Count));
                Assert.That(r1.AssembledReads, Is.InRange(0, reads.Count));
                Assert.That(r1.Contigs.Sum(c => (long)c.Length), Is.EqualTo(r1.TotalLength));
            });
        }
    }

    [Test]
    public void AssembleStringGraph_ErrorFreeReads_EveryUnitigOccursInTheGenome()
    {
        var rng = new Random(77);
        for (int t = 0; t < 200; t++)
        {
            string g = new(Enumerable.Range(0, rng.Next(60, 220)).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
            var reads = new List<string>();
            for (int i = 0; i < rng.Next(5, 40); i++)
            {
                int len = rng.Next(20, 41);
                if (len > g.Length) len = g.Length;
                string r = g.Substring(rng.Next(0, g.Length - len + 1), len);
                reads.Add(rng.Next(2) == 0 ? Rc(r) : r);
            }

            var res = AssembleStringGraph(reads, new AssemblyParameters(12, 1.0, 31, 1), options: new StringGraphOptions { Layout = StringGraphLayout.CompactUnitig });
            foreach (string c in res.Contigs)
                Assert.That(g.Contains(c) || Rc(g).Contains(c), Is.True, $"trial {t}: {c}");
        }
    }

    [Test]
    public void AssembleStringGraph_SgaRoute_RandomReadSets_NeverThrow_Deterministic_WellFormed()
    {
        var rng = new Random(1601);
        for (int t = 0; t < 120; t++)
        {
            string g = new(Enumerable.Range(0, rng.Next(80, 700)).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
            if (rng.Next(3) == 0) g = g[..(g.Length / 2)] + g[10..(10 + Math.Min(60, g.Length / 4))] + g[(g.Length / 2)..];   // a repeat
            var reads = new List<string>();
            for (int i = 0, n = rng.Next(1, 60); i < n; i++)
            {
                int len = Math.Min(g.Length, rng.Next(30, 130));
                var a = g.Substring(rng.Next(0, g.Length - len + 1), len).ToCharArray();
                if (rng.Next(4) == 0) a[rng.Next(a.Length)] = "ACGTN"[rng.Next(5)];
                if (rng.Next(6) == 0) a[rng.Next(a.Length)] = char.ToLowerInvariant(a[rng.Next(a.Length)]);
                string r = new(a);
                reads.Add(rng.Next(2) == 0 ? Rc(r) : r);
            }

            var p = new AssemblyParameters(new[] { 20, 30, 45, 60 }[rng.Next(4)], new[] { 1.0, 0.98, 0.95 }[rng.Next(3)], 31, rng.Next(0, 3) * 50);
            var opt = new StringGraphOptions
            {
                MinTipLength = new[] { 0, 60, 300 }[rng.Next(3)], TipRounds = rng.Next(0, 4), BubbleRounds = rng.Next(0, 4), MaxEdges = new[] { 128, 128, 3 }[rng.Next(3)],
                SmallRepeatResolveLength = rng.Next(0, 3) * 20, MaxBubbleDivergence = rng.NextDouble() * 0.2,
            };
            var r1 = AssembleSgaStringGraph(reads, p, opt);
            var r2 = AssembleSgaStringGraph(reads, p, opt);
            Assert.Multiple(() =>
            {
                Assert.That(r1.Asqg, Is.EqualTo(r2.Asqg));
                Assert.That(r1.Sga.ContigsFasta, Is.EqualTo(r2.Sga.ContigsFasta));
                Assert.That(r1.Result.TotalReads, Is.EqualTo(reads.Count));
                Assert.That(r1.Result.AssembledReads, Is.InRange(0, reads.Count));
                Assert.That(r1.Result.Contigs.All(c => c.Length >= p.MinContigLength.GetValueOrDefault() && c.All(ch => "ACGT".Contains(ch))), Is.True);
                Assert.That(r1.Sga.Contigs.Select(c => c.Id), Is.EquivalentTo(Enumerable.Range(0, r1.Sga.Contigs.Count).Select(i => "contig-" + i)), "renameVertices: contig-0 .. contig-(n-1)");
            });
        }
    }

    [Test]
    public void AssembleStringGraph_SgaRoute_ErrorFreeReads_EveryContigOccursInTheGenome()
    {
        int rmdup = 0;
        var rng = new Random(1602);
        for (int t = 0; t < 120; t++)
        {
            string g = new(Enumerable.Range(0, rng.Next(120, 500)).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
            var reads = new List<string>();
            for (int i = 0, n = rng.Next(5, 50); i < n; i++)
            {
                int len = rng.Next(40, 90);
                string r = g.Substring(rng.Next(0, g.Length - len + 1), len);
                reads.Add(rng.Next(2) == 0 ? Rc(r) : r);
            }

            var res = AssembleSgaStringGraph(reads, new AssemblyParameters(30, 1.0, 31, 0), new StringGraphOptions { MinTipLength = 0 });
            if (res.RmdupRemoved > 0) rmdup++;
            foreach (string c in res.Result.Contigs)
                Assert.That(g.Contains(c) || Rc(g).Contains(c), Is.True, $"trial {t}: {c}");
        }

        Assert.That(rmdup, Is.GreaterThan(0), "dense error-free reads contain substring reads on which the real sga overlap exits (run sga rmdup): the pipeline removes them and goes on");
    }

    [Test]
    public void CleanStringGraph_RandomGraphs_NeverThrow_Deterministic_OnlyRemoveWhatTheyReport()
    {
        var rng = new Random(20_261_204);
        for (int t = 0; t < 300; t++)
        {
            bool ds = rng.Next(2) == 0;
            int strands = ds ? 2 : 1, reads = rng.Next(1, 14);
            var seqs = new List<string>();
            for (int i = 0; i < reads; i++)
            {
                string r = new(Enumerable.Range(0, rng.Next(8, 30)).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
                seqs.Add(r);
                if (ds) seqs.Add(Rc(r));
            }

            var edges = new List<StringGraphEdge>();
            for (int k = rng.Next(0, reads * 4); k > 0; k--)
            {
                int u = rng.Next(seqs.Count), v = rng.Next(seqs.Count);
                if (u / strands == v / strands) continue;
                int ov = rng.Next(1, Math.Min(seqs[u].Length, seqs[v].Length));
                if (edges.Any(e => e.From == u && e.To == v)) continue;
                edges.Add(new StringGraphEdge(u, v, seqs[v].Length - ov, ov));
                if (ds && !edges.Any(e => e.From == (v ^ 1) && e.To == (u ^ 1)) && (v ^ 1, u ^ 1) != (u, v))
                    edges.Add(new StringGraphEdge(v ^ 1, u ^ 1, seqs[u].Length - ov, ov));
            }

            var cov = Enumerable.Range(0, reads).Select(_ => rng.Next(1, 5)).ToArray();
            var opt = new StringGraphOptions
            {
                MinTipLength = rng.Next(0, 40), SmallRepeatResolveLength = rng.Next(0, 5), MaxEdges = new[] { 128, 1, 3 }[rng.Next(3)],
                MaxBubbleDivergence = rng.NextDouble(), MaxBubbleGapDivergence = rng.NextDouble(), MaxBubbleWalks = rng.Next(2, 11),
                MaxBubbleDistance = new[] { 5000, 30 }[rng.Next(2)], CumulativeIndelLength = rng.Next(2) == 0, TipRounds = rng.Next(1, 4),
            };
            var a = CleanStringGraph(seqs, edges, cov, ds, opt);
            var b = CleanStringGraph(seqs, edges, cov, ds, opt);
            Assert.Multiple(() =>
            {
                Assert.That(a.RemovedReads, Is.EqualTo(b.RemovedReads));
                Assert.That(a.Edges, Is.EqualTo(b.Edges));
                Assert.That(a.RemovedReads, Has.Count.EqualTo(reads));
                Assert.That(a.Edges.All(e => edges.Contains(e)), Is.True, "no edge is invented");
                Assert.That(a.Edges.All(e => !a.RemovedReads[e.From / strands] && !a.RemovedReads[e.To / strands]), Is.True, "no edge of a removed read");
                Assert.That(a.RemovedReads.Count(x => x), Is.EqualTo(a.TipReads + a.BubbleReads));
                Assert.That(a.ComplexBubbles, Is.LessThanOrEqualTo(a.Bubbles));
            });
        }
    }
}
