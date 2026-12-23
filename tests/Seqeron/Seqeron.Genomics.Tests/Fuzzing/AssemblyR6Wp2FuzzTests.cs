using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for ASSEMBLY-DBG-001 / ASSEMBLY-STRINGGRAPH-001 R6-WP2: random contigs and libraries never break IDBA-UD scaffolding (deterministic, one level per library,
/// scaffold count never grows from level to level, alphabet ACGTN, invalid libraries leave the contigs alone); random ASQG graphs never break the SGA containment visitors
/// (deterministic, twin edges stay paired, vertices ascend, contained vertices vanish when removed).
/// </summary>
[TestFixture]
public class AssemblyR6Wp2FuzzTests
{
    private static string Rand(Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    private static string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

    [Test]
    public void ScaffoldIdba_RandomContigsAndLibraries_HoldInvariants()
    {
        var rng = new Random(20261208);
        for (int it = 0; it < 120; it++)
        {
            string g = Rand(rng, rng.Next(300, 1200));
            var contigs = new List<string>();
            for (int p = 0, n = rng.Next(1, 6); p < g.Length - 80 && contigs.Count < n; )
            {
                int len = rng.Next(60, 350);
                string c = g.Substring(p, Math.Min(len, g.Length - p));
                contigs.Add(rng.Next(2) == 0 ? c : Rc(c));
                p += len + rng.Next(-10, 40);
            }

            var libs = new List<IReadOnlyList<string>>();
            for (int l = rng.Next(0, 4); l > 0; l--)
            {
                var reads = new List<string>();
                int rl = rng.Next(30, 60), ins = rng.Next(120, 400);
                for (int i = rng.Next(0, 250); i > 0 && g.Length > ins; i--)
                {
                    int s = rng.Next(0, g.Length - ins + 1);
                    string frag = g.Substring(s, ins);
                    reads.Add(frag.Substring(0, rl));
                    reads.Add(string.Concat(Rc(frag).AsSpan(0, rl), rng.Next(20) == 0 ? "NN" : string.Empty));
                }

                libs.Add(reads);
            }

            var opts = new IdbaScaffoldOptions(rng.Next(0, 5), rng.Next(0, 120), new IdbaCorrectionOptions(0.8 + rng.NextDouble() * 0.2, 3, rng.Next(10, 31)));
            IdbaScaffoldResult a = null!;
            Assert.DoesNotThrow(() => a = SequenceAssembler.ScaffoldIdba(contigs, rng.Next(15, 80), libs, opts), $"iteration {it}");
            Assert.That(a.Levels, Has.Count.EqualTo(libs.Count));
            int previous = contigs.Count;
            foreach (var level in a.Levels)
            {
                Assert.That(level.Scaffolds.Count, Is.LessThanOrEqualTo(previous));
                Assert.That(level.Scaffolds.Count, Is.GreaterThanOrEqualTo(contigs.Count == 0 ? 0 : 1));
                Assert.That(level.Scaffolds.All(s => s.All(ch => "ACGTN".Contains(ch))));
                if (level.Library is null)
                    Assert.That(level.Edges, Is.EqualTo(0), "a rejected library contributes no pair");
                previous = level.Scaffolds.Count;
            }
        }
    }

    [Test]
    public void ScaffoldIdba_IsDeterministic_AndInvalidLibrariesLeaveContigsAlone()
    {
        var rng = new Random(11);
        string g = Rand(rng, 1300);
        var contigs = new[] { g.Substring(0, 420), Rc(g.Substring(450, 420)), g.Substring(890, 410) };
        var reads = new List<string>();
        for (int i = 0; i < 500; i++)
        {
            int fl = 290 + rng.Next(0, 21), s = rng.Next(0, g.Length - fl + 1);
            string frag = g.Substring(s, fl);
            reads.Add(frag.Substring(0, 50));
            reads.Add(Rc(frag).Substring(0, 50));
        }

        var a = SequenceAssembler.ScaffoldIdba(contigs, 31, new[] { (IReadOnlyList<string>)reads });
        var b = SequenceAssembler.ScaffoldIdba(contigs, 31, new[] { (IReadOnlyList<string>)reads });
        Assert.That(a.Scaffolds, Is.EqualTo(b.Scaffolds));
        Assert.That(a.Scaffolds, Has.Count.LessThan(3), "the pairs join at least two contigs");
        // an empty library is rejected: contigs stay
        var none = SequenceAssembler.ScaffoldIdba(contigs, 31, new[] { (IReadOnlyList<string>)Array.Empty<string>() });
        Assert.That(none.Scaffolds, Is.EqualTo(contigs));
    }

    [Test]
    public void AssembleIdbaUd_RandomReads_Deterministic_ScaffoldsNeverExceedContigs()
    {
        var rng = new Random(20261209);
        for (int it = 0; it < 12; it++)
        {
            string g = Rand(rng, rng.Next(400, 800));
            var reads = new List<string>();
            for (int i = rng.Next(50, 250); i > 0; i--)
            {
                int s = rng.Next(0, g.Length - 250);
                string frag = g.Substring(s, 250);
                reads.Add(frag.Substring(0, 60));
                reads.Add(Rc(frag).Substring(0, 60));
            }

            var ks = new[] { 15, 21, 27 };
            var cg = new IdbaContigGraphOptions(rng.Next(2) == 0, rng.Next(2) == 0, rng.Next(2) == 0, PreCorrection: rng.Next(2) == 0);
            var scaffold = new IdbaScaffoldOptions(rng.Next(1, 4), 40);
            IdbaUdResult a = null!;
            Assert.DoesNotThrow(() => a = SequenceAssembler.AssembleIdbaUd(reads, ks, 40, contigGraph: cg, scaffold: scaffold), $"iteration {it}");
            var b = SequenceAssembler.AssembleIdbaUd(reads, ks, 40, contigGraph: cg, scaffold: scaffold);
            Assert.That(b.Assembly.Contigs, Is.EqualTo(a.Assembly.Contigs));
            Assert.That(b.Scaffolds!.Scaffolds, Is.EqualTo(a.Scaffolds!.Scaffolds));
            Assert.That(a.Scaffolds.Levels, Has.Count.EqualTo(1));
        }
    }

    [Test]
    public void ProcessSgaStringGraph_RandomGraphs_HoldInvariants()
    {
        var rng = new Random(20261210);
        int assertions = 0;
        for (int it = 0; it < 150; it++)
        {
            string g = Rand(rng, 120);
            var vs = new List<SgaVertexInput>();
            var ovs = new List<SgaOverlapInput>();
            int n = rng.Next(2, 16);
            var pos = new List<(int s, int len, bool rc)>();
            for (int i = 0; i < n; i++)
            {
                int len = rng.Next(20, 40), s = rng.Next(0, g.Length - len);
                bool rc = rng.Next(2) == 0;
                string r = g.Substring(s, len);
                vs.Add(new SgaVertexInput("r" + i.ToString("D2"), rc ? Rc(r) : r));
                pos.Add((s, len, rc));
            }

            for (int i = 0; i < n; i++)
            {
                for (int j = i + 1; j < n; j++)
                {
                    // true overlap of genome intervals (both oriented along the genome); read coordinates of the forward read strings
                    int lo = Math.Max(pos[i].s, pos[j].s), hi = Math.Min(pos[i].s + pos[i].len, pos[j].s + pos[j].len);
                    if (hi - lo < 8 || rng.Next(5) == 0)
                        continue;
                    int a0 = lo - pos[i].s, a1 = hi - pos[i].s - 1, b0 = lo - pos[j].s, b1 = hi - pos[j].s - 1;
                    int la = pos[i].len, lb = pos[j].len;
                    // coordinates in the stored (possibly reverse-complemented) read strings
                    (int s1, int e1) = pos[i].rc ? (la - 1 - a1, la - 1 - a0) : (a0, a1);
                    (int s2, int e2) = pos[j].rc ? (lb - 1 - b1, lb - 1 - b0) : (b0, b1);
                    ovs.Add(new SgaOverlapInput(vs[i].Id, vs[j].Id, s1, e1, la, s2, e2, lb, pos[i].rc != pos[j].rc));
                }
            }

            var opt = new SgaGraphOptions(rng.Next(3) == 0 ? 0.05 : 0.0, rng.Next(4, 12), rng.Next(8) == 0, rng.Next(8) == 0, 0, rng.Next(3) == 0 ? 5 : 128, FullAssemble: false, SmoothingRounds: 0, Simplify: false, HashOrder: false);
            bool identical = rng.Next(3) == 0;
            SgaGraphResult a;
            try
            {
                a = SequenceAssembler.ProcessSgaStringGraph(vs, ovs, opt, identical);
            }
            catch (InvalidOperationException)
            {
                assertions++; // an SGA assert on inconsistent coordinates
                continue;
            }

            var b = SequenceAssembler.ProcessSgaStringGraph(vs, ovs, opt, identical);
            Assert.That(b.Vertices.Select(v => (v.Id, v.Contained, v.Edges.Count)), Is.EqualTo(a.Vertices.Select(v => (v.Id, v.Contained, v.Edges.Count))));
            Assert.That(a.Vertices.Select(v => v.Id), Is.Ordered.Using<string>(StringComparer.Ordinal));
            var ids = a.Vertices.Select(v => v.Id).ToHashSet();
            // twin edges stay paired: the number of edges v -> w equals the number w -> v
            var counts = a.Vertices.SelectMany(v => v.Edges.Select(e => (v.Id, e.To))).GroupBy(x => x).ToDictionary(x => x.Key, x => x.Count());
            foreach (var ((from, to), c) in counts)
            {
                Assert.That(ids, Does.Contain(to), "edges point to remaining vertices");
                Assert.That(counts.GetValueOrDefault((to, from)), Is.EqualTo(c), $"iteration {it}: {from} -> {to}");
            }

            // every round removes all vertices flagged contained and a remodelled overlap never flags one (allowContained = false): none remains
            Assert.That(a.Vertices.Count(v => v.Contained), Is.EqualTo(0));
            Assert.That(a.HasContainment, Is.False);
        }

        Assert.That(assertions, Is.LessThan(100));
    }
}
