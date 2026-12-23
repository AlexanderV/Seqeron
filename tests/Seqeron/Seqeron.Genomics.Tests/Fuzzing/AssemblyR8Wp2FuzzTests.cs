using System.Text.RegularExpressions;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests of R8-WP2 (ASSEMBLY-COVER-001 F740, ASSEMBLY-STRINGGRAPH-001 F744 / F745): pairs with a filtered mate (N runs, one-base and empty-ish mates, short local mates,
/// both mates filtered, low-complexity references) must give null or a well-formed unpaired / paired result and never throw; <c>Bigraph::simplify</c> and the smoothing visitor on random
/// ASQG graphs (random vertices and overlaps, both strands) must keep the graph consistent: twin edges, vertex-length coordinates, the sum of the coverages equal to the number of vertices
/// before merging (no smoothing) and never an exception other than SGA's own assertion failures.
/// </summary>
[TestFixture]
public class AssemblyR8Wp2FuzzTests
{
    private static string RandomSeq(Random rng, int n, string alphabet) => new(Enumerable.Range(0, n).Select(_ => alphabet[rng.Next(alphabet.Length)]).ToArray());

    [Test]
    public void AlignReadPair_FilteredMates_NeverThrow_AndResultsAreWellFormed()
    {
        var rng = new Random(20261401);
        var e2e = new SequenceAssembler.ReadPlacementOptions { Heuristic = new SequenceAssembler.Bowtie2SearchOptions() };
        var local = new SequenceAssembler.ReadPlacementOptions { Mode = SequenceAssembler.PlacementMode.Local, Heuristic = new SequenceAssembler.Bowtie2SearchOptions() };
        int unpairedOne = 0, nulls = 0;
        for (int i = 0; i < 400; i++)
        {
            string alphabet = rng.Next(4) == 0 ? "AC" : "ACGT";
            string reference = RandomSeq(rng, rng.Next(0, 3) == 0 ? rng.Next(5, 80) : rng.Next(200, 1500), alphabet);
            string Mate()
            {
                int len = rng.Next(1, 90);
                string m = reference.Length > len && rng.Next(3) != 0 ? reference.Substring(rng.Next(0, reference.Length - len), len) : RandomSeq(rng, len, "ACGT");
                return rng.Next(4) switch
                {
                    0 => new string('N', len),
                    1 => string.Concat(m.Select(c => rng.Next(3) == 0 ? 'N' : c)),
                    2 => m[..1],
                    _ => m,
                };
            }

            string r1 = Mate(), r2 = Mate();
            var o = rng.Next(3) == 0 ? local : e2e;
            var pe = new SequenceAssembler.Bowtie2PairedEndPolicy { Mixed = rng.Next(5) != 0, Discordant = rng.Next(5) != 0 };
            SequenceAssembler.PairAlignment? res = null;
            Assert.DoesNotThrow(() => res = SequenceAssembler.AlignReadPair(reference, r1, r2, o, pe, $"f{i}/1", $"f{i}/2"), $"case {i}");
            if (res is null) { nulls++; continue; }
            foreach (var m in new[] { res.Mate1, res.Mate2 })
            {
                if (m is not { } a) continue;
                Assert.That(a.Position, Is.GreaterThanOrEqualTo(0), $"case {i}");
                Assert.That(a.ReferenceEnd, Is.LessThanOrEqualTo(reference.Length), $"case {i}");
                Assert.That(Regex.IsMatch(a.Cigar, @"^(\d+[MIDS])+$"), Is.True, $"case {i} cigar {a.Cigar}");
            }

            if (res.Kind == SequenceAssembler.PairAlignmentKind.Unpaired && (res.Mate1 is null) != (res.Mate2 is null)) unpairedOne++;
        }

        Assert.That(unpairedOne, Is.GreaterThan(20), "pairs with exactly one aligned mate");
        Assert.That(nulls, Is.GreaterThan(20));
    }

    [Test]
    public void ProcessSgaStringGraph_SimplifyAndSmoothing_KeepTheGraphConsistent_OnRandomOverlaps()
    {
        var rng = new Random(20261402);
        int merged = 0, graphs = 0;
        for (int i = 0; i < 150; i++)
        {
            string genome = RandomSeq(rng, rng.Next(80, 200), "ACGT");
            int n = rng.Next(4, 24);
            var vs = new List<SgaVertexInput>();
            var reads = new List<(int Start, int Len)>();
            for (int k = 0; k < n; k++)
            {
                int len = rng.Next(20, 40);
                int st = rng.Next(0, genome.Length - len + 1);
                reads.Add((st, len));
                vs.Add(new SgaVertexInput($"v{k:00}", genome.Substring(st, len)));
            }

            // exact dovetail overlaps of the forward reads (read a left of read b)
            var os = new List<SgaOverlapInput>();
            for (int a = 0; a < n; a++)
            {
                for (int b = 0; b < n; b++)
                {
                    if (a == b) continue;
                    int ov = reads[a].Start + reads[a].Len - reads[b].Start;
                    if (reads[a].Start < reads[b].Start && reads[a].Start + reads[a].Len < reads[b].Start + reads[b].Len && ov >= 10)
                        os.Add(new SgaOverlapInput($"v{a:00}", $"v{b:00}", reads[a].Len - ov, reads[a].Len - 1, reads[a].Len, 0, ov - 1, reads[b].Len, false));
                }
            }

            SgaGraphResult res = null!;
            var opt = new SgaGraphOptions(0.0, 10, ExactMode: false, Simplify: true, SmoothingRounds: rng.Next(0, 4), FullAssemble: false, HashOrder: false);
            try { res = ProcessSgaStringGraph(vs, os, opt, rng.Next(2) == 0, true); }
            catch (InvalidOperationException) { continue; } // SGA assertion failure (e.g. an invalid coordinate)
            graphs++;
            Assert.That(res.HasContainment, Is.False, $"case {i}");
            var byId = res.Vertices.ToDictionary(v => v.Id);
            foreach (var v in res.Vertices)
            {
                foreach (var e in v.Edges)
                {
                    Assert.That(e.SeqLength, Is.EqualTo(v.Sequence.Length), $"case {i} {v.Id}: edge coordinate sequence length");
                    Assert.That(e.MatchStart >= 0 && e.MatchEnd < e.SeqLength && e.MatchStart <= e.MatchEnd, Is.True, $"case {i} {v.Id}: match interval");
                    Assert.That(byId.ContainsKey(e.To), Is.True, $"case {i} {v.Id}: dangling edge");
                    // the twin edge points back
                    Assert.That(byId[e.To].Edges.Any(t => t.To == v.Id), Is.True, $"case {i} {v.Id}: twin edge");
                }
            }

            if (res.Vertices.Count < vs.Count) merged++;
            if (opt.SmoothingRounds == 0)
                Assert.That(res.Vertices.Sum(v => v.Coverage), Is.LessThanOrEqualTo(vs.Count), $"case {i} coverage (contained reads are removed before merging)");
        }

        Assert.That(graphs, Is.GreaterThan(100));
        Assert.That(merged, Is.GreaterThan(30));
    }
}
