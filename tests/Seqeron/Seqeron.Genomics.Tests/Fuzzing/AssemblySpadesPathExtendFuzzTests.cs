using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for ASSEMBLY-DBG-001 R14 (SPAdes RepeatResolution / PathExtend, F1120-F1159): random genomes with repeats, inverted repeats and coverage holes, simulated paired libraries (fr / rf, one or two),
/// random k: the stage never throws, is deterministic, covers every canonical edge by some path, every contig (a broken scaffold) is a substring of a scaffold (either strand), every gap-free path spells the
/// concatenation of its edges, scaffolding off leaves no stretch of N, and the SSW aligner reports coordinates inside both sequences with a score equal to matches - 3 * mismatches - gap costs bounds.
/// </summary>
[TestFixture]
public class AssemblySpadesPathExtendFuzzTests
{
    private static string Rc(string s) =>
        new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

    private static string Rs(Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    private static (List<string> Reads, List<SpadesPairedLibrary> Libs, int K) RandomCase(Random rng)
    {
        int k = new[] { 21, 25, 33 }[rng.Next(3)];
        string genome;
        int kind = rng.Next(3);
        if (kind == 0)
        {
            string rep = Rs(rng, new[] { 60, 120, 200 }[rng.Next(3)]);
            genome = Rs(rng, rng.Next(700, 1200)) + rep + Rs(rng, rng.Next(700, 1200)) + rep + Rs(rng, rng.Next(700, 1200));
            if (rng.Next(3) == 0) genome += Rc(rep) + Rs(rng, 500);
        }
        else if (kind == 1)
        {
            genome = Rs(rng, rng.Next(2500, 4500));
            if (rng.Next(2) == 0) genome = string.Concat(genome.AsSpan(0, 1500), genome.AsSpan(300, 120), genome.AsSpan(1500));
        }
        else
        {
            genome = Rs(rng, rng.Next(600, 1000));
            for (int i = rng.Next(1, 4); i > 0; i--) genome += Rs(rng, rng.Next(600, 1000));
        }

        var reads = new List<string>();
        var libs = new List<SpadesPairedLibrary>();
        int nlib = rng.Next(1, 3);
        const int rl = 100;
        for (int li = 0; li < nlib; li++)
        {
            int mean = new[] { 250, 300, 400, 500 }[rng.Next(4)], sd = new[] { 15, 25, 40 }[rng.Next(3)];
            int start = reads.Count;
            int pairs = Math.Max(2, 35 * genome.Length / (2 * rl));
            for (int p = 0; p < pairs; p++)
            {
                int ins = Math.Max(rl + 2, (int)(mean + sd * (rng.NextDouble() + rng.NextDouble() + rng.NextDouble() - 1.5) * 2));
                if (ins > genome.Length) continue;
                int f0 = rng.Next(0, genome.Length - ins + 1);
                string a = genome.Substring(f0, rl), b = Rc(genome.Substring(f0 + ins - rl, rl));
                if (rng.Next(2) == 0) (a, b) = (Rc(genome.Substring(f0 + ins - rl, rl)), genome.Substring(f0, rl));
                reads.Add(a);
                reads.Add(b);
            }

            libs.Add(new SpadesPairedLibrary(mean, sd, SpadesLibraryOrientation.ForwardReverse, Enumerable.Range(start / 2, (reads.Count - start) / 2).Select(j => (2 * j, 2 * j + 1)).ToList()));
        }

        return (reads, libs, k);
    }

    [Test]
    public void RandomPairedAssemblies_HoldInvariants()
    {
        var rng = new Random(20261218);
        int runs = 0, withGap = 0, multiEdge = 0;
        for (int it = 0; it < 24; it++)
        {
            var (reads, libs, k) = RandomCase(rng);
            SpadesPathExtendResult r;
            try
            {
                r = SequenceAssembler.AssembleDeBruijnSpadesPathExtend(reads, new[] { k }, libs);
            }
            catch (InvalidOperationException e) when (e.Message.Contains("insert size"))
            {
                continue;   // the documented VERIFY of a library whose insert size does not exceed k + 2
            }

            runs++;
            var again = SequenceAssembler.AssembleDeBruijnSpadesPathExtend(reads, new[] { k }, libs);
            Assert.That(again.Contigs.Select(c => c.Sequence), Is.EqualTo(r.Contigs.Select(c => c.Sequence)), "deterministic contigs");
            Assert.That(again.Scaffolds.Select(c => (string.Join(",", c.Edges), c.Sequence)), Is.EqualTo(r.Scaffolds.Select(c => (string.Join(",", c.Edges), c.Sequence))), "deterministic scaffolds");

            var edges = r.Distances.PairInfo.Edges.ToDictionary(e => e.Id);
            // every canonical edge lies on some path (AddUncoveredEdges)
            var covered = new HashSet<int>(r.Scaffolds.SelectMany(s => s.Edges));
            foreach (var e in edges.Values.Where(e => e.Id <= e.Conjugate))
                Assert.That(covered.Contains(e.Id) || covered.Contains(e.Conjugate), Is.True, $"edge {e.Id} is on no scaffold path");

            var both = r.Scaffolds.SelectMany(s => new[] { s.Sequence, Rc(s.Sequence) }).ToList();
            foreach (var c in r.Contigs)
            {
                Assert.That(c.Sequence.Length, Is.GreaterThanOrEqualTo(k));
                Assert.That(c.Sequence.Contains('N'), Is.False);
                Assert.That(both.Any(s => s.Contains(c.Sequence, StringComparison.Ordinal)), Is.True, "a contig is a piece of a scaffold");
            }

            foreach (var s in r.Scaffolds)
            {
                if (s.Gaps.All(g => g == 0))
                {
                    string spelled = edges[s.Edges[0]].Sequence[..k] + string.Concat(s.Edges.Select(e => edges[e].Sequence[k..]));
                    Assert.That(s.Sequence, Is.EqualTo(spelled), "gap-free path spells its edges");
                }
                else
                {
                    withGap++;
                }

                if (s.Edges.Count > 1) multiEdge++;
            }

            var plain = SequenceAssembler.AssembleDeBruijnSpadesPathExtend(reads, new[] { k }, libs, null, null, false, null, null, null, new SpadesPathExtendOptions { Scaffolding = false });
            Assert.That(plain.Scaffolds.All(s => !s.Sequence.Contains('N')), Is.True, "no scaffolding: no stretch of N");
        }

        Assert.That(runs, Is.GreaterThanOrEqualTo(15));
        Assert.That(multiEdge, Is.GreaterThanOrEqualTo(5), "paths with several edges (repeats resolved)");
    }

    [Test]
    public void Ssw_RandomPairs_CoordinatesAndScoreAreConsistent()
    {
        var rng = new Random(20261219);
        for (int it = 0; it < 400; it++)
        {
            string q = Rs(rng, rng.Next(1, 60)), s = Rs(rng, rng.Next(1, 60));
            if (rng.Next(2) == 0)
            {
                int ov = rng.Next(5, 40);
                string core = Rs(rng, ov);
                q = Rs(rng, rng.Next(0, 20)) + core;
                s = core + Rs(rng, rng.Next(0, 20));
            }

            var a = SequenceAssembler.SpadesSsw.Align(q, s);
            if (a is null) continue;
            var v = a.Value;
            Assert.That(v.QueryBegin, Is.InRange(0, v.QueryEnd));
            Assert.That(v.QueryEnd, Is.LessThan(q.Length));
            Assert.That(v.RefBegin, Is.InRange(0, v.RefEnd));
            Assert.That(v.RefEnd, Is.LessThan(s.Length));
            Assert.That(v.Score, Is.GreaterThan(0));
            Assert.That(v.Matches, Is.InRange(1, Math.Min(v.QueryEnd - v.QueryBegin + 1, v.RefEnd - v.RefBegin + 1)));
            // the score cannot exceed the number of matches (each match scores 1, everything else is negative)
            Assert.That(v.Score, Is.LessThanOrEqualTo(v.Matches));
        }
    }
}
