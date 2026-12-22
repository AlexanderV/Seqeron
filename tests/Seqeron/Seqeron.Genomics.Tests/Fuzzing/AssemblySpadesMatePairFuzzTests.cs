using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for ASSEMBLY-DBG-001 R15c (SPAdes PathExtend with hq-mate-pair libraries, F1280-F1299): random genomes of long unique segments separated by repeats (some reverse-complemented), one paired-end
/// and one or two hq-mate-pair libraries (fr / rf, random insert sizes): the stage never throws, is deterministic, the DistanceEstimation skips the mate-pair libraries, every unique-edge storage is
/// conjugate-symmetric and holds only edges of at least its cutoff length, the cutoffs decrease by the step down to the lower bound, every canonical edge lies on some path, every contig is a piece of a scaffold
/// and a gap-free path spells the concatenation of its edges.
/// </summary>
[TestFixture]
public class AssemblySpadesMatePairFuzzTests
{
    private static string Rc(string s) =>
        new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

    private static string Rs(Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    private static void AddPairs(Random rng, string genome, int mean, int sd, int coverage, bool reverseForward, List<string> reads, int rl = 100)
    {
        int pairs = Math.Max(2, coverage * genome.Length / (2 * rl));
        for (int p = 0; p < pairs; p++)
        {
            int ins = Math.Max(rl + 2, (int)(mean + sd * (rng.NextDouble() + rng.NextDouble() + rng.NextDouble() - 1.5) * 2));
            if (ins > genome.Length) continue;
            int f0 = rng.Next(0, genome.Length - ins + 1);
            string left = genome.Substring(f0, rl), right = Rc(genome.Substring(f0 + ins - rl, rl));
            // fr: (forward, reverse); rf: (reverse of the fragment start, forward of the fragment end); the fragment strand is random
            string a = reverseForward ? Rc(left) : left, b = reverseForward ? Rc(right) : right;
            if (rng.Next(2) == 0) (a, b) = (Rc(b), Rc(a));
            reads.Add(a);
            reads.Add(b);
        }
    }

    [Test]
    public void RandomMatePairAssemblies_HoldInvariants()
    {
        var rng = new Random(20261225);
        int runs = 0, withStorage = 0, multiEdge = 0, gapPaths = 0, twoMate = 0;
        for (int it = 0; it < 6; it++)
        {
            string rep = Rs(rng, new[] { 300, 500, 800 }[rng.Next(3)]);
            string genome = "";
            int segments = rng.Next(3, 6);
            for (int i = 0; i < segments; i++)
            {
                genome += Rs(rng, rng.Next(3500, 5000));
                if (i < segments - 1) genome += rng.Next(3) == 0 ? Rc(rep) : rep;
            }

            var reads = new List<string>();
            var libs = new List<SpadesPairedLibrary>();
            AddPairs(rng, genome, 300, 20, 30, false, reads);
            libs.Add(new SpadesPairedLibrary(300, 20, SpadesLibraryOrientation.ForwardReverse, Enumerable.Range(0, reads.Count / 2).Select(j => (2 * j, 2 * j + 1)).ToList()));
            int mates = rng.Next(1, 3);
            for (int m = 0; m < mates; m++)
            {
                int start = reads.Count;
                bool rf = rng.Next(3) != 0;
                AddPairs(rng, genome, new[] { 2500, 3000, 3500 }[rng.Next(3)], 120, 20, rf, reads);
                libs.Add(new SpadesPairedLibrary(3000, 120, rf ? SpadesLibraryOrientation.ReverseForward : SpadesLibraryOrientation.ForwardReverse,
                    Enumerable.Range(start / 2, (reads.Count - start) / 2).Select(j => (2 * j, 2 * j + 1)).ToList(), SpadesLibraryType.HighQualityMatePairs));
            }

            SpadesPathExtendResult r;
            try
            {
                r = SequenceAssembler.AssembleDeBruijnSpadesPathExtend(reads, new[] { 21 }, libs);
            }
            catch (InvalidOperationException e) when (e.Message.Contains("insert size"))
            {
                continue;
            }

            runs++;
            var again = SequenceAssembler.ExtendSpadesPaths(r.Distances);
            Assert.That(again.Contigs.Select(c => c.Sequence), Is.EqualTo(r.Contigs.Select(c => c.Sequence)), "deterministic contigs");
            Assert.That(again.Scaffolds.Select(c => (string.Join(",", c.Edges), c.Sequence)), Is.EqualTo(r.Scaffolds.Select(c => (string.Join(",", c.Edges), c.Sequence))), "deterministic scaffolds");
            Assert.That(r.Distances.Libraries.Count, Is.LessThanOrEqualTo(1), "only the paired-end library is estimated");
            Assert.That(r.Distances.Libraries.All(l => r.Distances.PairInfo.Libraries[l.Library].Type == SpadesLibraryType.PairedEnd), Is.True);

            var edges = r.Distances.PairInfo.Edges.ToDictionary(e => e.Id);
            var conj = edges.ToDictionary(kv => kv.Key, kv => kv.Value.Conjugate);
            int previous = int.MaxValue;
            foreach (var st in r.UniqueEdgeStorages)
            {
                Assert.That(st.MinLength, Is.LessThan(previous).Or.EqualTo(500), "cutoffs decrease down to the lower bound");
                previous = st.MinLength;
                var set = st.Edges.ToHashSet();
                Assert.That(set.All(e => set.Contains(conj[e])), Is.True, "the storage is symmetric");
                Assert.That(st.Edges.All(e => edges[e].Length >= st.MinLength), Is.True);
            }

            if (r.UniqueEdgeStorages.Any(s => s.Edges.Count > 0)) withStorage++;
            if (libs.Count > 2) twoMate++;
            var covered = new HashSet<int>(r.Scaffolds.SelectMany(s => s.Edges));
            foreach (var e in edges.Values.Where(e => e.Id <= e.Conjugate))
                Assert.That(covered.Contains(e.Id) || covered.Contains(e.Conjugate), Is.True, $"edge {e.Id} is on no scaffold path");

            var both = r.Scaffolds.SelectMany(s => new[] { s.Sequence, Rc(s.Sequence) }).ToList();
            foreach (var c in r.Contigs)
            {
                Assert.That(c.Sequence.Contains('N'), Is.False);
                Assert.That(both.Any(s => s.Contains(c.Sequence, StringComparison.Ordinal)), Is.True, "a contig is a piece of a scaffold");
            }

            foreach (var s in r.Scaffolds)
            {
                if (s.Gaps.All(g => g == 0))
                {
                    string spelled = edges[s.Edges[0]].Sequence[..21] + string.Concat(s.Edges.Select(e => edges[e].Sequence[21..]));
                    // ScaffoldSequenceMaker: a single edge that ends in an interstrand bulge is spelled without its first k bases
                    if (s.Edges.Count == 1 && s.Sequence.Length == spelled.Length - 42) spelled = spelled[21..^21];
                    Assert.That(s.Sequence, Is.EqualTo(spelled), "gap-free path spells its edges");
                }
                else
                {
                    gapPaths++;
                }

                if (s.Edges.Count > 1) multiEdge++;
            }
        }

        Assert.That(runs, Is.GreaterThanOrEqualTo(4));
        Assert.That(withStorage, Is.GreaterThanOrEqualTo(3), "runs with unique edges");
        Assert.That(multiEdge, Is.GreaterThanOrEqualTo(2));
        TestContext.Out.WriteLine($"runs {runs}, with unique edges {withStorage}, multi-edge paths {multiEdge}, gap paths {gapPaths}, two mate-pair libraries {twoMate}");
    }
}
