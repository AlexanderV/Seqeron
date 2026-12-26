using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for ASSEMBLY-DBG-001 R14 (SPAdes edge numbering, F1160-F1169): random reads with N, errors, reverse strands, circular genomes, random odd k and segment counts.
/// The initial edge set equals the set of the sorted numbering (only ids and strands differ), ids are 2*i, the first edge of a pair is the larger strand, the assembly with
/// <see cref="SpadesEdgeIdOrder.KmerIndex"/> never throws, is deterministic and its canonical contigs are ACGT-only.
/// </summary>
[TestFixture]
public class AssemblySpadesEdgeIdOrderFuzzTests
{
    private static string Rc(string s) =>
        new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

    private static string Canon(string s) => string.CompareOrdinal(s, Rc(s)) <= 0 ? s : Rc(s);

    [Test]
    public void KmerIndexOrder_RandomInputs_HoldInvariants()
    {
        var rng = new Random(20261216);
        for (int it = 0; it < 80; it++)
        {
            string genome = new(Enumerable.Range(0, rng.Next(80, 300)).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
            if (rng.Next(3) == 0 && genome.Length > 100)
                genome = genome[..50] + genome[10..40] + genome[50..];
            string source = rng.Next(4) == 0 ? genome + genome : genome;      // circular genome: perfect loops
            var reads = new List<string>();
            int n = rng.Next(5, 110);
            for (int i = 0; i < n; i++)
            {
                int len = Math.Min(genome.Length, rng.Next(20, 70));
                string r = source.Substring(rng.Next(0, genome.Length - len + 1), len);
                if (rng.Next(5) == 0) r = r.Remove(rng.Next(r.Length), 1).Insert(rng.Next(r.Length), "ACGTN"[rng.Next(5)].ToString());
                if (rng.Next(2) == 0) r = Rc(r);
                reads.Add(r);
            }

            int k = 5 + 2 * rng.Next(0, 10);
            int segments = rng.Next(1, 41);
            var edges = SequenceAssembler.SpadesInitialEdges(reads, k, segments);
            for (int i = 0; i < edges.Count; i++)
            {
                Assert.That(edges[i].Id, Is.EqualTo(2 * i), $"iteration {it}");
                Assert.That(string.CompareOrdinal(edges[i].Seq, Rc(edges[i].Seq)), Is.GreaterThanOrEqualTo(0), $"iteration {it}");
            }

            var other = SequenceAssembler.SpadesInitialEdges(reads, k, 1 + (segments % 40));
            Assert.That(other.Select(e => Canon(e.Seq)).Order(StringComparer.Ordinal), Is.EqualTo(edges.Select(e => Canon(e.Seq)).Order(StringComparer.Ordinal)), $"iteration {it}: segments change ids only");

            var options = new SpadesSimplificationOptions { EdgeIdOrder = SpadesEdgeIdOrder.KmerIndex, KmerIndexSegments = segments };
            double? bounds = null;
            if (SpadesFuzzAbort.Expected(reads, new[] { k }, null, null, options))
            {
                Assert.Throws<InvalidOperationException>(() => SequenceAssembler.AssembleDeBruijnSpades(reads, new[] { k }, options: options), $"iteration {it}");
                bounds = 0;        // F3900: the other invariants with the coverage model replaced
            }

            var a = SequenceAssembler.AssembleDeBruijnSpades(reads, new[] { k }, bounds, bounds, options: options);
            var b = SequenceAssembler.AssembleDeBruijnSpades(reads, new[] { k }, bounds, bounds, options: options);
            Assert.That(b.Contigs, Is.EqualTo(a.Contigs), $"iteration {it}: deterministic");
            foreach (string c in a.Contigs)
                Assert.That(c.All(ch => "ACGT".Contains(ch)), Is.True);
        }
    }
}
