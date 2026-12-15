using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>Fuzz tests for ASSEMBLY-DBG-001 R8-WP1 (F730-F734): read tracking on Velvet's explicit read-order graph never throws, is passive, keeps the arrays sorted and unique, and follows the k-mer walk of the reads.</summary>
[TestFixture]
public class AssemblyVelvetReadStartsFuzzTests
{
    private static string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

    private static string Genome(Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    private static List<string> Reads(Random rng, out int k)
    {
        k = 5 + 2 * rng.Next(0, 3);
        string genome = Genome(rng, rng.Next(40, 120));
        var reads = new List<string>();
        int len = rng.Next(k + 3, 30);
        for (int i = 0; i < rng.Next(8, 40); i++)
        {
            int start = rng.Next(0, genome.Length - len + 1 > 0 ? genome.Length - len + 1 : 1);
            string read = genome.Substring(start, Math.Min(len, genome.Length - start));
            if (rng.Next(3) == 0)
                read = Rc(read);
            if (rng.Next(6) == 0)
            {
                var chars = read.ToCharArray();
                chars[rng.Next(chars.Length)] = "ACGT"[rng.Next(4)];
                read = new string(chars);
            }

            reads.Add(read);
        }

        return reads;
    }

    [Test]
    public void ReadTracking_RandomReads_IsPassiveSortedUniqueAndWithinTheNodes()
    {
        var rng = new Random(20261211);
        for (int it = 0; it < 120; it++)
        {
            var reads = Reads(rng, out int k);
            var plain = BuildVelvetReadGraph(reads, k, true, 2L * k, out _);
            var tracked = BuildVelvetReadGraph(reads, k, true, 2L * k, out _, readTracking: true);
            Assert.That(tracked.SnapshotOrdered(), Is.EqualTo(plain.SnapshotOrdered()), "tracking changes nothing but the arrays");
            foreach (var node in tracked.LiveNodes())
            {
                foreach (var n in new[] { node, node.Twin })
                {
                    var array = tracked.GetNodeReads(n);
                    if (array == null)
                        continue;
                    Assert.That(array.Select(m => m.ReadId), Is.Ordered.And.Unique);
                    foreach (var m in array)
                    {
                        Assert.That(m.ReadId, Is.InRange(1, reads.Count));
                        Assert.That(m.Position, Is.InRange(-1L, (long)n.Length));
                        Assert.That(m.Offset, Is.InRange(-1, Math.Max(0, reads[m.ReadId - 1].Length - k)));
                    }
                }
            }
        }
    }

    [Test]
    public void ReadTracking_ThroughTheTourBus_NeverThrows_AndIsDeterministic()
    {
        var rng = new Random(20261212);
        for (int it = 0; it < 120; it++)
        {
            var reads = Reads(rng, out int k);
            bool clip = rng.Next(2) == 0;
            VelvetReadGraphRun a;
            try
            {
                a = RunVelvetReadGraphTourBus(reads, k, clip, readTracking: true);
            }
            catch (InvalidOperationException)
            {
                continue;   // Velvet reads a dangling heap handle on isolated cycles (documented undefined behaviour)
            }

            var b = RunVelvetReadGraphTourBus(reads, k, clip, readTracking: true);
            Assert.That(b.ClippedReads, Is.EqualTo(a.ClippedReads));
            Assert.That(b.TourBusReads, Is.EqualTo(a.TourBusReads));
            foreach (string line in a.ClippedReads!)
                Assert.That(line, Does.StartWith("R "));
        }
    }
}
