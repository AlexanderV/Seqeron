// B10 R21a (F1510-F1519; A23-11 a/b, D4/D5) - the two default flips that move the assembler defaults to the real tool, and the retirement of the models they left unreachable.
//  (a) velvethHashLength = true everywhere (AssembleDeBruijn, ResolveRepeatsWith{ReadPairs,Libraries,LongReads}): velveth decrements an even k and clips k > 31 (run.c:172), so every k has a node graph.
//  (b) ResolveRepeatsWithLongReads runs on Velvet's node graph (readCoherentGraph.c on VelvetGraph, then the single Pebble round of run2.c); velvetGraph false throws (the private-marker RockBandGraph and the
//      unitig-string PebbleGraph were deleted).
// Gate: the real-binary Velvet classes (VelvetR19c, VelvetR20d, AssemblersRealBinary, VelvetRemainder_R10WP16, ...) run these defaults against velveth / velvetg 1.2.10; this class pins the API contract.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R21a addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md.

using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_DefaultFlips_R21a_Tests
{
    private static string Rand(Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    private static List<string> Tile(string genome, int length, int step)
    {
        var reads = new List<string>();
        for (int p = 0; p + length <= genome.Length; p += step)
            reads.Add(genome.Substring(p, length));
        return reads;
    }

    // ---------------- (a) hash length ----------------

    [TestCase(20, 19)]
    [TestCase(18, 17)]
    [TestCase(21, 21)]
    [TestCase(40, 31)]
    [TestCase(32, 31)]
    public void AssembleDeBruijn_DefaultHashLength_IsVelvethsKmer(int requested, int used)
    {
        var reads = Tile(Rand(new Random(1510), 400), 120, 15);
        var byDefault = AssembleDeBruijn(reads, new AssemblyParameters(KmerSize: requested), true);
        var viaUsed = AssembleDeBruijn(reads, new AssemblyParameters(KmerSize: used), true, velvethHashLength: false);
        Assert.That(byDefault.Contigs, Is.EqualTo(viaUsed.Contigs), "the default run at k equals the run at VelvethHashLength(k)");
        Assert.That(byDefault.Contigs, Is.Not.Empty);
        Assert.That(AssembleDeBruijn(reads, new AssemblyParameters(KmerSize: requested), true, velvethHashLength: true).Contigs, Is.EqualTo(byDefault.Contigs));
    }

    [Test]
    public void AssembleDeBruijn_KEqualsTwo_IsKept_AsTheNodeModelCannotHoldHashLengthOne()
    {
        // velveth would use k = 1 (run.c: 2 -> 1); a graph of single letters has no (k-1)-mer nodes, so the port keeps 2 (documented deviation); k = 1 is still rejected
        var reads = Tile(Rand(new Random(1515), 80), 30, 5);
        Assert.That(AssembleDeBruijn(reads, new AssemblyParameters(KmerSize: 2), true).Contigs,
            Is.EqualTo(AssembleDeBruijn(reads, new AssemblyParameters(KmerSize: 2), true, velvethHashLength: false).Contigs));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijn(reads, new AssemblyParameters(KmerSize: 1), true));
    }

    [Test]
    public void AssembleDeBruijn_ExplicitFalse_KeepsTheRequestedKmer()
    {
        // 38-base reads tiled over 100 bases: at the hash length 31 (the default for k = 40) they join, with the explicit k = 40 no read holds a k-mer
        var reads = Tile(Rand(new Random(1511), 100), 38, 3);
        Assert.That(AssembleDeBruijn(reads, new AssemblyParameters(KmerSize: 40), true).Contigs, Is.Not.Empty);
        Assert.That(AssembleDeBruijn(reads, new AssemblyParameters(KmerSize: 40), true, velvethHashLength: false).Contigs, Is.Empty);
        // an even k stays on the k-mer route when the opt-out is given
        Assert.That(AssembleDeBruijn(Tile(Rand(new Random(1512), 300), 100, 10), new AssemblyParameters(KmerSize: 20), true, velvethHashLength: false).Contigs, Is.Not.Empty);
    }

    [Test]
    public void Pebble_DefaultHashLength_DecrementsEvenK_ExplicitFalseThrows()
    {
        var rng = new Random(1513);
        var genome = Rand(rng, 600);
        var reads = new List<string>();
        var pairs = new List<(int, int)>();
        for (int i = 0; i < 200; i++)
        {
            int st = rng.Next(0, genome.Length - 200 + 1);
            string frag = genome.Substring(st, 200);
            pairs.Add((reads.Count, reads.Count + 1));
            reads.Add(frag[..40]);
            reads.Add(new string(frag[^40..].Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray()));
        }

        var odd = ResolveRepeatsWithReadPairs(reads, pairs, 21, 200, 15, 8);
        Assert.That(ResolveRepeatsWithReadPairs(reads, pairs, 22, 200, 15, 8), Is.EqualTo(odd), "k = 22 is run as k = 21 (velveth)");
        Assert.That(ResolveRepeatsWithReadPairs(reads, pairs, 22, 200, 15, 8, velvethHashLength: true), Is.EqualTo(odd));
        Assert.That(ResolveRepeatsWithLibraries(reads, [new PebbleLibrary(pairs, 200, 15)], 22, 8), Is.EqualTo(ResolveRepeatsWithLibraries(reads, [new PebbleLibrary(pairs, 200, 15)], 21, 8)));
        Assert.Throws<ArgumentOutOfRangeException>(() => ResolveRepeatsWithReadPairs(reads, pairs, 22, 200, 15, 8, velvethHashLength: false));
        Assert.Throws<ArgumentOutOfRangeException>(() => ResolveRepeatsWithLibraries(reads, [new PebbleLibrary(pairs, 200, 15)], 22, 8, velvethHashLength: false));
    }

    // ---------------- (b) Rock Band route ----------------

    private static (List<string> Shorts, List<string> Longs, double Cov) LongReadData()
    {
        var rng = new Random(1514);
        string rep = Rand(rng, 60);
        string genome = Rand(rng, 110) + rep + Rand(rng, 110) + Rand(rng, 70) + Rand(rng, 110) + rep + Rand(rng, 110);
        var shorts = Tile(genome, 50, 4);
        var longs = Tile(genome, 220, 20);
        return (shorts, longs, (shorts.Count * 36.0 + longs.Count * 206.0) / genome.Length);
    }

    [Test]
    public void RockBand_DefaultRoute_IsTheNodeGraph_AndTakesExpCovAuto()
    {
        var (shorts, longs, cov) = LongReadData();
        var byDefault = ResolveRepeatsWithLongReads(shorts, longs, 15, cov);
        Assert.That(byDefault, Is.EqualTo(ResolveRepeatsWithLongReads(shorts, longs, 15, cov, velvetGraph: true)));
        Assert.That(byDefault, Is.EqualTo(ResolveRepeatsWithLibraries(shorts, [], 15, cov, 5, 0.1, 0, true, true, false, 0, true, true, false, 0, true, longs)),
            "Rock Band is readCoherentGraph + the single Pebble round of run2.c on the same graph");
        Assert.That(byDefault[0].Length, Is.GreaterThan(500), "the repeat-split genome is joined through the repeat");
        Assert.DoesNotThrow(() => ResolveRepeatsWithLongReads(shorts, longs, 15, null), "-exp_cov auto needs no numeric value any more");
        // velveth's hash length is the default as well
        Assert.That(ResolveRepeatsWithLongReads(shorts, longs, 16, cov), Is.EqualTo(ResolveRepeatsWithLongReads(shorts, longs, 15, cov)));
        Assert.Throws<ArgumentOutOfRangeException>(() => ResolveRepeatsWithLongReads(shorts, longs, 16, cov, velvethHashLength: false));
    }

    [Test]
    public void RetiredStringModels_AreUnreachable()
    {
        var (shorts, longs, cov) = LongReadData();
        Assert.Throws<ArgumentException>(() => ResolveRepeatsWithLongReads(shorts, longs, 15, cov, velvetGraph: false));
        Assert.Throws<ArgumentException>(() => ResolveRepeatsWithReadPairs(shorts, [], 15, 200, 15, cov, velvetGraph: false));
        Assert.Throws<ArgumentException>(() => ResolveRepeatsWithLibraries(shorts, [], 15, cov, velvetGraph: false));
        var type = typeof(SequenceAssembler);
        Assert.That(type.GetNestedType("RockBandGraph", System.Reflection.BindingFlags.NonPublic), Is.Null);
        Assert.That(type.GetNestedType("PebbleGraph", System.Reflection.BindingFlags.NonPublic), Is.Null);
    }
}
