using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

// ASSEMBLY-DBG-001 / ASSEMBLY-SCAFFOLD-001 / ASSEMBLY-OLC-001 / ASSEMBLY-TRIM-001 P41: walks whose recursion depth followed the input size (or an
// unbounded argument) and killed the process with an uncatchable stack overflow now run on explicit stacks. Every case runs on a 256 KB thread.

[TestFixture]
[Category("ASSEMBLY-DBG-001")]
public class SequenceAssembler_Recursion_P41_Tests
{
    private static T OnSmallStack<T>(Func<T> run)
    {
        T result = default!;
        Exception? failure = null;
        var thread = new Thread(() =>
        {
            try { result = run(); }
            catch (Exception e) { failure = e; }
        }, 256 << 10);
        thread.Start();
        thread.Join();
        Assert.That(failure, Is.Null);
        return result;
    }

    private static string Random(Random rng, int length)
        => new(Enumerable.Range(0, length).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    [Test]
    public void TransitiveReduceLinks_PathThroughAllContigs_IsFoundAtAnyDepth()
    {
        const int n = 20_000;
        var links = Enumerable.Range(0, n - 1).Select(i => new SequenceAssembler.ScaffoldLink(i, i + 1, 10, StdDev: 10)).ToList();
        // the long link is implied by the path through every contig: gaps (n-1)*10 plus the (n-2) inner contigs of 100
        links.Add(new SequenceAssembler.ScaffoldLink(0, n - 1, 10 + (n - 2) * 110, StdDev: 10));

        var result = OnSmallStack(() => SequenceAssembler.TransitiveReduceLinks(
            Enumerable.Repeat(100, n).ToArray(), links, 3, int.MaxValue));

        Assert.Multiple(() =>
        {
            Assert.That(result, Has.Count.EqualTo(n - 1));
            Assert.That(result.All(l => l.Weight == 2), Is.True);
        });
    }

    [Test]
    public void PlaceContainedReads_LongContainmentChain_ComposesEveryOffset()
    {
        const int n = 100_000;
        var reads = Enumerable.Repeat("ACGT", n).ToArray();
        var containedIn = new (int Container, int Offset, bool Reversed)?[n];
        for (int i = 0; i < n - 1; i++) containedIn[i] = (i + 1, 1, false);
        var nodeOf = Enumerable.Repeat(-1, n).ToArray();
        nodeOf[n - 1] = 0;

        var placed = OnSmallStack(() => SequenceAssembler.PlaceContainedReads(reads, containedIn, nodeOf));

        Assert.Multiple(() =>
        {
            Assert.That(placed.Keys, Is.EqualTo(new[] { n - 1 }));
            Assert.That(placed[n - 1].All(p => !p.Reversed && p.Offset == n - 1 - p.Read), Is.True);
        });
    }

    [Test]
    public void CutadaptAdapterIndex_LongAnchoredAdapters_AreIndexed()
    {
        var rng = new Random(1);
        string first = Random(rng, 4000), second = Random(rng, 4000);
        var options = new SequenceAssembler.CutadaptPipelineOptions
        {
            Adapters1 = SequenceAssembler.ParseAdapters("^" + first, SequenceAssembler.AdapterOption.Front)
                .Concat(SequenceAssembler.ParseAdapters("^" + second, SequenceAssembler.AdapterOption.Front)).ToArray(),
            ErrorRate = 0,
        };

        var result = OnSmallStack(() => SequenceAssembler.RunCutadaptPipeline(
            [new SequenceAssembler.SequencingRead("r", second + "GATTACA")], null, options));

        Assert.That(result.Reads.Single().Read1.Sequence, Is.EqualTo("GATTACA"));
    }

    [Test]
    public void SpadesTopologyTipClipper_PlausiblePathOnALoop_RunsToTheBound()
    {
        var rng = new Random(1);
        string genome = Random(rng, 300), circle = genome + genome + genome;
        var reads = new List<string>();
        for (int i = 0; i < 300; i += 2)
            for (int j = 0; j < 3; j++) reads.Add(circle.Substring(i, 100));
        string branch = genome[..120] + Random(rng, 85);
        for (int i = 20; i + 100 <= branch.Length; i += 2)
            for (int j = 0; j < 3; j++) reads.Add(branch.Substring(i, 100));
        var options = new SpadesSimplificationOptions
        {
            Topology = new SpadesTopologyOptions { TtcPlausibilityLength = 10_000_000, TtcUniquenessLength = 100 },
        };

        var result = OnSmallStack(() => SequenceAssembler.AssembleDeBruijnSpades(reads, [21], options: options));

        Assert.That(result.Contigs, Is.Not.Empty);
    }
}
