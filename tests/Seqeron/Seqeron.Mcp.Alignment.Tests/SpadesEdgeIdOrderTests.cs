using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>MCP binding of the SPAdes edge numbering (R14, F1160-F1189): assemble_de_bruijn_spades kmerIndexEdgeOrder / kmerIndexSegments delegate to <c>SpadesSimplificationOptions.EdgeIdOrder</c> / <c>KmerIndexSegments</c>.</summary>
[TestFixture]
public class SpadesEdgeIdOrderTests
{
    private static string Rand(Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    private static string[] CircularReads(int seed)
    {
        var rng = new Random(seed);
        string g = Rand(rng, 400);
        string gg = g + g;
        var reads = new List<string>();
        for (int rep = 0; rep < 12; rep++)
            for (int p = 0; p < g.Length; p += 7)
                reads.Add(gg.Substring(p, 80));
        return reads.ToArray();
    }

    [Test]
    public void KmerIndexEdgeOrder_DelegatesToCore_AndDefaultIsTheSpadesNumbering()
    {
        var reads = CircularReads(5);
        var coreOpt = new global::Seqeron.Genomics.Alignment.SpadesSimplificationOptions { EdgeIdOrder = global::Seqeron.Genomics.Alignment.SpadesEdgeIdOrder.KmerIndex, KmerIndexSegments = 40 };
        var core = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpades(reads, [21], options: coreOpt);
        var tool = AlignmentTools.AssembleDeBruijnSpades(reads, [21], kmerIndexEdgeOrder: true, kmerIndexSegments: 40);
        Assert.That(tool.Contigs, Is.EqualTo(core.Contigs));

        // F1220: the numbering of spades-core is the default; false selects the numbering of the earlier port (pairs by sorted sequence)
        var coreDefault = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpades(reads, [21]);
        var toolDefault = AlignmentTools.AssembleDeBruijnSpades(reads, [21]);
        Assert.That(toolDefault.Contigs, Is.EqualTo(coreDefault.Contigs));
        var coreSorted = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpades(reads, [21],
            options: new global::Seqeron.Genomics.Alignment.SpadesSimplificationOptions { EdgeIdOrder = global::Seqeron.Genomics.Alignment.SpadesEdgeIdOrder.SortedSequence });
        Assert.That(AlignmentTools.AssembleDeBruijnSpades(reads, [21], kmerIndexEdgeOrder: false).Contigs, Is.EqualTo(coreSorted.Contigs));
    }

    [Test]
    public void KmerIndexSegments_BelowOne_Throws()
    {
        var reads = CircularReads(6);
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.AssembleDeBruijnSpades(reads, [21], kmerIndexEdgeOrder: true, kmerIndexSegments: 0));
    }
}
