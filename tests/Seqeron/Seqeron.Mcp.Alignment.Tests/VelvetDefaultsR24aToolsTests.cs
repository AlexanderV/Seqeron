using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>R24a (F2200-F2204): <c>resolve_repeats_with_long_reads</c> / <c>_read_pairs</c> defaults are velvetg's and bind to the core defaults; the old raw-graph mode stays explicit.</summary>
[TestFixture]
public class VelvetDefaultsR24aToolsTests
{
    // 600 bp random genome, 60 bp reads every 4 bp, one substitution in read 60, one long read g[100:500] (audit 13, D1)
    private static (string[] Short, string[] Long) Data()
    {
        var rng = new Random(1);
        string g = new(Enumerable.Range(0, 600).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var reads = Enumerable.Range(0, 136).Select(i => g.Substring(i * 4, 60)).ToArray();
        var bad = reads[60].ToCharArray();
        bad[30] = bad[30] == 'A' ? 'C' : 'A';
        reads[60] = new string(bad);
        return (reads, [g.Substring(100, 400)]);
    }

    [Test]
    public void LongReads_Default_CleansTheGraph_AsVelvetg_RawGraphIsExplicit()
    {
        var (shorts, longs) = Data();
        var byDefault = AlignmentTools.ResolveRepeatsWithLongReads(longs, 21, 10, shorts);
        var raw = AlignmentTools.ResolveRepeatsWithLongReads(longs, 21, 10, shorts, cleanGraph: false);
        Assert.Multiple(() =>
        {
            Assert.That(byDefault.Contigs.Select(c => c.Length), Is.EqualTo(new[] { 596 }), "Tour Bus removes the substitution bubble: one contig, as velvetg");
            Assert.That(byDefault.Contigs, Is.EqualTo(SequenceAssembler.ResolveRepeatsWithLongReads(shorts, longs, 21, 10)));
            Assert.That(raw.Contigs.Length, Is.GreaterThan(1));
        });
    }

    [Test]
    public void ReadPairs_Defaults_BindToTheCoreDefaults()
    {
        var (shorts, _) = Data();
        var tool = AlignmentTools.ResolveRepeatsWithReadPairs([], 21, extraReads: shorts);
        var core = SequenceAssembler.ResolveRepeatsWithLibraries(shorts, [new PebbleLibrary([], null, null)], 21, null);
        Assert.That(tool.Contigs, Is.EqualTo(core));
    }
}
