using NUnit.Framework;
using Seqeron.Genomics.Chromosome;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// R4-WP11c (A21-39): <c>promer_align_assemblies</c>, <c>promer_clusters_assemblies</c>, <c>promer_anchors_assemblies</c> and <c>promer_prepro</c>
/// delegate to GenomeAssemblyAnalyzer.PromerAlign / FindPromerClusters / FindPromerAnchors / FormatPromerPrepro
/// (oracle tools/review/oracles/B10/promer_oracle.py, promer_prepro_oracle.py).
/// </summary>
[TestFixture]
public class PromerToolsTests
{
    private static IEnumerable<string> Key(IEnumerable<GenomeAssemblyAnalyzer.PromerAlignment> items)
        => items.Select(a => $"{a.Reference}|{a.Query}|{a.ReferenceStart}|{a.ReferenceEnd}|{a.QueryStart}|{a.QueryEnd}|{a.Errors}|{a.SimilarityErrors}|{a.NonAlphas}|{string.Join(',', a.Delta)}");

    private const string Dna = "ATGGCTAAAGAACTGCGTAACGTTGACCAGTTCATCGGTCACTGGAAAGGCGATTACCGTAAAGAACTGTTCCACTAC";

    [Test]
    public void PromerAlign_DelegatesAndReturnsDeltaText()
    {
        var res = ChromosomeTools.PromerAlignAssemblies([new("r", Dna)], [new("q", Dna)], referencePath: "r.fa", queryPath: "q.fa");
        var direct = GenomeAssemblyAnalyzer.PromerAlign([("r", Dna)], [("q", Dna)]);
        Assert.That(Key(res.Items), Is.EqualTo(Key(direct)));
        Assert.That(res.Delta, Is.EqualTo(GenomeAssemblyAnalyzer.FormatPromerDelta(direct, "r.fa", "q.fa")));
        Assert.That(res.Delta, Does.StartWith("r.fa q.fa\nPROMER\n>r q 78 78\n1 78 1 78 0 0 0\n0\n"));
    }

    [Test]
    public void PromerAlign_Options_ReachTheAnalyzer()
    {
        string q = Dna[..30] + "GGG" + Dna[30..]; // one inserted codon
        var def = ChromosomeTools.PromerAlignAssemblies([new("r", Dna)], [new("q", q)]);
        var noExt = ChromosomeTools.PromerAlignAssemblies([new("r", Dna)], [new("q", q)], extend: false, matrix: 1, breakLength: 20, minCluster: 8);
        var direct = GenomeAssemblyAnalyzer.PromerAlign([("r", Dna)], [("q", q)], new GenomeAssemblyAnalyzer.PromerOptions { Extend = false, Matrix = 1, BreakLength = 20, MinCluster = 8 });
        Assert.That(Key(noExt.Items), Is.EqualTo(Key(direct)));
        Assert.That(Key(def.Items), Is.Not.EqualTo(Key(noExt.Items)));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.PromerAlignAssemblies([new("r", Dna)], [new("q", Dna)], uniqueInBoth: true, maxMatch: true));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.PromerAlignAssemblies([new("r", Dna)], [new("q", Dna)], matrix: 0));
    }

    [Test]
    public void PromerClustersAnchorsPrepro_Delegate()
    {
        var cl = ChromosomeTools.PromerClustersAssemblies([new("r", Dna)], [new("q", Dna)], referencePath: "r.fa", queryPath: "q.fa");
        var directCl = GenomeAssemblyAnalyzer.FindPromerClusters([("r", Dna)], [("q", Dna)]);
        Assert.That(cl.Items.Select(c => $"{c.Reference}|{c.Query}|{c.ReferenceFrame}|{c.QueryFrame}|{string.Join(';', c.Matches)}"),
            Is.EqualTo(directCl.Select(c => $"{c.Reference}|{c.Query}|{c.ReferenceFrame}|{c.QueryFrame}|{string.Join(';', c.Matches)}")));
        Assert.That(cl.ClusterText, Is.EqualTo(GenomeAssemblyAnalyzer.FormatPromerClusters(directCl, "r.fa", "q.fa")));

        var an = ChromosomeTools.PromerAnchorsAssemblies([new("r", Dna)], [new("q", Dna)], minMatch: 4, maxMatch: true);
        Assert.That(an.Items, Is.EqualTo(GenomeAssemblyAnalyzer.FindPromerAnchors([("r", Dna)], [("q", Dna)], new GenomeAssemblyAnalyzer.PromerOptions { MinMatch = 4, MaxMatch = true })));
        Assert.That(an.Items, Is.Not.Empty);

        Assert.That(ChromosomeTools.PromerPrepro([new("r", Dna)], isReference: false, maskLength: 3).Text,
            Is.EqualTo(GenomeAssemblyAnalyzer.FormatPromerPrepro([("r", Dna)], false, 3)));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.PromerPrepro([new("r", Dna)], maskLength: -1));
    }
}
