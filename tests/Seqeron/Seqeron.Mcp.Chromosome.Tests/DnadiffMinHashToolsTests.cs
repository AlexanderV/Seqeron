using NUnit.Framework;
using Seqeron.Genomics.Chromosome;
using Seqeron.Mcp.Chromosome.Models;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// R1-WP25 (A13-5 / A13-6): <c>dnadiff_assemblies</c> and <c>compare_assemblies_minhash</c> delegate to
/// GenomeAssemblyAnalyzer.Dnadiff / CompareAssembliesMinHash (oracles tools/review/oracles/B10/dnadiff_oracle.py,
/// minhash_assembly_oracle.py).
/// </summary>
[TestFixture]
public class DnadiffMinHashToolsTests
{
    private static string Random(int seed, int n)
    {
        var rng = new Random(seed);
        return new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
    }

    [Test]
    public void Dnadiff_DelegatesToAnalyzer()
    {
        string r = Random(3, 3000);
        string q = r[..1200] + (r[1200] == 'A' ? 'C' : 'A') + r[1201..];
        var res = ChromosomeTools.DnadiffAssemblies([new("r", r)], [new("q", q)]);
        var direct = GenomeAssemblyAnalyzer.Dnadiff([("r", r)], [("q", q)]);
        Assert.That(res.TotalSnps, Is.EqualTo(1));
        Assert.That(res.TotalSnps, Is.EqualTo(direct.TotalSnps));
        Assert.That(res.ReferenceAlignedBases, Is.EqualTo(direct.ReferenceAlignedBases));
        Assert.That(res.OneToOne.AverageIdentity, Is.EqualTo(direct.OneToOne.AverageIdentity));
    }

    [Test]
    public void Dnadiff_InvalidArguments_Throw()
    {
        var s = new List<NamedSequence> { new("a", "ACGT") };
        Assert.Throws<ArgumentException>(() => ChromosomeTools.DnadiffAssemblies(null!, s));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.DnadiffAssemblies(s, null!));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.DnadiffAssemblies(s, s, minMatch: 0));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.DnadiffAssemblies(s, s, maxGap: -1));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.DnadiffAssemblies(s, s, goodVariantBuffer: -1));
    }

    [Test]
    public void MinHash_DelegatesToAnalyzer()
    {
        string a = Random(4, 5000), b = Random(5, 5000);
        var res = ChromosomeTools.CompareAssembliesMinHash([new("a", a)], [new("b", b)], kmerSize: 15, sketchSize: 100);
        var direct = GenomeAssemblyAnalyzer.CompareAssembliesMinHash([("a", a)], [("b", b)], kmerSize: 15, sketchSize: 100);
        Assert.That(res, Is.EqualTo(direct));
    }

    [Test]
    public void MinHash_InvalidArguments_Throw()
    {
        var s = new List<NamedSequence> { new("a", "ACGT") };
        Assert.Throws<ArgumentException>(() => ChromosomeTools.CompareAssembliesMinHash(null!, s));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.CompareAssembliesMinHash(s, null!));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.CompareAssembliesMinHash(s, s, kmerSize: 33));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.CompareAssembliesMinHash(s, s, sketchSize: 0));
    }
}
