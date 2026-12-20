using NUnit.Framework;
using Seqeron.Genomics.Chromosome;
using Seqeron.Mcp.Chromosome.Models;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// R1-WP24 (A13-3 / A13-4): <c>nucmer_align_assemblies</c>, <c>delta_filter_alignments</c> and the <c>extend</c>
/// switch of <c>evaluate_assembly_reference</c> delegate to GenomeAssemblyAnalyzer.NucmerAlign / DeltaFilter /
/// AnalyzeAssemblyAgainstReference (oracle tools/review/oracles/B10/nucmer_extend_oracle.py).
/// </summary>
[TestFixture]
public class NucmerAlignAssembliesTests
{
    private static string Random(int seed, int n)
    {
        var rng = new Random(seed);
        return new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
    }

    [Test]
    public void NucmerAlign_SingleSubstitution_ReportsRealIdentity()
    {
        string r = Random(2, 600);
        string q = r[..299] + (r[299] == 'A' ? 'C' : 'A') + r[300..];
        var res = ChromosomeTools.NucmerAlignAssemblies([new("r", r)], [new("q", q)]);
        Assert.That(res.Items, Has.Count.EqualTo(1));
        Assert.That(res.Items[0].Errors, Is.EqualTo(1));
        Assert.That(res.Items[0].Identity, Is.EqualTo(599 / 600.0 * 100.0).Within(1e-4));
        var direct = GenomeAssemblyAnalyzer.NucmerAlign([("r", r)], [("q", q)]);
        Assert.That(res.Items, Is.EqualTo(direct));
    }

    /// <summary>R10-WP18 (F984): <c>shadowScanIncludesFirstAlignment</c> reaches <c>NucmerOptions.ShadowScanIncludesFirstAlignment</c> (MUMmer 3.23 isShadowedCluster).</summary>
    [Test]
    public void NucmerAlign_ShadowScanIncludesFirstAlignment_DelegatesToCore()
    {
        string r = Random(11, 1500);
        string q = r[800..] + r[..800];
        var viaTool = ChromosomeTools.NucmerAlignAssemblies([new("r", r)], [new("q", q)], shadowScanIncludesFirstAlignment: true).Items;
        var direct = GenomeAssemblyAnalyzer.NucmerAlign([("r", r)], [("q", q)], new GenomeAssemblyAnalyzer.NucmerOptions { ShadowScanIncludesFirstAlignment = true });
        Assert.That(viaTool, Is.EqualTo(direct));
        Assert.That(viaTool, Is.Not.Empty);
    }

    [Test]
    public void NucmerAlign_ForwardOnlyReverseOnly_RestrictTheQueryStrand()
    {
        // query = forward part of the reference + reverse complement of another part; -f keeps the forward block, -r the reverse one
        string r = Random(5, 500);
        string rc = string.Concat(r[300..480].Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }));
        string q = r[..200] + rc;
        var both = ChromosomeTools.NucmerAlignAssemblies([new("r", r)], [new("q", q)], uniqueInBoth: true).Items;
        var fwd = ChromosomeTools.NucmerAlignAssemblies([new("r", r)], [new("q", q)], uniqueInBoth: true, forwardOnly: true).Items;
        var rev = ChromosomeTools.NucmerAlignAssemblies([new("r", r)], [new("q", q)], uniqueInBoth: true, reverseOnly: true).Items;
        Assert.That(both.Any(a => a.IsReverse) && both.Any(a => !a.IsReverse), Is.True);
        Assert.That(fwd.All(a => !a.IsReverse) && fwd.Count > 0, Is.True);
        Assert.That(rev.All(a => a.IsReverse) && rev.Count > 0, Is.True);
        Assert.Throws<ArgumentException>(() => ChromosomeTools.NucmerAlignAssemblies([new("r", r)], [new("q", q)], forwardOnly: true, reverseOnly: true));
    }

    [Test]
    public void NucmerAlign_InvalidArguments_Throw()
    {
        var s = new List<NamedSequence> { new("a", "ACGT") };
        Assert.Throws<ArgumentNullException>(() => ChromosomeTools.NucmerAlignAssemblies(null!, s));
        Assert.Throws<ArgumentNullException>(() => ChromosomeTools.NucmerAlignAssemblies(s, null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.NucmerAlignAssemblies(s, s, breakLength: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.NucmerAlignAssemblies(s, s, minCluster: 0));
    }

    [Test]
    public void DeltaFilter_MinIdentity_DelegatesAndValidates()
    {
        var hi = new GenomeAssemblyAnalyzer.NucmerAlignment("r", "q", 1000, 1000, 1, 200, 1, 200, 2, 2, 0, []);
        var lo = new GenomeAssemblyAnalyzer.NucmerAlignment("r", "q", 1000, 1000, 301, 500, 301, 500, 40, 40, 0, []);
        var res = ChromosomeTools.DeltaFilterAlignments([hi, lo], minIdentity: 95);
        Assert.That(res.Items, Is.EqualTo(new[] { hi }));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.DeltaFilterAlignments(null!));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.DeltaFilterAlignments([hi], minIdentity: 101));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.DeltaFilterAlignments([hi], maxOverlap: -1));
    }

    [Test]
    public void EvaluateAssemblyReference_Extend_MakesMinIdentityEffective()
    {
        string r = Random(10, 2000);
        var chars = r.ToCharArray();
        for (int i = 40; i < chars.Length - 12; i += 52)
            foreach (int off in new[] { 0, 4, 8 })
                chars[i + off] = chars[i + off] == 'G' ? 'T' : 'G';
        var reference = new List<NamedSequence> { new("r", r) };
        var assembly = new List<NamedSequence> { new("c", new string(chars)) };
        var strict = ChromosomeTools.EvaluateAssemblyReference(reference, assembly, minIdentity: 95, extend: true);
        var lenient = ChromosomeTools.EvaluateAssemblyReference(reference, assembly, minIdentity: 80, extend: true);
        Assert.That(strict.GenomeFraction, Is.LessThan(lenient.GenomeFraction));
    }
}
