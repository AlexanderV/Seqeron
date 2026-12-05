using NUnit.Framework;
using Seqeron.Genomics.Chromosome;
using Seqeron.Mcp.Chromosome.Models;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// R4-WP6 (A21-27 / A21-28): <c>show_snps_assemblies</c> delegates to GenomeAssemblyAnalyzer.ShowSnps / FormatShowSnps; the QUAST tools forward
/// the --large / --min-contig / --fragmented / --sv-bed / --features options and return the mismatch / indel fields.
/// </summary>
[TestFixture]
public class ShowSnpsQuastModesToolsTests
{
    private static string Random(int seed, int n)
    {
        var rng = new Random(seed);
        return new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
    }

    [Test]
    public void ShowSnps_DelegatesToAnalyzer_RecordsAndText()
    {
        string r = Random(11, 2500);
        string q = r[..1000] + (r[1000] == 'A' ? 'C' : 'A') + r[1001..1500] + r[1503..];
        var res = ChromosomeTools.ShowSnpsAssemblies([new("r", r)], [new("q", q)], tabular: true, noHeader: true);
        var alns = GenomeAssemblyAnalyzer.NucmerAlign([("r", r)], [("q", q)]);
        var direct = GenomeAssemblyAnalyzer.ShowSnps(alns, [("r", r)], [("q", q)]);
        Assert.That(res.Snps.Count, Is.EqualTo(direct.Count).And.GreaterThanOrEqualTo(4));   // 1 SNP + 3 deleted bases
        Assert.That(res.Snps.Count(s => !s.IsIndel), Is.EqualTo(1));
        Assert.That(res.Text.TrimEnd().Split('\n'), Has.Length.EqualTo(res.Snps.Count));
        Assert.That(res.Text, Does.StartWith("1001\t"));
    }

    [Test]
    public void ShowSnps_InvalidArguments_Throw()
    {
        var s = new List<NamedSequence> { new("a", "ACGT") };
        Assert.Throws<ArgumentException>(() => ChromosomeTools.ShowSnpsAssemblies(null!, s));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.ShowSnpsAssemblies(s, null!));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.ShowSnpsAssemblies(s, s, context: -1));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.ShowSnpsAssemblies(s, s, minMatch: 0));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.ShowSnpsAssemblies(s, s, maxGap: -1));
    }

    [Test]
    public void EvaluateAssemblyReference_ReportsMismatchesAndIndels()
    {
        string r = Random(12, 3000);
        var chars = r.ToCharArray();
        for (int i = 300; i < 2700; i += 300) chars[i] = chars[i] == 'A' ? 'C' : 'A';
        string c = new string(chars)[..1500] + r[1503..];
        var rep = ChromosomeTools.EvaluateAssemblyReference([new("r", r)], [new("c", c)], circularReference: false);
        Assert.That(rep.EditCountsAvailable, Is.True);
        Assert.That((rep.Mismatches, rep.DeletedBases, rep.Indels), Is.EqualTo((4L, 3L, 1)));
        Assert.That(rep.MismatchesPer100Kbp, Is.EqualTo(4 * 100000.0 / c.Length).Within(1e-9));
    }

    [Test]
    public void EvaluateAssemblyReference_LargePreset_And_Modes_AreForwarded()
    {
        string r0 = Random(13, 1500), r1 = Random(14, 1500);
        var refs = new List<NamedSequence> { new("r0", r0), new("r1", r1) };
        var asm = new List<NamedSequence> { new("c", r0[1100..] + r1[..400]) };
        var aligns = new List<GenomeAssemblyAnalyzer.ReferenceAlignment>
        {
            new("r0", "c", 1101, 1500, 1, 400, 100.0), new("r1", "c", 1, 400, 401, 800, 100.0),
        };
        var plain = ChromosomeTools.EvaluateAssemblyReference(refs, asm, aligns, circularReference: false);
        var frag = ChromosomeTools.EvaluateAssemblyReference(refs, asm, aligns, circularReference: false, fragmented: true);
        Assert.That((plain.Translocations, frag.Translocations, frag.FragmentedMisassemblies), Is.EqualTo((1, 0, 1)));
        // --large: min alignment 500 drops the 400-base alignments -> the contig is unaligned
        var large = ChromosomeTools.EvaluateAssemblyReference(refs, asm, aligns, large: true);
        Assert.That(large.UnalignedContigs, Is.EqualTo(0));   // minContig 3000 removes the 800-base contig entirely
        Assert.That(large.AlignedAssemblyBases, Is.EqualTo(0));
        Assert.That(ChromosomeTools.EvaluateAssemblyReference(refs, asm, aligns, large: true, minContig: 100).UnalignedContigs, Is.EqualTo(1));
        // features and SV text are parsed by the library
        var feat = ChromosomeTools.EvaluateAssemblyReference(refs, asm, aligns, circularReference: false,
            features: "r0\tsrc\tgene\t1150\t1300\t.\t+\t.\tID=g1\n", featureType: "gene");
        Assert.That((feat.FeaturesFull, feat.FeaturesTotal), Is.EqualTo((1, 1)));
        var sv = ChromosomeTools.AnalyzeReferenceAlignments(refs, asm, aligns, circularReference: false, svBed: "r0\t1490\t1500\tr1\t1\t10\tBND\n");
        Assert.That((sv.Translocations, sv.MatchedStructuralVariations), Is.EqualTo((0, 1)));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.EvaluateAssemblyReference(refs, asm, aligns, featureFormat: "xml"));
    }
}
