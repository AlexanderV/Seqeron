using NUnit.Framework;
using Seqeron.Genomics.Chromosome;
using Seqeron.Mcp.Chromosome.Models;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// R1-WP26 (A14-1/A14-2): <c>evaluate_assembly_reference</c> (QUAST misassembly classes, NA50/NGA50, genome fraction,
/// duplication ratio) and the <c>stepSize</c> parameter of <c>find_suspicious_regions</c>, asserted through the wrapper
/// with the hand-derived values of the core tests (oracle tools/review/oracles/B10/quast_misassembly_oracle.py).
/// </summary>
[TestFixture]
public class EvaluateAssemblyReferenceTests
{
    [Test]
    public void EvaluateAssemblyReference_SuppliedAlignments_DelegatesRelocation()
    {
        var reference = new List<NamedSequence> { new("r", new string('A', 20000)) };
        var assembly = new List<NamedSequence> { new("c", new string('A', 3000)) };
        var alignments = new List<GenomeAssemblyAnalyzer.ReferenceAlignment>
        {
            new("r", "c", 1, 1500, 1, 1500, 100),
            new("r", "c", 6501, 8000, 1501, 3000, 100),
        };
        var r = ChromosomeTools.EvaluateAssemblyReference(reference, assembly, alignments, circularReference: false);
        Assert.Multiple(() =>
        {
            Assert.That((r.Relocations, r.Inversions, r.Translocations), Is.EqualTo((1, 0, 0)));
            Assert.That((r.NA50, r.NGA50), Is.EqualTo((1500, 0)));
            Assert.That(r.GenomeFraction, Is.EqualTo(15.0).Within(1e-12));
        });
    }

    [Test]
    public void EvaluateAssemblyReference_NoAlignments_UsesNucmerBlocks()
    {
        var rng = new Random(11);
        string reference = new(Enumerable.Range(0, 6000).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string contig = reference[..1000] + reference[3500..4500];
        var r = ChromosomeTools.EvaluateAssemblyReference(
            new List<NamedSequence> { new("ref", reference) }, new List<NamedSequence> { new("ctg", contig) }, circularReference: false, extend: false);
        Assert.That((r.Relocations, r.AlignedReferenceBases, r.NA50), Is.EqualTo((1, 2000L, 1000)));
    }

    [Test]
    public void EvaluateAssemblyReference_DefaultExtend_EqualsLibraryNucmerWithExtension()
    {
        var rng = new Random(11);
        string reference = new(Enumerable.Range(0, 6000).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string contig = reference[..1000] + reference[3500..4500];
        var got = ChromosomeTools.EvaluateAssemblyReference(
            new List<NamedSequence> { new("ref", reference) }, new List<NamedSequence> { new("ctg", contig) }, circularReference: false);
        var expected = Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer.AnalyzeAssemblyAgainstReference(
            new[] { ("ref", reference) }, new[] { ("ctg", contig) },
            new Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer.QuastOptions { CircularReference = false }, extend: true);
        Assert.That((got.Relocations, got.AlignedReferenceBases, got.NA50), Is.EqualTo((expected.Relocations, expected.AlignedReferenceBases, expected.NA50)));
    }

    [Test]
    public void EvaluateAssemblyReference_InvalidArguments_Throw()
    {
        var seqs = new List<NamedSequence> { new("a", "ACGT") };
        Assert.Throws<ArgumentNullException>(() => ChromosomeTools.EvaluateAssemblyReference(null!, seqs));
        Assert.Throws<ArgumentNullException>(() => ChromosomeTools.EvaluateAssemblyReference(seqs, null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.EvaluateAssemblyReference(seqs, seqs, localMisassemblySize: -1));
    }

    [Test]
    public void FindSuspiciousRegions_StepSize_IsForwarded()
    {
        long x = 7;
        var chars = new char[300];
        for (int i = 0; i < chars.Length; i++)
        {
            x = (x * 1103515245L + 12345L) & 0x7FFFFFFFL;
            chars[i] = "ACGT"[(int)((x >> 16) & 3)];
        }
        for (int i = 100; i < 140; i++) chars[i] = 'N';
        var input = new List<NamedSequence> { new("s", new string(chars)) };
        var step50 = ChromosomeTools.FindSuspiciousRegions(input, 1.0, 1000, 0.1, 50, 50).Items.Select(r => (r.Start, r.End));
        var step25 = ChromosomeTools.FindSuspiciousRegions(input, 1.0, 1000, 0.1, 50, 25).Items.Select(r => (r.Start, r.End));
        Assert.That(step50, Is.EqualTo(new[] { (100, 149) }));
        Assert.That(step25, Is.EqualTo(new[] { (75, 174) }));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindSuspiciousRegions(input, stepSize: 0));
    }
}
