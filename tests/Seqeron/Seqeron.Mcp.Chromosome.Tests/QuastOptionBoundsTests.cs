using NUnit.Framework;
using Seqeron.Mcp.Chromosome.Models;
using Seqeron.Mcp.Chromosome.Tools;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// B10 P39: the option bounds and forced settings of QUAST's quast_libs/options_parser.py (check_arg_value,
/// set_extensive_mis_size, set_local_mis_size, <c>--ambiguity-score</c> forcing <c>--ambiguity-usage all</c>).
/// </summary>
[TestFixture]
public class QuastOptionBoundsTests
{
    private static string Dna(Random random, int length) => new(Enumerable.Range(0, length).Select(_ => "ACGT"[random.Next(4)]).ToArray());

    // reference = unique + R + unique + R + unique (R = 600 bp); the only contig is R, aligning equally well to both copies
    private static (List<NamedSequence> Ref, List<NamedSequence> Asm, List<ReferenceAlignment> Alignments) TwoCopyRepeat()
    {
        var random = new Random(2);
        string repeat = Dna(random, 600);
        string reference = Dna(random, 500) + repeat + Dna(random, 500) + repeat + Dna(random, 500);
        return (new() { new("r", reference) }, new() { new("c", repeat) },
            new() { new("r", "c", 501, 1100, 1, 600, 100), new("r", "c", 1601, 2200, 1, 600, 100) });
    }

    private static (int Total, double Fraction, double Duplication) Summary(ReferenceMisassemblyReport r)
        => (r.AlignedBlockLengths.Count, Math.Round(r.GenomeFraction, 6), Math.Round(r.DuplicationRatio, 6));

    [Test]
    public void AmbiguityScore_Given_ForcesUsageAll_AsQuast()
    {
        var (reference, assembly, alignments) = TwoCopyRepeat();
        ReferenceMisassemblyReport Run(string usage = "one", double? score = null, bool keep = false)
            => ChromosomeTools.AnalyzeReferenceAlignments(reference, assembly, alignments, ambiguityUsage: usage,
                ambiguityScore: score, keepAmbiguityUsage: keep);

        var one = Run();
        var all = Run("all");
        Assert.Multiple(() =>
        {
            Assert.That(one.GenomeFraction, Is.EqualTo(100.0 * 600 / 2700).Within(1e-9));
            Assert.That(all.GenomeFraction, Is.EqualTo(100.0 * 1200 / 2700).Within(1e-9));
            foreach (var usage in new[] { "none", "one", "all" })
                Assert.That(Summary(Run(usage, 0.99)), Is.EqualTo(Summary(all)), "given, even with the default value: " + usage);
            Assert.That(Summary(Run(score: 0.99, keep: true)), Is.EqualTo(Summary(one)));
            Assert.That(Summary(ChromosomeTools.EvaluateAssemblyReference(reference, assembly, alignments, ambiguityScore: 0.9)),
                Is.EqualTo(Summary(all)));
        });
    }

    [TestCase(0.0)]
    [TestCase(0.5)]
    [TestCase(0.799)]
    [TestCase(1.001)]
    [TestCase(double.NaN)]
    public void AmbiguityScore_OutsideQuastRange_IsRejected(double score)
    {
        var (reference, assembly, alignments) = TwoCopyRepeat();
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.AnalyzeReferenceAlignments(reference, assembly, alignments, ambiguityScore: score));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.EvaluateAssemblyReference(reference, assembly, alignments, ambiguityScore: score));
    }

    [TestCase(0.8)]
    [TestCase(1.0)]
    public void AmbiguityScore_RangeEnds_AreAccepted(double score)
    {
        var (reference, assembly, alignments) = TwoCopyRepeat();
        Assert.That(ChromosomeTools.AnalyzeReferenceAlignments(reference, assembly, alignments, ambiguityScore: score).GenomeFraction,
            Is.EqualTo(100.0 * 1200 / 2700).Within(1e-9));
    }

    [Test]
    public void IdentityAndMisassemblySizes_FollowQuastBounds()
    {
        var (reference, assembly, alignments) = TwoCopyRepeat();
        void Run(double minIdentity = 95, int local = 200, int? extensive = null)
            => ChromosomeTools.AnalyzeReferenceAlignments(reference, assembly, alignments, minIdentity: minIdentity,
                localMisassemblySize: local, extensiveMisassemblySize: extensive);

        Assert.Multiple(() =>
        {
            foreach (double identity in new[] { 0.0, 50, 79.999, 100.001, double.NaN })
                Assert.Throws<ArgumentOutOfRangeException>(() => Run(identity), "identity " + identity);
            Assert.DoesNotThrow(() => Run(80));
            Assert.DoesNotThrow(() => Run(100));
            Assert.Throws<ArgumentOutOfRangeException>(() => Run(local: 5));
            Assert.DoesNotThrow(() => Run(local: 6));
            Assert.Throws<ArgumentOutOfRangeException>(() => Run(local: 1001));
            Assert.DoesNotThrow(() => Run(local: 1000));
            Assert.Throws<ArgumentOutOfRangeException>(() => Run(extensive: 100), "below the local size 200");
            Assert.Throws<ArgumentOutOfRangeException>(() => Run(local: 50, extensive: 100), "fragmented max indent 200 above -x (QUAST checks it always)");
            Assert.DoesNotThrow(() => Run(local: 50, extensive: 200));
            Assert.DoesNotThrow(() => Run(local: 1500, extensive: 2000));
            Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.EvaluateAssemblyMetaQuast(
                new List<MetaReference> { new("g", reference) }, assembly, minIdentity: 70));
        });
    }

    [Test]
    public void LargePreset_DoesNotOverrideExplicitValues()
    {
        var reference = new List<NamedSequence> { new("r", new string('A', 40000)) };
        var assembly = new List<NamedSequence> { new("c", new string('A', 6000)) };
        var alignments = new List<ReferenceAlignment> { new("r", "c", 1, 3000, 1, 3000, 100), new("r", "c", 6001, 9000, 3001, 6000, 100) };
        int Relocations(int? extensive) => ChromosomeTools.AnalyzeReferenceAlignments(reference, assembly, alignments,
            large: true, extensiveMisassemblySize: extensive).Relocations;

        Assert.Multiple(() =>
        {
            Assert.That(Relocations(null), Is.EqualTo(0), "preset 7000 > inconsistency 3000");
            Assert.That(Relocations(1000), Is.EqualTo(1), "explicit -x 1000 is kept");
        });
    }
}
