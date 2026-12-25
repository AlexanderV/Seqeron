using Seqeron.Genomics.Annotation;
using NUnit.Framework;
using static Seqeron.Genomics.Annotation.VariantAnnotator;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

/// <summary>
/// One reference per chromosome, REF checked against it (VEP <c>--check_ref</c>, <c>bcftools norm -c e</c>) and
/// left alignment inside a reference window. <c>NormalizeVariant</c> expectations are <c>bcftools norm</c> output
/// (1.22 via pysam) on the whole sequence.
/// </summary>
[TestFixture]
[Category("Annotation")]
public class VariantAnnotator_Reference_Alleles_Tests
{
    // ATG GCT GAA TAA on chr1; ATG TGT GAA TAA on chr2.
    private const string Chr1 = "ATGGCTGAATAA";
    private const string Chr2 = "ATGTGTGAATAA";

    private static Transcript Cds(string id, string chromosome) =>
        new(id, id, id, chromosome, 1, 12, '+', [(1, 12)], [], 1, 12);

    private static readonly Transcript[] Both = [Cds("T1", "1"), Cds("T2", "2")];

    private static readonly Dictionary<string, ReferenceWindow> References = new()
    {
        ["1"] = new ReferenceWindow(Chr1),
        ["2"] = new ReferenceWindow(Chr2)
    };

    private static VariantAnnotator.Variant Snv(string chromosome, int position, string refAllele, string alt) =>
        new(chromosome, position, refAllele, alt, VariantAnnotator.VariantType.SNV);

    [Test]
    public void ByChromosome_ReadsEachTranscriptFromItsOwnReference()
    {
        VariantAnnotator.Variant[] variants = [Snv("1", 5, "C", "A"), Snv("2", 5, "G", "A")];

        var annotations = AnnotateByChromosome(variants, Both, References).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(annotations.Select(a => a.AminoAcidChange), Is.EqualTo(new[] { "p.A2D", "p.C2Y" }));
            Assert.That(AnnotateVariantsByChromosome(variants, Both, References)
                .Select(g => g.Single().AminoAcidChange), Is.EqualTo(new[] { "p.A2D", "p.C2Y" }));
        });
    }

    [Test]
    public void OneReferenceForTwoChromosomes_Throws()
    {
        VariantAnnotator.Variant[] variants = [Snv("1", 5, "C", "A")];

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => Annotate(variants, Both, Chr1).ToList());
            Assert.Throws<ArgumentException>(() => AnnotateVariants(variants, Both, referenceSequence: Chr1).ToList());
            Assert.That(Annotate(variants, Both).ToList(), Has.Count.EqualTo(1), "no reference, no restriction");
        });
    }

    [Test]
    public void ReferenceAlleleMismatch_Throws()
    {
        VariantAnnotator.Variant[] wrong = [Snv("1", 5, "G", "A")];
        Transcript[] one = [Both[0]];

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => Annotate(wrong, one, Chr1).ToList());
            Assert.Throws<ArgumentException>(() => AnnotateVariants(wrong, one, referenceSequence: Chr1).ToList());
            Assert.Throws<ArgumentException>(() => AnnotateByChromosome(wrong, Both, References).ToList());
            Assert.Throws<ArgumentException>(() => AnnotateVariant(wrong[0], one, Chr1).ToList());
            Assert.Throws<ArgumentException>(() => PredictFunctionalImpact(wrong[0], one[0], Chr1));
            Assert.That(Annotate([Snv("1", 5, "c", "A")], one, Chr1).Single().AminoAcidChange, Is.EqualTo("p.A2D"));
        });
    }

    // VEP without --check_ref: the stated REF is not validated, the codon comes from the reference.
    [Test]
    public void ReferenceAlleleMismatch_CheckDisabled_ReadsTheReference()
    {
        var wrong = Snv("1", 5, "G", "A");
        Transcript[] one = [Both[0]];

        Assert.Multiple(() =>
        {
            Assert.That(PredictFunctionalImpact(wrong, one[0], Chr1, checkReference: false).AminoAcidChange,
                Is.EqualTo("p.A2D"));
            Assert.That(Annotate([wrong], one, Chr1, checkReference: false).Single().AminoAcidChange,
                Is.EqualTo("p.A2D"));
        });
    }

    [Test]
    public void ByChromosome_MissingReference_Throws()
    {
        var onlyChr1 = new Dictionary<string, ReferenceWindow> { ["1"] = new(Chr1) };

        Assert.Throws<ArgumentException>(() => AnnotateByChromosome([Snv("1", 5, "C", "A")], Both, onlyChr1).ToList());
    }

    // Genome GGGCAAAAAT: the insertion of A before the last A left-aligns to POS 4 (C -> CA).
    [Test]
    public void NormalizeVariant_WindowCoveringTheAnchor_MatchesBcftools()
    {
        var v = NormalizeVariant("1", 9, "-", "A", "GCAAAAAT", 3);
        var whole = NormalizeVariant("1", 9, "-", "A", "GGGCAAAAAT");

        Assert.Multiple(() =>
        {
            Assert.That((whole.Position, whole.Reference, whole.Alternate), Is.EqualTo((4, "C", "CA")));
            Assert.That((v.Position, v.Reference, v.Alternate), Is.EqualTo((4, "C", "CA")));
        });
    }

    // Window starting inside the A run: the run may continue to the left, so no position can be given.
    [Test]
    public void NormalizeVariant_AlignmentReachesTheWindowStart_Throws()
    {
        Assert.Throws<ArgumentException>(() => NormalizeVariant("1", 101, "-", "A", "AAAAAC", 100));
    }
}
