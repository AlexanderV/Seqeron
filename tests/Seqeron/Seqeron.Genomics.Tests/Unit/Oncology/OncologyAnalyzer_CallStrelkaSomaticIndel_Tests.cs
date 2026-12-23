// ONCO-SOMATIC-001 — Strelka somatic indel model (Saunders et al. 2012, Bioinformatics 28:1811).
// Evidence: docs/Evidence/ONCO-SOMATIC-001-Evidence.md
// TestSpec: tests/TestSpecs/ONCO-SOMATIC-001.md
// Expected values come from an independent Python transcription of the model and agree with the original Strelka
// C++ grid indel caller (Illumina/strelka commit f5d2dc0a, 2012) run on the same read likelihoods.

using System;
using System.Collections.Generic;
using System.Linq;
using NUnit.Framework;
using Seqeron.Genomics.Oncology;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_CallStrelkaSomaticIndel_Tests
{
    private const double Good = -0.125;
    private const double Bad = -20.0;
    private const string Homopolymer5 = "GATCGTACGGCTAAAAATGCCGTAGCTAGCAT";

    private static readonly OncologyAnalyzer.StrelkaIndelAllele InsertA = new(12, 0, "A");
    private static readonly OncologyAnalyzer.StrelkaIndelAllele InsertAa = new(12, 0, "AA");

    private static List<OncologyAnalyzer.StrelkaIndelRead> Ref(int n, bool tier2 = false)
        => Reads(n, Good, Bad, tier2);

    private static List<OncologyAnalyzer.StrelkaIndelRead> Indel(int n, bool tier2 = false)
        => Reads(n, Bad, Good, tier2);

    // Reads supporting an alternate indel allele rather than the reference or the candidate.
    private static List<OncologyAnalyzer.StrelkaIndelRead> Other(int n, OncologyAnalyzer.StrelkaIndelAllele allele)
        => Enumerable.Repeat(
            new OncologyAnalyzer.StrelkaIndelRead(
                Bad, Bad, 100, 100, false,
                new[] { new OncologyAnalyzer.StrelkaAlternateIndelLikelihood(allele, Good) }),
            n).ToList();

    private static List<OncologyAnalyzer.StrelkaIndelRead> Reads(int n, double reference, double indel, bool tier2)
        => Enumerable.Repeat(new OncologyAnalyzer.StrelkaIndelRead(reference, indel, 100, 100, tier2), n).ToList();

    private static List<OncologyAnalyzer.StrelkaIndelRead> Mix(
        params List<OncologyAnalyzer.StrelkaIndelRead>[] groups) => groups.SelectMany(g => g).ToList();

    private static OncologyAnalyzer.StrelkaSomaticIndelResult Call(
        List<OncologyAnalyzer.StrelkaIndelRead> tumor,
        List<OncologyAnalyzer.StrelkaIndelRead> normal,
        OncologyAnalyzer.StrelkaIndelAllele? allele = null,
        string reference = Homopolymer5,
        OncologyAnalyzer.StrelkaIndelModelOptions? options = null)
        => OncologyAnalyzer.CallStrelkaSomaticIndel(
            new OncologyAnalyzer.StrelkaIndelSite(reference, allele ?? InsertA, tumor, normal),
            options ?? new OncologyAnalyzer.StrelkaIndelModelOptions { GenomeSize = 3_000_000_000 });

    [Test]
    public void SomaticInsertion_QualitiesGenotypeAndRepeatContext()
    {
        var r = Call(Mix(Ref(30), Indel(15)), Ref(40));

        Assert.Multiple(() =>
        {
            Assert.That(r.SomaticQuality, Is.EqualTo(59));
            Assert.That(r.NormalGenotype, Is.EqualTo(OncologyAnalyzer.StrelkaNormalGenotype.Reference));
            Assert.That(r.NormalGenotypeSomaticQuality, Is.EqualTo(59));
            Assert.That(r.IsSomatic, Is.True);
            Assert.That(r.SomaticTier, Is.EqualTo(1));
            Assert.That(r.NormalGenotypeTier, Is.EqualTo(1));
            Assert.That(r.SomaticGenotype, Is.EqualTo("ref->het"));
            Assert.That(r.SomaticProbability, Is.EqualTo(0.99999876866).Within(1e-9));
            Assert.That(r.SomaticNormalGenotypeProbability, Is.EqualTo(0.99999876848).Within(1e-9));
            Assert.That(r.RepeatUnit, Is.EqualTo("A"));
            Assert.That(r.ReferenceRepeatCount, Is.EqualTo(5));
            Assert.That(r.IndelRepeatCount, Is.EqualTo(6));
            Assert.That(r.InterruptedHomopolymerLength, Is.EqualTo(5));
            // Insertion in a 5-mer: insertion rate at length 5, deletion rate at length 6.
            Assert.That(r.IndelErrorProbability, Is.EqualTo(2.825213404566984e-05).Within(1e-18));
            Assert.That(r.ReferenceErrorProbability, Is.EqualTo(0.00020943429045650053).Within(1e-17));
            Assert.That(r.IsRepeatFiltered, Is.False);
            Assert.That(r.IsInterruptedHomopolymerFiltered, Is.False);
            Assert.That(r.IsOverlap, Is.False);
            Assert.That(r.IsMultiAlleleRejected, Is.False);
        });
    }

    [Test]
    public void SomaticDeletion_UsesDeletionErrorRates()
    {
        var r = Call(Mix(Ref(30), Indel(15)), Ref(40), new(12, 1));

        Assert.Multiple(() =>
        {
            Assert.That((r.SomaticQuality, r.NormalGenotypeSomaticQuality), Is.EqualTo((59, 59)));
            Assert.That((r.ReferenceRepeatCount, r.IndelRepeatCount), Is.EqualTo((5, 4)));
            Assert.That(r.IndelErrorProbability, Is.EqualTo(9.502401684391426e-05).Within(1e-17));
            Assert.That(r.ReferenceErrorProbability, Is.EqualTo(7.414642510528147e-06).Within(1e-18));
        });
    }

    [TestCase(20, 20, 20, 20)] // germline heterozygous
    [TestCase(0, 30, 0, 30)]   // germline homozygous
    [TestCase(34, 6, 34, 6)]   // shared low-frequency noise allele
    [TestCase(30, 0, 30, 0)]   // no indel support
    public void SharedAlleleFrequency_IsNotSomatic(int tumorRef, int tumorIndel, int normalRef, int normalIndel)
    {
        var r = Call(Mix(Ref(tumorRef), Indel(tumorIndel)), Mix(Ref(normalRef), Indel(normalIndel)));

        Assert.Multiple(() =>
        {
            Assert.That(r.SomaticQuality, Is.EqualTo(0));
            Assert.That(r.NormalGenotypeSomaticQuality, Is.EqualTo(0));
            Assert.That(r.IsSomatic, Is.False);
            Assert.That(r.SomaticGenotype, Is.Null);
        });
    }

    [Test]
    public void LossOfHeterozygosity_IsSomaticWithHeterozygousNormal()
    {
        var r = Call(Indel(40), Mix(Ref(20), Indel(20)));

        Assert.Multiple(() =>
        {
            Assert.That(r.SomaticQuality, Is.EqualTo(42));
            Assert.That(r.NormalGenotype, Is.EqualTo(OncologyAnalyzer.StrelkaNormalGenotype.Heterozygous));
            Assert.That(r.NormalGenotypeSomaticQuality, Is.EqualTo(38));
            Assert.That(r.SomaticGenotype, Is.EqualTo("het->hom"));
            Assert.That(r.IsSomatic, Is.False); // somatic calls need a reference normal
        });
    }

    [Test]
    public void WeakEvidence_IsBelowTheQualityThreshold()
    {
        var r = Call(Mix(Ref(27), Indel(3)), Ref(12));

        Assert.Multiple(() =>
        {
            Assert.That((r.SomaticQuality, r.NormalGenotypeSomaticQuality), Is.EqualTo((15, 15)));
            Assert.That(r.IsSomatic, Is.False);
            var lenient = Call(Mix(Ref(27), Indel(3)), Ref(12),
                options: new() { GenomeSize = 3_000_000_000, MinSomaticQuality = 15 });
            Assert.That(lenient.IsSomatic, Is.True);
        });
    }

    [Test]
    public void Tier2NormalSupport_LowersTheQuality()
    {
        var tumor = Mix(Ref(30), Indel(15));
        var normal = Mix(Ref(30), Indel(1, tier2: true));
        var both = Call(tumor, normal);
        var tier1Only = Call(tumor, normal, options: new() { GenomeSize = 3_000_000_000, UseTier2 = false });

        Assert.Multiple(() =>
        {
            Assert.That((both.SomaticQuality, both.NormalGenotypeSomaticQuality), Is.EqualTo((11, 11)));
            Assert.That((both.SomaticTier, both.NormalGenotypeTier), Is.EqualTo((2, 2)));
            Assert.That((tier1Only.SomaticQuality, tier1Only.NormalGenotypeSomaticQuality), Is.EqualTo((49, 49)));
            Assert.That(tier1Only.SomaticTier, Is.EqualTo(1));
        });
    }

    [Test]
    public void TiersDisagreeingOnNormalGenotype_GiveConflict()
    {
        var r = Call(Mix(Ref(5), Indel(40)), Mix(Ref(6), Indel(2, tier2: true)));

        Assert.Multiple(() =>
        {
            Assert.That(r.SomaticQuality, Is.EqualTo(1));
            Assert.That(r.NormalGenotype, Is.EqualTo(OncologyAnalyzer.StrelkaNormalGenotype.Conflict));
            Assert.That(r.NormalGenotypeSomaticQuality, Is.EqualTo(0));
        });
    }

    [Test]
    public void ThirdAllele_RejectsTheLocus()
    {
        var r = Call(Mix(Ref(10), Indel(10), Other(10, InsertAa)), Ref(20));

        Assert.Multiple(() =>
        {
            Assert.That(r.IsMultiAlleleRejected, Is.True);
            Assert.That(r.SomaticQuality, Is.EqualTo(0));
            Assert.That(r.SomaticProbability, Is.EqualTo(0.0));
        });
    }

    [Test]
    public void TwoNonReferenceAlleles_AreFlaggedAsOverlap()
    {
        var r = Call(Mix(Indel(20), Other(20, InsertAa)), Other(30, InsertAa));

        Assert.Multiple(() =>
        {
            Assert.That((r.SomaticQuality, r.NormalGenotypeSomaticQuality), Is.EqualTo((63, 63)));
            Assert.That(r.IsOverlap, Is.True);
            Assert.That(r.IsMultiAlleleRejected, Is.False);
            Assert.That(r.NormalGenotype, Is.EqualTo(OncologyAnalyzer.StrelkaNormalGenotype.Reference));
        });
    }

    [Test]
    public void LongHomopolymer_RaisesErrorRatesAndTripsRepeatFilter()
    {
        var r = Call(Mix(Ref(20), Indel(30)), Ref(60), reference: "GATCGTACGGCTAAAAAAAAATGCCGTAGCTAGCAT");

        Assert.Multiple(() =>
        {
            Assert.That((r.SomaticQuality, r.NormalGenotypeSomaticQuality), Is.EqualTo((144, 107)));
            Assert.That((r.ReferenceRepeatCount, r.IndelRepeatCount), Is.EqualTo((9, 10)));
            Assert.That(r.IndelErrorProbability, Is.EqualTo(0.0015766775615834172).Within(1e-15));
            Assert.That(r.ReferenceErrorProbability, Is.EqualTo(0.005205359037087409).Within(1e-15));
            Assert.That(r.IsRepeatFiltered, Is.True);
            Assert.That(r.IsSomatic, Is.True);
        });
    }

    [Test]
    public void InterruptedHomopolymer_IsReportedAndFiltered()
    {
        var r = Call(Mix(Ref(20), Indel(30)), Ref(60), new(12, 1), "GATCGTACGGCTAAAAAAAGAAAAAAAATGCCG");

        Assert.Multiple(() =>
        {
            Assert.That((r.SomaticQuality, r.NormalGenotypeSomaticQuality), Is.EqualTo((145, 106)));
            Assert.That(r.ReferenceRepeatCount, Is.EqualTo(7));
            Assert.That(r.InterruptedHomopolymerLength, Is.EqualTo(15));
            Assert.That(r.IsInterruptedHomopolymerFiltered, Is.True);
            Assert.That(r.IsRepeatFiltered, Is.False);
        });
    }

    [Test]
    public void DinucleotideAndTrinucleotideRepeatsAreNotHomopolymers()
    {
        var r = Call(Mix(Ref(25), Indel(15)), Ref(35), new(12, 3), "GATCGTACGGCTCAGCAGCAGCAGTTGCATGCA");

        Assert.Multiple(() =>
        {
            Assert.That(r.RepeatUnit, Is.EqualTo("CAG"));
            Assert.That((r.ReferenceRepeatCount, r.IndelRepeatCount), Is.EqualTo((4, 3)));
            Assert.That((r.SomaticQuality, r.NormalGenotypeSomaticQuality), Is.EqualTo((59, 59)));
            Assert.That(r.IndelErrorProbability, Is.EqualTo(3.0005654982900865e-06).Within(1e-19));
            Assert.That(r.ReferenceErrorProbability, Is.EqualTo(5.04154444969096e-07).Within(1e-20));
        });
    }

    [Test]
    public void ComplexAndBreakpointAlleles_UseTheMaximumLengthOneErrorRate()
    {
        var complex = Call(Mix(Ref(30), Indel(15)), Ref(40), new(12, 1, "GG"));
        var breakpoint = Call(Mix(Ref(30), Indel(15)), Ref(40),
            new(12, 0, "", OncologyAnalyzer.StrelkaBreakpoint.Left));

        Assert.Multiple(() =>
        {
            foreach (var r in new[] { complex, breakpoint })
            {
                Assert.That((r.SomaticQuality, r.NormalGenotypeSomaticQuality), Is.EqualTo((59, 59)));
                Assert.That(r.RepeatUnit, Is.Null);
                Assert.That(r.IndelErrorProbability, Is.EqualTo(3.0005654982900865e-06).Within(1e-19));
                Assert.That(r.ReferenceErrorProbability, Is.EqualTo(r.IndelErrorProbability));
            }
        });
    }

    [Test]
    public void InvalidInput_Throws()
    {
        var options = new OncologyAnalyzer.StrelkaIndelModelOptions { GenomeSize = 3_000_000_000 };
        var reads = Ref(1);

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.CallStrelkaSomaticIndel(null!, options));
            Assert.Throws<ArgumentNullException>(() => Call(null!, reads));
            Assert.Throws<ArgumentOutOfRangeException>(() => Call(reads, reads, new(100, 1)));
            Assert.Throws<ArgumentException>(() => Call(reads, reads, new(12, 0)));
            Assert.Throws<ArgumentException>(() => Call(reads, reads, new(12, 0, "N")));
            Assert.Throws<ArgumentException>(() => Call(Other(1, InsertA), reads));
            Assert.Throws<ArgumentException>(() => Call(Other(1, new(12, 0, "a")), reads));
            Assert.Throws<ArgumentOutOfRangeException>(() => Call(Reads(1, 0.5, -1, false), reads));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => Call(reads, reads, options: new() { GenomeSize = 0 }));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => Call(reads, reads, options: options with { Heterozygosity = 0.4 }));
        });
    }
}
