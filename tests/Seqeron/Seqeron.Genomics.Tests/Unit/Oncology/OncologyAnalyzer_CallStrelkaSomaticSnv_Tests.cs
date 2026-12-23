// ONCO-SOMATIC-001 — Strelka somatic SNV model (Saunders et al. 2012, Bioinformatics 28:1811, §2.3).
// Evidence: docs/Evidence/ONCO-SOMATIC-001-Evidence.md
// TestSpec: tests/TestSpecs/ONCO-SOMATIC-001.md
// Expected values come from an independent Python transcription of the model, which agreed with the original
// Strelka C++ strand-grid caller (Illumina/strelka commit f5d2dc0a, 2012) on 3000 random pileups.

using System;
using System.Collections.Generic;
using System.Linq;
using NUnit.Framework;
using Seqeron.Genomics.Oncology;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_CallStrelkaSomaticSnv_Tests
{
    private const double Tolerance = 1e-9;

    // Reference reads followed by alternate reads; strands alternate, starting forward, within each group.
    private static List<OncologyAnalyzer.StrelkaRead> Reads(int refCount, int altCount, int quality = 30, bool strands = true)
    {
        var reads = new List<OncologyAnalyzer.StrelkaRead>();
        for (int i = 0; i < refCount; i++)
        {
            reads.Add(new('A', quality, strands ? i % 2 == 0 : null));
        }

        for (int i = 0; i < altCount; i++)
        {
            reads.Add(new('G', quality, strands ? i % 2 == 0 : null));
        }

        return reads;
    }

    private static OncologyAnalyzer.StrelkaSomaticSnvResult Call(
        (int Ref, int Alt) tumor, (int Ref, int Alt) normal, int quality = 30,
        OncologyAnalyzer.StrelkaSnvModelOptions? options = null)
        => OncologyAnalyzer.CallStrelkaSomaticSnv(
            new OncologyAnalyzer.StrelkaSnvSite(
                'A', Reads(tumor.Ref, tumor.Alt, quality), Reads(normal.Ref, normal.Alt, quality)),
            options);

    [TestCase(75, 25, 100, 0, 88, 88, OncologyAnalyzer.StrelkaNormalGenotype.Reference, true)]
    [TestCase(90, 10, 100, 0, 48, 48, OncologyAnalyzer.StrelkaNormalGenotype.Reference, true)]
    [TestCase(95, 5, 100, 0, 5, 5, OncologyAnalyzer.StrelkaNormalGenotype.Reference, false)]
    [TestCase(70, 30, 58, 2, 16, 16, OncologyAnalyzer.StrelkaNormalGenotype.Reference, true)]
    [TestCase(50, 50, 50, 50, 0, 0, OncologyAnalyzer.StrelkaNormalGenotype.Heterozygous, false)]
    [TestCase(0, 60, 0, 60, 0, 0, OncologyAnalyzer.StrelkaNormalGenotype.Homozygous, false)]
    [TestCase(60, 0, 30, 30, 80, 74, OncologyAnalyzer.StrelkaNormalGenotype.Heterozygous, false)]
    [TestCase(6, 4, 8, 0, 0, 0, OncologyAnalyzer.StrelkaNormalGenotype.Reference, false)]
    [TestCase(50, 0, 50, 0, 0, 0, OncologyAnalyzer.StrelkaNormalGenotype.Reference, false)]
    [TestCase(20, 20, 0, 0, 0, 0, OncologyAnalyzer.StrelkaNormalGenotype.Reference, false)]
    public void CallStrelkaSomaticSnv_DefaultModel_MatchesReferenceQualities(
        int tumorRef, int tumorAlt, int normalRef, int normalAlt,
        int qss, int qssNt, OncologyAnalyzer.StrelkaNormalGenotype genotype, bool somatic)
    {
        var result = Call((tumorRef, tumorAlt), (normalRef, normalAlt));

        Assert.Multiple(() =>
        {
            Assert.That(result.SomaticQuality, Is.EqualTo(qss), "QSS");
            Assert.That(result.NormalGenotypeSomaticQuality, Is.EqualTo(qssNt), "QSS_NT");
            Assert.That(result.NormalGenotype, Is.EqualTo(genotype), "NT");
            Assert.That(result.IsSomatic, Is.EqualTo(somatic));
            Assert.That(result.StrandNoiseModelled, Is.True);
        });
    }

    [Test]
    public void CallStrelkaSomaticSnv_Probabilities_MatchReference()
    {
        var clear = Call((75, 25), (100, 0));
        var weak = Call((95, 5), (100, 0));

        Assert.Multiple(() =>
        {
            Assert.That(clear.SomaticProbability, Is.EqualTo(0.9999999983645012).Within(Tolerance));
            Assert.That(clear.NormalGenotypeProbability, Is.EqualTo(0.9999999999972229).Within(Tolerance));
            Assert.That(weak.SomaticProbability, Is.EqualTo(0.6603870456737804).Within(Tolerance));
        });
    }

    // Alt reads confined to the forward strand are explained by single-strand noise (σ = 0.5): QSS drops from
    // 47 (strand unknown) / 44 (σ = 0) to 6.
    [Test]
    public void CallStrelkaSomaticSnv_StrandBiasedAlt_IsPenalizedOnlyWithStrandInformation()
    {
        List<OncologyAnalyzer.StrelkaRead> Sample(int altCount, bool strands)
        {
            var reads = new List<OncologyAnalyzer.StrelkaRead>();
            reads.AddRange(Enumerable.Repeat(new OncologyAnalyzer.StrelkaRead('A', 30, strands ? true : null), 40));
            reads.AddRange(Enumerable.Repeat(new OncologyAnalyzer.StrelkaRead('A', 30, strands ? false : null), 40));
            reads.AddRange(Enumerable.Repeat(new OncologyAnalyzer.StrelkaRead('G', 30, strands ? true : null), altCount));
            return reads;
        }

        var stranded = new OncologyAnalyzer.StrelkaSnvSite('A', Sample(16, true), Sample(0, true));
        var unstranded = new OncologyAnalyzer.StrelkaSnvSite('A', Sample(16, false), Sample(0, false));

        var biased = OncologyAnalyzer.CallStrelkaSomaticSnv(stranded);
        var unknown = OncologyAnalyzer.CallStrelkaSomaticSnv(unstranded);
        var sigmaZero = OncologyAnalyzer.CallStrelkaSomaticSnv(
            stranded, new OncologyAnalyzer.StrelkaSnvModelOptions { StrandNoiseFraction = 0.0 });

        Assert.Multiple(() =>
        {
            Assert.That(biased.SomaticQuality, Is.EqualTo(6));
            Assert.That(biased.SomaticProbability, Is.EqualTo(0.77107204430868).Within(Tolerance));
            Assert.That(unknown.SomaticQuality, Is.EqualTo(47));
            Assert.That(unknown.StrandNoiseModelled, Is.False);
            Assert.That(sigmaZero.SomaticQuality, Is.EqualTo(44));
        });
    }

    [TestCase(10, 0)]
    [TestCase(20, 37)]
    [TestCase(40, 38)]
    public void CallStrelkaSomaticSnv_QualityFromBaseQuality_MatchesReference(int baseQuality, int qss)
        => Assert.That(Call((30, 10), (40, 0), baseQuality).SomaticQuality, Is.EqualTo(qss));

    [Test]
    public void CallStrelkaSomaticSnv_Options_ChangeTheModelAsReference()
    {
        var noisy = Call((75, 25), (100, 0), options: new() { NoiseRate = 1e-3 });
        var permissivePrior = Call((95, 5), (100, 0), options: new() { SomaticPrior = 1e-4, MinSomaticQuality = 20 });

        Assert.Multiple(() =>
        {
            Assert.That(noisy.SomaticQuality, Is.EqualTo(55));
            Assert.That(permissivePrior.SomaticQuality, Is.EqualTo(23));
            Assert.That(permissivePrior.IsSomatic, Is.True);
        });
    }

    [Test]
    public void CallStrelkaSomaticSnv_TwoTiers_ReportsTheMinimumQuality()
    {
        var result = OncologyAnalyzer.CallStrelkaSomaticSnv(new OncologyAnalyzer.StrelkaSnvSite(
            'A', Reads(45, 15, strands: false), Reads(50, 0, strands: false),
            Reads(50, 12, strands: false), Reads(50, 1, strands: false)));

        Assert.Multiple(() =>
        {
            Assert.That(result.SomaticQuality, Is.EqualTo(12), "min(49, 12)");
            Assert.That(result.NormalGenotypeSomaticQuality, Is.EqualTo(12));
            Assert.That(result.NormalGenotype, Is.EqualTo(OncologyAnalyzer.StrelkaNormalGenotype.Reference));
            Assert.That(result.SomaticProbability, Is.EqualTo(0.9345396406388844).Within(Tolerance));
        });
    }

    [Test]
    public void CallStrelkaSomaticSnv_TiersDisagreeOnNormalGenotype_IsConflict()
    {
        var result = OncologyAnalyzer.CallStrelkaSomaticSnv(new OncologyAnalyzer.StrelkaSnvSite(
            'A', Reads(0, 30, strands: false), Reads(20, 0, strands: false),
            Reads(0, 30, strands: false), Reads(8, 8, strands: false)));

        Assert.Multiple(() =>
        {
            Assert.That(result.SomaticQuality, Is.EqualTo(9), "min(108, 9)");
            Assert.That(result.NormalGenotype, Is.EqualTo(OncologyAnalyzer.StrelkaNormalGenotype.Conflict));
            Assert.That(result.NormalGenotypeSomaticQuality, Is.Zero);
            Assert.That(result.IsSomatic, Is.False);
        });
    }

    [Test]
    public void CallStrelkaSomaticSnv_FromCounts_EqualsUnstrandedReads()
    {
        var variant = new OncologyAnalyzer.VariantObservation("chr1", 100, "A", "G", 25, 100, 0, 100);

        var fromCounts = OncologyAnalyzer.CallStrelkaSomaticSnv(variant, baseQuality: 30);

        Assert.Multiple(() =>
        {
            Assert.That(fromCounts.SomaticQuality, Is.EqualTo(88));
            Assert.That(fromCounts.NormalGenotypeSomaticQuality, Is.EqualTo(88));
            Assert.That(fromCounts.StrandNoiseModelled, Is.False);
            Assert.That(fromCounts.IsSomatic, Is.True);
        });
    }

    [Test]
    public void CallStrelkaSomaticSnv_InvalidInput_Throws()
    {
        var good = Reads(5, 0);
        var variant = new OncologyAnalyzer.VariantObservation("chr1", 1, "A", "G", 1, 2, 0, 2);

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.CallStrelkaSomaticSnv(null!));
            Assert.Throws<ArgumentNullException>(() =>
                OncologyAnalyzer.CallStrelkaSomaticSnv(new('A', null!, good)));
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.CallStrelkaSomaticSnv(new('N', good, good)));
            Assert.Throws<ArgumentException>(() =>
                OncologyAnalyzer.CallStrelkaSomaticSnv(new('A', new[] { new OncologyAnalyzer.StrelkaRead('N', 30) }, good)));
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.CallStrelkaSomaticSnv(new('A', good, good, good)));
            Assert.Throws<ArgumentOutOfRangeException>(() =>
                OncologyAnalyzer.CallStrelkaSomaticSnv(new('A', new[] { new OncologyAnalyzer.StrelkaRead('A', 0) }, good)));
            Assert.Throws<ArgumentOutOfRangeException>(() =>
                OncologyAnalyzer.CallStrelkaSomaticSnv(new('A', good, good), new() { SomaticPrior = 0 }));
            Assert.Throws<ArgumentOutOfRangeException>(() =>
                OncologyAnalyzer.CallStrelkaSomaticSnv(new('A', good, good), new() { NoiseRate = double.NaN }));
            Assert.Throws<ArgumentException>(() =>
                OncologyAnalyzer.CallStrelkaSomaticSnv(variant with { AlternateAllele = "A" }, 30));
            Assert.Throws<ArgumentException>(() =>
                OncologyAnalyzer.CallStrelkaSomaticSnv(variant with { AlternateAllele = "GG" }, 30));
            Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.CallStrelkaSomaticSnv(variant, 0));
        });
    }
}
