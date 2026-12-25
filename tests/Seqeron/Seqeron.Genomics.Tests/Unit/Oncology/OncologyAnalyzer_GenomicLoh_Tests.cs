using NUnit.Framework;
using Seqeron.Genomics.Oncology;
using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests;

/// <summary>
/// ONCO-LOH-001: LOH classes and arm-level calls (PureCN R/callLOH.R; rows locked from running that file in
/// R 4.3.3) and percent genomic LOH (FoundationOne CDx, FDA P160018/S001 SSED).
/// </summary>
[TestFixture]
public class OncologyAnalyzer_GenomicLoh_Tests
{
    private static AlleleSpecificSegment Seg(string chr, long start, long end, int major, int minor)
        => new(chr, start, end, major, minor);

    [TestCase(1, 1, LohCopyState.HeterozygosityRetained)]
    [TestCase(2, 1, LohCopyState.HeterozygosityRetained)]
    [TestCase(1, 0, LohCopyState.HemizygousLoh)]
    [TestCase(0, 1, LohCopyState.HemizygousLoh)]
    [TestCase(2, 0, LohCopyState.CopyNeutralLoh)]
    [TestCase(3, 0, LohCopyState.AmplifiedLoh)]
    [TestCase(8, 0, LohCopyState.AmplifiedLoh)]
    [TestCase(0, 0, LohCopyState.HomozygousDeletion)]
    public void ClassifyLohSegment_ByTotalAndMinorCopyNumber(int major, int minor, LohCopyState expected)
        => Assert.That(ClassifyLohSegment(Seg("1", 0, 10, major, minor)), Is.EqualTo(expected));

    [Test]
    public void CallLoh_MatchesPureCnCallLohOutput()
    {
        var segments = new[]
        {
            Seg("1", 0, 60_000_000, 1, 1),
            Seg("1", 60_000_000, 90_000_000, 1, 0),
            Seg("1", 90_000_000, 200_000_000, 2, 0),
            Seg("1", 200_000_000, 249_000_000, 4, 0),
            Seg("17", 0, 22_700_000, 2, 0),
            Seg("17", 27_400_000, 83_000_000, 1, 1),
            Seg("13", 20_000_000, 114_000_000, 1, 0),
        };

        var rows = CallLoh(segments)
            .Select(r => (r.Chromosome, r.Start, r.End, r.Arm, r.TotalCopyNumber, r.MinorCopyNumber, r.State, r.IsWholeArm))
            .ToList();

        var p = ChromosomeArm.P;
        var q = ChromosomeArm.Q;
        Assert.That(rows, Is.EqualTo(new[]
        {
            ("1", 0L, 60_000_000L, p, 2L, 1, LohCopyState.HeterozygosityRetained, false),
            ("1", 60_000_000L, 90_000_000L, p, 1L, 0, LohCopyState.HemizygousLoh, false),
            ("1", 90_000_000L, 121_700_000L, p, 2L, 0, LohCopyState.CopyNeutralLoh, false),
            ("1", 125_100_000L, 200_000_000L, q, 2L, 0, LohCopyState.CopyNeutralLoh, false),
            ("1", 200_000_000L, 249_000_000L, q, 4L, 0, LohCopyState.AmplifiedLoh, false),
            ("13", 20_000_000L, 114_000_000L, q, 1L, 0, LohCopyState.HemizygousLoh, true),
            ("17", 0L, 22_700_000L, p, 2L, 0, LohCopyState.CopyNeutralLoh, true),
            ("17", 27_400_000L, 83_000_000L, q, 2L, 1, LohCopyState.HeterozygosityRetained, false),
        }));
    }

    [Test]
    public void CallLoh_ArmFractionRoundsAsR()
    {
        // q arm = 27,400,000..27,400,199 (200 bp); 181/200 = 0.905 -> R round(, 2) = 0.9, not > 0.9.
        var rows = CallLoh(new[]
        {
            Seg("chr17", 27_400_000, 27_400_180, 1, 0),
            Seg("chr17", 27_400_181, 27_400_199, 1, 1),
        });

        Assert.Multiple(() =>
        {
            Assert.That(rows[0].ArmFraction, Is.EqualTo(0.9));
            Assert.That(rows[0].IsWholeArm, Is.False);
        });
    }

    [Test]
    public void CallLoh_MergesEqualStates_ReportsX_DropsOtherContigs()
    {
        var rows = CallLoh(new[]
        {
            Seg("chrX", 0, 30_000_000, 2, 0),
            Seg("chrX", 30_000_000, 58_100_000, 2, 0),
            Seg("chrY", 0, 50_000_000, 1, 0),
            Seg("MT", 0, 16_000, 1, 0),
        });

        Assert.That(rows, Has.Count.EqualTo(1));
        Assert.That((rows[0].Chromosome, rows[0].End, rows[0].IsWholeArm), Is.EqualTo(("chrX", 58_100_000L, true)));
    }

    [Test]
    public void CallLoh_EmptyAndInvalidArguments()
    {
        var none = Array.Empty<AlleleSpecificSegment>();
        Assert.Multiple(() =>
        {
            Assert.That(CallLoh(none), Is.Empty);
            Assert.That(() => CallLoh(null!), NUnit.Framework.Throws.ArgumentNullException);
            Assert.That(() => CallLoh(none, armCutoff: 1.5), NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>());
            Assert.That(() => CallLoh(none, (ReferenceGenome)99), NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>());
        });
    }

    [Test]
    public void CalculateGenomicLoh_ExcludesArmAndChromosomeEventsFromNumeratorAndDenominator()
    {
        var segments = new[]
        {
            Seg("1", 0, 30_000_000, 1, 0),            // focal LOH: 30 Mb
            Seg("1", 30_000_000, 249_000_000, 1, 1),  // 219 Mb
            Seg("2", 0, 10_000_000, 0, 0),            // homozygous deletion: assessed, not LOH
            Seg("2", 10_000_000, 100_000_000, 1, 1),  // 90 Mb
            Seg("17", 0, 22_700_000, 2, 0),           // whole p arm: excluded
            Seg("17", 27_400_000, 83_000_000, 1, 1),  // 55.6 Mb
            Seg("13", 20_000_000, 114_000_000, 1, 0), // whole chromosome: excluded
            Seg("X", 0, 100_000_000, 1, 0),           // not an autosome
        };

        var result = CalculateGenomicLoh(segments);

        Assert.Multiple(() =>
        {
            Assert.That(result.LohLength, Is.EqualTo(30_000_000));
            Assert.That(result.AssessedLength, Is.EqualTo(404_600_000));
            Assert.That(result.Percent, Is.EqualTo(100.0 * 30.0 / 404.6).Within(1e-12));
            Assert.That(result.ExcludedRegions.Select(r => r.Chromosome), Is.EqualTo(new[] { "17", "13" }));
        });
    }

    // q arm of chr17 = 27.4 Mb .. 127.4 Mb (100 Mb): the SSED threshold is inclusive (>= 90%).
    [TestCase(37_400_000L, true)]
    [TestCase(37_400_001L, false)]
    public void CalculateGenomicLoh_NinetyPercentOfArm_IsExcluded(long lohStart, bool excluded)
    {
        var result = CalculateGenomicLoh(new[]
        {
            Seg("17", 0, 22_700_000, 1, 1),
            Seg("17", 27_400_000, lohStart, 1, 1),
            Seg("17", lohStart, 127_400_000, 1, 0),
        });

        Assert.That(result.ExcludedRegions, Has.Count.EqualTo(excluded ? 1 : 0));
        Assert.That(result.LohLength, Is.EqualTo(excluded ? 0 : 127_400_000 - lohStart));
    }

    [Test]
    public void CalculateGenomicLoh_ArmLossSplitByCopyNumber_IsOneExcludedEvent()
    {
        var result = CalculateGenomicLoh(new[]
        {
            Seg("17", 0, 12_000_000, 1, 0),
            Seg("17", 12_000_000, 22_700_000, 3, 0),
            Seg("17", 27_400_000, 83_000_000, 1, 1),
        });

        Assert.Multiple(() =>
        {
            Assert.That(result.Percent, Is.Zero);
            Assert.That(result.ExcludedRegions.Single(), Is.EqualTo(new LohRegion("17", 0, 22_700_000, 22_700_000)));
        });
    }

    [Test]
    public void CalculateGenomicLoh_NothingAssessable_IsUnknown()
    {
        Assert.Multiple(() =>
        {
            Assert.That(CalculateGenomicLoh(Array.Empty<AlleleSpecificSegment>()).Percent, Is.Null);
            Assert.That(CalculateGenomicLoh(new[] { Seg("1", 0, 249_000_000, 1, 0) }).Percent, Is.Null);
            Assert.That(() => CalculateGenomicLoh(null!), NUnit.Framework.Throws.ArgumentNullException);
        });
    }

    // UCSC cytoBand acen bounds (p-arm chromStart, q-arm chromEnd), hg38 and hg19. CallLoh splits a segment that
    // spans the whole chromosome at exactly these two positions.
    private static readonly (string Chromosome, long Start, long End)[] AcenGRCh38 =
    {
        ("1", 121_700_000L, 125_100_000L),
        ("2", 91_800_000L, 96_000_000L),
        ("3", 87_800_000L, 94_000_000L),
        ("4", 48_200_000L, 51_800_000L),
        ("5", 46_100_000L, 51_400_000L),
        ("6", 58_500_000L, 62_600_000L),
        ("7", 58_100_000L, 62_100_000L),
        ("8", 43_200_000L, 47_200_000L),
        ("9", 42_200_000L, 45_500_000L),
        ("10", 38_000_000L, 41_600_000L),
        ("11", 51_000_000L, 55_800_000L),
        ("12", 33_200_000L, 37_800_000L),
        ("13", 16_500_000L, 18_900_000L),
        ("14", 16_100_000L, 18_200_000L),
        ("15", 17_500_000L, 20_500_000L),
        ("16", 35_300_000L, 38_400_000L),
        ("17", 22_700_000L, 27_400_000L),
        ("18", 15_400_000L, 21_500_000L),
        ("19", 24_200_000L, 28_100_000L),
        ("20", 25_700_000L, 30_400_000L),
        ("21", 10_900_000L, 13_000_000L),
        ("22", 13_700_000L, 17_400_000L),
        ("X", 58_100_000L, 63_800_000L),
    };

    private static readonly (string Chromosome, long Start, long End)[] AcenGRCh37 =
    {
        ("1", 121_500_000L, 128_900_000L),
        ("2", 90_500_000L, 96_800_000L),
        ("3", 87_900_000L, 93_900_000L),
        ("4", 48_200_000L, 52_700_000L),
        ("5", 46_100_000L, 50_700_000L),
        ("6", 58_700_000L, 63_300_000L),
        ("7", 58_000_000L, 61_700_000L),
        ("8", 43_100_000L, 48_100_000L),
        ("9", 47_300_000L, 50_700_000L),
        ("10", 38_000_000L, 42_300_000L),
        ("11", 51_600_000L, 55_700_000L),
        ("12", 33_300_000L, 38_200_000L),
        ("13", 16_300_000L, 19_500_000L),
        ("14", 16_100_000L, 19_100_000L),
        ("15", 15_800_000L, 20_700_000L),
        ("16", 34_600_000L, 38_600_000L),
        ("17", 22_200_000L, 25_800_000L),
        ("18", 15_400_000L, 19_000_000L),
        ("19", 24_400_000L, 28_600_000L),
        ("20", 25_600_000L, 29_400_000L),
        ("21", 10_900_000L, 14_300_000L),
        ("22", 12_200_000L, 17_900_000L),
        ("X", 58_100_000L, 63_000_000L),
    };

    [TestCase(ReferenceGenome.GRCh38)]
    [TestCase(ReferenceGenome.GRCh37)]
    public void CallLoh_EveryChromosome_SplitsAtUcscAcenBounds(ReferenceGenome genome)
    {
        var expected = genome == ReferenceGenome.GRCh38 ? AcenGRCh38 : AcenGRCh37;
        var segments = expected.Select(e => new AlleleSpecificSegment(e.Chromosome, 0, 250_000_000L, 1, 1));

        var rows = CallLoh(segments, genome);

        Assert.That(rows.Select(r => (r.Chromosome, r.Arm, r.Start, r.End)), Is.EqualTo(expected.SelectMany(e => new[]
        {
            (e.Chromosome, ChromosomeArm.P, 0L, e.Start),
            (e.Chromosome, ChromosomeArm.Q, e.End, 250_000_000L),
        })));
    }
}
