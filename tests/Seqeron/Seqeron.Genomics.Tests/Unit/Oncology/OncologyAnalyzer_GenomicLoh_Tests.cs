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
}
