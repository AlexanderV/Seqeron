namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// Tests for ChromosomeAnalyzer telomere analysis methods.
/// Test Unit: CHROM-TELO-001
/// 
/// Sources:
/// - Wikipedia (Telomere): https://en.wikipedia.org/wiki/Telomere
/// - Meyne et al. (1989): Conservation of human telomere sequence (TTAGGG)n among vertebrates
/// - Cawthon (2002): Telomere measurement by quantitative PCR (T/S ratio method)
/// </summary>
[TestFixture]
[Category("Chromosome")]
[Category("Telomere")]
public class ChromosomeAnalyzer_Telomere_Tests
{
    #region Constants

    private const string VertebrateTelomereRepeat = "TTAGGG";
    private const string VertebrateTelomereRC = "CCCTAA"; // Reverse complement at 5' end
    private const int RepeatLength = 6;

    #endregion

    #region AnalyzeTelomeres - 3' End Detection

    /// <summary>
    /// Validates that TTAGGG repeats at the 3' end are correctly detected.
    /// Source: Wikipedia - Telomere sequences table (TTAGGG for vertebrates)
    /// </summary>
    [Test]
    public void AnalyzeTelomeres_With3PrimeTelomere_DetectsCorrectly()
    {
        // Arrange: 200 TTAGGG repeats = 1200 bp telomere at 3' end
        const int repeatCount = 200;
        string telomereRepeats = string.Concat(Enumerable.Repeat(VertebrateTelomereRepeat, repeatCount));
        string sequence = new string('A', 1000) + telomereRepeats;
        int expectedLength = repeatCount * RepeatLength;

        // Act
        var result = ChromosomeAnalyzer.AnalyzeTelomeres(
            "chr1", sequence, minTelomereLength: 100);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(result.Has3PrimeTelomere, Is.True, "Should detect 3' telomere");
            Assert.That(result.TelomereLength3Prime, Is.EqualTo(expectedLength),
                "Length should exactly match repeat count × repeat length");
            Assert.That(result.RepeatPurity3Prime, Is.EqualTo(1.0),
                "Perfect repeats must have purity = 1.0");
            Assert.That(result.Chromosome, Is.EqualTo("chr1"),
                "Chromosome name should be preserved");
        });
    }

    /// <summary>
    /// Validates that telomere length matches the number of repeat units.
    /// Source: Algorithm definition - length = repeats × 6
    /// </summary>
    [Test]
    public void AnalyzeTelomeres_3Prime_LengthMatchesRepeatCount()
    {
        // Arrange: Exact number of repeats for predictable length
        const int repeatCount = 100;
        string telomereRepeats = string.Concat(Enumerable.Repeat(VertebrateTelomereRepeat, repeatCount));
        string sequence = new string('A', 1000) + telomereRepeats;
        int expectedLength = repeatCount * RepeatLength;

        // Act
        var result = ChromosomeAnalyzer.AnalyzeTelomeres(
            "chr1", sequence, minTelomereLength: 100);

        // Assert: Perfect repeats give exact length
        Assert.That(result.TelomereLength3Prime, Is.EqualTo(expectedLength),
            $"Length should be exactly {expectedLength}");
    }

    #endregion

    #region AnalyzeTelomeres - 5' End Detection

    /// <summary>
    /// Validates that CCCTAA (reverse complement) repeats at the 5' end are detected.
    /// Source: Wikipedia - Telomere structure (5' end has RC of telomere repeat)
    /// </summary>
    [Test]
    public void AnalyzeTelomeres_With5PrimeTelomere_DetectsCorrectly()
    {
        // Arrange: CCCTAA repeats at 5' end
        const int repeatCount = 200;
        string telomereRepeats = string.Concat(Enumerable.Repeat(VertebrateTelomereRC, repeatCount));
        string sequence = telomereRepeats + new string('A', 1000);

        // Act
        var result = ChromosomeAnalyzer.AnalyzeTelomeres(
            "chr1", sequence, minTelomereLength: 100);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(result.Has5PrimeTelomere, Is.True, "Should detect 5' telomere");
            Assert.That(result.TelomereLength5Prime, Is.EqualTo(repeatCount * RepeatLength),
                "Length should exactly match repeat count × repeat length");
            Assert.That(result.RepeatPurity5Prime, Is.EqualTo(1.0),
                "Perfect repeats must have purity = 1.0");
        });
    }

    #endregion

    #region AnalyzeTelomeres - Both Ends

    /// <summary>
    /// Validates that telomeres at both ends are detected independently.
    /// Source: Wikipedia - Chromosome structure has telomeres at both ends
    /// </summary>
    [Test]
    public void AnalyzeTelomeres_BothEnds_BothDetectedIndependently()
    {
        // Arrange: Telomeres at both ends
        const int repeatCount = 150;
        string telomere5 = string.Concat(Enumerable.Repeat(VertebrateTelomereRC, repeatCount));
        string telomere3 = string.Concat(Enumerable.Repeat(VertebrateTelomereRepeat, repeatCount));
        string sequence = telomere5 + new string('A', 2000) + telomere3;

        // Act
        var result = ChromosomeAnalyzer.AnalyzeTelomeres(
            "chr1", sequence, minTelomereLength: 100);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(result.Has5PrimeTelomere, Is.True, "Should detect 5' telomere");
            Assert.That(result.Has3PrimeTelomere, Is.True, "Should detect 3' telomere");
            Assert.That(result.TelomereLength5Prime, Is.EqualTo(repeatCount * RepeatLength),
                "5' length should exactly match repeat count × repeat length");
            Assert.That(result.TelomereLength3Prime, Is.EqualTo(repeatCount * RepeatLength),
                "3' length should exactly match repeat count × repeat length");
        });
    }

    #endregion

    #region AnalyzeTelomeres - Edge Cases

    /// <summary>
    /// Validates handling of empty sequence.
    /// Source: Edge case - empty input should not crash
    /// </summary>
    [Test]
    public void AnalyzeTelomeres_EmptySequence_ReturnsNoTelomere()
    {
        // Act
        var result = ChromosomeAnalyzer.AnalyzeTelomeres("chr1", "");

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(result.Has5PrimeTelomere, Is.False);
            Assert.That(result.Has3PrimeTelomere, Is.False);
            Assert.That(result.TelomereLength5Prime, Is.EqualTo(0));
            Assert.That(result.TelomereLength3Prime, Is.EqualTo(0));
            Assert.That(result.IsCriticallyShort, Is.False,
                "No tract is measured, as in a sequence without repeats");
        });
    }

    /// <summary>
    /// Validates handling of sequence without telomeric repeats.
    /// Source: Edge case - random sequence
    /// </summary>
    [Test]
    public void AnalyzeTelomeres_NoRepeats_ReturnsNoTelomere()
    {
        // Arrange: Random non-telomeric sequence
        string sequence = new string('A', 1000);

        // Act
        var result = ChromosomeAnalyzer.AnalyzeTelomeres(
            "chr1", sequence, minTelomereLength: 500);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(result.Has5PrimeTelomere, Is.False);
            Assert.That(result.Has3PrimeTelomere, Is.False);
            Assert.That(result.TelomereLength5Prime, Is.EqualTo(0),
                "Non-telomeric sequence must have 0 length at 5' end");
            Assert.That(result.TelomereLength3Prime, Is.EqualTo(0),
                "Non-telomeric sequence must have 0 length at 3' end");
        });
    }

    /// <summary>
    /// Validates that telomere below minimum threshold is not reported as present.
    /// Source: API contract - minTelomereLength parameter
    /// </summary>
    [Test]
    [Description("The default threshold is the 300 bp of teloscope --min-block-length")]
    public void AnalyzeTelomeres_DefaultThreshold_Is300()
    {
        var atThreshold = ChromosomeAnalyzer.AnalyzeTelomeres("c", string.Concat(Enumerable.Repeat("TTAGGG", 50)));
        var below = ChromosomeAnalyzer.AnalyzeTelomeres("c", string.Concat(Enumerable.Repeat("TTAGGG", 50))[1..]);

        Assert.Multiple(() =>
        {
            Assert.That((atThreshold.TelomereLength3Prime, atThreshold.Has3PrimeTelomere), Is.EqualTo((300, true)));
            Assert.That((below.TelomereLength3Prime, below.Has3PrimeTelomere), Is.EqualTo((299, false)));
        });
    }

    [Test]
    public void AnalyzeTelomeres_BelowMinThreshold_HasTelomereFalse()
    {
        // Arrange: 50 repeats = 300 bp, threshold = 500 bp
        const int repeatCount = 50;
        string telomereRepeats = string.Concat(Enumerable.Repeat(VertebrateTelomereRepeat, repeatCount));
        string sequence = new string('A', 1000) + telomereRepeats;

        // Act
        var result = ChromosomeAnalyzer.AnalyzeTelomeres(
            "chr1", sequence, minTelomereLength: 500);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(result.Has3PrimeTelomere, Is.False,
                "Telomere below threshold should report false");
            Assert.That(result.TelomereLength3Prime, Is.GreaterThan(0),
                "But length should still be measured");
            Assert.That(result.IsCriticallyShort, Is.True,
                "300 bp is shorter than the critical 3000 bp");
        });
    }

    /// <summary>
    /// Validates that very short sequence is handled gracefully.
    /// Source: Edge case - robustness
    /// </summary>
    [Test]
    public void AnalyzeTelomeres_VeryShortSequence_HandledGracefully()
    {
        // Arrange: Sequence shorter than repeat length
        string sequence = "ATG";

        // Act
        var result = ChromosomeAnalyzer.AnalyzeTelomeres("chr1", sequence);

        // Assert: Should not throw, should return empty result
        Assert.Multiple(() =>
        {
            Assert.That(result.Has5PrimeTelomere, Is.False);
            Assert.That(result.Has3PrimeTelomere, Is.False);
        });
    }

    #endregion

    #region AnalyzeTelomeres - Critical Length

    /// <summary>
    /// Validates critically short telomere detection.
    /// Source: Wikipedia - Critical telomere length ~3000 bp triggers senescence
    /// </summary>
    [Test]
    public void AnalyzeTelomeres_CriticallyShort_FlaggedCorrectly()
    {
        // Arrange: 100 repeats = 600 bp, critical threshold = 1000 bp
        const int repeatCount = 100;
        string telomereRepeats = string.Concat(Enumerable.Repeat(VertebrateTelomereRepeat, repeatCount));
        string sequence = new string('A', 1000) + telomereRepeats;

        // Act
        var result = ChromosomeAnalyzer.AnalyzeTelomeres(
            "chr1", sequence, minTelomereLength: 100, criticalLength: 1000);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(result.Has3PrimeTelomere, Is.True);
            Assert.That(result.IsCriticallyShort, Is.True,
                "Telomere below critical threshold should be flagged");
        });
    }

    /// <summary>
    /// Validates that long telomere is not marked as critically short.
    /// Source: Inverse of critical length test
    /// </summary>
    [Test]
    public void AnalyzeTelomeres_LongTelomere_NotCriticallyShort()
    {
        // Arrange: 500 repeats = 3000 bp, critical threshold = 2000 bp
        const int repeatCount = 500;
        string telomereRepeats = string.Concat(Enumerable.Repeat(VertebrateTelomereRepeat, repeatCount));
        string sequence = new string('A', 1000) + telomereRepeats;

        // Act
        var result = ChromosomeAnalyzer.AnalyzeTelomeres(
            "chr1", sequence, minTelomereLength: 100, criticalLength: 2000);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(result.Has3PrimeTelomere, Is.True);
            Assert.That(result.IsCriticallyShort, Is.False,
                "Long telomere should not be critically short");
        });
    }

    #endregion

    #region AnalyzeTelomeres - Case Sensitivity

    /// <summary>
    /// Validates that lowercase sequence is handled correctly.
    /// Source: Robustness requirement
    /// </summary>
    [Test]
    public void AnalyzeTelomeres_LowercaseSequence_DetectedCorrectly()
    {
        // Arrange: Lowercase telomere repeats
        const int repeatCount = 200;
        string telomereRepeats = string.Concat(Enumerable.Repeat("ttaggg", repeatCount));
        string sequence = new string('a', 1000) + telomereRepeats;

        // Act
        var result = ChromosomeAnalyzer.AnalyzeTelomeres(
            "chr1", sequence, minTelomereLength: 100);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(result.Has3PrimeTelomere, Is.True,
                "Should detect lowercase telomere repeats");
            Assert.That(result.TelomereLength3Prime, Is.EqualTo(repeatCount * RepeatLength),
                "Length must match uppercase result exactly");
            Assert.That(result.RepeatPurity3Prime, Is.EqualTo(1.0),
                "Purity must be 1.0 for perfect repeats regardless of case");
        });
    }

    /// <summary>
    /// Validates that mixed case sequence works.
    /// Source: Robustness requirement
    /// </summary>
    [Test]
    public void AnalyzeTelomeres_MixedCase_DetectedCorrectly()
    {
        // Arrange: Mixed case repeats
        const int repeatCount = 200;
        string telomereRepeats = string.Concat(Enumerable.Repeat("TtAgGg", repeatCount));
        string sequence = new string('A', 1000) + telomereRepeats;

        // Act
        var result = ChromosomeAnalyzer.AnalyzeTelomeres(
            "chr1", sequence, minTelomereLength: 100);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(result.Has3PrimeTelomere, Is.True,
                "Should detect mixed-case telomere repeats");
            Assert.That(result.TelomereLength3Prime, Is.EqualTo(repeatCount * RepeatLength),
                "Length must match canonical case exactly");
            Assert.That(result.RepeatPurity3Prime, Is.EqualTo(1.0),
                "Purity must be 1.0 for perfect repeats regardless of case");
        });
    }

    #endregion

    #region AnalyzeTelomeres - Custom Repeat

    /// <summary>
    /// Validates detection with non-default repeat (Arabidopsis).
    /// Source: Wikipedia - Species variation table (TTTAGGG for Arabidopsis)
    /// </summary>
    [Test]
    public void AnalyzeTelomeres_CustomRepeat_Detected()
    {
        // Arrange: Arabidopsis repeat TTTAGGG (7 bp)
        const string arabidopsisRepeat = "TTTAGGG";
        const int repeatCount = 150;
        string telomereRepeats = string.Concat(Enumerable.Repeat(arabidopsisRepeat, repeatCount));
        string sequence = new string('A', 1000) + telomereRepeats;

        // Act
        var result = ChromosomeAnalyzer.AnalyzeTelomeres(
            "chr1", sequence, telomereRepeat: arabidopsisRepeat, minTelomereLength: 100);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(result.Has3PrimeTelomere, Is.True,
                "Should detect custom Arabidopsis repeat");
            Assert.That(result.TelomereLength3Prime, Is.EqualTo(repeatCount * arabidopsisRepeat.Length),
                "Length should be repeatCount × 7 for Arabidopsis repeat");
            Assert.That(result.RepeatPurity3Prime, Is.EqualTo(1.0),
                "Perfect repeats must have purity = 1.0");
        });
    }

    #endregion

    #region AnalyzeTelomeres - Invariants

    /// <summary>
    /// Property-based test for telomere result invariants.
    /// Source: Algorithm definition
    /// </summary>
    [Test]
    [TestCase(0, Description = "Zero repeats")]
    [TestCase(10, Description = "Few repeats")]
    [TestCase(100, Description = "Normal repeats")]
    [TestCase(500, Description = "Many repeats")]
    public void AnalyzeTelomeres_ResultInvariants_AlwaysHold(int repeatCount)
    {
        // Arrange
        string telomereRepeats = repeatCount > 0
            ? string.Concat(Enumerable.Repeat(VertebrateTelomereRepeat, repeatCount))
            : "";
        string sequence = new string('A', 1000) + telomereRepeats;

        // Act
        var result = ChromosomeAnalyzer.AnalyzeTelomeres("chr1", sequence, minTelomereLength: 100);

        // Assert invariants
        Assert.Multiple(() =>
        {
            // Length non-negative
            Assert.That(result.TelomereLength5Prime, Is.GreaterThanOrEqualTo(0),
                "5' length must be non-negative");
            Assert.That(result.TelomereLength3Prime, Is.GreaterThanOrEqualTo(0),
                "3' length must be non-negative");

            // Purity in valid range
            Assert.That(result.RepeatPurity5Prime, Is.InRange(0.0, 1.0),
                "5' purity must be in [0, 1]");
            Assert.That(result.RepeatPurity3Prime, Is.InRange(0.0, 1.0),
                "3' purity must be in [0, 1]");

            // HasTelomere consistency with length (both ends)
            if (result.Has5PrimeTelomere)
            {
                Assert.That(result.TelomereLength5Prime, Is.GreaterThanOrEqualTo(100),
                    "Has5Prime implies length >= minTelomereLength");
            }
            if (result.Has3PrimeTelomere)
            {
                Assert.That(result.TelomereLength3Prime, Is.GreaterThanOrEqualTo(100),
                    "Has3Prime implies length >= minTelomereLength");
            }
        });
    }

    #endregion

    #region EstimateTelomereLengthFromTSRatio

    /// <summary>
    /// Validates T/S ratio = 1.0 returns reference length.
    /// Source: Cawthon (2002) - T/S ratio is proportional to telomere length
    /// </summary>
    [Test]
    public void EstimateTelomereLengthFromTSRatio_Ratio1_ReturnsReferenceLength()
    {
        // Act
        double length = ChromosomeAnalyzer.EstimateTelomereLengthFromTSRatio(
            tsRatio: 1.0, referenceRatio: 1.0, referenceLength: 7000);

        // Assert
        Assert.That(length, Is.EqualTo(7000).Within(0.001));
    }

    /// <summary>
    /// Validates zero T/S ratio returns zero length.
    /// Source: Edge case - mathematical boundary
    /// </summary>
    [Test]
    public void EstimateTelomereLengthFromTSRatio_ZeroRatio_ReturnsZero()
    {
        // Act
        double length = ChromosomeAnalyzer.EstimateTelomereLengthFromTSRatio(
            tsRatio: 0.0, referenceRatio: 1.0, referenceLength: 7000);

        // Assert
        Assert.That(length, Is.EqualTo(0).Within(0.001));
    }

    /// <summary>
    /// Validates T/S ratio formula: length = refLen × (tsRatio / refRatio).
    /// Source: Cawthon (2002)
    /// </summary>
    [Test]
    [TestCase(1.5, 1.0, 7000, 10500)]
    [TestCase(0.5, 1.0, 7000, 3500)]
    [TestCase(2.0, 1.0, 7000, 14000)]
    [TestCase(1.0, 2.0, 7000, 3500)]
    [TestCase(3.0, 1.5, 6000, 12000)]
    public void EstimateTelomereLengthFromTSRatio_LinearProportionality(
        double tsRatio, double refRatio, double refLength, double expected)
    {
        // Act
        double length = ChromosomeAnalyzer.EstimateTelomereLengthFromTSRatio(
            tsRatio, refRatio, refLength);

        // Assert
        Assert.That(length, Is.EqualTo(expected).Within(0.001),
            $"Formula: {refLength} × ({tsRatio} / {refRatio}) = {expected}");
    }

    /// <summary>
    /// Property-based test for T/S ratio invariants.
    /// Source: Algorithm definition
    /// </summary>
    [Test]
    [TestCase(0.1)]
    [TestCase(0.5)]
    [TestCase(1.0)]
    [TestCase(2.0)]
    [TestCase(5.0)]
    public void EstimateTelomereLengthFromTSRatio_ResultNonNegative(double tsRatio)
    {
        // Act
        double length = ChromosomeAnalyzer.EstimateTelomereLengthFromTSRatio(
            tsRatio, referenceRatio: 1.0, referenceLength: 7000);

        // Assert
        Assert.That(length, Is.GreaterThanOrEqualTo(0),
            "Estimated length must be non-negative");
    }

    #endregion

    #region T/S validation and linear calibration

    [TestCase(double.NaN, 1, 7000)]
    [TestCase(-0.1, 1, 7000)]
    [TestCase(double.PositiveInfinity, 1, 7000)]
    [TestCase(1, 0, 7000)]
    [TestCase(1, double.NaN, 7000)]
    [TestCase(1, 1, 0)]
    [TestCase(1, 1, double.PositiveInfinity)]
    public void EstimateTelomereLengthFromTSRatio_InvalidInput_Throws(double tsRatio, double referenceRatio, double referenceLength)
    {
        Assert.Throws<ArgumentOutOfRangeException>(
            () => ChromosomeAnalyzer.EstimateTelomereLengthFromTSRatio(tsRatio, referenceRatio, referenceLength));
    }

    // NHANES 1999-2002, documentation of TELO_A: bp = 3,274 + 2,413 * (T/S).
    [TestCase(0, 3274)]
    [TestCase(1, 5687)]
    [TestCase(1.5, 6893.5)]
    public void EstimateTelomereLengthFromCalibration_NhanesFormula(double tsRatio, double expected)
    {
        Assert.That(ChromosomeAnalyzer.EstimateTelomereLengthFromCalibration(tsRatio, slope: 2413, intercept: 3274),
            Is.EqualTo(expected).Within(1e-9));
    }

    [TestCase(-1, 2413, 3274)]
    [TestCase(double.NaN, 2413, 3274)]
    [TestCase(1, 0, 3274)]
    [TestCase(1, 2413, double.NaN)]
    public void EstimateTelomereLengthFromCalibration_InvalidInput_Throws(double tsRatio, double slope, double intercept)
    {
        Assert.Throws<ArgumentOutOfRangeException>(
            () => ChromosomeAnalyzer.EstimateTelomereLengthFromCalibration(tsRatio, slope, intercept));
    }

    #endregion

    #region AnalyzeTelomeres - Divergent Repeats / seqtk telo reference values

    // Reference implementation: seqtk 1.5-r133 `stk_telo` (H. Li, https://github.com/lh3/seqtk,
    // raw seqtk.c compiled locally). Lengths below are the seqtk outputs of
    // `seqtk telo -s 1 [-m CCCTAAA]` (defaults -p 1 -d 2000); purities are hits / scored positions
    // derived from `seqtk telo -P` (max score S over c scored positions ⇒ hits = (S + c) / 2).

    /// <summary>
    /// Sporadically divergent tract: every 10th unit is TTAGGA (units 0,10,...,190).
    /// seqtk telo: 3' tract [1006, 2200) ⇒ length 1194; -P max score 961 over 1189 scored
    /// positions ⇒ hits 1075, purity 1075/1189.
    /// </summary>
    [Test]
    public void AnalyzeTelomeres_DivergentRepeats_LowerPurity()
    {
        string tract = string.Concat(Enumerable.Range(0, 200).Select(j => j % 10 == 0 ? "TTAGGA" : "TTAGGG"));
        string sequence = new string('A', 1000) + tract;

        var result = ChromosomeAnalyzer.AnalyzeTelomeres("chr1", sequence, minTelomereLength: 100);

        Assert.Multiple(() =>
        {
            Assert.That(result.Has3PrimeTelomere, Is.True);
            Assert.That(result.TelomereLength3Prime, Is.EqualTo(1194), "seqtk telo: 1006..2200");
            Assert.That(result.RepeatPurity3Prime, Is.EqualTo(1075.0 / 1189.0).Within(1e-12));
            Assert.That(result.RepeatPurity3Prime, Is.LessThan(1.0));
        });
    }

    /// <summary>
    /// A tract made only of a non-motif hexamer (TTAGGA: none of its rotations is a rotation of
    /// TTAGGG) is not telomeric: seqtk telo reports no 3' tract.
    /// </summary>
    [Test]
    public void AnalyzeTelomeres_NonMotifHexamerTract_NotDetected()
    {
        string sequence = new string('A', 1000) + string.Concat(Enumerable.Repeat("TTAGGA", 200));

        var result = ChromosomeAnalyzer.AnalyzeTelomeres("chr1", sequence, minTelomereLength: 1);

        Assert.Multiple(() =>
        {
            Assert.That(result.Has3PrimeTelomere, Is.False);
            Assert.That(result.TelomereLength3Prime, Is.EqualTo(0));
            Assert.That(result.RepeatPurity3Prime, Is.EqualTo(0));
        });
    }

    /// <summary>
    /// F1 regression: a terminal partial repeat unit (real chromosome ends are not phase-aligned to
    /// the motif) previously made the phase-anchored scan return 0. seqtk telo (motif rotations):
    /// A×1000+(TTAGGG)×200+"TTAG" ⇒ 3' tract 1000..2204 (length 1204);
    /// "AA"+(CCCTAA)×200+A×1000 ⇒ 5' tract 0..1202 (length 1202).
    /// </summary>
    [Test]
    public void AnalyzeTelomeres_TerminalPartialRepeat_MatchesSeqtkTelo()
    {
        string seq3 = new string('A', 1000) + string.Concat(Enumerable.Repeat(VertebrateTelomereRepeat, 200)) + "TTAG";
        string seq5 = "AA" + string.Concat(Enumerable.Repeat(VertebrateTelomereRC, 200)) + new string('A', 1000);

        var r3 = ChromosomeAnalyzer.AnalyzeTelomeres("chr1", seq3);
        var r5 = ChromosomeAnalyzer.AnalyzeTelomeres("chr1", seq5);

        Assert.Multiple(() =>
        {
            Assert.That(r3.TelomereLength3Prime, Is.EqualTo(1204));
            Assert.That(r3.Has3PrimeTelomere, Is.True);
            Assert.That(r3.RepeatPurity3Prime, Is.EqualTo(1.0));
            Assert.That(r5.TelomereLength5Prime, Is.EqualTo(1202));
            Assert.That(r5.Has5PrimeTelomere, Is.True);
            Assert.That(r5.RepeatPurity5Prime, Is.EqualTo(1.0));
        });
    }

    /// <summary>
    /// An ambiguous base resets the k-mer (seqtk: `else l = 0, x = 0`) but the X-drop scan continues
    /// across it: A×1000+(TTAGGG)×100+"N"+(TTAGGG)×100 ⇒ seqtk telo 3' tract 1000..2201 (length 1201),
    /// max score 1184 over 1196 scored positions ⇒ purity 1190/1196.
    /// </summary>
    [Test]
    public void AnalyzeTelomeres_AmbiguousBaseInsideTract_MatchesSeqtkTelo()
    {
        string half = string.Concat(Enumerable.Repeat(VertebrateTelomereRepeat, 100));
        string sequence = new string('A', 1000) + half + "N" + half;

        var result = ChromosomeAnalyzer.AnalyzeTelomeres("chr1", sequence);

        Assert.Multiple(() =>
        {
            Assert.That(result.TelomereLength3Prime, Is.EqualTo(1201));
            Assert.That(result.RepeatPurity3Prime, Is.EqualTo(1190.0 / 1196.0).Within(1e-12));
        });
    }

    /// <summary>
    /// seqtk scores 5' positions only from i ≥ k, so the first 5' hit (k-mer ending at i = k−1) is not
    /// scored: a single CCCTAA unit at the 5' end yields no tract, while one TTAGGG unit at the 3' end
    /// yields 6 (seqtk telo -s 1 on "GC"×30 flanks: t3_1 ⇒ 60..66; t5_1 ⇒ no output; t5_2 ⇒ 0..12).
    /// </summary>
    [Test]
    public void AnalyzeTelomeres_SingleUnit_SeqtkScoringOffsets()
    {
        string filler = string.Concat(Enumerable.Repeat("GC", 30));

        var three1 = ChromosomeAnalyzer.AnalyzeTelomeres("chr", filler + VertebrateTelomereRepeat, minTelomereLength: 1);
        var five1 = ChromosomeAnalyzer.AnalyzeTelomeres("chr", VertebrateTelomereRC + filler, minTelomereLength: 1);
        var five2 = ChromosomeAnalyzer.AnalyzeTelomeres("chr", VertebrateTelomereRC + VertebrateTelomereRC + filler, minTelomereLength: 1);

        Assert.Multiple(() =>
        {
            Assert.That(three1.TelomereLength3Prime, Is.EqualTo(6));
            Assert.That(five1.TelomereLength5Prime, Is.EqualTo(0));
            Assert.That(five1.Has5PrimeTelomere, Is.False);
            Assert.That(five2.TelomereLength5Prime, Is.EqualTo(12));
        });
    }

    /// <summary>Motif must be unambiguous A/C/G/T (seqtk asserts 1 ≤ code ≤ 4 for every motif base).</summary>
    [TestCase("")]
    [TestCase("TTAGNG")]
    public void AnalyzeTelomeres_InvalidMotif_Throws(string motif)
    {
        Assert.Throws<ArgumentException>(() => ChromosomeAnalyzer.AnalyzeTelomeres("chr1", "ACGTACGT", motif));
    }

    #endregion

    #region Variant repeats

    // Expected values: tools/review/oracles/B19/telo_interstitial_oracle.py, terminal().
    private static readonly string VariantUnits =
        string.Concat(Enumerable.Repeat("TCAGGG" + "TTAGGG" + "TGAGGG" + "TTGGGG", 5));

    private static readonly string CanonicalUnits = string.Concat(Enumerable.Repeat(VertebrateTelomereRepeat, 20));

    [Test]
    public void AnalyzeTelomeres_ProximalVariantRepeats_CountOnlyWhenRequested()
    {
        string sequence = string.Concat(Enumerable.Repeat("GC", 50)) + VariantUnits + CanonicalUnits;
        string reverse = DnaSequence.GetReverseComplementString(sequence);

        var plain = ChromosomeAnalyzer.AnalyzeTelomeres("c", sequence);
        var three = ChromosomeAnalyzer.AnalyzeTelomeres("c", sequence, variantRepeats: ChromosomeAnalyzer.HumanTelomereVariantRepeats);
        var five = ChromosomeAnalyzer.AnalyzeTelomeres("c", reverse, variantRepeats: ["tcaggg", "TGAGGG", "TTGGGG"]);

        Assert.Multiple(() =>
        {
            Assert.That(plain.TelomereLength3Prime, Is.EqualTo(123));
            Assert.That(three.TelomereLength3Prime, Is.EqualTo(240));
            Assert.That(three.RepeatPurity3Prime, Is.EqualTo(0.9829787234042553).Within(1e-12));
            Assert.That(five.TelomereLength5Prime, Is.EqualTo(240));
            Assert.That(five.RepeatPurity5Prime, Is.EqualTo(0.9829059829059829).Within(1e-12));
        });
    }

    [Test]
    public void AnalyzeTelomeres_InvalidVariantOrMaxDrop_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => ChromosomeAnalyzer.AnalyzeTelomeres("c", "ACGT", variantRepeats: ["TTTAGGG"]));
            Assert.Throws<ArgumentException>(() => ChromosomeAnalyzer.AnalyzeTelomeres("c", "ACGT", variantRepeats: ["TNAGGG"]));
            Assert.Throws<ArgumentException>(() => ChromosomeAnalyzer.AnalyzeTelomeres("c", "ACGT", variantRepeats: [""]));
            Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeAnalyzer.AnalyzeTelomeres("c", "ACGT", maxDrop: -1));
        });
    }

    #endregion

    #region FindInterstitialTelomericRepeats

    // Expected values: tools/review/oracles/B19/telo_interstitial_oracle.py (maximal scoring segments by definition,
    // 400 cases equal; teloscope finds the same intact arrays). Format: start-end strand units hits/k-mers.
    [TestCase("GCGGGTTAGGGTTAGGGTGAGGGTGAGGGTCAGGGTTGGGGTTAGGGTCATGGTCAGGGTTAGAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTATCTCCAGTCGTGCAACTCTAGCGGGGTG"
        + "ACCATTAGTGCGACCGGGTGTTACATCGAGCCTTAGGGTTAGGGTTAGGGTTAGGGTTACTTCGTTGGTGGGGCCGAGTTCCATTGGGTTAGGGTTAGGGTCAGGGTTAGGGTTAGGGTTAGGG"
        + "TTAGGGTTAGGGTTAGGGTTN", true, "2-94 + 7 77/87;154-181 + 4 22/22", TestName = "Interstitial_VariantsAndTelomereAtTheEnd")]
    [TestCase("CCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCTAACCCGAACCCTAACCCTAACCCTAACCCTAACCGTTTAGGGTTAGGGTTAGGGNTAGGGTTAGGGTTAGGGG"
        + "TATTATGCAACCCTAACCCTAACCCTAACCCTAACCCTAGCCCAAGCAGTTCGCACTTGATATAGCGGGCTGCTGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGT"
        + "TAGGGTTAGGGTTAGGGTTAGGGTTAGGGT", false, "87-123 + 5 25/31;132-163 - 4 26/26", TestName = "Interstitial_BothStrandsBetweenTelomeres")]
    [TestCase("GGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTGCCCTAACCCTAACCCTAACCCAAACCCTAACCCTAACCCTAACCCGAACCCATACCCT"
        + "AANCCTAACCCTAACCCTCCCACTGAATTCTCAATG", false, "0-64 + 10 59/59;65-110 - 6 34/40", TestName = "Interstitial_WrongOrientationAtTheEnd")]
    public void FindInterstitialTelomericRepeats_MatchesOracle(string sequence, bool variants, string expected)
    {
        var arrays = ChromosomeAnalyzer.FindInterstitialTelomericRepeats(
            sequence.ToLowerInvariant(), variantRepeats: variants ? ChromosomeAnalyzer.HumanTelomereVariantRepeats : null);

        Assert.That(string.Join(";", arrays.Select(a =>
            $"{a.Start}-{a.End} {a.Strand} {a.RepeatCount} {Math.Round(a.Purity * (a.Length - 5))}/{a.Length - 5}")), Is.EqualTo(expected));
    }

    [Test]
    public void FindInterstitialTelomericRepeats_ReverseComplement_MirrorsArrays()
    {
        string sequence = new string('C', 80) + "TTAGGGTTAGGGTTAGGGTTAGGG" + new string('C', 50) + "CCCTAACCCTAACCCTAACCCTAACCCTAA" + new string('G', 90);

        var forward = ChromosomeAnalyzer.FindInterstitialTelomericRepeats(sequence);
        var reverse = ChromosomeAnalyzer.FindInterstitialTelomericRepeats(DnaSequence.GetReverseComplementString(sequence));

        Assert.Multiple(() =>
        {
            Assert.That(forward.Select(a => (a.Strand, a.RepeatCount)), Is.EqualTo(new[] { ('+', 4), ('-', 5) }));
            Assert.That(reverse.Reverse().Select(a => (sequence.Length - a.End, sequence.Length - a.Start, a.Strand == '+' ? '-' : '+', a.RepeatCount)),
                Is.EqualTo(forward.Select(a => (a.Start, a.End, a.Strand, a.RepeatCount))));
        });
    }

    [Test]
    public void FindInterstitialTelomericRepeats_ThresholdsAndArguments()
    {
        string sequence = new string('C', 60) + "TTAGGGTTAGGGTTAGGG" + new string('C', 60);
        Assert.Multiple(() =>
        {
            Assert.That(ChromosomeAnalyzer.FindInterstitialTelomericRepeats(sequence), Is.Empty, "three units, four needed");
            Assert.That(ChromosomeAnalyzer.FindInterstitialTelomericRepeats(sequence, minRepeats: 3).Single().Length, Is.EqualTo(18));
            Assert.That(ChromosomeAnalyzer.FindInterstitialTelomericRepeats(""), Is.Empty);
            Assert.That(ChromosomeAnalyzer.FindInterstitialTelomericRepeats("TTAGG"), Is.Empty);
            Assert.That(ChromosomeAnalyzer.FindInterstitialTelomericRepeats(CanonicalUnits), Is.Empty, "all telomere");
            Assert.That(ChromosomeAnalyzer.FindInterstitialTelomericRepeats(new string('C', 40) + "ATATATATAT" + new string('C', 40), "AT").Count,
                Is.EqualTo(1), "a unit equal to its reverse complement is reported once");
            Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeAnalyzer.FindInterstitialTelomericRepeats(sequence, minRepeats: 0));
            Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeAnalyzer.FindInterstitialTelomericRepeats(sequence, penalty: 0));
            Assert.Throws<ArgumentException>(() => ChromosomeAnalyzer.FindInterstitialTelomericRepeats(sequence, "TTANGG"));
        });
    }

    #endregion

    #region AnalyzeTelomeres - Long Telomere

    /// <summary>
    /// Validates that very long telomere (>10 kb) is fully measured.
    /// Source: Boundary test - human telomeres can be many kilobases.
    /// </summary>
    [Test]
    public void AnalyzeTelomeres_LongTelomere_FullyMeasured()
    {
        // Arrange: 2000 repeats = 12000 bp (>10 kb), require searchLength > 12000
        const int repeatCount = 2000;
        string telomereRepeats = string.Concat(Enumerable.Repeat(VertebrateTelomereRepeat, repeatCount));
        string sequence = new string('A', 1000) + telomereRepeats;
        int expectedLength = repeatCount * RepeatLength; // 12000

        // Act
        var result = ChromosomeAnalyzer.AnalyzeTelomeres(
            "chr1", sequence, searchLength: 15000, minTelomereLength: 100);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(result.Has3PrimeTelomere, Is.True);
            Assert.That(result.TelomereLength3Prime, Is.EqualTo(expectedLength),
                "Full 12000 bp telomere should be measured");
            Assert.That(result.RepeatPurity3Prime, Is.EqualTo(1.0),
                "Perfect repeats must have purity = 1.0");
        });
    }

    #endregion

    #region AnalyzeTelomeres - SearchLength Limits

    /// <summary>
    /// Validates that searchLength parameter limits the telomere search region.
    /// Source: API contract - only search within searchLength from chromosome ends.
    /// </summary>
    [Test]
    public void AnalyzeTelomeres_SearchLength_LimitsDetection()
    {
        // Arrange: 200 repeats = 1200 bp telomere at 3' end
        const int repeatCount = 200;
        string telomereRepeats = string.Concat(Enumerable.Repeat(VertebrateTelomereRepeat, repeatCount));
        string sequence = new string('A', 1000) + telomereRepeats;
        int fullLength = repeatCount * RepeatLength; // 1200

        // Act with small searchLength (600 bp, all within telomere region)
        var resultLimited = ChromosomeAnalyzer.AnalyzeTelomeres(
            "chr1", sequence, searchLength: 600, minTelomereLength: 100);

        // Act with large searchLength (covers entire telomere + body)
        var resultFull = ChromosomeAnalyzer.AnalyzeTelomeres(
            "chr1", sequence, searchLength: 2500, minTelomereLength: 100);

        // Assert
        Assert.Multiple(() =>
        {
            Assert.That(resultLimited.TelomereLength3Prime, Is.EqualTo(600),
                "Limited search should measure only 600 bp (100 repeats within 600 bp window)");
            Assert.That(resultFull.TelomereLength3Prime, Is.EqualTo(fullLength),
                "Full search should measure entire 1200 bp telomere");
        });
    }

    #endregion

    #region Constants Validation

    /// <summary>
    /// Validates the HumanTelomereRepeat constant is correct.
    /// Source: Wikipedia, Meyne et al. (1989)
    /// </summary>
    [Test]
    public void HumanTelomereRepeat_IsCorrectVertebrate()
    {
        // Assert
        Assert.That(ChromosomeAnalyzer.HumanTelomereRepeat, Is.EqualTo("TTAGGG"),
            "Human telomere repeat should be TTAGGG per Meyne et al. (1989)");
    }

    #endregion
}
