// TRANS-EXPR-001 — Expression Quantification (TPM, FPKM, Quantile Normalization)
// Evidence: docs/Evidence/TRANS-EXPR-001-Evidence.md
// TestSpec: tests/TestSpecs/TRANS-EXPR-001.md
// Source: Wagner GP, Kin K, Lynch VJ (2012). Theory in Biosciences 131(4):281-285 (TPM);
//         Zhao S, Ye Z, Stanton R (2020). RNA 26(8) (TPM/RPKM formulas);
//         Pimentel H (2014), "What the FPKM?" (FPKM/TPM review);
//         Bolstad BM et al. (2003). Bioinformatics 19(2):185-193 (quantile normalization,
//         worked example via Wikipedia "Quantile normalization").

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
public class TranscriptomeAnalyzer_ExpressionQuantification_Tests
{
    private const double Tol = 1e-9;

    #region CalculateTPM

    // M1 — A(10,2000),B(20,4000),C(30,1000): RPK=(0.005,0.005,0.030), ΣRPK=0.04;
    // TPM = RPK/0.04*1e6 = (125000,125000,750000). Source: Zhao/Ye/Stanton (2020) TPM formula.
    [Test]
    public void CalculateTPM_ThreeGenes_ReturnsExactEvidenceValues()
    {
        var input = new[] { ("A", 10.0, 2000), ("B", 20.0, 4000), ("C", 30.0, 1000) };

        var result = TranscriptomeAnalyzer.CalculateTPM(input).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(result[0].TPM, Is.EqualTo(125000.0).Within(Tol),
                "TPM_A = (10/2000)/0.04*1e6 = 125000 per TPM formula (Zhao/Ye/Stanton 2020).");
            Assert.That(result[1].TPM, Is.EqualTo(125000.0).Within(Tol),
                "TPM_B = (20/4000)/0.04*1e6 = 125000 (same RPK 0.005 as A).");
            Assert.That(result[2].TPM, Is.EqualTo(750000.0).Within(Tol),
                "TPM_C = (30/1000)/0.04*1e6 = 750000.");
        });
    }

    // M2 — INV-01: TPM of a non-degenerate sample sums to 10^6. Source: Wagner 2012; Zhao/Ye/Stanton 2020.
    [Test]
    public void CalculateTPM_NonDegenerateSample_SumsToOneMillion()
    {
        var input = new[] { ("A", 10.0, 2000), ("B", 20.0, 4000), ("C", 30.0, 1000) };

        double sum = TranscriptomeAnalyzer.CalculateTPM(input).Sum(g => g.TPM);

        Assert.That(sum, Is.EqualTo(1_000_000.0).Within(1e-6),
            "INV-01: TPM normalizes by Σ(X/l) then scales by 1e6, so a sample sums to exactly 1,000,000 (Wagner 2012).");
    }

    // M3 — INV-02: equal reads-per-kilobase ⇒ equal TPM. Source: Zhao/Ye/Stanton 2020 (TPM monotone in X/l).
    [Test]
    public void CalculateTPM_EqualRatePerKilobase_ProducesEqualTPM()
    {
        // A: 10/2000 = 0.005 ; B: 20/4000 = 0.005 (identical rate).
        var input = new[] { ("A", 10.0, 2000), ("B", 20.0, 4000) };

        var result = TranscriptomeAnalyzer.CalculateTPM(input).ToList();

        Assert.Multiple(() =>
        {
            // Two genes, both RPK 0.005, ΣRPK = 0.01 ⇒ each TPM = 0.005/0.01*1e6 = 500000.
            Assert.That(result[0].TPM, Is.EqualTo(500000.0).Within(Tol),
                "INV-02: TPM_A = (10/2000)/0.01*1e6 = 500000 (Zhao/Ye/Stanton 2020 TPM formula).");
            Assert.That(result[1].TPM, Is.EqualTo(500000.0).Within(Tol),
                "INV-02: TPM_B = (20/4000)/0.01*1e6 = 500000; equal rate ⇒ equal (and exact) TPM.");
        });
    }

    // M4b — CalculateTPM also populates each gene's FPKM field using the sample's total raw count as N.
    // For A(10,2000),B(20,4000),C(30,1000): N=60. FPKM = X*1e9/(l*N):
    //   A = 10*1e9/(2000*60) = 1e10/120000 = 83333.333… ; B = 20*1e9/(4000*60) = same = 83333.333… ;
    //   C = 30*1e9/(1000*60) = 3e10/60000 = 500000. Source: Zhao/Ye/Stanton (2020) RPKM formula.
    [Test]
    public void CalculateTPM_PopulatesFpkmField_UsingTotalCountAsDepth()
    {
        var input = new[] { ("A", 10.0, 2000), ("B", 20.0, 4000), ("C", 30.0, 1000) };
        double ab = 10.0 * 1e9 / (2000.0 * 60.0); // 83333.333…
        double c = 30.0 * 1e9 / (1000.0 * 60.0);  // 500000

        var result = TranscriptomeAnalyzer.CalculateTPM(input).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(result[0].FPKM, Is.EqualTo(ab).Within(Tol),
                "FPKM_A = 10*1e9/(2000*60) = 83333.33… (N = total raw count = 60).");
            Assert.That(result[1].FPKM, Is.EqualTo(ab).Within(Tol),
                "FPKM_B = 20*1e9/(4000*60) = 83333.33… (same RPK as A).");
            Assert.That(result[2].FPKM, Is.EqualTo(c).Within(Tol),
                "FPKM_C = 30*1e9/(1000*60) = 500000.");
        });
    }

    // S1 — empty input ⇒ empty sequence. Degenerate case.
    [Test]
    public void CalculateTPM_EmptyInput_ReturnsEmpty()
    {
        var result = TranscriptomeAnalyzer.CalculateTPM(
            Enumerable.Empty<(string, double, int)>());

        Assert.That(result, Is.Empty, "No genes to quantify ⇒ empty output.");
    }

    // C1 — ASSUMPTION-01: all-zero counts ⇒ Σ(X/l)=0 (0/0 undefined) ⇒ all TPM = 0.
    [Test]
    public void CalculateTPM_AllZeroCounts_ReturnsAllZeroTPM()
    {
        var input = new[] { ("A", 0.0, 2000), ("B", 0.0, 4000) };

        var result = TranscriptomeAnalyzer.CalculateTPM(input).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(result[0].TPM, Is.EqualTo(0.0),
                "Σ(X/l)=0 makes TPM 0/0 (undefined); convention emits 0 (ASSUMPTION-01).");
            Assert.That(result[1].TPM, Is.EqualTo(0.0),
                "All genes get TPM 0 when every count is zero.");
        });
    }

    #endregion

    #region CalculateFPKM

    // M4 — FPKM = X*1e9/(l*N): 1000*1e9/(2000*1e6) = 500. Source: Zhao/Ye/Stanton 2020; Pimentel 2014.
    [Test]
    public void CalculateFPKM_SingleGene_ReturnsExactEvidenceValue()
    {
        double fpkm = TranscriptomeAnalyzer.CalculateFPKM(rawCount: 1000, length: 2000, totalReads: 1_000_000);

        Assert.That(fpkm, Is.EqualTo(500.0).Within(Tol),
            "FPKM = 1000*1e9/(2000*1e6) = 500 (RPKM formula, Zhao/Ye/Stanton 2020).");
    }

    // M5 — FPKM scales linearly with read count: doubling X doubles FPKM. Source: FPKM formula.
    [Test]
    public void CalculateFPKM_DoubledCount_DoublesFpkm()
    {
        double fpkm = TranscriptomeAnalyzer.CalculateFPKM(rawCount: 2000, length: 2000, totalReads: 1_000_000);

        Assert.That(fpkm, Is.EqualTo(1000.0).Within(Tol),
            "FPKM = 2000*1e9/(2000*1e6) = 1000; FPKM is linear in X (FPKM formula).");
    }

    // S2 — INV-03: non-positive length ⇒ FPKM undefined ⇒ 0.
    [Test]
    public void CalculateFPKM_NonPositiveLength_ReturnsZero()
    {
        double fpkm = TranscriptomeAnalyzer.CalculateFPKM(rawCount: 1000, length: 0, totalReads: 1_000_000);

        Assert.That(fpkm, Is.EqualTo(0.0),
            "INV-03: length ≤ 0 makes the per-kilobase term undefined; convention returns 0.");
    }

    // S3 — INV-03: non-positive total reads ⇒ FPKM undefined ⇒ 0.
    [Test]
    public void CalculateFPKM_NonPositiveTotalReads_ReturnsZero()
    {
        double fpkm = TranscriptomeAnalyzer.CalculateFPKM(rawCount: 1000, length: 2000, totalReads: 0);

        Assert.That(fpkm, Is.EqualTo(0.0),
            "INV-03: total mapped reads N ≤ 0 makes FPKM undefined; convention returns 0.");
    }

    #endregion

    #region QuantileNormalize

    // M6 — Wikipedia worked example (Bolstad 2003). Columns as samples:
    // s1=(5,2,3,4), s2=(4,1,4,2), s3=(3,4,6,8). Rank means r0..r3 = 2, 3, 14/3, 17/3.
    // Verbatim final matrix (rows A-D, read column-wise):
    //   s1=(5.67,2.00,3.00,4.67), s2=(5.17,2.00,5.17,3.00), s3=(2.00,3.00,4.67,5.67).
    [Test]
    public void QuantileNormalize_WikipediaExample_ReproducesEvidenceMatrix()
    {
        var samples = new[]
        {
            new[] { 5.0, 2.0, 3.0, 4.0 }, // column 1
            new[] { 4.0, 1.0, 4.0, 2.0 }, // column 2 (tied 4s at rows A and C)
            new[] { 3.0, 4.0, 6.0, 8.0 }, // column 3
        };
        double r2 = 14.0 / 3.0;   // 4.666…
        double r3 = 17.0 / 3.0;   // 5.666…

        var result = TranscriptomeAnalyzer.QuantileNormalize(samples)
            .Select(s => s.ToArray()).ToList();

        Assert.Multiple(() =>
        {
            // Column 1: 5→r3, 2→r0, 3→r1, 4→r2.
            Assert.That(result[0], Is.EqualTo(new[] { r3, 2.0, 3.0, r2 }).Within(Tol),
                "Column 1 (5,2,3,4) ⇒ (5.67,2.00,3.00,4.67) per Wikipedia/Bolstad worked example.");
            // Column 3: 3→r0, 4→r1, 6→r2, 8→r3.
            Assert.That(result[2], Is.EqualTo(new[] { 2.0, 3.0, r2, r3 }).Within(Tol),
                "Column 3 (3,4,6,8) ⇒ (2.00,3.00,4.67,5.67).");
        });
    }

    // M7 — tie rule (Bolstad 2003): the two tied 4s in column 2 each receive the average of rank
    // means r2,r3 = (14/3+17/3)/2 = 31/6 = 5.166…; verbatim final matrix shows 5.17 for both.
    [Test]
    public void QuantileNormalize_TiedValues_AssignAveragedRankMean()
    {
        var samples = new[]
        {
            new[] { 5.0, 2.0, 3.0, 4.0 },
            new[] { 4.0, 1.0, 4.0, 2.0 }, // tied 4s at positions 0 and 2
            new[] { 3.0, 4.0, 6.0, 8.0 },
        };
        double tieMean = (14.0 / 3.0 + 17.0 / 3.0) / 2.0; // 31/6 = 5.166…

        var col2 = TranscriptomeAnalyzer.QuantileNormalize(samples).ElementAt(1).ToArray();

        Assert.Multiple(() =>
        {
            Assert.That(col2[0], Is.EqualTo(tieMean).Within(Tol),
                "Tied 4 (row A) ⇒ mean of rank means r2,r3 = 31/6 = 5.17 (Bolstad tie rule).");
            Assert.That(col2[2], Is.EqualTo(tieMean).Within(Tol),
                "Tied 4 (row C) ⇒ same 31/6 = 5.17; both tied values share the averaged rank mean.");
            Assert.That(col2[1], Is.EqualTo(2.0).Within(Tol),
                "Value 1 (lowest, rank 0) ⇒ rank mean 2.00.");
            Assert.That(col2[3], Is.EqualTo(3.0).Within(Tol),
                "Value 2 (rank 1) ⇒ rank mean 3.00.");
        });
    }

    // S4 — empty input ⇒ empty sequence. Degenerate case.
    [Test]
    public void QuantileNormalize_EmptyInput_ReturnsEmpty()
    {
        var result = TranscriptomeAnalyzer.QuantileNormalize(
            Enumerable.Empty<IEnumerable<double>>());

        Assert.That(result, Is.Empty, "No samples ⇒ empty output.");
    }

    // S5 — INV-04: within a column, rank order is preserved (output non-decreasing where input increases).
    [Test]
    public void QuantileNormalize_PreservesWithinColumnRankOrder()
    {
        var samples = new[]
        {
            new[] { 10.0, 30.0, 20.0, 40.0 }, // strictly distinct values
            new[] { 5.0, 15.0, 25.0, 35.0 },
        };

        var col0 = TranscriptomeAnalyzer.QuantileNormalize(samples).First().ToArray();

        // Original column 0 ascending order of positions: 0 (10) < 2 (20) < 1 (30) < 3 (40).
        Assert.Multiple(() =>
        {
            Assert.That(col0[0], Is.LessThan(col0[2]),
                "INV-04: position of the smallest value gets the smallest rank mean.");
            Assert.That(col0[2], Is.LessThan(col0[1]),
                "INV-04: rank order is monotone — larger input ⇒ larger rank mean.");
            Assert.That(col0[1], Is.LessThan(col0[3]),
                "INV-04: the largest value gets the largest rank mean.");
        });
    }

    // INV-05 — every untied column is a permutation of the same rank-mean multiset {r0,r1,r2,r3}.
    // Columns 1 and 3 of the Wikipedia example are untied; both must contain exactly {2, 3, 14/3, 17/3}.
    // Source: Wikipedia/Bolstad 2003 (each rank is assigned exactly one rank mean).
    [Test]
    public void QuantileNormalize_UntiedColumns_ArePermutationsOfSameRankMeanMultiset()
    {
        var samples = new[]
        {
            new[] { 5.0, 2.0, 3.0, 4.0 }, // untied
            new[] { 4.0, 1.0, 4.0, 2.0 }, // tied (excluded from this multiset check)
            new[] { 3.0, 4.0, 6.0, 8.0 }, // untied
        };
        var expectedMultiset = new[] { 2.0, 3.0, 14.0 / 3.0, 17.0 / 3.0 };

        var result = TranscriptomeAnalyzer.QuantileNormalize(samples)
            .Select(s => s.OrderBy(v => v).ToArray()).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(result[0], Is.EqualTo(expectedMultiset).Within(Tol),
                "INV-05: untied column 1 sorted = {2, 3, 14/3, 17/3} (the rank-mean multiset).");
            Assert.That(result[2], Is.EqualTo(expectedMultiset).Within(Tol),
                "INV-05: untied column 3 sorted = same rank-mean multiset.");
        });
    }

    // C2 — identical columns: every rank mean equals the common value, so output equals input.
    [Test]
    public void QuantileNormalize_IdenticalColumns_ReturnsInputUnchanged()
    {
        var samples = new[]
        {
            new[] { 1.0, 2.0, 3.0 },
            new[] { 1.0, 2.0, 3.0 },
        };

        var result = TranscriptomeAnalyzer.QuantileNormalize(samples)
            .Select(s => s.ToArray()).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(result[0], Is.EqualTo(new[] { 1.0, 2.0, 3.0 }).Within(Tol),
                "Rank mean of identical columns is the value itself ⇒ unchanged.");
            Assert.That(result[1], Is.EqualTo(new[] { 1.0, 2.0, 3.0 }).Within(Tol),
                "Second identical column is likewise unchanged.");
        });
    }

    #endregion

    #region Reference values from edgeR, limma, preprocessCore and qnorm (tools/review/oracles/B19/expr_quantile_oracle.R)

    // Worked example of Pimentel (2014), "What the FPKM?": counts, lengths, mean fragment length 203.7.
    // Values: his R formulas run in R 4; FPKM also from edgeR::rpkm.
    private static readonly double[] PimentelCounts = { 4250, 3300, 200, 1750, 50, 0 };
    private static readonly int[] PimentelLengths = { 900, 1020, 2000, 770, 3000, 1777 };

    private static double[] ColumnOf(IEnumerable<IReadOnlyList<double>> samples, int index) =>
        samples.ElementAt(index).ToArray();

    [Test]
    public void CalculateTPM_EffectiveLengths_MatchPimentelExample()
    {
        var genes = PimentelCounts.Select((count, i) => (
            $"g{i}", count, PimentelLengths[i],
            TranscriptomeAnalyzer.CalculateEffectiveLength(PimentelLengths[i], 203.7)));

        var result = TranscriptomeAnalyzer.CalculateTPM(genes).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(result.Select(g => g.TPM), Is.EqualTo(new[]
                { 456667.21576117759, 302526.21285751165, 8337.579560197004, 231129.74221045861, 1339.2496106551027, 0 }).Within(1e-6));
            Assert.That(result.Select(g => g.FPKM), Is.EqualTo(new[]
                { 638213.36298647826, 422794.24717961007, 11652.149544852475, 323014.40736546682, 1871.6627084119818, 0 }).Within(1e-6));
            Assert.That(result.Select(g => g.Length), Is.EqualTo(PimentelLengths), "The annotated length is reported.");
        });
    }

    // edgeR::rpkm(counts, gene.length = lengths).
    [Test]
    public void CalculateTPM_AnnotatedLengths_FpkmMatchesEdgeR()
    {
        var genes = PimentelCounts.Select((count, i) => ($"g{i}", count, PimentelLengths[i]));

        var fpkm = TranscriptomeAnalyzer.CalculateTPM(genes).Select(g => g.FPKM);

        Assert.That(fpkm, Is.EqualTo(new[]
            { 494473.53112274577, 338774.25315676007, 10471.204188481675, 237981.91337458353, 1745.2006980802792, 0 }).Within(1e-6));
    }

    // A zero-length gene used to be treated as 1 base long and took 909091 of the million.
    [TestCase(0)]
    [TestCase(-5)]
    public void CalculateTPM_NonPositiveLength_IsZeroAndLeavesOtherGenesUnchanged(int length)
    {
        var result = TranscriptomeAnalyzer.CalculateTPM(new[] { ("Z", 10.0, length), ("A", 1000.0, 1000) }).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(result[0].TPM, Is.Zero);
            Assert.That(result[0].FPKM, Is.Zero);
            Assert.That(result[1].TPM, Is.EqualTo(1_000_000).Within(1e-6));
            Assert.That(result[1].FPKM, Is.EqualTo(1000 * 1e9 / (1000.0 * 1010)).Within(1e-6), "N keeps all mapped reads.");
        });
    }

    // edgeR::DGEList refuses the same input ("Negative counts not allowed", "NA counts not allowed").
    [TestCase(-1.0)]
    [TestCase(double.NaN)]
    [TestCase(double.PositiveInfinity)]
    public void Quantification_InvalidCount_Throws(double count)
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => TranscriptomeAnalyzer.CalculateTPM(new[] { ("A", count, 100) }));
            Assert.Throws<ArgumentOutOfRangeException>(() => TranscriptomeAnalyzer.CalculateFPKM(count, 100, 1000));
        });
    }

    [Test]
    public void CalculateTPM_TotalMappedReads_ChangesOnlyFpkm()
    {
        var genes = new[] { ("A", 1000.0, 2000), ("B", 3000.0, 2000) };

        var result = TranscriptomeAnalyzer.CalculateTPM(genes, totalMappedReads: 1_000_000).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(result[0].FPKM, Is.EqualTo(500).Within(Tol));
            Assert.That(result[0].TPM, Is.EqualTo(250_000).Within(Tol));
        });
    }

    // RSEM manual page: length - mean fragment length + 1; below 1 it is set to 0.
    [TestCase(900, 203.7, 697.3)]
    [TestCase(200, 200.0, 1.0)]
    [TestCase(200, 200.5, 0.0)]
    [TestCase(100, 200.0, 0.0)]
    public void CalculateEffectiveLength_FollowsRsemDefinition(int length, double mean, double expected) =>
        Assert.That(TranscriptomeAnalyzer.CalculateEffectiveLength(length, mean), Is.EqualTo(expected).Within(Tol));

    [TestCase(0.5)]
    [TestCase(double.NaN)]
    public void CalculateEffectiveLength_InvalidMean_Throws(double mean) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => TranscriptomeAnalyzer.CalculateEffectiveLength(100, mean));

    private static readonly double[][] TiedSamples =
    {
        new double[] { 1, 1, 1, 5, 9 }, new double[] { 0, 2, 10, 20, 40 }, new double[] { 3, 3, 3, 3, 50 },
    };

    // Python qnorm 1.0.0 (mean of the reference quantiles of the tied ranks).
    [Test]
    public void QuantileNormalize_LongTies_DefaultMatchesQnorm()
    {
        var result = TranscriptomeAnalyzer.QuantileNormalize(TiedSamples).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(ColumnOf(result, 0), Is.EqualTo(new[] { 8 / 3.0, 8 / 3.0, 8 / 3.0, 28 / 3.0, 33 }).Within(Tol));
            Assert.That(ColumnOf(result, 1), Is.EqualTo(new[] { 4 / 3.0, 2, 14 / 3.0, 28 / 3.0, 33 }).Within(Tol));
            Assert.That(ColumnOf(result, 2), Is.EqualTo(new[] { 13 / 3.0, 13 / 3.0, 13 / 3.0, 13 / 3.0, 33 }).Within(Tol));
        });
    }

    // limma::normalizeQuantiles(ties=TRUE) and preprocessCore::normalize.quantiles.
    [Test]
    public void QuantileNormalize_LongTies_QuantileAtMeanRank_MatchesLimma()
    {
        var result = TranscriptomeAnalyzer.QuantileNormalize(
            TiedSamples, TranscriptomeAnalyzer.QuantileTieMethod.QuantileAtMeanRank).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(ColumnOf(result, 0), Is.EqualTo(new[] { 2, 2, 2, 28 / 3.0, 33 }).Within(Tol));
            Assert.That(ColumnOf(result, 1), Is.EqualTo(new[] { 4 / 3.0, 2, 14 / 3.0, 28 / 3.0, 33 }).Within(Tol));
            Assert.That(ColumnOf(result, 2), Is.EqualTo(new[] { 10 / 3.0, 10 / 3.0, 10 / 3.0, 10 / 3.0, 33 }).Within(Tol));
        });
    }

    // Both R packages; two-value ties in complete samples do not depend on the tie method.
    [Test]
    public void QuantileNormalize_MissingValues_MatchLimma([Values] TranscriptomeAnalyzer.QuantileTieMethod tieMethod)
    {
        const double na = double.NaN;
        var result = TranscriptomeAnalyzer.QuantileNormalize(new[]
        {
            new[] { 5, 2, na, 4, 7 }, new double[] { 4, 1, 4, 2, 9 }, new[] { 3, 4, 6, na, na },
        }, tieMethod).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(ColumnOf(result, 0), Is.EqualTo(new[] { 4.6111111111111107, 2, na, 3.3888888888888888, 7.333333333333333 }).Within(Tol));
            Assert.That(ColumnOf(result, 1), Is.EqualTo(new[] { 4.5, 2, 4.5, 3, 7.333333333333333 }).Within(Tol));
            Assert.That(ColumnOf(result, 2), Is.EqualTo(new[] { 2, 4.166666666666667, 7.333333333333333, na, na }).Within(Tol));
        });
    }

    [Test]
    public void QuantileNormalize_MissingAndTied_QuantileAtMeanRank_MatchesLimma()
    {
        const double na = double.NaN;
        var result = TranscriptomeAnalyzer.QuantileNormalize(new[]
        {
            new[] { 3, 3, 3, na, 8, 8 }, new double[] { 1, 2, 4, 8, 16, 32 }, new[] { na, 5, 5, 5, 0, 1 },
        }, TranscriptomeAnalyzer.QuantileTieMethod.QuantileAtMeanRank).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(ColumnOf(result, 0), Is.EqualTo(new[] { 2.3166666666666664, 2.3166666666666664, 2.3166666666666664, na, 11.666666666666666, 11.666666666666666 }).Within(Tol));
            Assert.That(ColumnOf(result, 1), Is.EqualTo(new[] { 1.3333333333333333, 1.9333333333333333, 3.4666666666666668, 6, 9.6666666666666661, 15 }).Within(Tol));
            Assert.That(ColumnOf(result, 2), Is.EqualTo(new[] { na, 8.75, 8.75, 8.75, 1.3333333333333333, 2.3166666666666664 }).Within(Tol));
        });
    }

    // limma returns a one-column matrix unchanged.
    [Test]
    public void QuantileNormalize_SingleSampleWithMissingValue_IsUnchanged()
    {
        var sample = new[] { 3, double.NaN, 1, 10 };
        Assert.That(ColumnOf(TranscriptomeAnalyzer.QuantileNormalize(new[] { sample }), 0), Is.EqualTo(sample));
    }

    // A longer second sample used to lose its largest values without an error.
    [Test]
    public void QuantileNormalize_InvalidShape_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => TranscriptomeAnalyzer.QuantileNormalize(new[] { new double[] { 5, 2 }, new double[] { 4, 1, 4 } }));
            Assert.Throws<ArgumentException>(() => TranscriptomeAnalyzer.QuantileNormalize(new[] { new double[] { 5, 2, 3 }, new double[] { 4, 1 } }));
            Assert.Throws<ArgumentException>(() => TranscriptomeAnalyzer.QuantileNormalize(
                new[] { new[] { 5, double.NaN, double.NaN }, new double[] { 1, 2, 4 } }), "limma: at least two non-NA values.");
        });
    }

    // Each sample was sorted again for every rank: 3 x 20000 values took about 30 s, now about 20 ms.
    [Test]
    public void QuantileNormalize_GenomeSizedSamples_FinishesQuickly()
    {
        const int geneCount = 60_000;
        var random = new Random(7);
        // Distinct ranks 0..n-1 in random order, times 1, 2 and 6: every rank r gets the mean 3r.
        var scales = new[] { 1.0, 2.0, 6.0 };
        var samples = scales.Select(scale =>
        {
            var ranks = Enumerable.Range(0, geneCount).ToArray();
            random.Shuffle(ranks);
            return ranks.Select(rank => rank * scale).ToArray();
        }).ToArray();

        var run = Task.Run(() => TranscriptomeAnalyzer.QuantileNormalize(samples).ToList());

        Assert.That(run.Wait(TimeSpan.FromSeconds(10)), Is.True, "O(s n log n), not O(s n^2).");
        for (int s = 0; s < samples.Length; s++)
            Assert.That(run.Result[s], Is.EqualTo(samples[s].Select(v => v / scales[s] * 3)).Within(1e-6));
    }

    // R: log2(c(-1, 0, 3)) = NaN, -Inf, 1.584962500721156.
    [Test]
    public void Log2Transform_ZeroAndNegativeSums_FollowIeee()
    {
        var result = TranscriptomeAnalyzer.Log2Transform(new[] { -1.0, 0.0, 3.0 }, pseudocount: 0).ToArray();
        Assert.That(result, Is.EqualTo(new[] { double.NaN, double.NegativeInfinity, 1.584962500721156 }).Within(1e-12));
    }

    #endregion
}
