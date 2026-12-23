// MCP-ONCO-001 - MCP tool `select_signature_rank` (delegates to OncologyAnalyzer.SelectRank(IReadOnlyList<IReadOnlyList<double>>, int, int, ...); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md (inventory row 217)
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S172 / D172 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-SIG-001 / ONCO-SIG-002 - docs/Evidence/ONCO-SIG-002-Evidence.md, tests/TestSpecs/ONCO-SIG-002.md (B23 F6, F7)
// Source: SigProfilerExtractor 1.6.1 subroutines.py - partition clustering with
//   scipy.optimize.linear_sum_assignment, sklearn silhouette_samples(metric = "cosine") for the stability,
//   and the stabVsRError selection block that picks the rank; the rank-1 convention is a silhouette of 1.0;
//   https://doi.org/10.1016/j.xgen.2022.100179
// Source: Brunet J-P et al. (2004), PNAS 101(12):4164-4169 - the cophenetic correlation of the consensus
//   matrix (NMF::cophcor, R hclust(method = "average") + cophenetic + cor);
//   https://doi.org/10.1073/pnas.0308531101
// Source: Alexandrov LB et al. (2013), Cell Reports 3(1):246-259, which chooses the number of signatures from
//   reproducibility against reconstruction error; https://doi.org/10.1016/j.celrep.2012.12.008
// The selected rank and the stability floor below are those of the SigProfilerExtractor selection block run
// on the same planted matrix (ONCO-SIG-002 oracle), not a run of this library.
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class SelectSignatureRankTests
{
    // ONCO-SIG-002 planted ground truth: 3 signatures over 12 channels, 15 samples, each dominated by one
    // signature.
    private static double[][] PlantedThreeSignatures() =>
    [
        [37.0, 1.0, 2.0, 27.0, 6.0, 1.0, 47.0, 1.0, 9.0, 43.0, 1.0, 7.0, 46.0, 5.0, 0.0],
        [17.0, 151.0, 99.0, 22.0, 95.0, 74.0, 35.0, 231.0, 41.0, 25.0, 80.0, 46.0, 17.0, 66.0, 26.0],
        [0.0, 2.0, 0.0, 0.0, 1.0, 1.0, 0.0, 3.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0],
        [16.0, 4.0, 74.0, 18.0, 8.0, 62.0, 26.0, 6.0, 14.0, 23.0, 6.0, 27.0, 15.0, 5.0, 30.0],
        [13.0, 19.0, 21.0, 25.0, 16.0, 18.0, 29.0, 31.0, 22.0, 21.0, 17.0, 13.0, 29.0, 8.0, 6.0],
        [0.0, 2.0, 0.0, 3.0, 3.0, 0.0, 1.0, 7.0, 1.0, 0.0, 1.0, 0.0, 1.0, 1.0, 1.0],
        [2.0, 5.0, 5.0, 5.0, 7.0, 3.0, 6.0, 5.0, 0.0, 6.0, 4.0, 1.0, 5.0, 3.0, 5.0],
        [2.0, 0.0, 5.0, 1.0, 0.0, 5.0, 4.0, 0.0, 2.0, 3.0, 0.0, 1.0, 2.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        [21.0, 0.0, 45.0, 12.0, 5.0, 49.0, 21.0, 1.0, 13.0, 21.0, 3.0, 20.0, 21.0, 3.0, 11.0],
        [6.0, 13.0, 8.0, 2.0, 11.0, 3.0, 7.0, 11.0, 7.0, 6.0, 6.0, 1.0, 9.0, 4.0, 3.0],
        [61.0, 5.0, 22.0, 39.0, 2.0, 10.0, 51.0, 7.0, 17.0, 71.0, 6.0, 10.0, 68.0, 5.0, 7.0],
    ];

    #region select_signature_rank

    // S172 - schema: the count matrix is required, the rank range must be ordered and positive, the seed is
    // required (ASM-7), more than one run is needed above rank 1 (a single run has no partition clustering
    // and therefore no stability) and the combined-stability threshold is a fraction in [0, 1].
    [Test]
    public void SelectSignatureRank_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.SelectSignatureRank(
            PlantedThreeSignatures(), minRank: 1, maxRank: 1, seed: 11, runs: 1));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.SelectSignatureRank(
                null!, minRank: 1, maxRank: 2, seed: 11));
            Assert.Throws<ArgumentException>(() => OncologyTools.SelectSignatureRank(
                PlantedThreeSignatures(), minRank: 3, maxRank: 2, seed: 11),
                "the rank range must be ordered");
            Assert.Throws<ArgumentException>(() => OncologyTools.SelectSignatureRank(
                PlantedThreeSignatures(), minRank: 1, maxRank: 2, seed: 11, runs: 1),
                "ONCO-SIG-002: a single run yields no partition-clustering stability above rank 1");
            Assert.Throws<ArgumentException>(() => OncologyTools.SelectSignatureRank(
                PlantedThreeSignatures(), minRank: 1, maxRank: 2, seed: 11, combinedStability: 2.5),
                "ONCO-SIG-002: the combined-stability threshold is a fraction");
        });
    }

    // D172 - ONCO-SIG-002 (SigProfilerExtractor 1.6.1 stabVsRError selection block): on a matrix with three
    // planted signatures the selection over ranks 1-5 picks rank 3, and the average silhouette stability at
    // that rank is at least 0.8.
    [Test]
    public void SelectSignatureRank_Binding_InvokesSuccessfully()
    {
        var result = OncologyTools.SelectSignatureRank(
            PlantedThreeSignatures(), minRank: 1, maxRank: 5, seed: 11,
            runs: 8, maxIterations: 3000, tolerance: 1e-8);

        Assert.Multiple(() =>
        {
            Assert.That(result.SelectedRank, Is.EqualTo(3),
                "ONCO-SIG-002: the planted ground truth has three signatures and the SigProfilerExtractor " +
                "selection block recovers it (Alexandrov et al. 2013)");
            Assert.That(result.PerRank[2].AverageStability, Is.GreaterThanOrEqualTo(0.8),
                "ONCO-SIG-002: the rank-3 solution is stable across runs " +
                "(sklearn silhouette_samples(metric = 'cosine'))");
        });
    }

    // D172 / ONCO-SIG-002: at rank 1 there is one cluster, so the silhouette stability is conventionally 1.0
    // and the consensus matrix is all ones, giving a cophenetic correlation of 1.0; the reconstruction error
    // is still reported and is positive.
    [Test]
    public void SelectSignatureRank_Binding_RankOneConventions()
    {
        var single = OncologyTools.SelectSignatureRank(
            PlantedThreeSignatures(), minRank: 1, maxRank: 1, seed: 11, runs: 1).PerRank.Single();

        Assert.Multiple(() =>
        {
            Assert.That(single.AverageStability, Is.EqualTo(1.0),
                "ONCO-SIG-002: one cluster has silhouette 1.0 by convention (SigProfilerExtractor " +
                "silhouette_stability)");
            Assert.That(single.MinimumStability, Is.EqualTo(1.0),
                "ONCO-SIG-002: with one cluster the minimum equals the average");
            Assert.That(single.CopheneticCorrelation, Is.EqualTo(1.0),
                "ONCO-SIG-002: an all-ones consensus matrix has cophenetic correlation 1 (Brunet et al. 2004)");
            Assert.That(single.MedianSampleRelativeL2Error, Is.GreaterThan(0.0),
                "ONCO-SIG-002: a rank-1 factorisation does not reconstruct this matrix exactly");
        });
    }

    #endregion
}
