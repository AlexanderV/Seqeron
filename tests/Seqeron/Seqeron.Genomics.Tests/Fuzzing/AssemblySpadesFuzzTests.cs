using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for ASSEMBLY-DBG-001 R4-WP9c (SPAdes k iteration + simplification): random reads (ACGTN, mixed lengths, reverse strands, errors),
/// random odd k series and bounds never throw (except documented argument errors); contigs are ACGT-only, canonical (min of strand pair),
/// sorted, longer than the minimum length, the stats are consistent and the result is deterministic.
/// </summary>
[TestFixture]
public class AssemblySpadesFuzzTests
{
    private static string Rc(string s) =>
        new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

    [Test]
    public void AssembleDeBruijnSpades_RandomInputs_HoldInvariants()
    {
        var rng = new Random(20261207);
        for (int it = 0; it < 120; it++)
        {
            string genome = new(Enumerable.Range(0, rng.Next(60, 260)).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
            if (rng.Next(3) == 0 && genome.Length > 80)
                genome = genome[..40] + genome[10..30] + genome[40..];
            var reads = new List<string>();
            int n = rng.Next(0, 90);
            for (int i = 0; i < n; i++)
            {
                int len = Math.Min(genome.Length, rng.Next(12, 70));
                string r = genome.Substring(rng.Next(0, genome.Length - len + 1), len);
                if (rng.Next(4) == 0) r = r.Remove(rng.Next(r.Length), 1).Insert(rng.Next(r.Length), "ACGTN"[rng.Next(5)].ToString());
                if (rng.Next(2) == 0) r = Rc(r);
                reads.Add(r);
            }

            var ks = new List<int>();
            int k = 3 + 2 * rng.Next(0, 8);
            for (int j = rng.Next(1, 4); j > 0 && k < 40; j--, k += 2 * rng.Next(1, 5))
                ks.Add(k);
            double? bound = rng.Next(0, 5) == 4 ? null : rng.Next(0, 4) * 1.5;
            double? mean = rng.Next(0, 5) == 4 ? null : rng.Next(0, 2) * 15.0;
            bool careful = rng.Next(5) == 0;
            int minLen = rng.Next(0, 40);
            SequenceAssembler.AssemblyResult got = default;
            int mfecPlausibility = ks[^1] + 31 + rng.Next(0, 30);          // plausibility_length > k + max_ec_length_coefficient, uniqueness_length >= plausibility_length
            int mfecUniqueness = mfecPlausibility + rng.Next(0, 60);
            var options = new SpadesSimplificationOptions
            {
                ParallelBulgeRemover = rng.Next(4) != 0,
                BulgeBufferSize = rng.Next(1, 6),
                BulgeSmallBufferThreshold = rng.Next(0, 5),
                BulgeBufferCoverageDifference = rng.Next(0, 3),
                DisruptSelfConjugateEdges = rng.Next(5) != 0,
                MaxRepeatLength = rng.Next(0, 3) * 10,
                UseCoverageThreshold = rng.Next(6) == 0,
                CoverageThreshold = rng.Next(0, 3) * 2.5,
                RelativeCoverageEcRemover = rng.Next(3) == 0,
                RelativeCoverageEcRatio = rng.Next(1, 5) * 0.5,
                EarlyTipClipper = rng.Next(3) == 0,
                EarlyTipLengthBound = rng.Next(2) == 0 ? null : rng.Next(0, 12),
                BulgeMinIdentity = rng.Next(3) == 0 ? rng.NextDouble() : 0.0,
                FinalBulgeRemover = rng.Next(4) == 0,
                SubspeciesBulgeRemover = rng.Next(4) == 0,
                LowCoverageEdgeRemover = rng.Next(3) == 0,
                LowCoverageEdgeThreshold = rng.Next(0, 4) * 1.0,
                HiddenEcRemover = rng.Next(3) == 0,
                HiddenEcUniquenessLength = rng.Next(0, 3) * 20,
                HiddenEcUnreliabilityThreshold = rng.Next(0, 3) * 2.0,
                HiddenEcRelativeThreshold = rng.Next(1, 4) * 1.5,
                CorrectMismatches = rng.Next(3) != 0,
                Topology = rng.Next(2) == 0 ? null : new SpadesTopologyOptions
                {
                    TecMaxEcLengthCoefficient = rng.Next(0, 4) * 50,
                    TecUniquenessLength = rng.Next(0, 4) * 15,
                    TecPlausibilityLength = rng.Next(0, 4) * 10,
                    TrecMaxEcLengthCoefficient = rng.Next(0, 4) * 50,
                    TrecUniquenessLength = rng.Next(0, 4) * 15,
                    TrecUnreliableCoverage = rng.Next(0, 4) * 2.5,
                    IsecMaxEcLengthCoefficient = rng.Next(0, 4) * 50,
                    IsecUniquenessLength = rng.Next(0, 4) * 15,
                    IsecSpanDistance = rng.Next(0, 4) * 150,
                    TtcLengthCoefficient = rng.Next(0, 4) * 3.5,
                    TtcPlausibilityLength = rng.Next(0, 4) * 20,
                    TtcUniquenessLength = rng.Next(0, 4) * 15,
                    MaxFlowEcRemover = rng.Next(2) == 0,
                    MfecMaxEcLengthCoefficient = rng.Next(0, 31),
                    MfecPlausibilityLength = mfecPlausibility,
                    MfecUniquenessLength = mfecUniqueness,
                },
                FinalTipClipperCondition = new[] { "", "{ tc_lb 3.5 }", "{ tc_lb 10, cb auto }", "loop 2 { rl 1.0 rctc 2.0 }", "{ lb 25 icb 3 } { disabled }" }[rng.Next(5)],
                DeadEndCondition = new[] { "", "", "{ tc_lb 3.5 }", "{ lb 30 cb auto }" }[rng.Next(4)],
                RelativeEdgeDisconnector = rng.Next(3) == 0,
                RelativeEdgeDisconnectorDiffMultiplier = 1.5 + rng.Next(0, 4) * 2.0,
                RelativeEdgeDisconnectorEdgeSum = rng.Next(0, 3) * 40,
                RelativeEdgeDisconnectorUnconditionalMultiplier = rng.Next(2) == 0 ? 0.0 : 2.0 + rng.Next(0, 3),
                ComplexTipClipper = rng.Next(3) == 0,
                ComplexTipMaxRelativeCoverage = rng.Next(3) == 0 ? -1.0 : rng.Next(1, 4) * 0.5,
                ComplexTipMaxEdgeLength = rng.Next(0, 4) * 40,
                ComplexTipCondition = new[] { "{ tc_lb 3.5 }", "{ lb 60 }", "{ rl 2.0 cb 50 } { tc_lb 3.5 }" }[rng.Next(3)],
                RelativeCoverageComponentRemover = rng.Next(3) == 0,
                RelativeCoverageComponentGap = 1.5 + rng.Next(0, 4),
                RelativeCoverageComponentLengthCoefficient = rng.Next(0, 3) * 1.0,
                RelativeCoverageComponentLengthWithTipsCoefficient = 3.0 + rng.Next(0, 3),
                RelativeCoverageComponentMaxVertexCount = rng.Next(0, 4) * 10,
                RelativeCoverageComponentMaxEcLengthCoefficient = rng.Next(0, 4) * 15,
                RelativeCoverageComponentMaxCoverageCoefficient = rng.Next(0, 3) == 0 ? -1.0 : rng.Next(0, 3) * 2.0,
                ComplexBulgeRemover = rng.Next(3) == 0,
                ComplexBulgeMaxRelativeLength = rng.Next(0, 4) * 2.5,
                ComplexBulgeMaxLengthDifference = rng.Next(0, 4) * 3,
            };
            if (SpadesFuzzAbort.Expected(reads, ks, bound, mean, options))
            {
                Assert.Throws<InvalidOperationException>(() => SequenceAssembler.AssembleDeBruijnSpades(reads, ks, bound, mean, careful, minLen, options), $"iteration {it}");
                if (options.UseCoverageThreshold) continue;
                (bound, mean) = (bound ?? 0, mean ?? 0);
            }

            Assert.DoesNotThrow(() => got = SequenceAssembler.AssembleDeBruijnSpades(reads, ks, bound, mean, careful, minLen, options), $"iteration {it}");
            var again = SequenceAssembler.AssembleDeBruijnSpades(reads, ks, bound, mean, careful, minLen, options);
            Assert.That(again.Contigs, Is.EqualTo(got.Contigs));
            Assert.That(got.TotalReads, Is.EqualTo(reads.Count));
            Assert.That(got.Contigs.All(c => c.Length >= minLen && c.All(ch => "ACGT".Contains(ch))));
            Assert.That(got.Contigs.All(c => string.CompareOrdinal(c, Rc(c)) <= 0));
            Assert.That(got.Contigs, Is.Ordered.Using<string>(StringComparer.Ordinal));
            Assert.That(got.TotalLength, Is.EqualTo(got.Contigs.Sum(c => (long)c.Length)));
            Assert.That(got.LongestContig, Is.EqualTo(got.Contigs.Count == 0 ? 0 : got.Contigs.Max(c => c.Length)));
            Assert.That(got.N50, Is.LessThanOrEqualTo(got.LongestContig));
        }
    }

    [Test]
    public void FitSpadesKmerCoverageModel_RandomHistograms_HoldInvariants()
    {
        var rng = new Random(20261208);
        for (int it = 0; it < 120; it++)
        {
            int n = rng.Next(0, 70);
            var hist = new long[n];
            double mean = 4 + rng.NextDouble() * 20;
            for (int i = 0; i < n; i++)
            {
                double shape = 400 * Math.Exp(-Math.Pow(i + 1 - mean, 2) / (2 * mean)) + (rng.Next(3) == 0 ? 0 : 300.0 / (i + 1) / (i + 1));
                hist[i] = rng.Next(5) == 0 ? rng.Next(0, 3) : (long)(shape * rng.NextDouble() * 2) * 2;
            }

            SequenceAssembler.SpadesCoverageFit fit = SequenceAssembler.SpadesCoverageFit.NotFitted;
            Assert.DoesNotThrow(() => fit = SequenceAssembler.FitSpadesKmerCoverageModel(hist), $"iteration {it}");
            Assert.That(SequenceAssembler.FitSpadesKmerCoverageModel(hist), Is.EqualTo(fit), "deterministic");
            if (!fit.Fitted)
            {
                Assert.That(fit, Is.EqualTo(SequenceAssembler.SpadesCoverageFit.NotFitted));
                continue;
            }

            Assert.That(n, Is.GreaterThan(10));
            Assert.That(fit.EcBound, Is.GreaterThanOrEqualTo(0));
            Assert.That(fit.EcBound, Is.EqualTo(Math.Floor(fit.EcBound)));
            Assert.That(fit.EstimatedMean, Is.EqualTo(fit.Converged ? fit.MeanCoverage : 0.0));
            Assert.That(fit.GenomeSize, Is.GreaterThanOrEqualTo(0));
            Assert.That(fit.LowThreshold, Is.GreaterThanOrEqualTo(0));
        }
    }
}
