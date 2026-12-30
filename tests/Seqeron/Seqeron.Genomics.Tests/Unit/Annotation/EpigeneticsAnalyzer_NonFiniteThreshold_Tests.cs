// EPIGEN-* — audit R4-A4.2: NaN / infinite thresholds, cut-offs and rates of the public epigenetics API.
// Rule (B14 request "To B15"): a threshold / cut-off / rate that is NaN or infinite raises ArgumentException
// (ArgumentOutOfRangeException where the parameter is a plain argument) at the call; a NaN made every comparison false and
// returned an empty / all-region result silently. One parametrised sweep over the double parameters found by
// signature grep of EpigeneticsAnalyzer*.cs (values, coefficients and scores are data, not thresholds: NaN data keeps
// its documented meaning "missing").
// Oracle: the exception contract; each case asserts the offending parameter name, so a throw for another reason
// (empty data, other argument) cannot satisfy it.
using static Seqeron.Genomics.Annotation.EpigeneticsAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
public class EpigeneticsAnalyzer_NonFiniteThreshold_Tests
{
    private static readonly double[] NonFinite = [double.NaN, double.PositiveInfinity, double.NegativeInfinity];

    private static readonly MethylationSite[] Sites = [new(10, MethylationType.CpG, "CG", 0.5, 10)];
    private static readonly BedGraphRecord[] Track = [new("chr1", 0, 100, 1f)];
    private static readonly ReadInterval[] Reads = [new("chr1", 100, 150), new("chr1", 120, 170, true)];
    private static readonly (int, double)[] Signal = [(0, 1.0), (10, 2.0)];
    private static readonly PeakRegion[] Peaks = [new("chr1", 0, 100, "p")];

    private sealed record Case(string Name, string? ParamName, Action<double> Call)
    {
        public override string ToString() => Name;
    }

    // Case(name, expected ParamName (null = not asserted), call with the offending value).
    private static readonly Case[] Cases =
    [
        // Bisulfite / methylation profile
        new("SubtractNonConversionRate", "rate", v => SubtractNonConversionRate(GenerateMethylationProfileByLevel(Sites, 0.5), v)),
        new("GenerateMethylationProfile.nonConversionRate", "nonConversionRate", v => GenerateMethylationProfile(Sites, v)),
        new("GenerateMethylationProfile.fdr", "fdr", v => GenerateMethylationProfile(Sites, 0.0, v)),
        new("SimulateBisulfiteConversion.nonConversionRate", "rate", v => SimulateBisulfiteConversion("ACGCG", new HashSet<int> { 1 }, v, 0.0, 1)),
        new("SimulateBisulfiteConversion.methylatedConversionRate", null, v => SimulateBisulfiteConversion("ACGCG", new HashSet<int> { 1 }, 0.0, v, 1)),
        new("MergeStrands.maxDiscordance", "maxDiscordance", v => MergeStrands(Sites, false, v)),
        // DMR
        new("FindDMRs.minDifference", null, v => FindDMRs(Sites, Sites, 1000, v, 0).ToList()),
        new("FindDMRs.maxQValue", null, v => FindDMRs(Sites, Sites, 1000, 0.25, 0, v).ToList()),
        new("FindDMRs(options).MinDifference", null, v => FindDMRs(Sites, Sites, new DmrOptions { MinDifference = v }).ToList()),
        new("FindDMRs(options).MaxQValue", null, v => FindDMRs(Sites, Sites, new DmrOptions { MaxQValue = v }).ToList()),
        // Chromatin state
        new("PredictRoadmapChromatinState.presenceThreshold", "presenceThreshold", v => PredictRoadmapChromatinState(1, 1, 1, 1, 1, 1, v)),
        new("PredictRoadmap15ChromatinState.presenceThreshold", "presenceThreshold", v => PredictRoadmap15ChromatinState(1, 1, 1, 1, 1, v)),
        new("PredictChromatinState.presenceThreshold", "presenceThreshold", v => PredictChromatinState(1, 1, 1, 1, 1, 1, v)),
        new("AnnotateHistoneModifications.presenceThreshold", "presenceThreshold", v => AnnotateHistoneModifications([(0, 10, "H3K4me3", 1.0)], v)),
        new("BinarizeReadCounts.foldThreshold", "foldThreshold", v => BinarizeReadCounts([1, 2, 3], foldThreshold: v)),
        new("BinarizeReadCounts.signalThreshold", "foldThreshold", v => BinarizeReadCounts([1, 2, 3], signalThreshold: v)),
        new("BinarizeReadCounts.poissonThreshold", "poissonThreshold", v => BinarizeReadCounts([1, 2, 3], poissonThreshold: v)),
        new("BinarizeReads.options.FoldThreshold", "o", v => BinarizeReads(ChromHmmReadFormat.Bed, [], "", new Dictionary<string, string>(), new ChromHmmBinarizeReadsOptions { FoldThreshold = v })),
        new("BinarizeReads.options.SignalThreshold", "o", v => BinarizeReads(ChromHmmReadFormat.Bed, [], "", new Dictionary<string, string>(), new ChromHmmBinarizeReadsOptions { SignalThreshold = v })),
        new("LearnChromHmmModel.ConvergenceDifference", "options.ConvergenceDifference", v => LearnChromHmmModel([], ["m"], 2, new ChromHmmLearnOptions { ConvergenceDifference = v })),
        // CpG islands
        new("FindCpGIslands.minGc", "minGc", v => FindCpGIslands("CGCGCGCG", 4, v).ToList()),
        new("FindCpGIslands.minCpGRatio", "minCpGRatio", v => FindCpGIslands("CGCGCGCG", 4, 0.5, v).ToList()),
        new("FindCpGIslands(criteria).MinGc", "minGc", v => FindCpGIslands("CGCGCGCG", new CpGIslandCriteria(MinGc: v)).ToList()),
        new("FindCpGIslands(criteria).MinCpGRatio", "minCpGRatio", v => FindCpGIslands("CGCGCGCG", new CpGIslandCriteria(MinCpGRatio: v)).ToList()),
        new("FindCpGIslandsEmboss.minObsExp", "minObsExp", v => FindCpGIslandsEmboss("CGCGCGCG", minObsExp: v)),
        new("FindCpGIslandsEmboss.minPercent", "minPercent", v => FindCpGIslandsEmboss("CGCGCGCG", minPercent: v)),
        new("FindCpGIslandsUcsc.minGc", "minGc", v => FindCpGIslandsUcsc("CGCGCGCG", minGc: v)),
        new("FindCpGIslandsUcsc.minObsExp", "minObsExp", v => FindCpGIslandsUcsc("CGCGCGCG", minObsExp: v)),
        // Accessibility / peaks / bedGraph tools
        new("FindAccessibleRegions.threshold", "threshold", v => FindAccessibleRegions(Signal, v).ToList()),
        new("FindAccessibleRegions(binWidth).threshold", "threshold", v => FindAccessibleRegions(Signal, v, 0, 0, 1).ToList()),
        new("CallPeaks.EffectiveGenomeSize", "o", v => CallPeaks(Reads, null, new PeakCallingOptions { EffectiveGenomeSize = v })),
        new("CallPeaks.QValueCutoff", "o", v => CallPeaks(Reads, null, new PeakCallingOptions { QValueCutoff = v })),
        new("CallPeaks.PValueCutoff", "o", v => CallPeaks(Reads, null, new PeakCallingOptions { PValueCutoff = v })),
        new("CallPeaks.FoldEnrichmentCutoff", "o", v => CallPeaks(Reads, null, new PeakCallingOptions { FoldEnrichmentCutoff = v })),
        new("CallPeaks.BroadCutoff", "o", v => CallPeaks(Reads, null, new PeakCallingOptions { BroadCutoff = v })),
        new("CallPeaks.ScalingRatio", "o", v => CallPeaks(Reads, null, new PeakCallingOptions { ScalingRatio = v })),
        new("PredictFragmentSize.effectiveGenomeSize", "o", v => PredictFragmentSize(new ParsedReads(Reads, 50, false), v)),
        new("FilterDuplicateReads.EffectiveGenomeSize", "options", v => FilterDuplicateReads(new ParsedReads(Reads, 50, false), new DuplicateFilterOptions { EffectiveGenomeSize = v })),
        new("CompareBedGraphs.pseudocount", "pseudocount", v => CompareBedGraphs(Track, Track, BedGraphComparison.Subtract, v)),
        new("CompareBedGraphs.scalingFactor", "scalingFactor", v => CompareBedGraphs(Track, Track, BedGraphComparison.Subtract, 0.0, v)),
        new("OperateBedGraph.parameter", "parameter", v => OperateBedGraph(Track, BedGraphOperation.Add, v)),
        new("RefinePeakSummits.cutoff", "cutoff", v => RefinePeakSummits(Reads, Peaks, 100, v)),
        new("CallDifferentialPeaks.cutoff", "cutoff", v => CallDifferentialPeaks(Track, Track, Track, Track, v)),
        new("CallDifferentialPeaks.depth1", "depth1", v => CallDifferentialPeaks(Track, Track, Track, Track, 3, 200, 100, v)),
        new("CallDifferentialPeaks.depth2", "depth1", v => CallDifferentialPeaks(Track, Track, Track, Track, 3, 200, 100, 1, v)),
        new("RandomSampleReads.percentage", "percentage", v => RandomSampleReads(new ParsedReads(Reads, 50, false), v)),
        new("CallVariantsInPeaks.Top2AllelesMinRatio", "options", v => CallVariantsInPeaks(Peaks, [], null, new CallVariantsOptions { Top2AllelesMinRatio = v })),
        new("CallVariantsInPeaks.MaxAlleleRatio", "options", v => CallVariantsInPeaks(Peaks, [], null, new CallVariantsOptions { MaxAlleleRatio = v })),
        new("CallVariantsInPeaks.MinHeterozygousGenotypeQuality", "options", v => CallVariantsInPeaks(Peaks, [], null, new CallVariantsOptions { MinHeterozygousGenotypeQuality = v })),
        new("CallVariantsInPeaks.MinHomozygousGenotypeQuality", "options", v => CallVariantsInPeaks(Peaks, [], null, new CallVariantsOptions { MinHomozygousGenotypeQuality = v })),
        // HMMRATAC
        new("CallHmmRatac.MinFragmentProbability", "o", v => CallHmmRatac(Reads, new HmmRatacOptions { MinFragmentProbability = v })),
        new("CallHmmRatac.LowerCutoff", "o", v => CallHmmRatac(Reads, new HmmRatacOptions { LowerCutoff = v })),
        new("CallHmmRatac.UpperCutoff", "o", v => CallHmmRatac(Reads, new HmmRatacOptions { UpperCutoff = v })),
        new("CallHmmRatac.PrescanCutoff", "o", v => CallHmmRatac(Reads, new HmmRatacOptions { PrescanCutoff = v })),
        new("CallHmmRatac.EmJump", "o", v => CallHmmRatac(Reads, new HmmRatacOptions { EmJump = v })),
        new("CallHmmRatac.CutoffAnalysisMax", "o", v => CallHmmRatac(Reads, new HmmRatacOptions { CutoffAnalysisMax = v })),
        // AIMER (allele-specific methylation)
        new("FitAimerBinMixture.tolerance", "tolerance", v => FitAimerBinMixture([new AimerReadCalls(3, 1)], tolerance: v)),
        new("FitAimerBinMixture.m1Init", null, v => FitAimerBinMixture([new AimerReadCalls(3, 1)], m1Init: v)),
        new("FitAimerBinMixture.m2Init", null, v => FitAimerBinMixture([new AimerReadCalls(3, 1)], m2Init: v)),
        new("FitAimerBinMixture.alpha1Init", null, v => FitAimerBinMixture([new AimerReadCalls(3, 1)], alpha1Init: v)),
        new("ExtendAimerBins.ValidDiffScore", "options.ValidDiffScore", v => ExtendAimerBins([], new AimerExtensionOptions { ValidDiffScore = v })),
        new("ExtendAimerBins.ValidMinorFraction", "options.ValidMinorFraction", v => ExtendAimerBins([], new AimerExtensionOptions { ValidMinorFraction = v })),
        new("ExtendAimerBins.MinMeanDiffScore", "options.MinMeanDiffScore", v => ExtendAimerBins([], new AimerExtensionOptions { MinMeanDiffScore = v })),
        new("ExtendAimerBins.MinMeanMinorFraction", "options.MinMeanMinorFraction", v => ExtendAimerBins([], new AimerExtensionOptions { MinMeanMinorFraction = v })),
        // Imprinting / imputation / clocks
        new("PredictImprintedGenesFromAlleleCounts.maxQValue", "maxQValue", v => PredictImprintedGenesFromAlleleCounts([], v).ToList()),
        new("PredictImprintedGenesFromAlleleCounts.minDifference", "minDifference", v => PredictImprintedGenesFromAlleleCounts([], 0.001, v).ToList()),
        new("PredictImprintedGenes.fraction", null, v => PredictImprintedGenes([("g", 0, 10, v, 0.1)]).ToList()),
        new("ImputeKnn.rowMax", "rowMax", v => ImputeKnn(new double[,] { { 1, 2 }, { 3, 4 } }, 1, v)),
        new("ImputeKnn.colMax", "colMax", v => ImputeKnn(new double[,] { { 1, 2 }, { 3, 4 } }, 1, 0.5, v)),
        new("HybridImputeClockMatrix.threshold", "threshold", v => HybridImputeClockMatrix([new Dictionary<string, double>()], new Dictionary<string, double>(), [], v)),
        new("CalculateEpigeneticAge.intercept", "intercept", v => CalculateEpigeneticAge(new Dictionary<string, double> { ["a"] = 0.5 }, new Dictionary<string, double> { ["a"] = 1.0 }, v)),
        new("CalculatePhenoAge.intercept", "intercept", v => CalculatePhenoAge(new Dictionary<string, double> { ["a"] = 0.5 }, new Dictionary<string, double> { ["a"] = 1.0 }, v)),
    ];

    public static IEnumerable<TestCaseData> Matrix()
    {
        foreach (var c in Cases)
            foreach (var v in NonFinite)
                yield return new TestCaseData(c, v).SetName($"{c.Name}({v})");
    }

    [TestCaseSource(nameof(Matrix))]
    public void NonFiniteValue_IsRejected(object boxed, double value)
    {
        var c = (Case)boxed;
        var ex = Assert.Catch<ArgumentException>(() => c.Call(value), $"{c.Name} accepted {value}");
        if (c.ParamName is not null)
            Assert.That(ex!.ParamName, Is.EqualTo(c.ParamName), $"{c.Name} {value}: {ex.Message}");
    }

    [Test]
    public void FindCpGIslands_NonFiniteThreshold_ThrowsAtTheCallNotAtEnumeration() =>
        // FindCpGIslands is lazy; the guard must not wait for the first MoveNext.
        Assert.Throws<ArgumentOutOfRangeException>(() => FindCpGIslands("ACGT", 200, double.NaN));

    [Test]
    public void FiniteThresholds_StillAccepted()
    {
        Assert.DoesNotThrow(() => FindAccessibleRegions(Signal, 5.0).ToList());
        Assert.DoesNotThrow(() => FindAccessibleRegions(Signal, -1e300).ToList());
        Assert.DoesNotThrow(() => BinarizeReadCounts([1, 2, 3], foldThreshold: 1e300));
        Assert.DoesNotThrow(() => RefinePeakSummits(Reads, Peaks, 100, 5.0));
        Assert.DoesNotThrow(() => CompareBedGraphs(Track, Track, BedGraphComparison.Subtract, 0.5, 2.0));
        Assert.DoesNotThrow(() => PredictRoadmapChromatinState(1, 1, 1, 1, 1, 1, 0.5));
        Assert.DoesNotThrow(() => FindCpGIslandsEmboss("CGCGCGCG", minObsExp: 0.6, minPercent: 50));
    }
}
