namespace Seqeron.Genomics.Alignment;

// spades.py --truseq (moleculo), ablab/spades v3.15.5: configs/debruijn/moleculo_mode.info appended to the base configs (careful_mode.info after it with --careful).

public static partial class SequenceAssembler
{
    #region SPAdes --truseq (moleculo)

    private const string SpadesMoleculoTipCondition = "{ tc_lb 2.5, cb 3, rctc 10000 } { tc_lb 4.5, mmm 2 }";

    /// <summary>The <c>simp</c> switches of <c>moleculo_mode.info</c>; <c>--careful</c> (<c>careful_mode.info</c>) turns <c>rcc</c> and <c>cbr</c> off again.</summary>
    internal static SpadesSimplificationOptions SpadesMoleculoSimplification(bool careful) => new()
    {
        ComplexBulgeRemover = !careful,
        RelativeCoverageComponentRemover = !careful,
        RelativeCoverageComponentGap = 20.0,
        RelativeCoverageComponentMaxCoverageCoefficient = 5.0,
        HiddenEcRemover = true,
        HiddenEcUnreliabilityThreshold = 0.2,
    };

    private static SpadesConfig SpadesMoleculoConfig(bool careful, SpadesSimplificationOptions options)
    {
        // br: max_coverage 3, max_relative_coverage 100000 (--careful: 0.5); the other values are those of simplification.info. ec { ec_lb 30, icb 3.1 }. init_clean: activation_cov -1, ier off, no tip / ec condition
        var config = new SpadesConfig(3.0, 100, 3.0, careful ? 0.5 : 100000.0, 3, 0.1, 1000, 3000, false, -1.0, false, options)
        {
            TipConditionText = SpadesMoleculoTipCondition,
            EcTipCoefficient = null,
            EcLengthBonus = 30,
            CycleEcBound = 3.1,
            InitTipClipper = false,
            InitEcRemover = false,
        };
        return careful ? config with { InitEarlyOnly = true } : config;
    }

    /// <summary>The <c>pe.params</c> of <c>moleculo_mode.info</c>.</summary>
    internal static SpadesPathExtendOptions SpadesMoleculoPathExtendOptions() => new()
    {
        SingleThreshold = 0.3,
        WeightThreshold = 0.6,
        OldScaffoldingMode = true,
        OverlapRemovalCutAll = true,
        ShortOverlap = 10,
        UseLocalAlignmentGapJoiner = false,
        LongEdgeExtension = true,
    };

    #endregion
}
