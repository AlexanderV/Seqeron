namespace Seqeron.Genomics.Alignment;

// spades.py --rnaviral (rnaviralSPAdes), ablab/spades v3.15.5: spades_iteration_stage.add_configs appends mda_mode.info, meta_mode.info and rnaviral_mode.info (args.meta is set too); the graph
// algorithms are those of the meta pipeline (PipelineHelper::IsMetagenomicPipeline) without two_step_rr; Simplification::RawSimplification runs InitialCleaningRNA and then InitialCleaning.

public static partial class SequenceAssembler
{
    #region SPAdes --rnaviral

    /// <summary>The <c>simp</c> values of the three config layers: those of metaSPAdes with <c>final_br</c> off and <c>subspecies_br</c> on.</summary>
    internal static SpadesSimplificationOptions SpadesRnaViralSimplification() => SpadesMetaSimplification() with
    {
        FinalBulgeRemover = false,
        SubspeciesBulgeRemover = true,
        RelativeEdgeDisconnectorEdgeSum = 0,            // rnaviral_mode.info red.edge_sum 0 (simplification.info: 10000)
    };

    private static SpadesConfig SpadesRnaViralConfig(SpadesSimplificationOptions options)
    {
        // rnaviral_mode.info subspecies_br: max_bulge_length_coefficient 30, max_coverage 1e6, max_relative_coverage 15, max_delta 45, max_relative_delta 0.2, min_identity 0.9
        var subspecies = new SpadesConfig(30.0, 100, 1000000.0, 15.0, 45, 0.2, 1000, 3000, false, -1.0, true, options with { BulgeMinIdentity = 0.9 });
        return SpadesMetaConfig(options, preliminary: false) with { RnaViral = true, SubspeciesBulge = subspecies, Preliminary = null };
    }

    /// <summary><c>spades.py --rnaviral</c> refuses <c>--careful</c> (RNA-Seq mode) and, because it also sets <c>--meta</c>, <c>--cov-cutoff</c>.</summary>
    private static void ValidateSpadesRnaViral(bool careful, SpadesCoverageCutoff? coverageCutoff)
    {
        if (careful) throw new ArgumentException("spades.py: you cannot specify --careful in RNA-Seq mode!", nameof(careful));
        if (coverageCutoff is { Enabled: true })
            throw new ArgumentException("spades.py: you cannot specify --careful, --mismatch-correction or --cov-cutoff in metagenomic mode.", nameof(coverageCutoff));
    }

    #endregion
}
