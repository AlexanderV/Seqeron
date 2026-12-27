using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// The abort rule of the reference (F3900, F3901), stated on its own for the SPAdes fuzz tests: <c>GenomicInfoFiller</c> runs (not <c>--sc</c> / <c>--meta</c> / <c>--rna</c>, and the model is
/// needed) and in one of the k iterations that run no (k+1)-mer of the reads occurs more than 10 times. A fuzz test asserts the exception for such input and then checks its other invariants with
/// both bounds supplied (no model).
/// </summary>
internal static class SpadesFuzzAbort
{
    public static bool Expected(IReadOnlyList<string> reads, IReadOnlyList<int> ks, double? bound, double? mean,
        SpadesSimplificationOptions? options = null, SpadesAssemblyMode mode = SpadesAssemblyMode.Default, IReadOnlyList<SpadesPairedLibrary>? libraries = null)
    {
        options ??= new SpadesSimplificationOptions();
        if (mode is SpadesAssemblyMode.SingleCell or SpadesAssemblyMode.Meta or SpadesAssemblyMode.Rna) return false;
        if (bound.HasValue && mean.HasValue && !options.UseCoverageThreshold) return false;
        var run = options.DriverIterationSettings ? SequenceAssembler.SpadesDriverKSizes(ks, SequenceAssembler.SpadesEstimatedReadLength(reads, libraries)) : ks;
        return run.Any(k => SequenceAssembler.SpadesKmerCoverageHistogram(reads, k).Count <= 10);
    }
}
