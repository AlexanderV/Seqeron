using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// The abort rule of the reference (F3900, F3901), stated on its own for the SPAdes fuzz tests: <c>GenomicInfoFiller</c> runs (not <c>--sc</c> / <c>--meta</c> / <c>--rna</c>, and the model is
/// needed) and in one of the k iterations that run no (k+1)-mer of the reads occurs more than 10 times. A fuzz test asserts the exception for such input and then checks its other invariants with
/// both bounds supplied (no model).
/// </summary>
internal static class SpadesFuzzAbort
{
    /// <summary>
    /// <c>kmer_index_builder.hpp</c> "No kmers were extracted from reads" (P38, <c>spades.py</c> 3.15.5 in every mode): a k stage of the <c>spades.py</c> k list runs and no read has k + 1
    /// consecutive A/C/G/T (the first k, before there are contigs). <see cref="SpadesSimplificationOptions.DriverIterationSettings"/> false keeps the empty result.
    /// </summary>
    public static bool NoKmers(IReadOnlyList<string> reads, IReadOnlyList<int> ks, SpadesSimplificationOptions? options = null, IReadOnlyList<SpadesPairedLibrary>? libraries = null)
    {
        options ??= new SpadesSimplificationOptions();
        if (!options.DriverIterationSettings) return false;
        var run = SequenceAssembler.SpadesDriverKSizes(ks, SequenceAssembler.SpadesEstimatedReadLength(reads, libraries));
        return run.Count > 0 && reads.All(r => r.Split('N').Max(part => part.Length) <= run[0]);
    }

    /// <summary>A later k of the <c>spades.py</c> k list has no read (k + 1)-mer: "No kmers were extracted" follows unless the previous contigs supply one (<c>spades.py</c> 3.15.5, P38).</summary>
    public static bool NoReadKmerAtSomeK(IReadOnlyList<string> reads, IReadOnlyList<int> ks, SpadesSimplificationOptions? options = null, IReadOnlyList<SpadesPairedLibrary>? libraries = null)
    {
        options ??= new SpadesSimplificationOptions();
        if (!options.DriverIterationSettings) return false;
        var run = SequenceAssembler.SpadesDriverKSizes(ks, SequenceAssembler.SpadesEstimatedReadLength(reads, libraries));
        return run.Any(k => reads.All(r => r.Split('N').Max(part => part.Length) <= k));
    }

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
