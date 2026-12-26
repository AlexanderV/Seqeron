namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    /// <summary>
    /// The edges of the final SPAdes graph of the last k (the graph of <c>assembly_graph_after_simplification.gfa</c>) with their <b>real</b> <c>EdgeId::int_id()</c>
    /// (the index of the reclaiming id map plus <c>ObservableGraph::ID_BIAS</c> = 3): the first edge of every conjugate pair, ascending by id (F1403; for tests of the id allocation).
    /// </summary>
    internal static IReadOnlyList<(int Id, string Seq)> SpadesFinalEdgeIds(
        IReadOnlyList<string> reads, IReadOnlyList<int> kSizes, IReadOnlyList<SpadesPairedLibrary>? libraries = null, SpadesSimplificationOptions? options = null,
        SpadesAssemblyMode mode = SpadesAssemblyMode.Default)
    {
        var libs = libraries ?? Array.Empty<SpadesPairedLibrary>();
        var (_, run) = AssembleSpadesCore(reads, kSizes, null, null, false, 0, options ?? new SpadesSimplificationOptions { CorrectMismatches = true, EdgeIdOrder = SpadesEdgeIdOrder.KmerIndex },
            libs.Count > 0 ? libs[0] : null, libs.Count > 1 ? libs.Skip(1).ToList() : null, mode);
        return run?.Graph?.InitialEdges().Select(e => (e.Id + SpadesPairHashing.IdBias, e.Seq)).ToList() ?? new List<(int, string)>();
    }
}
