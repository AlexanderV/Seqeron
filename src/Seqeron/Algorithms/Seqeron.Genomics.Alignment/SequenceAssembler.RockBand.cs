namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    #region Long-read repeat resolution (Velvet Rock Band)

    /// <summary>
    /// Resolves repeats of the de Bruijn graph with long reads after Velvet's <b>Rock Band</b> (Zerbino and Birney 2008; Velvet 1.2.10
    /// <c>readCoherentGraph.c</c> <c>readCoherentGraph</c>, <c>trimLongReadTips</c>, <c>uniqueNodesConnect</c>, <c>bypass</c>, <c>updateMembers</c>,
    /// <c>admitGroupies</c>, <c>goesToNode</c>, <c>isUniqueSolexa</c>; <c>run2.c</c> pipeline order; <c>passageMarker.c</c> marker semantics, opened as text).
    /// Default since R21a: the node-graph route (velvetg order); <see cref="AssembleDeBruijn(IReadOnlyList{string}, AssemblyParameters?)"/> is unchanged.
    /// <list type="number">
    /// <item><description><b>Nodes</b>: unitigs of the double-stranded k-mer graph of <paramref name="reads"/> and <paramref name="longReads"/> (both shape the graph as with <c>velveth -short … -long …</c>, but long reads add no coverage); node length = number of k-mers.</description></item>
    /// <item><description><b>Unique nodes</b> (<c>isUniqueSolexa</c>): length &gt; 50 and <c>ln2/2 + L/(2E)·(E² − d²/2) &gt; 5</c> (<c>E</c> = <paramref name="expectedCoverage"/>, Velvet <c>-exp_cov</c>).</description></item>
    /// <item><description><b>Read tracking</b>: every long read is a chain of passage markers (node, first/last k-mer in the read, start offset and finish offset inside the node), each with a twin on the reverse-complement chain.</description></item>
    /// <item><description><b>Tip trimming</b> (<c>trimLongReadTips</c>): the leading and trailing parts of every long-read path that lie on non-unique nodes are removed.</description></item>
    /// <item><description><b>Coherent paths</b> (<c>uniqueNodesConnect</c>): from a unique node, every long read leaving it (finish offset ≤ 2k) is followed to the first unique node it reaches (start offset ≤ 2k); the reached node must be supported by ≥ <paramref name="longMultCutoff"/> reads (<c>-long_mult_cutoff</c>), be the only such node, differ from the node and its twin, and the reverse direction from it must be reciprocal; otherwise the node (or the destination) is demoted to non-unique.</description></item>
    /// <item><description><b>Expansion</b> (<c>bypass</c>, <c>updateMembers</c>, <c>admitGroupies</c>): the path of the first supporting read is absorbed into the start node (non-unique nodes contribute the read's own bases, the unique destination its sequence and coverage), the markers of other reads are merged, advanced or offset, the destination's markers move to the new node and the destination is destroyed; repeated to convergence over all unique nodes and their twins; then 1-1 chains are concatenated (<c>concatenateGraph</c>).</description></item>
    /// </list>
    /// <para>The whole of <c>velvetg</c> runs on <see cref="VelvetGraph"/> with Velvet's own node, arc and passage-marker objects (F954-F957): long reads are not counted into the coverage (<c>threadSequenceThroughGraph</c>), the pre-cleaning (Tour Bus, <c>-cov_cutoff</c>, <c>-long_cov_cutoff</c>, <c>clipTipsHard</c>) runs on the marker graph, then <c>readCoherentGraph.c</c>, then the single Pebble round of <c>run2.c</c> (<see cref="ResolveRepeatsWithLibraries"/>). It equals the real <c>velvetg</c> 1.2.10 on 286/290 <c>-short … -long …</c> assemblies (the 4 other rows are equal in the full runner with <c>emulatePackagedVelvetgUnguardedRead</c>, F2010). The earlier private-marker unitig-string model (<c>RockBandGraph</c>, equal to <c>velvetg</c> on 2/30 rows, F954) was retired in R21a (A23-11 b, D4); the reference category, <c>-longPaired</c>, <c>-max_coverage</c> and <c>-conserveLong</c> are on the node graph through <see cref="ResolveRepeatsWithLibraries"/>.</para>
    /// </summary>
    /// <param name="reads">Short reads (non-ACGT folded to A).</param>
    /// <param name="longReads">Long reads that are tracked along the graph.</param>
    /// <param name="k">k-mer size (≥ 2; odd recommended).</param>
    /// <param name="expectedCoverage">Velvet <c>-exp_cov</c> (k-mer coverage of unique regions, &gt; 0); <c>null</c> = <c>-exp_cov auto</c> (<c>estimated_cov</c>).</param>
    /// <param name="longMultCutoff">Velvet <c>-long_mult_cutoff</c> (default 2): minimum number of long reads required to merge two nodes.</param>
    /// <param name="minContigLength">Contigs shorter than this are dropped (default 0 = all nodes).</param>
    /// <param name="velvetGraph">true (default) = Velvet's node graph with long-read passage markers (<see cref="VelvetReadCoherent"/>, <c>readCoherentGraph.c</c>), as <c>velvetg</c> does. false throws: the older private-marker unitig-string model was retired (R21a). Pass <paramref name="cleanGraph"/> = true for the whole of <c>velvetg</c>.</param>
    /// <param name="autoCoverageCutoff">Velvet <c>-cov_cutoff auto</c> (node graph only); note that <c>-exp_cov auto</c> without <c>-cov_cutoff</c> sets it as well (<c>run2.c</c>).</param>
    /// <param name="coverageMask">Velvet <c>-coverage_mask</c> (node graph only; 0 = off): regions covered by fewer reads are lower case, long-read markers count (<see cref="VelvetCoverageMask"/>).</param>
    /// <param name="velvethHashLength"><c>velveth</c> hash length (<see cref="VelvethHashLength"/>), default true since R21a: k above 31 is reduced to 31, an even k is decremented. false = k exactly as given (an even k then throws).</param>
    /// <returns>Contigs (strand-canonical, longest first).</returns>
    public static IReadOnlyList<string> ResolveRepeatsWithLongReads(
        IReadOnlyList<string> reads, IReadOnlyList<string> longReads, int k, double? expectedCoverage,
        int longMultCutoff = 2, int minContigLength = 0, double longCoverageCutoff = -1, double coverageCutoff = 0, bool cleanGraph = false,
        bool velvetGraph = true, bool autoCoverageCutoff = false, int coverageMask = 0, bool velvethHashLength = true)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentNullException.ThrowIfNull(longReads);
        if (!velvetGraph)
            throw new ArgumentException("The older private-marker unitig-string Rock Band model was retired (R21a, A23-11 b, D4): Rock Band runs on Velvet's node graph (velvetGraph true, the default).", nameof(velvetGraph));
        // Velvet's node graph with long-read passage markers (readCoherentGraph.c on VelvetGraph; Pebble's single-read round follows as in run2.c)
        return ResolveRepeatsWithLibraries(reads, [], k, expectedCoverage, 5, 0.1, minContigLength, true, true, cleanGraph, coverageCutoff, true, true,
            autoCoverageCutoff, coverageMask, velvethHashLength, longReads, longMultCutoff, longCoverageCutoff);
    }

    #endregion
}
