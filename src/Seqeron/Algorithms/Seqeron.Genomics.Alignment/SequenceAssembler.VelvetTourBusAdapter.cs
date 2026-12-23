namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    private sealed partial class UnitigGraph
    {
        /// <summary>
        /// The unitig graph as Velvet's explicit graph (<see cref="VelvetGraph"/>): node pair j = the j-th pair in the ordinal order of the spelled unitigs
        /// (+j = the pair's smaller spelling; Velvet numbers a pair once in read order, which is not reproducible), descriptor = the last nucleotide of every
        /// k-mer, coverage = the unitig's k-mer coverage, arcs = the live arcs with their (k+1)-mer multiplicity (a hairpin arc is one arc that is its own twin).
        /// Needs twins (double-stranded model).
        /// </summary>
        internal VelvetGraph ToVelvetGraph()
        {
            if (!_doubleStranded)
                throw new InvalidOperationException("The explicit Velvet graph needs twin nodes (double-stranded model).");
            if (_k % 2 == 0)
                throw new InvalidOperationException("Velvet works with odd k only (a k-mer would be its own reverse complement).");
            int n = _removed.Length;
            for (int i = 0; i < n; i++)
            {
                if (!_removed[i] && _twin[i] == i)
                    throw new InvalidOperationException("A unitig that is its own reverse complement has no twin node.");
            }

            var vid = new int[n];
            int pairs = 0;
            for (int i = 0; i < n; i++)
            {
                if (_removed[i] || _twin[i] < i)
                    continue;
                vid[i] = ++pairs;
                vid[_twin[i]] = -pairs;
            }

            var graph = new VelvetGraph(pairs, _k);
            var nodeOf = new VelvetGraph.Node?[n];
            for (int i = 0; i < n; i++)
            {
                if (_removed[i] || vid[i] <= 0)
                    continue;
                int t = _twin[i];
                var node = graph.AddNodePair(vid[i], _spelled[i][(_k - 1)..], _spelled[t][(_k - 1)..], _coverage[i]);
                nodeOf[i] = node;
                nodeOf[t] = node.Twin;
            }

            // Arcs in a fixed order (pair 1: +1, -1; pair 2: ...; destinations by signed id), which fixes the order of Velvet's arc lists.
            var order = Enumerable.Range(0, n).Where(i => !_removed[i]).OrderBy(i => Math.Abs(vid[i])).ThenBy(i => vid[i] < 0 ? 1 : 0);
            foreach (int i in order)
            {
                foreach (int d in Arcs(i, true).OrderBy(d => vid[d]))
                    graph.CreateArcWithMultiplicity(nodeOf[i]!, nodeOf[d]!, ArcMultiplicity(i, d));
            }

            return graph;
        }
    }

    /// <summary>
    /// Explicit Velvet Tour Bus on a k-mer set (the cleaning stage between the two tip stages, as <see cref="UnitigGraph.RemoveBubbles"/>): the unitig graph
    /// becomes Velvet's node / arc graph, <c>correctGraph</c>'s Tour Bus runs on it (<see cref="VelvetCorrectedGraph"/>), the chains of simple nodes are
    /// concatenated and the k-mers of the surviving node spellings are returned; the node coverage that the merges moved (virtual coverage of the
    /// merged slow nodes) is added to the k-mer counts of the node's first k-mer. Null = no bubble was merged (the input k-mer set stands).
    /// </summary>
    private static HashSet<string>? ExplicitTourBusKmers(
        UnitigGraph graph, int k, int maxBubbleLength, double maxBubbleDivergence, int maxBubbleGaps, Dictionary<string, int> kmerCounts,
        IReadOnlyList<string>? readOrderReads = null, bool clipTips = true, long tipCutoff = 0, VelvetNodeExport? export = null,
        double coverageCutoff = 0, bool autoCoverageCutoff = false)
    {
        // The graph before the Tour Bus: Velvet's own graph of the reads (node ids in read order, F710) when the reads are given, else the unitig graph
        // (node pair j = j-th spelling in ordinal order, a numbering Velvet does not have).
        HashSet<string> input = graph.RemainingKmers();
        HashSet<string>? velvetKmers = null;
        VelvetGraph velvet;
        if (readOrderReads != null)
        {
            if (k % 2 == 0)
                throw new InvalidOperationException("Velvet works with odd k only (a k-mer would be its own reverse complement).");
            velvet = BuildVelvetReadGraph(readOrderReads, k, clipTips, tipCutoff > 0 ? tipCutoff : 2L * k, out velvetKmers);
            velvet.EmulatePackagedUnguardedRead = export?.EmulatePackagedUnguardedRead ?? false;
        }
        else
        {
            velvet = graph.ToVelvetGraph();
        }

        var tourBus = new VelvetCorrectedGraph(velvet, maxBubbleLength, maxBubbleDivergence, maxBubbleGaps);
        tourBus.RunTourBus();
        // F880: Velvet has no other path than the node graph, also when the Tour Bus merged nothing: with the node export requested the contigs are the nodes
        // (a stretch of k-mers seen once at the end of a read has no node, F711); real velveth/velvetg 1.2.10: 90/90 generated assemblies identical, 54/90 before.
        if (tourBus.Merges == 0 && !(export != null && velvetKmers != null))
            return null;
        velvet.ConcatenateGraph();

        // F732: the rest of velvetg on the same graph (clipTipsHard, -cov_cutoff, clipTipsHard) and the contigs = the nodes. Re-entering through the k-mer set would
        // lose every arc that joins nodes whose overlaps differ (a re-pointed arc of the Tour Bus has no (k+1)-mer) and re-derive the nodes from k-mers.
        if (export != null && velvetKmers != null)
        {
            var kmers = velvetKmers;
            export.Contigs.AddRange(VelvetNodeContigs(velvet, tourBus, clipTips, tipCutoff, coverageCutoff, autoCoverageCutoff, k));
            export.Used = true;
            return kmers;
        }

        // The spelling of a node is read from two descriptors (first and last nucleotides); where a re-pointed arc joined nodes whose overlap
        // differs the two disagree, so only k-mers of the graph before the Tour Bus are kept (a merge never creates a k-mer).
        var result = new HashSet<string>(StringComparer.Ordinal);
        var modelled = velvetKmers ?? input;
        foreach (var (node, spelled) in velvet.SpellKmers())
        {
            var kmers = spelled.Where(x => modelled.Contains(x) && input.Contains(x)).ToList();
            foreach (string kmer in kmers)
            {
                result.Add(kmer);
                result.Add(ReverseComplement(kmer));
            }

            if (kmers.Count == 0)
                continue;
            long current = 0;
            foreach (string kmer in kmers)
            {
                long c = kmerCounts.GetValueOrDefault(kmer);
                string rc = ReverseComplement(kmer);
                if (rc != kmer)
                    c += kmerCounts.GetValueOrDefault(rc);
                current += c;
            }

            long diff = node.Coverage - current;
            if (diff != 0)
                kmerCounts[kmers[0]] = (int)(kmerCounts.GetValueOrDefault(kmers[0]) + diff);
        }

        // k-mers that Velvet's graph does not hold (a stretch seen once at the end of a read has no pre-node) stay as they are.
        if (velvetKmers != null)
        {
            foreach (string kmer in input)
            {
                if (!velvetKmers.Contains(kmer))
                    result.Add(kmer);
            }
        }

        return result;
    }

    /// <summary>Contigs of an assembly that stayed on Velvet's node graph after the Tour Bus (<see cref="ExplicitTourBusKmers"/>).</summary>
    private sealed class VelvetNodeExport
    {
        public bool Used;
        public bool EmulatePackagedUnguardedRead;
        public List<string> Contigs { get; } = new();
    }

    /// <summary>
    /// What <c>run2.c</c> does to the graph after <c>correctGraph</c>'s Tour Bus and <c>concatenateGraph</c>: <c>clipTipsHard</c>, then (<c>-cov_cutoff</c>, auto =
    /// <c>estimated_cov / 2</c> of that graph) <c>removeLowCoverageNodesAndDenounceDubiousReads</c> and <c>clipTipsHard</c>; the contigs are the nodes
    /// (<c>exportLongNodeSequences</c>: <c>expandNode</c>), one per twin pair as the ordinally smaller strand, ordinal order.
    /// </summary>
    internal static List<string> VelvetNodeContigs(
        VelvetGraph velvet, VelvetCorrectedGraph tourBus, bool clipTips, long tipCutoff, double coverageCutoff, bool autoCoverageCutoff, int k)
    {
        if (clipTips)
            tourBus.ClipTipsHard(tipCutoff);
        double cutoff = coverageCutoff;
        if (cutoff <= 0 && autoCoverageCutoff)
            cutoff = velvet.EstimatedCoverage() / 2;
        if (cutoff > 0)
        {
            velvet.RemoveLowCoverageNodes(cutoff);
            if (clipTips)
                tourBus.ClipTipsHard(tipCutoff);
        }

        var contigs = new List<string>();
        foreach (var node in velvet.LiveNodes())
        {
            string? text = node.Length >= k ? velvet.ExpandNode(node) : velvet.SpellNode(node);
            if (text == null)
                continue;
            string reverse = ReverseComplement(text);
            contigs.Add(StringComparer.Ordinal.Compare(reverse, text) < 0 ? reverse : text);
        }

        contigs.Sort(StringComparer.Ordinal);
        return contigs;
    }

    /// <summary>The Tour Bus run of an oracle case continued as <c>run2.c</c> does, with the node contigs (F732).</summary>
    internal static IReadOnlyList<string> RunVelvetReadGraphNodeContigs(
        IReadOnlyList<string> reads, int k, bool clipTips, double coverageCutoff, bool autoCoverageCutoff, out int merges,
        int maxBubbleLength = 100, double maxBubbleDivergence = 0.2, int maxBubbleGaps = 3)
    {
        var graph = VelvetReadGraphBuilder.Build(reads, k, clipTips, 2L * k, out _, out _);
        var tourBus = new VelvetCorrectedGraph(graph, maxBubbleLength, maxBubbleDivergence, maxBubbleGaps);
        tourBus.RunTourBus();
        merges = tourBus.Merges;
        graph.ConcatenateGraph();
        return VelvetNodeContigs(graph, tourBus, clipTips, 2L * k, coverageCutoff, autoCoverageCutoff, k);
    }

    /// <summary>The graph states of <see cref="RunExplicitTourBus"/>: after the Tour Bus loop, after <c>concatenateGraph</c>, after <c>clipTipsHard</c>, and the exported k-mers.</summary>
    internal sealed record ExplicitTourBusRun(
        int Merges, IReadOnlyList<string> TourBus, IReadOnlyList<string> Concatenated, IReadOnlyList<string> Clipped, IReadOnlySet<string> Kmers,
        IReadOnlyDictionary<string, int> Stats, IReadOnlyList<string> Trace);

    /// <summary>
    /// Runs Velvet's <c>correctGraph</c> on the explicit graph of a read set (double-stranded, textbook (k-1)-overlap arcs, as the oracle):
    /// k-mer set and counts, <c>clipTips_pg</c> when <paramref name="clipTips"/>, the unitig graph, then <see cref="VelvetCorrectedGraph"/>.
    /// </summary>
    internal static ExplicitTourBusRun RunExplicitTourBus(
        IReadOnlyList<string> reads, int k, bool clipTips, int maxBubbleLength = 100, double maxBubbleDivergence = 0.2, int maxBubbleGaps = 3,
        bool emulatePackagedVelvetgUnguardedRead = false)
    {
        var velvet = BuildExplicitGraph(reads, k, clipTips, out var inputKmers);
        velvet.EmulatePackagedUnguardedRead = emulatePackagedVelvetgUnguardedRead;
        var tourBus = new VelvetCorrectedGraph(velvet, maxBubbleLength, maxBubbleDivergence, maxBubbleGaps);
        tourBus.RunTourBus();
        var afterTourBus = velvet.Snapshot();
        velvet.ConcatenateGraph();
        var afterConcatenate = velvet.Snapshot();
        var exported = new HashSet<string>(StringComparer.Ordinal);
        foreach (var (_, nodeKmers) in velvet.SpellKmers())
        {
            foreach (string kmer in nodeKmers.Where(inputKmers.Contains))
            {
                exported.Add(kmer);
                exported.Add(ReverseComplement(kmer));
            }
        }

        tourBus.ClipTipsHard();
        return new ExplicitTourBusRun(tourBus.Merges, afterTourBus, afterConcatenate, velvet.Snapshot(), exported, tourBus.Stats, tourBus.Trace);
    }

    /// <summary>The explicit graph of a read set (double-stranded, textbook (k-1)-overlap arcs): k-mer set and counts, <c>clipTips_pg</c> when asked, unitig graph, <see cref="UnitigGraph.ToVelvetGraph"/>.</summary>
    private static VelvetGraph BuildExplicitGraph(IReadOnlyList<string> reads, int k, bool clipTips, out HashSet<string> inputKmers)
    {
        var kmers = new HashSet<string>(StringComparer.Ordinal);
        var kmerCounts = new Dictionary<string, int>(StringComparer.Ordinal);
        var arcCounts = new Dictionary<string, int>(StringComparer.Ordinal);
        foreach (string raw in reads)
        {
            string read = FoldToAcgt(raw);
            if (read.Length < k)
                continue;
            foreach (KeyValuePair<string, int> entry in read.AsSpan().CountKmersSpan(k))
            {
                kmers.Add(entry.Key);
                kmers.Add(ReverseComplement(entry.Key));
                kmerCounts[entry.Key] = kmerCounts.GetValueOrDefault(entry.Key) + entry.Value;
            }

            if (read.Length > k)
            {
                foreach (KeyValuePair<string, int> entry in read.AsSpan().CountKmersSpan(k + 1))
                    arcCounts[entry.Key] = arcCounts.GetValueOrDefault(entry.Key) + entry.Value;
            }
        }

        var graph = new UnitigGraph(kmers, k, true, kmerCounts, arcCounts);
        if (clipTips)
            graph.ClipTipsMultiplicity(2 * k);
        graph = new UnitigGraph(graph.RemainingKmers(), k, true, kmerCounts, arcCounts);

        inputKmers = graph.RemainingKmers();
        return graph.ToVelvetGraph();
    }

    /// <summary>
    /// Runs <see cref="VelvetLocalCorrection"/> (<c>correctGraphLocally</c>) on the explicit graph of a read set: the nodes of <paramref name="markedIds"/> get status 1
    /// (the caller's marked area, in list order), <paramref name="uniqueIds"/> are unique pairs; returns the final status of every node and the graph snapshot.
    /// </summary>
    internal static (IReadOnlyList<(int Id, int Status)> Statuses, IReadOnlyList<string> Snapshot) RunExplicitLocalCorrection(
        IReadOnlyList<string> reads, int k, bool clipTips, int startId, IReadOnlyList<int> markedIds, IReadOnlyList<int> uniqueIds,
        int maxReadLength = 100, double maxDivergence = 0.2, int maxGaps = 3)
    {
        var graph = BuildExplicitGraph(reads, k, clipTips, out _);
        foreach (int id in uniqueIds)
        {
            graph.GetNode(id)!.Unique = true;
            graph.GetNode(id)!.Twin.Unique = true;
        }

        var marked = markedIds.Select(id => graph.GetNode(id)!).ToList();
        foreach (var node in marked)
            node.Status = 1;
        new VelvetLocalCorrection(graph, maxReadLength, maxDivergence, maxGaps).CorrectGraphLocally(graph.GetNode(startId)!, marked);
        var statuses = new List<(int, int)>();
        foreach (var node in graph.LiveNodes())
        {
            statuses.Add((node.Id, node.Status));
            statuses.Add((node.Twin.Id, node.Twin.Status));
        }

        return (statuses, graph.Snapshot());
    }
}
