namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    /// <summary>The Velvet node graph after the cleaning and cut-off stages of <c>run2.c</c> and its unique-node flags, what the Pebble rounds start from (test hook of the oracle).</summary>
    internal sealed record VelvetPebbleInput(VelvetGraph Graph, double ExpectedCoverage, double CoverageCutoff, bool[] Dubious);

    /// <summary>
    /// <c>run2.c</c> up to <c>readCoherentGraph</c> on a read set, with read tracking: the read-order graph (<see cref="VelvetReadGraphBuilder"/>), with <paramref name="cleanGraph"/> the Tour Bus
    /// (<c>correctGraph</c>: Tour Bus, <c>concatenateGraph</c>, <c>clipTipsHard</c>), <c>estimated_cov</c> for <c>-exp_cov auto</c> / <c>-cov_cutoff auto</c>, the cut-off removal that denounces dubious
    /// reads, <c>clipTipsHard</c>, <c>readCoherentGraph</c> (<c>isUniqueSolexa</c>, <c>renumberNodes</c>). Every <c>concatenateGraph</c> renumbers the nodes as Velvet's does.
    /// </summary>
    internal static VelvetPebbleInput PrepareVelvetPebbleGraph(
        IReadOnlyList<string> folded, int k, double? expectedCoverage, bool cleanGraph, double coverageCutoff, bool autoCoverageCutoff,
        int longReadStart = int.MaxValue, int longMultCutoff = 2, double longCoverageCutoff = -1, VelvetReferences? references = null,
        double maxCoverage = -1, bool conserveLong = false, VelvetRunReport? report = null, int minKmers = 0, bool emulatePackagedVelvetgUnguardedRead = false, VelvetReadOptions? options = null,
        int maxBranchLength = VelvetDefaultMaxBranchLength, double maxDivergence = VelvetDefaultMaxDivergence, int maxGapCount = VelvetDefaultMaxGapCount)
    {
        var graph = VelvetReadGraphBuilder.Build(folded, k, cleanGraph && !conserveLong, 2L * k, out _, out _, readTracking: true, longReadStart: longReadStart, references: references, options: options);
        graph.EmulatePackagedUnguardedRead = emulatePackagedVelvetgUnguardedRead;
        if (cleanGraph)
        {
            var tourBus = new VelvetCorrectedGraph(graph, maxBranchLength, maxDivergence, maxGapCount) { RenumberOnConcatenate = true, ConserveLong = conserveLong };
            tourBus.RunTourBus();
            graph.ConcatenateGraph(true);
            new VelvetCorrectedGraph(graph) { RenumberOnConcatenate = true, ConserveLong = conserveLong }.ClipTipsHard(2L * k);
            graph.SortAllArcs();   // run2.c: exportGraph(Graph2) after correctGraph sorts the arc lists in place (F1992), also when the file is not wanted
            if (report is { ExportFiles: true, Cleanup: not VelvetCleanup.VeryClean })
                report.Graph2Text = graph.ExportGraphText(folded.Count, options?.DoubleStrand ?? true);
        }

        double cov = expectedCoverage ?? graph.EstimatedCoverage();
        double cutoff = coverageCutoff;
        if (cutoff <= 0 && autoCoverageCutoff)
            cutoff = graph.EstimatedCoverage() / 2;   // run2.c: estimated_cov / 2 either way, taken on this graph before the cut-off removal
        var dubious = new bool[folded.Count];
        graph.RemovedNodeMinLength = minKmers;
        graph.RemovedNodeSink = report?.LowCoverageContigs;
        graph.RemoveLowCoverageNodes(cutoff, true, dubious);
        graph.RemoveLowLongCoverageNodes(longCoverageCutoff, dubious);
        graph.RemovedNodeSink = report?.HighCoverageContigs;
        graph.RemoveHighCoverageNodes(maxCoverage);   // run2.c: removeHighCoverageNodes (-max_coverage, negative = off)
        graph.RemovedNodeSink = null;
        if (cleanGraph)
            new VelvetCorrectedGraph(graph) { RenumberOnConcatenate = true, ConserveLong = conserveLong }.ClipTipsHard(2L * k);
        if (references is { Count: > 0 })
            graph.RemoveLowArcs(cutoff);   // run2.c: removeLowArcs when the first read set is a reference
        if (cov > 0)
            new VelvetReadCoherent(graph, folded, cov, longMultCutoff).Run();   // readCoherentGraph: identifyUniqueNodes, Rock Band over the long-read markers, renumberNodes

        return new VelvetPebbleInput(graph, cov, cutoff, dubious);
    }

    /// <summary>
    /// Velvet's Pebble on the node graph (<see cref="VelvetPebble"/>), the whole <c>velvetg</c> run on the read set: <see cref="PrepareVelvetPebbleGraph"/>, <c>createReadPairingArray</c>,
    /// <c>detachDubiousReads</c>, <c>activateGapMarkers</c>, 1 + (paired libraries) rounds of <c>exploitShortReadPairs</c>, <c>concatenateGraph</c>, then the contigs as
    /// <c>exportLongNodeSequences</c> writes them: nodes of at least <c>minContigKmerLength</c> k-mers (<c>run2.c</c>: k when the minimum contig length is below 2k, else length − k + 1),
    /// <c>expandNode</c> with N over the gap markers.
    /// </summary>
    internal static IReadOnlyList<string> RunVelvetPebble(
        IReadOnlyList<string> folded, IReadOnlyList<PebbleLibrary> libraries, int k, double? expectedCoverage, int minPairCount, double pairedExpFraction,
        int minContigLength, bool singleReadConnections, bool scaffolding, bool cleanGraph, double coverageCutoff, bool autoCoverageCutoff, bool localCorrection,
        int coverageMask = 0, int longReadStart = int.MaxValue, int longMultCutoff = 2, double longCoverageCutoff = -1, VelvetReferences? references = null,
        PebbleLongReadLibrary? longLibrary = null, double maxCoverage = -1, bool conserveLong = false, VelvetRunReport? report = null, bool emulatePackagedVelvetgUnguardedRead = false, VelvetReadOptions? options = null,
        int[]? shortSlot = null, int[]? longSlot = null,
        int maxBranchLength = VelvetDefaultMaxBranchLength, double maxDivergence = VelvetDefaultMaxDivergence, int maxGapCount = VelvetDefaultMaxGapCount)
    {
        int minKmers = minContigLength < 2 * k ? k : minContigLength - k + 1;
        var input = PrepareVelvetPebbleGraph(folded, k, expectedCoverage, cleanGraph, coverageCutoff, autoCoverageCutoff, longReadStart, longMultCutoff, longCoverageCutoff, references, maxCoverage, conserveLong, report, minKmers, emulatePackagedVelvetgUnguardedRead, options,
            maxBranchLength, maxDivergence, maxGapCount);
        var graph = input.Graph;
        VelvetPebble.Setup? setup = null;
        if (input.ExpectedCoverage > 0)
        {
            setup = CreatePebbleSetup(folded, libraries, input, minPairCount, pairedExpFraction, singleReadConnections, scaffolding, localCorrection, references?.Count ?? 0, longReadStart, longLibrary, shortSlot, longSlot);

            // detachDubiousReads
            for (int index = 0; index < folded.Count; index++)
            {
                if (!setup.Dubious[index] || setup.Categories[index] % 2 == 0)
                    continue;
                int pair = setup.Mates[index];
                setup.Categories[index] = setup.Categories[index] / 2 * 2;
                if (pair >= 0)
                    setup.Categories[pair] = setup.Categories[pair] / 2 * 2;
            }

            graph.ActivateGapMarkers();
            int rounds = 1 + libraries.Count(l => l.Pairs.Count > 0) + (longLibrary is { Pairs.Count: > 0 } ? 1 : 0);   // run2.c: pebbleRounds += pairedCategories
            // run2.c: -max_branch_length / -max_divergence / -max_gap_count also set the local correction (setLocalMax*)
            setup.MaxBranchLength = maxBranchLength;
            setup.MaxDivergence = maxDivergence;
            setup.MaxGapCount = maxGapCount;
            var pebble = new VelvetPebble(graph, setup);
            for (; rounds > 0; rounds--)
                pebble.ExploitShortReadPairs();
        }

        graph.ConcatenateGraph(true);
        if (references is { Count: > 0 })
            graph.RemoveLowCoverageReferenceNodes(input.CoverageCutoff, longCoverageCutoff);   // run2.c: removeLowCoverageReferenceNodes after the final concatenateGraph
        if (report != null)
            CollectVelvetReadUsage(graph, minKmers, folded.Count, report);
        if (report is { ExportFiles: true })
        {
            var exportSetup = setup ?? CreatePebbleSetup(folded, libraries, input, minPairCount, pairedExpFraction, singleReadConnections, scaffolding, localCorrection, references?.Count ?? 0, longReadStart, longLibrary, shortSlot, longSlot);
            report.StatsText = graph.ExportStatsText(exportSetup.Categories);
            report.LastGraphText = report.Cleanup == VelvetCleanup.None ? graph.ExportGraphText(folded.Count, options?.DoubleStrand ?? true) : null;
            report.AmosText = graph.ExportAmosText(folded, exportSetup.Categories, exportSetup.InsertLength, exportSetup.InsertDeviation, minKmers);
            if (references is { Count: > 0 } && report.ReferenceHeaders is { } headers)
                report.AlignmentsText = graph.ExportAlignmentsText(minKmers, VelvetReferenceCoordinate.FromFastaHeaders(headers));
        }

        return ExportVelvetContigs(graph, minKmers, coverageMask);
    }

    /// <summary>
    /// The deviation <c>run2.c</c> stores for a library: the given one (−1 when not given), replaced by insert / 10 when the insert length is
    /// above −1 and the deviation is negative (only the long library, whose options velvetg does not sign-check, can give a negative one).
    /// </summary>
    private static long PebbleDeviation(double? insertLength, double? insertStdDev)
    {
        long insert = insertLength is { } i ? (long)i : -1;
        long deviation = insertStdDev is { } sd ? (long)sd : -1;
        return insert > -1 && deviation < 0 ? insert / 10 : deviation;
    }

    /// <summary>The <c>run2.c</c> read-set side of a Pebble run: categories (2 · library + 1 for a paired read), mates (<c>createReadPairingArray</c>), insert lengths and deviations (given ones; an unset one stays −1, a given insert length without deviation gets insert / 10).</summary>
    private static VelvetPebble.Setup CreatePebbleSetup(
        IReadOnlyList<string> folded, IReadOnlyList<PebbleLibrary> libraries, VelvetPebbleInput input, int minPairCount, double pairedExpFraction, bool singleReadConnections, bool scaffolding,
        bool localCorrection, int referenceCount, int longReadStart, PebbleLongReadLibrary? longLibrary, int[]? shortSlot = null, int[]? longSlot = null)
    {
        var setup = new VelvetPebble.Setup
        {
            Categories = new int[folded.Count],
            Mates = Enumerable.Repeat(-1, folded.Count).ToArray(),
            Dubious = input.Dubious,
            MinPairCount = minPairCount,
            PairedExpFraction = pairedExpFraction,
            SingleReads = singleReadConnections,
            ForceJumps = scaffolding,
            LocalCorrection = localCorrection,
        };
        int offset = referenceCount;
        for (int lib = 0; lib < libraries.Count; lib++)
        {
            var l = libraries[lib];
            setup.Auto[lib] = l.InsertLength is null;
            // run2.c: setInsertLengths gets both as given; only a given insert length without deviation gets insert / 10 (Coordinate
            // division). A deviation given without an insert length is kept: it weights the pairs of a library that cannot be estimated.
            setup.InsertLength[lib] = l.InsertLength is { } v ? (long)v : -1;
            setup.InsertDeviation[lib] = PebbleDeviation(l.InsertLength, l.InsertStdDev);
            setup.Shadow[lib] = l.MatePair;
            foreach (var (pairA, pairB) in l.Pairs)
            {
                int a = shortSlot is null ? pairA + offset : shortSlot[pairA], b = shortSlot is null ? pairB + offset : shortSlot[pairB];   // the library indexes the short reads, the references come first
                setup.Mates[a] = b;
                setup.Mates[b] = a;
                setup.Categories[a] = setup.Categories[b] = 2 * lib + 1;
            }

            if (l.UnpairedReads != null)
                foreach (int u in l.UnpairedReads)
                    setup.Categories[shortSlot is null ? u + offset : shortSlot[u]] = 2 * lib;   // a read without mate keeps its library (category / 2) but is never paired
        }

        // velveth -longPaired / velvetg -ins_length_long[_sd]: the long-read library is category 2 * CATEGORIES + 1, its insert length slot is CATEGORIES (an unset one is estimated like the others)
        if (longLibrary != null)
        {
            const int lib = PebbleMaxLibraries;
            setup.Auto[lib] = longLibrary.InsertLength is null;
            setup.InsertLength[lib] = longLibrary.InsertLength is { } v ? (long)v : -1;
            setup.InsertDeviation[lib] = PebbleDeviation(longLibrary.InsertLength, longLibrary.InsertStdDev);
            foreach (var (pairA, pairB) in longLibrary.Pairs)
            {
                int a = longSlot is null ? longReadStart + pairA : longSlot[pairA], b = longSlot is null ? longReadStart + pairB : longSlot[pairB];
                setup.Mates[a] = b;
                setup.Mates[b] = a;
                setup.Categories[a] = setup.Categories[b] = 2 * lib + 1;
            }
        }

        return setup;
    }

    /// <summary>
    /// <c>exportLongNodeSequences</c>: the node texts (first k characters from the twin descriptor, the rest from the descriptor), N over the gap markers, strand-canonical, longest first.
    /// With <paramref name="coverageMask"/> &gt; 0 and read tracking (<c>readStartsAreActivated</c>) the regions covered by fewer than that many reads are lower case (<c>-coverage_mask</c>,
    /// <see cref="VelvetCoverageMask"/>; the public entry points default to Velvet's 1, 0 = off); a contig is oriented by its upper-case text and its case mask follows it.
    /// </summary>
    internal static List<string> ExportVelvetContigs(VelvetGraph graph, int minKmers, int coverageMask = 0)
    {
        int k = graph.WordLength;
        Func<int, bool>? referenceTest = graph.ReferenceCount > 0 ? graph.IsReference : null;
        var contigs = new List<string>();
        foreach (var node in graph.LiveNodes())
        {
            if (node.Length < minKmers || node.Length < k)
                continue;
            var chars = graph.ExpandNode(node).ToCharArray();
            var gap = graph.GetGap(node);
            var mask = coverageMask > 0 && graph.ReadStartsActivated ? VelvetCoverageMask.CaseMask(FindLowCoverageRegions(graph, node, coverageMask, referenceTest), node.Length) : null;
            for (int position = k; position < chars.Length; position++)
            {
                long index = position - k + 1;
                while (gap != null && index >= gap.Position + gap.Length)
                    gap = gap.Next;
                if (gap != null && index >= gap.Position)
                    chars[position] = 'N';
                else if (mask != null && mask[index - 1])
                    chars[position] = SequenceCase.ToLowerAscii(chars[position]);
            }

            contigs.Add(CanonicalMasked(new string(chars)));
        }

        return contigs.OrderByDescending(c => c.Length).ThenBy(c => c, StringComparer.Ordinal).ToList();
    }

    /// <summary>The strand-canonical form of a text with case: the orientation is chosen on the upper-case letters (<see cref="CanonicalKmer"/>), the reverse complement keeps each position's case.</summary>
    private static string CanonicalMasked(string text)
    {
        if (!text.Any(char.IsAsciiLetterLower))
            return CanonicalKmer(text);
        string upper = SequenceCase.ToUpperAscii(text);
        string canonical = CanonicalKmer(upper);
        if (string.Equals(canonical, upper, StringComparison.Ordinal))
            return text;
        var reversed = new char[text.Length];
        for (int i = 0; i < text.Length; i++)
        {
            char c = text[text.Length - 1 - i];
            char comp = upper[text.Length - 1 - i] switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', var other => other };
            reversed[i] = char.IsAsciiLetterLower(c) ? SequenceCase.ToLowerAscii(comp) : comp;
        }

        return new string(reversed);
    }
}
