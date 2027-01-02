namespace Seqeron.Genomics.Alignment;

/// <summary>
/// Orientation of a SPAdes paired library (<c>io::LibraryOrientation</c>, <c>io/reads/orientation.hpp</c> <c>GetRCFlags</c>): which mate is reverse-complemented
/// when the library is read so that both mates lie on the same strand of the genome.
/// </summary>
public enum SpadesLibraryOrientation
{
    /// <summary><c>fr</c> (paired-end, the SPAdes default): the second mate is reverse-complemented, the first is used as given.</summary>
    ForwardReverse,
    /// <summary><c>rf</c>: the first mate is reverse-complemented.</summary>
    ReverseForward,
    /// <summary><c>ff</c>: both mates are used as given.</summary>
    ForwardForward,
    /// <summary><c>rr</c>: both mates are reverse-complemented.</summary>
    ReverseReverse
}

/// <summary>Type of a SPAdes paired library (<c>io::LibraryType</c>): which stages use it.</summary>
public enum SpadesLibraryType
{
    /// <summary><c>paired-end</c> (<c>--pe1-*</c>): graph construction, gap closing, insert size estimation, raw filtered paired index, DistanceEstimation, SimpleExtender / ScaffoldingPathExtender in PathExtend.</summary>
    PairedEnd,
    /// <summary><c>hq-mate-pairs</c> (<c>--hqmp1-*</c>): graph construction and the same read mapper as paired-end, but the raw paired index is neither filtered nor rounded
    /// (<c>pair_info_count.cpp</c>: "Only filter paired-end libraries"), DistanceEstimation and the gap closer skip it (<c>type() == PairedEnd</c>), PathExtend uses the raw index through the
    /// mate-pair scaffolding extender (<c>ExtensionChooser2015</c> over the unique-edge storages) and the <c>MatePairGapCloser</c>.</summary>
    HighQualityMatePairs,
    /// <summary><c>mate-pairs</c> (<c>--mp1-*</c>): as <see cref="HighQualityMatePairs"/> for the pair-info and PathExtend stages, but the reads are mapped by the BWA-mem mapper (<c>pair_info_count.cpp ChooseProperMapper</c>: "Mapping mate-pairs using BWA-mem
    /// mapper", <see cref="BwaMemIndex"/>) and are not graph-constructable: they take no part in the k-mer counting, the read length of the dataset, the coverage model or the mismatch correction of the graph.</summary>
    MatePairs,
    /// <summary><c>single</c> (<c>--s1</c>, <c>--s2</c>, ...): an unpaired-read library of its own; make it with <see cref="SpadesPairedLibrary.Unpaired"/>. Its reads take part in graph construction, are
    /// mapped on the final graph and drive a single-read path extender of their own (<c>PathExtendLauncher</c>: one <c>LongReadsExtensionChooser</c> extender per library).</summary>
    SingleReads
}

/// <summary>
/// A paired-end library for <see cref="SequenceAssembler.AssembleDeBruijnSpades"/> (SPAdes <c>--pe1-1/--pe1-2</c>, library type <c>paired-end</c>). The pairs are
/// the reads of the assembly input: by default the reads are consecutive mates (read 2i and read 2i + 1), otherwise the explicit
/// index <paramref name="Pairs"/>. Only a paired-end library activates the pair-dependent stages (SPAdes <c>GapClosing::run</c> skips itself without one).
/// </summary>
/// <param name="InsertSize">Mean insert size (&gt; 0), SPAdes <c>--pe1-ins</c>/library <c>insert size</c>; read by the later pair-info stages, not by the gap closer.</param>
/// <param name="InsertSizeDeviation">Insert size standard deviation (≥ 0), SPAdes library <c>insert size deviation</c>.</param>
/// <param name="Orientation">Library orientation (default <c>fr</c>).</param>
/// <param name="Pairs">Explicit (mate 1, mate 2) indices into the read list; <c>null</c> = consecutive mates: an odd number of reads is then rejected (spades.py "Unequal number of read-pairs") unless the last read is
/// listed in <see cref="SingleReadIndices"/>. With explicit pairs the reads in no pair are unpaired reads.</param>
/// <param name="Type">Library type (default paired-end); <see cref="SpadesLibraryType.HighQualityMatePairs"/> libraries take part in the pair-info and PathExtend stages only (graph construction uses their reads like any other).</param>
public sealed record SpadesPairedLibrary(
    double InsertSize, double InsertSizeDeviation = 0, SpadesLibraryOrientation Orientation = SpadesLibraryOrientation.ForwardReverse,
    IReadOnlyList<(int Read1, int Read2)>? Pairs = null, SpadesLibraryType Type = SpadesLibraryType.PairedEnd)
{
    /// <summary>Indices of the unpaired reads that belong to this library (<c>--pe1-s</c>, the orphans BayesHammer leaves in <c>corrected.yaml</c>). Reads that are in no pair and in no such list
    /// belong to the first paired-end library (as <c>spades.py -1 -2 -s</c>); without a paired-end library they are the single-read library of <c>spades.py -s</c>. A library's single reads
    /// take part in graph construction and count in its read length and total length, but not in its pairs.</summary>
    public IReadOnlyList<int>? SingleReadIndices { get; init; }

    /// <summary>Indices of the merged reads of this library (<c>spades.py --merged</c> / <c>--pe&lt;#&gt;-m</c>: read pairs already merged into one read; paired-end libraries only, with explicit
    /// <see cref="Pairs"/>, possibly empty). As SPAdes: they build the graph and count in the maximal and average read length of the graph stages, but not in the read length <c>spades.py</c>
    /// estimates for <c>-k</c> nor in the library's (unmerged) read length; pair information is taken from each as a pair of its first and last <i>unmerged-read-length</i> bases
    /// (<c>BinaryUnmergingPairedStream</c>); the gap closer and the mismatch corrector of <c>spades.py</c> do not read them. A library with merged reads must also have pairs or single reads.</summary>
    public IReadOnlyList<int>? MergedReadIndices { get; init; }

    /// <summary>The unpaired reads that are not listed in any <see cref="SingleReadIndices"/> are a library of their own (<c>spades.py --s1</c>) instead of the single reads of the first paired-end
    /// library (<c>-s</c> next to <c>-1 -2</c>, the default): they are then mapped on the final graph, drive the single-read path extender and do not count in the paired library's read length.</summary>
    public bool SeparateSingleReadLibrary { get; init; }

    /// <summary>An unpaired-read library of its own (<c>spades.py --s&lt;i&gt;</c>): <paramref name="readIndices"/> are its reads. Several of them stay several libraries (each with its own read paths and
    /// extender), in the order given. With such a library every paired library needs explicit <see cref="Pairs"/>.</summary>
    public static SpadesPairedLibrary Unpaired(IReadOnlyList<int> readIndices)
        => new(0) { Type = SpadesLibraryType.SingleReads, SingleReadIndices = readIndices ?? throw new ArgumentNullException(nameof(readIndices)) };
}

/// <summary>
/// The <c>gap_closer</c> block of <c>config.info</c> (ablab/spades v3.15.5 <c>assembler/configs/debruijn/config.info</c>): the stage
/// (<c>projects/spades/gap_closer.cpp</c>, <c>GapClosing::run</c>) closes short gaps between dead-end tips with the pairs of the paired-end library.
/// </summary>
public sealed record SpadesGapCloserOptions
{
    /// <summary><c>gap_closer_enable</c> (true). With a paired library and a true value the stages below run; also gates the early tip clipper (<c>construction.cpp</c>: <c>!gap_closer_enable</c>).</summary>
    public bool Enabled { get; init; } = true;

    /// <summary><c>gap_closer.minimal_intersection</c> (10): the smallest overlap of two tips that is accepted. With k not larger than it no gap is tried (the stage only compresses the graph):
    /// the <c>VERIFY(min_intersection_ &lt; g_.k())</c> of the reference is an <c>assert</c> that release builds compile out, and <c>ProcessPair</c> loops over gaps 1 .. k − minimal_intersection.</summary>
    public int MinimalIntersection { get; init; } = 10;

    /// <summary><c>gap_closer.weight_threshold</c> (2.0): minimal number of read pairs between two tips.</summary>
    public double WeightThreshold { get; init; } = 2.0;

    /// <summary><c>gap_closer.max_dist_to_tip</c> (5000): the depth of the tip neighbourhood searched backwards from a dead-end edge.</summary>
    public int MaxDistToTip { get; init; } = 5000;

    /// <summary><c>avoid_rc_connections</c> (true): a tip is never joined to its own conjugate or itself.</summary>
    public bool AvoidRcConnections { get; init; } = true;

    /// <summary><c>gap_closer.before_raw_simplify</c> (true): the <c>early_gapcloser</c> before <c>RawSimplification</c> (initial cleaning). With <see cref="BeforeSimplify"/> also true both stages run (the <c>VERIFY</c> of <c>pipeline.cpp</c> that excludes it is compiled out of release builds).</summary>
    public bool BeforeRawSimplify { get; init; } = true;

    /// <summary><c>gap_closer.before_simplify</c> (false): the <c>early_gapcloser</c> between <c>RawSimplification</c> and <c>Simplification</c>.</summary>
    public bool BeforeSimplify { get; init; }

    /// <summary><c>gap_closer.after_simplify</c> (true): the <c>late_gapcloser</c> after <c>Simplification</c>, before <c>SimplificationCleanup</c> (post simplification).</summary>
    public bool AfterSimplify { get; init; } = true;
}

public static partial class SequenceAssembler
{
    #region SPAdes GapCloser (GapCloserPairedIndexFiller + GapCloser)

    /// <summary>The mate pairs of a paired library as sequences on one strand (the reads after the <c>OrientationChanger</c>).</summary>
    /// <summary><c>is_graph_constructable</c>: the reads that take part in the graph construction, the coverage model, the read length and the mismatch correction: every read except those that belong to mate-pair (<c>--mp</c>) libraries only.</summary>
    private static IReadOnlyList<string> SpadesConstructionReads(IReadOnlyList<string> reads, IReadOnlyList<SpadesPairedLibrary> libraries)
    {
        if (!libraries.Any(l => l.Type == SpadesLibraryType.MatePairs)) return reads;
        var inMate = new bool[reads.Count];
        var inOther = new bool[reads.Count];
        foreach (var l in libraries)
        {
            var target = l.Type == SpadesLibraryType.MatePairs ? inMate : inOther;
            if (l.Type == SpadesLibraryType.SingleReads)
            {
                foreach (int i in l.SingleReadIndices!.Concat(l.MergedReadIndices ?? Array.Empty<int>())) inOther[i] = true;
                continue;
            }
            else if (l.Pairs == null)
            {
                for (int i = 0; i < reads.Count; i++) target[i] = true;
            }
            else
            {
                foreach (var (a, b) in l.Pairs) { target[a] = true; target[b] = true; }
            }

            // the whole library is or is not graph-constructable: its single and merged reads as well
            foreach (int i in (l.SingleReadIndices ?? Array.Empty<int>()).Concat(l.MergedReadIndices ?? Array.Empty<int>())) target[i] = true;
        }

        var kept = new List<string>(reads.Count);
        for (int i = 0; i < reads.Count; i++)
            if (!inMate[i] || inOther[i]) kept.Add(reads[i]);
        return kept;
    }

    /// <summary><c>SequencingLibrary::is_mate_pair</c>: hq-mate-pairs and mate-pairs.</summary>
    internal static bool IsSpadesMatePair(SpadesLibraryType type) => type is SpadesLibraryType.HighQualityMatePairs or SpadesLibraryType.MatePairs;

    private sealed record SpadesReadPairs(IReadOnlyList<(string First, string Second)> Pairs, SpadesLibraryType Type = SpadesLibraryType.PairedEnd)
    {
        /// <summary>The library's own single reads: their total length and the longest one.</summary>
        /// <summary>Per pair, the symbols the N trimming cut before the first mate and after the second one, in the library's orientation (<c>PairedRead::corrected_insert_size</c>); null = none.</summary>
        public IReadOnlyList<int>? TrimOffsets { get; init; }
        public long SingleNucleotides { get; init; }
        public int SingleMaxLength { get; init; }
        /// <summary>The library's own single reads.</summary>
        public IReadOnlyList<string> Singles { get; init; } = Array.Empty<string>();
        /// <summary>The library's merged reads and the symbols the N trimming cut before and after each (<c>SingleReadSeq</c> offsets).</summary>
        public IReadOnlyList<(string Read, int Left, int Right)> Merged { get; init; } = Array.Empty<(string, int, int)>();

        /// <summary><c>paired_binary_readers(..., include_merged)</c>: the pairs followed by every merged read unmerged into a pair (<c>BinaryUnmergingPairedStream::Convert</c>): its first and its last
        /// <paramref name="unmergedReadLength"/> (minus the trimmed offset) bases, on the same strand; a read trimmed by a whole read length gives an empty pair.</summary>
        public (IReadOnlyList<(string First, string Second)> Pairs, IReadOnlyList<int>? TrimOffsets) WithUnmerged(int unmergedReadLength)
        {
            if (Merged.Count == 0) return (Pairs, TrimOffsets);
            var pairs = Pairs.ToList();
            var trims = TrimOffsets?.ToList() ?? new List<int>(new int[Pairs.Count]);
            foreach (var (read, left, right) in Merged)
            {
                if (left >= unmergedReadLength || right >= unmergedReadLength)
                {
                    pairs.Add((string.Empty, string.Empty));
                    trims.Add(0);
                    continue;
                }

                pairs.Add((read[..Math.Min(read.Length, unmergedReadLength - left)], read[^Math.Min(read.Length, unmergedReadLength - right)..]));
                trims.Add(left + right);
            }

            return (pairs, trims);
        }
    }

    /// <summary><c>construction.cpp</c>: a graph-constructable library needs reads that are not merged.</summary>
    private const string MergedReadsOnly =
        "spades-core: Failed to determine read length for the library. Check that not only merged reads are present; add its pairs or single reads.";

    /// <summary>The libraries of one assembly call, validated: the first <paramref name="pairedLibrary"/> followed by <paramref name="additionalPairedLibraries"/> (the order of <c>--pe1</c>, <c>--pe2</c>, ...).</summary>
    private static IReadOnlyList<SpadesPairedLibrary> CollectSpadesLibraries(
        SpadesPairedLibrary? pairedLibrary, IReadOnlyList<SpadesPairedLibrary>? additionalPairedLibraries, int readCount)
    {
        var libraries = new List<SpadesPairedLibrary>();
        if (pairedLibrary != null) libraries.Add(pairedLibrary);
        if (additionalPairedLibraries != null)
        {
            foreach (var extra in additionalPairedLibraries)
                libraries.Add(extra ?? throw new ArgumentException("A paired library must not be null.", nameof(additionalPairedLibraries)));
        }

        bool hasSingleLibrary = libraries.Any(l => l.Type == SpadesLibraryType.SingleReads);
        foreach (var library in libraries)
        {
            if (library.Type == SpadesLibraryType.SingleReads)
            {
                if (library.Pairs != null || library.SingleReadIndices == null)
                    throw new ArgumentException("A single-read library has read indices and no pairs (SpadesPairedLibrary.Unpaired).", nameof(pairedLibrary));
                if (library.SingleReadIndices.Any(i => i < 0 || i >= readCount))
                    throw new ArgumentOutOfRangeException(nameof(pairedLibrary), "A single-read index refers to a read that does not exist.");
                if (library.MergedReadIndices is { Count: > 0 } singleMerged)
                {
                    if (singleMerged.Any(i => i < 0 || i >= readCount))
                        throw new ArgumentOutOfRangeException(nameof(pairedLibrary), "A merged-read index refers to a read that does not exist.");
                    if (library.SingleReadIndices.Count == 0)
                        throw new ArgumentException(MergedReadsOnly, nameof(pairedLibrary));
                }

                continue;
            }

            if (hasSingleLibrary && library.Pairs == null)
                throw new ArgumentException("With a single-read library the pairs of every paired library must be explicit.", nameof(pairedLibrary));
            if (!(library.InsertSize > 0) || double.IsInfinity(library.InsertSize))
                throw new ArgumentOutOfRangeException(nameof(pairedLibrary), library.InsertSize, "The insert size must be positive.");
            if (!(library.InsertSizeDeviation >= 0) || double.IsInfinity(library.InsertSizeDeviation))
                throw new ArgumentOutOfRangeException(nameof(pairedLibrary), library.InsertSizeDeviation, "The insert size deviation must not be negative.");
            if (!Enum.IsDefined(library.Type))
                throw new ArgumentOutOfRangeException(nameof(pairedLibrary), library.Type, "Unknown library type.");
            if (!Enum.IsDefined(library.Orientation))
                throw new ArgumentOutOfRangeException(nameof(pairedLibrary), library.Orientation, "Unknown library orientation.");
            if (library.Pairs != null)
                foreach (var (a, b) in library.Pairs)
                    if (a < 0 || b < 0 || a >= readCount || b >= readCount)
                        throw new ArgumentOutOfRangeException(nameof(pairedLibrary), "A pair refers to a read that does not exist.");
            if (library.MergedReadIndices is { Count: > 0 } merged)
            {
                // "merged reads" of a --dataset YAML library (the command line has --merged / --pe<#>-m only): spades-core takes them for every library type
                if (library.Pairs == null)
                    throw new ArgumentException("A library with merged reads needs explicit Pairs (an empty list when it has no pairs).", nameof(pairedLibrary));
                if (merged.Any(i => i < 0 || i >= readCount))
                    throw new ArgumentOutOfRangeException(nameof(pairedLibrary), "A merged-read index refers to a read that does not exist.");
                // construction.cpp reads the graph-constructable libraries only: a --mp library of merged reads alone is accepted
                if (library.Type != SpadesLibraryType.MatePairs && library.Pairs.Count == 0 && library.SingleReadIndices is not { Count: > 0 })
                    throw new ArgumentException(MergedReadsOnly, nameof(pairedLibrary));
            }
        }

        if (libraries.Any(l => l.MergedReadIndices is { Count: > 0 }))
        {
            var taken = new HashSet<int>(libraries.SelectMany(l => (l.Pairs ?? Array.Empty<(int, int)>()).SelectMany(p => new[] { p.Item1, p.Item2 }).Concat(l.SingleReadIndices ?? Array.Empty<int>())));
            if (libraries.SelectMany(l => l.MergedReadIndices ?? Array.Empty<int>()).Any(i => !taken.Add(i)))
                throw new ArgumentException("A merged read must not also be a mate, a single read or a merged read of another library.", nameof(pairedLibrary));
        }

        // spades.py: paired_readers.cpp stops with "Unequal number of read-pairs detected" (an odd --12 file crashes spades-core, 3.15.5)
        if (readCount % 2 != 0 && libraries.Any(l => l.Type != SpadesLibraryType.SingleReads && l.Pairs == null)
            && !libraries.Any(l => l.SingleReadIndices?.Contains(readCount - 1) ?? false))
            throw new ArgumentException($"Unequal number of read-pairs: a paired library without explicit pairs takes the reads as consecutive mates, but {readCount} is odd. "
                + "Give every mate pair explicitly (the reads in no pair are then unpaired reads) or an even number of reads.", nameof(pairedLibrary));

        RequireSpadesNonMatePairLibrary(libraries, readCount);
        return libraries;
    }

    /// <summary>
    /// <c>spades.py</c> (<c>support.check_dataset_reads</c> / <c>options_processing.check_options_for_mp</c>: "you should specify at least one unpaired, paired-end, or high-quality mate-pairs library!"): a dataset
    /// whose only reads belong to <c>--mp</c> libraries is rejected (verified: <c>spades.py --only-assembler --mp1-1 a --mp1-2 b --mp1-rf</c> exits with this error; with a <c>-s</c> or <c>--hqmp</c> library it is accepted).
    /// </summary>
    private static void RequireSpadesNonMatePairLibrary(IReadOnlyList<SpadesPairedLibrary> libraries, int readCount)
    {
        if (libraries.Count == 0 || readCount == 0 || libraries.Any(l => l.Type != SpadesLibraryType.MatePairs)) return;
        var used = new HashSet<int>();
        foreach (var library in libraries)
        {
            if (library.Pairs != null)
                foreach (var (a, b) in library.Pairs) { used.Add(a); used.Add(b); }
            else
                for (int i = 0; i + 1 < readCount; i += 2) { used.Add(i); used.Add(i + 1); }
        }

        if (used.Count >= readCount)
            throw new ArgumentException("spades.py: you should specify at least one unpaired, paired-end, or high-quality mate-pairs library! (the only libraries are --mp mate-pairs libraries)", "libraries");
    }

    /// <summary>One library as mate pairs on one strand (the reads after the <c>OrientationChanger</c>).</summary>
    private static SpadesReadPairs BuildSpadesReadPairs(IReadOnlyList<string> folded, SpadesPairedLibrary library, IReadOnlyList<(int Left, int Right)>? trims = null)
    {
        bool rcLeft = library.Orientation is SpadesLibraryOrientation.ReverseForward or SpadesLibraryOrientation.ReverseReverse;
        bool rcRight = library.Orientation is SpadesLibraryOrientation.ForwardReverse or SpadesLibraryOrientation.ReverseReverse;
        var pairs = new List<(string, string)>();
        void Add(int a, int b)
            => pairs.Add((rcLeft ? ReverseComplement(folded[a]) : folded[a], rcRight ? ReverseComplement(folded[b]) : folded[b]));
        if (library.Pairs == null)
        {
            for (int i = 0; i + 1 < folded.Count; i += 2) Add(i, i + 1);
        }
        else
        {
            foreach (var (a, b) in library.Pairs) Add(a, b);
        }

        if (trims == null) return new SpadesReadPairs(pairs, library.Type);
        // a reverse-complemented mate swaps its offsets
        var indices = library.Pairs ?? Enumerable.Range(0, folded.Count / 2).Select(i => (2 * i, 2 * i + 1)).ToList();
        return new SpadesReadPairs(pairs, library.Type)
        {
            TrimOffsets = indices.Select(p => (rcLeft ? trims[p.Item1].Right : trims[p.Item1].Left) + (rcRight ? trims[p.Item2].Left : trims[p.Item2].Right)).ToList(),
        };
    }

    private static IReadOnlyList<SpadesReadPairs>? BuildSpadesReadPairs(IReadOnlyList<string> folded, IReadOnlyList<SpadesPairedLibrary> libraries, IReadOnlyList<(int Left, int Right)>? trims = null)
        => libraries.Count == 0 ? null : libraries.Select(l => BuildSpadesReadPairs(folded, l, trims)).ToList();

    private sealed partial class SpadesGraph
    {
        /// <summary>
        /// One <c>GapClosing::run</c> (<c>projects/spades/gap_closer.cpp</c>, v3.15.5) on the graph for the single paired-end library: the tip neighbourhood map
        /// (<c>GapCloserPairedIndexFiller::PrepareTipMap</c>), the pairs of reads whose first mate maps into the neighbourhood of a dead-end tip and whose second mate maps (on the
        /// conjugate strand) into the neighbourhood of a dead-start tip (<c>ProcessPairedRead</c>, mapped by the <c>BasicSequenceMapper</c> over an index of the tip-area edges only),
        /// and <c>GapCloser::CloseShortGaps</c>.
        /// </summary>
        public void CloseGaps(SpadesGapCloserOptions o, IReadOnlyList<SpadesReadPairs> libraries)
        {
            // GapClosing::run: the stage loops over the paired-end libraries in order; the tip paired index is cleared per library (StartProcessLibrary) and the gaps are closed after every library
            foreach (var library in libraries)
                if (library.Type == SpadesLibraryType.PairedEnd)         // GapClosing::run skips every other library type
                    CloseGaps(o, library);
        }

        private void CloseGaps(SpadesGapCloserOptions o, SpadesReadPairs library)
        {
            int k1 = _k + 1;
            var tipMap = PrepareTipMap(o.MaxDistToTip);
            if (tipMap.Count == 0) return;      // "No tips in graph, skipping gap closer"

            // index of the k+1-mers of the tip area (EdgeIndex::Refill: canonical k-mers, so the conjugates are reachable too): one dictionary over the edges and their conjugates
            var indexed = new SortedSet<int>();
            foreach (int e in tipMap.Keys)
            {
                indexed.Add(e);
                indexed.Add(Conj(e));
            }

            var index = FillEdgeIndex(indexed);        // a (k+1)-mer met twice in the tip area is not indexed

            // GapCloserPairedIndexFiller::ProcessPairedRead: raw points (0, 1.0) of the pair (e1, e2), stored with the conjugate pair (PairedInfoIndex: both directions, self-conjugate pairs twice)
            var weight = new Dictionary<(int, int), double>();
            void AddWeight((int, int) key, double w) => weight[key] = weight.GetValueOrDefault(key) + w;
            // the reads are mapped in parallel (the graph is only read); the weights are accumulated afterwards in the pair order
            var paths = new (List<(int edge, int initStart, int initEnd, int mapStart, int mapEnd)> First, List<(int edge, int initStart, int initEnd, int mapStart, int mapEnd)>? Second)[library.Pairs.Count];
            Parallel.For(0, paths.Length, i =>
            {
                var (r1, r2) = library.Pairs[i];
                var first = MapSequence(r1, k1, index);
                // the second mate only matters when the first one reaches a tip
                paths[i] = (first, first.Exists(p => tipMap.ContainsKey(p.edge)) ? MapSequence(r2, k1, index) : null);
            });
            foreach (var (path1, path2) in paths)
            {
                if (path2 == null) continue;
                foreach (var p1 in path1)
                {
                    if (!tipMap.TryGetValue(p1.edge, out int e1)) continue;
                    foreach (var p2 in path2)
                    {
                        if (!tipMap.TryGetValue(Conj(p2.edge), out int inTip)) continue;
                        int e2 = Conj(inTip);
                        (int, int) sp = (e1, e2), cp = (Conj(e2), Conj(e1));
                        if (sp == cp)
                        {
                            AddWeight(sp, 2);
                        }
                        else
                        {
                            AddWeight(sp, 1);
                            AddWeight(cp, 1);
                        }
                    }
                }
            }

            var byFirst = new SortedDictionary<int, SortedDictionary<int, double>>();
            foreach (var ((a, b), w) in weight)
            {
                if (!byFirst.TryGetValue(a, out var inner)) byFirst[a] = inner = new SortedDictionary<int, double>();
                inner[b] = w;
            }

            // GapCloser::CloseShortGaps over a SmartEdgeIterator (ascending edge ids; edges added on the way have no paired information)
            foreach (int first in EdgeIds.ToList())
            {
                if (!Exists(first) || !byFirst.TryGetValue(first, out var seconds)) continue;
                foreach (var (second, w) in seconds)
                {
                    if (first == second) continue;
                    if (!Exists(second) || OutCount(En(first)) != 0 || InCount(St(second)) != 0) continue;
                    if (XMath.Ls((float)w, (float)o.WeightThreshold)) continue;     // math::ls(point.weight, weight_threshold), both DEWeight (float)
                    if (ClosePair(first, second, o))
                        break;
                }
            }

            CompressAllVertices();
        }

        /// <summary><c>PrepareTipMap</c>: every edge that leads into a dead end maps to itself; walking backwards over the edges that are the only continuation of their start vertex, up to <paramref name="maxDist"/>.</summary>
        private Dictionary<int, int> PrepareTipMap(int maxDist)
        {
            var map = new Dictionary<int, int>();
            foreach (int edge in EdgeIds.ToList())
            {
                if (OutCount(En(edge)) != 0) continue;
                map.TryAdd(edge, edge);
                var stack = new Stack<(int edge, long dist)>();
                stack.Push((edge, 0));
                while (stack.Count > 0)
                {
                    var (cur, dist) = stack.Pop();
                    SpadesVertex start = St(cur);
                    dist += Length(cur);
                    if (OutCount(start) != 1 || dist > maxDist) continue;
                    foreach (int e in Ins(start))
                    {
                        map.TryAdd(e, edge);
                        stack.Push((e, dist));
                    }
                }
            }

            return map;
        }

        /// <summary><c>GapCloser::ProcessPair</c> with <c>hamming_dist_bound</c> 0 (the only value the stage passes), so <c>HandlePositiveHammingDistanceCase</c> is never reached.</summary>
        private bool ClosePair(int first, int second, SpadesGapCloserOptions o)
        {
            int k = _k;
            if (o.AvoidRcConnections && (first == Conj(second) || first == second)) return false;
            string seq1 = _edges[first].Seq, seq2 = _edges[second].Seq;
            for (int gap = 1; gap <= k - o.MinimalIntersection; gap++)
            {
                int overlap = k - gap;
                if (string.CompareOrdinal(seq1, seq1.Length - overlap, seq2, 0, overlap) != 0) continue;

                // complexity check: no perfect poly-nucleotide overlap at the minimal overlap, at most 80 % identical nucleotides at k - 1
                string oseq = seq1.Substring(seq1.Length - overlap);
                var counts = new int[4];
                foreach (char c in oseq) counts[NuclCode(c)]++;
                double ratio = 0.8 + 0.2 * (gap - 1) / (double)((ulong)(k - o.MinimalIntersection) - 1UL);
                if (XMath.Gr(counts.Max(), ratio * overlap)) return false;

                if (overlap == k) return false;       // "Tried to close zero gap" (unreachable: gap >= 1)
                string newSeq = string.Concat(seq1.AsSpan(seq1.Length - k), seq2.AsSpan(overlap, k - overlap));
                FireAdd(AddPair(En(first), St(second), newSeq, 0));
                return true;
            }

            return false;
        }
    }

    #endregion
}
