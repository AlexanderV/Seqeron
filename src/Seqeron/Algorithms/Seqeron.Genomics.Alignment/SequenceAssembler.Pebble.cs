namespace Seqeron.Genomics.Alignment;

/// <summary>
/// Orientation of a read-pair library as Velvet expects it (Velvet manual 4.1.2 "Concerning read orientation": paired-end reads come from opposite
/// strands facing each other; reads "from circularisation (i.e. from the same strand)" must have the first read of each pair replaced by its reverse
/// complement before <c>velveth</c>).
/// </summary>
public enum ReadPairOrientation
{
    /// <summary>Inward facing pair (paired-end, forward-reverse); the reads are used as given.</summary>
    ForwardReverse,
    /// <summary>Same-strand pair (circularised mate-pair library): the first read of each pair is replaced by its reverse complement.</summary>
    SameStrand
}

/// <summary>The kind of one sequence of the <c>Sequences</c> file in command-line order (<see cref="SequenceAssembler.ResolveRepeatsWithLibraries"/> <c>readOrder</c>, F1652).</summary>
public enum VelvetReadKind
{
    /// <summary>A read of <c>reads</c> (<c>-short</c> / <c>-shortPaired</c> / <c>-shortPaired2</c>).</summary>
    Short,

    /// <summary>A read of <c>longReads</c> (<c>-long</c> / <c>-longPaired</c>).</summary>
    Long,

    /// <summary>A sequence of <c>references</c>; these must come first (a leading <c>-reference</c> file).</summary>
    Reference,

    /// <summary>
    /// A <c>-reference</c> sequence that follows another read. <c>velveth</c> (<c>splayTable.c</c>, <c>inputSequenceIntoSplayTable</c> loop) counts only the LEADING references; when it reaches a reference behind a read it prints
    /// "Reference sequence placed after a non-reference read!" and <c>exit(0)</c>s, so the roadmap file ends there: this sequence and every sequence behind it are neither hashed nor part of the pre-graph (F1990). <c>velvetg</c>
    /// still reads them from the <c>Sequences</c> file and threads them through the graph (a long read behind it still lies on its nodes and counts in <c>long_nb</c>; short reads still add coverage), the late reference itself
    /// is a sequence without k-mers. Verified on 110 + 110 real rows.
    /// </summary>
    LateReference,
}

/// <summary>
/// A short-read library for <see cref="SequenceAssembler.ResolveRepeatsWithLibraries"/>
/// (Velvet read category: <c>-shortPaired</c> / <c>-shortPaired2</c>, <c>-ins_length[2]</c>, <c>-ins_length[2]_sd</c>, <c>-shortMatePaired[2]</c>).
/// </summary>
/// <param name="Pairs">Index pairs into the read list (mate 1, mate 2).</param>
/// <param name="InsertLength">Fragment length &gt; 0 (<c>-ins_length</c>); <c>null</c> = not given: Velvet then estimates it from the pairs whose two reads lie on one node (<c>estimateLibraryInsertLength</c> in <c>scaffold.c</c>, repeated at the start of every Pebble round on the current graph).</param>
/// <param name="InsertStdDev">Fragment length standard deviation &gt; 0 (<c>-ins_length_sd</c>); <c>null</c> = Velvet's default insert/10 (integer division) for a given insert length, the estimated deviation for an estimated one.</param>
/// <param name="MatePair">Velvet <c>-shortMatePaired yes</c> ("shadow" library): its pairs are projected in a separate pass after the paired-end connections and skipped where a clean, supported connection in the opposite orientation exists; the library joins the Pebble rounds from its own round on.</param>
/// <param name="Orientation">Read orientation of the library (see <see cref="ReadPairOrientation"/>).</param>
/// <param name="UnpairedReads">Indices into the read list of reads of this library that have no mate (F1993: a <c>-short2</c> read, or the lone last read of an odd <c>-shortPaired2</c> run): velvetg takes their library from the read category, so their coverage and the <c>stats.txt</c> read counts belong to this library, they just are never projected. null / empty = none.</param>
public sealed record PebbleLibrary(IReadOnlyList<(int Read1, int Read2)> Pairs, double? InsertLength, double? InsertStdDev,
    bool MatePair = false, ReadPairOrientation Orientation = ReadPairOrientation.ForwardReverse, IReadOnlyList<int>? UnpairedReads = null);

/// <summary>
/// The paired long reads of <see cref="SequenceAssembler.ResolveRepeatsWithLibraries"/> (<c>velveth -longPaired</c>, <c>velvetg -ins_length_long</c> / <c>-ins_length_long_sd</c>; Velvet category
/// 2 * CATEGORIES + 1, insert length slot CATEGORIES): pairs of the <c>longReads</c> list, projected by <c>projectFromLongRead</c>; the library does not count in the expected number of connections
/// (<c>testConnection</c> sums the short libraries only) but adds one Pebble round (<c>pairedCategories</c>).
/// </summary>
/// <param name="Pairs">Index pairs into the long-read list (mate 1, mate 2).</param>
/// <param name="InsertLength">Fragment length &gt; 0 (<c>-ins_length_long</c>); <c>null</c> = estimated from the pairs that lie on one node, as for the short libraries.</param>
/// <param name="InsertStdDev">Standard deviation &gt; 0 (<c>-ins_length_long_sd</c>); <c>null</c> = insert / 10 (integer division).</param>
public sealed record PebbleLongReadLibrary(IReadOnlyList<(int Read1, int Read2)> Pairs, double? InsertLength, double? InsertStdDev);

public static partial class SequenceAssembler
{
    #region Read-pair repeat resolution (Velvet Pebble)

    /// <summary>Velvet <c>CATEGORIES</c> (default build): number of short-read libraries.</summary>
    public const int PebbleMaxLibraries = 2;

    /// <summary>
    /// Resolves repeats of the de Bruijn graph with paired reads after Velvet's <b>Pebble</b> (Zerbino 2009; Velvet 1.2.10
    /// <c>shortReadPairs.c</c> <c>exploitShortReadPairs</c>, <c>scaffold.c</c> <c>buildScaffold</c>, <c>readCoherentGraph.c</c>
    /// <c>isUniqueSolexa</c>, opened as text). Opt-in: <see cref="AssembleDeBruijn(IReadOnlyList{string}, AssemblyParameters?)"/> is unchanged.
    /// <list type="number">
    /// <item><description><b>Nodes</b>: the unitigs of the double-stranded k-mer graph (each with its twin = reverse complement); node length is the number of k-mers.</description></item>
    /// <item><description><b>Unique nodes</b> (<c>isUniqueSolexa</c>): length &gt; 50 and <c>ln2/2 + L/(2E)·(E² − d²/2) &gt; 5</c> with <c>d</c> = total k-mer coverage / L and <c>E</c> = <paramref name="expectedCoverage"/> (Velvet <c>-exp_cov</c>, k-mer coverage).</description></item>
    /// <item><description><b>Read to node mapping</b> (<c>readToNode</c>): every read is placed on every node it lies on (read start: position, offset 0; read entering a node: position −1, offset = read index where the node starts).</description></item>
    /// <item><description><b>Connections</b> (<c>projectFromReadPair</c>, <c>projectFromSingleRead</c>, <c>createConnection</c>, <c>readjustConnection</c>): each unique node is connected to the nodes carrying the mates of its reads (paired count) and to the nodes the same read also lies on (direct count; <paramref name="singleReadConnections"/>), with distance = insert + position terms and variance-weighted merging; unreliable connections are dropped (<c>testConnection</c>: ≥ <paramref name="minPairCount"/> paired + direct and paired ≥ <paramref name="pairedExpFraction"/> of the expected count, summed over the libraries). Mate-pair ("shadow") libraries are projected in a second pass per library with the conflict test of <c>projectFromReadPair</c> (<c>doMatePairs</c>).</description></item>
    /// <item><description><b>Pebble</b> (<c>expandLongNode</c>): from every unique node and its twin, mark the nodes within insert distance (<c>markInterestingNodes</c>), pick the closest marked unique node (<c>findOppositeNode</c>), follow the priority path of marked nodes (<c>pathIsClear</c>) and absorb the path (<c>pushNeighbours</c>) — repeat nodes are copied into the extended node, the final unique node is merged and destroyed; iterate to convergence; with <paramref name="scaffolding"/> (Velvet <c>-scaffolding yes</c>, default) a node without a clear path is joined to its opposite node of smaller |id| through <c>max(distance − L/2 − L'/2, 10)</c> N (<c>pushNeighbours</c> <c>force_jumps</c>, <c>appendGap</c>; the opposite node's first k−1 bases are not repeated); the run is repeated for <c>1 + number of paired libraries</c> rounds (<c>run2.c</c> <c>pebbleRounds</c>); then 1-1 chains are concatenated (<c>concatenateGraph</c>).</description></item>
    /// </list>
    /// Mates are FR pairs (read 1 forward, read 2 on the opposite strand, as sequenced) unless the library says <see cref="ReadPairOrientation.SameStrand"/>; <paramref name="insertLength"/> is the fragment length (Velvet <c>-ins_length</c>).
    /// <para><b>Not modelled by this older string-graph model</b> (all of it exists in the faithful node/arc model <c>VelvetPebbleRun</c>, F760-F761): <c>correctGraphLocally</c> (local tip/bubble correction; it needs Velvet's explicit node/arc graph with arc multiplicities and per-arc marker lists), dubious-read denouncing, the incremental recentering of the local scaffold (<c>recenterNode</c>, <c>absorbExtensionInScaffold</c>; here the scaffold is rebuilt from the read mappings after each merge — reads that start in the first k−1 bases of a node joined through a gap jump are lost to later rebuilds), and long reads (Rock Band is <see cref="ResolveRepeatsWithLongReads"/>); connection / arc iteration order is ascending signed node id (Velvet's depends on its splay tree). Velvet 1.2.10 has no <c>-max_gap</c>/<c>MAX_GAP</c> parameter (<c>-max_gap_count</c> belongs to Tour Bus).</para>
    /// </summary>
    /// <param name="reads">Reads (non-ACGT folded to A).</param>
    /// <param name="pairs">Index pairs into <paramref name="reads"/> (mate 1, mate 2).</param>
    /// <param name="k">k-mer size (≥ 2; odd recommended so no k-mer is its own reverse complement).</param>
    /// <param name="insertLength">Fragment length &gt; 0.</param>
    /// <param name="insertStdDev">Fragment length standard deviation &gt; 0.</param>
    /// <param name="expectedCoverage">Velvet <c>-exp_cov</c> (k-mer coverage of unique regions, &gt; 0); <c>null</c> = <c>-exp_cov auto</c>: the length-weighted median node coverage of the unitig graph (<c>estimated_cov</c> in <c>graphStats.c</c>; taken before <c>-cov_cutoff</c>; with <paramref name="cleanGraph"/> after the full cleaning, Velvet takes it before <c>clipTipsHard</c>); a graph with a median of 0 skips Pebble as Velvet does.</param>
    /// <param name="minPairCount">Velvet <c>-min_pair_count</c> (default 5).</param>
    /// <param name="pairedExpFraction">Velvet <c>-paired_exp_fraction</c> (default 0.1).</param>
    /// <param name="minContigLength">Contigs shorter than this are dropped (default 0 = all nodes).</param>
    /// <param name="singleReadConnections">Velvet always projects single-read (direct) connections; <c>false</c> = the earlier pairs-only behaviour.</param>
    /// <param name="scaffolding">Velvet <c>-scaffolding</c> (default yes): gap jumps; <c>false</c> = the earlier behaviour without N gaps.</param>
    /// <param name="cleanGraph">Run Velvet's graph cleaning before Pebble (<c>run2.c</c>: tip clipping, <c>correctGraph</c> = Tour Bus, <c>clipTipsHard</c>; the same functions as <see cref="AssembleDeBruijn(IReadOnlyList{string}, AssemblyParameters?, bool, bool, int, double, bool, bool, int, double, int, bool, bool, bool, bool, bool)"/>); default false = the raw unitig graph of the earlier port.</param>
    /// <param name="coverageCutoff">Velvet <c>-cov_cutoff</c> (<c>removeLowCoverageNodesAndDenounceDubiousReads</c>; 0 = off). Reads on removed nodes simply no longer map (Velvet marks them dubious and detaches their pairs).</param>
    /// <param name="localCorrection">Velvet runs <c>correctGraphLocally</c> (<see cref="VelvetLocalCorrection"/>) at the start of every <c>expandLongNode</c> step; <c>false</c> = the earlier behaviour without it.</param>
    /// <param name="coverageMask">Velvet <c>-coverage_mask</c> (<c>graphStats.c</c> <c>exportLongNodeSequence</c>, <see cref="VelvetCoverageMask"/>): on the Velvet node graph the regions of a contig that fewer than this many read positions cover are written in lower case (default of <c>velvetg</c>: 1; here 0 = off, so contigs stay upper case as before). A contig is oriented by its upper-case text.</param>
    /// <param name="velvethHashLength">Opt-in <c>velveth</c> hash length (<see cref="VelvethHashLength"/>): k above 31 is reduced to 31, an even k is decremented. false (default) = k as given, an even k then needs <paramref name="velvetGraph"/> = false (the older string model).</param>
    /// <param name="maxCoverage">Velvet <c>-max_coverage</c> (<c>removeHighCoverageNodes</c>, node graph only): nodes whose coverage per k-mer (integer quotient) is above it are removed after the low-coverage removals; null (default) = off.</param>
    /// <param name="conserveLong">Velvet <c>-conserveLong yes</c> (node graph only): <c>clipTips_pg</c> is skipped and <c>clipTipsHard</c> keeps every node that carries a passage marker (long read or reference). Default false.</param>
    /// <returns>Contigs (strand-canonical, longest first).</returns>
    public static IReadOnlyList<string> ResolveRepeatsWithReadPairs(
        IReadOnlyList<string> reads, IReadOnlyList<(int Read1, int Read2)> pairs, int k, double insertLength,
        double insertStdDev, double? expectedCoverage, int minPairCount = 5, double pairedExpFraction = 0.1,
        int minContigLength = 0, bool singleReadConnections = true, bool scaffolding = true, bool cleanGraph = false, double coverageCutoff = 0,
        bool localCorrection = true, bool? velvetGraph = null, bool autoCoverageCutoff = false, int coverageMask = 0, bool velvethHashLength = false,
        double? maxCoverage = null, bool conserveLong = false)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentNullException.ThrowIfNull(pairs);
        if (velvethHashLength)
            k = VelvethHashLength(k);
        ValidateDeBruijnK(k);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(insertLength);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(insertStdDev);
        return ResolveRepeatsWithLibraries(reads, [new PebbleLibrary(pairs, insertLength, insertStdDev)], k, expectedCoverage,
            minPairCount, pairedExpFraction, minContigLength, singleReadConnections, scaffolding, cleanGraph, coverageCutoff, localCorrection, velvetGraph, autoCoverageCutoff, coverageMask,
            maxCoverage: maxCoverage, conserveLong: conserveLong);
    }

    /// <summary>
    /// Pebble with up to <see cref="PebbleMaxLibraries"/> libraries (the pair overload is <see cref="ResolveRepeatsWithReadPairs"/>) (Velvet categories 1 and 2: <c>-ins_length</c>/<c>-ins_length2</c>, <c>-shortMatePaired[2]</c>);
    /// an empty library list runs the single-read connections alone (<c>-ins_length</c> unset: no paired expectation). See the pair overload for the algorithm.
    /// <para><b>Long reads</b> (<paramref name="longReads"/>, Velvet node graph only): reads declared <c>velveth -long</c> are not counted into the coverage and have no read start but are tracked as passage markers (<see cref="VelvetGraph.NewPassageMarker"/>); <c>readCoherentGraph</c> (Rock Band, <see cref="VelvetReadCoherent"/>) bridges unique nodes with them (<paramref name="longMultCutoff"/> = <c>-long_mult_cutoff</c>, default 2) and Pebble projects their single-read connections (<c>projectFromLongRead</c>) and hands their markers on while it absorbs nodes (<c>concatenateLongReads</c>, <c>adjustLongReads</c>). They are numbered after <paramref name="reads"/> (<c>-short … -long …</c>); with <paramref name="longReadLibrary"/> (<c>-longPaired</c>) pairs of them are projected by <c>projectFromLongRead</c> with <c>-ins_length_long</c>. <paramref name="longCoverageCutoff"/> = <c>-long_cov_cutoff</c> (negative = off): nodes with long-read coverage per k-mer (integer quotient) below it are removed (<c>removeLowLongCoverageNodesAndDenounceDubiousReads</c>).</para>
    /// <para><b>Reference sequences</b> (<paramref name="references"/>, <c>velveth -reference</c>, R13, Velvet node graph only): the references come first in Velvet's read set; reads are annotated against the references' unique
    /// k-mers (<c>splayTable.c</c>), the references get pre-nodes, pre-markers and passage markers (no coverage, no arcs), the cut-offs spare nodes with a reference marker, Tour Bus does not merge two parallel reference paths
    /// (<c>pathContainsReference</c>), <c>removeLowArcs</c> and <c>removeLowCoverageReferenceNodes</c> act on <paramref name="coverageCutoff"/>. A character other than A, C, G, T in a reference is an N: the k-mers around an N run are not hashed.
    /// <paramref name="longReadLibrary"/> = <c>-longPaired</c> + <c>-ins_length_long</c> (<see cref="PebbleLongReadLibrary"/>); <paramref name="maxCoverage"/> = <c>-max_coverage</c>; <paramref name="conserveLong"/> = <c>-conserveLong yes</c>.
    /// All of these are opt-in, equal the real <c>velvetg</c> 1.2.10 on the frozen corpus (tools/review/oracles/B10/velvet_reference_real_oracle.py) and need <c>velvetGraph</c> true (odd k).</para>
    /// <para><b>Export-only outputs</b> (<paramref name="report"/>, node graph only, opt-in, F1192): a <see cref="VelvetRunReport"/> is filled with the contigs of <c>-exportFiltered yes</c> (nodes the cut-offs remove) and the read usage of <c>-unused_reads yes</c> / the "using u/n reads" line; the assembly is not influenced.</para>
    /// <para><b>Strand-specific data</b> (<paramref name="strandSpecific"/>, <c>velveth -strand_specific</c>, opt-in, F1250; node graph only): no k-mer is canonicalised (<c>splayTable.c</c>, <c>double_strand = false</c>); a read is hashed as it is, the second read of a pair (the <c>Read2</c> of the library pairs)
    /// as its reverse complement under the negated id; the reference k-mer table and the node k-mer table of <c>velvetg</c> hold the strand as written. <b>Mapped reads</b> (<paramref name="readMappings"/>, <c>velveth -sam</c> / <c>-bam</c>, opt-in, F1251; see <see cref="VelvetAlignmentReader"/>): per read the signed reference ids and 0-based start coordinates of its <c>M</c> lines; they let a read
    /// pick, among several occurrences of a k-mer in the <paramref name="references"/>, the one that lies where the alignment says (<c>getMostAppropriateHit</c> with <c>mapCount &gt; 0</c>); the last read of the set never has any (as in <c>splayTable.c</c>).</para>
    /// <para><b>Packaged velvetg quirk</b> (<paramref name="emulatePackagedVelvetgUnguardedRead"/>, opt-in, F1190; node graph only): the published <c>cleanUpRedundancy</c> guards <c>slowToFastMapping[finish - 1]</c> with <c>finish != 0</c>; the packaged velvetg 1.2.10 binary does not and reads the malloc header at index -1 for a slow node that is empty at the front (reads that start with an A^k stretch). true reproduces the binary; default false = the published text.</para>
    /// </summary>
    public static IReadOnlyList<string> ResolveRepeatsWithLibraries(
        IReadOnlyList<string> reads, IReadOnlyList<PebbleLibrary> libraries, int k, double? expectedCoverage,
        int minPairCount = 5, double pairedExpFraction = 0.1, int minContigLength = 0, bool singleReadConnections = true,
        bool scaffolding = true, bool cleanGraph = false, double coverageCutoff = 0, bool localCorrection = true, bool? velvetGraph = null,
        bool autoCoverageCutoff = false, int coverageMask = 0, bool velvethHashLength = false,
        IReadOnlyList<string>? longReads = null, int longMultCutoff = 2, double longCoverageCutoff = -1, IReadOnlyList<string>? references = null,
        PebbleLongReadLibrary? longReadLibrary = null, double? maxCoverage = null, bool conserveLong = false, VelvetRunReport? report = null,
        bool emulatePackagedVelvetgUnguardedRead = false, bool strandSpecific = false, IReadOnlyList<IReadOnlyList<(int ReferenceId, long Position)>?>? readMappings = null,
        IReadOnlyList<VelvetReadKind>? readOrder = null)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentNullException.ThrowIfNull(libraries);
        ArgumentOutOfRangeException.ThrowIfNegative(longMultCutoff);
        if (double.IsNaN(longCoverageCutoff))
            throw new ArgumentOutOfRangeException(nameof(longCoverageCutoff), longCoverageCutoff, "The long-read coverage cut-off must be a number (negative = off).");
        ArgumentOutOfRangeException.ThrowIfNegative(coverageMask);
        if (maxCoverage is { } maxCov && (double.IsNaN(maxCov) || maxCov < 0))
            throw new ArgumentOutOfRangeException(nameof(maxCoverage), maxCov, "The high-coverage cut-off must be a non-negative number (null = off).");
        if (velvethHashLength)
            k = VelvethHashLength(k);
        if (double.IsNaN(coverageCutoff) || coverageCutoff < 0)
            throw new ArgumentOutOfRangeException(nameof(coverageCutoff), coverageCutoff, "The coverage cut-off must be a non-negative number (0 = off).");
        ValidateDeBruijnK(k);
        if (expectedCoverage is { } ec)
            ArgumentOutOfRangeException.ThrowIfNegativeOrZero(ec);
        ArgumentOutOfRangeException.ThrowIfNegative(minPairCount);
        ArgumentOutOfRangeException.ThrowIfNegative(pairedExpFraction);
        ArgumentOutOfRangeException.ThrowIfNegative(minContigLength);
        if (libraries.Count > PebbleMaxLibraries)
            throw new ArgumentOutOfRangeException(nameof(libraries), $"At most {PebbleMaxLibraries} libraries (Velvet CATEGORIES).");
        foreach (var lib in libraries)
        {
            ArgumentNullException.ThrowIfNull(lib);
            ArgumentNullException.ThrowIfNull(lib.Pairs);
            if (lib.InsertLength is { } il)
            {
                ArgumentOutOfRangeException.ThrowIfNegativeOrZero(il);
                if (lib.InsertStdDev is null && (int)il / 10 < 1)
                    throw new ArgumentOutOfRangeException(nameof(libraries), "The default standard deviation insert/10 needs an insert length of at least 10.");
            }
            if (lib.InsertStdDev is { } isd)
                ArgumentOutOfRangeException.ThrowIfNegativeOrZero(isd);
            foreach (var (a, b) in lib.Pairs)
                if (a < 0 || b < 0 || a >= reads.Count || b >= reads.Count || a == b)
                    throw new ArgumentOutOfRangeException(nameof(libraries), "Pair indices must address two different reads.");
            if (lib.UnpairedReads != null)
                foreach (int u in lib.UnpairedReads)
                    if (u < 0 || u >= reads.Count)
                        throw new ArgumentOutOfRangeException(nameof(libraries), "UnpairedReads indices must address reads.");
        }

        if (longReadLibrary != null)
        {
            ArgumentNullException.ThrowIfNull(longReadLibrary.Pairs);
            if (longReads is not { Count: > 0 })
                throw new ArgumentException("A long-read library (velveth -longPaired) needs long reads.", nameof(longReadLibrary));
            if (longReadLibrary.InsertLength is { } longInsert)
            {
                ArgumentOutOfRangeException.ThrowIfNegativeOrZero(longInsert);
                if (longReadLibrary.InsertStdDev is null && (int)longInsert / 10 < 1)
                    throw new ArgumentOutOfRangeException(nameof(longReadLibrary), "The default standard deviation insert/10 needs an insert length of at least 10.");
            }

            if (longReadLibrary.InsertStdDev is { } longSd)
                ArgumentOutOfRangeException.ThrowIfNegativeOrZero(longSd);
            foreach (var (a, b) in longReadLibrary.Pairs)
                if (a < 0 || b < 0 || a >= longReads.Count || b >= longReads.Count || a == b)
                    throw new ArgumentOutOfRangeException(nameof(longReadLibrary), "Pair indices must address two different long reads.");
        }

        var folded = reads.Select(r => r == null ? string.Empty : FoldToAcgt(r)).ToList();
        foreach (var lib in libraries)
            if (lib.Orientation == ReadPairOrientation.SameStrand)
                foreach (var (a, _) in lib.Pairs)
                    folded[a] = ReverseComplement(folded[a]);
        int longReadStart = folded.Count;
        bool hasLong = longReads is { Count: > 0 };
        if (hasLong)
        {
            if (velvetGraph == false || (velvetGraph is null && k % 2 == 0))
                throw new ArgumentException("Long reads (velveth -long) are modelled on Velvet's node graph only (odd k, velvetGraph true); the older string model keeps its own Rock Band (ResolveRepeatsWithLongReads).", nameof(longReads));
            folded.AddRange(longReads!.Select(r => r == null ? string.Empty : FoldToAcgt(r)));
        }

        // velveth -reference: the reference sequences come first in the read set (splayTable.c stops hashing at a reference after another read, F1990: VelvetReadKind.LateReference, VelvetReadOptions.HashedCount); the pair indices keep addressing `reads`
        VelvetReferences? velvetReferences = null;
        int[]? shortSlot = null, longSlot = null;
        bool[]? longMask = null;
        int? hashedCount = null;
        if (references is { Count: > 0 })
        {
            if (velvetGraph == false || (velvetGraph is null && k % 2 == 0))
                throw new ArgumentException("Reference sequences (velveth -reference) are modelled on Velvet's node graph only (odd k, velvetGraph true).", nameof(references));
            velvetReferences = VelvetReferences.FromRaw(references.Select(r => r ?? string.Empty).ToList());
            if (readOrder is null)
            {
                folded.InsertRange(0, references.Select(r => r == null ? string.Empty : FoldToAcgt(r)));
                longReadStart += references.Count;
            }
        }

        if (readOrder is not null)
        {
            // F1652: the sequences in the order of the command line (read ids are file order); the pair indices of the libraries address `reads` / `longReads`, shortSlot / longSlot map them to the sequence index
            if (velvetGraph == false || (velvetGraph is null && k % 2 == 0))
                throw new ArgumentException("readOrder is modelled on Velvet's node graph only (odd k, velvetGraph true).", nameof(readOrder));
            int shortCount = reads.Count, longCount = longReads?.Count ?? 0, referenceCount = references?.Count ?? 0;
            if (readOrder.Count(x => x == VelvetReadKind.Short) != shortCount || readOrder.Count(x => x == VelvetReadKind.Long) != longCount || readOrder.Count(x => x == VelvetReadKind.Reference) != referenceCount)
                throw new ArgumentException("readOrder must hold one Short per read, one Long per long read and one Reference per reference.", nameof(readOrder));
            if (readOrder.Take(referenceCount).Any(x => x != VelvetReadKind.Reference))
                throw new ArgumentException("The references come first in the read set (a -reference file after another read is a LateReference).", nameof(readOrder));
            var shortsFolded = folded.Take(shortCount).ToList();
            var longsFolded = folded.Skip(shortCount).ToList();
            folded = [];
            shortSlot = new int[shortCount];
            longSlot = new int[longCount];
            var mask = new List<bool>();
            int si = 0, li = 0, ri = 0;
            foreach (var kind in readOrder)
            {
                switch (kind)
                {
                    case VelvetReadKind.Short: shortSlot[si] = folded.Count; folded.Add(shortsFolded[si++]); break;
                    case VelvetReadKind.Long: longSlot[li] = folded.Count; folded.Add(longsFolded[li++]); break;
                    case VelvetReadKind.Reference: folded.Add(FoldToAcgt(references![ri++] ?? string.Empty)); break;
                    default: folded.Add(string.Empty); break;
                }

                mask.Add(kind == VelvetReadKind.Long);
            }

            longMask = mask.ToArray();
            longReadStart = int.MaxValue;
            int firstLate = readOrder.ToList().IndexOf(VelvetReadKind.LateReference);
            hashedCount = firstLate < 0 ? null : firstLate;   // F1990
        }

        VelvetReadOptions? readOptions = null;
        if (strandSpecific || readMappings != null)
        {
            if (velvetGraph == false || (velvetGraph is null && k % 2 == 0))
                throw new ArgumentException("-strand_specific and the mapping information of -sam / -bam reads are modelled on Velvet's node graph only (odd k, velvetGraph true).", nameof(strandSpecific));
            if (readMappings != null && readMappings.Count != reads.Count)
                throw new ArgumentException("One mapping list (or null) per read is needed.", nameof(readMappings));
        }

        if ((strandSpecific || readMappings != null || libraries.Count > 1 || readOrder != null) && (velvetGraph ?? k % 2 == 1))
            readOptions = MakeVelvetReadOptions(libraries, longReadLibrary, readMappings, strandSpecific, velvetReferences?.Count ?? 0, longReadStart, folded.Count, shortSlot, longSlot, longMask, hashedCount);

        if ((maxCoverage != null || conserveLong || longReadLibrary != null) && (velvetGraph == false || (velvetGraph is null && k % 2 == 0)))
            throw new ArgumentException("-max_coverage, -conserveLong and -longPaired are modelled on Velvet's node graph only (odd k, velvetGraph true).", nameof(maxCoverage));

        if (velvetGraph ?? k % 2 == 1)
        {
            if (k % 2 == 0)
                throw new ArgumentOutOfRangeException(nameof(k), k, "The Velvet node graph needs an odd k (a palindromic k-mer would be its own reverse complement); velveth itself decrements an even k (run.c) - pass velvethHashLength: true for that.");
            return RunVelvetPebble(folded, libraries, k, expectedCoverage, minPairCount, pairedExpFraction, minContigLength, singleReadConnections, scaffolding,
                cleanGraph, coverageCutoff, autoCoverageCutoff, localCorrection, coverageMask, longReadStart, longMultCutoff, longCoverageCutoff, velvetReferences, longReadLibrary, maxCoverage ?? -1, conserveLong, report, emulatePackagedVelvetgUnguardedRead, readOptions, shortSlot, longSlot);
        }

        double cov;
        if (expectedCoverage is { } given)
            cov = given;
        else
        {
            // -exp_cov auto (run2.c): estimated_cov on the graph; 0 / -1 = no expected coverage, Velvet then resolves nothing
            cov = EstimateExpectedCoverage(BuildUnitigNodes(folded, k, 1.0, cleanGraph, 0), k);
            if (cov <= 0)
            {
                var plain = BuildUnitigNodes(folded, k, 1.0, cleanGraph, coverageCutoff);
                var chains = new Dictionary<int, string>();
                for (int i = 0; i < plain.Count; i++)
                    chains[i + 1] = plain[i].Seq;
                ConcatenateOneToOneChains(chains, k);
                return CanonicalContigs(chains, minContigLength);
            }
        }

        var state = new PebbleGraph(folded, libraries, k, cov, minPairCount, pairedExpFraction, singleReadConnections, scaffolding, cleanGraph, coverageCutoff, localCorrection);
        return state.Run(minContigLength);
    }

    /// <summary>The <see cref="VelvetReadOptions"/> of a read set: second reads of the pairs (<paramref name="strandSpecific"/>) and the mappings shifted behind the <paramref name="referenceCount"/> references.</summary>
    internal static VelvetReadOptions MakeVelvetReadOptions(
        IReadOnlyList<PebbleLibrary> libraries, PebbleLongReadLibrary? longReadLibrary, IReadOnlyList<IReadOnlyList<(int ReferenceId, long Position)>?>? readMappings,
        bool strandSpecific, int referenceCount, int longReadStart, int totalCount, int[]? shortSlot = null, int[]? longSlot = null, bool[]? longMask = null, int? hashedCount = null)
    {
        int Short(int i) => shortSlot is null ? referenceCount + i : shortSlot[i];
        int Long(int i) => longSlot is null ? longReadStart + i : longSlot[i];
        bool[]? second = null;
        if (strandSpecific)
        {
            // computeSecondInPair: the second read of every pair of an odd category (short libraries, the long-read library)
            second = new bool[totalCount];
            foreach (var lib in libraries)
                foreach (var (_, b) in lib.Pairs)
                    second[Short(b)] = true;
            if (longReadLibrary != null)
                foreach (var (_, b) in longReadLibrary.Pairs)
                    second[Long(b)] = true;
        }

        IReadOnlyList<(int, int)>[]? maps = null;
        if (readMappings != null)
        {
            maps = new IReadOnlyList<(int, int)>[totalCount];
            for (int i = 0; i < maps.Length; i++)
                maps[i] = [];
            for (int i = 0; i < readMappings.Count; i++)
                if (readMappings[i] is { Count: > 0 } list)
                    maps[Short(i)] = list.Select(m => (m.ReferenceId, checked((int)m.Position))).ToList();
            maps[^1] = [];   // splayTable.c stores a read's mapping count only when the next header line arrives: the last read of the set never has one
        }

        int[]? library = null;
        if (libraries.Count > 1)
        {
            library = new int[totalCount];
            for (int lib = 0; lib < libraries.Count; lib++)
            {
                foreach (var (a, b) in libraries[lib].Pairs)
                    library[Short(a)] = library[Short(b)] = lib;
                if (libraries[lib].UnpairedReads is { } unpaired)
                    foreach (int u in unpaired)
                        library[Short(u)] = lib;
            }
        }

        return new VelvetReadOptions(second, maps, library, longMask, hashedCount);
    }

    /// <summary>The short-read markers (<c>ShortReadMarker</c>: position and offset of the read's first k-mer on the node) of the unitig graph of <paramref name="reads"/> (test hook).</summary>
    internal static List<(int Node, int Read, int Position, int Offset)> PebbleReadMarkers(IReadOnlyList<string> reads, int k)
    {
        ValidateDeBruijnK(k);
        var folded = reads.Select(r => r == null ? string.Empty : FoldToAcgt(r)).ToList();
        return new PebbleGraph(folded, [], k, 1.0, 5, 0.1, true, true, false, 0, false).AllMarkers();
    }

    /// <summary>
    /// Velvet <c>estimated_cov</c> (<c>graphStats.c</c>, <c>-exp_cov auto</c>): the nodes (one per twin pair) sorted by coverage per k-mer
    /// (<c>getTotalCoverage / getNodeLength</c>, double), the first whose cumulative length reaches <c>(Σ length) / 2</c> (integer division) gives the result; 0 for an empty graph.
    /// </summary>
    internal static double EstimateExpectedCoverage(IReadOnlyList<(string Seq, long Cov, bool Unique)> nodes, int k)
    {
        if (nodes.Count == 0)
            return 0;
        var items = nodes.Select(n => (Length: (long)(n.Seq.Length - k + 1), n.Cov)).OrderBy(n => (double)n.Cov / n.Length).ToList();
        long half = items.Sum(n => n.Length) / 2;
        long sum = 0;
        foreach (var (length, cov) in items)
        {
            sum += length;
            if (sum >= half)
                return (double)cov / length;
        }

        return -1;
    }

    /// <summary>
    /// Velvet <c>projectFromSingleRead</c> (<c>scaffold.c</c>): the connections a read that lies on two nodes projects, as (from, to, distance, variance);
    /// <paramref name="nodeLength"/>/<paramref name="targetLength"/> are in k-mers, <paramref name="position"/>/<paramref name="offset"/> the read marker on
    /// <paramref name="node"/>, <paramref name="otherPosition"/>/<paramref name="otherOffset"/> the read occurrence on the node whose twin is <paramref name="target"/>
    /// (−1 = blurred marker), <paramref name="length"/> the read length in k-mers. Integer divisions as in C (<c>Coordinate</c>).
    /// </summary>
    private static long SquareOver16(long x) => x * x / 16;

    internal static List<(int From, int To, long Distance, double Variance)> ProjectSingleRead(
        int node, long nodeLength, int target, long targetLength, long position, long offset, long length, long otherPosition, long otherOffset)
    {
        var result = new List<(int, int, long, double)>();
        long distance = 0;
        double variance = 1;
        long nl2 = nodeLength / 2, tl2 = targetLength / 2, half = nl2 + tl2;
        if (position < 0) variance += SquareOver16(nodeLength);
        else distance += position - nl2;
        if (otherPosition < 0) variance += SquareOver16(targetLength);
        else distance += -otherPosition + tl2;
        if (otherOffset < 0 || offset < 0) variance += SquareOver16(length);
        else distance += otherOffset - offset;

        void Add(int a, int b, long d) => result.Add((a, b, d, variance));
        if (offset > 0 && otherOffset > 0)
        {
            if (offset < otherOffset && distance - nl2 - tl2 >= -10) Add(node, target, distance < half ? half : distance);
            else if (offset > otherOffset && -distance - nl2 - tl2 >= -10) Add(-node, -target, -distance < half ? half : -distance);
        }
        else if (offset > 0 && position > 0)
        {
            if (distance - offset > -nl2 && distance - offset + length > nl2) Add(node, target, half);
            else if (distance - offset < -nl2 && distance - offset + length < nl2) Add(-node, -target, half);
            else { Add(node, target, half); Add(-node, -target, half); }
        }
        else if (otherOffset > 0 && otherPosition > 0)
        {
            if (-distance - otherOffset > -tl2 && -distance - otherOffset + length > tl2) Add(-node, -target, half);
            if (-distance - otherOffset < -tl2 && -distance - otherOffset + length < tl2) Add(node, target, half);
            else { Add(node, target, half); Add(-node, -target, half); }
        }
        else { Add(node, target, half); Add(-node, -target, half); }
        return result;
    }

    /// <summary>Velvet Pebble working graph (see <see cref="ResolveRepeatsWithLibraries"/>).</summary>
    private sealed class PebbleGraph
    {
        private const int Backtrack = 100; // BACKTRACK_CUTOFF
        private sealed class Conn { public float D; public float V; public int Direct; public int Paired; public bool Clean; public Conn Copy() => (Conn)MemberwiseClone(); }

        private readonly List<string> _reads;
        private readonly int _k, _minPair;
        private readonly double _frac;
        private readonly bool _single, _jumps;
        private readonly int[] _libIns;
        private readonly double[] _libVar;
        private readonly double[] _libSd;
        private readonly bool[] _libShadow;
        private readonly bool[] _libAuto;
        private readonly IReadOnlyList<PebbleLibrary> _libs;
        private readonly bool _local;
        private Dictionary<string, int>? _arcCounts;
        private readonly int _pairedLibs;
        private int _round; // Velvet PEBBLE_ROUND_NUM during the projection (incremented before testConnection)
        private readonly Dictionary<int, string> _nodes = new();
        private readonly Dictionary<int, long> _cov = new();
        private readonly Dictionary<int, bool> _uniq = new();
        private readonly Dictionary<int, int> _mate = new();
        private readonly Dictionary<int, int> _lib = new();

        public PebbleGraph(List<string> reads, IReadOnlyList<PebbleLibrary> libs, int k, double expCov, int minPair, double frac,
            bool singleReads, bool jumps, bool cleanGraph, double coverageCutoff, bool localCorrection)
        {
            _reads = reads; _k = k; _minPair = minPair; _frac = frac; _single = singleReads; _jumps = jumps; _local = localCorrection; _libs = libs;
            // run2.c: an unset insert length stays -1 (estimated at every round start); a given one without deviation gets insert / 10 (Coordinate division)
            _libAuto = libs.Select(l => l.InsertLength is null).ToArray();
            _libIns = libs.Select(l => l.InsertLength is { } v ? (int)v : -1).ToArray();
            _libSd = libs.Select(l => l.InsertLength is null ? -1.0 : l.InsertStdDev ?? (int)l.InsertLength.Value / 10).ToArray();
            _libVar = _libSd.Select(x => x < 0 ? -1.0 : x * x).ToArray();
            _libShadow = libs.Select(l => l.MatePair).ToArray();
            _pairedLibs = libs.Count(l => l.Pairs.Count > 0);
            for (int li = 0; li < libs.Count; li++)
                foreach (var (a, b) in libs[li].Pairs) { _mate[a] = b; _mate[b] = a; _lib[a] = li; _lib[b] = li; }

            var built = BuildUnitigNodes(reads, k, expCov, cleanGraph, coverageCutoff);
            for (int i = 0; i < built.Count; i++)
            {
                int id = i + 1;
                _nodes[id] = built[i].Seq;
                _cov[id] = built[i].Cov;
                _uniq[id] = built[i].Unique;
            }
        }

        private string Seq(int i) => i > 0 ? _nodes[i] : ReverseComplement(_nodes[-i]);
        private int Len(int i) => Seq(i).Length - _k + 1;
        private bool U(int i) => _uniq.GetValueOrDefault(Math.Abs(i));
        private List<int> Ids() => _nodes.Keys.SelectMany(i => new[] { i, -i }).OrderBy(i => i).ToList();
        private List<int> Succs(int i)
        {
            string tail = Seq(i)[^(_k - 1)..];
            return Ids().Where(j => Seq(j).StartsWith(tail, StringComparison.Ordinal)).ToList();
        }

        /// <summary>
        /// The read markers of a node (Velvet <c>ShortReadMarker</c> annotation, <c>graphReConstruction.c</c> <c>fillUpGraph</c>): one marker per (read, node) with the node
        /// coordinate of the read's first k-mer on the node (<c>position</c>) and the index of that k-mer in the read (<c>offset</c>); a read that starts on the node has
        /// (position, 0), a read that enters it has (0, j) — it is <b>not</b> blurred — and only a read that meets the node in two separate runs keeps one marker with
        /// <c>position</c> −1 (<c>blurLastShortReadMarker</c>; the offset stays the first run's).
        /// </summary>
        private List<(int Read, int Pos, int Off)> Occurrences(int i)
        {
            var raw = RawOccurrences(i);
            var result = new List<(int Read, int Pos, int Off)>(raw.Count);
            for (int x = 0; x < raw.Count;)
            {
                int y = x + 1;
                while (y < raw.Count && raw[y].Read == raw[x].Read)
                    y++;
                if (y - x > 1)
                    result.Add((raw[x].Read, -1, raw[x].Off));
                else
                    result.Add((raw[x].Read, Math.Max(raw[x].Pos, 0), raw[x].Off));
                x = y;
            }

            return result;
        }

        private List<(int Read, int Pos, int Off)> RawOccurrences(int i)
        {
            string s = Seq(i);
            var o = new List<(int, int, int)>();
            for (int ri = 0; ri < _reads.Count; ri++)
            {
                string r = _reads[ri];
                if (r.Length < _k) continue;
                for (int p = 0; p + _k <= s.Length; p++)
                {
                    int m = Math.Min(r.Length, s.Length - p);
                    if (string.CompareOrdinal(s, p, r, 0, _k) == 0 && string.CompareOrdinal(s, p, r, 0, m) == 0) o.Add((ri, p, 0));
                }
                for (int j = 1; j + _k <= r.Length; j++)
                {
                    int m = Math.Min(r.Length - j, s.Length);
                    if (string.CompareOrdinal(s, 0, r, j, _k) == 0 && string.CompareOrdinal(s, 0, r, j, m) == 0) o.Add((ri, -1, j));
                }
            }
            return o;
        }

        private static float F32(double x) => (float)x;

        /// <summary>
        /// <c>estimateMissingInsertLengths</c> (<c>scaffold.c</c>): for the libraries without an insert length, every pair (the read of the lower index, as Velvet's
        /// <c>readPairs[readIndex] &lt; readIndex</c> skip) whose reads lie on one node as (X, −X) with both markers at a position &gt; 0 contributes
        /// <c>nodeLength + k − 1 − (pos − offset) − (pos' − offset')</c> (first match in node order); the median of the sorted observations is the insert length and the
        /// deviation is (long) sqrt of the mean squared distance to the median over observations in (0, 5·median), integer arithmetic, 1 for a zero variance
        /// (<c>estimateLibraryInsertLength</c>; the deviation is stored as an integer by <c>setInsertLengths</c>). Returns the libraries that were estimated.
        /// </summary>
        private List<int> EstimateMissingInsertLengths()
        {
            var estimated = new List<int>();
            if (!_libAuto.Any(x => x))
                return estimated;
            var ids = Ids();
            var readNodes = new Dictionary<int, List<(int Node, int Pos, int Off)>>();
            foreach (int i in ids)
                foreach (var (r, p, o) in Occurrences(i))
                {
                    if (!readNodes.TryGetValue(r, out var l)) readNodes[r] = l = new();
                    l.Add((i, p, o));
                }

            for (int li = 0; li < _libs.Count; li++)
            {
                if (!_libAuto[li])
                    continue;
                var obs = new List<long>();
                foreach (var (a, b) in _libs[li].Pairs)
                {
                    int read = Math.Min(a, b), mate = Math.Max(a, b);
                    if (!readNodes.TryGetValue(read, out var rl) || !readNodes.TryGetValue(mate, out var ml))
                        continue;
                    int x = 0, y = ml.Count - 1;
                    while (x < rl.Count && y >= 0)
                    {
                        if (rl[x].Node == -ml[y].Node)
                        {
                            if (rl[x].Pos > 0 && ml[y].Pos > 0)
                            {
                                obs.Add(Len(rl[x].Node) + _k - 1 - (rl[x].Pos - rl[x].Off) - (ml[y].Pos - ml[y].Off));
                                break;
                            }

                            x++;
                            y--;
                        }
                        else if (rl[x].Node < -ml[y].Node)
                            x++;
                        else
                            y--;
                    }
                }

                if (obs.Count == 0)
                    continue;
                obs.Sort();
                long median = obs[obs.Count / 2];
                long variance = 0;
                int counter = 0;
                foreach (long v in obs)
                    if (v > 0 && v < 5 * median)
                    {
                        variance += (v - median) * (v - median);
                        counter++;
                    }

                if (counter > 0)
                    variance /= counter;
                else
                {
                    variance = 0;
                    foreach (long v in obs)
                        variance += (v - median) * (v - median);
                    variance /= obs.Count;
                }

                if (variance == 0)
                    variance = 1;
                long sd = (long)Math.Sqrt(variance);
                _libIns[li] = (int)median;
                _libSd[li] = sd;
                _libVar[li] = sd * sd;
                estimated.Add(li);
            }

            return estimated;
        }

        /// <summary>
        /// <c>correctGraphLocally(node)</c> (<c>expandLongNode</c> calls it before every <c>findOppositeNode</c>): the working nodes become a <see cref="VelvetGraph"/> snapshot
        /// (descriptor = the sequence after its first k − 1 bases, coverage, unique flag; arcs = the (k − 1)-overlaps in ascending signed order with the multiplicity of the
        /// (k + 1)-mer of the arc in the reads, both strands, at least 1), the marked statuses are set on it, <see cref="VelvetLocalCorrection"/> runs over the marked list
        /// (newest first, as Velvet's linked list) and the resulting statuses (±10 for handicapped nodes) are copied back.
        /// </summary>
        private void CorrectLocally(int node, List<int> marked, Dictionary<int, int> status)
        {
            _arcCounts ??= CountArcKmers();
            int maxId = _nodes.Keys.Max();
            var graph = new VelvetGraph(maxId, _k);
            var vn = new Dictionary<int, VelvetGraph.Node>();
            foreach (int id in _nodes.Keys.OrderBy(x => x))
            {
                var pair = graph.AddNodePair(id, Seq(id)[(_k - 1)..], Seq(-id)[(_k - 1)..], _cov[id]);
                pair.Unique = pair.Twin.Unique = _uniq.GetValueOrDefault(id);
                vn[id] = pair;
                vn[-id] = pair.Twin;
            }

            var ids = Ids();
            foreach (int a in ids.OrderBy(Math.Abs).ThenBy(x => x < 0 ? 1 : 0))
            {
                string tail = Seq(a)[^_k..];
                foreach (int b in Succs(a))
                {
                    string w = tail + Seq(b)[_k - 1];
                    long m = _arcCounts.GetValueOrDefault(w) + _arcCounts.GetValueOrDefault(ReverseComplement(w));
                    graph.CreateArcWithMultiplicity(vn[a], vn[b], Math.Max(1, m));
                }
            }

            foreach (var (id, st) in status)
                if (vn.TryGetValue(id, out var vnode))
                    vnode.Status = st;
            var list = new List<VelvetGraph.Node>(marked.Count);
            for (int mi = marked.Count - 1; mi >= 0; mi--)
                list.Add(vn[marked[mi]]);
            new VelvetLocalCorrection(graph).CorrectGraphLocally(vn[node], list);
            foreach (int id in marked)
                status[id] = vn[id].Status;
        }

        private Dictionary<string, int> CountArcKmers()
        {
            var counts = new Dictionary<string, int>(StringComparer.Ordinal);
            foreach (string r in _reads)
                if (r.Length > _k)
                    foreach (var (w, n) in r.AsSpan().CountKmersSpan(_k + 1))
                        counts[w] = counts.GetValueOrDefault(w) + n;
            return counts;
        }

        private Dictionary<(int, int), Conn> BuildScaffold()
        {
            var ids = Ids();
            var occ = ids.ToDictionary(i => i, Occurrences);
            var readOcc = new Dictionary<int, List<(int Node, int Pos, int Off)>>();
            foreach (int i in ids)
                foreach (var (r, p, o) in occ[i])
                {
                    if (!readOcc.TryGetValue(r, out var l)) readOcc[r] = l = new();
                    l.Add((i, p, o));
                }
            var sc = new Dictionary<(int, int), Conn>();
            void Create(int a, int b, int direct, int paired, long dist, double var)
            {
                if (U(b) && b < a) return;
                if (!sc.TryGetValue((a, b), out var c))
                {
                    c = new Conn { D = F32(dist), V = F32(var), Direct = direct, Paired = paired };
                    sc[(a, b)] = c;
                    if (U(b)) sc[(b, a)] = c.Copy();
                }
                else
                {
                    c.Direct += direct; c.Paired += paired;
                    double nd = (var * c.D + dist * (double)c.V) / (var + c.V);
                    double nv = var * c.V / (var + c.V);
                    c.D = F32(nd); c.V = F32(nv);
                    if (U(b)) sc[(b, a)] = c.Copy();
                }
            }

            void ProjectPair(int a, int pos, int off, int lib, int mate, bool doMate)
            {
                foreach (var (t, tp, to) in ids.SelectMany(t => occ[t].Where(o => o.Read == mate).Select(o => (t, o.Pos, o.Off))))
                {
                    if (t == a || t == -a || (U(t) && t < a)) continue;
                    if (doMate && sc.TryGetValue((-a, -t), out var rev) && rev.Clean && rev.Paired + rev.Direct >= _minPair) continue;
                    long distance = _libIns[lib]; long variance = (long)_libVar[lib];
                    if (pos < 0) variance += (long)Len(a) * Len(a) / 16; else distance += pos - off - Len(a) / 2;
                    if (tp < 0) variance += (long)Len(t) * Len(t) / 16; else distance += tp - to - Len(t) / 2;
                    if (distance - Len(a) / 2 - Len(t) / 2 < -6 * Math.Sqrt(_libVar[lib])) continue;
                    if (distance < Len(a) / 2 + Len(t) / 2) distance = Len(a) / 2 + Len(t) / 2;
                    Create(a, t, 0, 1, distance, variance);
                }
            }

            void ProjectNode(int a, bool doMate, int thisCat)
            {
                if (!U(a)) return;
                foreach (var (ridx, pos, off) in occ[a])
                {
                    if (_single && !doMate && readOcc[ridx].Count > 1)
                    {
                        long length = _reads[ridx].Length - _k + 1;
                        foreach (var (t, tp, to) in readOcc[ridx])
                        {
                            int target = -t;
                            if (target == -a || target == a) continue;
                            foreach (var (f, d, dist, var) in ProjectSingleRead(a, Len(a), target, Len(target), pos, off, length, tp, to))
                                Create(f, d, 1, 0, dist, var);
                        }
                    }
                    if (!_mate.TryGetValue(ridx, out int mate)) continue;
                    int lib = _lib[ridx];
                    if (_libShadow[lib] && lib > _round) continue;
                    if (!_libShadow[lib] && !doMate) ProjectPair(a, pos, off, lib, mate, false);
                    else if (_libShadow[lib] && doMate && lib == thisCat) ProjectPair(a, pos, off, lib, mate, true);
                }
            }

            foreach (int a in ids) ProjectNode(a, false, 0);
            if (_libShadow.Any(s => s))
                for (int cat = 0; cat < PebbleMaxLibraries; cat++)
                {
                    foreach (var c in sc.Values) c.Clean = true;
                    if (cat >= _libShadow.Length || !_libShadow[cat]) continue;
                    foreach (int a in ids) ProjectNode(a, true, cat);
                }

            var counts = new Dictionary<(int Lib, int Node), int>();
            foreach (int a in ids)
                if (U(a))
                    for (int li = 0; li < _libIns.Length; li++)
                        counts[(li, a)] = occ[a].Count(o => _lib.TryGetValue(o.Read, out int l) && l == li);
            static double Norm(double x) => 0.4 * Math.Exp(-x * x / 2);
            static double NormInt(double x, double y) => (Seqeron.Genomics.Infrastructure.StatisticsHelper.ErfAccurate(0.7 * y) - Seqeron.Genomics.Infrastructure.StatisticsHelper.ErfAccurate(0.7 * x)) / 2;
            int Expected(int a, int b, Conn c, int lib)
            {
                int mu = _libIns[lib]; double sigma = _libSd[lib];
                if (mu <= 0) return 0;
                long ll, sl, lc;
                if (Len(a) < Len(b)) { ll = Len(b); sl = Len(a); lc = counts[(lib, b)]; } else { ll = Len(a); sl = Len(b); lc = counts[(lib, a)]; }
                long D = (long)(c.D - (ll + sl) / 2);
                double M = (D - mu) / sigma, N = (D + sl - mu) / sigma, O = (D + ll - mu) / sigma, P = (D + sl + ll - mu) / sigma;
                double left = ((Norm(M) - Norm(N)) - M * NormInt(M, N)) * sigma;
                double middle = sl * NormInt(N, O);
                double right = ((Norm(O) - Norm(P)) - P * NormInt(O, P)) * (-sigma);
                double r = lc * (left + middle + right) / ll;
                return r > 0 ? (int)r : 0;
            }

            foreach (int a in ids)
                foreach (int b in sc.Keys.Where(x => x.Item1 == a).Select(x => x.Item2).OrderBy(x => x).ToList())
                {
                    if (!sc.TryGetValue((a, b), out var c) || !U(b)) continue;
                    long total = 0;
                    for (int li = 0; li < _libIns.Length; li++)
                        if (!_libShadow[li] || li <= _round + 1) total += Expected(a, b, c, li);
                    if (!(c.Paired + c.Direct >= _minPair && c.Paired >= total * _frac))
                    {
                        sc.Remove((a, b)); sc.Remove((b, a));
                    }
                }
            return sc;
        }
        private bool Expand(int node)
        {
            bool modified = false;
            while (true)
            {
                var sc = BuildScaffold();
                var status = new Dictionary<int, int>();
                var local = new Dictionary<int, (int D, float V)>();
                var marked = new List<int>();
                int St(int n) => status.GetValueOrDefault(n);
                IEnumerable<(int Dest, Conn C)> Conns(int a) => sc.Keys.Where(x => x.Item1 == a).Select(x => x.Item2).OrderBy(x => x).Select(b => (b, sc[(a, b)]));
                void Reset(int n, int d, double v, int st) { status[n] = st; local[n] = (d, F32(v)); marked.Add(n); }
                void Readjust(int n, int d, int mind, double v)
                {
                    var lc = local[n];
                    int nd = (int)((v * lc.D + d * (double)lc.V) / (v + lc.V));
                    float nv = F32(v * lc.V / (v + lc.V));
                    local[n] = (nd, nv);
                    status[n] = nd > mind ? 1 : -1;
                }
                void Integrate(int owner, int dest, Conn c, int mind, bool direction)
                {
                    if (!U(dest)) return;
                    int bd = (int)c.D; double bv = c.V;
                    foreach (var (d2, c2) in Conns(dest).ToList())
                    {
                        if (d2 == owner) continue;
                        int des = direction ? d2 : -d2;
                        int dist = direction ? (int)(bd - c2.D) : (int)(c2.D - bd);
                        double var = c2.V + bv;
                        if (dist < mind) continue;
                        if (St(des) != 0) Readjust(des, dist, mind, var); else Reset(des, dist, var, 1);
                    }
                }

                int min = Len(node) / 2 - Backtrack;
                status[node] = 1; local[node] = (0, 1.0f); marked.Add(node);
                foreach (var (dest, c) in Conns(node).ToList())
                {
                    int des = -dest;
                    if (St(des) != 0) Readjust(des, (int)c.D, min, c.V); else Reset(des, (int)c.D, c.V, 1);
                    Integrate(node, dest, c, min, true);
                }
                foreach (var (dest, c) in Conns(-node).ToList())
                {
                    if (St(dest) != 0) Readjust(dest, -(int)c.D, min, c.V); else Reset(dest, -(int)c.D, c.V, -1);
                    Integrate(-node, dest, c, min, false);
                }

                if (_local) CorrectLocally(node, marked, status);

                int opp = 0; bool hasOpp = false; int dist0 = 0;
                for (int mi = marked.Count - 1; mi >= 0; mi--)
                {
                    int n2 = marked[mi];
                    if (n2 == node || !U(n2) || local[n2].D < 0) continue;
                    if (!hasOpp || dist0 > local[n2].D) { opp = n2; hasOpp = true; dist0 = local[n2].D; }
                }

                // pathIsClear
                status[node] = 2;
                int maxRep = 1; int? entrance = null; int ext = 0; int current = node;
                var p = new List<int>(); List<int>? path = null;
                while (true)
                {
                    int? cand = null;
                    foreach (int d in Succs(current))
                    {
                        if (d == node || d == -node || St(d) <= 0) continue;
                        if (cand is null || St(cand.Value) > St(d) || (St(cand.Value) == St(d) && ext > local[d].D - Len(d) / 2))
                        { ext = local[d].D - Len(d) / 2; cand = d; }
                    }
                    if (cand is null)
                        foreach (int d in Succs(current))
                        {
                            if (St(d) == 0 || d == node || d == -node) continue;
                            if (cand is null || St(cand.Value) < St(d) || (St(cand.Value) == St(d) && ext < local[d].D - Len(d) / 2))
                            { ext = local[d].D - Len(d) / 2; cand = d; }
                        }
                    if (cand is null) break;
                    int c0 = cand.Value; int sa = Math.Abs(St(c0));
                    if (entrance == c0 && sa == maxRep + 1) break;
                    else if (sa > maxRep) { maxRep = sa; entrance = c0; }
                    else if (sa == 1) { maxRep = 1; entrance = null; }
                    status[c0] += status[c0] > 0 ? 1 : -1;
                    if (Math.Abs(status[c0]) > 100) break;
                    if (U(c0) && hasOpp && c0 != opp && ext > dist0) break;
                    p.Add(c0);
                    if (U(c0)) { path = p; break; }
                    current = c0;
                }
                if (path is null)
                {
                    if (_jumps && hasOpp && Math.Abs(opp) < Math.Abs(node))
                    {
                        // pushNeighbours force_jumps: appendGap + absorbExtension(node, oppositeNode); the call still returns false
                        int gap = dist0 - Len(node) / 2 - Len(opp) / 2;
                        string joined = Seq(node) + new string('N', gap > 10 ? gap : 10) + Seq(opp)[(_k - 1)..];
                        _cov[Math.Abs(node)] += _cov[Math.Abs(opp)];
                        _nodes.Remove(Math.Abs(opp));
                        _nodes[Math.Abs(node)] = node > 0 ? joined : ReverseComplement(joined);
                    }
                    return modified;
                }
                var sb = new System.Text.StringBuilder(Seq(node));
                foreach (int c in path) sb.Append(Seq(c)[(_k - 1)..]);
                string s = sb.ToString();
                int last = path[^1];
                _cov[Math.Abs(node)] += _cov[Math.Abs(last)];
                _nodes.Remove(Math.Abs(last));
                _nodes[Math.Abs(node)] = node > 0 ? s : ReverseComplement(s);
                modified = true;
            }
        }

        /// <summary>Every read marker of the initial graph as (signed node id, read, position, offset), nodes ascending (test hook for the annotation oracle).</summary>
        public List<(int Node, int Read, int Position, int Offset)> AllMarkers()
        {
            var result = new List<(int, int, int, int)>();
            foreach (int i in Ids())
                foreach (var (r, p, o) in Occurrences(i))
                    result.Add((i, r, p, o));
            return result;
        }

        public IReadOnlyList<string> Run(int minContigLength)
        {
            // run2.c: pebbleRounds = 1 + pairedCategories(sequences); PEBBLE_ROUND_NUM counts the rounds
            for (int round = 0; round <= _pairedLibs; round++)
            {
                _round = round;
                var estimated = EstimateMissingInsertLengths();
                bool modified = true;
                while (modified)
                {
                    modified = false;
                    foreach (int i in _nodes.Keys.OrderBy(x => x).ToList())
                    {
                        if (!_nodes.ContainsKey(i) || !_uniq[i]) continue;
                        modified |= Expand(i);
                        if (_nodes.ContainsKey(i)) modified |= Expand(-i);
                    }
                }

                // cleanScaffoldMemory: the estimated lengths are forgotten at the end of the round and measured again on the next graph
                foreach (int li in estimated)
                {
                    _libIns[li] = -1;
                    _libSd[li] = -1;
                    _libVar[li] = -1;
                }
            }

            ConcatenateOneToOneChains(_nodes, _k);
            return CanonicalContigs(_nodes, minContigLength);
        }
    }

    /// <summary>
    /// Unitigs of the double-stranded k-mer graph of <paramref name="reads"/> (no cleaning, overlap arcs) as strand-canonical nodes in ascending
    /// sequence order, each with its total k-mer coverage (both strands) and Velvet's <c>isUniqueSolexa</c> flag (<c>readCoherentGraph.c</c>;
    /// shared by Pebble and Rock Band).
    /// </summary>
    internal static List<(string Seq, long Cov, bool Unique)> BuildUnitigNodes(IReadOnlyList<string> reads, int k, double expectedCoverage,
        bool cleanGraph = false, double coverageCutoff = 0)
    {
        var unitigs = AssembleDeBruijn(reads.ToList(), new AssemblyParameters(KmerSize: k, MinContigLength: 0), true, cleanGraph, 0, coverageCutoff, false, cleanGraph,
                arcsFromReadAdjacencyOnly: false)
            .Contigs.Select(c => CanonicalKmer(c))
            .Distinct(StringComparer.Ordinal).OrderBy(c => c, StringComparer.Ordinal).ToList();
        return DescribeUnitigs(unitigs, reads, k, expectedCoverage);
    }

    /// <summary>Total k-mer coverage (both strands) and Velvet's <c>isUniqueSolexa</c> flag for each node sequence.</summary>
    internal static List<(string Seq, long Cov, bool Unique)> DescribeUnitigs(IReadOnlyList<string> unitigs, IReadOnlyList<string> reads, int k, double expectedCoverage)
    {
        var counts = new Dictionary<string, int>(StringComparer.Ordinal);
        foreach (string r in reads)
            foreach (string s in new[] { r, ReverseComplement(r) })
                foreach (var (kmer, n) in s.AsSpan().CountKmersSpan(k))
                    counts[kmer] = counts.GetValueOrDefault(kmer) + n;
        var countLookup = counts.GetAlternateLookup<ReadOnlySpan<char>>();
        var result = new List<(string, long, bool)>(unitigs.Count);
        foreach (string u in unitigs)
        {
            long c = 0;
            var windows = u.AsSpan().EnumerateKmers(k);
            while (windows.MoveNext()) c += countLookup[windows.Current];
            long n = u.Length - k + 1;
            bool unique = false;
            if (n > 50)
            {
                double d = c / (double)n;
                double p = 0.693147 / 2 + n / (2 * expectedCoverage) * (expectedCoverage * expectedCoverage - d * d / 2);
                unique = p > 5;
            }
            result.Add((u, c, unique));
        }
        return result;
    }

    /// <summary>Velvet <c>concatenateGraph</c> on the sequence-overlap graph: merges every node whose single successor has the node as its only predecessor.</summary>
    internal static void ConcatenateOneToOneChains(Dictionary<int, string> nodes, int k)
    {
        string Seq(int i) => i > 0 ? nodes[i] : ReverseComplement(nodes[-i]);
        List<int> Ids() => nodes.Keys.SelectMany(i => new[] { i, -i }).OrderBy(i => i).ToList();
        bool changed = true;
        while (changed)
        {
            changed = false;
            foreach (int a in Ids())
            {
                if (!nodes.ContainsKey(Math.Abs(a))) continue;
                string tail = Seq(a)[^(k - 1)..];
                var ss = Ids().Where(j => Seq(j).StartsWith(tail, StringComparison.Ordinal)).ToList();
                if (ss.Count != 1) continue;
                int b = ss[0];
                if (Math.Abs(b) == Math.Abs(a)) continue;
                string head = Seq(b)[..(k - 1)];
                if (Ids().Count(x => Seq(x).EndsWith(head, StringComparison.Ordinal)) != 1) continue;
                string s = Seq(a) + Seq(b)[(k - 1)..];
                nodes.Remove(Math.Abs(b));
                nodes[Math.Abs(a)] = a > 0 ? s : ReverseComplement(s);
                changed = true;
                break;
            }
        }
    }

    /// <summary>Strand-canonical node sequences of at least <paramref name="minContigLength"/> bases, longest first.</summary>
    internal static List<string> CanonicalContigs(Dictionary<int, string> nodes, int minContigLength) =>
        nodes.Values.Select(s => CanonicalKmer(s))
            .Where(s => s.Length >= minContigLength)
            .OrderByDescending(s => s.Length).ThenBy(s => s, StringComparer.Ordinal).ToList();

    #endregion
}
