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
/// <param name="InsertLength">Fragment length &#8805; 0 (<c>-ins_length</c>; 0 is accepted as by velvetg: no paired expectation, no estimation); <c>null</c> = not given: Velvet then estimates it from the pairs whose two reads lie on one node (<c>estimateLibraryInsertLength</c> in <c>scaffold.c</c>, repeated at the start of every Pebble round on the current graph).</param>
/// <param name="InsertStdDev">Fragment length standard deviation &#8805; 0 (<c>-ins_length_sd</c>); <c>null</c> = Velvet's default insert/10 (integer division, 0 below 10) for a given insert length, the estimated deviation for an estimated one. A value given without an insert length is kept for a library that cannot be estimated (<c>run2.c</c>).</param>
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
/// <param name="InsertLength">Fragment length (<c>-ins_length_long</c>; velvetg does not check the sign); <c>null</c> = estimated from the pairs that lie on one node, as for the short libraries.</param>
/// <param name="InsertStdDev">Standard deviation (<c>-ins_length_long_sd</c>); <c>null</c> = insert / 10 (integer division) for a given insert length &#8805; 0.</param>
public sealed record PebbleLongReadLibrary(IReadOnlyList<(int Read1, int Read2)> Pairs, double? InsertLength, double? InsertStdDev);

public static partial class SequenceAssembler
{
    #region Read-pair repeat resolution (Velvet Pebble)

    /// <summary>Velvet <c>CATEGORIES</c> (default build): number of short-read libraries.</summary>
    public const int PebbleMaxLibraries = 2;

    /// <summary><c>velvetg -max_branch_length</c> default (<c>MAXREADLENGTH</c>): longest bubble branch, in bases.</summary>
    public const int VelvetDefaultMaxBranchLength = 100;

    /// <summary><c>velvetg -max_divergence</c> default (<c>MAXDIVERGENCE</c>).</summary>
    public const double VelvetDefaultMaxDivergence = 0.2;

    /// <summary><c>velvetg -max_gap_count</c> default (<c>MAXGAPS</c>).</summary>
    public const int VelvetDefaultMaxGapCount = 3;

    /// <summary>
    /// Resolves repeats of the de Bruijn graph with paired reads after Velvet's <b>Pebble</b> (Zerbino 2009; Velvet 1.2.10
    /// <c>shortReadPairs.c</c> <c>exploitShortReadPairs</c>, <c>scaffold.c</c> <c>buildScaffold</c>, <c>readCoherentGraph.c</c>
    /// <c>isUniqueSolexa</c>, opened as text). A separate entry point: <see cref="AssembleDeBruijn(IReadOnlyList{string}, AssemblyParameters?)"/> is unchanged.
    /// <list type="number">
    /// <item><description><b>Nodes</b>: the unitigs of the double-stranded k-mer graph (each with its twin = reverse complement); node length is the number of k-mers.</description></item>
    /// <item><description><b>Unique nodes</b> (<c>isUniqueSolexa</c>): length &gt; 50 and <c>ln2/2 + L/(2E)·(E² − d²/2) &gt; 5</c> with <c>d</c> = total k-mer coverage / L and <c>E</c> = <paramref name="expectedCoverage"/> (Velvet <c>-exp_cov</c>, k-mer coverage).</description></item>
    /// <item><description><b>Read to node mapping</b> (<c>readToNode</c>): every read is placed on every node it lies on (read start: position, offset 0; read entering a node: position −1, offset = read index where the node starts).</description></item>
    /// <item><description><b>Connections</b> (<c>projectFromReadPair</c>, <c>projectFromSingleRead</c>, <c>createConnection</c>, <c>readjustConnection</c>): each unique node is connected to the nodes carrying the mates of its reads (paired count) and to the nodes the same read also lies on (direct count; <paramref name="singleReadConnections"/>), with distance = insert + position terms and variance-weighted merging; unreliable connections are dropped (<c>testConnection</c>: ≥ <paramref name="minPairCount"/> paired + direct and paired ≥ <paramref name="pairedExpFraction"/> of the expected count, summed over the libraries). Mate-pair ("shadow") libraries are projected in a second pass per library with the conflict test of <c>projectFromReadPair</c> (<c>doMatePairs</c>).</description></item>
    /// <item><description><b>Pebble</b> (<c>expandLongNode</c>): from every unique node and its twin, mark the nodes within insert distance (<c>markInterestingNodes</c>), pick the closest marked unique node (<c>findOppositeNode</c>), follow the priority path of marked nodes (<c>pathIsClear</c>) and absorb the path (<c>pushNeighbours</c>) — repeat nodes are copied into the extended node, the final unique node is merged and destroyed; iterate to convergence; with <paramref name="scaffolding"/> (Velvet <c>-scaffolding yes</c>, default) a node without a clear path is joined to its opposite node of smaller |id| through <c>max(distance − L/2 − L'/2, 10)</c> N (<c>pushNeighbours</c> <c>force_jumps</c>, <c>appendGap</c>; the opposite node's first k−1 bases are not repeated); the run is repeated for <c>1 + number of paired libraries</c> rounds (<c>run2.c</c> <c>pebbleRounds</c>); then 1-1 chains are concatenated (<c>concatenateGraph</c>).</description></item>
    /// </list>
    /// Mates are FR pairs (read 1 forward, read 2 on the opposite strand, as sequenced) unless the library says <see cref="ReadPairOrientation.SameStrand"/>; <paramref name="insertLength"/> is the fragment length (Velvet <c>-ins_length</c>).
    /// <para><b>Defaults (R24a).</b> Every option not given takes the value <c>velvetg</c> 1.2.10 gives it: the graph is always cleaned, <c>-exp_cov auto</c> (<paramref name="expectedCoverage"/> null) implies <c>-cov_cutoff auto</c>, a numeric <c>-exp_cov</c> implies no <c>-cov_cutoff</c>, <c>-coverage_mask</c> is 1 (contigs carry lower-case letters where no read position covers them), <c>-min_pair_count</c> 5, <c>-paired_exp_fraction</c> 0.1, <c>-scaffolding yes</c>, <c>-long_mult_cutoff</c> 2, no <c>-long_cov_cutoff</c> / <c>-max_coverage</c>, <c>-conserveLong no</c>, and the packaged binary's <c>cleanUpRedundancy</c> read. The one thing these methods always pass is <c>-exp_cov</c> (without it <c>velvetg</c> resolves no repeats at all: <see cref="AssembleDeBruijn(IReadOnlyList{string}, AssemblyParameters?)"/>).</para>
    /// <para><b>Model.</b> Since R21a (A23-11 a, D5) the only model is Velvet's node/arc graph (<see cref="VelvetPebble"/>, <c>VelvetPebbleRun</c>; F760-F761): <c>correctGraphLocally</c>, dubious-read denouncing, the incremental recentering of the local scaffold (<c>recenterNode</c>, <c>absorbExtensionInScaffold</c>), long reads, references and the other <c>velvetg</c> options are modelled there. Connection / arc iteration order follows Velvet's splay-tree lists. Velvet 1.2.10 has no <c>-max_gap</c>/<c>MAX_GAP</c> parameter (<c>-max_gap_count</c> belongs to Tour Bus and is <c>maxGapCount</c>).</para>
    /// </summary>
    /// <param name="reads">Reads (non-ACGT folded to A).</param>
    /// <param name="pairs">Index pairs into <paramref name="reads"/> (mate 1, mate 2).</param>
    /// <param name="k">k-mer size (≥ 2; odd recommended so no k-mer is its own reverse complement).</param>
    /// <param name="insertLength">Fragment length &#8805; 0.</param>
    /// <param name="insertStdDev">Fragment length standard deviation &#8805; 0.</param>
    /// <param name="expectedCoverage">Velvet <c>-exp_cov</c> (k-mer coverage of unique regions, &gt; 0); <c>null</c> = <c>-exp_cov auto</c>: the length-weighted median node coverage of the unitig graph (<c>estimated_cov</c> in <c>graphStats.c</c>; taken before <c>-cov_cutoff</c>; with <paramref name="cleanGraph"/> after the full cleaning, Velvet takes it before <c>clipTipsHard</c>); a graph with a median of 0 skips Pebble as Velvet does.</param>
    /// <param name="minPairCount">Velvet <c>-min_pair_count</c> (default 5).</param>
    /// <param name="pairedExpFraction">Velvet <c>-paired_exp_fraction</c> (default 0.1).</param>
    /// <param name="minContigLength">Velvet <c>-min_contig_lgth</c>: minimum contig length; below 2k (the default 0) velvetg exports the nodes of at least k k-mers (length &#8805; 2k&#8722;1), otherwise length &#8722; k + 1 k-mers.</param>
    /// <param name="singleReadConnections">Velvet always projects single-read (direct) connections; <c>false</c> = the earlier pairs-only behaviour.</param>
    /// <param name="scaffolding">Velvet <c>-scaffolding</c> (default yes): gap jumps; <c>false</c> = the earlier behaviour without N gaps.</param>
    /// <param name="cleanGraph">Velvet's graph cleaning before Pebble (<c>run2.c</c>: tip clipping, <c>correctGraph</c> = Tour Bus, <c>clipTipsHard</c>; the same functions as <see cref="AssembleDeBruijn(IReadOnlyList{string}, AssemblyParameters?, bool, bool, int, double, bool, bool, int, double, int, bool, bool, bool, bool, bool)"/>). Default true since R24a: <c>velvetg</c> always does this and has no option to switch it off; false = the raw, uncleaned graph.</param>
    /// <param name="coverageCutoff">Velvet <c>-cov_cutoff</c> (<c>removeLowCoverageNodesAndDenounceDubiousReads</c>). null (default) = option not given: no removal, except that <c>-exp_cov auto</c> (<paramref name="expectedCoverage"/> null) implies <c>-cov_cutoff auto</c> (<c>run2.c</c>; see <paramref name="autoCoverageCutoff"/>). A number is used as given; 0 = no removal, also under <c>-exp_cov auto</c>. Reads on removed nodes no longer map (Velvet marks them dubious and detaches their pairs).</param>
    /// <param name="localCorrection">Velvet runs <c>correctGraphLocally</c> (<see cref="VelvetLocalCorrection"/>) at the start of every <c>expandLongNode</c> step; <c>false</c> = the earlier behaviour without it.</param>
    /// <param name="autoCoverageCutoff">Velvet <c>-cov_cutoff auto</c> (cut-off = <c>estimated_cov</c> / 2); ignored when <paramref name="coverageCutoff"/> is given. null (default since R24a) = as <c>velvetg</c>: on exactly when <paramref name="expectedCoverage"/> is null (<c>-exp_cov auto</c>), off for a numeric <c>-exp_cov</c>; true = <c>-cov_cutoff auto</c>; false = never derive a cut-off.</param>
    /// <param name="coverageMask">Velvet <c>-coverage_mask</c> (<c>graphStats.c</c> <c>exportLongNodeSequence</c>, <see cref="VelvetCoverageMask"/>): on the Velvet node graph the regions of a contig that fewer than this many read positions cover are written in lower case (default 1 since R24a, as <c>velvetg</c>; 0 = off, all upper case). A contig is oriented by its upper-case text.</param>
    /// <param name="velvethHashLength"><c>velveth</c> hash length (<see cref="VelvethHashLength"/>), default true since R21a: k above 31 is reduced to 31, an even k is decremented (a requested k = 2 stays 2). false = k as given; an even k then throws <see cref="ArgumentOutOfRangeException"/> (the node graph needs an odd k).</param>
    /// <param name="maxCoverage">Velvet <c>-max_coverage</c> (<c>removeHighCoverageNodes</c>, node graph only): nodes whose coverage per k-mer (integer quotient) is above it are removed after the low-coverage removals; null (default) = off.</param>
    /// <param name="maxBranchLength">Velvet <c>-max_branch_length</c> (default 100, ≥ 0): longest sequence in bases of a bubble branch that Tour Bus compares, in the pre-cleaning (<c>correctGraph</c>) and in <c>correctGraphLocally</c>; a path is followed for at most twice as many k-mers.</param>
    /// <param name="maxDivergence">Velvet <c>-max_divergence</c> (default 0.2, in [0, 1]): maximum divergence rate of two merged branches (both Tour Bus passes).</param>
    /// <param name="maxGapCount">Velvet <c>-max_gap_count</c> (default 3, ≥ 0): maximum number of gaps in the alignment of two merged branches (both Tour Bus passes).</param>
    /// <param name="conserveLong">Velvet <c>-conserveLong yes</c> (node graph only): <c>clipTips_pg</c> is skipped and <c>clipTipsHard</c> keeps every node that carries a passage marker (long read or reference). Default false.</param>
    /// <returns>Contigs (strand-canonical, longest first).</returns>
    public static IReadOnlyList<string> ResolveRepeatsWithReadPairs(
        IReadOnlyList<string> reads, IReadOnlyList<(int Read1, int Read2)> pairs, int k, double insertLength,
        double insertStdDev, double? expectedCoverage, int minPairCount = 5, double pairedExpFraction = 0.1,
        int minContigLength = 0, bool singleReadConnections = true, bool scaffolding = true, bool cleanGraph = true, double? coverageCutoff = null,
        bool localCorrection = true, bool? autoCoverageCutoff = null, int coverageMask = 1, bool velvethHashLength = true,
        double? maxCoverage = null, bool conserveLong = false,
        int maxBranchLength = VelvetDefaultMaxBranchLength, double maxDivergence = VelvetDefaultMaxDivergence, int maxGapCount = VelvetDefaultMaxGapCount)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentNullException.ThrowIfNull(pairs);
        if (velvethHashLength)
            k = ApplyVelvethHashLength(k);
        ValidateDeBruijnK(k);
        ArgumentOutOfRangeException.ThrowIfNegative(insertLength);   // velvetg: 0 runs, negative values exit
        ArgumentOutOfRangeException.ThrowIfNegative(insertStdDev);
        return ResolveRepeatsWithLibraries(reads, [new PebbleLibrary(pairs, insertLength, insertStdDev)], k, expectedCoverage,
            minPairCount, pairedExpFraction, minContigLength, singleReadConnections, scaffolding, cleanGraph, coverageCutoff, localCorrection, autoCoverageCutoff, coverageMask,
            velvethHashLength: velvethHashLength, maxCoverage: maxCoverage, conserveLong: conserveLong,
            maxBranchLength: maxBranchLength, maxDivergence: maxDivergence, maxGapCount: maxGapCount);
    }

    private static void ThrowIfNegativeOrNaN(double? value, string name)
    {
        if (value is { } v && !(v >= 0))
            throw new ArgumentOutOfRangeException(name, v, "An insert length or deviation must be a non-negative number (null = not given).");
    }

    /// <summary>
    /// Pebble with up to <see cref="PebbleMaxLibraries"/> libraries (the pair overload is <see cref="ResolveRepeatsWithReadPairs"/>) (Velvet categories 1 and 2: <c>-ins_length</c>/<c>-ins_length2</c>, <c>-shortMatePaired[2]</c>);
    /// an empty library list runs the single-read connections alone (<c>-ins_length</c> unset: no paired expectation). See the pair overload for the algorithm.
    /// <para><b>Long reads</b> (<paramref name="longReads"/>): reads declared <c>velveth -long</c> are not counted into the coverage and have no read start but are tracked as passage markers (<see cref="VelvetGraph.NewPassageMarker"/>); <c>readCoherentGraph</c> (Rock Band, <see cref="VelvetReadCoherent"/>) bridges unique nodes with them (<paramref name="longMultCutoff"/> = <c>-long_mult_cutoff</c>, default 2) and Pebble projects their single-read connections (<c>projectFromLongRead</c>) and hands their markers on while it absorbs nodes (<c>concatenateLongReads</c>, <c>adjustLongReads</c>). They are numbered after <paramref name="reads"/> (<c>-short … -long …</c>); with <paramref name="longReadLibrary"/> (<c>-longPaired</c>) pairs of them are projected by <c>projectFromLongRead</c> with <c>-ins_length_long</c>. <paramref name="longCoverageCutoff"/> = <c>-long_cov_cutoff</c> (negative = off): nodes with long-read coverage per k-mer (integer quotient) below it are removed (<c>removeLowLongCoverageNodesAndDenounceDubiousReads</c>).</para>
    /// <para><b>Reference sequences</b> (<paramref name="references"/>, <c>velveth -reference</c>, R13, Velvet node graph only): the references come first in Velvet's read set; reads are annotated against the references' unique
    /// k-mers (<c>splayTable.c</c>), the references get pre-nodes, pre-markers and passage markers (no coverage, no arcs), the cut-offs spare nodes with a reference marker, Tour Bus does not merge two parallel reference paths
    /// (<c>pathContainsReference</c>), <c>removeLowArcs</c> and <c>removeLowCoverageReferenceNodes</c> act on <paramref name="coverageCutoff"/>. A character other than A, C, G, T in a reference is an N: the k-mers around an N run are not hashed.
    /// <paramref name="longReadLibrary"/> = <c>-longPaired</c> + <c>-ins_length_long</c> (<see cref="PebbleLongReadLibrary"/>); <paramref name="maxCoverage"/> = <c>-max_coverage</c>; <paramref name="conserveLong"/> = <c>-conserveLong yes</c>.
    /// All of these are opt-in and equal the real <c>velvetg</c> 1.2.10 on the frozen corpus (tools/review/oracles/B10/velvet_reference_real_oracle.py; odd k).</para>
    /// <para><b>Export-only outputs</b> (<paramref name="report"/>, node graph only, opt-in, F1192): a <see cref="VelvetRunReport"/> is filled with the contigs of <c>-exportFiltered yes</c> (nodes the cut-offs remove) and the read usage of <c>-unused_reads yes</c> / the "using u/n reads" line; the assembly is not influenced.</para>
    /// <para><b>Strand-specific data</b> (<paramref name="strandSpecific"/>, <c>velveth -strand_specific</c>, opt-in, F1250; node graph only): no k-mer is canonicalised (<c>splayTable.c</c>, <c>double_strand = false</c>); a read is hashed as it is, the second read of a pair (the <c>Read2</c> of the library pairs)
    /// as its reverse complement under the negated id; the reference k-mer table and the node k-mer table of <c>velvetg</c> hold the strand as written. <b>Mapped reads</b> (<paramref name="readMappings"/>, <c>velveth -sam</c> / <c>-bam</c>, opt-in, F1251; see <see cref="VelvetAlignmentReader"/>): per read the signed reference ids and 0-based start coordinates of its <c>M</c> lines; they let a read
    /// pick, among several occurrences of a k-mer in the <paramref name="references"/>, the one that lies where the alignment says (<c>getMostAppropriateHit</c> with <c>mapCount &gt; 0</c>); the last read of the set never has any (as in <c>splayTable.c</c>).</para>
    /// <para><b>Packaged velvetg quirk</b> (<paramref name="emulatePackagedVelvetgUnguardedRead"/>, default true since R24a, F1190): the published <c>cleanUpRedundancy</c> guards <c>slowToFastMapping[finish - 1]</c> with <c>finish != 0</c>; the packaged velvetg 1.2.10 binary does not and reads the malloc header at index -1 for a slow node that is empty at the front (reads that start with an A^k stretch). true (default) reproduces the binary; false = the published text.</para>
    /// </summary>
    public static IReadOnlyList<string> ResolveRepeatsWithLibraries(
        IReadOnlyList<string> reads, IReadOnlyList<PebbleLibrary> libraries, int k, double? expectedCoverage,
        int minPairCount = 5, double pairedExpFraction = 0.1, int minContigLength = 0, bool singleReadConnections = true,
        bool scaffolding = true, bool cleanGraph = true, double? coverageCutoff = null, bool localCorrection = true,
        bool? autoCoverageCutoff = null, int coverageMask = 1, bool velvethHashLength = true,
        IReadOnlyList<string>? longReads = null, int longMultCutoff = 2, double longCoverageCutoff = -1, IReadOnlyList<string>? references = null,
        PebbleLongReadLibrary? longReadLibrary = null, double? maxCoverage = null, bool conserveLong = false, VelvetRunReport? report = null,
        bool emulatePackagedVelvetgUnguardedRead = true, bool strandSpecific = false, IReadOnlyList<IReadOnlyList<(int ReferenceId, long Position)>?>? readMappings = null,
        IReadOnlyList<VelvetReadKind>? readOrder = null,
        int maxBranchLength = VelvetDefaultMaxBranchLength, double maxDivergence = VelvetDefaultMaxDivergence, int maxGapCount = VelvetDefaultMaxGapCount)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentNullException.ThrowIfNull(libraries);
        ArgumentOutOfRangeException.ThrowIfNegative(longMultCutoff);
        // setMaxReadLength / setMaxGaps / setMaxDivergence (correctedGraph.c) exit on these values
        ArgumentOutOfRangeException.ThrowIfNegative(maxBranchLength);
        ArgumentOutOfRangeException.ThrowIfNegative(maxGapCount);
        if (!(maxDivergence >= 0 && maxDivergence <= 1))
            throw new ArgumentOutOfRangeException(nameof(maxDivergence), maxDivergence, "The maximum divergence rate of two bubble branches must be in [0, 1].");
        if (double.IsNaN(longCoverageCutoff))
            throw new ArgumentOutOfRangeException(nameof(longCoverageCutoff), longCoverageCutoff, "The long-read coverage cut-off must be a number (negative = off).");
        ArgumentOutOfRangeException.ThrowIfNegative(coverageMask);
        if (maxCoverage is { } maxCov && (double.IsNaN(maxCov) || maxCov < 0))
            throw new ArgumentOutOfRangeException(nameof(maxCoverage), maxCov, "The high-coverage cut-off must be a non-negative number (null = off).");
        if (velvethHashLength)
            k = ApplyVelvethHashLength(k);
        if (coverageCutoff is { } cc && (double.IsNaN(cc) || cc < 0))
            throw new ArgumentOutOfRangeException(nameof(coverageCutoff), cc, "The coverage cut-off must be a non-negative number (0 = off, null = option not given).");
        // run2.c: a given -cov_cutoff wins; -exp_cov auto without it sets -cov_cutoff auto
        bool autoCutoff = coverageCutoff is null && (autoCoverageCutoff ?? expectedCoverage is null);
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
            // run2.c: velvetg exits on a negative -ins_length / -ins_length_sd; 0 (also the insert / 10 of an insert length below 10) runs
            ThrowIfNegativeOrNaN(lib.InsertLength, nameof(libraries));
            ThrowIfNegativeOrNaN(lib.InsertStdDev, nameof(libraries));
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
            // run2.c checks no sign for -ins_length_long / -ins_length_long_sd; only a value that is not a number is rejected
            if (longReadLibrary.InsertLength is { } longInsert && double.IsNaN(longInsert))
                throw new ArgumentOutOfRangeException(nameof(longReadLibrary), longInsert, "The long-library insert length must be a number.");
            if (longReadLibrary.InsertStdDev is { } longSd && double.IsNaN(longSd))
                throw new ArgumentOutOfRangeException(nameof(longReadLibrary), longSd, "The long-library insert length deviation must be a number.");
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
            folded.AddRange(longReads!.Select(r => r == null ? string.Empty : FoldToAcgt(r)));
        }

        // velveth -reference: the reference sequences come first in the read set (splayTable.c stops hashing at a reference after another read, F1990: VelvetReadKind.LateReference, VelvetReadOptions.HashedCount); the pair indices keep addressing `reads`
        VelvetReferences? velvetReferences = null;
        int[]? shortSlot = null, longSlot = null;
        bool[]? longMask = null;
        int? hashedCount = null;
        if (references is { Count: > 0 })
        {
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
        if (readMappings != null && readMappings.Count != reads.Count)
            throw new ArgumentException("One mapping list (or null) per read is needed.", nameof(readMappings));

        if (strandSpecific || readMappings != null || libraries.Count > 1 || readOrder != null)
            readOptions = MakeVelvetReadOptions(libraries, longReadLibrary, readMappings, strandSpecific, velvetReferences?.Count ?? 0, longReadStart, folded.Count, shortSlot, longSlot, longMask, hashedCount);

        if (k % 2 == 0)
            throw new ArgumentOutOfRangeException(nameof(k), k, "The Velvet node graph needs an odd k (a palindromic k-mer would be its own reverse complement); velveth itself decrements an even k (run.c) - leave velvethHashLength at its default (true) for that.");
        return RunVelvetPebble(folded, libraries, k, expectedCoverage, minPairCount, pairedExpFraction, minContigLength, singleReadConnections, scaffolding,
            cleanGraph, coverageCutoff ?? 0, autoCutoff, localCorrection, coverageMask, longReadStart, longMultCutoff, longCoverageCutoff, velvetReferences, longReadLibrary, maxCoverage ?? -1, conserveLong, report, emulatePackagedVelvetgUnguardedRead, readOptions, shortSlot, longSlot,
            maxBranchLength, maxDivergence, maxGapCount);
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

    #endregion
}
