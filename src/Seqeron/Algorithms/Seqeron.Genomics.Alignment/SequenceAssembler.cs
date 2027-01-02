using Seqeron.Genomics.Infrastructure;
using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// Provides genome assembly algorithms for constructing contigs from sequence reads.
/// Supports overlap-layout-consensus and de Bruijn graph approaches.
/// </summary>
public static partial class SequenceAssembler
{
    /// <summary>
    /// Result of sequence assembly.
    /// </summary>
    /// <param name="Contigs">The reported contigs.</param>
    /// <param name="TotalReads">Number of input reads.</param>
    /// <param name="AssembledReads">Reads that contribute to at least one reported contig (Velvet
    /// <c>usedReads</c>, "using X/Y reads"); see <see cref="CalculateStats(IReadOnlyList{string}, int, int)"/>.</param>
    /// <param name="N50">Contig N50 (QUAST <c>N50()</c>; 0 for no contigs).</param>
    /// <param name="LongestContig">Length of the longest contig.</param>
    /// <param name="TotalLength">Sum of the contig lengths (64-bit).</param>
    public readonly record struct AssemblyResult(
        IReadOnlyList<string> Contigs,
        int TotalReads,
        int AssembledReads,
        double N50,
        int LongestContig,
        long TotalLength)
    {
        /// <summary>The output files of <c>spades.py</c> (<c>contigs.fasta</c>, <c>scaffolds.fasta</c>, <c>before_rr.fasta</c>, the assembly graph and the paths); only the SPAdes methods set it, when asked for (<c>outputFiles: true</c>).</summary>
        public SpadesOutputFiles? SpadesFiles { get; init; }
    }

    /// <summary>
    /// Represents an overlap between two reads.
    /// </summary>
    public readonly record struct Overlap(
        int ReadIndex1,
        int ReadIndex2,
        int OverlapLength,
        int Position1,
        int Position2);

    /// <summary>
    /// Assembly parameters. A <c>null</c> member means "the default of the assembler that is called": the defaults are
    /// resolved per assembler (<see cref="ResolveOlc"/>, <see cref="ResolveStringGraph"/>, <see cref="ResolveDeBruijn"/>)
    /// because the reference programs disagree. Any explicit value (including the former 20 / 0.9 / 31 / 100) is used as given.
    /// </summary>
    /// <remarks>
    /// <para><b>Overlap-layout-consensus</b> (<see cref="AssembleOLC(IReadOnlyList{string}, AssemblyParameters?)"/>):
    /// the reference (Blum et al. 1994 GREEDY; Langmead's <c>greedy_scs</c>, "Overlap Layout Consensus assembly" notes) has no
    /// minimum overlap, identity or contig length (GREEDY merges the maximum overlap whatever its size); the values
    /// <see cref="OlcDefaultMinOverlap"/> 20, <see cref="OlcDefaultMinIdentity"/> 0.9 and
    /// <see cref="OlcDefaultMinContigLength"/> 100 are Seqeron conveniences (20 / 0.9 are the ABySS <c>MergeContigs</c>
    /// acceptance defaults, <c>MergeContigs.cpp</c> lines 97 / 100), not a published OLC rule.</para>
    /// <para><b>String graph</b> (<see cref="AssembleStringGraph(IEnumerable{string}, AssemblyParameters?, bool, bool, OverlapAlignment.Scoring?, StringGraphOptions?)"/>):
    /// SGA (<c>jts/sga</c> master): <c>sga overlap -m</c> default <c>DEFAULT_MIN_OVERLAP 45</c> (<c>SGACommon.h:31</c>,
    /// <c>overlap.cpp:65,95</c>) and <c>-e</c> error rate default 0 = exact matches only (<c>overlap.cpp:64,94</c>), i.e.
    /// identity 1.0; <c>sga assemble</c> has no minimum contig length (every unitig is written; <c>assemble.cpp</c> usage lists
    /// only <c>-m</c>, bubble, trimming and small-repeat options), so <see cref="StringGraphDefaultMinContigLength"/> = 0.</para>
    /// <para><b>De Bruijn graph</b> (<see cref="AssembleDeBruijn(IReadOnlyList{string}, AssemblyParameters?)"/>): Velvet
    /// <c>velvetg</c> <c>-min_contig_lgth</c> (<c>run2.c:43,92</c>: default −1, "hash length * 2"): <c>run2.c:580-583</c> sets
    /// <c>minContigKmerLength = k</c> when <c>minContigLength &lt; 2k</c>, and <c>graphStats.c:983</c> exports nodes of length
    /// ≥ that many k-mers, i.e. contigs of at least k + k − 1 = <b>2k − 1</b> bases (the help text says 2k; the code is
    /// authoritative). Velvet has no default k (<c>velveth</c> requires the hash length): <see cref="DeBruijnDefaultKmerSize"/>
    /// 31 is a Seqeron convenience. An explicit <see cref="MinContigLength"/> below 2k − 1 is honoured (Velvet would raise it).</para>
    /// <para>The overlap and identity members do not apply to the de Bruijn graph, nor the k-mer size to the overlap
    /// assemblers.</para>
    /// </remarks>
    /// <param name="MinOverlap">Minimum suffix-prefix overlap (null = assembler default).</param>
    /// <param name="MinIdentity">Minimum overlap / containment identity in [0, 1] (null = assembler default).</param>
    /// <param name="KmerSize">de Bruijn k (null = <see cref="DeBruijnDefaultKmerSize"/>).</param>
    /// <param name="MinContigLength">Contigs shorter than this are dropped (null = assembler default).</param>
    public readonly record struct AssemblyParameters(
        int? MinOverlap = null,
        double? MinIdentity = null,
        int? KmerSize = null,
        int? MinContigLength = null)
    {
        /// <summary>Resolved OLC parameters: <see cref="OlcDefaultMinOverlap"/> / <see cref="OlcDefaultMinIdentity"/> / <see cref="OlcDefaultMinContigLength"/> where null.</summary>
        public (int MinOverlap, double MinIdentity, int MinContigLength) ResolveOlc()
            => (MinOverlap ?? OlcDefaultMinOverlap, MinIdentity ?? OlcDefaultMinIdentity, MinContigLength ?? OlcDefaultMinContigLength);

        /// <summary>Resolved string-graph parameters: SGA <c>overlap -m 45 -e 0</c>, no contig-length filter where null.</summary>
        public (int MinOverlap, double MinIdentity, int MinContigLength) ResolveStringGraph()
            => (MinOverlap ?? StringGraphDefaultMinOverlap, MinIdentity ?? StringGraphDefaultMinIdentity,
                MinContigLength ?? StringGraphDefaultMinContigLength);

        /// <summary>Resolved de Bruijn parameters: k = <see cref="DeBruijnDefaultKmerSize"/> and Velvet's 2k − 1 minimum contig length where null.</summary>
        public (int KmerSize, int MinContigLength) ResolveDeBruijn()
        {
            int k = KmerSize ?? DeBruijnDefaultKmerSize;
            return (k, MinContigLength ?? VelvetDefaultMinContigLength(k));
        }
    }

    /// <summary>OLC minimum overlap default 20 (Seqeron convenience = ABySS <c>MergeContigs</c> <c>minOverlap</c>; GREEDY itself has none).</summary>
    public const int OlcDefaultMinOverlap = 20;

    /// <summary>OLC minimum identity default 0.9 (Seqeron convenience = ABySS <c>MergeContigs</c> <c>minIdentity</c>; GREEDY itself has none).</summary>
    public const double OlcDefaultMinIdentity = 0.9;

    /// <summary>OLC minimum contig length default 100 (Seqeron convenience; no reference value).</summary>
    public const int OlcDefaultMinContigLength = 100;

    /// <summary>
    /// Tip length of the opt-in OLC terminal-branch pruning: SGA <c>assemble</c> <c>trimLengthThreshold = 300</c> (<c>assemble.cpp</c>:73,
    /// option <c>-l</c>). The OLC reference (Langmead <c>greedy_scs</c>, notes p.26) names no length; pruning itself is off by default.
    /// </summary>
    public const int OlcDefaultTipLength = 300;

    /// <summary>Maximum tip-removal rounds of the OLC pruning: SGA <c>assemble -x</c> default 10 (<c>assemble.cpp</c>).</summary>
    public const int OlcDefaultTipRounds = 10;

    /// <summary>String-graph minimum overlap default 45: <c>sga overlap -m</c> (<c>DEFAULT_MIN_OVERLAP</c>, <c>SGACommon.h:31</c>).</summary>
    public const int StringGraphDefaultMinOverlap = 45;

    /// <summary>String-graph minimum identity default 1.0: <c>sga overlap -e</c> default 0 (exact matches only, <c>overlap.cpp:64</c>).</summary>
    public const double StringGraphDefaultMinIdentity = 1.0;

    /// <summary>String-graph minimum contig length default 0: <c>sga assemble</c> exports every unitig.</summary>
    public const int StringGraphDefaultMinContigLength = 0;

    /// <summary>de Bruijn k default 31 (Seqeron convenience; <c>velveth</c> has no default hash length).</summary>
    public const int DeBruijnDefaultKmerSize = 31;

    /// <summary>
    /// Velvet <c>velvetg</c> default minimum contig length for hash length <paramref name="k"/>: 2k − 1 bases
    /// (<c>run2.c:580-583</c>, <c>graphStats.c:983</c>: nodes of at least k k-mers).
    /// </summary>
    public static int VelvetDefaultMinContigLength(int k) => 2 * k - 1;

    /// <summary>Velvet <c>MAXKMERLENGTH</c> of the default build (<c>Makefile</c> <c>MAXKMERLENGTH=31</c>; the Debian/apt binary 1.2.10 as well).</summary>
    public const int VelvetMaxKmerLength = 31;

    /// <summary>
    /// The hash length <c>velveth</c> actually uses (<c>run.c</c>): a value above <see cref="VelvetMaxKmerLength"/> is reduced to it
    /// ("Velvet can't handle k-mers as long as ..."), then an even value is decremented ("Velvet can't work with even length k-mers ... We'll use k-1").
    /// </summary>
    public static int VelvethHashLength(int k)
    {
        if (k > VelvetMaxKmerLength)
            k = VelvetMaxKmerLength;
        if (k > 0 && k % 2 == 0)
            k--;
        return k;
    }

    /// <summary>
    /// The k the assemblers run with when <c>velvethHashLength</c> is on (the default since R21a): <see cref="VelvethHashLength"/>(k), except that a requested k = 2 stays 2
    /// (velveth would use 1, a graph of single letters that the (k-1)-mer node model cannot hold; k &lt; 2 is rejected as before).
    /// </summary>
    internal static int ApplyVelvethHashLength(int k)
    {
        int hashed = VelvethHashLength(k);
        return hashed < 2 ? k : hashed;
    }

    /// <summary>
    /// The default assembly parameters: every member <c>null</c>, i.e. each assembler's own default
    /// (<see cref="AssemblyParameters.ResolveOlc"/>, <see cref="AssemblyParameters.ResolveStringGraph"/>,
    /// <see cref="AssemblyParameters.ResolveDeBruijn"/>).
    /// </summary>
    public static AssemblyParameters DefaultParameters => default;

    /// <summary>Resolved (non-null) overlap thresholds of one assembler call.</summary>
    internal readonly record struct ResolvedOverlapParameters(int MinOverlap, double MinIdentity);

    /// <summary>
    /// Assembles reads using the Overlap-Layout-Consensus (OLC) paradigm:
    /// (1) Overlap — reads contained in another read (a full-length window of the container
    /// with identity ≥ <see cref="AssemblyParameters.MinIdentity"/>) are set aside, and the
    /// directed overlap graph of the remaining (substring-free) reads is built from the longest
    /// suffix-prefix overlap (length ≥ <see cref="AssemblyParameters.MinOverlap"/>) of every
    /// ordered pair; (2) Layout — the GREEDY algorithm: edges are scanned in non-increasing
    /// overlap order and an edge i → j is taken iff i has no successor yet, j has no predecessor
    /// yet and the edge does not close a cycle; every resulting path is one contig, and each
    /// contained read is placed at its offset inside its container; (3) Consensus — each layout
    /// column is resolved by majority vote (<see cref="ComputeConsensus(IReadOnlyList{string}, double, char)"/>, threshold 0.5,
    /// ties → 'N'). Exact OLC layout (a Hamiltonian path through the overlap graph) is
    /// NP-complete, so GREEDY is a heuristic: it reconstructs unambiguous tilings exactly but
    /// may split or mis-resolve repeats longer than the reads.
    /// </summary>
    /// <remarks>
    /// References: Compeau, Pevzner &amp; Tesler (2011), Nat Biotechnol 29:987–991,
    /// DOI 10.1038/nbt.2023 (overlap graph, Hamiltonian-path layout, NP-completeness);
    /// Blum, Jiang, Li, Tromp &amp; Yannakakis (1994), J ACM 41:630–647 (GREEDY: merge the pair
    /// with maximum overlap; equivalently take overlap-graph edges in non-increasing order that
    /// share no head/tail with a taken edge and close no cycle); Myers (2005), Bioinformatics
    /// 21 Suppl 2:ii79 (contained reads are removed from the overlap/string graph);
    /// Langmead, "Overlap Layout Consensus assembly" (JHU lecture notes), p.4–5, 25, 28
    /// (consensus = per-column majority vote).
    /// </remarks>
    /// <exception cref="ArgumentOutOfRangeException">
    /// <see cref="AssemblyParameters.MinOverlap"/> &lt; 1, or <see cref="AssemblyParameters.MinIdentity"/>
    /// outside [0, 1].
    /// </exception>
    /// <exception cref="ArgumentException">A read is null. (A null or empty read set returns an empty result.)</exception>
    public static AssemblyResult AssembleOLC(
        IReadOnlyList<string> reads,
        AssemblyParameters? parameters = null)
        => AssembleOLC(reads, parameters, includeReverseComplement: false);

    /// <summary>
    /// <see cref="AssembleOLC(IReadOnlyList{string}, AssemblyParameters?)"/> with an explicit strand model.
    /// <paramref name="includeReverseComplement"/> = false (the default of the two-argument overload) is the
    /// single-strand shortest-common-superstring model of GREEDY (Blum et al. 1994; Langmead's
    /// <c>greedy_scs</c>), in which a read and its reverse complement are unrelated strings. With
    /// true, the reads are double-stranded DNA as in real OLC assemblers (Myers 2005 bidirected string
    /// graph; Kececioglu &amp; Myers 1995): every read contributes both orientations as nodes, the
    /// overlap graph is built over oriented reads (a suffix-prefix overlap u → v implies its twin
    /// rc(v) → rc(u) of equal length), a GREEDY edge selection takes an edge together with its twin
    /// (head/tail free for both, no read used twice or twice in one component), contained reads are
    /// detected on either strand, and the consensus of each layout is taken over the reads
    /// reverse-complemented where needed. Each {contig, reverse complement} pair is reported once, as the
    /// ordinally smaller string (case-insensitive); <see cref="AssemblyResult.AssembledReads"/> counts reads
    /// placed on either strand.
    /// </summary>
    public static AssemblyResult AssembleOLC(
        IReadOnlyList<string> reads,
        AssemblyParameters? parameters,
        bool includeReverseComplement)
        => AssembleOLC(reads, parameters, includeReverseComplement, allowIndels: false);

    /// <summary>
    /// <see cref="AssembleOLC(IReadOnlyList{string}, AssemblyParameters?, bool)"/> with optional <b>gapped</b>
    /// overlaps. With <paramref name="allowIndels"/> = false this is the ungapped (Hamming) model. With true the
    /// overlap graph is built from affine-gap suffix/prefix overlap alignments (<see cref="FindAllOverlapsGapped"/>,
    /// ABySS <c>alignOverlap</c> scoring unless <paramref name="scoring"/> is given): an overlap needs
    /// <c>matches ≥ MinOverlap</c> and <c>matches / columns ≥ MinIdentity</c>, edges are taken GREEDY by descending
    /// number of matches, and the consensus of each layout is the consensus of a multiple alignment glued from the
    /// pairwise alignments of consecutive reads (see <c>GappedLayoutConsensus</c>; columns in which gaps outnumber bases are dropped).
    /// Containment detection stays ungapped (a read is contained when a Hamming window of its container matches).
    /// All pairs are aligned, O(N²·L²).
    /// <para><b>Tip pruning</b> (<paramref name="pruneTips"/>, opt-in, default off): Langmead's OLC notes (p.26) say that error-induced
    /// dead-end branches of the overlap graph should be pruned but give no length, and <c>greedy_scs</c> has no such step, so the default
    /// stays off. With true, before the greedy layout the overlap graph is transitively reduced (Myers 2005 Algorithm 1, fuzz 10), its
    /// unbranched chains are compacted and every unit with no edge at one end whose spelled length is below
    /// <paramref name="minTipLength"/> (SGA <c>SGTrimVisitor</c>, <c>assemble -l</c> = <see cref="OlcDefaultTipLength"/> 300) is removed,
    /// for up to <paramref name="tipRounds"/> rounds (<c>-x</c> = <see cref="OlcDefaultTipRounds"/> 10). The reads of a removed unit, and the reads
    /// contained in them, take no part in the layout and are not counted as assembled. Note that SGA's rule also removes a short chain at a
    /// true read-set end that is cut off by a branch.</para>
    /// </summary>
    public static AssemblyResult AssembleOLC(
        IReadOnlyList<string> reads,
        AssemblyParameters? parameters,
        bool includeReverseComplement,
        bool allowIndels,
        OverlapAlignment.Scoring? scoring = null,
        bool pruneTips = false,
        int minTipLength = OlcDefaultTipLength,
        int tipRounds = OlcDefaultTipRounds)
    {
        var (minOverlap, minIdentity, minContigLength) = (parameters ?? DefaultParameters).ResolveOlc();
        var param = new ResolvedOverlapParameters(minOverlap, minIdentity);
        ValidateOverlapThresholds(param.MinOverlap, param.MinIdentity);
        if (pruneTips)
        {
            ArgumentOutOfRangeException.ThrowIfLessThan(minTipLength, 1);
            ArgumentOutOfRangeException.ThrowIfLessThan(tipRounds, 1);
        }

        // A null read set is treated like an empty one (as AssembleDeBruijn); a null read is invalid.
        if (reads == null || reads.Count == 0)
            return new AssemblyResult(Array.Empty<string>(), 0, 0, 0, 0, 0);
        RequireNoNullReads(reads, nameof(reads));

        // Overlap + Layout + Consensus (greedy layout over the substring-free read set).
        // Every read is placed in exactly one layout (as a path member or a contained read); with pruneTips the reads of
        // error-induced dead-end branches (and the reads contained in them) are in none.
        var layouts = BuildContigsFromOverlaps(reads, param, includeReverseComplement, allowIndels, scoring,
            pruneTips ? (minTipLength, tipRounds) : null);

        // Filter by minimum length; a read is assembled when its contig is reported
        // (Velvet usedReads: reads on nodes of at least the minimum contig length).
        var kept = layouts.Where(c => c.Contig.Length >= minContigLength).ToList();
        var contigs = kept.Select(c => c.Contig).ToList();
        int assembledReads = kept.Sum(c => c.ReadCount);

        return CalculateStats(contigs, reads.Count, assembledReads);
    }

    /// <summary>
    /// Assembles reads using the de Bruijn graph (DBG) paradigm and returns its contigs — the
    /// strings spelled by the <b>maximal non-branching paths</b> (unitigs) of the graph.
    /// (1) The reads are decomposed into their <b>distinct</b> k-mers (reads shorter than k
    /// contribute none), so read redundancy (coverage) does not add edges; (2) each distinct k-mer
    /// is a directed edge from its (k-1)-prefix to its (k-1)-suffix node; (3) every maximal
    /// non-branching path — a path whose internal nodes are 1-in-1-out and whose end nodes are not —
    /// and every isolated cycle is spelled out (<c>path[0]</c> + last character of each subsequent
    /// node) as one contig (<see cref="FindMaximalNonBranchingPaths"/>); (4) contigs shorter than
    /// <see cref="AssemblyParameters.MinContigLength"/> are discarded. Every distinct k-mer lies in
    /// exactly one contig; repeats longer than k-2 split the genome at the branch nodes, so a
    /// repeat-free genome is reconstructed as one contig while repeats yield several contigs, each
    /// of which must occur in any genome with this k-mer set.
    /// <para><b>Double-stranded by default</b> (Velvet): every k-mer is entered together with its
    /// reverse complement, so reads from either strand join into one contig and each
    /// {unitig, reverse complement} pair is reported once, as the ordinally smaller string. Use the
    /// overload with <c>includeReverseComplement: false</c> for the single-strand textbook model
    /// (Rosalind BA3K/BA3M).</para>
    /// <para><b>Non-ACGT symbols</b> follow Velvet's read loader (<c>velvetifySequence</c>: every symbol
    /// other than A/C/G/T, either case, becomes <c>N</c>; <c>writeNucleotide</c>: <c>N</c> is stored as
    /// Adenine): the read is upper-cased and each non-ACGT symbol (N, IUPAC codes, U, '-', any other
    /// character) is replaced by <c>A</c> before the k-mers are taken, so a k-mer containing such a symbol
    /// is the k-mer with an A at that position and contigs are over {A, C, G, T}.</para>
    /// </summary>
    /// <remarks>
    /// References: Compeau &amp; Pevzner, <i>Bioinformatics Algorithms</i> ch.3 (Rosalind BA3K
    /// "contigs correspond to strings spelled by maximal non-branching paths in the de Bruijn
    /// graph"; BA3M MaximalNonBranchingPaths, incl. isolated cycles); Zerbino &amp; Birney (2008),
    /// Genome Res 18:821–829, DOI 10.1101/gr.074492.107 ("the fundamental data structure ... is
    /// based on k-mers, not reads, thus high redundancy is naturally handled by the graph without
    /// affecting the number of nodes"; "each k-mer is recorded simultaneously to its reverse
    /// complement"; Simplification: a node with one outgoing arc to a node with
    /// one ingoing arc is merged); Velvet 1.2.10 <c>src/readSet.c</c> <c>velvetifySequence</c>,
    /// <c>src/tightString.c</c> <c>writeNucleotide</c>; Compeau, Pevzner &amp; Tesler (2011), Nat Biotechnol
    /// 29:987–991, DOI 10.1038/nbt.2023; Langmead B., "De Bruijn Graph assembly" (JHU notes),
    /// p.5–9 (nodes/edges), p.18 (spelling), p.24–28 (gaps, coverage and errors make the graph
    /// non-Eulerian, so a single Eulerian walk is not a practical contig definition).
    /// When <paramref name="parameters"/> is null (or a member is), k = <see cref="DeBruijnDefaultKmerSize"/> (31) and
    /// Velvet's minimum contig length 2k − 1 (<see cref="VelvetDefaultMinContigLength"/>) apply.
    /// </remarks>
    /// <exception cref="ArgumentOutOfRangeException"><see cref="AssemblyParameters.KmerSize"/> &lt; 2.</exception>
    public static AssemblyResult AssembleDeBruijn(
        IReadOnlyList<string> reads,
        AssemblyParameters? parameters = null)
        => AssembleDeBruijn(reads, parameters, includeReverseComplement: true);

    /// <summary>
    /// De Bruijn graph assembly as in <see cref="AssembleDeBruijn(IReadOnlyList{string}, AssemblyParameters?)"/>,
    /// with an explicit strand model. With <paramref name="includeReverseComplement"/> = true (the
    /// default of the shorter overload) every k-mer is entered together with its
    /// reverse complement (Velvet: "each k-mer is recorded simultaneously to its reverse complement
    /// ... this ensures that overlaps between reads from opposite strands are taken into account"),
    /// so reads from either strand join into one contig. The resulting graph is
    /// reverse-complement symmetric — each unitig's reverse complement is also a unitig — so each
    /// such pair is reported once, as the ordinally smaller of the two strings. With
    /// <paramref name="includeReverseComplement"/> = false only the forward strand is used (the
    /// single-strand textbook model, Rosalind BA3K/BA3M), and <see cref="AssemblyResult.AssembledReads"/>
    /// counts reads by their forward k-mers. An odd k guarantees no k-mer is its own reverse complement
    /// (Velvet requires odd k); an even k is accepted. Non-ACGT symbols are replaced by A (see the
    /// shorter overload).
    /// <para><b>Arcs.</b> By default (<paramref name="arcsFromReadAdjacencyOnly"/> = true) the arcs are Velvet's
    /// read-consecutive arcs, as in the reference assembler (<c>connectPreNodes</c> always joins only read-consecutive
    /// k-mers): two k-mers are joined only when they are consecutive k-mers of one read (a (k+1)-mer of
    /// a read; <c>preGraphConstruction.c</c> <c>connectPreNodes</c> → <c>createPreArc_pg</c>), so a (k-1)-overlap that no
    /// read spans is no arc — reads that overlap by only k-1 bases (or reads of exactly k bases) are not joined. Tip
    /// clipping, Tour Bus and the coverage cut-off then run on that arc set (every arc query of the unitig graph is
    /// restricted to it). With <paramref name="arcsFromReadAdjacencyOnly"/> = false the arcs are all (k-1)-overlaps of the
    /// k-mer set (the textbook de Bruijn graph of a k-mer composition, Rosalind BA3K/BA3M, Compeau &amp; Pevzner) — also
    /// available as <see cref="AssembleDeBruijnFromKmerComposition"/>.</para>
    /// <para><b>Node numbering.</b> With <paramref name="readOrderNodeNumbering"/> = true (default; double-stranded read arcs, explicit Tour Bus) the Tour Bus
    /// runs on Velvet's own graph of the reads (<c>velveth</c> roadmaps, <c>preGraphConstruction.c</c>, <c>concatenatedPreGraph.c</c>,
    /// <c>graphReConstruction.c</c>): node ids and arc-list order are those of the read order, which decide the heap tie order and the starting
    /// strand. false = the unitig graph (node pair j = j-th spelling in ordinal order).</para>
    /// <para><b>Node contigs.</b> With <paramref name="velvetNodeContigs"/> = true (default since R10-WP2; read-order explicit Tour Bus, odd k; every such assembly since F880, not only those whose Tour Bus merged a bubble) the assembly
    /// stays on Velvet's node graph after the Tour Bus - <c>concatenateGraph</c>, <c>clipTipsHard</c>, <c>-cov_cutoff</c> (<c>removeLowCoverageNodesAndDenounceDubiousReads</c>),
    /// <c>clipTipsHard</c> - and the contigs are its nodes (<c>exportLongNodeSequences</c>, <c>expandNode</c>), exactly as <c>run2.c</c> does: Velvet has no other path, so this is the
    /// reference behaviour; arcs between nodes whose overlaps differ (arcs the Tour Bus re-pointed) are kept and the tip / cut-off stages act on the node graph. false = the earlier route
    /// that re-enters through the k-mer set (documented deviation): it loses those arcs and re-derives the nodes from k-mers, but it keeps the stretches of k-mers seen once at the end of
    /// a read, for which Velvet makes no node (F711), so a lone read still assembles to itself. Without the read-order graph both settings use the k-mer route.</para>
    /// <para><b>Hash length.</b> <c>velveth</c> accepts any k but works with <see cref="VelvethHashLength"/>(k): a k above 31 is reduced to 31 and an even k is decremented (<c>run.c</c>: "Velvet can't work with even length k-mers ... We'll use k-1 instead"), so Velvet's node graph exists for every requested k. With <paramref name="velvethHashLength"/> = true (default since R21a, as <c>velveth</c> always does) the requested k is replaced by that value before anything else runs, the default minimum contig length 2k − 1 included. false = k exactly as given (the earlier default: an even k on the k-mer route, k above 31 kept); the textbook k-mer-composition entry <see cref="AssembleDeBruijnFromKmerComposition"/>, the multi-k drivers and the unitig helpers always use k as given.</para>
    /// </summary>
    /// <param name="emulatePackagedVelvetgUnguardedRead">Default true (R24a, F2203): the Tour Bus reads <c>slowToFastMapping[finish - 1]</c> unguarded as the packaged <c>velvetg</c> 1.2.10 binary does (F1190; it differs only for a slow node that is empty at the front, reads with an A^k stretch); false = the published guarded text.</param>
    /// <remarks>Reference: Zerbino &amp; Birney (2008), Genome Res 18:821, "Construction" and "Structure" (twin nodes).</remarks>
    /// <exception cref="ArgumentOutOfRangeException"><see cref="AssemblyParameters.KmerSize"/> &lt; 2.</exception>
    public static AssemblyResult AssembleDeBruijn(
        IReadOnlyList<string> reads,
        AssemblyParameters? parameters,
        bool includeReverseComplement,
        bool clipTips = true,
        int minTipLength = 0,
        double coverageCutoff = 0,
        bool autoCoverageCutoff = false,
        bool removeBubbles = true,
        int maxBubbleLength = 100,
        double maxBubbleDivergence = 0.2,
        int maxBubbleGaps = 3,
        bool arcsFromReadAdjacencyOnly = true,
        bool explicitTourBus = true,
        bool readOrderNodeNumbering = true,
        bool velvetNodeContigs = true,
        bool velvethHashLength = true,
        bool emulatePackagedVelvetgUnguardedRead = true)
    {
        var resolved = parameters ?? DefaultParameters;
        if (velvethHashLength)
            resolved = resolved with { KmerSize = ApplyVelvethHashLength(resolved.KmerSize ?? DeBruijnDefaultKmerSize) };
        var (k, minContigLength) = resolved.ResolveDeBruijn();
        ValidateDeBruijnK(k);
        ArgumentOutOfRangeException.ThrowIfNegative(minTipLength);
        ArgumentOutOfRangeException.ThrowIfNegative(maxBubbleLength);
        ArgumentOutOfRangeException.ThrowIfNegative(maxBubbleGaps);
        if (double.IsNaN(maxBubbleDivergence) || maxBubbleDivergence < 0 || maxBubbleDivergence > 1)
            throw new ArgumentOutOfRangeException(nameof(maxBubbleDivergence), maxBubbleDivergence,
                "The bubble divergence must lie in [0, 1] (Velvet -max_divergence).");
        if (double.IsNaN(coverageCutoff) || coverageCutoff < 0)
            throw new ArgumentOutOfRangeException(nameof(coverageCutoff), coverageCutoff,
                "The coverage cut-off must be a non-negative number (0 = off).");

        if (reads == null || reads.Count == 0)
            return new AssemblyResult(Array.Empty<string>(), 0, 0, 0, 0, 0);

        // Velvet read loader: upper-case, every non-ACGT symbol -> A (velvetifySequence + writeNucleotide).
        var folded = new string?[reads.Count];
        for (int i = 0; i < folded.Length; i++)
            folded[i] = reads[i] == null ? null : FoldToAcgt(reads[i]);

        bool cleaning = clipTips || removeBubbles || coverageCutoff > 0 || autoCoverageCutoff;

        // Velvet arcs: only between k-mers that are consecutive in a read (the (k+1)-mers of the reads).
        HashSet<string>? readArcs = arcsFromReadAdjacencyOnly ? CollectReadArcs(folded, k, includeReverseComplement) : null;

        // (1) Distinct k-mers through the canonical counter (upper-case keys); the occurrence counts
        // (k-mers = node coverage, (k+1)-mers = arc multiplicity) are kept only when graph cleaning needs them.
        var kmers = new HashSet<string>(StringComparer.Ordinal);
        var kmerCounts = new Dictionary<string, int>(StringComparer.Ordinal);
        var arcCounts = new Dictionary<string, int>(StringComparer.Ordinal);
        foreach (string? read in folded)
        {
            if (read == null || read.Length < k)
                continue; // a read shorter than k contributes no k-mers (Langmead DBG p.16)

            foreach (KeyValuePair<string, int> entry in read.AsSpan().CountKmersSpan(k))
            {
                kmers.Add(entry.Key);
                if (includeReverseComplement)
                    kmers.Add(ReverseComplement(entry.Key));
                if (cleaning)
                    kmerCounts[entry.Key] = kmerCounts.GetValueOrDefault(entry.Key) + entry.Value;
            }

            if ((clipTips || removeBubbles) && read.Length > k)
            {
                foreach (KeyValuePair<string, int> entry in read.AsSpan().CountKmersSpan(k + 1))
                    arcCounts[entry.Key] = arcCounts.GetValueOrDefault(entry.Key) + entry.Value;
            }
        }

        // (1b) Velvet graph cleaning: tip clipping, Tour Bus bubble removal and the coverage cut-off (see CleanDeBruijnKmers).
        var nodeExport = velvetNodeContigs ? new VelvetNodeExport { EmulatePackagedUnguardedRead = emulatePackagedVelvetgUnguardedRead } : null;
        if (cleaning)
        {
            kmers = CleanDeBruijnKmers(
                kmers, k, includeReverseComplement, kmerCounts, arcCounts,
                clipTips, minTipLength > 0 ? minTipLength : 2 * k, coverageCutoff, autoCoverageCutoff,
                removeBubbles, maxBubbleLength, maxBubbleDivergence, maxBubbleGaps, readArcs, explicitTourBus,
                readOrderNodeNumbering && readArcs != null && includeReverseComplement ? folded.Where(r => r != null).Select(r => r!).ToList() : null,
                nodeExport);
        }

        // F732: the Tour Bus merged something on Velvet's read-order graph and the assembly stayed on that graph: its nodes are the contigs.
        if (nodeExport is { Used: true })
        {
            var nodeContigs = nodeExport.Contigs.Where(c => c.Length >= minContigLength).ToList();
            return CalculateStats(nodeContigs, reads.Count, CountReadsInContigs(folded, nodeContigs, k, includeReverseComplement));
        }

        // (2) One edge per distinct k-mer; nodes and edges in ordinal order for determinism.
        // (3) Contigs = spelled maximal non-branching paths and isolated cycles.
        var paths = readArcs == null
            ? FindMaximalNonBranchingPaths(BuildKmerGraph(kmers))
            : FindReadArcPaths(kmers, k, readArcs, out _);
        var contigs = includeReverseComplement
            ? SpellStrandPairsOnce(paths)
            : paths.Select(SpellPath).ToList();

        // (4) Filter by minimum contig length.
        contigs = contigs.Where(c => c.Length >= minContigLength).ToList();

        // (5) A read is assembled when at least one of its k-mers (or, double-stranded, their
        // reverse complement) lies in a reported contig — Velvet usedReads (graphStats.c).
        return CalculateStats(contigs, reads.Count, CountReadsInContigs(folded, contigs, k, includeReverseComplement));
    }

    /// <summary>
    /// De Bruijn graph of a <b>k-mer composition</b> (Rosalind BA3K/BA3M; Compeau &amp; Pevzner ch. 3): the reads are
    /// the k-mers of the genome (e.g. reads of length k), and the graph's arcs are all (k-1)-overlaps of the k-mer set,
    /// not only those spanned by one read. Delegates to
    /// <see cref="AssembleDeBruijn(IReadOnlyList{string}, AssemblyParameters?, bool, bool, int, double, bool, bool, int, double, int, bool, bool, bool, bool, bool)"/>
    /// with <c>arcsFromReadAdjacencyOnly: false</c> (the read-assembly default is Velvet's read-consecutive arcs,
    /// where reads of exactly k bases have no arcs). Single strand and no graph cleaning by default (the textbook model).
    /// </summary>
    public static AssemblyResult AssembleDeBruijnFromKmerComposition(
        IReadOnlyList<string> kmers,
        AssemblyParameters? parameters = null,
        bool includeReverseComplement = false,
        bool clipTips = false,
        bool removeBubbles = false)
        => AssembleDeBruijn(kmers, parameters, includeReverseComplement, clipTips, 0, 0, false, removeBubbles,
            arcsFromReadAdjacencyOnly: false, velvethHashLength: false);

    /// <summary>The k-mer de Bruijn graph: one edge (k-1)-prefix → (k-1)-suffix per distinct k-mer, in ordinal order.</summary>
    private static Dictionary<string, List<string>> BuildKmerGraph(IEnumerable<string> kmers)
    {
        var graph = new Dictionary<string, List<string>>(StringComparer.Ordinal);
        foreach (string kmer in kmers.Order(StringComparer.Ordinal))
        {
            string prefix = kmer[..^1];
            if (!graph.TryGetValue(prefix, out var successors))
                graph[prefix] = successors = new List<string>();
            successors.Add(kmer[1..]);
        }

        return graph;
    }

    /// <summary>
    /// Builds the directed overlap graph for a set of reads: for every ordered pair
    /// (i, j), i ≠ j, reports the longest suffix-of-read[i] / prefix-of-read[j] overlap
    /// whose length is ≥ <paramref name="minOverlap"/> and whose identity is
    /// ≥ <paramref name="minIdentity"/>. Each returned <see cref="Overlap"/> is an edge
    /// i → j with weight <see cref="Overlap.OverlapLength"/>. Self-overlaps are excluded.
    /// </summary>
    /// <remarks>
    /// Overlap definition and "report only the longest suffix/prefix match" per
    /// Langmead, "Overlap Layout Consensus assembly" (JHU lecture notes), p.5, p.10;
    /// overlap-graph edge semantics per Compeau, Pevzner &amp; Tesler (2011),
    /// Nat Biotechnol 29:987–991, DOI 10.1038/nbt.2023. The result is exactly that of the all-pairs
    /// <see cref="FindOverlap"/> scan (read i ascending, j ascending), computed with a pigeonhole k-mer
    /// prefilter: an overlap of length L with ≤ m(L) = max{h : (L − h)/L ≥ <paramref name="minIdentity"/>}
    /// mismatches contains an exact segment of length ⌊L/(m(L)+1)⌋, so only (i, j, L) combinations
    /// sharing an exact seed of length min_L ⌊L/(m(L)+1)⌋ are verified (brute force when that is &lt; 1).
    /// Approximate overlaps are why this is not the exact-match suffix-tree O(N+a) method (Langmead OLC p.16).
    /// With <paramref name="minIdentity"/> = 1.0 (exact overlaps) the all-pairs suffix–prefix problem is solved on a
    /// generalized suffix array (Gusfield §7.10; Ohlebusch &amp; Gog 2010; <c>SequenceAssembler.OverlapIndex.cs</c>) with the same edges in the same order.
    /// </remarks>
    /// <exception cref="ArgumentNullException"><paramref name="reads"/> is null.</exception>
    /// <exception cref="ArgumentException">A read is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="minOverlap"/> &lt; 1 or <paramref name="minIdentity"/> outside [0, 1].</exception>
    public static IReadOnlyList<Overlap> FindAllOverlaps(
        IReadOnlyList<string> reads,
        int minOverlap = 20,
        double minIdentity = 0.9)
    {
        ValidateOverlapThresholds(minOverlap, minIdentity);
        ArgumentNullException.ThrowIfNull(reads);
        RequireNoNullReads(reads, nameof(reads));
        return FindAllOverlapsCore(reads, minOverlap, minIdentity, CancellationToken.None, null);
    }

    /// <summary>
    /// Finds all overlaps between reads with cancellation support.
    /// Useful for large read sets.
    /// </summary>
    /// <param name="reads">Collection of sequence reads.</param>
    /// <param name="minOverlap">Minimum overlap length.</param>
    /// <param name="minIdentity">Minimum identity threshold (0.0-1.0).</param>
    /// <param name="cancellationToken">Cancellation token for long-running operations.</param>
    /// <param name="progress">Optional progress reporter (0.0 to 1.0).</param>
    /// <returns>List of overlaps found.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="reads"/> is null.</exception>
    /// <exception cref="ArgumentException">A read is null.</exception>
    public static IReadOnlyList<Overlap> FindAllOverlaps(
        IReadOnlyList<string> reads,
        int minOverlap,
        double minIdentity,
        CancellationToken cancellationToken,
        IProgress<double>? progress = null)
    {
        ValidateOverlapThresholds(minOverlap, minIdentity);
        ArgumentNullException.ThrowIfNull(reads);
        RequireNoNullReads(reads, nameof(reads));
        var result = FindAllOverlapsCore(reads, minOverlap, minIdentity, cancellationToken, progress);
        progress?.Report(1.0);
        return result;
    }

    /// <summary>
    /// Shared body of both <c>FindAllOverlaps</c> overloads. Output is, edge for edge and in the
    /// same order (read i ascending, read j ascending), the all-pairs
    /// <see cref="FindOverlap"/> scan; the seed prefilter below only skips (i, j, length)
    /// combinations that provably cannot qualify, so the result is identical to the brute-force scan.
    /// </summary>
    internal static List<Overlap> FindAllOverlapsCore(
        IReadOnlyList<string> reads, int minOverlap, double minIdentity,
        CancellationToken cancellationToken, IProgress<double>? progress,
        bool useSeedFilter = true, bool useSuffixArray = true)
    {
        int n = reads.Count;
        var overlaps = new List<Overlap>();

        // Exact overlaps (identity 1.0): generalized suffix array, Gusfield §7.10 / Ohlebusch & Gog 2010 (see OverlapIndex).
        // Same edges, same order as the brute-force scan below (useSeedFilter: false stays the O(k² n) reference).
        if (useSeedFilter && minIdentity >= 1.0 && n > 1)
        {
            var folded = new string[n];
            for (int r = 0; r < n; r++)
                folded[r] = SequenceCase.ToUpperAscii(reads[r]);
            foreach (var (i, j, length) in new ReadSuffixArray(folded).AllPairsSuffixPrefix(minOverlap, cancellationToken))
                overlaps.Add(new Overlap(i, j, length, reads[i].Length - length, 0));
            return overlaps;
        }

        int seed = useSeedFilter ? PigeonholeSeedLength(reads, minOverlap, minIdentity) : 0;

        // Approximate overlaps (identity < 1), R3-WP10: per-length pigeonhole seeds on the generalized suffix array
        // (useSuffixArray: false keeps the single global-seed k-mer index below as the reference). Same edges, same order.
        if (seed >= 1 && useSuffixArray && n > 1)
            return FindAllOverlapsApproximate(reads, minOverlap, minIdentity, cancellationToken, progress);

        if (seed < 1)
        {
            // Brute force: every ordered pair (also the fallback when no exact seed is guaranteed).
            for (int i = 0; i < n; i++)
            {
                cancellationToken.ThrowIfCancellationRequested();
                progress?.Report((double)i / n);
                for (int j = 0; j < n; j++)
                {
                    if (i == j) continue;
                    var overlap = FindOverlap(reads[i], reads[j], minOverlap, minIdentity);
                    if (overlap.HasValue)
                        overlaps.Add(new Overlap(i, j, overlap.Value.length, overlap.Value.pos1, overlap.Value.pos2));
                }
            }

            return overlaps;
        }

        // --- k-mer index (k = seed) over every read, case-insensitive (the identity is, too).
        var upper = new string[n];
        var index = new Dictionary<string, List<(int read, int pos)>>(StringComparer.Ordinal);
        var lookup = index.GetAlternateLookup<ReadOnlySpan<char>>();
        for (int r = 0; r < n; r++)
        {
            upper[r] = SequenceCase.ToUpperAscii(reads[r]);
            for (int p = 0; p + seed <= upper[r].Length; p++)
            {
                var key = upper[r].AsSpan(p, seed);
                if (!lookup.TryGetValue(key, out var list))
                    index[key.ToString()] = list = new List<(int, int)>();
                list.Add((r, p));
            }
        }

        var seen = new HashSet<long>();
        var candidates = new List<(int j, int length)>();
        for (int i = 0; i < n; i++)
        {
            cancellationToken.ThrowIfCancellationRequested();
            progress?.Report((double)i / n);

            string ui = upper[i];
            int leni = ui.Length;
            seen.Clear();
            candidates.Clear();
            for (int p = 0; p + seed <= leni; p++)
            {
                if (!lookup.TryGetValue(ui.AsSpan(p, seed), out var hits)) continue;
                foreach (var (j, q) in hits)
                {
                    if (j == i || q > p) continue; // suffix of i starts at p - q >= 0
                    int length = leni - (p - q);   // overlap length implied by this seed diagonal
                    if (length < minOverlap || length > reads[j].Length) continue;
                    if (seen.Add(((long)j << 32) | (uint)length))
                        candidates.Add((j, length));
                }
            }

            // Per j the longest qualifying length wins, exactly as FindOverlap's descending scan.
            candidates.Sort(static (x, y) => x.j != y.j ? x.j.CompareTo(y.j) : y.length.CompareTo(x.length));
            int lastJ = -1;
            foreach (var (j, length) in candidates)
            {
                if (j == lastJ) continue;
                if (WindowIdentity(reads[i].AsSpan(leni - length), reads[j].AsSpan(0, length)) >= minIdentity)
                {
                    overlaps.Add(new Overlap(i, j, length, leni - length, 0));
                    lastJ = j;
                }
            }
        }

        return overlaps;
    }

    /// <summary>
    /// Length s of a k-mer that every qualifying overlap must share exactly (pigeonhole): an
    /// overlap of length L with identity ≥ <paramref name="minIdentity"/> has at most m(L) =
    /// max{h : (L − h)/L ≥ minIdentity} mismatches, so cutting it into m(L) + 1 segments leaves one
    /// mismatch-free segment of length ≥ ⌊L / (m(L) + 1)⌋. s is the minimum of that over every
    /// possible L in [minOverlap, longest read]; 0 means no seed is guaranteed (brute force).
    /// </summary>
    private static int PigeonholeSeedLength(IReadOnlyList<string> reads, int minOverlap, double minIdentity)
    {
        int maxLen = 0;
        foreach (string r in reads) maxLen = Math.Max(maxLen, r.Length);
        if (maxLen < minOverlap) return 0; // no overlap can exist; brute force is trivially cheap

        int seed = int.MaxValue;
        for (int length = minOverlap; length <= maxLen; length++)
        {
            seed = Math.Min(seed, length / (MaxAllowedMismatches(length, minIdentity) + 1));
            if (seed < 1) return 0;
        }

        return seed;
    }

    /// <summary>
    /// Finds the longest suffix-of-<paramref name="seq1"/> / prefix-of-<paramref name="seq2"/>
    /// overlap whose length is ≥ <paramref name="minOverlap"/> and whose identity is
    /// ≥ <paramref name="minIdentity"/>; returns the overlap length and the 0-based start
    /// positions (<c>pos1</c> in seq1, <c>pos2</c> = 0 in seq2), or <c>null</c> if none.
    /// Only the single longest qualifying overlap is reported (Langmead OLC p.5, p.10).
    /// Identity is <c>1 − Hamming/L</c> over the length-<c>L</c> window (case-insensitive).
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">
    /// <paramref name="minOverlap"/> &lt; 1 (an overlap of length 0 is no overlap), or
    /// <paramref name="minIdentity"/> outside [0, 1].
    /// </exception>
    /// <exception cref="ArgumentNullException"><paramref name="seq1"/> or <paramref name="seq2"/> is null.</exception>
    public static (int length, int pos1, int pos2)? FindOverlap(
        string seq1, string seq2,
        int minOverlap = 20,
        double minIdentity = 0.9)
    {
        ValidateOverlapThresholds(minOverlap, minIdentity);
        ArgumentNullException.ThrowIfNull(seq1);
        ArgumentNullException.ThrowIfNull(seq2);

        // Check if suffix of seq1 overlaps with prefix of seq2
        int maxPossible = Math.Min(seq1.Length, seq2.Length);

        for (int overlapLen = maxPossible; overlapLen >= minOverlap; overlapLen--)
        {
            var suffix = seq1.AsSpan(seq1.Length - overlapLen);
            var prefix = seq2.AsSpan(0, overlapLen);

            if (WindowIdentity(suffix, prefix) >= minIdentity)
            {
                return (overlapLen, seq1.Length - overlapLen, 0);
            }
        }

        return null;
    }

    /// <summary>
    /// Calculates the fractional identity of two equal-length strings,
    /// <c>1 − HammingDistance / length</c> (case-insensitive). Returns 0 for unequal lengths
    /// and 1 for two empty strings.
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="seq1"/> or <paramref name="seq2"/> is null.</exception>
    public static double CalculateIdentity(string seq1, string seq2)
    {
        ArgumentNullException.ThrowIfNull(seq1);
        ArgumentNullException.ThrowIfNull(seq2);
        if (seq1.Length != seq2.Length) return 0;
        return WindowIdentity(seq1, seq2);
    }

    /// <summary>
    /// Identity of two equal-length windows via the canonical Hamming distance
    /// (<see cref="SequenceExtensions.HammingDistance(ReadOnlySpan{char}, ReadOnlySpan{char})"/>, PAT-APPROX-001).
    /// </summary>
    private static double WindowIdentity(ReadOnlySpan<char> a, ReadOnlySpan<char> b)
    {
        if (a.Length == 0) return 1;
        return (double)(a.Length - a.HammingDistance(b)) / a.Length; // matches / L
    }

    /// <summary>A null element of a read/contig set is invalid input (not an empty sequence).</summary>
    private static void RequireNoNullReads(IReadOnlyList<string> reads, string paramName)
    {
        for (int i = 0; i < reads.Count; i++)
        {
            if (reads[i] is null)
                throw new ArgumentException($"{paramName}[{i}] is null.", paramName);
        }
    }

    private static void ValidateOverlapThresholds(int minOverlap, double minIdentity)
    {
        if (minOverlap < 1)
            throw new ArgumentOutOfRangeException(nameof(minOverlap), minOverlap,
                "Minimum overlap length must be at least 1.");
        if (double.IsNaN(minIdentity) || minIdentity < 0.0 || minIdentity > 1.0)
            throw new ArgumentOutOfRangeException(nameof(minIdentity), minIdentity,
                "Minimum identity must be in [0, 1].");
    }

    /// <summary>
    /// Finds, for read <paramref name="j"/>, the read that contains it: a read that dominates it
    /// (strictly longer, or equal length and lower index — so identical copies keep the first)
    /// and has a length-|j| window with identity ≥ <paramref name="minIdentity"/>. Among several
    /// containers the longest (then lowest-index) wins; within it the leftmost best window.
    /// With <paramref name="bothStrands"/> the container's reverse complement is searched too
    /// (<c>Reversed</c> = the window is on the reverse complement; <c>Offset</c> is then its start on
    /// that reverse complement). Reads shorter than <paramref name="minOverlap"/> are never treated as
    /// contained (an overlap shorter than the threshold is not an overlap).
    /// </summary>
    internal static (int Container, int Offset, bool Reversed)? FindContainer(
        IReadOnlyList<string> reads, string[]? reverse, int j, int minOverlap, double minIdentity)
    {
        string read = reads[j];
        if (read.Length < minOverlap) return null;

        (int, int, bool)? best = null;
        for (int i = 0; i < reads.Count; i++)
        {
            if (i == j) continue;
            string host = reads[i];
            bool dominates = host.Length > read.Length || (host.Length == read.Length && i < j);
            if (!dominates) continue;
            if (best.HasValue)
            {
                string cur = reads[best.Value.Item1];
                if (host.Length <= cur.Length) continue; // keep the longest (ties: lowest index)
            }

            int bestPos = -1;
            bool bestReversed = false;
            double bestId = -1;
            for (int strand = 0; strand < (reverse is null ? 1 : 2); strand++)
            {
                string window = strand == 0 ? host : reverse![i];
                for (int p = 0; p + read.Length <= window.Length; p++)
                {
                    double id = WindowIdentity(window.AsSpan(p, read.Length), read);
                    if (id >= minIdentity && id > bestId)
                    {
                        bestId = id;
                        bestPos = p;
                        bestReversed = strand == 1;
                        if (id == 1.0) break;
                    }
                }

                if (bestId == 1.0) break;
            }

            if (bestPos >= 0)
                best = (i, bestPos, bestReversed);
        }

        return best;
    }

    /// <summary>
    /// Containment removal shared by the greedy OLC layout and the string graph: for every read the container
    /// (<see cref="FindContainer"/>) or null; the indices of the non-contained reads (graph nodes); and the
    /// read → node map (-1 when contained).
    /// </summary>
    internal static ((int Container, int Offset, bool Reversed)?[] ContainedIn, List<int> NodeIndex, int[] NodeOf)
        RemoveContainedReads(IReadOnlyList<string> reads, string[]? reverse, AssemblyParameters parameters)
    {
        var (minOverlap, minIdentity, _) = parameters.ResolveOlc();
        return RemoveContainedReads(reads, reverse, new ResolvedOverlapParameters(minOverlap, minIdentity));
    }

    internal static ((int Container, int Offset, bool Reversed)?[] ContainedIn, List<int> NodeIndex, int[] NodeOf)
        RemoveContainedReads(IReadOnlyList<string> reads, string[]? reverse, ResolvedOverlapParameters param)
    {
        int n = reads.Count;
        var containedIn = new (int Container, int Offset, bool Reversed)?[n];
        if (param.MinIdentity >= 1.0 && n > 1)
        {
            // exact containment: substring search in the generalized suffix array (OverlapIndex), same container/offset as the scan
            containedIn = FindContainersExact(reads, reverse, param.MinOverlap);
        }
        else if (n > 1)
        {
            // approximate containment: exact-seed (pigeonhole) candidate windows from the generalized suffix array, verified by the window identity
            containedIn = FindContainersApproximate(reads, reverse, param.MinOverlap, param.MinIdentity);
        }

        var nodeIndex = new List<int>(); // non-contained reads
        var nodeOf = new int[n];         // read -> index in nodeIndex, -1 when contained
        for (int i = 0; i < n; i++)
        {
            nodeOf[i] = -1;
            if (!containedIn[i].HasValue)
            {
                nodeOf[i] = nodeIndex.Count;
                nodeIndex.Add(i);
            }
        }

        return (containedIn, nodeIndex, nodeOf);
    }

    /// <summary>
    /// Each contained read resolved to its non-contained root (container chains composed): the orientation
    /// (true = reverse complement) and start of the read in the root's forward frame, grouped by root read.
    /// </summary>
    internal static Dictionary<int, List<(int Read, bool Reversed, int Offset)>> PlaceContainedReads(
        IReadOnlyList<string> reads,
        (int Container, int Offset, bool Reversed)?[] containedIn,
        int[] nodeOf)
    {
        int n = reads.Count;
        // Iterative (a containment chain can be as long as the read set) and memoised (every link is composed once).
        var resolved = new (int Root, bool Reversed, int Offset)?[n];
        var chain = new Stack<int>();
        (int Root, bool Reversed, int Offset) ResolveRoot(int j)
        {
            for (int x = j; !resolved[x].HasValue; x = containedIn[x]!.Value.Container)
            {
                chain.Push(x);
                if (!containedIn[containedIn[x]!.Value.Container].HasValue) break;
            }

            while (chain.Count > 0)
            {
                int x = chain.Pop();
                var (c, off, rev) = containedIn[x]!.Value;
                int len = reads[x].Length;
                // Placement in the container's forward frame.
                bool orient = rev;
                int offset = rev ? reads[c].Length - off - len : off;
                if (!containedIn[c].HasValue)
                {
                    resolved[x] = (c, orient, offset);
                    continue;
                }

                var (root, cRev, cOff) = resolved[c]!.Value;
                resolved[x] = cRev
                    ? (root, !orient, cOff + reads[c].Length - offset - len)
                    : (root, orient, cOff + offset);
            }

            return resolved[j]!.Value;
        }

        var placedByRoot = new Dictionary<int, List<(int Read, bool Reversed, int Offset)>>();
        for (int j = 0; j < n; j++)
        {
            if (nodeOf[j] >= 0) continue;
            var (root, rev, off) = ResolveRoot(j);
            if (!placedByRoot.TryGetValue(root, out var list))
                placedByRoot[root] = list = new List<(int, bool, int)>();
            list.Add((j, rev, off));
        }

        return placedByRoot;
    }

    /// <summary>
    /// The overlap edges over oriented reads (id = read * strands + orientation) shared by the greedy OLC layout and
    /// the string graph: <see cref="FindAllOverlaps"/> (Hamming) or <see cref="FindAllOverlapsGapped"/> (then the
    /// edge weight is the number of matches and the alignments are returned by (from, to)); an edge u → v and its
    /// twin rc(v) → rc(u) have the same length; edges between the two orientations of one read are dropped.
    /// </summary>
    private static (IEnumerable<Overlap> Edges, Dictionary<(int, int), GappedOverlap>? Alignments) FindOrientedOverlaps(
        List<string> oriented, int strands, ResolvedOverlapParameters param, bool gapped, OverlapAlignment.Scoring? scoring)
    {
        Dictionary<(int, int), GappedOverlap>? alignments = null;
        IEnumerable<Overlap> found;
        if (gapped)
        {
            alignments = new Dictionary<(int, int), GappedOverlap>();
            foreach (var g in FindAllOverlapsGapped(oriented, param.MinOverlap, param.MinIdentity, scoring))
                alignments[(g.ReadIndex1, g.ReadIndex2)] = g;
            found = alignments.Values.Select(g => new Overlap(g.ReadIndex1, g.ReadIndex2, g.Matches, g.Position1, 0));
        }
        else
        {
            found = FindAllOverlaps(oriented, param.MinOverlap, param.MinIdentity);
        }

        return (found.Where(o => o.ReadIndex1 / strands != o.ReadIndex2 / strands).ToList(), alignments);
    }

    /// <summary>
    /// The contig or its reverse complement, whichever is the ordinally smaller string (case-insensitive), so a
    /// {contig, reverse complement} pair is reported once.
    /// </summary>
    private static string SmallerStrand(string contig)
    {
        string rc = ReverseComplement(contig);
        return string.Compare(rc, contig, StringComparison.OrdinalIgnoreCase) < 0 ? rc : contig;
    }

    /// <summary>
    /// Consensus of one layout path over oriented nodes (shared by the greedy OLC layout and the string-graph
    /// unitigs): every read on the path is placed at the cumulative offset of its predecessor (read length minus
    /// the overlap to the successor), the contained reads of each path read are placed inside it, and the contig is
    /// the column-wise majority vote (<see cref="ComputeConsensus(IReadOnlyList{string}, double, char)"/>) — or,
    /// for gapped overlaps, the glued alignment consensus. Returns the contig (not yet strand-canonicalised) and
    /// the number of reads in the layout (path reads plus contained reads).
    /// </summary>
    private static (string Contig, int ReadCount) SpellLayoutContig(
        IReadOnlyList<int> path,
        int[] overlapToSuccessor,
        int strands,
        List<int> nodeIndex,
        IReadOnlyList<string> reads,
        string[]? reverse,
        List<string> oriented,
        Dictionary<int, List<(int Read, bool Reversed, int Offset)>> placedByRoot,
        Dictionary<(int, int), GappedOverlap>? alignments)
    {
        bool bothStrands = strands == 2;
        var rows = new List<(int offset, string read)>();
        var pathReads = new List<string>();
        var pathLinks = new List<GappedOverlap>();
        var pathContained = new List<IReadOnlyList<(int At, string Read)>>();
        int offsetInContig = 0;
        for (int k = 0; k < path.Count; k++)
        {
            int current = path[k];
            int root = nodeIndex[current / strands];
            bool rootReversed = bothStrands && (current & 1) == 1;
            rows.Add((offsetInContig, rootReversed ? reverse![root] : reads[root]));
            var containedHere = new List<(int At, string Read)>();
            if (placedByRoot.TryGetValue(root, out var contained))
            {
                foreach (var (read, rev, off) in contained)
                {
                    int len = reads[read].Length;
                    // Reverse-complemented root: mirror the placement inside the root.
                    bool useReverse = rev ^ rootReversed;
                    int at = rootReversed ? reads[root].Length - off - len : off;
                    string text = useReverse ? reverse![read] : reads[read];
                    rows.Add((offsetInContig + at, text));
                    containedHere.Add((at, text));
                }
            }

            pathReads.Add(oriented[current]);
            pathContained.Add(containedHere);
            if (k + 1 < path.Count)
            {
                int next = path[k + 1];
                offsetInContig += oriented[current].Length - overlapToSuccessor[current];
                if (alignments is not null) pathLinks.Add(alignments[(current, next)]);
            }
        }

        string contig;
        if (rows.Count == 1)
            contig = rows[0].read; // a one-read layout: its consensus is the read itself (returned verbatim)
        else if (alignments is not null)
            contig = GappedLayoutConsensus(pathReads, pathLinks, pathContained);
        else
            // Ungapped layout: pad each read with gap symbols to its column offset and take the
            // column-wise majority vote (Biopython dumb_consensus rule; ties -> 'N', upper-cased).
            contig = ComputeConsensus(rows.Select(r => new string(GapDash, r.offset) + r.read).ToList(), OlcConsensusThreshold);

        return (contig, rows.Count);
    }

    /// <summary>
    /// Overlap → Layout → Consensus for <see cref="AssembleOLC(IReadOnlyList{string}, AssemblyParameters?, bool)"/>:
    /// removes contained reads, lays out the substring-free reads with the GREEDY edge-selection rule
    /// (non-increasing overlap; out(u) = 0, in(v) = 0, no cycle) over oriented reads (one orientation, or
    /// both with every edge consumed together with its twin), places contained reads inside their
    /// containers, and computes each contig as the majority-vote consensus of its ungapped layout columns.
    /// </summary>
    private static List<(string Contig, int ReadCount)> BuildContigsFromOverlaps(
        IReadOnlyList<string> reads,
        ResolvedOverlapParameters param,
        bool bothStrands,
        bool gapped = false,
        OverlapAlignment.Scoring? scoring = null,
        (int MinTipLength, int Rounds)? tips = null)
    {
        int strands = bothStrands ? 2 : 1;
        string[]? reverse = bothStrands ? reads.Select(ReverseComplement).ToArray() : null;

        // --- Containment (Myers 2005): contained reads are removed from the overlap graph.
        var (containedIn, nodeIndex, nodeOf) = RemoveContainedReads(reads, reverse, param);

        // --- Oriented nodes: id = node * strands + orientation (0 forward, 1 reverse complement);
        // the twin of an oriented node is id ^ 1 (bidirected graph, Myers 2005).
        int m = nodeIndex.Count;
        var oriented = new List<string>(m * strands);
        foreach (int r in nodeIndex)
        {
            oriented.Add(reads[r]);
            if (bothStrands) oriented.Add(reverse![r]);
        }

        // --- Overlap graph over oriented reads (shared with the string graph).
        var (found, alignments) = FindOrientedOverlaps(oriented, strands, param, gapped, scoring);

        // --- Optional terminal-branch pruning (SGA SGTrimVisitor on the transitively reduced graph): a pruned read
        // keeps no edge and is placed in no layout; reads contained in it are dropped with it.
        var pruned = new bool[m];
        if (tips is { } tip)
        {
            var found1 = found.ToList();
            pruned = PruneOverlapTips(oriented, strands, found1, alignments, tip.MinTipLength, tip.Rounds);
            found = found1.Where(o => !pruned[o.ReadIndex1 / strands] && !pruned[o.ReadIndex2 / strands]);
        }

        var edges = found
            .OrderByDescending(o => o.OverlapLength)
            .ThenBy(o => o.ReadIndex1)
            .ThenBy(o => o.ReadIndex2)
            .ToList();

        // --- Layout: GREEDY (Blum et al. 1994) with a union-find cycle check on reads, so a read
        // never occurs twice (not even as its own reverse complement) in one path.
        int total = m * strands;
        var successor = new int[total];
        var overlapToSuccessor = new int[total];
        var hasPredecessor = new bool[total];
        var components = new DisjointSets(m);
        Array.Fill(successor, -1);

        foreach (var e in edges)
        {
            int u = e.ReadIndex1, v = e.ReadIndex2;
            if (successor[u] != -1 || hasPredecessor[v]) continue;
            int ru = components.Find(u / strands), rv = components.Find(v / strands);
            if (ru == rv) continue; // would close a cycle
            if (alignments is not null && bothStrands && !alignments.ContainsKey((v ^ 1, u ^ 1))) continue; // twin must qualify too
            successor[u] = v;
            overlapToSuccessor[u] = e.OverlapLength;
            hasPredecessor[v] = true;
            if (bothStrands)
            {
                // The twin edge rc(v) -> rc(u) is the same overlap read from the other strand.
                successor[v ^ 1] = u ^ 1;
                overlapToSuccessor[v ^ 1] = e.OverlapLength;
                hasPredecessor[u ^ 1] = true;
            }

            components.Union(ru, rv);
        }

        // Each contained read placed in the frame of its non-contained root.
        var placedByRoot = PlaceContainedReads(reads, containedIn, nodeOf);

        // --- Consensus: one contig per greedy path (every path starts at a node with no predecessor);
        // with two strands a path and its reverse complement are the same contig, reported once.
        var visited = new bool[m];
        var contigs = new List<(string Contig, int ReadCount)>();
        for (int start = 0; start < total; start++)
        {
            if (hasPredecessor[start] || visited[start / strands] || pruned[start / strands]) continue;

            var path = new List<int>();
            for (int cur = start; cur != -1; cur = successor[cur])
            {
                visited[cur / strands] = true;
                path.Add(cur);
            }

            var (contig, readCount) = SpellLayoutContig(
                path, overlapToSuccessor, strands, nodeIndex, reads, reverse, oriented, placedByRoot, alignments);

            if (bothStrands)
                contig = SmallerStrand(contig);

            contigs.Add((contig, readCount));
        }

        return contigs;
    }

    /// <summary>
    /// Builds the de Bruijn multigraph for a set of reads at k-mer length
    /// <paramref name="k"/>. Each input k-mer becomes one directed edge from its left
    /// (k-1)-mer (prefix, <c>kmer[0..k-1]</c>) to its right (k-1)-mer (suffix,
    /// <c>kmer[1..k]</c>); the graph nodes are the distinct (k-1)-mers. The result is the
    /// out-adjacency multimap: <c>graph[u]</c> lists the suffix node for every k-mer whose
    /// prefix is <c>u</c>, so a k-mer that occurs more than once yields a repeated
    /// (multi-)edge. Reads shorter than <paramref name="k"/> contribute no k-mers and are
    /// silently skipped.
    /// </summary>
    /// <param name="reads">Input reads (k-mers are read left-to-right, no reverse-complement).</param>
    /// <param name="k">k-mer length; must be ≥ 2 so that the (k-1)-mer nodes are non-empty.</param>
    /// <returns>Out-adjacency multimap from each (k-1)-mer node to its successor nodes.</returns>
    /// <exception cref="ArgumentOutOfRangeException">If <paramref name="k"/> &lt; 2.</exception>
    /// <remarks>
    /// Node/edge definition and the prefix/suffix split per Langmead B., "De Bruijn Graph
    /// assembly" (JHU lecture notes), p.5-9, p.16; multiedges per the same notes p.8.
    /// </remarks>
    public static Dictionary<string, List<string>> BuildDeBruijnGraph(
        IReadOnlyList<string> reads, int k)
    {
        ValidateDeBruijnK(k);

        var graph = new Dictionary<string, List<string>>();

        if (reads == null)
            return graph;

        // Span lookup: a node string is allocated only for its first occurrence as a prefix.
        var nodes = graph.GetAlternateLookup<ReadOnlySpan<char>>();

        foreach (string read in reads)
        {
            if (read == null || read.Length < k)
                continue; // A read shorter than k contributes no k-mers (Langmead DBG p.16).

            // Chop the read into k-mers (canonical enumerator): i in [0, read.Length - k].
            foreach (ReadOnlySpan<char> kmer in read.AsSpan().EnumerateKmers(k))
            {
                ReadOnlySpan<char> prefix = kmer[..(k - 1)]; // left (k-1)-mer
                ReadOnlySpan<char> suffix = kmer[1..];       // right (k-1)-mer

                if (!nodes.TryGetValue(prefix, out var neighbors))
                {
                    neighbors = new List<string>();
                    nodes[prefix] = neighbors;
                }

                neighbors.Add(suffix.ToString());
            }
        }

        return graph;
    }

    /// <summary>
    /// Finds all maximal non-branching paths of a directed (multi)graph given as an
    /// out-adjacency list (Compeau &amp; Pevzner, <i>Bioinformatics Algorithms</i> ch.3; Rosalind
    /// BA3M MaximalNonBranchingPaths). A node is 1-in-1-out when its in-degree and out-degree
    /// are both 1. For every node that is not 1-in-1-out and has out-degree &gt; 0, each of its
    /// outgoing edges (v, w) starts a path that is extended through w while w is 1-in-1-out;
    /// afterwards every isolated cycle (a component made only of 1-in-1-out nodes) is added as a
    /// path that starts and ends at its ordinally smallest node. Parallel edges are separate
    /// paths. Every edge lies on exactly one returned path.
    /// </summary>
    /// <param name="graph">Out-adjacency list (e.g. from <see cref="BuildDeBruijnGraph"/>); nodes
    /// that appear only as successors are included.</param>
    /// <returns>The paths as node sequences (each of at least two nodes), the non-1-in-1-out start
    /// nodes taken in ordinal order and their edges in stored order, followed by the isolated
    /// cycles.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="graph"/> is null.</exception>
    public static IReadOnlyList<IReadOnlyList<string>> FindMaximalNonBranchingPaths(
        IReadOnlyDictionary<string, List<string>> graph)
    {
        ArgumentNullException.ThrowIfNull(graph);

        var inDegree = new Dictionary<string, int>(StringComparer.Ordinal);
        var nodes = new SortedSet<string>(StringComparer.Ordinal);
        foreach (var (node, successors) in graph)
        {
            nodes.Add(node);
            foreach (string w in successors)
            {
                nodes.Add(w);
                inDegree[w] = inDegree.GetValueOrDefault(w) + 1;
            }
        }

        int OutDegree(string v) => graph.TryGetValue(v, out var s) ? s.Count : 0;
        bool IsOneInOneOut(string v) => inDegree.GetValueOrDefault(v) == 1 && OutDegree(v) == 1;

        var paths = new List<IReadOnlyList<string>>();
        // A 1-in-1-out node has exactly one out-edge, so "its edge was used" identifies it.
        var usedOneInOneOut = new HashSet<string>(StringComparer.Ordinal);

        foreach (string v in nodes)
        {
            if (IsOneInOneOut(v) || OutDegree(v) == 0)
                continue;

            foreach (string first in graph[v])
            {
                var path = new List<string> { v, first };
                string w = first;
                while (IsOneInOneOut(w))
                {
                    usedOneInOneOut.Add(w);
                    w = graph[w][0];
                    path.Add(w);
                }
                paths.Add(path);
            }
        }

        // Isolated cycles: 1-in-1-out nodes not reached from any branching / end node.
        foreach (string v in nodes)
        {
            if (!IsOneInOneOut(v) || usedOneInOneOut.Contains(v))
                continue;

            var cycle = new List<string> { v };
            string w = v;
            do
            {
                usedOneInOneOut.Add(w);
                w = graph[w][0];
                cycle.Add(w);
            }
            while (w != v);
            paths.Add(cycle);
        }

        return paths;
    }

    /// <summary>
    /// Spells a node path: the first (k-1)-mer in full, then the last character of every
    /// subsequent node (Langmead DBG p.18; Compeau &amp; Pevzner PathToGenome).
    /// </summary>
    private static string SpellPath(IReadOnlyList<string> path)
    {
        var sb = new StringBuilder(path[0], path[0].Length + path.Count - 1);
        for (int i = 1; i < path.Count; i++)
            sb.Append(path[i][^1]);
        return sb.ToString();
    }

    /// <summary>
    /// For a reverse-complement-symmetric graph, keeps one contig of each {unitig, reverse
    /// complement} pair: a path is skipped when its first k-mer already belongs to an emitted
    /// path or to that path's reverse complement; an emitted contig is the ordinally smaller of
    /// the spelled path and its reverse complement.
    /// </summary>
    private static List<string> SpellStrandPairsOnce(IReadOnlyList<IReadOnlyList<string>> paths)
    {
        var covered = new HashSet<string>(StringComparer.Ordinal);
        var coveredLookup = covered.GetAlternateLookup<ReadOnlySpan<char>>();
        var contigs = new List<string>();
        foreach (var path in paths)
        {
            string contig = SpellPath(path);
            int k = path[0].Length + 1;
            if (covered.Contains(contig[..k]))
                continue;

            char[] rc = new char[k];
            foreach (ReadOnlySpan<char> kmer in contig.AsSpan().EnumerateKmers(k))
            {
                coveredLookup.Add(kmer);
                if (!kmer.TryGetReverseComplement(rc))
                    throw new InvalidOperationException("Reverse-complement buffer too small.");
                coveredLookup.Add(rc);
            }

            string reverse = ReverseComplement(contig);
            contigs.Add(StringComparer.Ordinal.Compare(reverse, contig) < 0 ? reverse : contig);
        }

        return contigs;
    }

    /// <summary>
    /// Number of reads with at least one k-mer in the reported contigs (either strand when
    /// <paramref name="bothStrands"/>); Velvet <c>usedReads</c> (Zerbino &amp; Birney 2008,
    /// <c>src/graphStats.c</c>: a read is used when it has a marker on a node of at least the
    /// minimum contig length, the twin node included).
    /// </summary>
    private static int CountReadsInContigs(
        IReadOnlyList<string?> reads, IReadOnlyList<string> contigs, int k, bool bothStrands)
    {
        // the k-mers are the upper-cased windows (CountKmersSpan); the reads are tested in parallel against the contig set
        var contigKmers = new HashSet<string>(StringComparer.Ordinal);
        var lookup = contigKmers.GetAlternateLookup<ReadOnlySpan<char>>();
        foreach (string contig in contigs)
        {
            string upper = SequenceCase.ToUpperAscii(contig);
            for (int i = 0; i + k <= upper.Length; i++)
            {
                var kmer = upper.AsSpan(i, k);
                if (lookup.Contains(kmer)) continue;
                string text = kmer.ToString();
                contigKmers.Add(text);
                if (bothStrands)
                    contigKmers.Add(ReverseComplement(text));
            }
        }

        int used = 0;
        Parallel.For(0, reads.Count, () => 0, (r, _, count) =>
        {
            string? read = reads[r];
            if (read == null || read.Length < k) return count;
            string upper = SequenceCase.ToUpperAscii(read);
            for (int i = 0; i + k <= upper.Length; i++)
                if (lookup.Contains(upper.AsSpan(i, k)))
                    return count + 1;
            return count;
        }, count => Interlocked.Add(ref used, count));

        return used;
    }

    /// <summary>
    /// Velvet / Musket 2-bit read encoding: upper-case ASCII, and every symbol other than A/C/G/T becomes
    /// <c>A</c> (Velvet <c>velvetifySequence</c> maps it to N and <c>writeNucleotide</c> stores N as Adenine;
    /// Musket <c>kmer.cpp</c> encodes any non-ACGT as 0 = A).
    /// </summary>
    private static char FoldChar(char upper) => upper is 'A' or 'C' or 'G' or 'T' ? upper : 'A';

    private static string FoldToAcgt(string read) =>
        string.Create(read.Length, read, static (span, source) =>
        {
            for (int i = 0; i < span.Length; i++)
            {
                span[i] = FoldChar(SequenceCase.ToUpperAscii(source[i]));
            }
        });

    /// <summary>Reverse complement through the canonical Core helper.</summary>
    private static string ReverseComplement(string sequence) => string.Create(sequence.Length, sequence, static (span, source) =>
    {
        for (int i = 0; i < span.Length; i++) span[i] = CoreComplement(source[source.Length - 1 - i]);
    });

    /// <summary>The Core complement (<c>SequenceExtensions.GetComplementBase</c>, used by <c>TryGetReverseComplement</c>) of the ASCII characters as a table.</summary>
    private static readonly char[] AsciiComplement = Enumerable.Range(0, 128).Select(c => SequenceExtensions.GetComplementBase((char)c)).ToArray();

    private static char CoreComplement(char c) => c < 128 ? AsciiComplement[c] : SequenceExtensions.GetComplementBase(c);

    /// <summary>The 32 bit pairs of a word in reverse order (nucleotide order of a 2-bit packed k-mer).</summary>
    private static ulong ReverseBitPairs(ulong x)
    {
        x = System.Buffers.Binary.BinaryPrimitives.ReverseEndianness(x);
        x = ((x & 0x0F0F0F0F0F0F0F0FUL) << 4) | ((x >> 4) & 0x0F0F0F0F0F0F0F0FUL);
        return ((x & 0x3333333333333333UL) << 2) | ((x >> 2) & 0x3333333333333333UL);
    }

    /// <summary>The sign of <c>string.CompareOrdinal(s, ReverseComplement(s))</c>, without building the reverse complement.</summary>
    private static int CompareToReverseComplement(string s)
    {
        for (int i = 0, j = s.Length - 1; j >= 0; i++, j--)
        {
            int difference = s[i] - CoreComplement(s[j]);
            if (difference != 0) return difference;
        }

        return 0;
    }

    /// <summary>
    /// Canonical k-mer: the lexicographically (ordinal) smaller of the k-mer and its reverse complement, through the Core
    /// reverse complement. For a palindromic k-mer both orders return the same string, so <c>&lt;</c> and <c>&lt;=</c> agree.
    /// </summary>
    private static string CanonicalKmer(ReadOnlySpan<char> kmer, bool nonAcgtToN = false)
    {
        Span<char> rc = kmer.Length <= 256 ? stackalloc char[kmer.Length] : new char[kmer.Length];
        if (nonAcgtToN)
        {
            // Quake's reverse complement writes N for every symbol but ACGT: sanitise a copy, then use the Core complement.
            Span<char> clean = kmer.Length <= 256 ? stackalloc char[kmer.Length] : new char[kmer.Length];
            for (int i = 0; i < kmer.Length; i++)
                clean[i] = kmer[i] is 'A' or 'C' or 'G' or 'T' ? kmer[i] : 'N';
            clean.TryGetReverseComplement(rc);
        }
        else
        {
            kmer.TryGetReverseComplement(rc);
        }

        return kmer.SequenceCompareTo(rc) <= 0 ? new string(kmer) : new string(rc);
    }

    /// <summary>k-mers split into two (k-1)-mer nodes, so k must be at least 2 (Langmead DBG p.5).</summary>
    private static void ValidateDeBruijnK(int k)
    {
        const int MinKmerLength = 2;
        if (k < MinKmerLength)
            throw new ArgumentOutOfRangeException(nameof(k), k,
                $"k-mer length must be at least {MinKmerLength} so that (k-1)-mer nodes are non-empty.");
    }

    /// <summary>
    /// Calculates the assembly statistics of a precomputed contig set: contig N50 (through the
    /// canonical <see cref="CalculateNx(IReadOnlyList{int}, long, int)"/>), longest contig and total
    /// length. <paramref name="totalReads"/> is the number of reads the contigs were built from and
    /// is reported as <see cref="AssemblyResult.TotalReads"/> and, when there is at least one contig,
    /// as <see cref="AssemblyResult.AssembledReads"/>: this overload has no read placement, so every
    /// supplied read is taken as used (no contig → 0 used reads). Use
    /// <see cref="CalculateStats(IReadOnlyList{string}, int, int)"/> when the number of reads that
    /// lie in the contigs is known (the assemblers do this).
    /// </summary>
    /// <remarks>
    /// N50 is QUAST's <c>N50()</c> (<c>quast_libs/N50.py</c>): the length of the shortest contig in the
    /// fewest largest contigs whose combined length is at least 50% of the total (Miller, Koren &amp;
    /// Sutton 2010, Genomics 95:315, §1.2). Lengths are summed in 64-bit, so totals above
    /// <see cref="int.MaxValue"/> are exact.
    /// </remarks>
    /// <exception cref="ArgumentNullException"><paramref name="contigs"/> is null.</exception>
    /// <exception cref="ArgumentException">A contig is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="totalReads"/> is negative.</exception>
    public static AssemblyResult CalculateStats(
        IReadOnlyList<string> contigs, int totalReads)
        => CalculateStats(contigs, totalReads, contigs is { Count: > 0 } ? totalReads : 0);

    /// <summary>
    /// Calculates the assembly statistics of a contig set (as
    /// <see cref="CalculateStats(IReadOnlyList{string}, int)"/>) with an explicit count of
    /// <paramref name="assembledReads"/> — the reads that contribute to at least one reported
    /// contig (Velvet <c>usedReads</c>: "using X/Y reads", reads with a marker on a node of at
    /// least the minimum contig length; Zerbino &amp; Birney 2008, <c>src/graphStats.c</c>).
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="contigs"/> is null.</exception>
    /// <exception cref="ArgumentException">A contig is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">
    /// <paramref name="totalReads"/> is negative, or <paramref name="assembledReads"/> is outside [0, totalReads].
    /// </exception>
    public static AssemblyResult CalculateStats(
        IReadOnlyList<string> contigs, int totalReads, int assembledReads)
    {
        ArgumentNullException.ThrowIfNull(contigs);
        ArgumentOutOfRangeException.ThrowIfNegative(totalReads);
        if (assembledReads < 0 || assembledReads > totalReads)
            throw new ArgumentOutOfRangeException(nameof(assembledReads), assembledReads,
                "The number of assembled reads must lie in [0, totalReads].");

        RequireNoNullReads(contigs, nameof(contigs));
        if (contigs.Count == 0)
            return new AssemblyResult(contigs, totalReads, assembledReads, 0, 0, 0);

        var sortedLengths = contigs.Select(c => c.Length).OrderDescending().ToArray();
        long totalLength = 0;
        foreach (int length in sortedLengths)
            totalLength += length;

        var (n50, _, _) = CalculateNx(sortedLengths, totalLength, N50Percent);

        return new AssemblyResult(
            contigs,
            totalReads,
            assembledReads,
            n50,
            sortedLengths[0],
            totalLength);
    }

    // N50 = Nx at x = 50 (Miller, Koren & Sutton 2010, §1.2).
    private const int N50Percent = 50;

    /// <summary>
    /// Canonical Nx/Lx (and NGx/LGx) core shared by every assembly-statistics method
    /// (<see cref="CalculateStats(IReadOnlyList{string}, int, int)"/> and
    /// <c>GenomeAssemblyAnalyzer.CalculateNx</c>). Walking the lengths largest-first, Nx is the
    /// length of the first sequence at which the cumulative length reaches at least
    /// <paramref name="percentage"/>% of <paramref name="referenceLength"/>, and Lx is the number
    /// of sequences taken. With <paramref name="referenceLength"/> = the sum of the lengths this is
    /// Nx/Lx; with an (estimated) genome size it is NGx/LGx.
    /// </summary>
    /// <remarks>
    /// Port of QUAST <c>NG50_and_LG50</c> (<c>quast_libs/N50.py</c>): <c>limit = ref·(100 − x)/100</c>,
    /// stop at the first <c>ref − cumulative ≤ limit</c>, evaluated here exactly as
    /// <c>cumulative·100 ≥ ref·x</c> in 64-bit integers (no floating-point cutoff, no integer
    /// halving). Definition: Miller, Koren &amp; Sutton (2010), Genomics 95(6):315-327, §1.2
    /// ("... whose combined length represents at least 50% of the assembly"). Where QUAST returns
    /// <c>None</c> — an empty list, or a reference length the lengths never reach (NGx) — this
    /// returns <c>(0, 0, cumulative)</c>. A non-empty all-zero list gives <c>(0, 1, 0)</c> as in QUAST.
    /// Examples (QUAST): {4,3,2} → N50 3, L50 2; {2,1,1,1} → N50 1, L50 2; {80,70,50,40,30,20} →
    /// N50 70, L50 2, N90 30, L90 5; same lengths with reference 400 → NG50 50, LG50 3.
    /// </remarks>
    /// <param name="lengthsDescending">Non-negative sequence lengths in non-increasing order.</param>
    /// <param name="referenceLength">Assembly size (sum of the lengths) for Nx, or genome size for NGx; ≥ 0.</param>
    /// <param name="percentage">x in [0, 100].</param>
    /// <returns>(Nx, Lx, cumulative length of the first Lx sequences).</returns>
    /// <exception cref="ArgumentNullException"><paramref name="lengthsDescending"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">
    /// <paramref name="percentage"/> outside [0, 100] (QUAST asserts the same range) or a negative <paramref name="referenceLength"/>.
    /// </exception>
    /// <exception cref="ArgumentException">A length is negative or the lengths are not in non-increasing order.</exception>
    public static (int Nx, int Lx, long CumulativeLength) CalculateNx(
        IReadOnlyList<int> lengthsDescending, long referenceLength, int percentage)
    {
        ArgumentNullException.ThrowIfNull(lengthsDescending);
        if (percentage is < 0 or > 100)
            throw new ArgumentOutOfRangeException(nameof(percentage), percentage,
                "The Nx percentage must lie in [0, 100].");
        ArgumentOutOfRangeException.ThrowIfNegative(referenceLength);

        long cumulative = 0;
        int count = 0;
        int previous = int.MaxValue;
        (int, int, long)? result = null;
        foreach (int length in lengthsDescending)
        {
            if (length < 0)
                throw new ArgumentException("Sequence lengths must be non-negative.", nameof(lengthsDescending));
            if (length > previous)
                throw new ArgumentException("Sequence lengths must be sorted in non-increasing order.", nameof(lengthsDescending));
            previous = length;

            if (result.HasValue)
                continue; // keep validating the remaining lengths

            cumulative += length;
            count++;
            // QUAST: ref - cumulative <= ref * (100 - x) / 100  <=>  cumulative * 100 >= ref * x.
            if (cumulative * 100 >= referenceLength * percentage)
                result = (length, count, cumulative);
        }

        return result ?? (0, 0, cumulative);
    }

    /// <summary>
    /// Merges two contigs whose suffix/prefix overlap length is already known, collapsing the
    /// shared region so it appears once: the merged superstring is
    /// <paramref name="contig1"/> followed by <paramref name="contig2"/> with its length-<c>l</c>
    /// prefix removed (<c>l = overlapLength</c>), i.e. Langmead's <c>sup += y[olen:]</c>.
    /// The result length is <c>|contig1| + |contig2| − overlapLength</c>.
    /// </summary>
    /// <remarks>
    /// An overlap is a length-<c>l</c> suffix of <paramref name="contig1"/> that matches a
    /// length-<c>l</c> prefix of <paramref name="contig2"/>; merging keeps a single copy of that
    /// region (Langmead, "Assembly &amp; shortest common superstring", JHU notes — overlap
    /// definition and the greedy merge trace, e.g. <c>BAA</c> + <c>AAB</c> at overlap 2 → <c>BAAB</c>).
    /// <c>overlapLength = 0</c> is plain concatenation ("just concatenate them"). A valid overlap is
    /// bounded by <c>min(|x|,|y|)</c>, so a negative or larger length is rejected.
    /// The supplied <paramref name="overlapLength"/> is trusted, not re-verified (computing it is
    /// the job of <see cref="FindOverlap"/> / <c>FindAllOverlaps</c>); in the overlap the bases of
    /// <paramref name="contig1"/> are kept. To resolve mismatches/<c>N</c>s in a non-exact
    /// overlap use <see cref="MergeContigs(string, string, int, bool)"/>.
    /// </remarks>
    /// <param name="contig1">The left contig; its suffix overlaps the prefix of <paramref name="contig2"/>.</param>
    /// <param name="contig2">The right contig; its length-<paramref name="overlapLength"/> prefix is the shared region.</param>
    /// <param name="overlapLength">Length of the suffix(contig1)/prefix(contig2) overlap to collapse, in [0, min(|contig1|, |contig2|)].</param>
    /// <returns>The merged superstring.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="contig1"/> or <paramref name="contig2"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="overlapLength"/> is negative or exceeds the shorter contig.</exception>
    public static string MergeContigs(string contig1, string contig2, int overlapLength)
        => MergeContigs(contig1, contig2, overlapLength, resolveOverlapConflicts: false);

    /// <summary>
    /// Merges two contigs over a known ungapped suffix/prefix overlap, optionally resolving
    /// disagreements inside the overlap with the conflict rule of EMBOSS <c>merger</c>
    /// (emboss/merger.c, <c>merger_Merge</c>/<c>merger_bestquality</c>/<c>merger_quality</c>).
    /// </summary>
    /// <remarks>
    /// With <paramref name="resolveOverlapConflicts"/> = <c>false</c> this is the textbook collapse
    /// <c>contig1 + contig2[overlapLength..]</c> (contig1's bases kept in the overlap). With
    /// <c>true</c>, each overlap column (case-insensitive) is resolved as EMBOSS <c>merger</c> does
    /// on an alignment column: agreeing bases are kept; an <c>N</c> in contig1 takes contig2's base,
    /// an <c>N</c> in contig2 takes contig1's base; otherwise the base of the contig with the higher
    /// local "quality" wins — quality = points/(2w+1) over a window of w positions forward
    /// (including the column) and w−1 backward in the whole contig, with ACGTU = 2 points,
    /// the IUPAC ambiguity codes MRWSYKVHDB = 1, anything else (N, off-end) = 0; windows
    /// w = 5, then 10, then 20 break ties, and a remaining tie keeps contig1. This favours the
    /// interior of a read over its end, where sequencing errors accumulate. Outside the overlap the
    /// two layouts coincide. The overlap is taken as given (ungapped); EMBOSS first finds it with
    /// a global alignment, which here is <see cref="FindOverlap"/>'s job (or, with gaps, <see cref="MergeSequences"/>, which finds the overlap by alignment itself).
    /// </remarks>
    /// <param name="contig1">The left contig; its suffix overlaps the prefix of <paramref name="contig2"/>.</param>
    /// <param name="contig2">The right contig; its length-<paramref name="overlapLength"/> prefix is the shared region.</param>
    /// <param name="overlapLength">Overlap length, in [0, min(|contig1|, |contig2|)].</param>
    /// <param name="resolveOverlapConflicts">Resolve overlap mismatches / <c>N</c>s by the EMBOSS <c>merger</c> rule.</param>
    /// <returns>The merged sequence, of length <c>|contig1| + |contig2| − overlapLength</c>.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="contig1"/> or <paramref name="contig2"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="overlapLength"/> is negative or exceeds the shorter contig.</exception>
    public static string MergeContigs(string contig1, string contig2, int overlapLength, bool resolveOverlapConflicts)
    {
        ArgumentNullException.ThrowIfNull(contig1);
        ArgumentNullException.ThrowIfNull(contig2);

        // A length-l overlap is both a suffix of contig1 and a prefix of contig2 (Langmead SCS notes),
        // so 0 ≤ l ≤ min(|contig1|, |contig2|); 0 = concatenation.
        int maxOverlap = Math.Min(contig1.Length, contig2.Length);
        if (overlapLength < 0 || overlapLength > maxOverlap)
            throw new ArgumentOutOfRangeException(nameof(overlapLength), overlapLength,
                $"Overlap length must be in [0, {maxOverlap}] (the shorter contig's length).");

        if (!resolveOverlapConflicts)
            return string.Concat(contig1, contig2.AsSpan(overlapLength));

        // The ungapped suffix/prefix alignment, resolved by the shared EMBOSS merger_Merge column walk.
        int start1 = contig1.Length - overlapLength;
        return MergeAlignedColumns(contig1, contig2, contig1.Substring(start1), contig2.Substring(0, overlapLength), start1, 0);
    }

    /// <summary>EMBOSS merger_bestquality: windows 5, 10, 20; ties keep the first sequence.</summary>
    private static bool MergerFirstHasBestQuality(string a, string b, int apos, int bpos)
    {
        float qa = 0, qb = 0;
        foreach (int window in MergerQualityWindows)
        {
            qa = MergerWindowQuality(a, apos, window);
            qb = MergerWindowQuality(b, bpos, window);
            if (qa != qb) break;
        }

        return qa >= qb;
    }

    private static readonly int[] MergerQualityWindows = { 5, 10, 20 };

    /// <summary>
    /// EMBOSS merger_quality: points in [pos, pos+window) and (pos−window, pos) divided by
    /// 2·window+1; ACGTU = 2, IUPAC ambiguity codes MRWSYKVHDB = 1, other symbols and off-end = 0.
    /// </summary>
    private static float MergerWindowQuality(string seq, int pos, int window)
    {
        int value = 0;
        for (int i = pos; i < pos + window && i < seq.Length; i++)
            value += MergerBasePoints(seq[i]);
        for (int j = pos - 1; j > pos - window && j >= 0; j--)
            value += MergerBasePoints(seq[j]);
        return (float)(value / (window * 2.0 + 1.0));
    }

    private static int MergerBasePoints(char c) => SequenceCase.ToUpperAscii(c) switch
    {
        'A' or 'C' or 'G' or 'T' or 'U' => 2,
        'M' or 'R' or 'W' or 'S' or 'Y' or 'K' or 'V' or 'H' or 'D' or 'B' => 1,
        _ => 0,
    };

    /// <summary>
    /// Gap length, in characters, emitted when a link's distance estimate does not give a
    /// representable positive gap: a zero estimate, or a negative estimate (= expected overlap)
    /// whose overlap is not found in the sequences. 100 is the GenBank/EMBL/DDBJ standard length
    /// for a gap of unknown size (NCBI AGP Specification v2.1, §"Gaps": "For negative gaps, or gaps
    /// of unknown size, use U as the component_type and 100 as the gap size"; "Negative gaps and
    /// gap lines with zero length are not valid"). ABySS (<c>abyss-scaffold</c> output) and SSPACE instead
    /// separate contigs of unknown distance by a single <c>n</c>/<c>N</c>; pass <c>unknownGapLength: 1</c>
    /// to <c>Scaffold</c> for that convention.
    /// </summary>
    public const int DefaultUnknownGapLength = 100;

    /// <summary>ABySS <c>MergeContigs</c> <c>minOverlap</c> (matches needed in a gapped overlap alignment).</summary>
    public const int DefaultMinAlignedOverlap = 20;

    /// <summary>ABySS <c>MergeContigs</c> <c>minIdentity</c> (matches / alignment columns).</summary>
    public const double DefaultMinAlignedIdentity = 0.9;

    /// <summary>
    /// A scaffolding link (a mate-edge of the contig-mate-pair graph, Huson, Reinert &amp; Myers 2002):
    /// in the scaffold, <see cref="Contig1"/> read in its own orientation (reverse complement when
    /// <see cref="Contig1Reversed"/>) is followed, after <see cref="GapSize"/> characters, by
    /// <see cref="Contig2"/> read in its orientation (reverse complement when
    /// <see cref="Contig2Reversed"/>) — the ABySS distance-estimate notation <c>A+ B-,d</c>, and the
    /// AGP <c>+</c>/<c>-</c> component orientation. The same link read from the other strand is
    /// <c>Contig2(¬o2) → Contig1(¬o1)</c>, so a link joins one end of each contig.
    /// </summary>
    /// <param name="Contig1">Index of the left contig.</param>
    /// <param name="Contig2">Index of the right contig.</param>
    /// <param name="GapSize">Estimated distance between the two contigs; negative = expected overlap of −GapSize bases.</param>
    /// <param name="Contig1Reversed">The left contig is placed reverse-complemented (<c>-</c>).</param>
    /// <param name="Contig2Reversed">The right contig is placed reverse-complemented (<c>-</c>).</param>
    /// <param name="Weight">Link support (number of mate pairs bundled into this edge, Huson et al. 2002 §2.2); at least 1.</param>
    /// <param name="StdDev">Standard deviation σ(e) of the distance estimate (Huson et al. 2002 §2.2: <c>1/√q</c> of a bundle;
    /// see <see cref="MateEdge.StdDev"/>). 0 (default) = unknown: the link is then used for end-to-end joins only (Algorithm 5.1
    /// without interleaving) and takes no part in the happy/unhappy test or in transitive reduction as a σ-carrying edge. A
    /// positive σ makes the link eligible to guide an interleaving merge (Algorithm 5.2) and counts it in the happy (|Δ| ≤ 3σ)
    /// / unhappy bookkeeping. Must be finite and ≥ 0.</param>
    public readonly record struct ScaffoldLink(
        int Contig1,
        int Contig2,
        int GapSize,
        bool Contig1Reversed = false,
        bool Contig2Reversed = false,
        int Weight = 1,
        double StdDev = 0);

    #region SSPACE read-pair links (Boetzer et al. 2011)

    /// <summary>
    /// Orientation of the two mates of a library as written in the SSPACE-Basic library file (first character = mate 1,
    /// second = mate 2): <c>FR</c> = forward/reverse (paired-end, mates face each other), <c>RF</c> = reverse/forward
    /// (mate-pair), <c>FF</c> and <c>RR</c> (same strand). A character <c>R</c> for mate 1 and <c>F</c> for mate 2 turn the
    /// mapped strand of that mate around exactly as <c>pairContigs</c> does (<c>PairingAndScaffolding.pl</c>).
    /// </summary>
    public enum LibraryOrientation { FR, RF, FF, RR }

    /// <summary>
    /// Both mates of a read pair aligned to contigs (a Bowtie line pair). <see cref="Start1"/>/<see cref="Start2"/> are the
    /// 0-based leftmost aligned bases on the contig's forward strand, <see cref="Reverse1"/>/<see cref="Reverse2"/> tell
    /// that the read aligned to the reverse strand.
    /// </summary>
    /// <param name="Contig1">Index of the contig of mate 1.</param>
    /// <param name="Start1">0-based leftmost position of mate 1 on that contig.</param>
    /// <param name="Length1">Length of mate 1 (≥ 1).</param>
    /// <param name="Reverse1">Mate 1 aligned to the reverse strand.</param>
    /// <param name="Contig2">Index of the contig of mate 2.</param>
    /// <param name="Start2">0-based leftmost position of mate 2.</param>
    /// <param name="Length2">Length of mate 2 (≥ 1).</param>
    /// <param name="Reverse2">Mate 2 aligned to the reverse strand.</param>
    /// <param name="Read1">Optional bases of mate 1 as aligned to the contig's forward strand; with <paramref name="Read2"/>
    /// it enables SSPACE's duplicate-pair filter (a pair whose <c>seq1:seq2</c> or reverse-complemented <c>seq1:seq2</c> was seen
    /// before is not counted again).</param>
    /// <param name="Read2">Optional bases of mate 2 (same convention).</param>
    /// <param name="Shift1">Fractional part added to <see cref="Start1"/> (SSPACE's <c>StoreResults</c> re-bases reads of a long contig's far edge with a floating-point offset; 0 otherwise).</param>
    /// <param name="Shift2">Fractional part added to <see cref="Start2"/>.</param>
    public readonly record struct ReadPairPlacement(
        int Contig1, int Start1, int Length1, bool Reverse1,
        int Contig2, int Start2, int Length2, bool Reverse2,
        string? Read1 = null, string? Read2 = null, double Shift1 = 0, double Shift2 = 0);

    private sealed class SspaceCell
    {
        public int Links;
        public double Gaps;
        public int MinReadLength = int.MaxValue;
    }

    /// <summary>
    /// SSPACE-Basic scaffolding links from aligned read pairs (Boetzer, Henkel, Jansen, Butler &amp; Pirovano 2011,
    /// Bioinformatics 27:578; transcription of <c>pairContigs</c>, <c>determineRepeats</c>, <c>establishLink</c>,
    /// <c>estimateLinksPerGap</c>, <c>buildScaffolds</c> and <c>computeLayout</c> of SSPACE_Basic_v2.0).
    /// <para><b>Pair counting.</b> A pair whose mates lie on different contigs is placed on the contig ends by the orientation
    /// logic of <c>pairContigs</c> (after the library orientation swaps): the distance of the two contigs is
    /// <c>d = insert − ((len(A) − start(A)) + start(B))</c> with start = the outer end of the read and the second contig
    /// reverse-complemented when both reads point the same way; a pair is kept only when <c>d ≥ −insertSizeError·insert</c>
    /// (SSPACE's <c>min_allowed</c>). The link is counted for the end pair and for its mirror (the same adjacency read from the
    /// other strand). Pairs inside one contig, and pairs touching a contig shorter than <paramref name="minContigLength"/> (<c>-z</c>),
    /// are not used.</para>
    /// <para><b>Repeat/branch filter</b> (<c>determineRepeats</c>). Contigs are visited longest first, each end (reverse then forward).
    /// The partners with ≥ <paramref name="minLinks"/> (<c>-k</c>) links, at most one orientation per partner contig and at most the two
    /// best, are compared: when both are linked to each other (≥ k links) the two adjacencies are fixed (<c>establishLink</c>); otherwise
    /// the end is a repeat and all its links are removed when the link ratio (second-best/best links, rounded to two decimals) or the
    /// ratio of links per available space (<c>estimateLinksPerGap</c>) is ≥ <paramref name="maxLinkRatio"/> (<c>-a</c>) or the two ratios
    /// disagree on the best partner; if not, only the best partner's link is kept. Removals are applied in both directions of each pair.</para>
    /// <para><b>Layout</b> (<c>computeLayout</c>). Seeds are taken longest first; the chain is extended to the right from the forward end and
    /// to the left from the reverse end through partners with ≥ k links that are not yet used (a used partner at the head of the list
    /// stops the extension), choosing between two candidates by the link ratio (≤ a keeps the best), or taking both when they are
    /// linked to each other. The mean gap of a chain link is the mean of the pair distances, truncated towards zero as in the
    /// script; the returned links are the consecutive contigs of every chain, in seed order, and reproduce those chains exactly when
    /// passed to <see cref="Scaffold(IReadOnlyList{string}, IReadOnlyList{ScaffoldLink}, char, int, bool)"/> (chains are disjoint paths).</para>
    /// <para>Where the script's result depends on Perl hash order (equal link counts, equal mean gaps, equal contig lengths) the lower
    /// contig index, forward end first, is taken. Perl's rvalue auto-vivification of empty partner entries is not modelled. A zero
    /// <c>space</c> in <c>estimateLinksPerGap</c> (a division by zero that stops the script) is taken as 1.</para>
    /// </summary>
    /// <param name="contigLengths">Lengths of the contigs.</param>
    /// <param name="placements">The aligned pairs.</param>
    /// <param name="insertMean">Library insert size (SSPACE's <c>insert_size</c>) &gt; 0.</param>
    /// <param name="insertSd">Standard deviation of the insert size; ≥ 0, &gt; 0 when it is needed (<paramref name="reportStdDev"/>,
    /// <paramref name="maximumLikelihoodGaps"/>, or no <paramref name="insertSizeError"/> is given).</param>
    /// <param name="minLinks">SSPACE <c>-k</c>, minimum number of links (default 5, ≥ 1).</param>
    /// <param name="maxLinkRatio">SSPACE <c>-a</c>, maximum link ratio in [0, 1] (default 0.7).</param>
    /// <param name="orientation">Library orientation (default FR).</param>
    /// <param name="minContigLength">SSPACE <c>-z</c>: contigs shorter than this are not scaffolded (default 0).</param>
    /// <param name="insertSizeError">SSPACE's "insert size error" fraction (the library file's <c>insert_stdev</c> column): a pair is
    /// rejected when its distance is below −error·insert. Default: <paramref name="insertSd"/>/<paramref name="insertMean"/>.</param>
    /// <param name="maximumLikelihoodGaps">Use the GapEst maximum-likelihood estimate (<see cref="EstimateGapSize"/>, rounded) as
    /// <see cref="ScaffoldLink.GapSize"/> instead of SSPACE's truncated mean distance. Default false.</param>
    /// <param name="reportStdDev">Fill <see cref="ScaffoldLink.StdDev"/> with σ/√links (Huson et al. 2002 §2.2 for equal σ). Default
    /// false (StdDev 0: end-to-end joins only, as SSPACE itself uses no σ).</param>
    /// <returns>The links of the chains: <see cref="ScaffoldLink.Weight"/> = number of read pairs.</returns>
    /// <exception cref="ArgumentNullException">A list is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A parameter or placement is out of range.</exception>
    public static IReadOnlyList<ScaffoldLink> BuildScaffoldLinks(
        IReadOnlyList<int> contigLengths, IEnumerable<ReadPairPlacement> placements,
        double insertMean, double insertSd, int minLinks = 5, double maxLinkRatio = 0.7,
        LibraryOrientation orientation = LibraryOrientation.FR, int minContigLength = 0,
        double? insertSizeError = null, bool maximumLikelihoodGaps = false, bool reportStdDev = false)
        => BuildScaffoldLinksCore(contigLengths, placements, insertMean, insertSd, minLinks, maxLinkRatio, orientation, minContigLength,
            insertSizeError, maximumLikelihoodGaps, reportStdDev, null);

    /// <summary>
    /// <see cref="BuildScaffoldLinks"/> that also returns the read-pair statistics SSPACE writes to its <c>.summaryfile.txt</c> ("READ PAIRS STATS"): the pairs counted
    /// (duplicate pairs once), the pairs inside one contig that satisfy / violate the insert window or the pairing logic, the pairs across contigs that satisfy / violate it,
    /// and the mean (integer part) and median insert size estimated from the pairs inside one contig.
    /// </summary>
    public static (IReadOnlyList<ScaffoldLink> Links, SspacePairingStatistics Statistics) BuildScaffoldLinksWithStatistics(
        IReadOnlyList<int> contigLengths, IEnumerable<ReadPairPlacement> placements,
        double insertMean, double insertSd, int minLinks = 5, double maxLinkRatio = 0.7,
        LibraryOrientation orientation = LibraryOrientation.FR, int minContigLength = 0,
        double? insertSizeError = null, bool maximumLikelihoodGaps = false, bool reportStdDev = false)
    {
        var collector = new SspacePairingCollector();
        var links = BuildScaffoldLinksCore(contigLengths, placements, insertMean, insertSd, minLinks, maxLinkRatio, orientation, minContigLength,
            insertSizeError, maximumLikelihoodGaps, reportStdDev, collector);
        return (links, collector.ToStatistics());
    }

    /// <summary>The two <c>startvalue|endvalue</c> tracks <c>pairContigs</c> receives (before the library orientation swaps): start &gt; end = reverse strand.</summary>
    private readonly record struct SspaceHit(int Contig1, double Start1, double End1, int Contig2, double Start2, double End2, int ReadLength);

    // StoreResults + readBowtieOneThread: start/end of each read ('-' reads have start > end), -z and duplicate-pair filters
    private static IEnumerable<SspaceHit> SspaceHits(IEnumerable<ReadPairPlacement> placements, IReadOnlyList<int> contigLengths, int minContigLength)
    {
        var seenPairs = new HashSet<string>(StringComparer.Ordinal);
        foreach (var p in placements)
        {
            CheckPlacement(p.Contig1, p.Start1, p.Length1, contigLengths, nameof(placements));
            CheckPlacement(p.Contig2, p.Start2, p.Length2, contigLengths, nameof(placements));
            if (contigLengths[p.Contig1] < minContigLength || contigLengths[p.Contig2] < minContigLength)
                continue;

            if (p.Read1 is not null && p.Read2 is not null)
            {
                string combined = p.Read1 + ":" + p.Read2;
                if (seenPairs.Contains(combined) || seenPairs.Contains(SspaceReverseComplement(combined)))
                    continue;
                seenPairs.Add(combined);
            }

            double a1 = p.Start1 + p.Shift1, a2 = p.Start2 + p.Shift2;
            yield return new SspaceHit(
                p.Contig1, p.Reverse1 ? a1 + p.Length1 : a1, p.Reverse1 ? a1 : a1 + p.Length1,
                p.Contig2, p.Reverse2 ? a2 + p.Length2 : a2, p.Reverse2 ? a2 : a2 + p.Length2,
                Math.Min(p.Length1, p.Length2));
        }
    }

    private static IReadOnlyList<ScaffoldLink> BuildScaffoldLinksCore(
        IReadOnlyList<int> contigLengths, IEnumerable<ReadPairPlacement> placements,
        double insertMean, double insertSd, int minLinks, double maxLinkRatio,
        LibraryOrientation orientation, int minContigLength,
        double? insertSizeError, bool maximumLikelihoodGaps, bool reportStdDev, SspacePairingCollector? stats)
    {
        ArgumentNullException.ThrowIfNull(contigLengths);
        ArgumentNullException.ThrowIfNull(placements);
        return BuildScaffoldLinksFromHits(contigLengths, SspaceHits(placements, contigLengths, minContigLength), insertMean, insertSd, minLinks, maxLinkRatio,
            orientation, minContigLength, insertSizeError, maximumLikelihoodGaps, reportStdDev, stats);
    }

    private static IReadOnlyList<ScaffoldLink> BuildScaffoldLinksFromHits(
        IReadOnlyList<int> contigLengths, IEnumerable<SspaceHit> hits,
        double insertMean, double insertSd, int minLinks, double maxLinkRatio,
        LibraryOrientation orientation, int minContigLength,
        double? insertSizeError, bool maximumLikelihoodGaps, bool reportStdDev, SspacePairingCollector? stats)
    {
        if (!(insertMean > 0) || !double.IsFinite(insertMean))
            throw new ArgumentOutOfRangeException(nameof(insertMean), insertMean, "Insert size must be positive.");
        if (!(insertSd >= 0) || !double.IsFinite(insertSd))
            throw new ArgumentOutOfRangeException(nameof(insertSd), insertSd, "Insert size standard deviation must be finite and non-negative.");
        if ((reportStdDev || maximumLikelihoodGaps || insertSizeError is null) && !(insertSd > 0))
            throw new ArgumentOutOfRangeException(nameof(insertSd), insertSd, "Insert size standard deviation must be positive here.");
        ArgumentOutOfRangeException.ThrowIfLessThan(minLinks, 1);
        if (!(maxLinkRatio >= 0 && maxLinkRatio <= 1))
            throw new ArgumentOutOfRangeException(nameof(maxLinkRatio), maxLinkRatio, "Link ratio must be in [0, 1].");
        ArgumentOutOfRangeException.ThrowIfLessThan(minContigLength, 0);
        if (!Enum.IsDefined(orientation))
            throw new ArgumentOutOfRangeException(nameof(orientation), orientation, "Unknown library orientation.");
        double error = insertSizeError ?? insertSd / insertMean;
        if (!(error >= 0) || !double.IsFinite(error))
            throw new ArgumentOutOfRangeException(nameof(insertSizeError), error, "Insert size error must be finite and non-negative.");

        int n = contigLengths.Count;
        for (int i = 0; i < n; i++)
            ArgumentOutOfRangeException.ThrowIfLessThan(contigLengths[i], 1);

        // ---- pair counting (pairContigs). Node id = 2*contig (f) or 2*contig + 1 (r); mirror = id ^ 1.
        var pair = new SortedDictionary<int, SspaceCell>?[2 * n];
        double minAllowed = -error * insertMean;
        bool swapA = orientation is LibraryOrientation.RF or LibraryOrientation.RR;
        bool swapB = orientation is LibraryOrientation.RF or LibraryOrientation.FF;
        foreach (var p in hits)
        {
            double aStart = p.Start1, aEnd = p.End1, bStart = p.Start2, bEnd = p.End2;
            if (swapA) (aStart, aEnd) = (aEnd, aStart);
            if (swapB) (bStart, bEnd) = (bEnd, bStart);
            if (stats is not null) stats.Both++;

            if (p.Contig1 == p.Contig2)
            {
                stats?.SameContig(aStart, aEnd, bStart, bEnd, insertMean, minAllowed);
                continue;
            }

            int la = contigLengths[p.Contig1], lb = contigLengths[p.Contig2];
            int fa = 2 * p.Contig1, fb = 2 * p.Contig2, rb = fb + 1;
            int from, to;
            double d;
            if (aStart < aEnd)
            {
                if (bEnd < bStart) { d = insertMean - ((la - aStart) + bStart); from = fa; to = fb; }
                else { d = insertMean - ((la - aStart) + (lb - bStart)); from = fa; to = rb; }
            }
            else
            {
                if (bEnd > bStart) { d = insertMean - ((lb - bStart) + aStart); from = fb; to = fa; }
                else { d = insertMean - (bStart + aStart); from = rb; to = fa; }
            }

            if (d < minAllowed)
            {
                if (stats is not null) stats.ProblemPairs++;
                continue;
            }

            if (stats is not null) stats.OkPairs++;
            AddLink(pair, from, to, d, p.ReadLength);
            AddLink(pair, to ^ 1, from ^ 1, d, p.ReadLength);
        }

        // contig order of the script: longest first (ties: lower index), contigs below -z removed.
        var order = Enumerable.Range(0, n).Where(i => contigLengths[i] >= minContigLength)
            .OrderByDescending(i => contigLengths[i]).ThenBy(i => i).ToList();

        // ---- determineRepeats
        var remove = new SortedSet<(int, int)>();
        foreach (int tig in order)
        {
            for (int end = 0; end < 2; end++)
            {
                int dtig = 2 * tig + (end == 0 ? 1 : 0); // "r" first, then "f"
                var list = pair[dtig];
                var picked = new List<(int Node, int Links, double Gaps)>();
                var seenIt = new HashSet<int>();
                if (list is not null)
                    foreach (var (match, cell) in DescendingByLinks(list))
                    {
                        if (cell.Links >= minLinks && picked.Count < 2 && !seenIt.Contains(match >> 1))
                        {
                            seenIt.Add(match >> 1);
                            picked.Add((match, cell.Links, cell.Gaps));
                        }
                    }

                if (picked.Count < 2)
                    continue;

                var byGap = picked.OrderBy(m => m.Gaps / m.Links).ThenBy(m => m.Node).ToList();
                int am0 = byGap[0].Node, am1 = byGap[1].Node;
                if (LinksOf(pair, am0, am1) >= minLinks)
                {
                    EstablishLink(pair, dtig, am0);
                    EstablishLink(pair, am0, am1);
                    continue;
                }

                var byLinks = picked.OrderByDescending(m => m.Links).ThenBy(m => m.Node).ToList();
                double ratio1 = SspaceRound2((double)byLinks[1].Links / byLinks[0].Links);
                int first = byLinks[0].Node;
                double perSpace1 = LinksPerSpace(byLinks[0], insertMean, contigLengths);
                double perSpace2 = LinksPerSpace(byLinks[1], insertMean, contigLengths);
                int second;
                double ratio2;
                if (perSpace1 > perSpace2) { second = byLinks[0].Node; ratio2 = perSpace2 / perSpace1; }
                else { second = byLinks[1].Node; ratio2 = perSpace1 / perSpace2; }

                bool repeat = ratio2 >= maxLinkRatio || ratio1 >= maxLinkRatio || first != second;
                foreach (var (partner, _) in list!)
                {
                    if (repeat || partner != first)
                    {
                        remove.Add((dtig, partner));
                        remove.Add((dtig ^ 1, partner ^ 1));
                    }
                }
            }
        }

        foreach (var (a, b) in remove)
        {
            pair[a]?.Remove(b);
            pair[b]?.Remove(a);
        }

        // ---- buildScaffolds / computeLayout
        var seen = new bool[n];
        var result = new List<ScaffoldLink>();
        foreach (int seed in order)
        {
            if (seen[seed])
                continue;
            var right = ComputeLayout(pair, 2 * seed, seen, minLinks, maxLinkRatio);
            var left = ComputeLayout(pair, 2 * seed + 1, seen, minLinks, maxLinkRatio);
            pair[2 * seed] = null;
            pair[2 * seed + 1] = null;
            seen[seed] = true;

            // forward reading: flipped left entries (farthest first), seed, right entries
            var nodes = new List<int>();
            var cells = new List<(int Links, double Gaps, int ReadLength)>(); // link into node i from node i-1
            for (int i = left.Count - 1; i >= 0; i--)
            {
                nodes.Add(left[i].Node ^ 1);
                cells.Add(i == left.Count - 1 ? default : (left[i + 1].Links, left[i + 1].Gaps, left[i + 1].ReadLength));
            }
            nodes.Add(2 * seed);
            cells.Add(left.Count == 0 ? default : (left[0].Links, left[0].Gaps, left[0].ReadLength));
            foreach (var r in right)
            {
                nodes.Add(r.Node);
                cells.Add((r.Links, r.Gaps, r.ReadLength));
            }

            for (int i = 1; i < nodes.Count; i++)
            {
                var (links, gaps, readLength) = cells[i];
                int c1 = nodes[i - 1] >> 1, c2 = nodes[i] >> 1;
                double mean = gaps / links;
                int gap;
                if (maximumLikelihoodGaps)
                {
                    var est = EstimateGapSize(insertMean, insertSd, readLength, contigLengths[c1], contigLengths[c2], new[] { insertMean - mean });
                    gap = (int)Math.Round(est.Gap, MidpointRounding.AwayFromZero);
                }
                else
                {
                    gap = (int)mean;
                }

                result.Add(new ScaffoldLink(c1, c2, gap, (nodes[i - 1] & 1) == 1, (nodes[i] & 1) == 1, links,
                    reportStdDev ? insertSd / Math.Sqrt(links) : 0));
            }
        }

        return result;
    }

    private static void CheckPlacement(int contig, int start, int length, IReadOnlyList<int> contigLengths, string param)
    {
        if ((uint)contig >= (uint)contigLengths.Count)
            throw new ArgumentOutOfRangeException(param, contig, "Placement contig index out of range.");
        if (length < 1 || start < 0 || (long)start + length > contigLengths[contig])
            throw new ArgumentOutOfRangeException(param, $"Placement [{start}, {start}+{length}) is not inside contig {contig} of length {contigLengths[contig]}.");
    }

    private static void AddLink(SortedDictionary<int, SspaceCell>?[] pair, int from, int to, double d, int readLength)
    {
        var list = pair[from] ??= new SortedDictionary<int, SspaceCell>();
        if (!list.TryGetValue(to, out var cell))
            list[to] = cell = new SspaceCell();
        cell.Links++;
        cell.Gaps += d;
        cell.MinReadLength = Math.Min(cell.MinReadLength, readLength);
    }

    private static int LinksOf(SortedDictionary<int, SspaceCell>?[] pair, int from, int to)
        => pair[from] is { } list && list.TryGetValue(to, out var cell) ? cell.Links : 0;

    /// <summary>Partners by links descending, ties by node id (the script's Perl hash order is undefined).</summary>
    private static List<KeyValuePair<int, SspaceCell>> DescendingByLinks(SortedDictionary<int, SspaceCell> list)
        => list.OrderByDescending(kv => kv.Value.Links).ToList();

    /// <summary>estimateLinksPerGap: links per available space of the partner contig.</summary>
    private static double LinksPerSpace((int Node, int Links, double Gaps) m, double insertMean, IReadOnlyList<int> contigLengths)
    {
        double mean = m.Gaps / m.Links;
        int gap = (int)mean;
        if (mean < 0)
            gap = 0;
        int length = contigLengths[m.Node >> 1];
        int space = length + gap >= insertMean ? (int)(insertMean - gap) : length;
        return (double)m.Links / Math.Max(space, 1);
    }

    /// <summary>establishLink: keep only the adjacency tig1 → tig2 (and its strand variants) for the two ends.</summary>
    private static void EstablishLink(SortedDictionary<int, SspaceCell>?[] pair, int tig1, int tig2)
    {
        int revTig1 = tig1 ^ 1, revTig2 = tig2 ^ 1;
        if (pair[tig1] is { } list)
            foreach (int rep in list.Keys.ToList())
                if (rep != tig2 && rep != revTig2)
                {
                    list.Remove(rep);
                    pair[rep ^ 1]?.Remove(revTig1);
                }

        if (pair[revTig2] is { } list2)
            foreach (int rep2 in list2.Keys.ToList())
                if (rep2 != tig1 && rep2 != revTig1)
                {
                    list2.Remove(rep2);
                    pair[rep2 ^ 1]?.Remove(tig2);
                }
    }

    /// <summary>computeLayout: the chain entries (node, links, summed distance) found from <paramref name="start"/>.</summary>
    private static List<(int Node, int Links, double Gaps, int ReadLength)> ComputeLayout(
        SortedDictionary<int, SspaceCell>?[] pair, int start, bool[] seen, int minLinks, double maxLinkRatio)
    {
        var chain = new List<(int, int, double, int)>();
        int tig = start, origNum = start >> 1;
        while (true)
        {
            int tnum = tig >> 1;
            if (seen[tnum])
                break;
            if (2 * tnum != start)
                seen[tnum] = true;

            var matches = new List<(int Node, int Links, double Gaps)>();
            if (pair[tig] is { } list)
                foreach (var (match, cell) in DescendingByLinks(list))
                {
                    if (cell.Links >= minLinks && !seen[match >> 1] && (match >> 1) != origNum && matches.Count < 2)
                        matches.Add((match, cell.Links, cell.Gaps));
                    else
                        break;
                }

            int count = matches.Count;
            bool foundLinks = false;
            if (count > 1)
            {
                var byGap = matches.OrderBy(m => m.Gaps / m.Links).ThenBy(m => m.Node).ToList();
                foundLinks = LinksOf(pair, byGap[0].Node, byGap[1].Node) < minLinks;
                if (!foundLinks && seen[byGap[^1].Node >> 1])
                    count = 0;
            }

            if (foundLinks && count > 1)
            {
                var byLinks = matches.OrderByDescending(m => m.Links).ThenBy(m => m.Node).ToList();
                double ratio = SspaceRound2((double)byLinks[1].Links / byLinks[0].Links);
                if (ratio <= maxLinkRatio)
                {
                    matches = new List<(int, int, double)> { byLinks[0] };
                    foundLinks = false;
                    count = 1;
                }
            }

            if (foundLinks || count == 0)
                break;

            int nummatch = 0;
            foreach (var m in matches.OrderBy(m => m.Gaps / m.Links).ThenBy(m => m.Node).ToList())
            {
                if (tig == m.Node)
                    continue;
                nummatch++;
                var cell = pair[tig]![m.Node];
                if (nummatch < count)
                    seen[m.Node >> 1] = true;
                chain.Add((m.Node, cell.Links, cell.Gaps, cell.MinReadLength));
                tig = m.Node;
            }
        }

        return chain;
    }

    /// <summary>Perl <c>sprintf("%.2f", x)</c> parsed back to a number (exact binary expansion, ties to even).</summary>
    private static double SspaceRound2(double x)
    {
        long bits = BitConverter.DoubleToInt64Bits(x);
        int exp = (int)((bits >> 52) & 0x7FF);
        long man = bits & 0xFFFFFFFFFFFFFL;
        if (exp == 0) exp = 1; else man |= 1L << 52;
        exp -= 1075; // x = man * 2^exp
        var num = new System.Numerics.BigInteger(man) * 100;
        System.Numerics.BigInteger q;
        if (exp >= 0)
            q = num << exp;
        else
        {
            int s = -exp;
            q = num >> s;
            var rem = num - (q << s);
            int cmp = rem.CompareTo(System.Numerics.BigInteger.One << (s - 1));
            if (cmp > 0 || (cmp == 0 && !q.IsEven))
                q += 1;
        }

        return (double)q / 100.0;
    }

    /// <summary>The script's <c>reverseComplement</c>: reverse and <c>tr/ATGC/TACG/</c> (other characters unchanged).</summary>
    internal static string SspaceReverseComplement(string s) => SequenceExtensions.ReverseComplementAcgt(s);

    #endregion

    #region Scaffold gap-size estimation

    /// <summary>
    /// A mate-edge between two contig ends of the contig-mate-pair graph (Huson, Reinert &amp; Myers 2002, §2.1):
    /// the estimated distance <see cref="Length"/> (negative = expected overlap) with its standard deviation and the
    /// number of mate pairs that support it.
    /// </summary>
    /// <param name="Length">Estimated distance l(e) between the two contig ends.</param>
    /// <param name="StdDev">Standard deviation σ(e) &gt; 0 of the estimate.</param>
    /// <param name="Weight">Evidence w(e) ≥ 1: 1 for a simple mate-edge, the sum of the weights of the bundled edges otherwise.</param>
    public readonly record struct MateEdge(double Length, double StdDev, int Weight = 1)
    {
        /// <summary>
        /// The scaffolding link of this edge: <see cref="ScaffoldLink.GapSize"/> = the length rounded to the nearest
        /// integer (halves away from zero), <see cref="ScaffoldLink.Weight"/> = <see cref="Weight"/>.
        /// </summary>
        public ScaffoldLink ToScaffoldLink(int contig1, int contig2, bool contig1Reversed = false, bool contig2Reversed = false)
            => new(contig1, contig2, (int)Math.Round(Length, MidpointRounding.AwayFromZero), contig1Reversed, contig2Reversed, Weight);
    }

    /// <summary>
    /// Result of <see cref="EstimateGapSize"/>.
    /// </summary>
    /// <param name="Gap">The gap size estimate d̂ (negative = overlap): the maximum-likelihood value, or
    /// <paramref name="NaiveGap"/> when <paramref name="UsedMaximumLikelihood"/> is false.</param>
    /// <param name="NaiveGap">μ − mean of the observed distances: the estimator that ignores the truncation of the
    /// observations by the contig ends (biased towards short gaps).</param>
    /// <param name="Observations">Number of spanning pairs.</param>
    /// <param name="UsedMaximumLikelihood">False when a contig is not longer than 2σ, where GapEst's model is not used.</param>
    /// <param name="StdDevGivenGap">BESST <c>stddev_given_d</c> at the estimated gap (<see cref="GapObservationStdDev"/>): the standard
    /// deviation of the observed distances o expected under the model; NaN when <paramref name="UsedMaximumLikelihood"/> is false.</param>
    public readonly record struct GapEstimate(double Gap, double NaiveGap, int Observations, bool UsedMaximumLikelihood, double StdDevGivenGap = double.NaN);

    /// <summary>
    /// Mate-edge length of one mate pair (Huson, Reinert &amp; Myers 2002, J. ACM 49:603, §2.1, Fig. 2):
    /// <c>l(e) := m − (l(B<sub>i</sub>) − p<sub>1</sub>(f)) − p<sub>1</sub>(g)</c>, the mate-pair distance minus the
    /// distance by which the two contigs extend into the mate pair. f lies in contig B<sub>i</sub> (length
    /// <paramref name="contigLength"/>) at position <paramref name="p1F"/> of its 5′ end, g in the next contig at
    /// position <paramref name="p1G"/> of its 5′ end (positions as in the paper, 1..l(B)).
    /// </summary>
    /// <param name="insertMean">Mean mate-pair distance m of the library.</param>
    /// <param name="contigLength">Length l(B<sub>i</sub>) of the contig that contains f.</param>
    /// <param name="p1F">Position p<sub>1</sub>(f) in the first contig.</param>
    /// <param name="p1G">Position p<sub>1</sub>(g) in the second contig.</param>
    /// <exception cref="ArgumentOutOfRangeException">A position is outside 1..length, or the length is not positive.</exception>
    public static double MateEdgeLength(double insertMean, int contigLength, int p1F, int p1G)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(contigLength, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(p1F, 1);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(p1F, contigLength);
        ArgumentOutOfRangeException.ThrowIfLessThan(p1G, 1);
        return insertMean - (contigLength - p1F) - p1G;
    }

    /// <summary>
    /// Edge bundling of Huson, Reinert &amp; Myers (2002, §2.2) for the mate-edges between the same two contig ends:
    /// greedily choose a median-length edge e of the remaining set, bundle with it every remaining edge whose length is
    /// within 3σ(e) of l(e) (e itself included), and repeat on the rest. A bundle of e<sub>1</sub>…e<sub>k</sub> has
    /// <c>l = p/q</c>, <c>σ = 1/√q</c> with <c>p = Σ l(e<sub>i</sub>)/σ(e<sub>i</sub>)²</c>, <c>q = Σ 1/σ(e<sub>i</sub>)²</c>
    /// (inverse-variance weighted mean, "standard statistical practice for combining multiple measurements") and
    /// <c>w = Σ w(e<sub>i</sub>)</c>. Bundles are returned in the order they are formed.
    /// </summary>
    /// <remarks>The paper does not say which of the two middle edges is "the median" for an even number of edges; the
    /// lower one (stable on input order for equal lengths) is taken.</remarks>
    /// <exception cref="ArgumentNullException"><paramref name="edges"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An edge has σ ≤ 0 (or not finite), a non-finite length, or weight &lt; 1.</exception>
    public static IReadOnlyList<MateEdge> BundleMateEdges(IReadOnlyList<MateEdge> edges)
    {
        ArgumentNullException.ThrowIfNull(edges);
        foreach (var e in edges)
        {
            if (!double.IsFinite(e.Length))
                throw new ArgumentOutOfRangeException(nameof(edges), e.Length, "Edge length must be finite.");
            if (!(e.StdDev > 0) || !double.IsFinite(e.StdDev))
                throw new ArgumentOutOfRangeException(nameof(edges), e.StdDev, "Edge standard deviation must be positive.");
            ArgumentOutOfRangeException.ThrowIfLessThan(e.Weight, 1);
        }

        var rest = edges.ToList();
        var bundles = new List<MateEdge>();
        while (rest.Count > 0)
        {
            var median = rest
                .Select((edge, index) => (edge, index))
                .OrderBy(t => t.edge.Length).ThenBy(t => t.index)
                .ElementAt((rest.Count - 1) / 2).edge;
            double p = 0, q = 0;
            long weight = 0;
            var remaining = new List<MateEdge>();
            foreach (var e in rest)
            {
                if (Math.Abs(e.Length - median.Length) <= 3 * median.StdDev)
                {
                    double inv = 1.0 / (e.StdDev * e.StdDev);
                    p += e.Length * inv;
                    q += inv;
                    weight += e.Weight;
                }
                else
                {
                    remaining.Add(e);
                }
            }

            bundles.Add(new MateEdge(p / q, 1.0 / Math.Sqrt(q), (int)Math.Min(weight, int.MaxValue)));
            rest = remaining;
        }

        return bundles;
    }

    /// <summary>
    /// Gap size between two contigs from the mate pairs that span it: the maximum-likelihood estimator of GapEst
    /// (Sahlin, Street, Lundeberg &amp; Arvestad 2012, Bioinformatics 28:2215), which corrects the naive estimate
    /// μ − mean(o) for the truncation of the observations by the contig ends.
    /// </summary>
    /// <remarks>
    /// <para><b>Model.</b> A spanning pair has outer insert size X = o<sub>1</sub> + o<sub>2</sub> + d ~ N(μ, σ²), where
    /// o<sub>i</sub> ∈ [r, c<sub>i</sub>] is the distance from the outer end of read i (read length r) to the end of
    /// contig i that faces the gap and d is the gap. The sum o = o<sub>1</sub> + o<sub>2</sub> therefore has density
    /// f(o | d) = N(o + d; μ, σ²)·w(o)/G(d), G(d) = ∫ w(o)·N(o + d; μ, σ²) do, where w(o) is the number of (o<sub>1</sub>,
    /// o<sub>2</sub>) positions with that sum: piecewise linear, 0 at 2r−1, rising with slope 1 to c<sub>min</sub>+r, constant
    /// up to c<sub>max</sub>+r, falling to 0 at c<sub>min</sub>+c<sub>max</sub>+1. ∂ log L/∂d = 0 gives
    /// <c>μ − mean(o) = d + σ²·G′(d)/G(d)</c>; G and G′ are evaluated in closed form (normal CDF/PDF integrals of a
    /// piecewise linear weight) and the root is bracketed and bisected exactly as in the authors' implementation (BESST
    /// <c>CalcMLvaluesOfdGeneral</c>): d ∈ [⌊−c<sub>1</sub>−c<sub>2</sub>⌋ + ⌊max(μ−2σ, 2r)⌋, ⌊μ+2σ−2r⌋] (a gap above the upper
    /// bound cannot be spanned); a root outside the bracket yields the bracket end. The bisection runs to 1e-9 bp (BESST stops at 0.1).
    /// As in BESST, the model is used only when both contigs are longer than 2σ; otherwise the naive estimate is returned
    /// (<see cref="GapEstimate.UsedMaximumLikelihood"/> false).</para>
    /// <para>The estimate depends on the observations only through their mean. <see cref="GapEstimate.StdDevGivenGap"/> is BESST's
    /// <c>stddev_given_d</c> at the estimate (<see cref="GapObservationStdDev"/>); the library parameters can be estimated from mapped
    /// pairs with <see cref="EstimateInsertSize(IEnumerable{int}, IReadOnlyList{int}?, int, int)"/>. For log-normal libraries use
    /// <see cref="EstimateGapSizeLogNormal(double, double, int, int, int, IReadOnlyList{double}, LogNormalGapMethod, double)"/> (BESST's <c>log_normal_param_est.GapEstimator</c>).</para>
    /// </remarks>
    /// <param name="insertMean">Library mean μ of the outer insert size.</param>
    /// <param name="insertStdDev">Library standard deviation σ &gt; 0.</param>
    /// <param name="readLength">Read length r ≥ 1.</param>
    /// <param name="contig1Length">Length of the first contig (≥ r).</param>
    /// <param name="contig2Length">Length of the second contig (≥ r).</param>
    /// <param name="observedDistances">For every spanning pair o = o<sub>1</sub> + o<sub>2</sub> (each o<sub>i</sub> = distance
    /// from the outer end of read i to the contig end facing the gap, read included); at least one.</param>
    /// <exception cref="ArgumentNullException"><paramref name="observedDistances"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A parameter is out of range or an observation is not finite.</exception>
    public static GapEstimate EstimateGapSize(
        double insertMean, double insertStdDev, int readLength, int contig1Length, int contig2Length,
        IReadOnlyList<double> observedDistances)
    {
        ArgumentNullException.ThrowIfNull(observedDistances);
        if (!(insertMean > 0) || !double.IsFinite(insertMean))
            throw new ArgumentOutOfRangeException(nameof(insertMean), insertMean, "Insert mean must be positive.");
        if (!(insertStdDev > 0) || !double.IsFinite(insertStdDev))
            throw new ArgumentOutOfRangeException(nameof(insertStdDev), insertStdDev, "Insert standard deviation must be positive.");
        ArgumentOutOfRangeException.ThrowIfLessThan(readLength, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(contig1Length, readLength);
        ArgumentOutOfRangeException.ThrowIfLessThan(contig2Length, readLength);
        if (observedDistances.Count == 0)
            throw new ArgumentOutOfRangeException(nameof(observedDistances), "At least one spanning pair is required.");

        double sum = 0;
        foreach (double o in observedDistances)
        {
            if (!double.IsFinite(o))
                throw new ArgumentOutOfRangeException(nameof(observedDistances), o, "Observations must be finite.");
            sum += o;
        }

        double naive = insertMean - sum / observedDistances.Count;
        if (!(2 * insertStdDev < contig1Length && 2 * insertStdDev < contig2Length))
            return new GapEstimate(naive, naive, observedDistances.Count, false);

        double upper = (int)(insertMean + 2 * insertStdDev - 2 * readLength);
        double lower = (-contig1Length - contig2Length) + (int)Math.Max(insertMean - 2 * insertStdDev, 2 * readLength);
        while (upper - lower > 1e-9)
        {
            double d = (upper + lower) / 2.0;
            if (TruncationCorrectedDistance(d, insertMean, insertStdDev, readLength, contig1Length, contig2Length) > naive)
                upper = d;
            else
                lower = d;
        }

        double gapMl = (upper + lower) / 2.0;
        return new GapEstimate(gapMl, naive, observedDistances.Count, true,
            GapObservationStdDev(insertMean, insertStdDev, readLength, contig1Length, contig2Length, gapMl));
    }

    /// <summary>d + σ²·G′(d)/G(d) of <see cref="EstimateGapSize"/> (the expected naive gap given gap d).</summary>
    private static double TruncationCorrectedDistance(double d, double mu, double sigma, int r, int c1, int c2)
    {
        double cMin = Math.Min(c1, c2), cMax = Math.Max(c1, c2);
        double a = 2.0 * r - 1, b = cMin + r, c = cMax + r, e = cMin + cMax + 1;
        double Cdf(double x) => StatisticsHelper.NormalCDFAccurate((x - mu) / sigma);
        double Pdf(double x) => StatisticsHelper.NormalPDF(x, mu, sigma);
        // ∫_x0^x1 (x − k) N(x; μ, σ) dx
        double Moment(double x0, double x1, double k) => (mu - k) * (Cdf(x1) - Cdf(x0)) + sigma * sigma * (Pdf(x0) - Pdf(x1));

        // x = o + d; w(o) = x − (a + d) on [a, b], b − a on [b, c], (e + d) − x on [c, e] (o ranges shifted by d).
        double g = Moment(a + d, b + d, a + d)
                   + (b - a) * (Cdf(c + d) - Cdf(b + d))
                   - Moment(c + d, e + d, e + d);
        double gPrime = -(Cdf(b + d) - Cdf(a + d)) + (Cdf(e + d) - Cdf(c + d));
        return d + sigma * sigma * gPrime / g;
    }

    #endregion

    /// <summary>
    /// Joins contigs into scaffolds from forward-strand paired-end links
    /// <c>(contig1, contig2, gapSize)</c> = "contig2 follows contig1 after gapSize characters".
    /// Each tuple is a <see cref="ScaffoldLink"/> with both contigs forward and weight 1; see
    /// <see cref="Scaffold(IReadOnlyList{string}, IReadOnlyList{ScaffoldLink}, char, int)"/> for the
    /// greedy rule, gap/overlap handling and output order.
    /// </summary>
    /// <param name="contigs">The contigs to scaffold, indexed by position; links reference these indices.</param>
    /// <param name="links">Links <c>(contig1, contig2, gapSize)</c>; each index must lie in [0, contigs.Count) and the two contigs must differ.</param>
    /// <param name="gapCharacter">The character used to fill gaps between contigs (default <c>'N'</c>).</param>
    /// <param name="unknownGapLength">Number of gap characters emitted for a gap of unknown size (zero or negative estimate, or a negative estimate whose overlap is not found); default 100 (AGP v2.1), ≥ 1.</param>
    /// <returns>The scaffolds, one string per scaffold, ordered by their lowest contig index.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="contigs"/> or <paramref name="links"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A contig index is outside [0, contigs.Count), or <paramref name="unknownGapLength"/> &lt; 1.</exception>
    /// <exception cref="ArgumentException">A contig is null, or a link joins a contig to itself.</exception>
    public static IReadOnlyList<string> Scaffold(
        IReadOnlyList<string> contigs,
        IReadOnlyList<(int contig1, int contig2, int gapSize)> links,
        char gapCharacter = 'N',
        int unknownGapLength = DefaultUnknownGapLength,
        bool alignOverlaps = true,
        int minAlignedOverlap = DefaultMinAlignedOverlap,
        double minAlignedIdentity = DefaultMinAlignedIdentity)
    {
        ArgumentNullException.ThrowIfNull(contigs);
        ArgumentNullException.ThrowIfNull(links);

        var oriented = new ScaffoldLink[links.Count];
        for (int i = 0; i < links.Count; i++)
            oriented[i] = new ScaffoldLink(links[i].contig1, links[i].contig2, links[i].gapSize);
        return Scaffold(contigs, oriented, gapCharacter, unknownGapLength, false, alignOverlaps, minAlignedOverlap, minAlignedIdentity);
    }

    /// <summary>
    /// Orders and orients contigs into scaffolds with the greedy path-merging rule of Huson, Reinert
    /// &amp; Myers (2002, J. ACM 49:603, Algorithm 5.1; the Bambus "most links first" greedy, Pop et al.
    /// 2004), then spells each scaffold as the oriented contigs "interspersed with gaps represented by
    /// a run of the character N, whose length corresponds to the estimate of the distance"
    /// (Jackman et al. 2017, ABySS 2.0).
    /// </summary>
    /// <remarks>
    /// <para><b>Graph and greedy selection.</b> Each contig has two end nodes (5′, 3′); a link joins the
    /// exit end of <c>Contig1</c> (3′ if forward, 5′ if reversed) to the entry end of <c>Contig2</c>
    /// (5′ if forward, 3′ if reversed). Links are taken in descending <see cref="ScaffoldLink.Weight"/>
    /// (ties: input order). A link is selected iff neither end node already carries a selected link
    /// (every node is adjacent to at most two selected edges: its contig edge and one link) and the
    /// two contigs lie on different selected paths (a link inside one path would close a cycle).
    /// Rejected links are the conflicts: a second successor/predecessor at an end (branching), or a
    /// cycle-closing link.</para>
    /// <para><b>Interleaving (Algorithm 5.2) and the happy/unhappy test.</b> A link with
    /// <see cref="ScaffoldLink.StdDev"/> &gt; 0 is not restricted to free ends: when it joins two different paths
    /// the paths are merged guided by it — P1 is placed in P2's coordinates so the link's distance holds exactly and
    /// the contigs of both paths are interleaved ("zippered") by position. The merge fails if the guide implies a
    /// longer overlap than either contig, if contigs of different paths would overlap other than as one adjacent
    /// overlap whose bases agree (the "no alignment of sufficient quality" failure), or if a path's order would
    /// change. As in Algorithm 5.1 it is then kept only if the weight of newly happy σ-links (right relative
    /// orientation and |distance − estimate| ≤ 3σ) is at least the weight of newly unhappy ones; the gaps of the
    /// merged path are the distances between consecutive contigs (the inferred edges). A link with σ = 0 keeps the
    /// end-to-end behaviour (no interleaving, no happy test). <paramref name="transitiveReduction"/> first applies
    /// <see cref="TransitiveReduceLinks"/>.</para>
    /// <para><b>Orientation.</b> Each selected path is spelled from one terminal contig, every contig in
    /// the orientation the links imply (reverse complement via the canonical Core helper). Of the two
    /// readings (a path and its reverse complement) the one with more contigs forward is reported
    /// (SSPACE reverses a scaffold that is wholly reverse-complemented); on a tie, the one with the
    /// lowest-index contig forward. Forward-only links therefore spell forward scaffolds.</para>
    /// <para><b>Gaps.</b> A positive estimate <c>d</c> emits <c>d</c> gap characters (Jackman et al.
    /// 2017). A negative estimate means the contigs overlap by <c>−d</c> bases (Huson et al. 2002
    /// §2.1; Jackman et al. 2017): as in ABySS <c>MergeContigs</c>, if the last <c>−d</c> bases placed
    /// (since the previous gap) and the first <c>−d</c> bases of the next contig agree — equal
    /// ignoring case, or one of them <c>N</c> — the overlap is collapsed with
    /// <see cref="MergeContigs(string, string, int, bool)"/> (an <c>N</c> takes the other base).
    /// Otherwise, with <paramref name="alignOverlaps"/> (default), ABySS falls back to a gapped overlap alignment
    /// of the two −d-base windows (<see cref="OverlapAlignment"/> suffix/prefix, match 5 / mismatch −4 / gap −12/−4): if
    /// <c>matches ≥ minAlignedOverlap</c> and <c>matches/columns ≥ minAlignedIdentity</c> the tail is cut at the alignment start and
    /// replaced by the column consensus (mismatch = IUPAC union, gap column lower case), then the rest of the next contig follows.
    /// Before each of these attempts fails for good ABySS chomps one trailing lower-case <c>n</c> of the placed tail and retries
    /// the exact collapse (<paramref name="chompTrailingN"/>, default true; the chomped characters stay removed, as in ABySS).
    /// Failing that (no such overlap, overlap longer than a contig, or a zero estimate) the gap is of
    /// unknown size and <paramref name="unknownGapLength"/> gap characters are emitted (default
    /// <see cref="DefaultUnknownGapLength"/> = 100, NCBI AGP v2.1; ABySS and SSPACE emit a single
    /// <c>n</c>, i.e. <c>unknownGapLength: 1</c>).</para>
    /// <para><b>Output.</b> Every contig is placed in exactly one scaffold; contigs without a selected
    /// link are singleton scaffolds. Scaffolds are listed by their lowest contig index.</para>
    /// </remarks>
    /// <param name="contigs">The contigs to scaffold, indexed by position; links reference these indices.</param>
    /// <param name="links">Oriented, weighted links; each index must lie in [0, contigs.Count) and the two contigs must differ.</param>
    /// <param name="gapCharacter">The character used to fill gaps between contigs (default <c>'N'</c>).</param>
    /// <param name="unknownGapLength">Number of gap characters emitted for a gap of unknown size (zero or negative estimate, or a negative estimate whose overlap is not found); default 100 (AGP v2.1), ≥ 1.</param>
    /// <param name="transitiveReduction">Apply Huson et al. §2.3 transitive reduction to the links before merging (default false).</param>
    /// <param name="alignOverlaps">Try the ABySS gapped overlap alignment for a negative gap whose overlap does not agree exactly (default true).</param>
    /// <param name="minAlignedOverlap">Minimum matching columns of that alignment (ABySS <c>minOverlap</c>, default 20).</param>
    /// <param name="minAlignedIdentity">Minimum matches/columns of that alignment (ABySS <c>minIdentity</c>, default 0.9).</param>
    /// <param name="chompTrailingN">ABySS <c>MergeContigs</c>: when the exact collapse of a negative gap fails and the placed tail ends in a lower-case <c>n</c>, remove that character and retry (default true).</param>
    /// <param name="combinatorialConstraints">Apply Huson et al. §6 combinatorial constraints (mate-edges to the target path or through a third path) to place the active path within the 3σ window of a σ-carrying guiding edge (default false).</param>
    /// <param name="abyssKmer">When given, every join is spelled exactly as ABySS 2.3.7 <c>MergeContigs</c> spells the path <c>A mN B</c> with <c>m = gap + k − 1</c>
    /// (the ambiguous node is <c>n</c> for m &lt; k, <c>N</c> otherwise; the next contig is merged over a k − 1 window with <c>createConsensus</c>,
    /// the chomp-<c>n</c> retry and the <c>alignOverlap</c> fallback; a failed merge appends one <c>n</c> and the contig; the bases of the next contig that
    /// overlap the lower-case ambiguous node come out lower case, a zero gap lower-cases the first k − 1 bases, a gap below −(k − 1) is not expressible and
    /// uses <paramref name="unknownGapLength"/>). The reading direction of a path follows its links (Contig1 before Contig2) instead of the more-forward-contigs
    /// rule. Verified against the real binary on 400 paths. Default null keeps the generic −d-window collapse described above.</param>
    /// <param name="sspaceMinOverlap">When given (SSPACE <c>-n</c>, default 15 in the tool), every join is spelled as SSPACE-Basic's <c>mergeContigs</c>: a positive estimate is that many
    /// <c>N</c>; for an estimate ≤ 0 the number is ignored and the last 50 bases of the previous contig are searched in the first 50 bases of the next one (shortened from the left down to this
    /// many bases, then up to ten times from the right); a hit within the first ten bases merges the contigs on it (the overlap in lower case), otherwise one <c>n</c> joins them.
    /// Cannot be combined with <paramref name="abyssKmer"/>. Verified against the real sspace 2.1.1 scaffolds. Default null keeps the generic collapse.</param>
    /// <returns>The scaffolds, one string per scaffold, ordered by their lowest contig index.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="contigs"/> or <paramref name="links"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A link has <see cref="ScaffoldLink.StdDev"/> negative or not finite, <see cref="ScaffoldLink.Weight"/> &lt; 1 or a contig index outside [0, contigs.Count), or <paramref name="unknownGapLength"/> &lt; 1.</exception>
    /// <exception cref="ArgumentException">A contig is null, or a link joins a contig to itself.</exception>
    public static IReadOnlyList<string> Scaffold(
        IReadOnlyList<string> contigs,
        IReadOnlyList<ScaffoldLink> links,
        char gapCharacter = 'N',
        int unknownGapLength = DefaultUnknownGapLength,
        bool transitiveReduction = false,
        bool alignOverlaps = true,
        int minAlignedOverlap = DefaultMinAlignedOverlap,
        double minAlignedIdentity = DefaultMinAlignedIdentity,
        bool combinatorialConstraints = false,
        bool chompTrailingN = true,
        int? abyssKmer = null,
        int? sspaceMinOverlap = null)
    {
        ArgumentNullException.ThrowIfNull(contigs);
        ArgumentNullException.ThrowIfNull(links);
        ArgumentOutOfRangeException.ThrowIfLessThan(unknownGapLength, 1);
        if (abyssKmer is { } kk) ArgumentOutOfRangeException.ThrowIfLessThan(kk, 2);
        if (sspaceMinOverlap is { } so) ArgumentOutOfRangeException.ThrowIfLessThan(so, 1);
        if (abyssKmer is not null && sspaceMinOverlap is not null)
            throw new ArgumentException("abyssKmer and sspaceMinOverlap select different merge rules; give only one.", nameof(sspaceMinOverlap));
        ValidateOverlapThresholds(minAlignedOverlap, minAlignedIdentity);
        RequireNoNullReads(contigs, nameof(contigs));
        for (int i = 0; i < links.Count; i++)
        {
            if ((uint)links[i].Contig1 >= (uint)contigs.Count)
                throw new ArgumentOutOfRangeException(nameof(links), links[i].Contig1,
                    $"Link {i} references contig {links[i].Contig1}; valid indices are 0..{contigs.Count - 1}.");
            if ((uint)links[i].Contig2 >= (uint)contigs.Count)
                throw new ArgumentOutOfRangeException(nameof(links), links[i].Contig2,
                    $"Link {i} references contig {links[i].Contig2}; valid indices are 0..{contigs.Count - 1}.");
            if (links[i].Contig1 == links[i].Contig2)
                throw new ArgumentException(
                    $"Link {i} joins contig {links[i].Contig1} to itself; a scaffold link needs two distinct contigs.", nameof(links));
            if (links[i].Weight < 1)
                throw new ArgumentOutOfRangeException(nameof(links), links[i].Weight,
                    $"Link {i} has weight {links[i].Weight}; a link is supported by at least one mate pair.");
            if (!(links[i].StdDev >= 0) || double.IsInfinity(links[i].StdDev))
                throw new ArgumentOutOfRangeException(nameof(links), links[i].StdDev,
                    $"Link {i} has standard deviation {links[i].StdDev}; it must be finite and ≥ 0.");
        }

        int n = contigs.Count;
        if (n == 0) return Array.Empty<string>();

        if (transitiveReduction)
            links = TransitiveReduceLinks(contigs.Select(c => c.Length).ToArray(), links);
        var sigmaLinks = links.Where(l => l.StdDev > 0).ToArray();

        // End node e = 2·contig + (0 = 5′/left, 1 = 3′/right). partner[e] = joined end node or −1.
        var partner = new int[2 * n];
        var joinGap = new int[2 * n];
        var joinForward = new bool[2 * n];            // end node = the exit end of the link's Contig1 (the join was made in this reading direction)
        Array.Fill(partner, -1);
        var paths = new DisjointSets(n);
        var constraints = combinatorialConstraints ? new CombinatorialConstraints(links, paths.Find, partner, joinGap) : null;

        // Huson et al. Algorithm 5.1: mate-edges in descending weight; stable on input order.
        var order = Enumerable.Range(0, links.Count)
            .OrderByDescending(i => links[i].Weight)
            .ThenBy(i => i);
        foreach (int li in order)
        {
            var link = links[li];
            int exit = 2 * link.Contig1 + (link.Contig1Reversed ? 0 : 1);
            int entry = 2 * link.Contig2 + (link.Contig2Reversed ? 1 : 0);
            int r1 = paths.Find(link.Contig1), r2 = paths.Find(link.Contig2);
            if (link.StdDev > 0)
            {
                // Algorithm 5.1/5.2: a σ-carrying edge may also hit a path interior — interleave the paths.
                if (r1 != r2 && TryMergePaths(link, contigs, sigmaLinks, partner, joinGap, constraints))
                    paths.Union(r2, r1);
                continue;
            }

            if (partner[exit] >= 0 || partner[entry] >= 0) continue;   // end already joined (branch)
            if (r1 == r2) continue;                                      // same path (cycle)

            partner[exit] = entry;
            partner[entry] = exit;
            joinGap[exit] = joinGap[entry] = link.GapSize;
            joinForward[exit] = true;
            paths.Union(r2, r1);
        }

        var placed = new bool[n];
        var scaffolds = new List<string>();
        for (int lowest = 0; lowest < n; lowest++)
        {
            if (placed[lowest]) continue;

            // Walk to one terminal of lowest's path, then read the path from there.
            var path = ReadScaffoldPath(TerminalOf(lowest, partner), partner);
            int forward = path.Count(p => !p.Reversed);
            bool flip = 2 * forward < path.Count
                || (2 * forward == path.Count && path.First(p => p.Contig == lowest).Reversed);
            if (abyssKmer is not null && path.Count > 1)
            {
                // MergeContigs spells the path in the direction of its links: flip when more joins were made against the reading direction.
                int along = 0, against = 0;
                for (int pi = 1; pi < path.Count; pi++)
                {
                    if (joinForward[path[pi - 1].EntryEnd ^ 1]) along++; else against++;
                }

                flip = against > along;
            }

            if (flip) path = ReverseScaffoldPath(path);

            foreach (var p in path) placed[p.Contig] = true;
            var aligned = alignOverlaps ? (minAlignedOverlap, minAlignedIdentity) : ((int, double)?)null;
            string spelled;
            if (abyssKmer is { } kmer)
                spelled = SpellScaffoldAbyss(path, contigs, joinGap, gapCharacter, unknownGapLength, aligned, kmer);
            else if (sspaceMinOverlap is { } minTigOverlap)
                spelled = SpellScaffoldSspace(path, contigs, joinGap, gapCharacter, minTigOverlap);
            else
                spelled = SpellScaffold(path, contigs, joinGap, gapCharacter, unknownGapLength, aligned, chompTrailingN);
            scaffolds.Add(spelled);
        }

        return scaffolds;
    }

    #region Interleaving merge (Huson et al. 2002, Algorithm 5.2) and transitive reduction (§2.3)

    /// <summary>The constant 3 of the happy test (§3) and of the bundling / reduction windows (§2.2, §2.3).</summary>
    private const double SigmaTolerance = 3.0;

    private readonly record struct LayoutEntry(int Contig, bool Reversed, long Pos);

    /// <summary>The path of <paramref name="contig"/> as an ordering φ: contig start coordinates along the path, gaps from the selected links.</summary>
    private static List<LayoutEntry> ReadLayout(int contig, IReadOnlyList<string> contigs, int[] partner, int[] joinGap)
    {
        var path = ReadScaffoldPath(TerminalOf(contig, partner), partner);
        var layout = new List<LayoutEntry>(path.Count);
        long end = 0;
        for (int i = 0; i < path.Count; i++)
        {
            long pos = i == 0 ? 0 : end + joinGap[path[i].EntryEnd];
            layout.Add(new LayoutEntry(path[i].Contig, path[i].Reversed, pos));
            end = pos + contigs[path[i].Contig].Length;
        }

        return layout;
    }

    /// <summary>The same layout read from the other strand (mirror image, orientations flipped).</summary>
    private static List<LayoutEntry> FlipLayout(List<LayoutEntry> layout, IReadOnlyList<string> contigs)
    {
        long extent = layout.Max(e => e.Pos + contigs[e.Contig].Length);
        var flipped = new List<LayoutEntry>(layout.Count);
        for (int i = layout.Count - 1; i >= 0; i--)
            flipped.Add(new LayoutEntry(layout[i].Contig, !layout[i].Reversed,
                extent - (layout[i].Pos + contigs[layout[i].Contig].Length)));
        return flipped;
    }

    /// <summary>
    /// Total weight of the σ-carrying links with both contigs on <paramref name="layout"/> that are happy
    /// (Huson et al. §3: correct relative orientation and |φ(w) − φ(v) − m(e)| ≤ 3σ(e), with v the exit end
    /// of Contig1 and w the entry end of Contig2) and unhappy.
    /// </summary>
    private static (long Happy, long Unhappy) HappyUnhappy(
        List<LayoutEntry> layout, IReadOnlyList<string> contigs, ScaffoldLink[] sigmaLinks)
    {
        var at = new Dictionary<int, LayoutEntry>(layout.Count);
        foreach (var e in layout) at[e.Contig] = e;
        long happy = 0, unhappy = 0;
        foreach (var l in sigmaLinks)
        {
            if (!at.TryGetValue(l.Contig1, out var a) || !at.TryGetValue(l.Contig2, out var b)) continue;
            double distance;
            if (a.Reversed == l.Contig1Reversed && b.Reversed == l.Contig2Reversed)
                distance = b.Pos - (a.Pos + contigs[a.Contig].Length);
            else if (a.Reversed != l.Contig1Reversed && b.Reversed != l.Contig2Reversed)
                distance = a.Pos - (b.Pos + contigs[b.Contig].Length);
            else
            {
                unhappy += l.Weight;
                continue;
            }

            if (Math.Abs(distance - l.GapSize) <= SigmaTolerance * l.StdDev) happy += l.Weight;
            else unhappy += l.Weight;
        }

        return (happy, unhappy);
    }

    /// <summary>
    /// P1 shifted by <paramref name="shift"/> zippered into P2 by position; null when a path's own order changes or two
    /// contigs of different paths overlap other than as an adjacent, sequence-confirmed overlap (or the guided pair itself).
    /// </summary>
    private static List<(LayoutEntry E, int Source)>? BuildMergedLayout(
        List<LayoutEntry> l1, List<LayoutEntry> l2, long shift, ScaffoldLink guide, IReadOnlyList<string> contigs, bool strict = false)
    {
        var merged = new List<(LayoutEntry E, int Source)>(l1.Count + l2.Count);
        foreach (var e in l1) merged.Add((e with { Pos = e.Pos + shift }, 1));
        foreach (var e in l2) merged.Add((e, 2));
        merged = merged.OrderBy(m => m.E.Pos).ThenBy(m => m.Source).ToList();

        // each path keeps its own order
        foreach (int src in new[] { 1, 2 })
        {
            var expected = (src == 1 ? l1 : l2).Select(e => e.Contig);
            if (!merged.Where(m => m.Source == src).Select(m => m.E.Contig).SequenceEqual(expected)) return null;
        }

        // strict (a placement moved off the guide's exact distance by §6): the contig must fit into a gap of the other path
        if (strict)
        {
            for (int i = 0; i + 1 < merged.Count; i++)
            {
                if (merged[i].Source != merged[i + 1].Source
                    && merged[i + 1].E.Pos - (merged[i].E.Pos + contigs[merged[i].E.Contig].Length) < 1)
                    return null;
            }
        }

        // contigs of different paths may only overlap as adjacent, sequence-confirmed overlaps (or the guided pair itself)
        for (int i = 0; i < merged.Count; i++)
        {
            long endI = merged[i].E.Pos + contigs[merged[i].E.Contig].Length;
            for (int j = i + 1; j < merged.Count && merged[j].E.Pos < endI; j++)
            {
                if (merged[i].Source == merged[j].Source) continue;
                bool guided = merged[i].E.Contig == guide.Contig1 && merged[j].E.Contig == guide.Contig2;
                if (guided) continue;
                if (j != i + 1) return null;
                long overlap = endI - merged[j].E.Pos;
                string x = OrientedContig(contigs, merged[i].E), y = OrientedContig(contigs, merged[j].E);
                if (overlap > Math.Min(x.Length, y.Length)) return null;
                for (int k = 0; k < overlap; k++)
                {
                    char p = SequenceCase.ToUpperAscii(x[x.Length - (int)overlap + k]);
                    char q = SequenceCase.ToUpperAscii(y[k]);
                    if (p != q && p != 'N' && q != 'N') return null;
                }
            }
        }


        return merged;
    }

    /// <summary>
    /// Algorithm 5.2 guided by <paramref name="guide"/> (Contig1 on path P1, Contig2 on path P2): P1 is
    /// placed in P2's coordinates so the guide's distance holds exactly, which interleaves ("zippers") the
    /// contigs of both paths by position. Fails when the guide implies a longer overlap than either contig, when a contig of P1 overlaps a contig of P2 other than as a
    /// sequence-confirmed adjacent overlap, or when a path's own order would change. Then the happy/unhappy
    /// gain test of Algorithm 5.1 decides; on success the selected edges of P1, P2 are replaced by those of
    /// the merged path (the inferred edges: the gaps between its consecutive contigs).
    /// </summary>
    private static bool TryMergePaths(
        ScaffoldLink guide, IReadOnlyList<string> contigs, ScaffoldLink[] sigmaLinks, int[] partner, int[] joinGap,
        CombinatorialConstraints? constraints = null)
    {
        // a distance implying more overlap than either contig is long cannot be laid out
        if (guide.GapSize < 0
            && -(long)guide.GapSize > Math.Min(contigs[guide.Contig1].Length, contigs[guide.Contig2].Length))
            return false;

        var l1 = ReadLayout(guide.Contig1, contigs, partner, joinGap);
        var l2 = ReadLayout(guide.Contig2, contigs, partner, joinGap);
        if (l1.First(e => e.Contig == guide.Contig1).Reversed != guide.Contig1Reversed) l1 = FlipLayout(l1, contigs);
        if (l2.First(e => e.Contig == guide.Contig2).Reversed != guide.Contig2Reversed) l2 = FlipLayout(l2, contigs);

        long aEnd = l1.First(e => e.Contig == guide.Contig1).Pos + contigs[guide.Contig1].Length;
        long bStart = l2.First(e => e.Contig == guide.Contig2).Pos;
        long exactShift = bStart - guide.GapSize - aEnd;

        // Huson §6 (opt-in): the guide's distance only fixes the placement of P1 up to 3σ; the combinatorial constraints
        // (mate-edges to P2's contigs, or through a third path) choose among the placements within that window.
        var shifts = new List<long> { exactShift };
        if (constraints != null && guide.StdDev > 0)
            shifts = constraints.CandidateShifts(l1, l2, guide, contigs, exactShift);

        List<(LayoutEntry E, int Source)>? merged = null;
        foreach (long shift in shifts)
        {
            merged = BuildMergedLayout(l1, l2, shift, guide, contigs, strict: shift != exactShift);
            if (merged != null) break;
        }

        if (merged == null) return false;

        var layout = merged.Select(m => m.E).ToList();
        var (h1, u1) = HappyUnhappy(l1, contigs, sigmaLinks);
        var (h2, u2) = HappyUnhappy(l2, contigs, sigmaLinks);
        var (h, u) = HappyUnhappy(layout, contigs, sigmaLinks);
        if (h - (h1 + h2) < u - (u1 + u2)) return false;

        foreach (var e in layout) partner[2 * e.Contig] = partner[2 * e.Contig + 1] = -1;
        for (int i = 1; i < layout.Count; i++)
        {
            var x = layout[i - 1];
            var y = layout[i];
            int exit = 2 * x.Contig + (x.Reversed ? 0 : 1);
            int entry = 2 * y.Contig + (y.Reversed ? 1 : 0);
            long gap = y.Pos - (x.Pos + contigs[x.Contig].Length);
            partner[exit] = entry;
            partner[entry] = exit;
            joinGap[exit] = joinGap[entry] = (int)Math.Clamp(gap, int.MinValue, int.MaxValue);
        }

        return true;
    }

    private static string OrientedContig(IReadOnlyList<string> contigs, LayoutEntry e) =>
        e.Reversed ? ReverseComplement(contigs[e.Contig]) : contigs[e.Contig];

    /// <summary>
    /// Transitive reduction of the scaffold graph (Huson, Reinert &amp; Myers 2002, §2.3). A mate-edge
    /// <c>e</c> between nodes v, w is removed when an alternating path <c>P = (m₁, b₁, m₂, …, m_k)</c> of
    /// mate-edges and contig edges (k ≥ 2 mate-edges, at most <paramref name="maxMateEdges"/>, simple) joins
    /// v and w with <c>|l(e) − l(P)| ≤ C·max{σ(e), σ(P)}</c> where <c>l(P) = Σ l(mᵢ) + Σ l(bᵢ)</c> (contig edge
    /// length = contig length), <c>σ(P) = √Σ σ(mᵢ)²</c>; the weight of every <c>mᵢ</c> grows by <c>w(e)</c>.
    /// Edges are tried longest first (ties: input order), each against the first qualifying path in depth-first order
    /// over the remaining graph. The surviving links keep their input order.
    /// </summary>
    /// <param name="contigLengths">Length of each contig (the contig-edge lengths).</param>
    /// <param name="links">Bundled links (<see cref="ScaffoldLink.StdDev"/> = σ(e)).</param>
    /// <param name="c">The constant C (default 3).</param>
    /// <param name="maxMateEdges">Maximum number of mate-edges in a reduction path (default 5).</param>
    /// <returns>The reduced links.</returns>
    public static IReadOnlyList<ScaffoldLink> TransitiveReduceLinks(
        IReadOnlyList<int> contigLengths, IReadOnlyList<ScaffoldLink> links, double c = SigmaTolerance, int maxMateEdges = 5)
        => TransitiveReduceLinksCore(contigLengths, links, c, maxMateEdges, biconnectedPruning: true, out _);

    /// <summary>
    /// <see cref="TransitiveReduceLinks"/> with the biconnected-component restriction of Huson et al. §2.3 switchable and the
    /// number of explored alternating-path extensions reported (<paramref name="pathExtensions"/>): the paper computes the
    /// biconnected components (blocks) of the contig-mate-pair graph (nodes = contig ends; edges = contig edges and
    /// mate-edges; Hopcroft &amp; Tarjan 1973, edge-labelled) and "only consider[s] paths that stay within the same component,
    /// as two nodes must be in the same component to admit a reduction". A reduction path P closes a simple cycle with
    /// the reduced edge e, and every edge of a simple cycle lies in one block, so the restriction never changes the result;
    /// it only cuts the branch-and-bound search.
    /// </summary>
    internal static IReadOnlyList<ScaffoldLink> TransitiveReduceLinksCore(
        IReadOnlyList<int> contigLengths, IReadOnlyList<ScaffoldLink> links, double c, int maxMateEdges,
        bool biconnectedPruning, out long pathExtensions)
    {
        ArgumentNullException.ThrowIfNull(contigLengths);
        ArgumentNullException.ThrowIfNull(links);
        ArgumentOutOfRangeException.ThrowIfLessThan(maxMateEdges, 2);
        if (!(c >= 0) || double.IsInfinity(c)) throw new ArgumentOutOfRangeException(nameof(c), c, "C must be finite and ≥ 0.");
        int nodes = 2 * contigLengths.Count;
        var weight = links.Select(l => (long)l.Weight).ToArray();
        var removed = new bool[links.Count];
        var endA = new int[links.Count];
        var endB = new int[links.Count];
        var adjacency = new List<int>[nodes];
        for (int i = 0; i < nodes; i++) adjacency[i] = new List<int>();
        for (int i = 0; i < links.Count; i++)
        {
            var l = links[i];
            if ((uint)l.Contig1 >= (uint)contigLengths.Count || (uint)l.Contig2 >= (uint)contigLengths.Count)
                throw new ArgumentOutOfRangeException(nameof(links), $"Link {i} references a contig outside [0, {contigLengths.Count}).");
            if (!(l.StdDev >= 0) || double.IsInfinity(l.StdDev))
                throw new ArgumentOutOfRangeException(nameof(links), l.StdDev, $"Link {i} has standard deviation {l.StdDev}; it must be finite and ≥ 0.");
            endA[i] = 2 * l.Contig1 + (l.Contig1Reversed ? 0 : 1);
            endB[i] = 2 * l.Contig2 + (l.Contig2Reversed ? 1 : 0);
            adjacency[endA[i]].Add(i);
            if (endB[i] != endA[i]) adjacency[endB[i]].Add(i);
        }

        // Hopcroft-Tarjan blocks of the contig-mate-pair graph: mate-edge i = edge i, contig edge of contig j = edge links.Count + j.
        int[]? block = null;
        if (biconnectedPruning)
        {
            var graphEdges = new (int A, int B)[links.Count + contigLengths.Count];
            for (int i = 0; i < links.Count; i++) graphEdges[i] = (endA[i], endB[i]);
            for (int j = 0; j < contigLengths.Count; j++) graphEdges[links.Count + j] = (2 * j, 2 * j + 1);
            block = BiconnectedEdgeBlocks(nodes, graphEdges);
        }

        long extensions = 0;
        foreach (int e in Enumerable.Range(0, links.Count).OrderByDescending(i => links[i].GapSize).ThenBy(i => i))
        {
            var path = new List<int>();
            var visited = new HashSet<int> { endA[e] };
            int eBlock = block == null ? 0 : block[e];
            if (eBlock < 0) continue;                       // a self-loop closes no path
            if (!FindReduction(endA[e], endB[e])) continue;
            removed[e] = true;
            foreach (int m in path) weight[m] = Math.Min(weight[m] + weight[e], int.MaxValue);

            // Depth-first over alternating paths: mate-edge, then contig edge, then mate-edge, ...
            // An explicit stack: the depth is bounded only by maxMateEdges and the number of contigs.
            bool FindReduction(int start, int target)
            {
                var stack = new Stack<(int Node, int Used, double Length, double Variance, int Next)>();
                stack.Push((start, 0, 0.0, 0.0, 0));
                while (stack.Count > 0)
                {
                    var (node, used, length, variance, next) = stack.Pop();
                    if (next == adjacency[node].Count)
                    {
                        if (stack.Count == 0) break;
                        visited.Remove(node ^ 1);                   // undo the contig edge and the mate-edge that led here
                        visited.Remove(node);
                        path.RemoveAt(path.Count - 1);
                        continue;
                    }

                    stack.Push((node, used, length, variance, next + 1));
                    int m = adjacency[node][next];
                    if (m == e || removed[m]) continue;
                    if (block != null && block[m] != eBlock) continue;
                    int other = endA[m] == node ? endB[m] : endA[m];
                    if (other == node || visited.Contains(other)) continue;
                    double len = length + links[m].GapSize, varSum = variance + links[m].StdDev * links[m].StdDev;
                    extensions++;
                    path.Add(m);
                    if (other == target)
                    {
                        if (used + 1 >= 2
                            && Math.Abs(links[e].GapSize - len) <= c * Math.Max(links[e].StdDev, Math.Sqrt(varSum)))
                            return true;
                    }
                    else if (used + 1 < maxMateEdges)
                    {
                        int far = other ^ 1;                       // across the contig edge
                        if (!visited.Contains(far) && far != target
                            && (block == null || block[links.Count + other / 2] == eBlock))
                        {
                            visited.Add(other); visited.Add(far);
                            stack.Push((far, used + 1, len + contigLengths[other / 2], varSum, 0));
                            continue;
                        }
                    }

                    path.RemoveAt(path.Count - 1);
                }

                return false;
            }
        }

        pathExtensions = extensions;
        var result = new List<ScaffoldLink>();
        for (int i = 0; i < links.Count; i++)
            if (!removed[i]) result.Add(links[i] with { Weight = (int)weight[i] });
        return result;
    }

    /// <summary>
    /// Biconnected components (blocks) of an undirected multigraph, labelling every edge (Hopcroft &amp; Tarjan 1973,
    /// "Algorithm 447: efficient algorithms for graph manipulation": depth-first search with the low-point test
    /// <c>low(v) &gt;= num(u)</c> and a stack of edges). Edges are identified by index, so parallel edges are handled and a
    /// self-loop gets block -1. Iterative (no recursion depth limit).
    /// </summary>
    internal static int[] BiconnectedEdgeBlocks(int vertexCount, IReadOnlyList<(int A, int B)> edges)
    {
        var adjacency = new List<int>[vertexCount];
        for (int v = 0; v < vertexCount; v++) adjacency[v] = new List<int>();
        var blockOf = new int[edges.Count];
        Array.Fill(blockOf, -1);
        for (int i = 0; i < edges.Count; i++)
        {
            if (edges[i].A == edges[i].B) continue;
            adjacency[edges[i].A].Add(i);
            adjacency[edges[i].B].Add(i);
        }

        var number = new int[vertexCount];
        var low = new int[vertexCount];
        Array.Fill(number, -1);
        int counter = 0, blocks = 0;
        var edgeStack = new Stack<int>();
        var frames = new Stack<(int Vertex, int ParentEdge, int Next)>();
        for (int root = 0; root < vertexCount; root++)
        {
            if (number[root] >= 0) continue;
            number[root] = low[root] = counter++;
            frames.Push((root, -1, 0));
            while (frames.Count > 0)
            {
                var (u, parentEdge, next) = frames.Pop();
                if (next < adjacency[u].Count)
                {
                    frames.Push((u, parentEdge, next + 1));
                    int edge = adjacency[u][next];
                    if (edge == parentEdge) continue;
                    int v = edges[edge].A == u ? edges[edge].B : edges[edge].A;
                    if (number[v] < 0)
                    {
                        edgeStack.Push(edge);
                        number[v] = low[v] = counter++;
                        frames.Push((v, edge, 0));
                    }
                    else if (number[v] < number[u])
                    {
                        edgeStack.Push(edge);               // back edge to an ancestor
                        low[u] = Math.Min(low[u], number[v]);
                    }
                }
                else if (frames.Count > 0)
                {
                    int parent = frames.Peek().Vertex;     // u's tree edge is parentEdge; finish it at the parent
                    low[parent] = Math.Min(low[parent], low[u]);
                    if (low[u] >= number[parent])
                    {
                        int popped;
                        do
                        {
                            popped = edgeStack.Pop();
                            blockOf[popped] = blocks;
                        }
                        while (popped != parentEdge);
                        blocks++;
                    }
                }
            }
        }

        return blockOf;
    }

    #endregion

    private readonly record struct PlacedContig(int Contig, bool Reversed, int EntryEnd);

    /// <summary>Follows the path from <paramref name="contig"/> to a contig with a free end.</summary>
    private static int TerminalOf(int contig, int[] partner)
    {
        int current = contig;
        int outEnd = 2 * contig;                       // leave through the 5′ end first
        while (partner[outEnd] >= 0)
        {
            int entered = partner[outEnd];
            current = entered / 2;
            outEnd = entered ^ 1;                      // the other end of the contig just entered
            if (current == contig) break;              // defensive: paths are acyclic by construction
        }

        return current;
    }

    /// <summary>Reads a path from a terminal contig, oriented so its free end comes first.</summary>
    private static List<PlacedContig> ReadScaffoldPath(int terminal, int[] partner)
    {
        var path = new List<PlacedContig>();
        int entryEnd = partner[2 * terminal] < 0 ? 2 * terminal : 2 * terminal + 1;
        while (true)
        {
            int contig = entryEnd / 2;
            path.Add(new PlacedContig(contig, Reversed: (entryEnd & 1) == 1, entryEnd));
            int exitEnd = entryEnd ^ 1;
            if (partner[exitEnd] < 0) break;
            entryEnd = partner[exitEnd];
        }

        return path;
    }

    /// <summary>The same path read from the other strand: order reversed, every orientation flipped.</summary>
    private static List<PlacedContig> ReverseScaffoldPath(List<PlacedContig> path)
    {
        var reversed = new List<PlacedContig>(path.Count);
        for (int i = path.Count - 1; i >= 0; i--)
            reversed.Add(new PlacedContig(path[i].Contig, !path[i].Reversed, path[i].EntryEnd ^ 1));
        return reversed;
    }

    /// <summary>
    /// Spells a path: positive gap → that many gap characters; negative gap with an agreeing overlap
    /// → collapsed (ABySS MergeContigs); otherwise the unknown-size gap (AGP: 100).
    /// </summary>
    private static string SpellScaffold(
        List<PlacedContig> path, IReadOnlyList<string> contigs, int[] joinGap, char gapCharacter, int unknownGapLength,
        (int MinOverlap, double MinIdentity)? alignedOverlap, bool chompTrailingN = true)
    {
        var sb = new StringBuilder();
        int sinceGap = 0;                              // bases placed after the last gap run
        for (int i = 0; i < path.Count; i++)
        {
            string seq = contigs[path[i].Contig];
            if (path[i].Reversed) seq = ReverseComplement(seq);

            if (i == 0)
            {
                sb.Append(seq);
                sinceGap = seq.Length;
                continue;
            }

            int gap = joinGap[path[i].EntryEnd];
            if (gap > 0)
            {
                sb.Append(gapCharacter, gap);
                sb.Append(seq);
                sinceGap = seq.Length;
            }
            else if (gap < 0 && -(long)gap <= seq.Length
                     && TryCollapseExactOverlap(sb, seq, -gap, ref sinceGap, chompTrailingN))
            {
                // collapsed (ABySS MergeContigs createConsensus, retried after chomping trailing 'n' of the placed tail)
            }
            else if (gap < 0 && alignedOverlap is { } thr && -(long)gap <= Math.Min(sinceGap, Math.Min(sb.Length, seq.Length))
                     && GappedOverlapOf(0, 1, sb.ToString(sb.Length + gap, -gap), seq.Substring(0, -gap),
                         thr.MinOverlap, thr.MinIdentity, null) is { } go)
            {
                // ABySS MergeContigs: no ungapped agreement -> overlap alignment of the two −d windows
                // (pinned at the end of the placed tail and the start of the next contig); the tail is cut at
                // the alignment start and replaced by the column consensus, then the rest of the next contig.
                int overlap = -gap;
                int removed = overlap - go.Position1;
                string consensus = GappedOverlapConsensus(go.AlignedRead1, go.AlignedRead2);
                sb.Length -= removed;
                sb.Append(consensus);
                sb.Append(seq, go.Length2, seq.Length - go.Length2);
                sinceGap = sinceGap - removed + consensus.Length + (seq.Length - go.Length2);
            }
            else
            {
                sb.Append(gapCharacter, unknownGapLength);
                sb.Append(seq);
                sinceGap = seq.Length;
            }
        }

        return sb.ToString();
    }

    /// <summary>
    /// ABySS <c>mergeContigs</c> first loop (<c>do { ao = tail(seq, overlap); o = createConsensus(ao, bo); if (!o.empty()) merge; } while (chomp(seq, 'n'))</c>):
    /// try the exact-agreement collapse; if the −d windows disagree and the placed sequence ends in a lower-case <c>n</c>,
    /// remove that one character (permanently, as the source does) and try again. Returns true when the overlap was collapsed.
    /// </summary>
    private static bool TryCollapseExactOverlap(StringBuilder sb, string seq, int overlap, ref int sinceGap, bool chompTrailingN)
    {
        while (true)
        {
            if (overlap <= Math.Min(sinceGap, sb.Length) && OverlapAgrees(sb, seq, overlap))
            {
                string tail = sb.ToString(sb.Length - overlap, overlap);
                sb.Length -= overlap;
                sb.Append(MergeContigs(tail, seq, overlap, resolveOverlapConflicts: true));
                sinceGap += seq.Length - overlap;
                return true;
            }

            if (!chompTrailingN || sb.Length == 0 || sb[^1] != 'n')
                return false;
            sb.Length--;
            if (sinceGap > 0) sinceGap--;
        }
    }

    /// <summary>ABySS createConsensus agreement: equal ignoring case, or either base is N.</summary>
    private static bool OverlapAgrees(StringBuilder placed, string next, int overlap)
    {
        int start = placed.Length - overlap;
        for (int i = 0; i < overlap; i++)
        {
            char a = SequenceCase.ToUpperAscii(placed[start + i]);
            char b = SequenceCase.ToUpperAscii(next[i]);
            if (a != b && a != 'N' && b != 'N') return false;
        }

        return true;
    }


    /// <summary>
    /// Default minimum number of matching characters required to place a read against the
    /// reference. This is a usability default for read placement, not a biological constant;
    /// the depth-counting arithmetic (per-base depth = number of placed reads spanning the
    /// position) is independent of its value (Metagenomics Wiki, "SAMtools: get breadth of
    /// coverage"; Cook, "Calculate Depth and Breadth of Coverage From a bam File").
    /// </summary>
    private const int DefaultMinOverlap = 20;

    /// <summary>
    /// Calculates per-base sequencing coverage (read depth) along the reference, searching both
    /// strands as Bowtie 2 and BWA do by default (<c>--nofw/--norc</c> disable one strand).
    /// Equivalent to
    /// <see cref="CalculateCoverage(string, IReadOnlyList{string}, int, bool, bool, int, IReadOnlyList{string}?, int, int, ReadPlacementOptions?)"/> with
    /// <c>includeReverseComplement: true, excludeMultiMapped: false</c> and the default gapped end-to-end placement
    /// (Bowtie 2 defaults; <see cref="ReadPlacementOptions.Ungapped"/> via the long overload restores Hamming placement); pass
    /// <c>includeReverseComplement: false</c> to the five-argument overload for the forward strand only.
    /// </summary>
    /// <param name="reference">Reference sequence; depth is reported per position.</param>
    /// <param name="reads">Reads to map against the reference.</param>
    /// <param name="minOverlap">Minimum matching characters required to place a read (≥ 1).</param>
    /// <returns>Per-base depth array of length <c>reference.Length</c>.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="reference"/> or <paramref name="reads"/> is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="reads"/> contains a null element.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="minOverlap"/> is less than 1.</exception>
    public static int[] CalculateCoverage(string reference, IReadOnlyList<string> reads, int minOverlap = DefaultMinOverlap) =>
        CalculateCoverage(reference, reads, minOverlap, includeReverseComplement: true, excludeMultiMapped: false);

    /// <summary>
    /// Calculates per-base sequencing coverage (read depth) along the reference.
    /// <para>
    /// <b>Placement.</b> By default (<paramref name="placement"/> = null) each read is aligned with Bowtie 2's default gapped
    /// end-to-end model (<see cref="ReadPlacementOptions.EndToEnd"/>: <c>--rdg 5,3 --rfg 5,3 --mp 6,2 --score-min L,-0.6,-0.6</c>,
    /// the same model as <see cref="PlaceReadPairs"/>): the whole read must lie inside the reference, indels are allowed and the
    /// depth is counted over the aligned M columns. With <see cref="ReadPlacementOptions.Ungapped"/> each read is instead aligned ungapped and end-to-end at
    /// the window of minimum Hamming distance, found by the canonical
    /// <see cref="ApproximateMatcher.FindBestMatch(string, string)"/> (case-insensitive, leftmost on
    /// ties). With <paramref name="includeReverseComplement"/> the reverse complement of the read
    /// is also aligned (the reverse/Crick strand; Bowtie 2 and BWA search both strands by default,
    /// <c>--nofw/--norc</c> disable one); on an equal score the forward placement is kept. A read is
    /// placed only when its best placement has at least <paramref name="minOverlap"/> matching
    /// characters (length − Hamming distance); a read longer than the reference cannot align.
    /// Each read is placed at most once (one primary alignment per read, as reported by Bowtie 2
    /// in its default mode).
    /// </para>
    /// <para>
    /// <b>Depth.</b> A read placed at position p with length L increments every reference
    /// position in [p, p + L): per-base depth is the number of reads whose aligned span covers
    /// the position (<c>samtools depth</c>; Metagenomics Wiki, "SAMtools: get breadth of
    /// coverage"; Cook, "Calculate Depth and Breadth of Coverage From a bam File"). Placements
    /// are ungapped, so there are no deletions whose counting would depend on <c>samtools depth -J</c>.
    /// </para>
    /// <para>
    /// <b>Multi-mapping reads.</b> By default a read whose best score is reached at several
    /// loci counts once, at the forward-first, leftmost one (Bowtie 2 / BWA report one of the
    /// equally good hits, chosen pseudo-randomly). With <paramref name="excludeMultiMapped"/> such
    /// reads are skipped: Bowtie 2 assigns MAPQ ≤ 1 when the best and second-best alignment scores
    /// are equal (<c>unique.h</c>, <c>BowtieMapq2</c>), so the filter drops exactly the equal-best reads that
    /// <c>samtools depth -Q 2</c> would drop on Bowtie 2 output (<paramref name="minMapq"/> = 2 additionally drops
    /// unique reads whose MAPQ is 0/1 for a low score). Loci are distinct reference spans, so a
    /// reverse-palindromic read matching both strands at the same position is one locus.
    /// </para>
    /// <para>
    /// <b>Mapping quality (<c>samtools depth -Q</c>).</b> (Ungapped placement only; the default gapped model computes the MAPQ from its own second-best alignment.) With <paramref name="minMapq"/> &gt; 0 the placement
    /// and the MAPQ follow Bowtie 2's end-to-end model (see <see cref="BowtieMapq2"/>): the best placement is the
    /// highest-scoring valid ungapped alignment (forward strand first, leftmost on ties; score = −Σ mismatch penalties,
    /// penalty = 2 + ⌊4·min(Q, 40)/40⌋ with the base Phred quality Q from <paramref name="qualities"/> or the constant
    /// Q40 Bowtie 2 assigns to FASTA reads, 1 for an N on either side; valid iff score ≥ <see cref="BowtieMinScore"/>
    /// and the number of N positions ≤ ⌊0.15·L⌋), the second-best score is that of the best alignment at any other
    /// start, and a read counts only when its <see cref="BowtieMapq2"/> is ≥ <paramref name="minMapq"/> (samtools
    /// <c>depth -Q</c>: MAPQ ≥ INT). Second-best alignments with gaps are not searched (ungapped model).
    /// </para>
    /// <para>
    /// <b>Base quality (<c>samtools depth -q</c>).</b> When <paramref name="qualities"/> is given, a base whose Phred
    /// quality is below <paramref name="minBaseQuality"/> does not contribute (strict &lt;; quality ≥ q is counted).
    /// Qualities are decoded by the canonical Core FASTQ decoder (<see cref="QualitySequence"/>, Q = ord(c) −
    /// <paramref name="phredOffset"/>); for a reverse-strand placement the quality string is reversed, as in SAM.
    /// </para>
    /// </summary>
    /// <param name="reference">Reference sequence; depth is reported per position.</param>
    /// <param name="reads">Reads to map against the reference.</param>
    /// <param name="minOverlap">Minimum matching characters required to place a read (≥ 1).</param>
    /// <param name="includeReverseComplement">Also align each read's reverse complement (both strands).</param>
    /// <param name="excludeMultiMapped">Skip reads whose best score is attained at more than one locus.</param>
    /// <param name="minMapq">Minimum Bowtie 2 <see cref="BowtieMapq2"/> mapping quality of a counted read (samtools depth <c>-Q</c>); 0 = no filter (default).</param>
    /// <param name="qualities">Optional per-read FASTQ quality strings (same count and lengths as <paramref name="reads"/>).</param>
    /// <param name="minBaseQuality">Minimum Phred base quality of a counted base (samtools depth <c>-q</c>); 0 = no filter. Requires <paramref name="qualities"/>.</param>
    /// <param name="phredOffset">ASCII offset of <paramref name="qualities"/>: 33 (Sanger/Illumina 1.8+) or 64; any value in [33, 126].</param>
    /// <param name="placement">Placement model; <c>null</c> (default) = <see cref="ReadPlacementOptions.EndToEnd"/> (Bowtie 2 gapped end-to-end defaults);
    /// <see cref="ReadPlacementOptions.Ungapped"/> = ungapped Hamming placement; <see cref="ReadPlacementOptions.Local"/> = Bowtie 2 <c>--local</c>.</param>
    /// <returns>
    /// An array of length <c>reference.Length</c> whose i-th element is the number of placed reads
    /// covering reference position i. Reads that fail to place contribute nothing.
    /// </returns>
    /// <exception cref="ArgumentNullException"><paramref name="reference"/> or <paramref name="reads"/> is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="reads"/> contains a null element; <paramref name="qualities"/> has a different count, a null element, a length mismatch or an invalid character; <paramref name="minBaseQuality"/> &gt; 0 without <paramref name="qualities"/>.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="minOverlap"/> &lt; 1, <paramref name="minMapq"/> or <paramref name="minBaseQuality"/> &lt; 0, or <paramref name="phredOffset"/> outside [33, 126].</exception>
    public static int[] CalculateCoverage(
        string reference,
        IReadOnlyList<string> reads,
        int minOverlap,
        bool includeReverseComplement,
        bool excludeMultiMapped = false,
        int minMapq = 0,
        IReadOnlyList<string>? qualities = null,
        int minBaseQuality = 0,
        int phredOffset = PhredAsciiOffset,
        ReadPlacementOptions? placement = null) =>
        CalculateCoverageCore(reference, reads, minOverlap, includeReverseComplement, excludeMultiMapped, minMapq,
            qualities, minBaseQuality, phredOffset, placement, useSeedIndex: true);

    /// <summary>
    /// <see cref="CalculateCoverage(string, IReadOnlyList{string}, int, bool, bool, int, IReadOnlyList{string}?, int, int, ReadPlacementOptions?)"/>
    /// with the seed index switched on or off; the exhaustive scan (<paramref name="useSeedIndex"/> = false) is the reference the
    /// differential tests compare the indexed placement with.
    /// </summary>
    internal static int[] CalculateCoverageCore(
        string reference,
        IReadOnlyList<string> reads,
        int minOverlap,
        bool includeReverseComplement,
        bool excludeMultiMapped,
        int minMapq,
        IReadOnlyList<string>? qualities,
        int minBaseQuality,
        int phredOffset,
        ReadPlacementOptions? placement,
        bool useSeedIndex)
    {
        ArgumentNullException.ThrowIfNull(reference);
        ArgumentNullException.ThrowIfNull(reads);
        if (minOverlap < 1)
            throw new ArgumentOutOfRangeException(nameof(minOverlap), minOverlap,
                "At least one matching character is required to place a read.");
        ArgumentOutOfRangeException.ThrowIfNegative(minMapq);
        ArgumentOutOfRangeException.ThrowIfNegative(minBaseQuality);
        if (qualities is null && minBaseQuality > 0)
            throw new ArgumentException("A base-quality filter needs the per-read quality strings.", nameof(qualities));
        if (qualities is not null && qualities.Count != reads.Count)
            throw new ArgumentException(
                $"qualities ({qualities.Count}) must have one string per read ({reads.Count}).", nameof(qualities));
        placement?.Validate(allowUngapped: true);
        // Default placement: Bowtie 2 gapped end-to-end (--rdg 5,3 --rfg 5,3), as PlaceReadPairs; Ungapped = explicit Hamming placement.
        placement ??= ReadPlacementOptions.EndToEnd;
        if (placement.Mode == PlacementMode.Ungapped) placement = null;

        // Difference array: a run [a, b) adds one to depth[a..b); the prefix sum below is the per-base depth.
        var delta = new int[reference.Length + 1];
        var ctx = new PlacementContext(reference, useSeedIndex);

        for (int r = 0; r < reads.Count; r++)
        {
            string read = reads[r]
                ?? throw new ArgumentException("Reads must not contain null elements.", nameof(reads));

            IReadOnlyList<byte>? phred = null;
            if (qualities is not null)
            {
                string quality = qualities[r]
                    ?? throw new ArgumentException("Qualities must not contain null elements.", nameof(qualities));
                phred = new QualitySequence(read, quality, phredOffset).Qualities; // canonical FASTQ decoding + validation
            }

            if (placement is not null)
            {
                if (PlaceReadGapped(ctx, read, phred, minOverlap, includeReverseComplement, excludeMultiMapped, minMapq, placement,
                        out _, out _, readName: Bowtie2ReadName(null, r)) is { } hit)
                    AddGappedDepth(delta, hit, phred, read.Length, minBaseQuality, placement.IncludeDeletions);
                continue;
            }

            if (PlaceRead(ctx, read, phred, minOverlap, includeReverseComplement, excludeMultiMapped, minMapq)
                is not { } ungapped)
                continue;

            int runStart = -1;
            for (int j = 0; j <= read.Length; j++)
            {
                // SAM stores a reverse-strand read reverse-complemented, with its qualities reversed.
                bool counted = j < read.Length
                    && (phred is null || phred[ungapped.Reverse ? read.Length - 1 - j : j] >= minBaseQuality); // samtools depth -q: bases with quality < q are not counted
                if (counted && runStart < 0) runStart = j;
                else if (!counted && runStart >= 0)
                {
                    delta[ungapped.Position + runStart]++;
                    delta[ungapped.Position + j]--;
                    runStart = -1;
                }
            }
        }

        var coverage = new int[reference.Length];
        int running = 0;
        for (int i = 0; i < coverage.Length; i++)
        {
            running += delta[i];
            coverage[i] = running;
        }

        return coverage;
    }

    /// <summary>
    /// Adds the reference columns an alignment contributes to the depth difference array, as <c>samtools depth</c> counts them: M columns
    /// (not those whose base quality is below <paramref name="minBaseQuality"/>), D columns only with <c>-J</c> (they carry the quality of the
    /// read base that follows the deletion, as in htslib's pileup), never I and soft-clipped bases.
    /// </summary>
    private static void AddGappedDepth(
        int[] delta, GappedHit hit, IReadOnlyList<byte>? phred, int readLength, int minBaseQuality, bool includeDeletions)
    {
        int refPos = hit.RefStart, readPos = hit.ReadStart, runStart = -1;
        void Add(int from, int to) { delta[from]++; delta[to]--; }
        foreach (var (op, length) in hit.Ops)
        {
            for (int k = 0; k < length; k++)
            {
                switch (op)
                {
                    case 'M':
                    {
                        bool counted = phred is null || phred[hit.Reverse ? readLength - 1 - readPos : readPos] >= minBaseQuality;
                        if (counted && runStart < 0) runStart = refPos;
                        else if (!counted && runStart >= 0) { Add(runStart, refPos); runStart = -1; }
                        refPos++; readPos++;
                        break;
                    }
                    case 'D':
                    {
                        // htslib gives a deleted column the quality of the read base that follows it (pysam 0.24.1 probe).
                        bool counted = includeDeletions
                            && (phred is null || phred[hit.Reverse ? readLength - 1 - readPos : readPos] >= minBaseQuality);
                        if (counted && runStart < 0) runStart = refPos;
                        else if (!counted && runStart >= 0) { Add(runStart, refPos); runStart = -1; }
                        refPos++;
                        break;
                    }
                    case 'I':
                        readPos++; // consumes the read only; the run of counted columns continues across it
                        break;
                    default: // 'S' soft clip precedes the first aligned base: ReadStart already skips it
                        break;
                }
            }
        }

        if (runStart >= 0) Add(runStart, refPos);
    }

    /// <summary>Bowtie 2 end-to-end scoring defaults (scoring.h / bt2_search.cpp): <c>--mp 6,2</c>, <c>--np 1</c>, <c>--n-ceil L,0,0.15</c>, <c>--score-min L,-0.6,-0.6</c>.</summary>
    private const int BowtieMaxMismatchPenalty = 6, BowtieMinMismatchPenalty = 2, BowtieNPenalty = 1, BowtieConstantQuality = 40;

    /// <summary>
    /// Minimum valid alignment score of Bowtie 2's end-to-end default <c>--score-min L,-0.6,-0.6</c> for a read of
    /// <paramref name="readLength"/> bases: <c>(long)(−0.6f + −0.6f·L)</c> (truncation toward zero, float constants
    /// widened to double as in <c>SimpleFunc::f</c>), e.g. −30 for L = 50.
    /// </summary>
    public static int BowtieMinScore(int readLength) =>
        (int)((double)-0.6f + (double)-0.6f * readLength);

    /// <summary>
    /// Bowtie 2 mapping quality (<c>BowtieMapq2</c>, <c>unique.h</c>; the default <c>--mapq-v 2</c> calculator) of an
    /// unpaired end-to-end alignment from its best score and the best score of any other alignment of the read.
    /// With perfect score 0 and minimum score <see cref="BowtieMinScore"/>: diff = max(1, 0 − minScore),
    /// bestOver = best − minScore; without a second-best alignment MAPQ is 42/40/24/23/8/3/0 for bestOver ≥ 0.8/0.7/
    /// 0.6/0.5/0.4/0.3 of diff (else 0); with one, bestdiff = |best − secondBest| selects a row (≥ 0.9·diff … &gt; 0 …
    /// 0) and bestOver the value within it (e.g. an equal-best tie gives 1 or 0). The thresholds are the C float
    /// literals widened to double (<c>(double)0.8f</c> …), exactly as the C++ source.
    /// </summary>
    /// <param name="bestScore">Score of the reported (best) alignment (≤ 0 in end-to-end mode).</param>
    /// <param name="secondBestScore">Score of the best other alignment, or null if none was found.</param>
    /// <param name="readLength">Read length (sets the minimum valid score).</param>
    /// <returns>MAPQ in 0…42.</returns>
    public static int BowtieMapq2(int bestScore, int? secondBestScore, int readLength)
    {
        long scMin = BowtieMinScore(readLength);
        return BowtieMapq2EndToEnd(bestScore, secondBestScore, scMin, Math.Max(1L, 0L - scMin));
    }

    /// <summary>The end-to-end (<c>sc_.monotone</c>) table of <c>unique.h</c> for a minimum score and score range diff = max(1, perfect − minimum).</summary>
    private static int BowtieMapq2EndToEnd(int bestScore, int? secondBestScore, long scMin, long diff)
    {
        long bestOver = bestScore - scMin;

        bool AtLeast(double fraction) => bestOver >= diff * fraction;

        if (secondBestScore is not { } second)
        {
            if (AtLeast(0.8f)) return 42;
            if (AtLeast(0.7f)) return 40;
            if (AtLeast(0.6f)) return 24;
            if (AtLeast(0.5f)) return 23;
            if (AtLeast(0.4f)) return 8;
            if (AtLeast(0.3f)) return 3;
            return 0;
        }

        long bestDiff = Math.Abs(Math.Abs((long)bestScore) - Math.Abs((long)second));
        foreach (var row in BowtieMapqTiedRows)
        {
            // Rows are ordered by decreasing bestdiff threshold; the null-fraction row is bestdiff == 0.
            bool rowApplies = row.BestDiffFraction is { } fraction ? bestDiff >= diff * fraction : bestDiff == 0;
            if (!rowApplies) continue;
            if (row.Perfect is { } perfect && bestOver == diff) return perfect;
            if (bestOver >= diff * row.HighFraction) return row.High;
            if (bestOver >= diff * row.MidFraction) return row.Mid;
            return row.Low;
        }

        return 0; // unreachable: the bestdiff == 0 row matches any remaining value
    }

    /// <summary>One row of the BowtieMapq2 "has a second-best alignment" table (unique.h): bestdiff ≥ BestDiffFraction·diff
    /// (> 0 for the penultimate row, == 0 for the last, <c>null</c> fraction), the value when bestOver == diff (Perfect) and
    /// the three bestOver tiers (≥ HighFraction → High, ≥ MidFraction → Mid, else Low). Fractions are the C float literals widened to double.</summary>
    private readonly record struct MapqRow(double? BestDiffFraction, int? Perfect, double HighFraction, int High, double MidFraction, int Mid, int Low);

    private const double NoFraction = double.NegativeInfinity; // "≥ −∞": the tier always holds (flat rows)

    private static readonly MapqRow[] BowtieMapqTiedRows =
    [
        new(0.9f, 39, NoFraction, 33, NoFraction, 33, 33),
        new(0.8f, 38, NoFraction, 27, NoFraction, 27, 27),
        new(0.7f, 37, NoFraction, 26, NoFraction, 26, 26),
        new(0.6f, 36, NoFraction, 22, NoFraction, 22, 22),
        new(0.5f, 35, 0.84f, 25, 0.68f, 16, 5),
        new(0.4f, 34, 0.84f, 21, 0.68f, 14, 4),
        new(0.3f, 32, 0.88f, 18, 0.67f, 15, 3),
        new(0.2f, 31, 0.88f, 17, 0.67f, 11, 0),
        new(0.1f, 30, 0.88f, 12, 0.67f, 7, 0),
        new(double.Epsilon, null, 0.67f, 6, NoFraction, 2, 2),   // bestdiff > 0 (any positive integer ≥ 1 ≥ ε·diff)
        new(null, null, 0.67f, 1, NoFraction, 0, 0),            // bestdiff == 0
    ];

    /// <summary>Bowtie 2 mismatch penalty for a read base of Phred quality <paramref name="quality"/> (<c>--mp MX,MN</c>, <c>scoring.h initPens</c>: MN + (int)(min(Q,40)/40f · (MX − MN)), float arithmetic).</summary>
    private static int BowtieMismatchPenalty(int quality) =>
        BowtieMismatchPenalty(quality, BowtieMaxMismatchPenalty, BowtieMinMismatchPenalty);

    private static int BowtieMismatchPenalty(int quality, int maxPenalty, int minPenalty)
    {
        float fraction = Math.Min(quality, BowtieConstantQuality) / 40.0f;
        return minPenalty + (int)(fraction * (maxPenalty - minPenalty));
    }

    private readonly record struct Placement(int Position, bool Reverse);

    /// <summary>
    /// The read's primary end-to-end ungapped placement, or null when it does not place (fewer than
    /// <paramref name="minOverlap"/> matches, multi-mapped and excluded, or MAPQ below <paramref name="minMapq"/>).
    /// </summary>
    private static Placement? PlaceRead(
        PlacementContext ctx, string read, IReadOnlyList<byte>? phred, int minOverlap, bool bothStrands,
        bool excludeMultiMapped, int minMapq)
    {
        if (minMapq > 0)
            return PlaceReadByBowtieScore(ctx, read, phred, minOverlap, bothStrands, excludeMultiMapped, minMapq);

        return PlaceReadByHamming(ctx, read, minOverlap, bothStrands, excludeMultiMapped);
    }

    /// <summary>Minimum-Hamming placement (legacy, <c>minMapq == 0</c>): the canonical matcher's exhaustive scan, or the seed-index candidates (identical result).</summary>
    private static Placement? PlaceReadByHamming(
        PlacementContext ctx, string read, int minOverlap, bool bothStrands, bool excludeMultiMapped)
    {
        string reference = ctx.Reference;
        if (reference.Length == 0 || read.Length == 0 || read.Length > reference.Length)
            return null; // empty read / reference, or read longer than reference
        if (read.Length < minOverlap) return null; // even a perfect placement has fewer than minOverlap matches

        string? reverse = bothStrands ? ReverseComplement(read) : null;
        if (TryPlaceByHammingIndex(ctx, read, reverse, minOverlap, excludeMultiMapped) is { } indexed)
            return indexed.Placement;

        var forward = ApproximateMatcher.FindBestMatch(reference, read)!.Value;
        var best = forward;
        bool onReverse = false;
        if (reverse is not null)
        {
            var rc = ApproximateMatcher.FindBestMatch(reference, reverse)!.Value;
            if (rc.Distance < forward.Distance) { best = rc; onReverse = true; } // equal score → keep forward strand
        }

        if (read.Length - best.Distance < minOverlap) return null;

        if (excludeMultiMapped)
        {
            var loci = new HashSet<int>();
            foreach (var hit in ApproximateMatcher.FindWithMismatches(reference, read, best.Distance))
                loci.Add(hit.Position);
            if (reverse is not null)
            {
                foreach (var hit in ApproximateMatcher.FindWithMismatches(reference, reverse, best.Distance))
                    loci.Add(hit.Position);
            }

            if (loci.Count > 1) return null;
        }

        return new Placement(best.Position, onReverse);
    }

    /// <summary>
    /// Seed-index version of <see cref="PlaceReadByHamming"/>. A placement needs at most <c>L − minOverlap</c> mismatches, so one of
    /// <c>L − minOverlap + 1</c> disjoint read segments matches exactly (pigeonhole); only windows containing such a segment are scored, and the
    /// minimum / leftmost / forward-first / locus rules are applied to them. Returns a wrapped null when the read does not place, and null (not
    /// handled) when the index is not applicable (seed too short, IUPAC codes in the read).
    /// </summary>
    private static (Placement? Placement, bool Handled)? TryPlaceByHammingIndex(
        PlacementContext ctx, string read, string? reverse, int minOverlap, bool excludeMultiMapped)
    {
        int length = read.Length, maxDistance = length - minOverlap;
        string fwdUpper = SequenceExtensions.ToUpperAscii(read);
        string? rcUpper = reverse is null ? null : SequenceExtensions.ToUpperAscii(reverse);
        if (!fwdUpper.All(IsUnambiguousBase)) return null;

        int[]? fwdDiagonals = ctx.SeedDiagonals(fwdUpper, _ => maxDistance);
        int[]? rcDiagonals = rcUpper is null ? [] : ctx.SeedDiagonals(rcUpper, _ => maxDistance);
        if (fwdDiagonals is null || rcDiagonals is null) return null;
        Interlocked.Increment(ref _seedIndexedPlacements);

        int last = ctx.Upper.Length - length;
        List<(int Distance, int Position)> Hits(string strand, int[] diagonals, int limit)
        {
            var hits = new List<(int, int)>();
            foreach (int p in diagonals)
            {
                if (p < 0 || p > last) continue;
                int d = ctx.Upper.AsSpan(p, length).HammingDistance(strand.AsSpan());
                if (d <= limit) hits.Add((d, p));
            }

            return hits;
        }

        var f = Hits(fwdUpper, fwdDiagonals, maxDistance);
        var rc = rcUpper is null ? [] : Hits(rcUpper, rcDiagonals, maxDistance);
        (int Distance, int Position) bestF = f.Count == 0 ? (int.MaxValue, -1) : f.MinBy(h => (h.Distance, h.Position));
        (int Distance, int Position) bestR = rc.Count == 0 ? (int.MaxValue, -1) : rc.MinBy(h => (h.Distance, h.Position));
        bool onReverse = bestR.Distance < bestF.Distance; // equal score → keep forward strand
        var best = onReverse ? bestR : bestF;
        if (best.Distance > maxDistance) return (null, true);

        if (excludeMultiMapped)
        {
            var loci = new HashSet<int>();
            foreach (var h in f) if (h.Distance <= best.Distance) loci.Add(h.Position);
            foreach (var h in rc) if (h.Distance <= best.Distance) loci.Add(h.Position);
            if (loci.Count > 1) return (null, true);
        }

        return (new Placement(best.Position, onReverse), true);
    }

    /// <summary>
    /// Placement under Bowtie 2's end-to-end score model (see <see cref="CalculateCoverage(string, IReadOnlyList{string}, int, bool, bool, int, IReadOnlyList{string}?, int, int, ReadPlacementOptions?)"/>)
    /// with the MAPQ filter applied: best = highest valid score (forward strand first, leftmost on ties), second
    /// best = best valid score at any other start. Valid windows are searched through the seed index when the score budget allows
    /// (see <see cref="PlacementContext.SeedDiagonals"/>), otherwise in every window.
    /// </summary>
    private static Placement? PlaceReadByBowtieScore(
        PlacementContext ctx, string read, IReadOnlyList<byte>? phred, int minOverlap, bool bothStrands,
        bool excludeMultiMapped, int minMapq)
    {
        int length = read.Length;
        string refUpper = ctx.Upper;
        if (length == 0 || length > refUpper.Length) return null;

        string fwd = SequenceExtensions.ToUpperAscii(read);
        var penalty = new int[length];
        for (int i = 0; i < length; i++)
            penalty[i] = BowtieMismatchPenalty(phred is null ? BowtieConstantQuality : phred[i]);
        var strands = new List<(bool Reverse, string Bases, int[] Penalty)> { (false, fwd, penalty) };
        if (bothStrands)
            strands.Add((true, ReverseComplement(fwd), penalty.Reverse().ToArray()));

        int minScore = BowtieMinScore(length);
        int nCeil = (int)((double)0.15f * length);
        int readNs = fwd.Count(c => !IsUnambiguousBase(c));
        long mismatchCost = penalty.Min();
        int nBudget = ctx.RefHasNonAcgt ? nCeil : Math.Min(nCeil, readNs);
        long budget = -(long)minScore;
        int bestScore = int.MinValue, bestPos = -1, bestMatches = 0;
        bool bestReverse = false;
        var locusScore = new Dictionary<int, int>(); // best valid score per start (both strands pooled)
        bool seeded = false;

        foreach (var (reverse, bases, pen) in strands)
        {
            int[]? diagonals = ctx.SeedDiagonals(bases, k => ctx.MaxBroken(budget, k, mismatchCost, BowtieNPenalty, nBudget, long.MaxValue, long.MaxValue, 1));
            IEnumerable<int> starts = Enumerable.Range(0, refUpper.Length - length + 1);
            if (diagonals is not null)
            {
                seeded = true;
                starts = diagonals.Where(d => d >= 0 && d + length <= refUpper.Length); // sorted, distinct
            }

            foreach (int p in starts)
            {
                int score = 0, ns = 0, matches = 0;
                for (int j = 0; j < length; j++)
                {
                    char c = bases[j], r = refUpper[p + j];
                    if (!IsUnambiguousBase(c) || !IsUnambiguousBase(r)) { score -= BowtieNPenalty; ns++; }
                    else if (c == r) matches++;
                    else score -= pen[j];
                }

                if (score < minScore || ns > nCeil) continue; // not a valid Bowtie 2 alignment
                if (!locusScore.TryGetValue(p, out int seen) || score > seen) locusScore[p] = score;
                if (score > bestScore) { bestScore = score; bestPos = p; bestReverse = reverse; bestMatches = matches; }
            }
        }

        if (seeded) Interlocked.Increment(ref _seedIndexedPlacements);
        if (bestPos < 0 || bestMatches < minOverlap) return null;

        int? secondBest = null;
        foreach (var (pos, score) in locusScore)
        {
            if (pos != bestPos && (secondBest is null || score > secondBest)) secondBest = score;
        }

        if (excludeMultiMapped && secondBest == bestScore) return null;
        if (BowtieMapq2(bestScore, secondBest, length) < minMapq) return null;
        return new Placement(bestPos, bestReverse);
    }

    private static bool IsUnambiguousBase(char c) => c is 'A' or 'C' or 'G' or 'T';

    // Default plurality cut-off of ComputeConsensus: Biopython's dumb_consensus default threshold = 0.7
    // (Bio/Align/AlignInfo.py, `def dumb_consensus(self, threshold=0.7, ambiguous="X", require_multiple=False)`).
    // EMBOSS cons' plurality default is a simple majority; the OLC layout consensus keeps that explicit
    // majority vote (OlcConsensusThreshold) — it is the assembler's own choice, not the dumb_consensus default.
    private const double DefaultConsensusThreshold = 0.7;

    // Simple-majority threshold used by the OLC contig consensus (see AssembleOLC / GappedLayoutConsensus).
    private const double OlcConsensusThreshold = 0.5;

    // Default "no consensus" symbol. Biopython's dumb_consensus default is 'X' (protein); EMBOSS
    // cons writes 'N' for a nucleotide alignment (embConsCalc / ajSeqsetIsNuc), the IUPAC
    // "any base" code (NC-IUB 1984).
    private const char DefaultAmbiguousSymbol = 'N';

    // Gap symbols excluded from the per-column tally per Biopython dumb_consensus
    // (residue counted only when it is neither '-' nor '.').
    private const char GapDash = '-';
    private const char GapDot = '.';

    /// <summary>
    /// Computes the consensus sequence from a set of aligned reads using the column-wise
    /// majority/threshold rule of Biopython's <c>dumb_consensus</c>, with residues compared
    /// case-insensitively (upper-case output). Equivalent to
    /// <see cref="ComputeConsensus(IReadOnlyList{string}, double, char, bool, bool)"/> with
    /// <c>requireMultiple: false, ignoreCase: true</c>; see that overload for the rule.
    /// </summary>
    /// <param name="alignedReads">Pre-aligned reads (equal columns; ragged lengths allowed).</param>
    /// <param name="threshold">
    /// Minimum frequency (max count / non-gap count in the column) required to commit a residue.
    /// Default 0.7 = Biopython's <c>dumb_consensus</c> default; pass 0.5 for a simple majority (EMBOSS cons plurality; the OLC layout consensus).
    /// </param>
    /// <param name="ambiguous">Symbol emitted when a column has no committed residue.</param>
    /// <returns>The consensus string, length equal to the longest read.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="alignedReads"/> is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="alignedReads"/> contains a null read.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="threshold"/> is NaN.</exception>
    public static string ComputeConsensus(
        IReadOnlyList<string> alignedReads,
        double threshold = DefaultConsensusThreshold,
        char ambiguous = DefaultAmbiguousSymbol)
        => ComputeConsensus(alignedReads, threshold, ambiguous, requireMultiple: false, ignoreCase: true);

    /// <summary>
    /// Canonical column-wise consensus of an alignment — Biopython
    /// <c>Bio.Align.AlignInfo.SummaryInfo.dumb_consensus(threshold, ambiguous, require_multiple)</c>.
    /// For each column the residues other than the gaps <c>-</c> and <c>.</c> are tallied
    /// (every other character, including <c>N</c>/<c>X</c>, is a residue); a residue is emitted only
    /// when it alone holds the maximum count AND that count divided by the number of non-gap
    /// residues is ≥ <paramref name="threshold"/>. Ties for the maximum, sub-threshold majorities,
    /// all-gap columns, and — when <paramref name="requireMultiple"/> is set — columns with exactly
    /// one non-gap residue emit <paramref name="ambiguous"/>.
    /// </summary>
    /// <remarks>
    /// <para>Reference: Biopython <c>dumb_consensus</c> (1.79–1.85; deprecated in 1.82, removed in
    /// 1.86), Bio/Align/AlignInfo.py — decision rule, gap skipping, tie → ambiguous,
    /// <c>require_multiple</c>, consensus over the full alignment length. Cross-checked against the
    /// Biopython 1.85 function itself (docs/Evidence/ASSEMBLY-CONSENSUS-001-Evidence.md).</para>
    /// <para>Ragged rows: a read shorter than the longest read contributes nothing past its end,
    /// i.e. it is treated as padded with trailing gaps (EMBOSS <c>cons</c> <c>ajSeqsetFill</c>;
    /// Biopython's <c>IndexError → continue</c>), which is how an assembly layout with leading
    /// <c>-</c> padding is resolved.</para>
    /// <para>Case: Biopython compares characters exactly (<paramref name="ignoreCase"/> = false);
    /// with <paramref name="ignoreCase"/> = true residues are upper-cased first, as the EMBOSS
    /// sequence reader does before <c>cons</c>, so soft-masked (lower-case) read bases vote with
    /// their upper-case counterparts.</para>
    /// <para>Thresholds are not range-checked (Biopython accepts any value: ≤ 0 commits every unique
    /// maximum, &gt; 1 commits nothing); only NaN is rejected. An IUPAC-degenerate consensus
    /// (Cavener 1987 / Biopython <c>degenerate_consensus</c>) and the EMBOSS <c>cons</c> matrix
    /// consensus are <c>MotifFinder.GenerateCavenerConsensus</c> and
    /// <c>MotifFinder.GenerateEmbossConsensus</c> (Analysis project).</para>
    /// </remarks>
    /// <param name="alignedReads">Pre-aligned reads (equal columns; ragged lengths allowed).</param>
    /// <param name="threshold">Required fraction of the column's non-gap residues (Biopython default 0.7).</param>
    /// <param name="ambiguous">Symbol for columns without consensus (Biopython default <c>X</c>).</param>
    /// <param name="requireMultiple">
    /// Biopython <c>require_multiple</c>: a column supported by a single non-gap residue gives
    /// <paramref name="ambiguous"/>.
    /// </param>
    /// <param name="ignoreCase">Upper-case residues before tallying (true) or compare exactly as Biopython (false).</param>
    /// <returns>The consensus string, length equal to the longest read; "" for no reads.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="alignedReads"/> is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="alignedReads"/> contains a null read.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="threshold"/> is NaN.</exception>
    public static string ComputeConsensus(
        IReadOnlyList<string> alignedReads,
        double threshold,
        char ambiguous,
        bool requireMultiple,
        bool ignoreCase = true)
    {
        ArgumentNullException.ThrowIfNull(alignedReads);
        if (double.IsNaN(threshold))
            throw new ArgumentOutOfRangeException(nameof(threshold), "Threshold cannot be NaN.");

        // Consensus spans the full alignment length = the longest read (Biopython: con_len).
        int length = 0;
        for (int i = 0; i < alignedReads.Count; i++)
        {
            string read = alignedReads[i]
                ?? throw new ArgumentException($"alignedReads[{i}] is null.", nameof(alignedReads));
            if (read.Length > length) length = read.Length;
        }

        var sb = new StringBuilder(length);
        var counts = new Dictionary<char, int>();

        for (int pos = 0; pos < length; pos++)
        {
            counts.Clear();
            int numAtoms = 0; // non-gap residues contributing to this column (Biopython: num_atoms)

            foreach (string read in alignedReads)
            {
                if (pos >= read.Length) continue;

                char c = ignoreCase ? SequenceCase.ToUpperAscii(read[pos]) : read[pos];
                if (c == GapDash || c == GapDot) continue;

                counts[c] = counts.GetValueOrDefault(c, 0) + 1;
                numAtoms++;
            }

            // Residue(s) with the maximum count (Biopython: max_atoms / max_size).
            int maxSize = 0;
            int maxCount = 0; // how many residues share the maximum (>1 means a tie)
            char maxResidue = ambiguous;

            foreach (KeyValuePair<char, int> kvp in counts)
            {
                if (kvp.Value > maxSize)
                {
                    maxSize = kvp.Value;
                    maxCount = 1;
                    maxResidue = kvp.Key;
                }
                else if (kvp.Value == maxSize)
                {
                    maxCount++;
                }
            }

            // Biopython: require_multiple and num_atoms == 1 → ambiguous; elif len(max_atoms) == 1
            // and max_size / num_atoms >= threshold → residue; else ambiguous. maxCount == 1 implies
            // numAtoms > 0, so an all-gap column never divides by zero.
            bool committed = !(requireMultiple && numAtoms == 1)
                             && maxCount == 1
                             && (double)maxSize / numAtoms >= threshold;

            sb.Append(committed ? maxResidue : ambiguous);
        }

        return sb.ToString();
    }

    // Sanger/Phred+33 ASCII offset (Cock et al. 2010, NAR 38(6):1767–1771); BWA bwa_trim_read
    // decodes as (qual - 33) and cutadapt's --quality-base defaults to 33.
    private const int PhredAsciiOffset = 33;

    /// <summary>
    /// BWA <c>BWA_MIN_RDLEN</c> (<c>bwtaln.h</c>: <c>#define BWA_MIN_RDLEN 35 // for read trimming</c>): the
    /// scan of <c>bwa_trim_read</c> stops at this index, so BWA never trims a read below 35 bases. Pass it as
    /// <c>bwaMinLength</c> of <see cref="QualityTrimReads(IReadOnlyList{ValueTuple{string, string}}, int, int, int, int, int)"/>
    /// to reproduce <c>bwa aln -q</c>.
    /// </summary>
    public const int BwaMinReadLength = 35;

    /// <summary>
    /// Quality-trims the 3' end of reads with the BWA / cutadapt running-sum algorithm (a single
    /// cutadapt <c>-q C</c> = <c>-q 0,C</c>; BWA <c>aln -q C</c>), then drops reads shorter than
    /// <paramref name="minLength"/>.
    /// </summary>
    /// <remarks>
    /// Equivalent to <see cref="QualityTrimReads(IReadOnlyList{ValueTuple{string, string}}, int, int, int, int)"/>
    /// with <c>cutoffFront = 0, cutoffBack = minQuality</c> and Phred+33 qualities: cutadapt's
    /// <c>-q [5'CUTOFF,]3'CUTOFF</c> documentation says "If only one cutoff is given, it is used for
    /// the 3' end only", and BWA <c>bwa_trim_read</c> trims the 3' end only. Pass both cutoffs to the
    /// five-argument overload (e.g. <c>cutoffFront: C, cutoffBack: C</c> = cutadapt <c>-q C,C</c>)
    /// to trim both ends.
    /// A cutoff &lt; 1 disables trimming (BWA <c>trim_qual &lt; 1</c> guard; in cutadapt's loop the
    /// first step already makes the sum negative, so nothing is cut).
    /// <para>BWA's 35-base floor (<c>BWA_MIN_RDLEN</c>) is opt-in through the five-/six-argument overload
    /// (<c>bwaMinLength: <see cref="BwaMinReadLength"/></c>).</para>
    /// </remarks>
    /// <param name="reads">Reads as (sequence, Phred+33 quality string) pairs; the two strings must be equal length per read.</param>
    /// <param name="minQuality">Quality cutoff subtracted from each Phred score at the 3' end. Values &lt; 1 disable trimming;
    /// default 0 = off, as cutadapt's <c>-q</c> (<c>cli.py</c>: <c>"-q", "--quality-cutoff", default=None</c>) — the former 20 was unsourced.</param>
    /// <param name="minLength">Reads whose trimmed length is below this are dropped (cutadapt <c>-m</c>, default none = 0:
    /// <c>"-m", "--minimum-length", default=None</c>; the former 50 was unsourced).</param>
    /// <returns>The surviving trimmed sequences, in input order.</returns>
    /// <exception cref="ArgumentNullException">Thrown when <paramref name="reads"/> or a read's sequence/quality is null.</exception>
    /// <exception cref="ArgumentException">Thrown when a quality string's length differs from its sequence, or a quality
    /// character is outside the Phred+33 range ['!', '~'].</exception>
    public static IReadOnlyList<string> QualityTrimReads(
        IReadOnlyList<(string sequence, string quality)> reads,
        int minQuality = 0,
        int minLength = 0)
        => QualityTrimReads(reads, 0, minQuality, minLength, PhredAsciiOffset);

    /// <summary>
    /// Quality-trims reads with cutadapt's <c>quality_trim_index</c> (the BWA <c>bwa_trim_read</c>
    /// running sum) using separate 5' and 3' cutoffs and a configurable Phred ASCII offset
    /// (cutadapt <c>-q CUTOFF_FRONT,CUTOFF_BACK --quality-base N -m minLength</c>).
    /// </summary>
    /// <remarks>
    /// Qualities are decoded by the canonical Core FASTQ decoder (<see cref="QualitySequence"/>: Q = ord(c) − offset,
    /// length must match the sequence, characters in [offset, '~']). Each read is then cut with
    /// <see cref="QualityTrimIndex"/>; the returned substring keeps the input's letter case.
    /// <para>With <paramref name="bwaMinLength"/> = <see cref="BwaMinReadLength"/> (35) the 3' scan is BWA's
    /// <c>bwa_trim_read</c> exactly: <c>for (l = len − 1; l ≥ BWA_MIN_RDLEN; −−l)</c>, so the first 35 bases
    /// are never examined and a read keeps at least min(35, length) bases (a read of at most 35 bases is
    /// returned whole by the 3' pass). The default 0 is cutadapt's unrestricted scan.</para>
    /// </remarks>
    /// <param name="reads">Reads as (sequence, quality string) pairs of equal length.</param>
    /// <param name="cutoffFront">5' cutoff; values &lt; 1 leave the 5' end untrimmed (cutadapt default 0).</param>
    /// <param name="cutoffBack">3' cutoff; values &lt; 1 leave the 3' end untrimmed.</param>
    /// <param name="minLength">Reads whose trimmed length is below this are dropped (cutadapt <c>-m</c>: <c>len &lt; m</c>).</param>
    /// <param name="phredOffset">ASCII offset of the quality encoding: 33 (Sanger/Illumina 1.8+) or 64 (Illumina 1.3–1.7); any value in [33, 126] is accepted as by cutadapt <c>--quality-base</c>.</param>
    /// <param name="bwaMinLength">BWA <c>BWA_MIN_RDLEN</c> floor of the 3' scan (see <see cref="QualityTrimIndex"/>); 0 = none, 35 = BWA.</param>
    /// <returns>The surviving trimmed sequences, in input order.</returns>
    /// <exception cref="ArgumentNullException">Thrown when <paramref name="reads"/> or a read's sequence/quality is null.</exception>
    /// <exception cref="ArgumentException">Thrown on a sequence/quality length mismatch or a quality character outside [<paramref name="phredOffset"/>, '~'].</exception>
    /// <exception cref="ArgumentOutOfRangeException">Thrown when <paramref name="phredOffset"/> is outside [33, 126].</exception>
    public static IReadOnlyList<string> QualityTrimReads(
        IReadOnlyList<(string sequence, string quality)> reads,
        int cutoffFront,
        int cutoffBack,
        int minLength,
        int phredOffset = PhredAsciiOffset,
        int bwaMinLength = 0)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentOutOfRangeException.ThrowIfNegative(bwaMinLength);

        var trimmed = new List<string>(reads.Count);

        foreach (var (sequence, quality) in reads)
        {
            // Canonical FASTQ decoding + validation (length match, characters in [offset, 126]).
            var decoded = new QualitySequence(sequence, quality, phredOffset);
            var (start, stop) = QualityTrimIndex(decoded.Qualities, cutoffFront, cutoffBack, bwaMinLength);

            if (stop - start >= minLength)
            {
                trimmed.Add(sequence.Substring(start, stop - start));
            }
        }

        return trimmed;
    }

    /// <summary>
    /// Finds the good-quality segment of a read: a port of cutadapt <c>qualtrim.quality_trim_index</c>
    /// (the BWA <c>bwa_trim_read</c> running sum, applied to each end).
    /// </summary>
    /// <remarks>
    /// 5' end: accumulate <c>s += cutoffFront − q[i]</c> from the start, stop as soon as <c>s &lt; 0</c>, and set
    /// <c>start = i + 1</c> at each new strict maximum of <c>s</c>. 3' end: the same from the end with
    /// <c>cutoffBack</c>, setting <c>stop = i</c>. Both passes run over the full read; if <c>start ≥ stop</c> the
    /// segment is empty and <c>(0, 0)</c> is returned. Equivalent to cutting at the minimum of the partial sums of
    /// <c>(q − cutoff)</c>, up to the early break that lets good bases among bad ones survive.
    /// A cutoff &lt; 1 makes the first step negative (q ≥ 0), so that end is not trimmed.
    /// <para>With <paramref name="bwaMinLength"/> = L &gt; 0 the 3' scan runs only over <c>i ≥ L</c> (BWA
    /// <c>bwa_trim_read</c>: <c>for (l = len − 1; l ≥ BWA_MIN_RDLEN; −−l)</c>, <c>BWA_MIN_RDLEN</c> = 35), so
    /// <c>stop ≥ min(L, n)</c> whenever the 5' end does not cut deeper.</para>
    /// Sources: cutadapt v5.2 <c>src/cutadapt/qualtrim.pyx</c>; BWA <c>bwaseqio.c</c> / <c>bwtaln.h</c> (35-base floor, opt-in).
    /// </remarks>
    /// <param name="phredScores">Decoded Phred scores (e.g. <see cref="QualitySequence.Qualities"/>).</param>
    /// <param name="cutoffFront">5' cutoff.</param>
    /// <param name="cutoffBack">3' cutoff.</param>
    /// <param name="bwaMinLength">Lowest 3'-scan index (BWA <c>BWA_MIN_RDLEN</c>); 0 = scan the whole read.</param>
    /// <returns>Half-open interval [Start, Stop) of the bases to keep; (0, 0) when nothing survives.</returns>
    /// <exception cref="ArgumentNullException">Thrown when <paramref name="phredScores"/> is null.</exception>
    public static (int Start, int Stop) QualityTrimIndex(
        IReadOnlyList<byte> phredScores, int cutoffFront, int cutoffBack, int bwaMinLength = 0)
    {
        ArgumentNullException.ThrowIfNull(phredScores);
        ArgumentOutOfRangeException.ThrowIfNegative(bwaMinLength);

        int n = phredScores.Count;
        int start = 0;
        int stop = n;

        // 5' end (cutadapt: s += cutoff_front - q; break if s < 0; start = i + 1 at a new maximum).
        long s = 0;
        long max = 0;
        for (int i = 0; i < n; i++)
        {
            s += (long)cutoffFront - phredScores[i];
            if (s < 0)
                break;
            if (s > max)
            {
                max = s;
                start = i + 1;
            }
        }

        // 3' end (same with cutoff_back, scanning from the end; stop = i at a new maximum).
        s = 0;
        max = 0;
        for (int i = n - 1; i >= bwaMinLength; i--)
        {
            s += (long)cutoffBack - phredScores[i];
            if (s < 0)
                break;
            if (s > max)
            {
                max = s;
                stop = i;
            }
        }

        return start >= stop ? (0, 0) : (start, stop);
    }

    /// <summary>
    /// A trimmed read: the surviving bases and the surviving Phred+offset quality characters, trimmed identically
    /// (same start/stop), so <c>Sequence.Length == Quality.Length</c>.
    /// </summary>
    /// <param name="Sequence">Trimmed bases (input letter case kept).</param>
    /// <param name="Quality">Trimmed quality string in the input's ASCII encoding.</param>
    public readonly record struct TrimmedRead(string Sequence, string Quality);

    /// <summary>
    /// Opt-in read-trimming pipeline of <see cref="TrimReads"/>, in cutadapt's modifier order
    /// (<c>cli.py</c>: <c>--nextseq-trim</c>, then <c>-q</c>, then <c>--poly-a</c>, then <c>-m</c>).
    /// All members default to "off"/cutadapt defaults, so a default-constructed record with only
    /// <see cref="CutoffBack"/> set is cutadapt <c>-q 0,CUTOFF_BACK</c>.
    /// </summary>
    public sealed record ReadTrimOptions
    {
        /// <summary>5' quality cutoff (cutadapt <c>-q CUTOFF_FRONT,…</c>); values &lt; 1 leave the 5' end untrimmed.</summary>
        public int CutoffFront { get; init; }

        /// <summary>3' quality cutoff (cutadapt <c>-q …,CUTOFF_BACK</c>); values &lt; 1 leave the 3' end untrimmed.</summary>
        public int CutoffBack { get; init; }

        /// <summary>Reads shorter than this after all trimming are dropped (cutadapt <c>-m</c>).</summary>
        public int MinLength { get; init; }

        /// <summary>Quality ASCII offset (cutadapt <c>--quality-base</c>), any value in [33, 126].</summary>
        public int PhredOffset { get; init; } = PhredAsciiOffset;

        /// <summary>BWA <c>BWA_MIN_RDLEN</c> floor of the 3' quality scan (0 = cutadapt, 35 = BWA).</summary>
        public int BwaMinLength { get; init; }

        /// <summary>
        /// cutadapt <c>--nextseq-trim=CUTOFF</c>: NextSeq two-colour 3' trimming that counts G bases as
        /// quality <c>CUTOFF − 1</c> (see <see cref="NextSeqTrimIndex"/>), applied before the quality trim.
        /// <c>null</c> = off.
        /// </summary>
        public int? NextSeqCutoff { get; init; }

        /// <summary>cutadapt <c>--poly-a</c>: trim a poly-A tail (see <see cref="PolyATrimIndex"/>).</summary>
        public bool TrimPolyATail { get; init; }

        /// <summary>
        /// Trim a poly-T head (<c>poly_a_trim_index(revcomp=True)</c>; what cutadapt <c>--poly-a</c> applies to read 2
        /// of a pair), after the poly-A tail step.
        /// </summary>
        public bool TrimPolyTHead { get; init; }
    }

    /// <summary>
    /// Port of cutadapt <c>qualtrim.nextseq_trim_index</c> (<c>--nextseq-trim=CUTOFF</c>): the 3'-end running-sum
    /// quality trim of <see cref="QualityTrimIndex"/> for NextSeq/NovaSeq two-colour chemistry, in which a dark
    /// cycle (no colour) is called <c>G</c> with a high quality, so a run of high-quality G bases appears at the end
    /// when sequencing falls off the fragment. Every <c>G</c> base is counted as quality <c>cutoff − 1</c>.
    /// </summary>
    /// <remarks>
    /// <c>s += cutoff − q[i]</c> from the 3' end, stop when <c>s &lt; 0</c>, the cut index is <c>i</c> at each new strict
    /// maximum of <c>s</c> (initially the read length). The comparison with <c>G</c> is cutadapt's: ordinal, upper-case
    /// only (<c>bases[i] == 'G'</c>); a lower-case <c>g</c> keeps its quality. Source: cutadapt v5.2
    /// <c>src/cutadapt/qualtrim.pyx</c> (read); oracle <c>tools/review/oracles/B10/trim_nextseq_polya_oracle.py</c>.
    /// </remarks>
    /// <param name="sequence">Read bases.</param>
    /// <param name="phredScores">Decoded Phred scores, one per base.</param>
    /// <param name="cutoff">3' cutoff (cutadapt <c>--nextseq-trim</c>).</param>
    /// <returns>The stop index: bases <c>[0, stop)</c> are kept.</returns>
    /// <exception cref="ArgumentNullException">Thrown when an argument is null.</exception>
    /// <exception cref="ArgumentException">Thrown when the lengths differ.</exception>
    public static int NextSeqTrimIndex(string sequence, IReadOnlyList<byte> phredScores, int cutoff)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        ArgumentNullException.ThrowIfNull(phredScores);
        if (sequence.Length != phredScores.Count)
            throw new ArgumentException("Sequence and quality lengths must match.", nameof(phredScores));

        long s = 0;
        long max = 0;
        int maxIndex = sequence.Length;
        for (int i = sequence.Length - 1; i >= 0; i--)
        {
            long q = sequence[i] == 'G' ? (long)cutoff - 1 : phredScores[i];
            s += cutoff - q;
            if (s < 0)
                break;
            if (s > max)
            {
                max = s;
                maxIndex = i;
            }
        }

        return maxIndex;
    }

    // cutadapt poly_a_trim_index constants: tails/heads shorter than 3 are ignored; a match scores +1, a
    // mismatch −2 and the error rate may not exceed 0.2 (errors * 5 <= length).
    private const int PolyAMinLength = 3;
    private const int PolyAMismatchPenalty = 2;
    private const int PolyAMaxErrorRateDenominator = 5;

    /// <summary>
    /// Port of cutadapt <c>qualtrim.poly_a_trim_index</c> (<c>--poly-a</c>): start index of the poly-A tail, or, with
    /// <paramref name="revcomp"/>, the end index of the poly-T head.
    /// </summary>
    /// <remarks>
    /// Scores the sequence from the 3' end (5' end for <paramref name="revcomp"/>): +1 for <c>A</c> (<c>T</c>), −2 for
    /// any other base; the cut is placed where the score is maximal among positions whose error rate is ≤ 0.2
    /// (<c>errors × 5 ≤ length</c>); a tail (head) shorter than 3 bases is ignored. Comparison is upper-case only, as in
    /// cutadapt. Source: cutadapt v5.2 <c>src/cutadapt/qualtrim.pyx</c> (read).
    /// </remarks>
    /// <param name="sequence">Read bases.</param>
    /// <param name="revcomp">False: tail start (keep <c>[0, index)</c>); true: head end (keep <c>[index, n)</c>).</param>
    /// <returns>The cut index (<c>n</c> / <c>0</c> when nothing is trimmed).</returns>
    /// <exception cref="ArgumentNullException">Thrown when <paramref name="sequence"/> is null.</exception>
    public static int PolyATrimIndex(string sequence, bool revcomp = false)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        return PolyATrimIndex(sequence, revcomp, PolyAMinLength);
    }

    // cutadapt 4.4 has no minimum tail length (the pipeline option Cutadapt44PolyA passes 0)
    private static int PolyATrimIndex(string sequence, bool revcomp, int minLength)
    {

        int n = sequence.Length;
        int bestScore = 0;
        int score = 0;
        int errors = 0;
        int bestIndex;

        if (revcomp)
        {
            bestIndex = 0;
            for (int i = 0; i < n; i++)
            {
                if (sequence[i] == 'T')
                {
                    score++;
                }
                else
                {
                    score -= PolyAMismatchPenalty;
                    errors++;
                }

                if (score > bestScore && errors * PolyAMaxErrorRateDenominator <= i + 1)
                {
                    bestScore = score;
                    bestIndex = i + 1;
                }
            }

            return bestIndex < minLength ? 0 : bestIndex;
        }

        bestIndex = n;
        for (int i = n - 1; i >= 0; i--)
        {
            if (sequence[i] == 'A')
            {
                score++;
            }
            else
            {
                score -= PolyAMismatchPenalty;
                errors++;
            }

            if (score > bestScore && errors * PolyAMaxErrorRateDenominator <= n - i)
            {
                bestScore = score;
                bestIndex = i;
            }
        }

        return bestIndex > n - minLength ? n : bestIndex;
    }

    /// <summary>
    /// Trims reads with the cutadapt pipeline selected by <paramref name="options"/> and returns the surviving bases
    /// <b>and</b> their qualities, trimmed identically (cutadapt writes the trimmed FASTQ quality line too).
    /// </summary>
    /// <remarks>
    /// Order as cutadapt <c>cli.py</c>: <see cref="NextSeqTrimIndex"/> (if <see cref="ReadTrimOptions.NextSeqCutoff"/>),
    /// <see cref="QualityTrimIndex"/>, <see cref="PolyATrimIndex"/> (tail, then head), then the minimum-length filter.
    /// Qualities are decoded and validated by the Core <see cref="QualitySequence"/>. The quality encoding itself is not
    /// guessed here (cutadapt requires <c>--quality-base</c>); callers that must detect it use the IO project's canonical
    /// <c>QualityScoreAnalyzer.DetectEncoding</c> (the MCP <c>quality_trim_reads</c> tool does when no offset is given).
    /// </remarks>
    /// <param name="reads">Reads as (sequence, quality string) pairs of equal length.</param>
    /// <param name="options">Trimming options.</param>
    /// <returns>Surviving reads in input order.</returns>
    /// <exception cref="ArgumentNullException">Thrown when an argument is null.</exception>
    /// <exception cref="ArgumentException">Thrown on a length mismatch or a quality character outside [offset, '~'].</exception>
    public static IReadOnlyList<TrimmedRead> TrimReads(
        IReadOnlyList<(string sequence, string quality)> reads, ReadTrimOptions options)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentNullException.ThrowIfNull(options);
        ArgumentOutOfRangeException.ThrowIfNegative(options.BwaMinLength);

        var result = new List<TrimmedRead>(reads.Count);
        foreach (var (sequence, quality) in reads)
        {
            var decoded = new QualitySequence(sequence, quality, options.PhredOffset);
            int begin = 0;
            int end = sequence.Length;

            if (options.NextSeqCutoff is int nextSeq)
                end = NextSeqTrimIndex(sequence, decoded.Qualities, nextSeq);

            // Quality trim on the NextSeq-truncated read (cutadapt applies the modifiers in sequence).
            var kept = new byte[end];
            for (int i = 0; i < end; i++)
                kept[i] = decoded.Qualities[i];
            var (qs, qe) = QualityTrimIndex(kept, options.CutoffFront, options.CutoffBack, options.BwaMinLength);
            begin = qs;
            end = qe;

            string seq = sequence.Substring(begin, end - begin);
            string qual = quality.Substring(begin, end - begin);

            if (options.TrimPolyATail)
            {
                int cut = PolyATrimIndex(seq);
                seq = seq.Substring(0, cut);
                qual = qual.Substring(0, cut);
            }

            if (options.TrimPolyTHead)
            {
                int cut = PolyATrimIndex(seq, revcomp: true);
                seq = seq.Substring(cut);
                qual = qual.Substring(cut);
            }

            if (seq.Length >= options.MinLength)
                result.Add(new TrimmedRead(seq, qual));
        }

        return result;
    }

    /// <summary>
    /// Sequence-only form of <see cref="TrimReads"/> (same pipeline, qualities discarded).
    /// </summary>
    public static IReadOnlyList<string> QualityTrimReads(
        IReadOnlyList<(string sequence, string quality)> reads, ReadTrimOptions options)
        => TrimReads(reads, options).Select(r => r.Sequence).ToList();


    // ─────────────────────────────────────────────────────────────────────────────────────────────
    // ASSEMBLY-CORRECT-001 — k-mer spectrum read error correction (Musket 1.1).
    // Port of musket-1.1/paracorrect.cpp (ParaCorrect, paraCorrectCoreTwoSides, paraCorrectCore,
    // selectAllMutations, successor, predecessor) and voting.cpp (voteErroneousRead,
    // fixErroneousBase); source: Liu, Schmidt & Maskell (2013) Bioinformatics 29(3):308-315,
    // musket.sourceforge.net (musket-1.1.tar.gz, read in full).
    // ─────────────────────────────────────────────────────────────────────────────────────────────

    // Musket 2-bit code order (kmer.cpp encode/decodeToUpper): A=0, C=1, G=2, T=3; complement = code ^ 3.
    private const string MusketBases = "ACGT";

    // Default k-mer length: Musket 1.1 option.cpp uses k = 21 when -k is not given
    // (opt.klist.push_back(make_pair(21, 536870912))).
    private const int DefaultErrorCorrectKmerSize = 21;

    // Musket -minmulti default is -1 (option.cpp: `int threshold = -1`): the cut-off is estimated from the k-mer
    // histogram (main.cpp findWatershed). ErrorCorrectReads therefore defaults to the estimate (null cut-off).

    // main.cpp / thread.h: histogram of k-mer multiplicities with DEFAULT_MAX_MULTI = 512 bins (index = multiplicity,
    // every multiplicity >= 512 counted in bin 511); findWatershed ignores valley candidates below lowerBoundMulti = 100.
    private const int MusketHistogramSize = 512;
    private const long MusketValleyLowerBound = 100;

    // option.h MAX_SEQ_LENGTH = 255: reads longer than this are neither counted nor corrected (main.cpp).
    private const int MusketMaxReadLength = 255;

    // Musket fixErroneousBase is called with minVote = 3 (paracorrect.cpp, ParaCorrect stage 3).
    private const int MusketMinimumVote = 3;

    /// <summary>
    /// Options of the Musket k-mer spectrum corrector (<see cref="ErrorCorrectReads(IReadOnlyList{string}, int, int, ErrorCorrectionOptions)"/>).
    /// A default-constructed instance (<see cref="Musket"/>) reproduces the Musket 1.1 command-line
    /// defaults: canonical (both-strand) k-mer counting, <c>-maxiter 2</c>, <c>-maxerr 4</c>.
    /// </summary>
    public sealed record ErrorCorrectionOptions
    {
        /// <summary>
        /// Count each k-mer together with its reverse complement (canonical k-mers), as Musket
        /// (main.cpp: <c>rep = min(km, km.twin())</c>), Quake, BFC and Lighter do for double-stranded
        /// sequencing data. <c>false</c> counts the forward strand only.
        /// </summary>
        public bool CountReverseComplement { get; init; } = true;

        /// <summary>
        /// Musket <c>-maxiter</c>: maximum correcting iterations of each stage (stage 1 applies at most
        /// one correction per iteration). Must be ≥ 1.
        /// </summary>
        public int MaxIterations { get; init; } = 2;

        /// <summary>
        /// Musket <c>-maxerr</c>: maximum number of corrections in any window of length k in the
        /// aggressive one-sided stage (stage 2, run for 1..MaxErrorsPerKmer, each followed by the voting
        /// stage 3). 0 disables stages 2 and 3 (two-sided conservative correction only). Must be ≥ 0.
        /// </summary>
        public int MaxErrorsPerKmer { get; init; } = 4;

        /// <summary>
        /// Reproduce the musket-1.1 program exactly where the library otherwise deviates from it (default
        /// <c>false</c>; see <see cref="MusketExact"/>). When set: (1) singleton k-mers are dropped
        /// (<c>main.cpp</c> stage 3 "Remove unique k-mers": a k-mer seen once has multiplicity 0), so the effective
        /// cut-off is at least 2 and an explicit cut-off of 1 trusts only k-mers seen at least twice; an explicit
        /// cut-off of 0 is accepted and trusts every k-mer (every base is solid, nothing is corrected);
        /// (2) reads longer than 255 bases (<c>MAX_SEQ_LENGTH</c>) are neither counted nor corrected;
        /// (3) the two musket-1.1 code defects are reproduced instead of corrected: stage 1 for reads shorter
        /// than 2k − 1 advances its left k-mer from the k-mer at position 0 (a spliced string, probed at a different
        /// base) and stage-2 left extension calls <c>predecessor(seq, ipos − 1, …)</c>, which skips base ipos − 1.
        /// Not an option because it is not a deviation: Musket's reader upper-cases every read (<c>kseq.cpp</c>
        /// <c>toupper</c>) so the output is upper-cased, as here.
        /// </summary>
        public bool VerbatimMusket11 { get; init; }

        /// <summary>
        /// Musket <c>-maxtrim</c> (default 0 = off, as Musket): a read that is still not error-free after correction
        /// is cut to its longest run of trusted k-mers (the first k-mer size's spectrum) when at most this many
        /// bases are removed from its ends; otherwise it is kept whole. The trimmed read is shorter than the input
        /// (the only option that changes read length). Must be ≥ 0.
        /// </summary>
        public int MaxTrim { get; init; }

        /// <summary>
        /// Musket multiple-k mode (<c>-multik 1 -k a -k b …</c>), default <c>null</c> = off. The k-mer sizes replace the
        /// <c>kmerSize</c> argument and are applied in the listed order to each read (the corrected read of one k is
        /// the input of the next) until a k reports the read error-free; each k uses its own automatically estimated
        /// cut-off (Musket sets every watershed to -1 in multik mode, so an explicit cut-off argument is ignored);
        /// <see cref="MaxTrim"/> uses the first size. Musket applies explicitly given sizes largest first, and its default
        /// pair is 21 then 23. Duplicates are ignored; every size must be ≥ 1 and the list non-empty.
        /// </summary>
        public IReadOnlyList<int>? MultiKmerSizes { get; init; }

        /// <summary>Musket 1.1 defaults (both strands, <c>-maxiter 2</c>, <c>-maxerr 4</c>).</summary>
        public static ErrorCorrectionOptions Musket { get; } = new();

        /// <summary>
        /// <see cref="Musket"/> plus <see cref="VerbatimMusket11"/>: reproduces the musket-1.1 program, code
        /// defects and singleton / read-length rules included (opt-in; the default corrects the two defects).
        /// </summary>
        public static ErrorCorrectionOptions MusketExact { get; } = new() { VerbatimMusket11 = true };

        /// <summary>
        /// The pre-R3 behaviour of the three-argument <see cref="ErrorCorrectReads(IReadOnlyList{string}, int, int)"/>
        /// (now the <see cref="Musket"/> preset, as Musket runs all three stages by default; explicit opt-out):
        /// Musket stage 1 (two-sided conservative correction) only, iterated until no further unique
        /// correction exists, over a canonical (both-strand) spectrum as in Musket.
        /// </summary>
        public static ErrorCorrectionOptions TwoSided { get; } = new()
        {
            CountReverseComplement = true,
            MaxIterations = int.MaxValue,
            MaxErrorsPerKmer = 0,
        };

        /// <summary>
        /// Explicit opt-out of canonical counting: the two-sided stage over a forward-strand spectrum
        /// (the pre-audit default of the three-argument overload). Reads from the opposite strand then
        /// are not supported by the spectrum, which can leave them uncorrected or miscorrect them.
        /// </summary>
        public static ErrorCorrectionOptions TwoSidedForwardStrand { get; } = new()
        {
            CountReverseComplement = false,
            MaxIterations = int.MaxValue,
            MaxErrorsPerKmer = 0,
        };
    }

    /// <summary>
    /// Corrects substitution errors in reads with the Musket 1.1 corrector at its command-line defaults (all three
    /// stages — two-sided, one-sided aggressive, voting — over a canonical k-mer spectrum, <c>-maxiter 2 -maxerr 4</c>;
    /// <c>musket-1.1/option.cpp</c>, <c>main.cpp</c>). Equivalent to
    /// <see cref="ErrorCorrectReads(IReadOnlyList{string}, int, int, ErrorCorrectionOptions)"/> with
    /// <see cref="ErrorCorrectionOptions.Musket"/>; pass <see cref="ErrorCorrectionOptions.TwoSided"/> (stage 1 only, iterated
    /// to a fixpoint) or <see cref="ErrorCorrectionOptions.TwoSidedForwardStrand"/> for the earlier conservative behaviour.
    /// </summary>
    /// <remarks>
    /// A k-mer is trusted (solid) when its multiplicity is ≥ <paramref name="minKmerFrequency"/>; a base
    /// covered by any trusted k-mer is trusted and never modified. Each iteration scans the read left to
    /// right and, at the first untrusted position i for which exactly one alternative base makes both
    /// the leftmost and the rightmost k-mer covering i trusted, applies that single substitution; a
    /// position with zero or several such bases is left unchanged ("ambiguity"). Liu, Schmidt &amp;
    /// Maskell (2013), Musket, Bioinformatics 29(3):308-315, "two-sided correction"; code:
    /// musket-1.1/paracorrect.cpp <c>paraCorrectCoreTwoSides</c> (stage 1; stages 2 and 3 follow in the default preset).
    /// </remarks>
    /// <param name="reads">Reads to correct (case-insensitive, ASCII upper-cased).</param>
    /// <param name="kmerSize">k-mer length k (≥ 1). Reads shorter than k are returned upper-cased, unchanged.</param>
    /// <param name="minKmerFrequency">Trusted cut-off (≥ 1): k-mers with multiplicity ≥ this value are trusted;
    /// <c>null</c> (default) estimates it from the k-mer histogram valley as Musket does by default
    /// (<see cref="EstimateKmerCutoff(IReadOnlyList{string}, int, bool)"/>).</param>
    /// <returns>The corrected reads, upper-cased, in input order; count and lengths are preserved.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="reads"/> is null.</exception>
    /// <exception cref="ArgumentException">A read is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="kmerSize"/> &lt; 1 or <paramref name="minKmerFrequency"/> &lt; 1.</exception>
    public static IReadOnlyList<string> ErrorCorrectReads(
        IReadOnlyList<string> reads,
        int kmerSize = DefaultErrorCorrectKmerSize,
        int? minKmerFrequency = null) =>
        ErrorCorrectReads(reads, kmerSize, minKmerFrequency, ErrorCorrectionOptions.Musket);

    /// <summary>
    /// Corrects substitution errors in reads with the Musket multistage k-mer spectrum corrector
    /// (Liu, Schmidt &amp; Maskell 2013, Bioinformatics 29(3):308-315; port of musket-1.1
    /// <c>ParaCorrect</c>).
    /// </summary>
    /// <remarks>
    /// <para>The spectrum counts every overlapping k-mer occurrence of every read (Core
    /// <see cref="SequenceExtensions.CountKmersSpan"/>), merged with its reverse complement when
    /// <see cref="ErrorCorrectionOptions.CountReverseComplement"/> is set. A k-mer is trusted when its
    /// multiplicity is ≥ <paramref name="minKmerFrequency"/> (Musket <c>getKmerMulti(..) &gt;= watershed</c>);
    /// a base covered by a trusted k-mer is trusted. Per read:</para>
    /// <list type="number">
    /// <item>Stage 1, two-sided conservative correction (≤ MaxIterations iterations): stop when every base
    /// is trusted; otherwise apply the first untrusted position, left to right, that has exactly one
    /// alternative base making both its leftmost and its rightmost covering k-mer trusted.</item>
    /// <item>Stage 2, aggressive one-sided correction, for e = 1..MaxErrorsPerKmer (≤ MaxIterations
    /// iterations each, regions alternately longest- and shortest-first): every maximal run of trusted
    /// k-mers is extended to the right and to the left; an untrusted k-mer is fixed at its new end base
    /// by the unique trusted alternative, or else by the alternative of highest multiplicity whose next
    /// (MaxErrorsPerKmer − e + 1) k-mers on that side are trusted; extension stops at the first
    /// unfixable k-mer, and a run of more than e corrections within k bases is discarded.</item>
    /// <item>Stage 3, voting (after each e): every untrusted k-mer votes for each single substitution that
    /// makes it trusted; a base whose maximum vote (≥ 3) is reached by exactly one alternative is replaced.</item>
    /// </list>
    /// <para>Documented deviations from the musket-1.1 code: (a) for reads shorter than 2k − 1 stage 1
    /// uses the true leftmost covering k-mer (musket-1.1 advances its left k-mer from position 0 and
    /// probes a different base); (b) the stage-2 left-extension look-ahead tests the k-mers that really
    /// precede the corrected k-mer (musket-1.1 calls <c>predecessor(seq, ipos - 1, ..)</c>, which skips
    /// base ipos − 1). Both follow the paper's description. (c) Musket 2-bit encodes any non-ACGT symbol
    /// as A (<c>kmer.cpp</c> <c>Kmer::encode</c>, every entry but A/C/G/T and a/c/g/t is 0); the same rule is applied
    /// here: the spectrum and every k-mer lookup see the read upper-cased with each non-ACGT symbol (N, IUPAC
    /// code, U, any other character) replaced by A, so a k-mer containing N counts as the k-mer with an A in
    /// that place, and a non-ACGT base that no correction replaces is returned as its upper-cased input
    /// symbol. (d) Musket discards singleton
    /// k-mers (main.cpp "Remove unique k-mers"), so its effective cut-off is ≥ 2; here a cut-off of 1 is honoured
    /// unless <see cref="ErrorCorrectionOptions.VerbatimMusket11"/> is set. Musket's reader upper-cases every read
    /// (<c>kseq.cpp</c>), so the upper-cased output is not a deviation. Bases are compared case-insensitively (ASCII).
    /// <see cref="ErrorCorrectionOptions.MusketExact"/> reproduces (a), (b), (d) and Musket's 255-base read limit.</para>
    /// <para>Candidate order and the representative strand of a canonical k-mer follow Musket
    /// (<c>rep = km &lt; twin ? km : twin</c> under Musket's packed 2-bit memcmp order, alternatives
    /// enumerated cyclically from the original base on that strand); this order decides ties of equal
    /// multiplicity in stage 2.</para>
    /// <para>A <c>null</c> cut-off is estimated from the k-mer histogram valley exactly as Musket's default
    /// <c>-minmulti -1</c> (<see cref="EstimateKmerCutoff(IReadOnlyList{long})"/>). Musket's multiple-k mode
    /// (<see cref="ErrorCorrectionOptions.MultiKmerSizes"/>) and optional trimming (<c>-maxtrim</c>,
    /// <see cref="ErrorCorrectionOptions.MaxTrim"/>, default 0 = off) are implemented as opt-in options; with the default
    /// options reads are never trimmed, so count and lengths are preserved.</para>
    /// </remarks>
    /// <param name="reads">Reads to correct (case-insensitive, ASCII upper-cased).</param>
    /// <param name="kmerSize">k-mer length k (≥ 1). Reads shorter than k are returned upper-cased, unchanged.</param>
    /// <param name="minKmerFrequency">Trusted cut-off (≥ 1), Musket <c>-minmulti</c>; <c>null</c> = estimate it from the
    /// k-mer histogram valley (Musket's default <c>-minmulti -1</c>, <see cref="EstimateKmerCutoff(IReadOnlyList{string}, int, bool)"/>).
    /// With <see cref="ErrorCorrectionOptions.VerbatimMusket11"/> 0 is accepted (trust every k-mer).</param>
    /// <param name="options">Corrector options; <see cref="ErrorCorrectionOptions.Musket"/> = Musket 1.1 defaults.</param>
    /// <returns>The corrected reads, upper-cased, in input order; count and lengths are preserved.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="reads"/> or <paramref name="options"/> is null.</exception>
    /// <exception cref="ArgumentException">A read is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="kmerSize"/> &lt; 1, <paramref name="minKmerFrequency"/> &lt; 1,
    /// <see cref="ErrorCorrectionOptions.MaxIterations"/> &lt; 1 or <see cref="ErrorCorrectionOptions.MaxErrorsPerKmer"/> &lt; 0.</exception>
    public static IReadOnlyList<string> ErrorCorrectReads(
        IReadOnlyList<string> reads,
        int kmerSize,
        int? minKmerFrequency,
        ErrorCorrectionOptions options)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentNullException.ThrowIfNull(options);
        ArgumentOutOfRangeException.ThrowIfLessThan(kmerSize, 1);
        if (minKmerFrequency is { } explicitCutoff)
        {
            ArgumentOutOfRangeException.ThrowIfLessThan(explicitCutoff, options.VerbatimMusket11 ? 0 : 1);
        }
        if (options.MaxIterations < 1)
        {
            throw new ArgumentOutOfRangeException(nameof(options), options.MaxIterations, "MaxIterations must be at least 1.");
        }

        if (options.MaxErrorsPerKmer < 0)
        {
            throw new ArgumentOutOfRangeException(nameof(options), options.MaxErrorsPerKmer, "MaxErrorsPerKmer must not be negative.");
        }
        for (int i = 0; i < reads.Count; i++)
        {
            if (reads[i] is null)
            {
                throw new ArgumentException($"Read at index {i} is null.", nameof(reads));
            }
        }

        if (options.MaxTrim < 0)
        {
            throw new ArgumentOutOfRangeException(nameof(options), options.MaxTrim, "MaxTrim must not be negative.");
        }

        if (options.MaxTrim > 0 || options.MultiKmerSizes is not null)
        {
            return ErrorCorrectMultiKTrim(reads, kmerSize, minKmerFrequency, options);
        }

        Dictionary<string, int> spectrum = BuildKmerSpectrum(reads, kmerSize, options.CountReverseComplement, options.VerbatimMusket11);
        int cutoff = minKmerFrequency
            ?? EstimateKmerCutoff(BuildMultiplicityHistogram(spectrum, options.CountReverseComplement));
        var corrector = new MusketCorrector(spectrum, kmerSize, cutoff, options, LongestRead(reads));

        var corrected = new string[reads.Count];
        for (int i = 0; i < reads.Count; i++)
        {
            corrected[i] = options.VerbatimMusket11 && reads[i].Length > MusketMaxReadLength
                ? Infrastructure.SequenceCase.ToUpperAscii(reads[i])
                : corrector.Correct(reads[i]);
        }

        return corrected;
    }

    /// <summary>
    /// Estimates the trusted k-mer cut-off of the reads as Musket does by default (<c>-minmulti -1</c>,
    /// musket-1.1 <c>main.cpp findWatershed</c>): builds the k-mer multiplicity histogram
    /// (<see cref="BuildKmerMultiplicityHistogram"/>) and returns the valley between the error and the genomic peak.
    /// </summary>
    /// <param name="reads">Reads (case-insensitive; every non-ACGT symbol read as A, as Musket).</param>
    /// <param name="kmerSize">k-mer length k (≥ 1); Musket default 21.</param>
    /// <param name="canonical">Count each k-mer with its reverse complement (Musket); <c>false</c> = forward strand only.</param>
    /// <returns>The cut-off (always ≥ 3).</returns>
    public static int EstimateKmerCutoff(IReadOnlyList<string> reads, int kmerSize = DefaultErrorCorrectKmerSize, bool canonical = true) =>
        EstimateKmerCutoff(BuildKmerMultiplicityHistogram(reads, kmerSize, canonical));

    /// <summary>
    /// Musket's k-mer multiplicity histogram (<c>main.cpp</c> stage 4 with <c>thread.cpp excludeunique</c>, one
    /// worker thread = Musket's default <c>-nthreads 2</c>): element <c>m</c> (2 ≤ m &lt; length) is the number of
    /// distinct (canonical) k-mers occurring exactly m times (m ≥ 511 pooled into the last bin of a 512-bin table);
    /// singletons are not tabulated (elements 0 and 1 are 0) and the top multiplicity bin is dropped, as in
    /// Musket, whose merge loop runs <c>j &lt; maxMulti</c>: the length is min(maximum multiplicity, 512), 1 when no
    /// k-mer repeats.
    /// </summary>
    public static IReadOnlyList<long> BuildKmerMultiplicityHistogram(IReadOnlyList<string> reads, int kmerSize = DefaultErrorCorrectKmerSize, bool canonical = true)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentOutOfRangeException.ThrowIfLessThan(kmerSize, 1);
        for (int i = 0; i < reads.Count; i++)
        {
            if (reads[i] is null)
            {
                throw new ArgumentException($"Read at index {i} is null.", nameof(reads));
            }
        }

        return BuildMultiplicityHistogram(BuildKmerSpectrum(reads, kmerSize, canonical, false), canonical);
    }

    private static long[] BuildMultiplicityHistogram(Dictionary<string, int> spectrum, bool canonical)
    {
        var bins = new long[MusketHistogramSize];
        int maxMultiplicity = 1;
        foreach (KeyValuePair<string, int> entry in spectrum)
        {
            // One entry per canonical k-mer: the spectrum stores both strands under the same count.
            if (canonical && string.CompareOrdinal(entry.Key, ReverseComplement(entry.Key)) > 0)
            {
                continue;
            }

            if (entry.Value < 2)
            {
                continue;
            }

            maxMultiplicity = Math.Max(maxMultiplicity, entry.Value);
            bins[Math.Min(entry.Value, MusketHistogramSize - 1)]++;
        }

        int length = Math.Min(maxMultiplicity, MusketHistogramSize);
        var histogram = new long[length];
        for (int m = 2; m < length; m++)
        {
            histogram[m] = bins[m];
        }

        return histogram;
    }

    /// <summary>
    /// Musket's automatic cut-off (<c>main.cpp findWatershed</c>) from a k-mer multiplicity histogram
    /// (<paramref name="kmerHistogram"/>[m] = number of k-mers of multiplicity m, as
    /// <see cref="BuildKmerMultiplicityHistogram"/>): the scan starts at multiplicity 2 and walks down the error
    /// slope to the first rise, whose multiplicity (≥ 3) is the first valley candidate; the peak is the
    /// highest bin from there on (first one wins); the valley is the lowest bin before the peak (first one wins,
    /// bins under 100 k-mers ignored). Bins beyond the end of the histogram read as 0: Musket's scan then
    /// runs past its <c>std::vector</c> into the never-written bins, so a histogram without any rise yields its
    /// length (≥ 3) and one shorter than 3 yields 3 (formally undefined behaviour in the C++ code).
    /// </summary>
    /// <returns>The cut-off, ≥ 3.</returns>
    public static int EstimateKmerCutoff(IReadOnlyList<long> kmerHistogram)
    {
        ArgumentNullException.ThrowIfNull(kmerHistogram);
        int size = kmerHistogram.Count;
        long Bin(int i) => i < size ? kmerHistogram[i] : 0;

        // Reach the plateau: first i >= 3 with bin[i] > bin[i - 1] (valleyIndex tracks i - 1), then ++.
        int valley = 2;
        for (int i = valley + 1; i < size; i++)
        {
            if (Bin(i) > Bin(valley))
            {
                break;
            }

            valley++;
        }

        valley++;

        int peak = valley;
        long peakHeight = Bin(peak);
        for (int i = peak + 1; i < size; i++)
        {
            if (Bin(i) > peakHeight)
            {
                peakHeight = Bin(i);
                peak = i;
            }
        }

        long minimum = Bin(valley);
        for (int i = valley + 1; i < peak; i++)
        {
            if (Bin(i) < MusketValleyLowerBound)
            {
                continue;
            }

            if (Bin(i) < minimum)
            {
                minimum = Bin(i);
                valley = i;
            }
        }

        return valley;
    }

    /// <summary>
    /// k-mer multiplicity table: one count per overlapping occurrence (Core
    /// <see cref="SequenceExtensions.CountKmersSpan"/>, ASCII case-insensitive). With
    /// <paramref name="bothStrands"/> each k-mer and its reverse complement share the summed count
    /// (Musket counts the canonical representative; a palindromic k-mer is counted once per occurrence).
    /// </summary>
    private static Dictionary<string, int> BuildKmerSpectrum(IReadOnlyList<string> reads, int kmerSize, bool bothStrands, bool musketReadLimit)
    {
        var forward = new Dictionary<string, int>(StringComparer.Ordinal);
        foreach (string read in reads)
        {
            if (musketReadLimit && read.Length > MusketMaxReadLength)
            {
                continue;
            }

            foreach (KeyValuePair<string, int> entry in FoldToAcgt(read).AsSpan().CountKmersSpan(kmerSize))
            {
                forward[entry.Key] = forward.GetValueOrDefault(entry.Key) + entry.Value;
            }
        }

        if (!bothStrands)
        {
            return forward;
        }

        var canonical = new Dictionary<string, int>(forward.Count * 2, StringComparer.Ordinal);
        foreach (KeyValuePair<string, int> entry in forward)
        {
            string twin = ReverseComplement(entry.Key);
            int total = twin == entry.Key ? entry.Value : entry.Value + forward.GetValueOrDefault(twin);
            canonical[entry.Key] = total;
            canonical[twin] = total;
        }

        return canonical;
    }

    private static int LongestRead(IReadOnlyList<string> reads)
    {
        int longest = 0;
        foreach (string read in reads)
            longest = Math.Max(longest, read.Length);
        return longest;
    }

    /// <summary>Per-call state of the Musket corrector (spectrum, parameters, scratch buffers).</summary>
    private sealed partial class MusketCorrector
    {
        private readonly Dictionary<string, int>.AlternateLookup<ReadOnlySpan<char>> _spectrum;
        private readonly int _k;
        private readonly int _watershed;
        private readonly bool _bothStrands;
        private readonly bool _verbatim;
        private readonly int _maxIterations;
        private readonly int _maxErrorsPerKmer;
        private readonly char[] _twin;
        private readonly char[] _alternative;
        private readonly char[] _lookAhead;
        private readonly char[] _verbatimLeft;
        private readonly (int Base, int Multiplicity)[] _bases = new (int, int)[4];
        private readonly (int Base, int Multiplicity)[] _leftBases = new (int, int)[4];

        public MusketCorrector(Dictionary<string, int> spectrum, int k, int watershed, ErrorCorrectionOptions options, int longestRead)
        {
            _spectrum = spectrum.GetAlternateLookup<ReadOnlySpan<char>>();
            _k = k;
            _watershed = watershed;
            _bothStrands = options.CountReverseComplement;
            _verbatim = options.VerbatimMusket11;
            _maxIterations = options.MaxIterations;
            _maxErrorsPerKmer = options.MaxErrorsPerKmer;
            int buffer = Math.Min(k, longestRead); // no k-mer exists in a read shorter than k
            _twin = new char[buffer];
            _alternative = new char[buffer];
            _lookAhead = new char[buffer];
            _verbatimLeft = new char[buffer];
        }

        /// <summary>Musket <c>ParaCorrect</c> on one read.</summary>
        public string Correct(string read) => Correct(read, out _);

        /// <summary>Musket <c>ParaCorrect</c>; <paramref name="errorFree"/> is its return value (every base trusted at the point it stopped).</summary>
        public string Correct(string read, out bool errorFree)
        {
            // Musket sees every non-ACGT symbol as A (2-bit encoding); the read keeps its own symbol at every
            // base no correction assigns (see ErrorCorrectReads, deviation (c)/(e)).
            char[] seq = FoldToAcgt(read).ToCharArray();
            _assigned = new bool[seq.Length];
            string corrected = CorrectFolded(seq);
            errorFree = _errorFree;

            char[] result = corrected.ToCharArray();
            for (int i = 0; i < result.Length; i++)
            {
                if (!_assigned[i])
                    result[i] = Infrastructure.SequenceCase.ToUpperAscii(read[i]);
            }

            return new string(result);
        }

        // Indexes of the current read written by a correction stage (Musket writes the base even when the
        // value equals the original code of a non-ACGT symbol, i.e. A).
        private bool[] _assigned = Array.Empty<bool>();

        // Return value of the last ParaCorrect (true = every base trusted when it stopped).
        private bool _errorFree;

        private string CorrectFolded(char[] seq)
        {
            _errorFree = false;
            // Stage 1: conservative two-sided correction, one substitution per iteration.
            for (int iteration = 0; iteration < _maxIterations; iteration++)
            {
                if (TwoSided(seq, out (int Index, int Base)? correction))
                {
                    _errorFree = true;
                    return new string(seq);
                }

                if (correction is not { } c)
                {
                    break;
                }

                seq[c.Index] = MusketBases[c.Base];
                _assigned[c.Index] = true;
            }

            // Stages 2 and 3: aggressive one-sided correction for 1..maxerr errors per k-mer, then voting.
            var corrections = new List<(int Index, int Base)>();
            for (int maxErrors = 1; maxErrors <= _maxErrorsPerKmer; maxErrors++)
            {
                int pingPong = 1;
                for (int iteration = 0; iteration < _maxIterations; iteration++)
                {
                    bool longestFirst = (pingPong++ & 1) == 1;
                    if (OneSided(seq, maxErrors, _maxErrorsPerKmer - maxErrors + 1, longestFirst, corrections))
                    {
                        _errorFree = true;
                        return new string(seq);
                    }

                    if (corrections.Count == 0)
                    {
                        break;
                    }

                    foreach ((int index, int b) in corrections)
                    {
                        seq[index] = MusketBases[b];
                        _assigned[index] = true;
                    }
                }

                if (!VoteAndFix(seq))
                {
                    _errorFree = true;
                    return new string(seq);
                }
            }

            return new string(seq);
        }

        // Musket removes k-mers seen once ("Remove unique k-mers"): multiplicity 1 reads as 0 (VerbatimMusket11).
        private int Multiplicity(ReadOnlySpan<char> kmer) =>
            _spectrum.TryGetValue(kmer, out int count) && !(_verbatim && count < 2) ? count : 0;

        private bool IsTrusted(ReadOnlySpan<char> kmer) => Multiplicity(kmer) >= _watershed;

        private static int Code(char c) => c switch { 'A' => 0, 'C' => 1, 'G' => 2, 'T' => 3, _ => -1 };

        /// <summary>
        /// Musket <c>Kmer::operator&lt;</c>: memcmp over the packed 2-bit bytes (base i in bits 2(i mod 4)
        /// of byte i/4; non-ACGT encoded as A).
        /// </summary>
        private static bool MusketPrecedes(ReadOnlySpan<char> a, ReadOnlySpan<char> b)
        {
            for (int group = 0; group < a.Length; group += 4)
            {
                int byteA = 0, byteB = 0;
                for (int j = 0; j < 4 && group + j < a.Length; j++)
                {
                    byteA |= Math.Max(0, Code(a[group + j])) << (2 * j);
                    byteB |= Math.Max(0, Code(b[group + j])) << (2 * j);
                }

                if (byteA != byteB)
                {
                    return byteA < byteB;
                }
            }

            return false;
        }

        /// <summary>
        /// Musket <c>selectAllMutations</c>: the alternatives (read-strand code, multiplicity) at
        /// <paramref name="index"/> of <paramref name="kmer"/> that make it trusted, enumerated on the
        /// representative strand cyclically after the original base.
        /// </summary>
        private int SelectAllMutations(ReadOnlySpan<char> kmer, int index, (int Base, int Multiplicity)[] result)
        {
            bool revcomp = false;
            ReadOnlySpan<char> rep = kmer;
            if (_bothStrands)
            {
                kmer.TryGetReverseComplement(_twin);
                if (!MusketPrecedes(kmer, _twin))
                {
                    rep = _twin;
                    revcomp = true;
                }
            }

            rep.CopyTo(_alternative);
            int baseIndex = revcomp ? _k - 1 - index : index;
            int original = Code(rep[baseIndex]);
            int count = 0;
            for (int step = original < 0 ? 0 : 1; step < 4; step++)
            {
                int candidate = original < 0 ? step : (original + step) & 3;
                _alternative[baseIndex] = MusketBases[candidate];
                int multiplicity = Multiplicity(_alternative);
                if (multiplicity >= _watershed)
                {
                    result[count++] = (revcomp ? candidate ^ 3 : candidate, multiplicity);
                }
            }

            return count;
        }

        /// <summary>Bases covered by at least one trusted k-mer (Musket <c>solids</c>).</summary>
        private bool[] Solids(char[] seq)
        {
            var solids = new bool[seq.Length];
            for (int start = 0; start + _k <= seq.Length; start++)
            {
                if (IsTrusted(seq.AsSpan(start, _k)))
                {
                    Array.Fill(solids, true, start, _k);
                }
            }

            return solids;
        }

        /// <summary>
        /// Musket <c>paraCorrectCoreTwoSides</c>: true when the read is error-free (or shorter than k);
        /// otherwise the first unique two-sided correction, if any.
        /// </summary>
        private bool TwoSided(char[] seq, out (int Index, int Base)? correction)
        {
            correction = null;
            int length = seq.Length;
            if (length < _k)
            {
                return true;
            }

            bool[] solids = Solids(seq);
            if (Array.TrueForAll(solids, s => s))
            {
                return true;
            }

            for (int pos = 0; pos < length; pos++)
            {
                if (solids[pos])
                {
                    continue;
                }

                int rightStart = Math.Min(pos, length - _k);
                int rightCount = SelectAllMutations(seq.AsSpan(rightStart, _k), pos - rightStart, _bases);
                int leftCount;
                if (_verbatim)
                {
                    // musket-1.1 lkm: the k-mer at 0 advanced by seq[ipos] for ipos >= k and, in the tail loop
                    // (ipos > L - k), for every ipos (a spliced string when L < 2k - 1); probed at index
                    // ipos below k, else k - 1.
                    leftCount = SelectAllMutations(MusketLeftKmer(seq, pos), pos < _k && pos <= length - _k ? pos : _k - 1, _leftBases);
                }
                else
                {
                    int leftStart = Math.Max(0, pos - _k + 1);
                    leftCount = SelectAllMutations(seq.AsSpan(leftStart, _k), pos - leftStart, _leftBases);
                }

                int matches = 0, unique = -1;
                for (int i = 0; i < rightCount; i++)
                {
                    for (int j = 0; j < leftCount; j++)
                    {
                        if (_bases[i].Base == _leftBases[j].Base)
                        {
                            matches++;
                            unique = _bases[i].Base;
                        }
                    }
                }

                if (matches == 1)
                {
                    correction = (pos, unique);
                    return false;
                }
            }

            return false;
        }

        /// <summary>The <c>lkm</c> variable of <c>paraCorrectCoreTwoSides</c> at position <paramref name="pos"/> (musket-1.1 verbatim).</summary>
        private ReadOnlySpan<char> MusketLeftKmer(char[] seq, int pos)
        {
            seq.AsSpan(0, _k).CopyTo(_verbatimLeft);
            for (int i = 0; i <= pos; i++)
            {
                // main loop: advance for i >= k; tail loop (i > L - k): advance for every i.
                if (i >= _k || i > seq.Length - _k)
                {
                    Array.Copy(_verbatimLeft, 1, _verbatimLeft, 0, _k - 1);
                    _verbatimLeft[_k - 1] = seq[i];
                }
            }

            return _verbatimLeft;
        }

        /// <summary>
        /// Musket <c>paraCorrectCore</c> (aggressive one-sided correction). Returns true when the read has
        /// no trusted k-mer at all (Musket then stops correcting the read); otherwise fills
        /// <paramref name="output"/> with the corrections in Musket's region order.
        /// </summary>
        private bool OneSided(char[] seq, int maxErrors, int stride, bool longestFirst, List<(int Index, int Base)> output)
        {
            output.Clear();
            int length = seq.Length;
            if (length < _k)
            {
                return false;
            }

            Func<(int Left, int Right), (int Left, int Right), bool> comparer = longestFirst
                ? static (a, b) => a.Right - a.Left < b.Right - b.Left
                : static (a, b) => a.Right - a.Left > b.Right - b.Left;

            var solids = new bool[length];
            var regions = new List<(int Left, int Right)>();
            int leftKmer = -1, rightKmer = -1;
            bool solidRegion = false;
            for (int start = 0; start + _k <= length; start++)
            {
                if (IsTrusted(seq.AsSpan(start, _k)))
                {
                    if (!solidRegion)
                    {
                        solidRegion = true;
                        leftKmer = rightKmer = start;
                    }
                    else
                    {
                        rightKmer++;
                    }

                    Array.Fill(solids, true, start, _k);
                }
                else
                {
                    if (leftKmer >= 0)
                    {
                        regions.Add((leftKmer, rightKmer));
                        LibstdcxxSort.PushHeap(regions, comparer);
                        leftKmer = rightKmer = -1;
                    }

                    solidRegion = false;
                }
            }

            if (solidRegion && leftKmer >= 0)
            {
                regions.Add((leftKmer, rightKmer));
                LibstdcxxSort.PushHeap(regions, comparer);
            }

            if (regions.Count == 0)
            {
                return true;
            }

            var corrections = new List<(int Index, int Base)>();
            var kmer = new char[_k];
            while (regions.Count > 0)
            {
                (int left, int right) = regions[0];
                LibstdcxxSort.PopHeap(regions, comparer);
                regions.RemoveAt(regions.Count - 1);

                // Extend to the right of the trusted run.
                seq.AsSpan(right, _k).CopyTo(kmer);
                int lastPosition = -1, correctionsInWindow = 0;
                corrections.Clear();
                for (int start = right + 1; start + _k <= length; start++)
                {
                    int target = start + _k - 1;
                    if (solids[target])
                    {
                        break;
                    }

                    Array.Copy(kmer, 1, kmer, 0, _k - 1);
                    kmer[_k - 1] = seq[target];
                    if (IsTrusted(kmer))
                    {
                        continue;
                    }

                    int restStart = start + 1;
                    int chosen = ChooseOneSided(kmer, _k - 1, b => Successor(seq, kmer, restStart, b, stride));
                    if (chosen < 0)
                    {
                        break;
                    }

                    corrections.Add((target, chosen));
                    kmer[_k - 1] = MusketBases[chosen];
                    if (lastPosition < 0)
                    {
                        lastPosition = target;
                    }

                    if (!CountCorrection(corrections, target - lastPosition, ref lastPosition, target,
                            ref correctionsInWindow, maxErrors))
                    {
                        break;
                    }
                }

                output.AddRange(corrections);

                // Extend to the left of the trusted run.
                lastPosition = corrections.Count > 0 ? corrections[0].Index : -1;
                correctionsInWindow = 0;
                corrections.Clear();
                if (left > 0)
                {
                    seq.AsSpan(left, _k).CopyTo(kmer);
                    for (int pos = left - 1; pos >= 0; pos--)
                    {
                        if (solids[pos])
                        {
                            break;
                        }

                        Array.Copy(kmer, 0, kmer, 1, _k - 1);
                        kmer[0] = seq[pos];
                        if (IsTrusted(kmer))
                        {
                            continue;
                        }

                        // musket-1.1 calls predecessor(seq, ipos - 1, ..): the base at ipos - 1 is skipped.
                        int at = _verbatim ? pos - 1 : pos;
                        int chosen = ChooseOneSided(kmer, 0, b => Predecessor(seq, kmer, at, b, stride));
                        if (chosen < 0)
                        {
                            break;
                        }

                        corrections.Add((pos, chosen));
                        kmer[0] = MusketBases[chosen];
                        if (lastPosition < 0)
                        {
                            lastPosition = pos;
                        }

                        if (!CountCorrection(corrections, lastPosition - pos, ref lastPosition, pos,
                                ref correctionsInWindow, maxErrors))
                        {
                            break;
                        }
                    }
                }

                output.AddRange(corrections);
            }

            return false;
        }

        /// <summary>
        /// Musket's per-window error budget: a correction within k bases of the window start increments the
        /// count and, past <paramref name="maxErrors"/>, removes the window's corrections and stops the
        /// extension (returns false); a farther correction opens a new window.
        /// </summary>
        private bool CountCorrection(List<(int Index, int Base)> corrections, int distance,
            ref int lastPosition, int position, ref int correctionsInWindow, int maxErrors)
        {
            if (distance < _k)
            {
                correctionsInWindow++;
                if (correctionsInWindow > maxErrors)
                {
                    corrections.RemoveRange(corrections.Count - correctionsInWindow, correctionsInWindow);
                    return false;
                }
            }
            else
            {
                lastPosition = position;
                correctionsInWindow = 0;
            }

            return true;
        }

        /// <summary>
        /// Stage-2 base choice at <paramref name="index"/> of an untrusted k-mer: the unique trusted
        /// alternative, else the first alternative of strictly highest multiplicity that passes
        /// <paramref name="lookAheadTrusted"/>; −1 when none qualifies.
        /// </summary>
        private int ChooseOneSided(char[] kmer, int index, Func<int, bool> lookAheadTrusted)
        {
            int count = SelectAllMutations(kmer, index, _bases);
            if (count == 1)
            {
                return _bases[0].Base;
            }

            // Copy: the look-ahead reuses the scratch buffers of SelectAllMutations.
            Span<(int Base, int Multiplicity)> candidates = stackalloc (int, int)[4];
            _bases.AsSpan(0, count).CopyTo(candidates);
            (int Base, int Multiplicity) best = (0, 0);
            for (int i = 0; i < count; i++)
            {
                if (lookAheadTrusted(candidates[i].Base) && best.Multiplicity < candidates[i].Multiplicity)
                {
                    best = candidates[i];
                }
            }

            return best.Multiplicity > 0 ? best.Base : -1;
        }

        /// <summary>
        /// Musket <c>successor</c>: <paramref name="kmer"/> (ending at <paramref name="start"/> − 1) with its
        /// last base set to <paramref name="lastBase"/> is followed by up to <paramref name="distance"/>
        /// trusted k-mers spelled with the (not yet corrected) bases of the read from <paramref name="start"/>.
        /// </summary>
        private bool Successor(char[] seq, char[] kmer, int start, int lastBase, int distance)
        {
            int remaining = seq.Length - start;
            if (remaining < _k || distance <= 0)
            {
                return true;
            }

            kmer.CopyTo(_lookAhead, 0);
            _lookAhead[_k - 1] = MusketBases[lastBase];
            int end = Math.Min(remaining - _k, distance - 1);
            for (int i = 0; i <= end; i++)
            {
                Array.Copy(_lookAhead, 1, _lookAhead, 0, _k - 1);
                _lookAhead[_k - 1] = seq[start + i + _k - 1];
                if (!IsTrusted(_lookAhead))
                {
                    return false;
                }
            }

            return true;
        }

        /// <summary>
        /// Musket <c>predecessor</c> (deviation (b)): <paramref name="kmer"/> (starting at
        /// <paramref name="position"/>) with its first base set to <paramref name="firstBase"/> is preceded
        /// by up to <paramref name="distance"/> trusted k-mers of the read.
        /// </summary>
        private bool Predecessor(char[] seq, char[] kmer, int position, int firstBase, int distance)
        {
            if (position <= 0 || distance <= 0)
            {
                return true;
            }

            kmer.CopyTo(_lookAhead, 0);
            _lookAhead[0] = MusketBases[firstBase];
            int stop = Math.Max(0, position - distance);
            for (int i = position - 1; i >= stop; i--)
            {
                Array.Copy(_lookAhead, 0, _lookAhead, 1, _k - 1);
                _lookAhead[0] = seq[i];
                if (!IsTrusted(_lookAhead))
                {
                    return false;
                }
            }

            return true;
        }

        /// <summary>
        /// Musket <c>voteErroneousRead</c> + <c>fixErroneousBase(minVote = 3)</c>. Returns false when the
        /// read is error-free or no untrusted k-mer has a trusted alternative (maximum vote 0; Musket stops correcting it).
        /// </summary>
        private bool VoteAndFix(char[] seq)
        {
            int length = seq.Length;
            if (length < _k)
            {
                return false;
            }

            var votes = new int[length, 4];
            bool errorFree = true;
            var kmer = new char[_k];
            for (int start = 0; start + _k <= length; start++)
            {
                if (IsTrusted(seq.AsSpan(start, _k)))
                {
                    continue;
                }

                errorFree = false;
                seq.AsSpan(start, _k).CopyTo(kmer);
                for (int offset = 0; offset < _k; offset++)
                {
                    int count = SelectAllMutations(kmer, offset, _bases);
                    for (int i = 0; i < count; i++)
                    {
                        votes[start + offset, _bases[i].Base]++;
                    }
                }
            }

            if (errorFree)
            {
                return false;
            }

            int maxVote = 0;
            foreach (int vote in votes)
            {
                maxVote = Math.Max(maxVote, vote);
            }

            if (maxVote == 0)
            {
                // voteErroneousRead returns 0 also when no untrusted k-mer has a trusted single-base alternative:
                // ParaCorrect then reports the read "error-free" and stops (R1-WP21: the flag drives -maxtrim).
                return false;
            }

            if (maxVote < MusketMinimumVote)
            {
                return true;
            }

            for (int pos = 0; pos < length; pos++)
            {
                int alternative = -1;
                for (int b = 0; b < 4; b++)
                {
                    if (votes[pos, b] == maxVote)
                    {
                        alternative = alternative == -1 ? b : -2;
                    }
                }

                if (alternative >= 0)
                {
                    seq[pos] = MusketBases[alternative];
                    _assigned[pos] = true;
                }
            }

            return true;
        }
    }
}
