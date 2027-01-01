namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    /// <summary>IDBA-UD <c>--min_contig</c> default 200 (<c>idba_ud.cpp:79</c>, loneknightpy/idba master).</summary>
    public const int IdbaDefaultMinContigLength = 200;

    #region Multi-k iterative de Bruijn assembly (IDBA-UD)

    /// <summary>
    /// Iterative multi-k de Bruijn graph assembly after IDBA-UD (Peng, Leung, Yiu &amp; Chin 2012, Bioinformatics 28:1420;
    /// <c>idba_ud.cpp</c> main loop, <c>assembly_utility.cpp</c> <c>IterateHashGraph</c>/<c>InsertIterativeKmers</c>/<c>InsertExistKmers</c>/<c>CorrectReads</c>,
    /// <c>graph/hash_graph.cpp</c>, <c>misc/hash_aligner.cpp</c>, opened as text). The first size <c>k₁</c> is the ordinary assembly of
    /// <see cref="AssembleDeBruijn(IReadOnlyList{string}, AssemblyParameters?, bool, bool, int, double, bool, bool, int, double, int, bool, bool, bool, bool, bool)"/>
    /// (its graph cleaning options apply to this iteration only) or, with <paramref name="firstIterationHashGraph"/>, IDBA's
    /// <c>BuildHashGraph</c>. After every iteration but the last the reads are aligned to the contigs and corrected
    /// (<paramref name="correctReads"/>, <see cref="CorrectReadsIdba"/>). For every further size <c>k</c> (previous size <c>k′</c>,
    /// <c>d = k − k′</c>) the k-mer set of the graph is defined as in <c>IterateHashGraph</c>:
    /// <list type="number">
    /// <item><description>the <b>end k′-mers</b> are all k′-mers of the first and of the last <c>min(k, |c|)</c> bases of every contig c
    /// (with <paramref name="readAdjacencyEdges"/> of the unitigs of the previous contigs' k′-mers, <c>AddAllEdges</c> + <c>Assemble</c>);</description></item>
    /// <item><description>a k-mer of a read is an <b>iterative k-mer</b> when the d + 1 consecutive k′-mers it contains are all end k′-mers
    /// (<c>InsertIterativeKmers</c>: <c>count ≥ new_k − old_k + 1</c>); it is kept when it occurs in at least
    /// <paramref name="minSupport"/> read positions (<c>RefreshVertices(min_support)</c>);</description></item>
    /// <item><description>every k-mer of every previous contig is added regardless of its count (<c>InsertUncountKmers</c>).</description></item>
    /// </list>
    /// The <b>edges</b> of that k-mer set are, with <paramref name="readAdjacencyEdges"/> (default, as in IDBA's <c>HashGraph</c>), the (k+1)-mers of the reads and of
    /// the previous contigs whose two k-mers are vertices (<c>InsertExistKmers</c>/<c>InsertUncountKmers</c> + <c>RefreshEdges</c>); without it every (k−1)-overlap
    /// of the set is an edge (the implicit-edge model of earlier versions). The contigs of the iteration are the maximal non-branching paths of that graph
    /// (strand pairs reported once when <paramref name="includeReverseComplement"/>), so the previous contigs are extended and joined through the reads at the larger k
    /// while the unresolved structure at small k keeps low-depth regions assembled; the result is that of the last size, filtered by
    /// <paramref name="minContigLength"/>. With a single size it is exactly <c>AssembleDeBruijn</c> (or the first-iteration hash graph).
    /// <para><b>Defaults</b> follow idba_ud where this implementation's output would otherwise differ for the same input (read adjacency edges,
    /// <c>CorrectReads</c> between iterations); both need the double-stranded model (IDBA is always double-stranded), with
    /// <c>includeReverseComplement: false</c> the earlier single-strand k-mer-set rule is used.</para>
    /// <para>The contig-graph cleaning of every iteration (<c>RemoveDeadEnd</c>, <c>RemoveBubble</c>, <c>MergeSimilarPath</c>, <c>RemoveLocalLowCoverage</c>, <c>IterateLocalCoverage</c>) and the
    /// paired-read <c>LocalAssembler</c> are available with <paramref name="contigGraph"/>. The <c>--pre_correction</c> pass (<see cref="IdbaContigGraphOptions.PreCorrection"/>, F690) and the scaffolding of <c>idba_ud</c> (<see cref="ScaffoldIdba"/>) are separate entry points.
    /// SPAdes' iteration differs in detail (long-edge reads instead of end-restricted k-mers) and is not what is computed here.</para>
    /// </summary>
    /// <param name="reads">Reads (non-ACGT folded to A as in <c>AssembleDeBruijn</c>).</param>
    /// <param name="kSizes">Strictly increasing k sizes, each ≥ 2 (IDBA <c>--mink</c>, <c>--step</c>, <c>--maxk</c> series).</param>
    /// <param name="minContigLength">Contigs shorter than this are dropped from the result (IDBA <c>--min_contig</c>, default <see cref="IdbaDefaultMinContigLength"/> = 200: <c>idba_ud.cpp:79</c> <c>min_contig = 200</c>); intermediate contigs are not filtered, but the read aligner indexes only contigs of at least this length (<c>HashAligner(seed_kmer_size, min_contig, 2)</c>).</param>
    /// <param name="minSupport">IDBA <c>--min_support</c> (≥ 1, default 1): minimum number of read occurrences of an iterative k-mer.</param>
    /// <param name="includeReverseComplement">Double-stranded model (default true).</param>
    /// <param name="clipTips">Tip clipping of the first iteration.</param>
    /// <param name="removeBubbles">Bubble removal of the first iteration.</param>
    /// <param name="coverageCutoff">Coverage cut-off of the first iteration (IDBA <c>--min_count</c> analogue).</param>
    /// <param name="readAdjacencyEdges">Hash-graph edges of the later iterations are the read/contig adjacencies (default, IDBA); false = every (k−1)-overlap.</param>
    /// <param name="correctReads">Align the reads to the contigs and correct them between the iterations (IDBA default; false = <c>--no_correct</c>).</param>
    /// <param name="correctionOptions">Aligner/corrector parameters; null = IDBA defaults (<c>--similar 0.95 --max_mismatch 3 --seed_kmer 30</c>).</param>
    /// <param name="firstIterationHashGraph">First iteration by IDBA's <c>BuildHashGraph</c> (k-mers with ≥ <paramref name="minCount"/> occurrences + internal k-mers + read edges, no contig-graph cleaning) instead of <c>AssembleDeBruijn</c>; its cleaning options are then ignored. Off by default: IDBA's first iteration also runs the unported contig-graph cleaning, so this alone is not IDBA's output.</param>
    /// <param name="minCount">IDBA <c>--min_count</c> (default 2) of the first-iteration hash graph.</param>
    /// <param name="contigGraph">Opt-in IDBA-UD contig-graph pipeline (null = off, the default): the first iteration is <c>BuildHashGraph</c>, every iteration's hash-graph unitigs go through the <c>ContigGraph</c>
    /// stages of <c>idba_ud.cpp Assemble</c> (<c>RemoveDeadEnd(min_contig)</c>, <c>RemoveBubble</c>, <c>MergeSimilarPath</c>, <c>RemoveLocalLowCoverage</c>, <c>IterateLocalCoverage</c>, <c>SortVertices</c>), the iterations use the contigs,
    /// the pre-coverage graph contigs and the <c>LocalAssembler</c> contigs as old contigs, and the reads are taken as consecutive mates (read 2i, 2i + 1) for the local assembly. Implies the hash-graph
    /// first iteration and read-adjacency edges, requires <paramref name="includeReverseComplement"/>; <paramref name="clipTips"/>, <paramref name="removeBubbles"/>, <paramref name="coverageCutoff"/> and
    /// <paramref name="firstIterationHashGraph"/> are ignored (the contig graph replaces them); <paramref name="minContigLength"/> is IDBA's single <c>--min_contig</c> (dead-end length, aligner index, local-contig filter, output filter).</param>
    /// <exception cref="ArgumentNullException"><paramref name="kSizes"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">No size, a size &lt; 2, sizes not strictly increasing, <paramref name="minSupport"/> &lt; 1 or <paramref name="minCount"/> &lt; 1.</exception>
    public static AssemblyResult AssembleDeBruijnMultiK(
        IReadOnlyList<string> reads, IReadOnlyList<int> kSizes, int minContigLength = IdbaDefaultMinContigLength, int minSupport = 1,
        bool includeReverseComplement = true, bool clipTips = true, bool removeBubbles = true, double coverageCutoff = 0,
        bool readAdjacencyEdges = true, bool correctReads = true, IdbaCorrectionOptions? correctionOptions = null,
        bool firstIterationHashGraph = false, int minCount = 2, IdbaContigGraphOptions? contigGraph = null)
    {
        ArgumentNullException.ThrowIfNull(kSizes);
        if (kSizes.Count == 0)
            throw new ArgumentOutOfRangeException(nameof(kSizes), "At least one k size is required.");
        for (int i = 0; i < kSizes.Count; i++)
        {
            ValidateDeBruijnK(kSizes[i]);
            if (i > 0 && kSizes[i] <= kSizes[i - 1])
                throw new ArgumentOutOfRangeException(nameof(kSizes), "k sizes must be strictly increasing.");
        }

        ArgumentOutOfRangeException.ThrowIfNegative(minContigLength);
        ArgumentOutOfRangeException.ThrowIfLessThan(minSupport, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(minCount, 1);
        correctionOptions?.Validate();
        contigGraph?.Validate();

        if (reads == null || reads.Count == 0)
            return new AssemblyResult(Array.Empty<string>(), 0, 0, 0, 0, 0);

        var folded = new List<string>(reads.Count);
        foreach (string? read in reads)
            folded.Add(read == null ? string.Empty : FoldToAcgt(read));

        if (contigGraph != null && includeReverseComplement)
        {
            var pairedReads = reads.Select(IdbaShortRead).ToList();
            var (graphContigs, _) = AssembleIdbaContigGraphMultiK(pairedReads, kSizes, minContigLength, minSupport, minCount, correctReads, correctionOptions, contigGraph);
            return CalculateStats(graphContigs, reads.Count, CountReadsInContigs(folded, graphContigs, kSizes[^1], true));
        }

        bool hashGraphFirst = firstIterationHashGraph && includeReverseComplement;
        IReadOnlyList<string> contigs;
        if (hashGraphFirst)
        {
            contigs = IdbaBuildHashGraph(folded, kSizes[0], minCount);
            if (kSizes.Count == 1)
            {
                var only = contigs.Where(c => c.Length >= minContigLength).ToList();
                return CalculateStats(only, reads.Count, CountReadsInContigs(folded, only, kSizes[0], true));
            }
        }
        else
        {
            var first = AssembleDeBruijn(
                reads, new AssemblyParameters(KmerSize: kSizes[0], MinContigLength: kSizes.Count == 1 ? minContigLength : 0),
                includeReverseComplement, clipTips, 0, coverageCutoff, false, removeBubbles,
                arcsFromReadAdjacencyOnly: false, velvethHashLength: false);
            if (kSizes.Count == 1)
                return first;
            contigs = first.Contigs;
        }

        bool idbaGraph = readAdjacencyEdges && includeReverseComplement;
        bool correct = correctReads && includeReverseComplement;
        IReadOnlyList<string> working = folded;
        for (int i = 1; i < kSizes.Count; i++)
        {
            if (correct)
            {
                var corrected = CorrectReadsIdba(working, contigs, minContigLength, correctionOptions);
                working = corrected.Reads;
                contigs = corrected.Contigs;
            }

            contigs = idbaGraph
                ? IdbaIterateHashGraph(working, contigs, kSizes[i - 1], kSizes[i], minSupport)
                : IterateKmerSize(working, contigs, kSizes[i - 1], kSizes[i], minSupport, includeReverseComplement);
        }

        int last = kSizes[^1];
        var kept = contigs.Where(c => c.Length >= minContigLength).ToList();
        return CalculateStats(kept, reads.Count, CountReadsInContigs(folded, kept, last, includeReverseComplement));
    }

    /// <summary>One IDBA-UD <c>IterateHashGraph</c> step with the implicit-edge k-mer set (<c>readAdjacencyEdges: false</c>; see <see cref="AssembleDeBruijnMultiK"/>).</summary>
    private static IReadOnlyList<string> IterateKmerSize(
        IReadOnlyList<string> reads, IReadOnlyList<string> oldContigs, int oldK, int newK, int minSupport, bool bothStrands)
    {
        var contigs = new List<string>(oldContigs);
        if (bothStrands)
            contigs.AddRange(oldContigs.Select(ReverseComplement));

        var kmers = CollectIterativeKmers(reads, CollectEndKmers(contigs, oldK, newK), oldK, newK, minSupport, bothStrands);

        // (3) every k-mer of the previous contigs, uncounted
        foreach (string c in contigs)
            foreach (string kmer in c.AsSpan().CountKmersSpan(newK).Keys)
                kmers.Add(kmer);

        var paths = FindMaximalNonBranchingPaths(BuildKmerGraph(kmers));
        return bothStrands ? SpellStrandPairsOnce(paths) : paths.Select(SpellPath).ToList();
    }

    /// <summary>(1) The end k′-mers (<c>old_hash_graph</c>): all k′-mers of the first and of the last min(k, |c|) bases of every contig.</summary>
    private static HashSet<string> CollectEndKmers(IEnumerable<string> contigs, int oldK, int newK)
    {
        var endKmers = new HashSet<string>(StringComparer.Ordinal);
        foreach (string c in contigs)
        {
            int n = Math.Min(newK, c.Length);
            foreach (string kmer in c.AsSpan(0, n).CountKmersSpan(oldK).Keys)
                endKmers.Add(kmer);
            foreach (string kmer in c.AsSpan(c.Length - n, n).CountKmersSpan(oldK).Keys)
                endKmers.Add(kmer);
        }

        return endKmers;
    }

    /// <summary>(2) The iterative k-mers of the reads (all d+1 contained k′-mers are end k′-mers; counted per occurrence) with count ≥ <paramref name="minSupport"/>, plus their reverse complements when double-stranded.</summary>
    private static HashSet<string> CollectIterativeKmers(
        IReadOnlyList<string> reads, HashSet<string> endKmers, int oldK, int newK, int minSupport, bool bothStrands)
    {
        int span = newK - oldK + 1;
        var counts = new Dictionary<string, int>(StringComparer.Ordinal);
        var endLookup = endKmers.GetAlternateLookup<ReadOnlySpan<char>>();
        foreach (string read in reads)
        {
            if (read.Length < newK)
                continue;
            int run = 0;
            var windows = read.AsSpan().EnumerateKmers(oldK);
            while (windows.MoveNext())
            {
                int j = windows.Position + oldK - 1;
                run = endLookup.Contains(windows.Current) ? run + 1 : 0;
                if (run < span)
                    continue;
                var kmer = read.AsSpan(j - newK + 1, newK);
                string key = bothStrands ? CanonicalKmer(kmer) : new string(kmer);
                counts[key] = counts.GetValueOrDefault(key) + 1;
            }
        }

        var kmers = new HashSet<string>(StringComparer.Ordinal);
        foreach (var (key, count) in counts)
        {
            if (count < minSupport)
                continue;
            kmers.Add(key);
            if (bothStrands)
                kmers.Add(ReverseComplement(key));
        }

        return kmers;
    }

    #endregion
}
