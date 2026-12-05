namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    /// <summary>IDBA-UD <c>--min_contig</c> default 200 (<c>idba_ud.cpp:79</c>, loneknightpy/idba master).</summary>
    public const int IdbaDefaultMinContigLength = 200;

    #region Multi-k iterative de Bruijn assembly (IDBA-UD)

    /// <summary>
    /// Iterative multi-k de Bruijn graph assembly after IDBA-UD (Peng, Leung, Yiu &amp; Chin 2012, Bioinformatics 28:1420;
    /// <c>idba_ud.cpp</c> main loop and <c>assembly_utility.cpp</c> <c>IterateHashGraph</c>/<c>InsertIterativeKmers</c>,
    /// opened as text). The first size <c>k₁</c> is the ordinary assembly of
    /// <see cref="AssembleDeBruijn(IReadOnlyList{string}, AssemblyParameters?, bool, bool, int, double, bool, bool, int, double, int, bool)"/>
    /// (its graph cleaning options apply to this iteration only). For every further size <c>k</c> (previous size <c>k′</c>,
    /// <c>d = k − k′</c>) the k-mer set of the graph is defined as in <c>IterateHashGraph</c>:
    /// <list type="number">
    /// <item><description>the <b>end k′-mers</b> are all k′-mers of the first and of the last <c>min(k, |c|)</c> bases of every previous contig c;</description></item>
    /// <item><description>a k-mer of a read is an <b>iterative k-mer</b> when the d + 1 consecutive k′-mers it contains are all end k′-mers
    /// (<c>InsertIterativeKmers</c>: <c>count ≥ new_k − old_k + 1</c>); it is kept when it occurs in at least
    /// <paramref name="minSupport"/> read positions (<c>RefreshVertices(min_support)</c>);</description></item>
    /// <item><description>every k-mer of every previous contig is added regardless of its count (<c>InsertUncountKmers</c>).</description></item>
    /// </list>
    /// The contigs of the iteration are the maximal non-branching paths of that k-mer set (strand pairs reported once when
    /// <paramref name="includeReverseComplement"/>), so the previous contigs are extended and joined through the reads at the larger k
    /// while the unresolved structure at small k keeps low-depth regions assembled; the result is that of the last size, filtered by
    /// <paramref name="minContigLength"/>. With a single size it is exactly <c>AssembleDeBruijn</c>.
    /// <para><b>Not modelled</b> (IDBA-UD stages that need data outside the k-mer set): read-to-contig alignment and read correction
    /// (<c>CorrectReads</c>), local assembly with paired reads, the hash-graph's read-adjacency edges (an edge is every distinct k-mer here),
    /// the coverage-based graph cleaning of later iterations, and scaffolding. SPAdes' iteration differs in detail (long-edge reads
    /// instead of end-restricted k-mers) and is not what is computed here.</para>
    /// </summary>
    /// <param name="reads">Reads (non-ACGT folded to A as in <c>AssembleDeBruijn</c>).</param>
    /// <param name="kSizes">Strictly increasing k sizes, each ≥ 2 (IDBA <c>--mink</c>, <c>--step</c>, <c>--maxk</c> series).</param>
    /// <param name="minContigLength">Contigs shorter than this are dropped from the result (IDBA <c>--min_contig</c>, default <see cref="IdbaDefaultMinContigLength"/> = 200: <c>idba_ud.cpp:79</c> <c>min_contig = 200</c>); intermediate contigs are not filtered.</param>
    /// <param name="minSupport">IDBA <c>--min_support</c> (≥ 1, default 1): minimum number of read occurrences of an iterative k-mer.</param>
    /// <param name="includeReverseComplement">Double-stranded model (default true).</param>
    /// <param name="clipTips">Tip clipping of the first iteration.</param>
    /// <param name="removeBubbles">Bubble removal of the first iteration.</param>
    /// <param name="coverageCutoff">Coverage cut-off of the first iteration (IDBA <c>--min_count</c> analogue).</param>
    /// <exception cref="ArgumentNullException"><paramref name="kSizes"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">No size, a size &lt; 2, sizes not strictly increasing, or <paramref name="minSupport"/> &lt; 1.</exception>
    public static AssemblyResult AssembleDeBruijnMultiK(
        IReadOnlyList<string> reads, IReadOnlyList<int> kSizes, int minContigLength = IdbaDefaultMinContigLength, int minSupport = 1,
        bool includeReverseComplement = true, bool clipTips = true, bool removeBubbles = true, double coverageCutoff = 0)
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

        if (reads == null || reads.Count == 0)
            return new AssemblyResult(Array.Empty<string>(), 0, 0, 0, 0, 0);

        var first = AssembleDeBruijn(
            reads, new AssemblyParameters(KmerSize: kSizes[0], MinContigLength: kSizes.Count == 1 ? minContigLength : 0),
            includeReverseComplement, clipTips, 0, coverageCutoff, false, removeBubbles,
            arcsFromReadAdjacencyOnly: false);
        if (kSizes.Count == 1)
            return first;

        var folded = new List<string>(reads.Count);
        foreach (string? read in reads)
            folded.Add(read == null ? string.Empty : FoldToAcgt(read));

        IReadOnlyList<string> contigs = first.Contigs;
        for (int i = 1; i < kSizes.Count; i++)
            contigs = IterateKmerSize(folded, contigs, kSizes[i - 1], kSizes[i], minSupport, includeReverseComplement);

        int last = kSizes[^1];
        var kept = contigs.Where(c => c.Length >= minContigLength).ToList();
        return CalculateStats(kept, reads.Count, CountReadsInContigs(folded, kept, last, includeReverseComplement));
    }

    /// <summary>One IDBA-UD <c>IterateHashGraph</c> step (see <see cref="AssembleDeBruijnMultiK"/>).</summary>
    private static IReadOnlyList<string> IterateKmerSize(
        IReadOnlyList<string> reads, IReadOnlyList<string> oldContigs, int oldK, int newK, int minSupport, bool bothStrands)
    {
        var contigs = new List<string>(oldContigs);
        if (bothStrands)
            contigs.AddRange(oldContigs.Select(ReverseComplement));

        // (1) end k'-mers: the k'-mers of the first and of the last min(k, |c|) bases of each contig
        var endKmers = new HashSet<string>(StringComparer.Ordinal);
        foreach (string c in contigs)
        {
            int n = Math.Min(newK, c.Length);
            foreach (string kmer in c.AsSpan(0, n).CountKmersSpan(oldK).Keys)
                endKmers.Add(kmer);
            foreach (string kmer in c.AsSpan(c.Length - n, n).CountKmersSpan(oldK).Keys)
                endKmers.Add(kmer);
        }

        // (2) iterative k-mers of the reads: all d+1 contained k'-mers are end k'-mers; counted per occurrence
        int span = newK - oldK + 1;
        var counts = new Dictionary<string, int>(StringComparer.Ordinal);
        foreach (string read in reads)
        {
            if (read.Length < newK)
                continue;
            int run = 0;
            var endLookup = endKmers.GetAlternateLookup<ReadOnlySpan<char>>();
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

        // (3) every k-mer of the previous contigs, uncounted
        foreach (string c in contigs)
            foreach (string kmer in c.AsSpan().CountKmersSpan(newK).Keys)
                kmers.Add(kmer);

        var paths = FindMaximalNonBranchingPaths(BuildKmerGraph(kmers));
        return bothStrands ? SpellStrandPairsOnce(paths) : paths.Select(SpellPath).ToList();
    }

    #endregion
}
