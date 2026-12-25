namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-DBG-001 R19e: ABySS 2.3.7 `ABYSS` (single-process k-mer assembler) as a second de Bruijn reference for AssembleDeBruijn.
// Port of Assembly/{LoadAlgorithm,AdjacencyAlgorithm,CoverageAlgorithm,ErodeAlgorithm,TrimAlgorithm,SplitAlgorithm,BubbleAlgorithm,
// AssembleAlgorithm}.h, Assembly/BranchGroup.h, Assembly/DBG.h (SequenceCollectionHash) and ABYSS/abyss.cc `assemble`.
// Verified against the real binary (apt abyss 2.3.7) by tools/review/oracles/B10/abyss_assembler_real_oracle.py.

/// <summary>Options of the ABySS k-mer assembler (<c>ABYSS</c>); defaults follow the binary.</summary>
/// <param name="Erode"><c>-e</c>: erode blunt-contig ends whose k-mer coverage is below this (null = <c>round(minCov)</c> from the coverage histogram, 0 = off).</param>
/// <param name="ErodeStrand"><c>-E</c>: erode k-mers whose coverage on either strand is below this (null = 0 when minCov ≤ 2, else 1).</param>
/// <param name="TrimLength"><c>-t</c>: maximum tip length trimmed (null = k, 0 = off).</param>
/// <param name="Coverage"><c>-c</c>: remove contigs whose mean k-mer coverage is below this (null = minCov from the histogram, 0 = off).</param>
/// <param name="MinKmerMultiplicity"><c>--kc</c>: remove k-mers with multiplicity below this.</param>
/// <param name="BubbleLength"><c>-b</c>: pop bubbles shorter than this many bases (null = 3k, 0 = off).</param>
/// <param name="StrandSpecific"><c>--SS</c>: strand-specific mode (no reverse-complement merging; reads named …/1 are reverse complemented).</param>
/// <param name="MpiOneProcess">Behave as <c>mpirun -np 1 ABYSS-P</c> (the assembler of <c>abyss-pe np=1</c>) instead of <c>ABYSS</c>: the k-mer table starts with 2^31 buckets, is not
/// shrunk after tip trimming or bubble popping (only where ABYSS-P calls <c>cleanup</c>), and bubbles are first all discovered on the unchanged graph and then
/// popped in discovery order, skipping those no longer ambiguous at their origin.</param>
/// <param name="BinaryContigOrder">Return the contigs in the order (and with the ids) of the binary's output FASTA, the iteration order of its
/// k-mer hash table, instead of sorted by sequence.</param>
public sealed record AbyssAssemblyOptions(
    int? Erode = null, int? ErodeStrand = null, int? TrimLength = null, double? Coverage = null,
    int MinKmerMultiplicity = 0, int? BubbleLength = null, bool StrandSpecific = false, bool BinaryContigOrder = false, bool MpiOneProcess = false)
{
    /// <summary><c>-K</c> of <c>abyss-paired-dbg</c> (0 = off, the ordinary <c>ABYSS</c>): a vertex is then a pair of K-mers, the first and the last K bases of a span of k bases
    /// (k ≥ 2K), and the bases between them are not stored. A read window is skipped when any base of its whole span is not A, C, G or T. Contigs write <c>N</c> where no pair
    /// covers a base and an IUPAC ambiguity code where the two k-mers disagree. With k = 2K the serial binary removes edges whose gap bases disagree (the MPI binary keeps them). <see cref="MpiOneProcess"/> then
    /// stands for <c>mpirun -np 1 abyss-paired-dbg-mpi</c>.</summary>
    public int SingleKmer { get; init; }

    /// <summary><c>-g</c>: also return the contig overlap graph of the k-mer graph in dot format (<see cref="AbyssAssemblyResult.Graph"/>), as
    /// <c>abyss-paired-dbg -g</c> writes it (not with <see cref="StrandSpecific"/>, where the binary stops with a failed assertion).</summary>
    public bool WriteGraph { get; init; }

    /// <summary>Receives the <c>--db</c> counters.</summary>
    internal SequenceAssembler.AbyssDbCounters? Db { get; init; }

    /// <summary>The reads of the first input file: how many were reverse complemented (<c>--SS</c>) and how many discarded.</summary>
    internal (int Reversed, int Discarded) DbFirstFile { get; init; }
}

/// <summary>A contig of the ABySS k-mer assembler: the sequence and the summed k-mer multiplicity (the third header field of the contig FASTA).</summary>
public sealed record AbyssContig(string Sequence, long KmerCoverage);

/// <summary>Result of <see cref="SequenceAssembler.AssembleAbyss"/>.</summary>
/// <param name="Contigs">The contigs, one per strand pair (the ABySS output orientation), ordered by sequence (by the binary's output order with
/// <see cref="AbyssAssemblyOptions.BinaryContigOrder"/>: the index is then the contig id of <c>x-1.fa</c>).</param>
/// <param name="LoadedKmers">Distinct k-mers loaded (<c>Loaded N k-mer</c>).</param>
/// <param name="Erode">Effective <c>-e</c>.</param>
/// <param name="ErodeStrand">Effective <c>-E</c>.</param>
/// <param name="Coverage">Effective <c>-c</c>.</param>
/// <param name="Stats">Contig statistics (QUAST definition; a read is assembled when one of its k-mers lies in a contig).</param>
public sealed record AbyssAssemblyResult(IReadOnlyList<AbyssContig> Contigs, int LoadedKmers, int Erode, int ErodeStrand, double Coverage, SequenceAssembler.AssemblyResult Stats)
{
    /// <summary>The popped bubbles as the <c>-s</c> file holds them: <c>&gt;Nx length coverage</c> (N = bubble number, x = A, B, C by decreasing coverage) and the branch sequence.</summary>
    public string Bubbles { get; init; } = "";

    /// <summary>The <c>--coverage-hist</c> file: k-mer multiplicity and number of distinct k-mers, ascending.</summary>
    public IReadOnlyList<KeyValuePair<int, long>> CoverageHistogram { get; init; } = [];

    /// <summary>The <c>-g</c> dot graph (empty without <see cref="AbyssAssemblyOptions.WriteGraph"/>).</summary>
    public string Graph { get; init; } = "";
}

public static partial class SequenceAssembler
{
    /// <summary>
    /// ABySS 2.3.7 <c>ABYSS -k K [-e -E -t -c --kc -b --SS]</c>: loads the distinct k-mers of the reads (k-mers with a non-ACGT symbol are skipped,
    /// reads shorter than k ignored), derives the coverage parameters from the k-mer histogram, builds the adjacency (all (k−1)-overlaps of the k-mer
    /// set), erodes the ends of blunt contigs, trims tips (rounds of 1, 2, 4, … &lt; t, then t until nothing is removed), removes contigs of mean
    /// coverage below <c>c</c> (branch points split first) and re-erodes/re-trims, pops bubbles (up to 3 branches shorter than <c>b − k + 1</c> k-mers
    /// that re-join; the branch of highest summed multiplicity survives, ties to the later branch), splits at branch points and spells the contigs
    /// (each strand pair once). The binary visits its k-mers in the iteration order of a google <c>sparse_hash_map</c> keyed by the first-seen
    /// orientation of each k-mer and hashed with CityHash64; that order (which decides the contig order and ids, the orientation of single-k-mer
    /// contigs and which of two overlapping bubbles is popped first) is reproduced for the single-process <c>ABYSS</c> (not for <c>ABYSS-P</c>).
    /// </summary>
    /// <param name="reads">The reads (case folded; <c>N</c> or any non-ACGT symbol skips the k-mers covering it).</param>
    /// <param name="k">The k-mer size (2..192 accepted).</param>
    /// <param name="options">Options; null = binary defaults.</param>
    /// <param name="readIds">Read names (only used by <see cref="AbyssAssemblyOptions.StrandSpecific"/>: a name ending in <c>/1</c> is reverse complemented).</param>
    public static AbyssAssemblyResult AssembleAbyss(
        IReadOnlyList<string> reads, int k, AbyssAssemblyOptions? options = null, IReadOnlyList<string>? readIds = null)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentOutOfRangeException.ThrowIfLessThan(k, 2);
        options ??= new AbyssAssemblyOptions();
        int singleKmer = options.SingleKmer;
        if (singleKmer < 0 || (singleKmer > 0 && k < 2L * singleKmer))
            throw new ArgumentOutOfRangeException(nameof(options), "abyss-paired-dbg requires 0 < K and k >= 2K (KmerPair::setLength).");
        if (options.WriteGraph && options.StrandSpecific)
            throw new ArgumentException("options: the -g graph cannot be written with --SS (the binary stops with a failed assertion).", nameof(options));
        var g = new AbyssGraph(k, options.StrandSpecific, singleKmer);
        for (int i = 0; i < reads.Count; i++)
        {
            string? r = reads[i];
            if (r == null || r.Length < k) continue;
            r = r.ToUpperInvariant();
            if (options.StrandSpecific && readIds != null && i < readIds.Count && readIds[i] is { Length: > 2 } id && id.EndsWith("/1", StringComparison.Ordinal))
                r = ReverseComplementAbyss(r);
            g.LoadRead(r);
        }
        var db = options.Db;
        db?.Add("reversedReads", options.DbFirstFile.Reversed);
        db?.Add("totalDiscardedReads", options.DbFirstFile.Discarded);
        db?.Add("loadedKmer", g.Count);
        g.InitialiseHashOrder(options.MpiOneProcess);
        if (g.Count == 0) return new AbyssAssemblyResult(Array.Empty<AbyssContig>(), 0, 0, 0, 0, CalculateStats(Array.Empty<string>(), reads.Count, 0));
        int loaded = g.Count;

        var (erode, erodeStrand, coverage) = g.SetCoverageParameters(options);
        if (g.Converged is { } converged)
        {
            db?.Add("coverageThreshold", converged.Threshold);
            db?.Add("medianKcoverage", converged.Median);
            db?.Add("restruction", converged.Size);
        }

        if (options.MinKmerMultiplicity > 0)
        {
            g.ApplyKmerCoverageThreshold(options.MinKmerMultiplicity);
            g.Cleanup();
        }
        g.GenerateAdjacency();
        if (g.EdgesGenerated > 0) db?.Add("EdgesGenerated", g.EdgesGenerated);
        if (singleKmer > 0 && k == 2 * singleKmer && !options.MpiOneProcess) g.RemoveInconsistentPairedEdges(); // only abyss.cc calls it, not ABYSS-P
        double effectiveCoverage = coverage;
        int trimLen = options.TrimLength ?? k;
        int bubbleLen = options.BubbleLength ?? 3 * k;
        if (bubbleLen != 0 && bubbleLen <= k) throw new ArgumentOutOfRangeException(nameof(options), "The bubble length must exceed k (ABySS: bubbleLen == 0 || bubbleLen > kmerSize).");

        while (true)
        {
            if (erode > 0)
            {
                int before = g.LiveCount;
                g.ErodeEnds(erode, erodeStrand);
                if (!options.MpiOneProcess || g.LiveCount != before) g.Cleanup();
            }
            g.PerformTrim(trimLen);
            if (!options.MpiOneProcess || coverage > 0) g.Cleanup();
            if (coverage > 0)
            {
                g.MarkAmbiguous();
                g.Assemble(coverage, write: false);
                g.SplitAmbiguous();
                g.WipeMarks();
                g.Cleanup();
                coverage = 0;
                continue;
            }
            break;
        }
        if (bubbleLen > 0) g.PopBubbles(bubbleLen, discoverFirst: options.MpiOneProcess);
        if (db != null && (bubbleLen > 0 || options.MpiOneProcess))
        {
            db.Add("totalErodedTips", g.Eroded);
            db.Add("totalPrunedTips", g.Pruned);
            // ABYSS-P records the low-coverage and split counts only in the stages that make them
            if (!options.MpiOneProcess || effectiveCoverage > 0)
            {
                db.Add("totalLowCovCntg", g.LowCoverageContigs);
                db.Add("totalLowCovKmer", g.LowCoverageKmers);
                db.Add("totalSplitAmbg", g.Split);
            }

            if (bubbleLen > 0) db.Add("poppedBubbles", g.Popped);
        }

        string graph = options.WriteGraph ? g.WriteDotGraph() : "";
        g.MarkAmbiguous();
        db?.Add("finalAmbgVertices", g.AmbiguousVertices);
        var contigs = g.Assemble(0, write: true);
        db?.Add("assembledKmerNum", g.AssembledKmers);
        db?.Add("assembledCntg", contigs.Count);
        if (!options.BinaryContigOrder) contigs.Sort((a, b) => string.CompareOrdinal(a.Sequence, b.Sequence));
        var sequences = contigs.Select(c => c.Sequence).ToList();
        var upper = reads.Select(r => r?.ToUpperInvariant()).ToList();
        var stats = CalculateStats(sequences, reads.Count, CountReadsInContigs(upper, sequences, k, !options.StrandSpecific));
        return new AbyssAssemblyResult(contigs, loaded, erode, erodeStrand, effectiveCoverage, stats) { Bubbles = g.Bubbles, CoverageHistogram = g.Histogram, Graph = graph };
    }

    private static string ReverseComplementAbyss(string s)
    {
        var a = new char[s.Length];
        for (int i = 0; i < s.Length; i++)
            a[s.Length - 1 - i] = s[i] switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', var c => c };
        return new string(a);
    }

    private sealed class AbyssGraph
    {
        private const int Sense = 0, Antisense = 1;
        private const int FlagMarkSense = 1, FlagMarkAntisense = 2, FlagDelete = 4;
        private const int CoverageMax = 32767;

        private readonly int k;         // the vertex span (V::length())
        private readonly int pair;      // abyss-paired-dbg -K (0 = plain k-mers)
        private readonly int symbols;   // extension alphabet: 4 bases, or 16 dinucleotides (first | second << 2)
        private readonly bool ss;
        private readonly Dictionary<string, int> index = new(StringComparer.Ordinal);
        private readonly List<string> seq = new();     // the first-seen orientation (the binary's hash key)
        private readonly List<int[]> mult = new();      // per strand, relative to the canonical orientation
        private readonly List<int[]> ext = new();       // symbol sets, [Sense, Antisense], canonical orientation
        private readonly List<int> flags = new();
        private Action<int>? observer;

        // A k-mer pair is held as the concatenation of its two K-mers: the reverse complement, the order and the equality of the string are those of KmerPair.
        public AbyssGraph(int k, bool ss, int pair = 0) { this.k = k; this.ss = ss; this.pair = pair; symbols = pair > 0 ? 16 : 4; }

        private readonly System.Text.StringBuilder bubbles = new();
        private int bubbleId;
        public string Bubbles => bubbles.ToString();
        public IReadOnlyList<KeyValuePair<int, long>> Histogram { get; private set; } = [];

        public int Count => seq.Count;

        // the counters of --db
        public (long Threshold, long Median, long Size)? Converged { get; private set; }
        public long EdgesGenerated { get; private set; }
        public long Eroded { get; private set; }
        public long Pruned { get; private set; }
        public long LowCoverageContigs { get; private set; }
        public long LowCoverageKmers { get; private set; }
        public long Split { get; private set; }
        public long AmbiguousVertices { get; private set; }
        public long Popped => bubbleId;
        public long AssembledKmers { get; private set; }

        // ---- k-mer helpers (oriented k-mers are strings; bases index A=0 C=1 G=2 T=3) ----
        private static int BaseIndex(char c) => c switch { 'A' => 0, 'C' => 1, 'G' => 2, _ => 3 };
        private int CompSymbol(int x) => pair > 0 ? (3 - (x >> 2)) | ((3 - (x & 3)) << 2) : 3 - x;
        private int CompSet(int s)
        {
            int o = 0;
            for (int x = 0; x < symbols; x++)
                if ((s & (1 << x)) != 0) o |= 1 << CompSymbol(x);
            return o;
        }
        private static bool HasExt(int s) => s > 0;
        private static bool Ambiguous(int s) => s > 0 && (s & (s - 1)) > 0;
        private static string Rc(string s) => ReverseComplementAbyss(s);

        private string Canonical(string kmer)
        {
            if (ss) return kmer;
            string rc = Rc(kmer);
            return string.CompareOrdinal(kmer, rc) <= 0 ? kmer : rc;
        }

        private static bool IsPalindrome(string kmer) => kmer.Length % 2 == 0 && kmer == Rc(kmer);

        private bool IsPalindrome(string kmer, int dir)
        {
            if (pair == 0 && k % 2 == 0) return false;
            int n = pair > 0 ? pair : k; // KmerPair::isPalindrome(dir) compares the overlap of the first k-mer with the reverse complement of the second
            string rc = Rc(kmer);
            return dir == Sense
                ? string.CompareOrdinal(kmer, 1, rc, 0, n - 1) == 0
                : string.CompareOrdinal(kmer, 0, rc, 1, n - 1) == 0;
        }

        /// <summary>Shift out one symbol in <paramref name="dir"/> and put <paramref name="x"/> at the new end; returns the neighbour.</summary>
        private string Shift(string kmer, int dir, int x)
        {
            if (pair == 0) return dir == Sense ? string.Concat(kmer.AsSpan(1), "ACGT".AsSpan(x, 1)) : string.Concat("ACGT".AsSpan(x, 1), kmer.AsSpan(0, kmer.Length - 1));
            return string.Create(2 * pair, (kmer, dir, x, pair), static (s, t) =>
            {
                for (int half = 0; half < 2; half++)
                {
                    var from = t.kmer.AsSpan(half * t.pair, t.pair);
                    var to = s.Slice(half * t.pair, t.pair);
                    char c = "ACGT"[(t.x >> (2 * half)) & 3];
                    if (t.dir == Sense) { from[1..].CopyTo(to); to[^1] = c; }
                    else { from[..^1].CopyTo(to[1..]); to[0] = c; }
                }
            });
        }

        private int ShiftedOut(string kmer, int dir)
        {
            int end = dir == Sense ? 0 : kmer.Length - 1;
            if (pair == 0) return BaseIndex(kmer[end]);
            int first = dir == Sense ? 0 : pair - 1, second = dir == Sense ? pair : kmer.Length - 1;
            return BaseIndex(kmer[first]) | (BaseIndex(kmer[second]) << 2);
        }

        private int Find(string kmer, out bool rc)
        {
            if (!index.TryGetValue(Canonical(kmer), out int i))
            {
                rc = false;
                return -1;
            }
            rc = !ss && seq[i] != kmer;
            return i;
        }

        // ---- loading ----
        public void LoadRead(string read)
        {
            bool good = true;
            foreach (char c in read) if (c is not ('A' or 'C' or 'G' or 'T')) { good = false; break; }
            for (int i = 0; i + k <= read.Length; i++)
            {
                if (!good)
                {
                    bool ok = true;
                    foreach (char c in read.AsSpan(i, k)) if (c is not ('A' or 'C' or 'G' or 'T')) { ok = false; break; }
                    if (!ok) continue;
                }
                Add(pair == 0 ? read.Substring(i, k) : string.Concat(read.AsSpan(i, pair), read.AsSpan(i + k - pair, pair)));
            }
        }

        private void Add(string kmer)
        {
            string c = Canonical(kmer);
            if (index.TryGetValue(c, out int i))
            {
                int strand = !ss && seq[i] != kmer ? Antisense : Sense;
                mult[i][strand] = Math.Min(mult[i][strand] + 1, CoverageMax);
            }
            else
            {
                index[c] = seq.Count;
                seq.Add(kmer);
                mult.Add(new[] { 1, 0 });
                ext.Add(new int[2]);
                flags.Add(0);
            }
        }

        private int Mult(int i) => mult[i][0] + mult[i][1];
        private bool Deleted(int i) => (flags[i] & FlagDelete) != 0;
        private bool Marked(int i, int sense) => (flags[i] & (sense == Sense ? FlagMarkSense : FlagMarkAntisense)) != 0;

        /// <summary>Extensions of the canonical vertex as seen in the orientation of <paramref name="kmer"/>.</summary>
        private (int fwd, int rev) ExtView(int i, bool rc) => rc ? (CompSet(ext[i][Antisense]), CompSet(ext[i][Sense])) : (ext[i][Sense], ext[i][Antisense]);

        private void SetFlag(string kmer, int flag)
        {
            int i = Find(kmer, out bool rc);
            if (rc)
            {
                int o = flag & FlagDelete;
                if ((flag & FlagMarkSense) != 0) o |= FlagMarkAntisense;
                if ((flag & FlagMarkAntisense) != 0) o |= FlagMarkSense;
                flag = o;
            }
            flags[i] |= flag;
        }

        private void Mark(string kmer, int sense) => SetFlag(kmer, sense == Sense ? FlagMarkSense : FlagMarkAntisense);

        public void WipeMarks()
        {
            for (int i = 0; i < flags.Count; i++) flags[i] &= ~(FlagMarkSense | FlagMarkAntisense);
        }

        // ---- hash table order (google sparse_hash_map, Assembly/DBG.h SequenceCollectionHash) ----
        private int[] order = [];       // the live entries in bucket order
        private long buckets;

        /// <summary>The table after loading: 2^30 buckets (<c>rehash(1&lt;&lt;29)</c>), maximum load 0.4, minimum load 0.2, then <c>shrink()</c> (ABYSS-P: 2^31 buckets).</summary>
        public void InitialiseHashOrder(bool mpi)
        {
            buckets = mpi ? 1L << 31 : 1L << 30; // ABYSS-P: rehash(2^30) at the default maximum load gives 2^31 buckets
            var entries = Enumerable.Range(0, seq.Count).ToArray();
            order = Place(entries, buckets);
            ShrinkHashTable();
        }

        /// <summary><c>cleanup()</c>: erases the deleted k-mers and shrinks the table.</summary>
        public void Cleanup()
        {
            order = order.Where(i => !Deleted(i)).ToArray();
            ShrinkHashTable();
        }

        /// <summary><c>maybe_shrink</c> + <c>move_from</c> of sparsehashtable.h.</summary>
        private void ShrinkHashTable()
        {
            const float minLoad = 0.2f, maxLoad = 0.4f;
            long n = order.Length;
            if (!(n < (long)(buckets * minLoad) && buckets > 32)) return;
            long size = buckets / 2;
            while (size > 32 && n < (long)(size * minLoad)) size /= 2;
            long wanted = 4;
            while (wanted < size || n >= (long)(wanted * maxLoad)) wanted *= 2;
            buckets = wanted;
            order = Place(order, buckets);
        }

        /// <summary>Inserts the entries, in the given order, into an empty table with quadratic probing and returns them in bucket order.</summary>
        private int[] Place(int[] entries, long size)
        {
            var taken = new HashSet<long>(entries.Length * 2);
            var position = new long[entries.Length];
            var result = new int[entries.Length];
            for (int e = 0; e < entries.Length; e++)
            {
                string key = seq[entries[e]];
                ulong hash = pair == 0 ? AbyssKmerHash(key) : AbyssKmerHash(key[..pair]) ^ AbyssKmerHash(key[pair..]);
                long bucket = (long)(hash & (ulong)(size - 1));
                long probes = 0;
                while (!taken.Add(bucket)) bucket = (bucket + ++probes) & (size - 1);
                position[e] = bucket;
                result[e] = entries[e];
            }
            Array.Sort(position, result);
            return result;
        }

        // ---- coverage ----
        public (int erode, int erodeStrand, float coverage) SetCoverageParameters(AbyssAssemblyOptions o)
        {
            var h = new SortedDictionary<int, long>();
            for (int i = 0; i < seq.Count; i++)
            {
                int m = Mult(i);
                h[m] = h.GetValueOrDefault(m) + 1;
            }
            Histogram = h.ToList();
            float minCov = CalculateCoverageThreshold(h);
            if (minCov > 0)
            {
                int low = (int)MathF.Round(minCov, MidpointRounding.AwayFromZero);
                var trimmed = new SortedDictionary<int, long>(h.Where(kv => kv.Key >= low).ToDictionary(kv => kv.Key, kv => kv.Value));
                Converged = (low, Percentile(trimmed, 0.5f), trimmed.Values.Sum());
            }

            if (minCov < 2) minCov = 2;
            int erode = o.Erode ?? (int)MathF.Round(minCov, MidpointRounding.AwayFromZero);
            int erodeStrand = o.ErodeStrand ?? (minCov <= 2 ? 0 : 1);
            float coverage = o.Coverage.HasValue ? (float)o.Coverage.Value : minCov;
            return (erode, erodeStrand, coverage);
        }

        private static float CalculateCoverageThreshold(SortedDictionary<int, long> h)
        {
            float cov = FirstLocalMinimum(h);
            for (int iteration = 0; iteration < 100; iteration++)
            {
                int low = (int)MathF.Round(cov, MidpointRounding.AwayFromZero);
                var trimmed = new SortedDictionary<int, long>();
                foreach (var kv in h) if (kv.Key >= low) trimmed[kv.Key] = kv.Value;
                int median = Percentile(trimmed, 0.5f);
                float cov1 = (float)Math.Sqrt((uint)median);
                if (cov1 == cov) return cov;
                cov = cov1;
            }
            return 0;
        }

        private static int Maximum(SortedDictionary<int, long> h) => h.Count == 0 ? 0 : h.Keys.Max();

        private static int Percentile(SortedDictionary<int, long> h, float p)
        {
            long total = 0;
            foreach (var kv in h) total += kv.Value;
            long x = (long)MathF.Ceiling(p * total);
            long n = 0;
            foreach (var kv in h)
            {
                n += kv.Value;
                if (n >= x) return kv.Key;
            }
            return Maximum(h);
        }

        private static int FirstLocalMinimum(SortedDictionary<int, long> h)
        {
            const int smoothing = 4;
            var e = h.ToList();
            int min = 0, count = 0;
            for (int i = 0; i < e.Count; i++)
            {
                if (e[i].Value <= e[min].Value) { min = i; count = 0; }
                else if (++count >= smoothing) break;
            }
            return e[min].Key == Maximum(h) ? 0 : e[min].Key;
        }

        public void ApplyKmerCoverageThreshold(int kc)
        {
            for (int i = 0; i < seq.Count; i++)
                if (Mult(i) < kc) flags[i] |= FlagDelete;
        }

        // ---- adjacency ----
        public void GenerateAdjacency()
        {
            for (int i = 0; i < seq.Count; i++)
            {
                if (Deleted(i)) continue;
                string u = seq[i];
                for (int dir = Sense; dir <= Antisense; dir++)
                {
                    int adj = ShiftedOut(u, dir);
                    for (int b = 0; b < symbols; b++)
                    {
                        string test = Shift(u, dir, b);
                        if (SetBaseExtension(test, 1 - dir, adj)) EdgesGenerated++;
                    }
                }
            }
        }

        private bool SetBaseExtension(string kmer, int dir, int b)
        {
            int i = Find(kmer, out bool rc);
            if (i < 0) return false;
            if (ss) { ext[i][dir] |= 1 << b; return !Deleted(i); }
            bool pal = IsPalindrome(kmer);
            if (!rc || pal) ext[i][dir] |= 1 << b;
            if (rc || pal) ext[i][1 - dir] |= 1 << CompSymbol(b);
            return !Deleted(i); // the k-mers deleted by --kc are no longer in the binary's table
        }

        private void RemoveExtension(string kmer, int dir, int set)
        {
            int i = Find(kmer, out bool rc);
            if (ss) ext[i][dir] &= ~set;
            else
            {
                bool pal = IsPalindrome(kmer);
                if (!rc || pal) ext[i][dir] &= ~set;
                if (rc || pal) ext[i][1 - dir] &= ~CompSet(set);
            }
            observer?.Invoke(i);
        }

        private void RemoveSequenceAndExtensions(string kmer, (int fwd, int rev) extView)
        {
            int i = Find(kmer, out _);
            flags[i] |= FlagDelete;
            RemoveExtensionsToSequence(kmer, extView, Sense);
            RemoveExtensionsToSequence(kmer, extView, Antisense);
        }

        private void RemoveExtensionsToSequence(string kmer, (int fwd, int rev) extView, int dir)
        {
            int set = dir == Sense ? extView.fwd : extView.rev;
            int outBase = ShiftedOut(kmer, dir);
            for (int b = 0; b < symbols; b++)
                if ((set & (1 << b)) != 0)
                    RemoveExtension(Shift(kmer, dir, b), 1 - dir, 1 << outBase);
        }

        private void RemoveSequenceAndExtensions(int i) => RemoveSequenceAndExtensions(seq[i], ExtView(i, false));

        /// <summary><c>removePairedDBGInconsistentEdges</c> (only for k = 2K): an edge u → v needs the first base of the second k-mer of u to be the last base of the first k-mer of v.</summary>
        public void RemoveInconsistentPairedEdges()
        {
            for (int i = 0; i < seq.Count; i++)
            {
                if (Deleted(i)) continue;
                string u = seq[i];
                for (int x = 0; x < 16; x++)
                {
                    if ((x & 3) != BaseIndex(u[pair])) ext[i][Sense] &= ~(1 << x);
                    if ((x >> 2) != BaseIndex(u[pair - 1])) ext[i][Antisense] &= ~(1 << x);
                }
            }
        }

        // ---- -g (Assembly/DotWriter.h) ----
        public string WriteDotGraph()
        {
            var sb = new System.Text.StringBuilder();
            sb.Append("digraph g {\ngraph [k=").Append(k).Append("]\nedge [d=").Append(-(k - 1)).Append("]\n");
            // vertex_iterator: every table entry in both orientations; the second occurrence of a palindrome is skipped
            var vertices = new List<(int Index, string Kmer)>(2 * order.Length);
            foreach (int i in order)
            {
                if (Deleted(i)) continue;
                vertices.Add((i, seq[i]));
                if (!IsPalindrome(seq[i])) vertices.Add((i, Rc(seq[i])));
            }

            var names = new Dictionary<string, string>(StringComparer.Ordinal);
            int id = 0;
            foreach (var (_, u) in vertices)
            {
                if (ContiguousIn(u)) continue;
                int n = 0;
                long coverage = 0;
                string v = u;
                for (; ContiguousOut(v); v = Neighbours(v, Sense)[0])
                {
                    n++;
                    coverage += Mult(Find(v, out _));
                }

                n++;
                coverage += Mult(Find(v, out _));
                string vrc = Rc(v);
                if (string.CompareOrdinal(vrc, u) < 0) continue;
                string uname = id + "+", vname = id + "-";
                id++;
                Find(u, out bool rc);
                if (rc) (uname, vname) = (vname, uname);
                names[u] = uname;
                if (u != vrc) names[vrc] = vname;
                int length = n + k - 1;
                sb.Append('"').Append(uname).Append("\" [l=").Append(length).Append(" C=").Append(coverage).Append("]\n")
                  .Append('"').Append(vname).Append("\" [l=").Append(length).Append(" C=").Append(coverage).Append("]\n");
            }

            static string Complement(string name) => name[..^1] + (name[^1] == '+' ? '-' : '+');
            void WriteEdges(string u, string uname)
            {
                var targets = Neighbours(u, Sense);
                if (targets.Count == 0) return;
                sb.Append('"').Append(uname).Append("\" -> {");
                foreach (string v in targets)
                {
                    string vname = names[v];
                    sb.Append(" \"").Append(vname).Append('"');
                    if (IsPalindrome(v)) sb.Append(" \"").Append(Complement(vname)).Append('"');
                }

                sb.Append(" }\n");
            }

            foreach (var (_, u) in vertices)
            {
                if (ContiguousOut(u)) continue;
                string uname = Complement(names[Rc(u)]);
                WriteEdges(u, uname);
                if (IsPalindrome(u)) WriteEdges(u, Complement(uname));
            }

            return sb.Append("}\n").ToString();
        }

        private List<string> Neighbours(string kmer, int dir)
        {
            int i = Find(kmer, out bool rc);
            var (fwd, rev) = ExtView(i, rc);
            int set = dir == Sense ? fwd : rev;
            var result = new List<string>();
            for (int x = 0; x < symbols; x++)
                if ((set & (1 << x)) != 0) result.Add(Shift(kmer, dir, x));
            return result;
        }

        private bool ContiguousOut(string u)
        {
            var targets = Neighbours(u, Sense);
            return targets.Count == 1 && Neighbours(targets[0], Antisense).Count == 1
                && !IsPalindrome(u) && !IsPalindrome(u, Sense) && !IsPalindrome(targets[0]);
        }

        private bool ContiguousIn(string u)
        {
            var sources = Neighbours(u, Antisense);
            return sources.Count == 1 && Neighbours(sources[0], Sense).Count == 1
                && !IsPalindrome(u) && !IsPalindrome(u, Antisense) && !IsPalindrome(sources[0]);
        }

        // ---- erode ----
        public void ErodeEnds(int erode, int erodeStrand)
        {
            var queue = new Queue<int>(order);
            void TryErode(int i)
            {
                if (Deleted(i)) return;
                if (HasExt(ext[i][Sense]) && HasExt(ext[i][Antisense])) return;
                if (Mult(i) < erode || mult[i][Sense] < erodeStrand || mult[i][Antisense] < erodeStrand)
                    RemoveSequenceAndExtensions(i);
            }
            observer = i => queue.Enqueue(i);
            int before = LiveCount;
            while (queue.Count > 0) TryErode(queue.Dequeue());
            Eroded += before - LiveCount;
            observer = null;
        }

        // ---- trim ----
        private enum Contiguity { Island, Endpoint, Contiguous }

        private Contiguity CheckContiguity(int i, out int outDir, bool considerMarks)
        {
            outDir = Sense;
            bool child = HasExt(ext[i][Sense]) && !(considerMarks && Marked(i, Sense));
            bool parent = HasExt(ext[i][Antisense]) && !(considerMarks && Marked(i, Antisense));
            if (!child && !parent) return Contiguity.Island;
            if (!child) { outDir = Antisense; return Contiguity.Endpoint; }
            if (!parent) { outDir = Sense; return Contiguity.Endpoint; }
            return Contiguity.Contiguous;
        }

        private enum BranchState { Active, NoExt, AmbiSame, AmbiOpp, TooLong }

        private sealed class Branch
        {
            public readonly List<(string kmer, int mult, int fwd, int rev)> Data = new();
            public int Dir;
            public BranchState State = BranchState.Active;
            public Branch(int dir) { Dir = dir; }
            public Branch Copy() { var b = new Branch(Dir) { State = State }; b.Data.AddRange(Data); return b; }
            public bool IsTooLong(uint maxLength) => (uint)Data.Count > maxLength;
            public long Multiplicity()
            {
                long t = 0;
                foreach (var d in Data) t += d.mult;
                return t;
            }
        }

        private (int mult, int fwd, int rev) GetSeqData(string kmer)
        {
            int i = Find(kmer, out bool rc);
            var (f, r) = ExtView(i, rc);
            return (Mult(i), f, r);
        }

        private bool ExtendBranch(Branch br, ref string kmer, int extSet)
        {
            if (!HasExt(extSet)) { br.State = BranchState.NoExt; return false; }
            if (Ambiguous(extSet)) { br.State = BranchState.AmbiSame; return false; }
            int b = 0;
            while ((extSet & (1 << b)) == 0) b++;
            kmer = Shift(kmer, br.Dir, b);
            return true;
        }

        private bool ProcessLinearExtension(Branch br, ref string cur, int mult, int fwd, int rev, uint maxLength, bool addKmer = true)
        {
            bool stopAtPalindromes = !ss && maxLength == uint.MaxValue;
            int dir = br.Dir;
            int extDir = dir == Sense ? fwd : rev;
            int extOpp = dir == Sense ? rev : fwd;
            if (br.IsTooLong(maxLength)) { br.State = BranchState.TooLong; return false; }
            if (Ambiguous(extOpp)) { br.State = BranchState.AmbiOpp; return false; }
            if (stopAtPalindromes && IsPalindrome(cur)) { br.State = BranchState.AmbiSame; return false; }
            if (addKmer) br.Data.Add((cur, mult, fwd, rev));
            if (br.IsTooLong(maxLength)) { br.State = BranchState.TooLong; return false; }
            if (stopAtPalindromes && IsPalindrome(cur, dir)) { br.State = BranchState.AmbiSame; return false; }
            return ExtendBranch(br, ref cur, extDir);
        }

        public void PerformTrim(int trimLen)
        {
            if (trimLen == 0) return;
            for (int trim = 1; trim < trimLen; trim *= 2) Pruned += TrimSequences((uint)trim);
            int removed;
            do
            {
                removed = TrimSequences((uint)trimLen);
                Pruned += removed;
            }
            while (removed > 0); // rounds repeat until nothing is trimmed
        }

        private int TrimSequences(uint maxBranchCull)
        {
            int removed = 0;
            var marked = new List<int>();
            foreach (int i in order)
            {
                if (Deleted(i)) continue;
                var status = CheckContiguity(i, out int dir, false);
                if (status == Contiguity.Contiguous) continue;
                if (status == Contiguity.Island) { marked.Add(i); removed++; continue; }
                var br = new Branch(dir);
                string cur = seq[i];
                while (br.State == BranchState.Active)
                {
                    var (m, f, r) = GetSeqData(cur);
                    ProcessLinearExtension(br, ref cur, m, f, r, maxBranchCull);
                }
                if (br.State is BranchState.NoExt or BranchState.AmbiOpp)
                {
                    foreach (var d in br.Data) marked.Add(Find(d.kmer, out _));
                    removed++;
                }
            }
            // removeMarked: every marked k-mer is removed once (the branch may be marked from both ends).
            var done = new HashSet<int>();
            foreach (int i in marked)
                if (done.Add(i) && !Deleted(i)) RemoveSequenceAndExtensions(i);
            return removed;
        }

        // ---- split ambiguous ----
        public void MarkAmbiguous()
        {
            AmbiguousVertices = 0;
            foreach (int i in order)
            {
                if (Deleted(i)) continue;
                string u = seq[i];
                if (!ss && IsPalindrome(u))
                {
                    flags[i] |= FlagMarkSense | FlagMarkAntisense;
                    AmbiguousVertices += 2;
                    MarkNeighbours(i, Sense);
                }
                else
                {
                    for (int sense = Sense; sense <= Antisense; sense++)
                        if (Ambiguous(ext[i][sense]) || (!ss && IsPalindrome(u, sense)))
                        {
                            flags[i] |= sense == Sense ? FlagMarkSense : FlagMarkAntisense;
                            AmbiguousVertices++;
                            MarkNeighbours(i, sense);
                        }
                }
            }
        }

        private void MarkNeighbours(int i, int sense)
        {
            string u = seq[i];
            for (int b = 0; b < symbols; b++)
                if ((ext[i][sense] & (1 << b)) != 0)
                    Mark(Shift(u, sense, b), 1 - sense);
        }

        public void SplitAmbiguous()
        {
            foreach (int i in order)
            {
                if (!Deleted(i)) continue;
                for (int sense = Sense; sense <= Antisense; sense++)
                    if (Marked(i, sense))
                    {
                        RemoveExtensionsToSequence(seq[i], ExtView(i, false), sense);
                        Split++;
                    }
            }
        }

        // ---- assemble ----
        public List<AbyssContig> Assemble(float coverageCutoff, bool write)
        {
            var output = new List<AbyssContig>();
            foreach (int i in order)
            {
                if (Deleted(i)) continue;
                var status = CheckContiguity(i, out int dir, true);
                if (status == Contiguity.Contiguous) continue;
                var br = new Branch(dir);
                if (status == Contiguity.Island)
                {
                    br.Data.Add((seq[i], Mult(i), ext[i][Sense], ext[i][Antisense]));
                    br.State = BranchState.NoExt;
                    AssembleContig(br, coverageCutoff, write, output);
                    continue;
                }
                string cur = seq[i];
                br.Data.Add((cur, Mult(i), ext[i][Sense], ext[i][Antisense]));
                ExtendBranch(br, ref cur, ext[i][dir]);
                while (br.State == BranchState.Active)
                {
                    var (m, f, r) = GetSeqData(cur);
                    ProcessLinearExtension(br, ref cur, m, f, r, uint.MaxValue);
                }
                if ((ss && br.Dir == Sense) || (!ss && IsCanonicalBranch(br)))
                    AssembleContig(br, coverageCutoff, write, output);
            }
            return output;
        }

        private static bool IsCanonicalBranch(Branch br)
        {
            string first = br.Data[0].kmer, last = br.Data[^1].kmer;
            if (br.Dir == Sense) last = Rc(last); else first = Rc(first);
            return string.CompareOrdinal(first, last) < 0;
        }

        /// <summary><c>branchRecordToStr</c> of PairedDBG/BranchRecord.h: the first pair with the gap as <c>N</c>, then one base of each k-mer per step; a disagreement gives the ambiguity code of both.</summary>
        private string SpellPaired(Branch br)
        {
            int n = br.Data.Count;
            var s = new char[k + n - 1];
            Array.Fill(s, 'N');
            string first = br.Dir == Sense ? br.Data[0].kmer : br.Data[^1].kmer;
            first.AsSpan(0, pair).CopyTo(s);
            first.AsSpan(pair).CopyTo(s.AsSpan(k - pair));
            for (int j = 1; j < n; j++)
            {
                string kmer = (br.Dir == Sense ? br.Data[j] : br.Data[n - 1 - j]).kmer;
                int a = pair + j - 1;
                char x = kmer[pair - 1];
                s[a] = s[a] == 'N' || s[a] == x ? x : AbyssAmbiguityOr(s[a], x);
                s[k + j - 1] = kmer[^1];
            }
            return new string(s);
        }

        private string Spell(Branch br)
        {
            if (pair > 0) return SpellPaired(br);
            var sb = new System.Text.StringBuilder();
            if (br.Dir == Sense)
            {
                sb.Append(br.Data[0].kmer);
                for (int i = 1; i < br.Data.Count; i++) sb.Append(br.Data[i].kmer[^1]);
            }
            else
            {
                sb.Append(br.Data[^1].kmer);
                for (int i = br.Data.Count - 2; i >= 0; i--) sb.Append(br.Data[i].kmer[^1]);
            }
            return sb.ToString();
        }

        private void AssembleContig(Branch br, float coverageCutoff, bool write, List<AbyssContig> output)
        {
            long kmerCount = br.Multiplicity();
            if (write) output.Add(new AbyssContig(Spell(br), kmerCount));
            float coverage = (float)kmerCount / br.Data.Count;
            if (write) AssembledKmers += br.Data.Count;
            if (coverageCutoff > 0 && coverage < coverageCutoff)
            {
                foreach (var d in br.Data) flags[Find(d.kmer, out _)] |= FlagDelete;
                LowCoverageContigs++;
                LowCoverageKmers += br.Data.Count;
            }
        }

        // ---- bubbles ----
        private sealed class BranchGroup
        {
            public readonly List<Branch> Branches = new();
            public readonly int Dir;
            private readonly int maxBranches;
            public bool NoExt;
            public int Status; // 0 active, 1 noext, 2 joined, 3 toolong, 4 toomany
            public BranchGroup(int dir, int maxBranches) { Dir = dir; this.maxBranches = maxBranches; }
            public void AddBranch(Branch original, string kmer)
            {
                if (Branches.Count < maxBranches)
                {
                    var b = original.Copy();
                    b.Data.Add((kmer, 1, 0, 0)); // VP(): multiplicity 1, no extension, until processed
                    Branches.Add(b);
                }
                else Status = 4;
            }
            public bool Exists(int i, string kmer)
            {
                foreach (var b in Branches)
                {
                    if (i < b.Data.Count && b.Data[i].kmer == kmer)
                        return true;
                }
                return false;
            }
            public int UpdateStatus(uint maxLength)
            {
                if (Status != 0) return Status;
                if (NoExt) return Status = 1;
                foreach (var b in Branches) if (b.IsTooLong(maxLength)) return Status = 3;
                string last = Branches[0].Data[^1].kmer;
                for (int i = 1; i < Branches.Count; i++)
                    if (Branches[i].Data[^1].kmer != last) return Status = 0;
                foreach (var b in Branches) b.Data.RemoveAt(b.Data.Count - 1);
                // sort_by_transform on (multiplicity, index) ascending, then reversed: highest multiplicity first, ties to the later index.
                var order = Enumerable.Range(0, Branches.Count).OrderBy(j => Branches[j].Multiplicity()).ThenBy(j => j).Reverse().ToList();
                var sorted = order.Select(j => Branches[j]).ToList();
                Branches.Clear();
                Branches.AddRange(sorted);
                return Status = 2;
            }
        }

        /// <summary>The k-mers that are not marked deleted.</summary>
        public int LiveCount => order.Count(i => !Deleted(i));

        public void PopBubbles(int bubbleLen, bool discoverFirst)
        {
            var discovered = new List<(int Origin, BranchGroup Group)>();
            const int maxNumBranches = 3;
            uint maxLength = (uint)(bubbleLen - k + 1);
            foreach (int i in order)
            {
                if (Deleted(i)) continue;
                var snapshot = (ext[i][Sense], ext[i][Antisense]);
                for (int dir = Sense; dir <= Antisense; dir++)
                {
                    int snapSet = dir == Sense ? snapshot.Item1 : snapshot.Item2;
                    if (!Ambiguous(snapSet)) continue;
                    var group = new BranchGroup(dir, maxNumBranches);
                    for (int b = 0; b < symbols; b++)
                        if ((snapSet & (1 << b)) != 0)
                            group.AddBranch(new Branch(dir), Shift(seq[i], dir, b));
                    bool stop = false;
                    while (!stop)
                    {
                        int numBranches = group.Branches.Count;
                        for (int j = 0; j < numBranches; j++)
                        {
                            string last = group.Branches[j].Data[^1].kmer;
                            var (m, f, r) = GetSeqData(last);
                            ProcessBranchGroupExtension(group, j, last, m, f, r, maxLength);
                        }
                        int status = group.UpdateStatus(maxLength);
                        if (status is 3 or 4 or 1) stop = true;
                        else if (status == 2)
                        {
                            if (discoverFirst) discovered.Add((i, group));
                            else
                            {
                                WriteBubble(group);
                                CollapseJoinedBranches(group);
                            }

                            stop = true;
                        }
                    }
                }
            }

            foreach (var (origin, group) in discovered)
            {
                if (Deleted(origin) || !Ambiguous(ext[origin][group.Dir])) continue;
                WriteBubble(group);
                CollapseJoinedBranches(group);
            }
        }

        private void WriteBubble(BranchGroup group)
        {
            bubbleId++;
            char allele = 'A';
            foreach (var branch in group.Branches)
            {
                string contig = Spell(branch);
                bubbles.Append('>').Append(bubbleId).Append(allele++).Append(' ').Append(contig.Length).Append(' ').Append(branch.Multiplicity()).Append('\n').Append(contig).Append('\n');
            }
        }

        private void ProcessBranchGroupExtension(BranchGroup group, int branchIndex, string kmer, int mult, int fwd, int rev, uint maxLength)
        {
            var branch = group.Branches[branchIndex];
            branch.Data[^1] = (kmer, mult, fwd, rev);
            int dir = group.Dir;
            int extDir = dir == Sense ? fwd : rev;
            int extOpp = dir == Sense ? rev : fwd;
            if (Ambiguous(extOpp))
            {
                if (branch.Data.Count < 2) { group.NoExt = true; return; }
                for (int b = 0; b < symbols; b++)
                {
                    if ((extOpp & (1 << b)) == 0) continue;
                    string nb = Shift(kmer, 1 - dir, b);
                    if (!group.Exists(branch.Data.Count - 2, nb)) { group.NoExt = true; return; }
                }
                if (dir == Sense) rev = 0; else fwd = 0;
            }
            if (Ambiguous(extDir))
            {
                var original = branch.Copy();
                bool first = true;
                for (int b = 0; b < symbols; b++)
                {
                    if ((extDir & (1 << b)) == 0) continue;
                    string nb = Shift(kmer, dir, b);
                    if (first) { branch.Data.Add((nb, 1, 0, 0)); first = false; }
                    else group.AddBranch(original, nb);
                }
                return;
            }
            string next = kmer;
            if (ProcessLinearExtension(branch, ref next, mult, fwd, rev, maxLength, false))
                branch.Data.Add((next, 1, 0, 0));
            else
                group.NoExt = true;
        }

        private void CollapseJoinedBranches(BranchGroup group)
        {
            var best = group.Branches[0];
            var doomed = new SortedDictionary<string, (int fwd, int rev)>(StringComparer.Ordinal);
            for (int j = 1; j < group.Branches.Count; j++)
                foreach (var d in group.Branches[j].Data)
                    doomed.TryAdd(d.kmer, (d.fwd, d.rev));
            foreach (var d in best.Data) doomed.Remove(d.kmer);
            foreach (var kv in doomed) RemoveSequenceAndExtensions(kv.Key, kv.Value);
        }
    }
}
