namespace Seqeron.Genomics.Chromosome;

// miniprot search layer (Li 2023, Bioinformatics 39(1):btad014; github.com/lh3/miniprot at master, read as text: sketch.c
// `mp_hash32_mask`, `mp_sketch_prot`, `mp_sketch_clean_orf`, `mp_sketch_nt4`; index.c `mp_idx_boff`, `mp_idx_block2pos`, `build_worker`,
// `build_bidx`; ntseq.c `mp_ntseq_get`; map.c `mp_map`, `mp_cal_max_occ`, `mp_refine_reg`; hit.c `mp_reg_gen_from_block`, `mp_sort_reg`,
// `mp_set_parent`, `mp_sync_regs`, `mp_select_sub`, `mp_select_multi_exon`, `mp_cal_max_ext`, `mp_collate_a`, `mp_cal_chn_sc_ungap`;
// align.c `mp_filter_seed` and the window sizing of `mp_align`; options.c defaults; ns_tab_aa13/ns_tab_codon13 of nasw-tab.c).
// The anchor chaining itself is ChainMiniprotAnchors (mp_chain). The index is an in-memory sorted array of (k-mer key, block) pairs: it
// holds exactly the pairs of miniprot's bucket arrays ki/kb (bucket = key, blocks ascending), without the 2^(4k-M)-entry bucket table.
public static partial class GenomeAssemblyAnalyzer
{
    private const string MiniprotAminoAcids = "ARNDCQEGHILKMFPSTWYV*X";
    private static readonly byte[] MiniprotAa2Reduced = [0, 2, 4, 4, 6, 5, 5, 8, 3, 10, 11, 2, 11, 12, 7, 1, 1, 13, 12, 10, 14, 15];

    private static readonly byte[] MiniprotAa13 = BuildMiniprotAa13();

    private static byte[] BuildMiniprotAa13()
    {
        var t = new byte[256];
        Array.Fill(t, (byte)15);
        for (int i = 0; i < MiniprotAminoAcids.Length; i++)
        {
            char c = MiniprotAminoAcids[i];
            t[c] = t[char.ToLowerInvariant(c)] = MiniprotAa2Reduced[i];
        }
        return t;
    }

    private static readonly System.Runtime.CompilerServices.ConditionalWeakTable<GeneticCode, byte[]> MiniprotCodonTables = new();

    /// <summary>ns_tab_codon: amino-acid index (order ARNDCQEGHILKMFPSTWYV*X) of the codon n1&lt;&lt;4|n2&lt;&lt;2|n3 under the code.</summary>
    private static byte[] MiniprotCodonTable(GeneticCode? code)
        => MiniprotCodonTables.GetValue(code ?? GeneticCode.Standard, c =>
        {
            const string bases = "ACGT";
            var t = new byte[64];
            for (int i = 0; i < 64; i++)
            {
                int idx = MiniprotAminoAcids.IndexOf(c.Translate(new string([bases[i >> 4], bases[(i >> 2) & 3], bases[i & 3]])));
                t[i] = (byte)(idx < 0 ? 21 : idx);
            }
            return t;
        });

    private static uint MiniprotHash32(uint key, uint mask)
    {
        key = (key + ~(key << 15)) & mask;
        key ^= key >> 10;
        key = (key + (key << 3)) & mask;
        key ^= key >> 6;
        key = (key + ~(key << 11)) & mask;
        key ^= key >> 16;
        return key;
    }

    private static void ValidateMiniprotSketch(int kmer, int modBit)
    {
        if (kmer is < 1 or > 7) throw new ArgumentOutOfRangeException(nameof(kmer), kmer, "k-mer length must be in [1, 7] (4 bits per reduced amino acid in 32 bits).");
        if (modBit is < 0 or > 28) throw new ArgumentOutOfRangeException(nameof(modBit), modBit, "modimizer bits must be in [0, 28].");
    }

    /// <summary>miniprot <c>mp_sketch_prot</c>: the sampled k-mers of a protein as <c>key &lt;&lt; 32 | position of the last residue</c>
    /// (reduced 13-letter alphabet, 4 bits per residue, hash, keep when the low <paramref name="modBit"/> bits of the hash are zero); stops, X and
    /// unknown letters break the k-mer. Entries are in protein order.</summary>
    public static IReadOnlyList<long> SketchMiniprotProtein(string protein, int kmer = 6, int modBit = 1)
    {
        ArgumentNullException.ThrowIfNull(protein);
        ValidateMiniprotSketch(kmer, modBit);
        var a = new List<long>();
        MiniprotSketchProtein(protein, kmer, modBit, a);
        return a;
    }

    private static void MiniprotSketchProtein(string seq, int kmer, int modBit, List<long> a)
    {
        uint x = 0, maskK = (1U << (kmer * 4)) - 1, maskMod = (1U << modBit) - 1;
        int l = 0;
        for (int i = 0; i < seq.Length; i++)
        {
            int c = seq[i] < 256 ? MiniprotAa13[seq[i]] : 15;
            if (c < 14)
            {
                x = ((x << 4) | (uint)c) & maskK;
                if (++l >= kmer)
                {
                    uint y = MiniprotHash32(x, maskK);
                    if ((y & maskMod) == 0)
                        a.Add((long)(y >> modBit) << 32 | (uint)i);
                }
            }
            else { x = 0; l = 0; }
        }
    }

    private static void MiniprotSketchCleanOrf(byte[] seq, byte[] codonTab, long st, long en, int kmer, int modBit, int bbit, long boff, List<long> a)
    {
        uint x = 0, maskK = (1U << (kmer * 4)) - 1, maskMod = (1U << modBit) - 1;
        int l = 0;
        for (long i = st; i < en; i += 3)
        {
            int codon = seq[i] << 4 | seq[i + 1] << 2 | seq[i + 2];
            x = ((x << 4) | MiniprotAa2Reduced[codonTab[codon]]) & maskK;
            if (++l >= kmer)
            {
                uint y = MiniprotHash32(x, maskK);
                if ((y & maskMod) == 0)
                    a.Add((long)(y >> modBit) << 32 | (((i + 2) >> bbit) + boff));
            }
        }
    }

    /// <summary><c>mp_sketch_nt4</c> on a 0..4 encoded sequence (A, C, G, T, other): the k-mers of the clean ORFs (stop-free stretches of at least
    /// <paramref name="minAaLen"/> codons in each of the three frames, broken at non-ACGT) as <c>key &lt;&lt; 32 | (last base &gt;&gt; bbit) + boff</c>,
    /// sorted, identical entries removed.</summary>
    private static List<long> MiniprotSketchNt4(byte[] seq, byte[] codonTab, int minAaLen, int kmer, int modBit, int bbit, long boff)
    {
        var a = new List<long>();
        var e = new long[3];
        var k = new long[3];
        for (int p = 0; p < 3; p++) { e[p] = -1; k[p] = 0; }
        int pp = 1, codon = 0;
        long l = 0;
        for (long i = 0; i < seq.Length; i++, pp++)
        {
            if (pp == 3) pp = 0;
            if (seq[i] < 4)
            {
                codon = (codon << 2 | seq[i]) & 0x3f;
                if (++l >= 3)
                {
                    if (codonTab[codon] >= 20)
                    {
                        if (k[pp] >= minAaLen)
                            MiniprotSketchCleanOrf(seq, codonTab, e[pp] + 1 - k[pp] * 3, e[pp] + 1, kmer, modBit, bbit, boff, a);
                        k[pp] = 0; e[pp] = -1;
                    }
                    else { e[pp] = i; ++k[pp]; }
                }
            }
            else
            {
                for (int q = 0; q < 3; q++)
                {
                    if (k[q] >= minAaLen)
                        MiniprotSketchCleanOrf(seq, codonTab, e[q] + 1 - k[q] * 3, e[q] + 1, kmer, modBit, bbit, boff, a);
                    k[q] = 0; e[q] = -1;
                }
                l = 0; codon = 0;
            }
        }
        for (int p = 0; p < 3; p++)
            if (k[p] >= minAaLen)
                MiniprotSketchCleanOrf(seq, codonTab, e[p] + 1 - k[p] * 3, e[p] + 1, kmer, modBit, bbit, boff, a);
        if (a.Count <= 1) return a;
        a.Sort();
        int w = 0;
        for (int i = 1; i < a.Count; i++)
            if (a[w] != a[i]) a[++w] = a[i];
        a.RemoveRange(w + 1, a.Count - w - 1);
        return a;
    }

    /// <summary><c>mp_sketch_nt4</c> on a DNA string (A, C, G, T in either case; other letters break the ORFs).</summary>
    public static IReadOnlyList<long> SketchMiniprotNucleotides(string dna, int minAaLength = 30, int kmer = 6, int modBit = 1, int blockBits = 8, long blockOffset = 0, GeneticCode? geneticCode = null)
    {
        ArgumentNullException.ThrowIfNull(dna);
        ValidateMiniprotSketch(kmer, modBit);
        return MiniprotSketchNt4(MiniprotEncode(dna), MiniprotCodonTable(geneticCode), minAaLength, kmer, modBit, blockBits, blockOffset);
    }

    private static byte[] MiniprotEncode(string s)
    {
        var r = new byte[s.Length];
        for (int i = 0; i < r.Length; i++) r[i] = (byte)NtCode(SequenceCase.ToUpperAscii(s[i]));
        return r;
    }

    /// <summary>Index parameters of miniprot (<c>mp_idxopt_init</c>): <c>-b</c>, <c>-L</c>, <c>-k</c>, <c>-M</c>, <c>-T</c>.</summary>
    public sealed record MiniprotIndexOptions
    {
        /// <summary><c>-b</c> bits per block (8): a block is 2^bbit nucleotides.</summary>
        public int BlockBits { get; init; } = 8;

        /// <summary><c>-L</c> minimum ORF length to index, in codons (30).</summary>
        public int MinAaLength { get; init; } = 30;

        /// <summary><c>-k</c> k-mer size (6).</summary>
        public int Kmer { get; init; } = 6;

        /// <summary><c>-M</c> modimizer bits: the sample rate is 1/2^M (1).</summary>
        public int ModBit { get; init; } = 1;

        /// <summary><c>-T</c> translation table (default standard).</summary>
        public GeneticCode? GeneticCode { get; init; }

        internal void Validate()
        {
            ValidateMiniprotSketch(Kmer, ModBit);
            if (BlockBits is < 0 or > 30) throw new ArgumentException("Block bits must be in [0, 30]." + $" (got {BlockBits}).");
            if (MinAaLength < 1) throw new ArgumentException("The minimum ORF length must be at least 1." + $" (got {MinAaLength}).");
        }
    }

    /// <summary>The miniprot k-mer/block index of a set of contigs (<c>mp_idx_t</c>): each contig contributes two virtual strands, <c>vid = 2 * contig + (reverse ? 1 : 0)</c>.</summary>
    public sealed class MiniprotIndex
    {
        internal MiniprotIndex(MiniprotIndexOptions options, IReadOnlyList<(string Id, byte[] Nt4)> contigs)
        {
            Options = options;
            Contigs = contigs;
            var codon = MiniprotCodonTable(options.GeneticCode);
            int n = contigs.Count;
            long block = 1L << options.BlockBits;
            var bo = new long[2 * n + 1];
            var contigOffset = new long[n];
            long boff = 0, off = 0;
            for (int i = 0; i < n; i++)
            {
                contigOffset[i] = off;
                off += contigs[i].Nt4.Length;
                long nb = (contigs[i].Nt4.Length + block - 1) >> options.BlockBits;
                bo[2 * i] = boff; boff += nb;
                bo[2 * i + 1] = boff; boff += nb;
            }
            if (boff >= uint.MaxValue) throw new ArgumentException("The assembly has too many blocks (the block id must fit in 32 bits); raise the block bits.");
            bo[2 * n] = boff;
            BlockOffsets = bo;
            ContigOffsets = contigOffset;
            BlockCount = boff;
            var sketches = new List<long>[2 * n];
            var all = new List<long>();
            for (int j = 0; j < 2 * n; j++)
            {
                var strand = MiniprotStrand(contigs[j >> 1].Nt4, 0, -1, (j & 1) != 0);
                sketches[j] = MiniprotSketchNt4(strand, codon, options.MinAaLength, options.Kmer, options.ModBit, options.BlockBits, bo[j]);
                all.AddRange(sketches[j]);
            }
            Sketches = sketches;
            all.Sort(); // (key, block) ascending: the kb order of build_bidx (contigs in order, each sketch sorted, blocks increase with j)
            entries = all.ToArray();
        }

        private readonly long[] entries;

        /// <summary>Options of the index.</summary>
        public MiniprotIndexOptions Options { get; }

        internal IReadOnlyList<(string Id, byte[] Nt4)> Contigs { get; }

        /// <summary><c>mi-&gt;bo</c>: first block of each virtual strand, plus the total as the last element.</summary>
        public IReadOnlyList<long> BlockOffsets { get; }

        internal long[] ContigOffsets { get; }

        /// <summary><c>n_block</c>.</summary>
        public long BlockCount { get; }

        /// <summary><c>n_kb</c>: number of (k-mer, block) pairs.</summary>
        public long PairCount => entries.Length;

        internal IReadOnlyList<List<long>> Sketches { get; }

        /// <summary>The sketch of one virtual strand (<c>vid</c>): sorted <c>key &lt;&lt; 32 | block</c> entries.</summary>
        public IReadOnlyList<long> GetStrandSketch(int vid) => Sketches[vid];

        /// <summary>Contig count.</summary>
        public int ContigCount => Contigs.Count;

        /// <summary>Contig identifier.</summary>
        public string ContigId(int contig) => Contigs[contig].Id;

        /// <summary>Contig length.</summary>
        public int ContigLength(int contig) => Contigs[contig].Nt4.Length;

        /// <summary>Number of blocks that carry <paramref name="key"/>.</summary>
        public int Occurrences(long key)
        {
            Range(key, out int lo, out int hi);
            return hi - lo;
        }

        internal void Range(long key, out int lo, out int hi)
        {
            long from = key << 32, to = (key + 1) << 32;
            lo = LowerBound(from);
            hi = LowerBound(to);
        }

        private int LowerBound(long v)
        {
            int lo = 0, hi = entries.Length;
            while (lo < hi)
            {
                int mid = (lo + hi) >> 1;
                if (entries[mid] < v) lo = mid + 1; else hi = mid;
            }
            return lo;
        }

        internal uint BlockAt(int i) => (uint)entries[i];

        /// <summary><c>mp_idx_block2pos</c>: virtual strand of a block; -1 beyond the last block, -2 when not found.</summary>
        public int BlockToStrand(long b)
        {
            int nA = Contigs.Count * 2;
            var a = BlockOffsets;
            if (b >= a[nA]) return -1;
            int st = 0, en = nA - 1;
            while (st <= en)
            {
                int mid = (st + en) / 2;
                if (a[mid] <= b && b < a[mid + 1]) return mid;
                if (b < a[mid]) en = mid - 1; else st = mid + 1;
            }
            return -2;
        }
    }

    /// <summary><c>mp_ntseq_get</c>: bases [st, en) of a contig, reverse-complemented when <paramref name="rev"/> (en &lt; 0 or beyond the end = the end).</summary>
    private static byte[] MiniprotStrand(byte[] seq, long st, long en, bool rev)
    {
        if (en < 0 || en > seq.Length) en = seq.Length;
        var r = new byte[Math.Max(0, en - st)];
        if (!rev)
            Array.Copy(seq, st, r, 0, r.Length);
        else
            for (long i = en - 1, k = 0; i >= st; i--)
            {
                byte c = seq[i];
                r[k++] = c >= 4 ? c : (byte)(3 - c);
            }
        return r;
    }

    /// <summary>Builds the miniprot index (<c>mp_idx_build</c>) of the assembly contigs.</summary>
    public static MiniprotIndex BuildMiniprotIndex(IEnumerable<(string Id, string Sequence)> contigs, MiniprotIndexOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(contigs);
        var o = options ?? new MiniprotIndexOptions();
        o.Validate();
        var list = contigs.Select(c => (c.Id, MiniprotEncode(c.Sequence))).ToList();
        return new MiniprotIndex(o, list);
    }

    /// <summary>One line of a <c>--spsc</c> file (name, 0-based position, strand, D or A, score; <c>mp_ntseq_read_spsc</c>).</summary>
    public readonly record struct MiniprotSpliceScore(string Contig, long Position, char Strand, char Type, int Score);

    /// <summary>Mapping parameters of miniprot (<c>mp_mapopt_init</c>, options.c).</summary>
    public sealed record MiniprotMapOptions
    {
        /// <summary><c>-c</c> (20000): upper bound of the per-k-mer occurrence cut-off.</summary>
        public int MaxOccurrence { get; init; } = 20000;

        /// <summary><c>-g</c> (1000): maximum gap on the protein, in residues.</summary>
        public int MaxGap { get; init; } = 1000;

        /// <summary><c>-G</c> (200000): maximum intron size; also the chaining bandwidth.</summary>
        public int MaxIntron { get; init; } = 200000;

        /// <summary><c>-e</c> (10000): maximum extension at the ends.</summary>
        public int MaxExtension { get; init; } = 10000;

        /// <summary><c>max_ava</c> (1000): largest all-versus-all product of k-mer occurrences in the refinement.</summary>
        public int MaxAllVersusAll { get; init; } = 1000;

        /// <summary><c>-n</c> (3): minimum anchors per chain.</summary>
        public int MinChainCount { get; init; } = 3;

        /// <summary><c>-m</c> (0): minimum chain score.</summary>
        public int MinChainScore { get; init; }

        /// <summary><c>--max-skip</c> (25).</summary>
        public int MaxChainSkip { get; init; } = 25;

        /// <summary><c>max_chn_iter</c> (1000000).</summary>
        public int MaxChainIterations { get; init; } = 1000000;

        /// <summary><c>-w</c> (0.75).</summary>
        public float ChainLogCoefficient { get; init; } = 0.75f;

        /// <summary><c>mask_level</c> (0.5).</summary>
        public float MaskLevel { get; init; } = 0.5f;

        /// <summary><c>mask_len</c> (int max).</summary>
        public int MaskLength { get; init; } = int.MaxValue;

        /// <summary><c>-p</c> (0.7): a secondary hit must score at least this fraction of its primary.</summary>
        public float PrimaryRatio { get; init; } = 0.7f;

        /// <summary><c>-N</c> (30): secondary hits kept per primary.</summary>
        public int BestN { get; init; } = 30;

        /// <summary><c>-l</c> (5): k-mer size of the second chaining round.</summary>
        public int Kmer2 { get; init; } = 5;

        /// <summary><c>-S</c> complement: spliced chaining (default true; false = <c>--no-splice</c>, which miniprot pairs with <c>-G = -e = 1000</c>).</summary>
        public bool Spliced { get; init; } = true;

        /// <summary><c>--no-pre-chain</c> inverse: the block-level pre-chaining (default true).</summary>
        public bool PreChain { get; init; } = true;

        /// <summary><c>--outs</c> (0.99): output hits must score at least this fraction of the best.</summary>
        public float OutSimilarity { get; init; } = 0.99f;

        /// <summary><c>--outc</c> (0.1): output hits must cover at least this fraction of the protein.</summary>
        public float OutCoverage { get; init; } = 0.1f;

        /// <summary><c>--outn</c> (1000): maximum output hits.</summary>
        public int OutCount { get; init; } = 1000;

        /// <summary><c>-J</c> (29): intron-open penalty (single-exon penalty of <c>mp_select_multi_exon</c>).</summary>
        public int IntronOpen { get; init; } = 29;

        /// <summary><c>-O</c> (11): gap open of the alignment kernel (<c>nasw</c>).</summary>
        public int GapOpen { get; init; } = 11;

        /// <summary><c>-E</c> (1): gap extension.</summary>
        public int GapExtend { get; init; } = 1;

        /// <summary><c>--J2</c> (19): intron-open penalty of the 5'/3' end re-extension (<c>io_end</c>).</summary>
        public int IntronOpenEnd { get; init; } = 19;

        /// <summary><c>-F</c> (23): frameshift penalty (also the stop-codon row/column of the scoring matrix, <c>ns_set_stop_sc</c>).</summary>
        public int FrameShift { get; init; } = 23;

        /// <summary><c>--xdrop</c> (100): X-drop of the end extensions.</summary>
        public int XDrop { get; init; } = 100;

        /// <summary><c>-B</c> (5): bonus for an extension that reaches the end of the protein.</summary>
        public int EndBonus { get; init; } = 5;

        /// <summary><c>--ie-coef</c> (0.5): coefficient of the log(extension length) intron-extension penalty.</summary>
        public float IntronExtensionCoefficient { get; init; } = .5f;

        /// <summary><c>-j</c> (1): splice-signal model, 0 none, 1 generic, 2 mammal.</summary>
        public int SpliceModel { get; init; } = 1;

        /// <summary><c>-C</c> (1.0): scale of the splice-signal scores.</summary>
        public float SpliceScale { get; init; } = 1f;

        /// <summary><c>--spsc0</c> (-7): bonus of a position without an external splice score (negative).</summary>
        public int SpliceNullBonus { get; init; } = -7;

        /// <summary><c>--spsc-max</c> (14): largest external splice bonus.</summary>
        public int SpliceMaxBonus { get; init; } = 14;

        /// <summary><c>--spsc</c>: external splice-site scores (<c>mp_ntseq_read_spsc</c>); when set, the intron-open penalties rise by 10 unless <see cref="KeepIntronOpen"/>.</summary>
        public IReadOnlyList<MiniprotSpliceScore>? SpliceScores { get; init; }

        /// <summary><c>-J</c> / <c>--J2</c> given explicitly: <c>mp_set_spsc</c>'s <c>keep_io</c> (no +10 with <see cref="SpliceScores"/>).</summary>
        public bool KeepIntronOpen { get; init; }

        /// <summary>
        /// <c>--dbg-aflt</c> (<c>MP_DBG_MORE_DP</c>, a debugging flag of <c>mp_align</c>): no <c>mp_filter_seed</c>; after the 5' extension (from the first anchor) the whole
        /// region up to its original end is aligned with one global DP instead of patching the gaps between the kept anchors, then the 3' extension runs from the region end.
        /// </summary>
        public bool DebugAlignFilterOff { get; init; }

        /// <summary>
        /// <c>-S</c> of <c>main.c</c>: <c>flag |= MP_F_NO_SPLICE, bw = max_intron = max_ext = 1000, io = io_end = 10000</c> (non-spliced chaining, no block pre-chaining).
        /// Like the command line, options given later win: <c>MiniprotMapOptions.NoSplicing() with { MaxIntron = 5000 }</c> is <c>-S -G 5000</c>.
        /// </summary>
        /// <param name="baseOptions">Options to start from (default: defaults); the five <c>-S</c> values are overwritten.</param>
        /// <returns>The options after <c>-S</c>.</returns>
        public static MiniprotMapOptions NoSplicing(MiniprotMapOptions? baseOptions = null)
            => (baseOptions ?? new MiniprotMapOptions()) with { Spliced = false, MaxIntron = 1000, MaxExtension = 1000, IntronOpen = 10000, IntronOpenEnd = 10000, KeepIntronOpen = true };

        internal void Validate()
        {
            if (MaxOccurrence < 1 || MaxGap < 0 || MaxIntron < 1 || MaxExtension < 0 || MaxAllVersusAll < 0 || BestN < 0 || OutCount < 0)
                throw new ArgumentException("MiniprotMapOptions: counts and distances must be non-negative (occurrence and intron at least 1).");
            if (Kmer2 is < 1 or > 7) throw new ArgumentException("The refinement k-mer length must be in [1, 7]." + $" (got {Kmer2}).");
            if (GapOpen is < 0 or > 1000 || GapExtend is < 0 or > 1000 || IntronOpen is < 0 or > 10000 || IntronOpenEnd is < 0 or > 10000 || XDrop < 0 || EndBonus is < -1000 or > 1000)
                throw new ArgumentException("MiniprotMapOptions: gap, intron, X-drop and end-bonus values must be small non-negative integers (the kernel works in 16-bit scores).");
            if (FrameShift is < 0 or > 127)
                throw new ArgumentException("MiniprotMapOptions: the frameshift penalty must be in [0, 127] (it is the stop score of the 8-bit matrix).");
            if (SpliceModel is < 0 or > 2)
                throw new ArgumentException("MiniprotMapOptions: the splice model must be 0, 1 or 2.");
            if (float.IsNaN(SpliceScale) || float.IsNaN(IntronExtensionCoefficient) || SpliceScale < 0)
                throw new ArgumentException("MiniprotMapOptions: the splice scale and the intron extension coefficient must be numbers (scale non-negative).");
            if (float.IsNaN(ChainLogCoefficient) || float.IsNaN(MaskLevel) || float.IsNaN(PrimaryRatio) || float.IsNaN(OutSimilarity) || float.IsNaN(OutCoverage))
                throw new ArgumentException("MiniprotMapOptions: ratios must be numbers.");
        }
    }

    /// <summary>A miniprot hit region (<c>mp_reg1_t</c>): positions on the virtual strand <see cref="Vid"/> (<c>2 * contig + reverse</c>), query positions in residues.</summary>
    public sealed class MiniprotRegion
    {
        /// <summary><c>off</c>: first anchor in the chained anchor array.</summary>
        public int Offset { get; set; }
        /// <summary><c>cnt</c>: anchors in the chain (0 = soft-deleted).</summary>
        public int Count { get; set; }
        /// <summary><c>id</c>.</summary>
        public int Id { get; set; }
        /// <summary><c>parent</c>: index of the primary hit (own index when primary).</summary>
        public int Parent { get; set; }
        /// <summary><c>n_sub</c>.</summary>
        public int SubCount { get; set; }
        /// <summary><c>subsc</c>.</summary>
        public int SubScore { get; set; }
        /// <summary><c>n_exon</c> (alignment stage).</summary>
        public int ExonCount { get; set; }
        /// <summary><c>chn_sc</c>.</summary>
        public int ChainScore { get; set; }
        /// <summary><c>chn_sc_ungap</c>.</summary>
        public int UngappedChainScore { get; set; }
        /// <summary><c>vid</c>.</summary>
        public int Vid { get; set; }
        /// <summary><c>qs</c>.</summary>
        public int QueryStart { get; set; }
        /// <summary><c>qe</c>.</summary>
        public int QueryEnd { get; set; }
        /// <summary><c>vs</c>.</summary>
        public long TargetStart { get; set; }
        /// <summary><c>ve</c>.</summary>
        public long TargetEnd { get; set; }
        /// <summary>Anchors of the chain: target offset relative to <see cref="TargetStart"/> after refinement, query position (null before it).</summary>
        public IReadOnlyList<MiniprotAnchor>? Anchors { get; set; }
        /// <summary><c>p-&gt;dp_max</c> (null while the region carries no alignment).</summary>
        public int? AlignmentScore { get; set; }
        /// <summary><c>p-&gt;dp_max2</c>.</summary>
        public int AlignmentScore2 { get; set; }

        internal object? Tag { get; set; }

        internal MiniprotRegion Copy() => (MiniprotRegion)MemberwiseClone();

        internal int Score => AlignmentScore ?? ChainScore;
    }

    /// <summary>The window of a region that miniprot's <c>mp_align</c> passes to the dynamic programme (strand coordinates, end exclusive), or not (all seeds filtered).</summary>
    public readonly record struct MiniprotWindow(bool Aligned, int Vid, long Start, long End);

    /// <summary>Every stage of <see cref="MapMiniprotProtein"/> (<c>mp_map</c>) up to the alignment window.</summary>
    public sealed record MiniprotMapping(
        IReadOnlyList<long> Sketch, int MaxOccurrence, IReadOnlyList<MiniprotAnchor> Anchors, IReadOnlyList<MiniprotAnchor> PreChained,
        IReadOnlyList<MiniprotChain> Chains, IReadOnlyList<MiniprotAnchor> ChainedAnchors, IReadOnlyList<MiniprotRegion> RegionsAfterChaining,
        IReadOnlyList<(int Left, int Right)> Extensions, IReadOnlyList<MiniprotRegion> Regions, IReadOnlyList<(int Left, int Right)> WindowExtensions,
        IReadOnlyList<MiniprotWindow> Windows);

    private static int S32(long x) => unchecked((int)(uint)x);

    private static int MiniprotUngapScore(IReadOnlyList<MiniprotAnchor> a, int kmer)
    {
        int x = kmer;
        for (int i = 1; i < a.Count; i++)
        {
            int dq = a[i].Query - a[i - 1].Query;
            int dr3 = S32(a[i].Target - a[i - 1].Target);
            int dr = dr3 / 3, q = dr3 - dr * 3;
            int dg = dq < dr ? dq : dr;
            if (dq >= dr && q != 0) --x;
            else x += dg < kmer ? dg : kmer;
        }
        return x;
    }

    private static int MiniprotUngapApprox(MiniprotRegion r, List<MiniprotAnchor> a, int kmer)
    {
        int x = kmer;
        for (int i = 1; i < r.Count; i++)
        {
            var a0 = a[r.Offset + i - 1]; var a1 = a[r.Offset + i];
            int dq = a1.Query - a0.Query;
            x += dq < kmer ? dq : kmer;
            if (a1.Target == a0.Target) x += 2; // MP_BLOCK_BONUS
        }
        return x;
    }

    private static List<MiniprotRegion> MiniprotRegFromBlocks(MiniprotIndex mi, IReadOnlyList<MiniprotChain> u, List<MiniprotAnchor> a)
    {
        var reg = new List<MiniprotRegion>();
        int k = 0;
        foreach (var chain in u)
        {
            int n = chain.Anchors.Count;
            var r = new MiniprotRegion { Offset = k, Count = n };
            int isI = k, ie = k + n - 1;
            int ts = mi.BlockToStrand(a[isI].Target);
            int te = mi.BlockToStrand(a[ie].Target);
            if (ts == te) r.Vid = ts;
            else
            {
                int j = k;
                for (; j < k + n; j++)
                    if (a[j].Target >= mi.BlockOffsets[ts + 1]) break;
                int js = j;
                for (j = k + n - 1; j >= js; j--)
                    if (a[j].Target < mi.BlockOffsets[te]) break;
                int je = j + 1;
                if (js - k > k + n - je) { r.Vid = ts; ie = js - 1; }
                else { r.Vid = te; isI = je; }
            }
            int bbit = mi.Options.BlockBits;
            r.TargetStart = (a[isI].Target - mi.BlockOffsets[r.Vid]) << bbit;
            r.TargetEnd = (a[ie].Target - mi.BlockOffsets[r.Vid] + 1) << bbit;
            r.QueryStart = a[isI].Query;
            r.QueryEnd = a[ie].Query;
            r.ChainScore = ts == te ? chain.Score : (int)(uint)((double)chain.Score * (ie - isI + 1) / n + .499);
            r.UngappedChainScore = MiniprotUngapApprox(r, a, mi.Options.Kmer);
            k += n;
            reg.Add(r);
        }
        return reg;
    }

    /// <summary><c>mp_sort_reg</c>: soft-deleted regions are dropped; the rest sorted by decreasing score (alignment score when present, else chain score; ties: later input first).</summary>
    public static List<MiniprotRegion> SortMiniprotRegions(IEnumerable<MiniprotRegion> regions)
    {
        var aux = new List<(long X, int I)>();
        var r = regions.ToList();
        for (int i = 0; i < r.Count; i++)
            if (r[i].Count > 0)
                aux.Add(((long)r[i].Score << 32, i));
        var sorted = aux.OrderBy(e => e.X).ToList(); // radix sort on x: stable
        var t = new List<MiniprotRegion>(sorted.Count);
        for (int i = sorted.Count - 1; i >= 0; i--) t.Add(r[sorted[i].I]);
        return t;
    }

    /// <summary><c>mp_set_parent</c> on regions already sorted by <see cref="SortMiniprotRegions"/>: marks secondary hits (query overlap) with their primary and accumulates <see cref="MiniprotRegion.SubCount"/>.</summary>
    public static void SetMiniprotParents(IList<MiniprotRegion> r, float maskLevel, int maskLength, int subDiff)
    {
        int n = r.Count;
        if (n <= 0) return;
        for (int i = 0; i < n; i++) r[i].Id = i;
        var w = new int[n];
        w[0] = 0; r[0].Parent = 0;
        int k = 1;
        for (int i = 1; i < n; i++)
        {
            var ri = r[i];
            int si = ri.QueryStart, ei = ri.QueryEnd, uncovLen = 0;
            var cov = new List<long>();
            for (int j = 0; j < k; j++)
            {
                var rp = r[w[j]];
                int sj = rp.QueryStart, ej = rp.QueryEnd;
                if (ej <= si || sj >= ei) continue;
                if (sj < si) sj = si;
                if (ej > ei) ej = ei;
                cov.Add((long)sj << 32 | (uint)ej);
            }
            int jHit = k;
            if (cov.Count > 0)
            {
                cov.Sort();
                int x = si;
                foreach (long c in cov)
                {
                    if ((int)(c >> 32) > x) uncovLen += (int)(c >> 32) - x;
                    x = (int)c > x ? (int)c : x;
                }
                if (ei > x) uncovLen += ei - x;
                for (int j = 0; j < k; j++)
                {
                    var rp = r[w[j]];
                    int sj = rp.QueryStart, ej = rp.QueryEnd;
                    if (ej <= si || sj >= ei) continue;
                    int min = Math.Min(ej - sj, ei - si), max = Math.Max(ej - sj, ei - si);
                    int ol = MiniprotOverlap(si, ei, sj, ej);
                    float lhs = (float)ol / min;
                    float rhs = (float)uncovLen / max;
                    if (lhs - rhs > maskLevel && uncovLen <= maskLength)
                    {
                        int cntSub = 0, sci = ri.ChainScore;
                        ri.Parent = rp.Parent;
                        rp.SubScore = Math.Max(rp.SubScore, sci);
                        if (ri.Count >= rp.Count) cntSub = 1;
                        if (rp.AlignmentScore is not null && ri.AlignmentScore is not null
                            && (rp.Vid != ri.Vid || rp.TargetStart != ri.TargetStart || rp.TargetEnd != ri.TargetEnd || ol != min))
                        {
                            sci = ri.AlignmentScore.Value;
                            rp.AlignmentScore2 = Math.Max(rp.AlignmentScore2, sci);
                            if (rp.AlignmentScore.Value - ri.AlignmentScore.Value <= subDiff) cntSub = 1;
                        }
                        if (cntSub != 0) ++rp.SubCount;
                        jHit = j;
                        break;
                    }
                }
            }
            if (jHit == k) { w[k++] = i; ri.Parent = i; ri.SubCount = 0; }
        }
    }

    /// <summary><c>mp_select_sub</c> (with <c>mp_sync_regs</c>): keeps primaries and at most <paramref name="bestN"/> secondary hits that score at least <paramref name="priRatio"/> of their primary (or within <paramref name="minDiff"/>); in place, as in C.</summary>
    public static void SelectMiniprotSecondary(IList<MiniprotRegion> regs, float priRatio, int minDiff, int bestN)
    {
        int n = regs.Count;
        if (!(priRatio > 0.0f) || n <= 0) return;
        var r = regs.Select(x => x.Copy()).ToList();
        int n2nd = 0, chnScUngap = -1;
        for (int i = 0; i < n; i++) chnScUngap = Math.Max(chnScUngap, r[i].UngappedChainScore);
        int k = 0;
        for (int i = 0; i < n; i++)
        {
            int p = r[i].Parent;
            int sci = r[i].Score, scp = r[p].Score;
            bool Same() => r[i].QueryStart == r[p].QueryStart && r[i].QueryEnd == r[p].QueryEnd && r[i].Vid == r[p].Vid && r[i].TargetStart == r[p].TargetStart && r[i].TargetEnd == r[p].TargetEnd;
            if (p == i) r[k++] = r[i].Copy();
            else if (((float)sci >= (float)scp * priRatio || sci + minDiff >= scp) && n2nd < bestN)
            {
                if (!Same()) { r[k++] = r[i].Copy(); ++n2nd; }
            }
            else if (r[i].AlignmentScore is null && r[p].AlignmentScore is null && chnScUngap > 0 && (float)r[i].UngappedChainScore >= (float)chnScUngap * priRatio && n2nd < bestN && !Same())
            {
                r[k++] = r[i].Copy(); ++n2nd;
            }
        }
        if (k != n) SyncRegions(r, k);
        regs.Clear();
        for (int i = 0; i < k; i++) regs.Add(r[i]);
    }

    private static void SyncRegions(List<MiniprotRegion> regs, int n)
    {
        if (n <= 0) return;
        int maxId = -1;
        for (int i = 0; i < n; i++) maxId = Math.Max(maxId, regs[i].Id);
        var tmp = new int[maxId + 1];
        Array.Fill(tmp, -1);
        for (int i = 0; i < n; i++)
            if (regs[i].Id >= 0) tmp[regs[i].Id] = i;
        for (int i = 0; i < n; i++)
        {
            var r = regs[i];
            r.Id = i;
            if (r.Parent == -2) r.Parent = i;
            else if (r.Parent >= 0 && tmp[r.Parent] >= 0) r.Parent = tmp[r.Parent];
            else r.Parent = -1;
        }
    }

    /// <summary><c>mp_select_multi_exon</c>: swaps a single-exon best hit with the best multi-exon one when it wins by less than <paramref name="singlePenalty"/>.</summary>
    public static void PreferMiniprotMultiExon(IList<MiniprotRegion> r, int singlePenalty)
    {
        int n = r.Count;
        if (n < 2 || r[0].ExonCount != 1) return;
        int i = 1;
        for (; i < n; i++)
            if (r[i].ExonCount >= 2) break;
        if (i == n) return;
        if (r[0].AlignmentScore is not { } s0 || r[i].AlignmentScore is not { } si) return;
        if (s0 < si + singlePenalty)
            (r[0], r[i]) = (r[i], r[0]);
    }

    private static (int Left, int Right)[] MiniprotMaxExt(MiniprotIndex? nt, List<MiniprotRegion> reg, List<MiniprotAnchor> a, int minExt, int maxExt)
    {
        int n = reg.Count;
        var ext = new (int, int)[n];
        if (n <= 0) return ext;
        var b = new (long X, int I)[n];
        for (int i = 0; i < n; i++)
        {
            var r = reg[i];
            long x;
            if (nt is null) x = a[r.Offset].Target;
            else
            {
                x = r.TargetStart + nt.ContigOffsets[r.Vid >> 1];
                if ((r.Vid & 1) != 0) x += nt.ContigLength(r.Vid >> 1);
            }
            b[i] = (x, i);
        }
        b = b.OrderBy(e => e.X).ToArray(); // stable
        for (int i = 0; i < n; i++)
        {
            int left = maxExt, right = maxExt, j = b[i].I;
            var r = reg[j];
            if (i > 0)
            {
                var q = reg[b[i - 1].I];
                if (q.Vid == r.Vid && q.QueryEnd >= r.QueryStart)
                {
                    left = (int)Math.Min(r.TargetStart - q.TargetEnd, maxExt);
                    left = left > minExt ? left : minExt;
                }
            }
            if (i < n - 1)
            {
                var q = reg[b[i + 1].I];
                if (q.Vid == r.Vid && r.QueryEnd >= q.QueryStart)
                {
                    right = (int)Math.Min(q.TargetStart - r.TargetEnd, maxExt);
                    right = right > minExt ? right : minExt;
                }
            }
            ext[j] = (left, right);
        }
        return ext;
    }

    private static MiniprotChainOptions MiniprotChainParams(MiniprotMapOptions o, int kmer, int bbit, bool pre)
        => pre
            ? new MiniprotChainOptions
            {
                MaxDistanceX = 1 << bbit, MaxDistanceY = 1 << bbit, Bandwidth = 1 << bbit, MaxSkip = o.MaxChainSkip, MaxIterations = o.MaxChainIterations,
                MinCount = 2, MinScore = 0, LogCoefficient = o.ChainLogCoefficient, Spliced = o.Spliced, Kmer = kmer, BlockBits = bbit,
            }
            : new MiniprotChainOptions
            {
                MaxDistanceX = o.MaxIntron, MaxDistanceY = o.MaxGap, Bandwidth = o.MaxIntron, MaxSkip = o.MaxChainSkip, MaxIterations = o.MaxChainIterations,
                MinCount = o.MinChainCount, MinScore = o.MinChainScore, LogCoefficient = o.ChainLogCoefficient, Spliced = o.Spliced, Kmer = kmer, BlockBits = bbit,
            };

    private static List<MiniprotAnchor> Flatten(IReadOnlyList<MiniprotChain> u)
    {
        var a = new List<MiniprotAnchor>();
        foreach (var c in u) a.AddRange(c.Anchors);
        return a;
    }

    private static int CompareAnchors(MiniprotAnchor x, MiniprotAnchor y)
        => x.Target != y.Target ? x.Target.CompareTo(y.Target) : x.Query.CompareTo(y.Query);

    private static void MiniprotRefine(MiniprotIndex mi, MiniprotMapOptions o, string aa, MiniprotRegion r, int extl, int extr)
    {
        int kmer = o.Kmer2;
        int cid = r.Vid >> 1;
        bool rev = (r.Vid & 1) != 0;
        long ctgLen = mi.ContigLength(cid);
        long asN = r.TargetStart > extl ? r.TargetStart - extl : 0;
        long ae = r.TargetEnd + extr < ctgLen ? r.TargetEnd + extr : ctgLen;
        var nt = MiniprotStrand(mi.Contigs[cid].Nt4, rev ? ctgLen - ae : asN, rev ? ctgLen - asN : ae, rev);
        var sd = MiniprotSketchNt4(nt, MiniprotCodonTable(mi.Options.GeneticCode), mi.Options.MinAaLength, kmer, 0, 0, 0);
        var sdAa = new List<long>();
        MiniprotSketchProtein(aa, kmer, 0, sdAa);
        foreach (long v in sdAa) sd.Add(v | 1L << 31);
        sd.Sort();
        var a = new List<MiniprotAnchor>();
        int k = 0;
        for (int i = 1; i <= sd.Count; i++)
        {
            if (i == sd.Count || sd[k] >> 32 != sd[i] >> 32)
            {
                int j = k;
                for (; j < i; j++)
                    if ((sd[j] >> 31 & 1) != 0) break;
                int n1 = j - k, n2 = i - k - n1;
                if (n1 > 0 && n2 > 0 && (long)n1 * n2 <= o.MaxAllVersusAll)
                    for (int i1 = k; i1 < k + n1; i1++)
                        for (int i2 = k + n1; i2 < i; i2++)
                            a.Add(new MiniprotAnchor((uint)sd[i1], (int)((uint)sd[i2] << 1 >> 1)));
                k = i;
            }
        }
        a.Sort(CompareAnchors);
        var u = ChainMiniprotAnchors(a, MiniprotChainParams(o, kmer, 0, false));
        if (u.Count == 0) { r.Count = 0; r.Offset = -1; r.Anchors = null; return; }
        int maxI = 0, maxSc = u[0].Score;
        for (int i = 1; i < u.Count; i++)
            if (maxSc < u[i].Score) { maxSc = u[i].Score; maxI = i; }
        var ch = u[maxI].Anchors;
        int nA = ch.Count;
        r.ChainScore = u[maxI].Score;
        r.Count = nA; r.Offset = 0;
        r.QueryStart = ch[0].Query - (kmer - 1);
        r.QueryEnd = ch[nA - 1].Query + 1;
        r.TargetStart = asN + ch[0].Target + 1 - 3 * kmer;
        r.TargetEnd = asN + ch[nA - 1].Target + 1;
        var rebased = new MiniprotAnchor[nA];
        for (int i = 0; i < nA; i++) rebased[i] = new MiniprotAnchor(ch[i].Target + asN - r.TargetStart, ch[i].Query);
        r.Anchors = rebased;
        r.UngappedChainScore = MiniprotUngapScore(rebased, kmer);
    }

    /// <summary>
    /// miniprot <c>mp_map</c> up to the alignment window: sketches the protein, collects the index anchors (per-k-mer occurrence cut-off by the
    /// box-plot rule <c>mp_cal_max_occ</c>), chains them at block level (pre-chain) and at nucleotide level, generates the regions
    /// (<c>mp_reg_gen_from_block</c>, <c>mp_set_parent</c>, <c>mp_select_sub</c>), refines each region by re-sketching its genomic stretch at k = <see cref="MiniprotMapOptions.Kmer2"/>
    /// and re-chaining, and finally computes the window that <c>mp_align</c> hands to the dynamic programme.
    /// </summary>
    public static MiniprotMapping MapMiniprotProtein(MiniprotIndex index, string protein, MiniprotMapOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(index);
        ArgumentNullException.ThrowIfNull(protein);
        var o = options ?? new MiniprotMapOptions();
        o.Validate();
        var io = index.Options;
        var sdList = new List<long>();
        MiniprotSketchProtein(protein, io.Kmer, io.ModBit, sdList);
        sdList.Sort();
        int maxOcc = o.MaxOccurrence;
        if (sdList.Count >= 8)
        {
            var cnt = sdList.Select(v => (long)index.Occurrences(v >> 32)).OrderBy(x => x).ToArray();
            int nn = cnt.Length;
            long q25 = cnt[(long)(nn * .25 + .499)], q75 = cnt[(long)(nn * .75 + .499)];
            int m = (int)(q75 + (q75 - q25) * 1.5 + 10.0);
            if (m < maxOcc) maxOcc = m;
        }
        var anchors = new List<MiniprotAnchor>();
        foreach (long v in sdList)
        {
            index.Range(v >> 32, out int lo, out int hi);
            if (hi - lo <= maxOcc)
                for (int j = lo; j < hi; j++)
                    anchors.Add(new MiniprotAnchor(index.BlockAt(j), (int)(uint)v));
        }
        anchors.Sort(CompareAnchors);
        var a = anchors;
        var rawAnchors = a.ToList();
        if (o.PreChain && o.Spliced)
        {
            a = Flatten(ChainMiniprotAnchors(a, MiniprotChainParams(o, io.Kmer, io.BlockBits, true)));
            a.Sort(CompareAnchors);
        }
        var preChained = a.ToList();
        var chains = ChainMiniprotAnchors(a, MiniprotChainParams(o, io.Kmer, io.BlockBits, false));
        a = Flatten(chains);
        var chainedAnchors = a.ToList();
        var reg = MiniprotRegFromBlocks(index, chains, a);
        reg = SortMiniprotRegions(reg);
        SetMiniprotParents(reg, o.MaskLevel, o.MaskLength, io.Kmer);
        float pr2 = o.PrimaryRatio * o.PrimaryRatio;
        SelectMiniprotSecondary(reg, pr2, io.Kmer * 2, o.BestN);
        var regionsAfterChaining = reg.Select(x => x.Copy()).ToList();

        var ext1 = MiniprotMaxExt(null, reg, a, 100, o.MaxExtension);
        var nr = new List<MiniprotRegion>();
        for (int i = 0; i < reg.Count; i++)
        {
            MiniprotRefine(index, o, protein, reg[i], ext1[i].Left, ext1[i].Right);
            if (reg[i].Count > 0) nr.Add(reg[i]);
        }
        reg = nr;
        int off = 0;
        foreach (var r in reg) { r.Offset = off; off += r.Count; }
        reg = SortMiniprotRegions(reg);
        SetMiniprotParents(reg, o.MaskLevel, o.MaskLength, io.Kmer);
        SelectMiniprotSecondary(reg, pr2, io.Kmer * 2, o.BestN);

        var regionsRefined = reg.Select(x => x.Copy()).ToList();
        var collated = new List<MiniprotAnchor>();
        foreach (var r in reg) { r.Offset = collated.Count; collated.AddRange(r.Anchors!); }
        var ext2 = MiniprotMaxExt(index, reg, collated, 100, o.MaxIntron / 2);
        var windows = new List<MiniprotWindow>();
        int ql = protein.Length;
        for (int i = 0; i < reg.Count; i++)
        {
            var r = reg[i];
            if (!o.DebugAlignFilterOff && !MiniprotFilterSeeds(r.Anchors!, 6, 3, o.Kmer2, o.Kmer2 + 1)) { windows.Add(new MiniprotWindow(false, r.Vid, 0, 0)); continue; }
            long extl = o.MaxExtension, extr = o.MaxExtension;
            if (r.QueryStart >= 10) extl = o.MaxIntron / 2;
            if (ql - r.QueryEnd >= 10) extr = o.MaxIntron / 2;
            if (ext2[i].Left > 0) extl = Math.Min(extl, ext2[i].Left);
            if (ext2[i].Right > 0) extr = Math.Min(extr, ext2[i].Right);
            long ctgLen = index.ContigLength(r.Vid >> 1);
            long ws = r.TargetStart > extl ? r.TargetStart - extl : 0;
            long we = r.TargetEnd + extr < ctgLen ? r.TargetEnd + extr : ctgLen;
            windows.Add(new MiniprotWindow(true, r.Vid, ws, we));
        }
        return new MiniprotMapping(sdList, maxOcc, rawAnchors, preChained, chains, chainedAnchors, regionsAfterChaining, ext1.ToList(),
            regionsRefined, ext2.ToList(), windows);
    }

    private static int MiniprotOverlap(int si, int ei, int sj, int ej)
    {
        if (si < sj)
        {
            if (ei < sj) return 0;
            return ei < ej ? ei - sj : ej - sj;
        }
        if (ej < si) return 0;
        return ej < ei ? ej - si : ei - si;
    }

    /// <summary><c>mp_filter_seed</c> (align.c): marks the anchors of tight chain blocks (steps of a multiple of 3 nucleotides, at most <paramref name="maxAaDist"/> residues, at least <paramref name="minCnt"/> anchors) trimmed by <paramref name="trimBack"/>; true when any anchor is kept.</summary>
    private static bool MiniprotFilterSeeds(IReadOnlyList<MiniprotAnchor> a, int maxAaDist, int minCnt, int kmer2, int trimBack)
    {
        int cnt = a.Count;
        bool any = false;
        int i = 0;
        while (i < cnt)
        {
            int j = i + 1;
            while (j < cnt)
            {
                long dx = a[j].Target - a[j - 1].Target;
                if (dx % 3 != 0 || dx > maxAaDist * 3 || a[j].Query - a[j - 1].Query > maxAaDist) break;
                j++;
            }
            if (j - i >= minCnt)
            {
                int k = j - 2, t = a[j - 1].Query;
                while (k >= i && t - a[k].Query < trimBack) k--;
                t = a[i].Query + 1 - kmer2;
                int m = i;
                while (m < k && a[m].Query + 1 - t < trimBack) m++;
                if (m <= k) any = true;
                i = j - 1;
            }
            i++;
        }
        return any;
    }
}
