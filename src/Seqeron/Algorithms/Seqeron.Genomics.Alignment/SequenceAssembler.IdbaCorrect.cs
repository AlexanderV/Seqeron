namespace Seqeron.Genomics.Alignment;

/// <summary>Parameters of IDBA-UD's read-to-contig alignment and read correction (<c>idba_ud.cpp</c> option defaults).</summary>
/// <param name="Similar">IDBA <c>--similar</c> (default 0.95): a read aligns when at least <c>(int)(|read| × similar)</c> bases match (<c>AlignReads</c>: <c>hash_aligner.AlignRead(seq, records, seq.size() * similar, 1)</c>, the double truncated to int).</param>
/// <param name="MaxMismatch">IDBA <c>--max_mismatch</c> (default 3): a read is corrected only when at most this many of its bases differ from the (corrected) contig.</param>
/// <param name="SeedKmerSize">IDBA <c>--seed_kmer</c> (default 30): seed k-mer size of the <c>HashAligner</c>; reads shorter than the seed never align.</param>
/// <param name="MinMatch">Minimum score of the winning base of a contig position (<c>CorrectReads(..., min_match = 4)</c>, <c>assembly_utility.h</c>).</param>
public sealed record IdbaCorrectionOptions(double Similar = 0.95, int MaxMismatch = 3, int SeedKmerSize = 30, int MinMatch = 4)
{
    /// <summary>Hash-aligner seed step (<c>HashAligner(option.seed_kmer_size, option.min_contig, 2)</c>).</summary>
    public const int SeedStep = 2;

    internal void Validate()
    {
        if (!(Similar > 0 && Similar <= 1))
            throw new ArgumentOutOfRangeException(nameof(Similar), Similar, "similar must be in (0, 1].");
        ArgumentOutOfRangeException.ThrowIfNegative(MaxMismatch);
        ArgumentOutOfRangeException.ThrowIfLessThan(SeedKmerSize, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(MinMatch, 1);
    }
}

/// <summary>Result of <see cref="SequenceAssembler.CorrectReadsIdba"/>: the corrected reads and contigs and IDBA's counters (<c>confirmed bases / correct reads / bases</c>).</summary>
public sealed record IdbaCorrectionResult(
    IReadOnlyList<string> Reads, IReadOnlyList<string> Contigs,
    int AlignedReads, int ConfirmedBases, int CorrectedReads, int CorrectedBases);

public static partial class SequenceAssembler
{
    private readonly record struct IdbaAlignment(int ContigId, bool IsReverse, int RefFrom, int RefTo, int ContigLength, int MatchLength);

    /// <summary>
    /// IDBA-UD <c>AlignReads</c> + <c>CorrectReads</c> (<c>idba_ud.cpp</c>, <c>assembly_utility.cpp</c>, <c>misc/hash_aligner.cpp</c>, opened as text).
    /// Every read is aligned by the <c>HashAligner</c> to the contigs (those of at least <paramref name="minContigLength"/> bases are indexed
    /// by their seed k-mers at every second position of the forward strand; every k-mer of the read is looked up on both strands; a candidate
    /// placement must lie fully inside the contig and is accepted with at least <c>(int)(|read| × Similar)</c> matches; a read with two or more
    /// accepted placements is not aligned at all, <c>max_records = 1</c>). Aligned reads vote per contig position; a position is
    /// <b>confirmed</b> when the top vote exceeds four times the second, is ≥ <see cref="IdbaCorrectionOptions.MinMatch"/> and some read covers
    /// it at least ⌊median read length / 3⌋ bases from both of its ends, and the contig base becomes the winner. A read whose bases are all
    /// confirmed and which differs from the corrected contig in at most <see cref="IdbaCorrectionOptions.MaxMismatch"/> bases is replaced by the contig
    /// segment (confirmed bases). Non-ACGT bases are folded to A as in <c>AssembleDeBruijn</c>.
    /// </summary>
    /// <param name="reads">Reads (either orientation).</param>
    /// <param name="contigs">Contigs of the current iteration.</param>
    /// <param name="minContigLength">IDBA <c>--min_contig</c> (default <see cref="IdbaDefaultMinContigLength"/>): contigs shorter than this are not indexed.</param>
    /// <param name="options">Alignment and correction parameters; null = IDBA-UD defaults.</param>
    public static IdbaCorrectionResult CorrectReadsIdba(
        IReadOnlyList<string> reads, IReadOnlyList<string> contigs, int minContigLength = IdbaDefaultMinContigLength,
        IdbaCorrectionOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentNullException.ThrowIfNull(contigs);
        ArgumentOutOfRangeException.ThrowIfNegative(minContigLength);
        options ??= new IdbaCorrectionOptions();
        options.Validate();

        var fr = reads.Select(r => r == null ? string.Empty : FoldToAcgt(r)).ToArray();
        var fc = contigs.Select(c => c == null ? string.Empty : FoldToAcgt(c)).ToArray();
        if (fr.Length == 0 || fc.Length == 0)
            return new IdbaCorrectionResult(fr, fc, 0, 0, 0, 0);

        return CorrectReadsIdbaCore(fr, fc, AlignReadsIdba(fr, fc, minContigLength, options), options);
    }

    /// <summary><c>CorrectReads</c> on reads already aligned by <see cref="AlignReadsIdba"/> (the alignment file idba_ud also feeds to <c>EstimateDistance</c> and the <c>LocalAssembler</c>).</summary>
    private static IdbaCorrectionResult CorrectReadsIdbaCore(string[] fr, string[] fc, IdbaAlignment?[] alignments, IdbaCorrectionOptions options)
    {
        int aligned = alignments.Count(a => a != null);

        // idba_ud read_length = AssemblyInfo::read_length(): Histgram::median() = the element at sorted index size/2.
        int readLength = fr.Select(r => r.Length).Order().ElementAt(fr.Length / 2);
        int third = readLength / 3;

        var votes = new int[fc.Length][];
        var inner = new int[fc.Length][];
        for (int c = 0; c < fc.Length; c++)
        {
            votes[c] = new int[fc[c].Length * 4];
            inner[c] = new int[fc[c].Length];
        }

        for (int i = 0; i < fr.Length; i++)
        {
            if (alignments[i] is not { } a)
                continue;
            string s = a.IsReverse ? ReverseComplement(fr[i]) : fr[i];
            int from = a.IsReverse ? a.ContigLength - a.RefTo : a.RefFrom;
            for (int j = 0; j < s.Length; j++)
            {
                votes[a.ContigId][(from + j) * 4 + BaseIndex(s[j])]++;
                if (Math.Min(j, s.Length - j) >= third)
                    inner[a.ContigId][from + j]++;
            }
        }

        var corrected = fc.Select(c => c.ToCharArray()).ToArray();
        var best = new int[fc.Length][];
        int confirmed = 0;
        Span<int> aux = stackalloc int[4];
        for (int c = 0; c < fc.Length; c++)
        {
            best[c] = new int[fc[c].Length];
            Array.Fill(best[c], -1);
            for (int p = 0; p < fc[c].Length; p++)
            {
                for (int b = 0; b < 4; b++)
                    aux[b] = votes[c][p * 4 + b];
                int top = 0, second = 0;
                foreach (int v in aux)
                {
                    if (v > top) { second = top; top = v; }
                    else if (v > second) second = v;
                }

                if (top > second * 4 && top >= options.MinMatch && inner[c][p] >= 1)
                {
                    confirmed++;
                    int win = -1;
                    for (int b = 0; b < 4; b++)
                        if (aux[b] == top)
                            win = b;
                    corrected[c][p] = DnaBases[win];
                    best[c][p] = win;
                }
            }
        }

        var outReads = new string[fr.Length];
        int correctedReads = 0, correctedBases = 0;
        for (int i = 0; i < fr.Length; i++)
        {
            if (alignments[i] is not { } a)
            {
                outReads[i] = fr[i];
                continue;
            }

            string s = a.IsReverse ? ReverseComplement(fr[i]) : fr[i];
            int from = a.IsReverse ? a.ContigLength - a.RefTo : a.RefFrom;
            int match = 0;
            bool allConfirmed = true;
            for (int j = 0; j < s.Length; j++)
            {
                if (s[j] == corrected[a.ContigId][from + j])
                    match++;
                if (best[a.ContigId][from + j] == -1)
                    allConfirmed = false;
            }

            if (match >= s.Length - options.MaxMismatch && allConfirmed)
            {
                correctedReads++;
                var chars = s.ToCharArray();
                for (int j = 0; j < chars.Length; j++)
                {
                    int b = best[a.ContigId][from + j];
                    if (b != -1 && chars[j] != corrected[a.ContigId][from + j])
                    {
                        chars[j] = DnaBases[b];
                        correctedBases++;
                    }
                }

                s = new string(chars);
            }

            outReads[i] = a.IsReverse ? ReverseComplement(s) : s;
        }

        return new IdbaCorrectionResult(
            outReads, corrected.Select(c => new string(c)).ToArray(), aligned, confirmed, correctedReads, correctedBases);
    }

    /// <summary>idba_ud <c>AlignReads(..., is_all = true)</c>: the unique placement of every read (null = not aligned).</summary>
    private static IdbaAlignment?[] AlignReadsIdba(string[] reads, string[] contigs, int minContigLength, IdbaCorrectionOptions options)
    {
        var index = BuildIdbaSeedIndex(contigs, options.SeedKmerSize, minContigLength);
        var alignments = new IdbaAlignment?[reads.Length];
        for (int i = 0; i < reads.Length; i++)
            alignments[i] = AlignReadIdba(reads[i], contigs, index, options);
        return alignments;
    }

    private static int BaseIndex(char c) => c switch { 'A' => 0, 'C' => 1, 'G' => 2, _ => 3 };

    /// <summary><c>HashAligner::InsertSequence</c>: canonical seed k-mer → (contig, forward offset) at every <see cref="IdbaCorrectionOptions.SeedStep"/>-th k-mer end.</summary>
    private static Dictionary<string, List<(int Id, int Offset)>> BuildIdbaSeedIndex(string[] contigs, int k, int minLength)
    {
        var index = new Dictionary<string, List<(int, int)>>(StringComparer.Ordinal);
        for (int id = 0; id < contigs.Length; id++)
        {
            string s = contigs[id];
            if (s.Length < minLength)
                continue;
            int last = -1;
            for (int i = k - 1; i < s.Length; i++)
            {
                if (i - last < IdbaCorrectionOptions.SeedStep)
                    continue;
                last = i;
                string key = CanonicalKmer(s.AsSpan(i + 1 - k, k));
                if (!index.TryGetValue(key, out var list))
                    index[key] = list = new List<(int, int)>();
                list.Add((id, i + 1 - k));
            }
        }

        return index;
    }

    /// <summary><c>HashAligner::AlignRead(seq, records, min_match, max_records = 1)</c>: the unique placement with ≥ min_match matches, else null.</summary>
    private static IdbaAlignment? AlignReadIdba(
        string read, string[] contigs, Dictionary<string, List<(int Id, int Offset)>> index, IdbaCorrectionOptions o)
    {
        int k = o.SeedKmerSize;
        int minMatch = (int)(read.Length * o.Similar);
        var seen = new HashSet<(int, bool, int)>();
        IdbaAlignment? found = null;
        for (int i = k - 1; i < read.Length; i++)
        {
            var kmer = read.AsSpan(i + 1 - k, k);
            if (!index.TryGetValue(CanonicalKmer(kmer), out var list))
                continue;
            foreach (var (id, offset) in list)
            {
                string c = contigs[id];
                int n = c.Length;
                bool reverse = !kmer.SequenceEqual(c.AsSpan(offset, k));
                int o2 = reverse ? n - (offset + k) : offset;
                int from = o2 - (i + 1 - k);
                int to = from + read.Length;
                if (from < 0 || to > n || !seen.Add((id, reverse, from)))
                    continue;

                int mismatch = 0;
                for (int p = 0; p < read.Length; p++)
                {
                    char refBase = reverse ? Complement(c[n - 1 - (from + p)]) : c[from + p];
                    if (read[p] != refBase)
                        mismatch++;
                }

                int match = mismatch > read.Length - minMatch ? 0 : read.Length - mismatch;
                if (match < minMatch)
                    continue;
                if (found != null)
                    return null; // max_records = 1: a second accepted placement discards the read
                found = new IdbaAlignment(id, reverse, from, to, n, match);
            }
        }

        return found;
    }

    /// <summary>IDBA <c>3 - c</c> on the 2-bit code: A,C,G,T complement via the canonical <see cref="SequenceExtensions.GetComplementBase(char)"/>; any other symbol is code 0 (A) (the complement of code 0 is read back as <c>A</c>, as before).</summary>
    private static char Complement(char c) => c is 'A' or 'C' or 'G' or 'T' ? SequenceExtensions.GetComplementBase(c) : 'A';
}
