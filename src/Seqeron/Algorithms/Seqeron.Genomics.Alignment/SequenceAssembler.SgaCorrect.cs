using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>The <c>-a</c> switch of <c>sga correct</c>.</summary>
public enum SgaCorrectionAlgorithm
{
    /// <summary><c>-a kmer</c> (default): bases not covered by a solid k-mer are changed one at a time.</summary>
    Kmer,

    /// <summary><c>-a hybrid</c>: k-mer correction; a read that fails it is corrected from a multiple alignment of its overlaps.</summary>
    Hybrid,

    /// <summary><c>-a overlap</c>: consensus of the reads that share a k-mer with the read and overlap it.</summary>
    Overlap,
}

/// <summary>Switches of <c>sga correct</c> with the defaults of SGA 0.10.15.</summary>
public sealed record SgaCorrectOptions
{
    /// <summary><c>-a</c>.</summary>
    public SgaCorrectionAlgorithm Algorithm { get; init; } = SgaCorrectionAlgorithm.Kmer;

    /// <summary><c>-k</c> (31): k of the k-mer corrector and of the seeds of the overlap corrector.</summary>
    public int KmerLength { get; init; } = 31;

    /// <summary><c>-x</c> (3): support a k-mer needs for a base of Phred score ≥ 20; one more is needed below (no quality = Phred 15).</summary>
    public int KmerThreshold { get; init; } = 3;

    /// <summary><c>-i</c> (10): correction rounds of the k-mer corrector.</summary>
    public int KmerRounds { get; init; } = 10;

    /// <summary><c>-O</c> (1): the corrected k-mer must occur at least this many times more than the old one.</summary>
    public int CountOffset { get; init; } = 1;

    /// <summary><c>--discard</c>: reads that fail QC go to the discard stream instead of the output.</summary>
    public bool Discard { get; init; }

    /// <summary><c>-e</c> (0.04): error rate of an overlap (overlap corrector).</summary>
    public double ErrorRate { get; init; } = 0.04;

    /// <summary><c>-m</c> (45): minimum overlap (overlap corrector).</summary>
    public int MinOverlap { get; init; } = 45;

    /// <summary><c>-M</c> (4): count the most frequent base needs before a base is changed to it.</summary>
    public int MinCountMaxBase { get; init; } = 4;

    /// <summary><c>-X</c> (2): only bases seen fewer times than this are changed.</summary>
    public int BaseThreshold { get; init; } = 2;

    /// <summary><c>-c</c> (5): count at which a column is a conflict (reads with the other allele are dropped).</summary>
    public int ConflictCutoff { get; init; } = 5;

    /// <summary><c>-r</c> (1): rounds of the overlap corrector.</summary>
    public int OverlapRounds { get; init; } = 1;

    /// <summary><c>--learn</c>: choose <c>-x</c> from the k-mer counts of 10000 random reads (the program seeds <c>rand()</c> with the time; here <see cref="LearnSeed"/>).</summary>
    public bool Learn { get; init; }

    /// <summary>Seed of <c>srand</c> for <see cref="Learn"/>; 0 = the current time, as the program does.</summary>
    public uint LearnSeed { get; init; }

    /// <summary><c>--metrics</c>: collect the error metrics text.</summary>
    public bool Metrics { get; init; }
}

/// <summary>One read of <see cref="SequenceAssembler.SgaCorrect"/>.</summary>
/// <param name="Id">Read identifier.</param>
/// <param name="Sequence">Corrected sequence (the input sequence when the k-mer corrector fails).</param>
/// <param name="Quality">The input quality string, unchanged, or null.</param>
/// <param name="KmerPassed">The k-mer corrector made every base solid.</param>
/// <param name="OverlapPassed">The overlap corrector produced a consensus.</param>
public sealed record SgaCorrectedRead(string Id, string Sequence, string? Quality, bool KmerPassed, bool OverlapPassed)
{
    /// <summary>The read passed one of the two quality checks.</summary>
    public bool Passed => KmerPassed || OverlapPassed;
}

/// <summary>Result of <see cref="SequenceAssembler.SgaCorrect"/>.</summary>
/// <param name="Reads">All reads in input order.</param>
/// <param name="Output">Text of the output file (FASTA, or FASTQ for reads with qualities); with <see cref="SgaCorrectOptions.Discard"/> only the reads that passed.</param>
/// <param name="DiscardOutput">Text of the <c>.discard.fa</c> file (empty without <see cref="SgaCorrectOptions.Discard"/>).</param>
/// <param name="KmerPassed">Reads that passed the k-mer check.</param>
/// <param name="OverlapPassed">Reads that passed the overlap check.</param>
/// <param name="Failed">Reads that failed both.</param>
/// <param name="KmerThreshold">The <c>-x</c> used (learned with <c>--learn</c>).</param>
/// <param name="Metrics">Text of the <c>--metrics</c> file, or empty.</param>
public sealed record SgaCorrectResult(
    IReadOnlyList<SgaCorrectedRead> Reads, string Output, string DiscardOutput, int KmerPassed, int OverlapPassed, int Failed, int KmerThreshold, string Metrics);

public static partial class SequenceAssembler
{
    #region sga correct (Algorithm/ErrorCorrectProcess.cpp, Algorithm/KmerOverlaps.cpp, Thirdparty/overlapper.cpp, Thirdparty/multiple_alignment.cpp)

    /// <summary>
    /// <c>sga correct</c> (SGA 0.10.15) over a read set: the FM-index of <paramref name="indexReads"/> (default: the reads themselves, as <c>sga index</c> + <c>sga correct</c> do) supplies the k-mer counts and the overlaps.
    /// </summary>
    /// <param name="reads">Reads (A, C, G, T only; upper-cased); qualities are Phred+33.</param>
    /// <param name="options">Switches (null = program defaults).</param>
    /// <param name="indexReads">Reads of the index when they differ from the corrected ones (<c>-p</c>).</param>
    /// <exception cref="ArgumentException">A read is null, empty or contains a base other than A, C, G, T, or a quality string has the wrong length.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A switch is outside the range the program accepts.</exception>
    /// <exception cref="InvalidOperationException"><c>--learn</c> finds no threshold (the program exits).</exception>
    public static SgaCorrectResult SgaCorrect(IReadOnlyList<SgaRead> reads, SgaCorrectOptions? options = null, IReadOnlyList<SgaRead>? indexReads = null)
    {
        var seqs = SgaValidateReads(reads, nameof(reads));
        var opt = options ?? new SgaCorrectOptions();
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(opt.OverlapRounds);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(opt.KmerRounds);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(opt.KmerLength);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(opt.KmerThreshold);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(opt.BaseThreshold);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(opt.MinCountMaxBase);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(opt.CountOffset);
        ArgumentOutOfRangeException.ThrowIfNegative(opt.MinOverlap);
        ArgumentOutOfRangeException.ThrowIfNegative(opt.ConflictCutoff);
        if (double.IsNaN(opt.ErrorRate) || opt.ErrorRate > 1)
            throw new ArgumentOutOfRangeException(nameof(options), opt.ErrorRate, "Invalid error-rate parameter.");
        if (!Enum.IsDefined(opt.Algorithm))
            throw new ArgumentOutOfRangeException(nameof(options), opt.Algorithm, "Unknown correction algorithm.");
        for (int i = 0; i < reads.Count; i++)
            if (reads[i].Quality is { Length: > 0 } q && q.Length != seqs[i].Length)
                throw new ArgumentException($"Read {i}: the quality string does not have the length of the sequence.", nameof(reads));

        var indexSeqs = indexReads is null ? seqs : SgaValidateReads(indexReads, nameof(indexReads));
        var kept = new StringBuilder();
        var discard = new StringBuilder();
        var list = new List<SgaCorrectedRead>(reads.Count);
        var metrics = opt.Metrics ? new SgaCorrectMetrics() : null;
        int kmerPassed = 0, overlapPassed = 0, failed = 0;
        int threshold = opt.KmerThreshold;
        if (indexSeqs.Length > 0)
        {
            var index = new ReadFmIndex(indexSeqs);
            if (opt.Learn)
                threshold = SgaLearnKmerThreshold(index, indexSeqs, opt);
            var counts = new Dictionary<string, int>(StringComparer.Ordinal);
            for (int i = 0; i < seqs.Length; i++)
            {
                string? quality = reads[i].Quality is { Length: > 0 } q ? q : null;
                var (corrected, kmer, overlap) = SgaCorrectRead(index, indexSeqs, seqs[i], quality, opt, threshold, counts);
                var read = new SgaCorrectedRead(reads[i].Id, corrected, quality, kmer, overlap);
                list.Add(read);
                if (kmer)
                    kmerPassed++;
                else if (overlap)
                    overlapPassed++;
                else
                    failed++;
                if (read.Passed)
                    metrics?.Collect(seqs[i], corrected, quality);

                var sink = read.Passed || !opt.Discard ? kept : discard;
                if (quality is null)
                    sink.Append('>').Append(read.Id).Append('\n').Append(corrected).Append('\n');
                else
                    sink.Append('@').Append(read.Id).Append('\n').Append(corrected).Append("\n+\n").Append(quality).Append('\n');
            }
        }
        else if (seqs.Length > 0)
        {
            throw new ArgumentException("The index has no reads.", nameof(indexReads));
        }

        return new SgaCorrectResult(list, kept.ToString(), discard.ToString(), kmerPassed, overlapPassed, failed, threshold, metrics?.Text() ?? string.Empty);
    }

    private static (string Sequence, bool KmerQc, bool OverlapQc) SgaCorrectRead(
        ReadFmIndex index, string[] indexReads, string seq, string? quality, SgaCorrectOptions opt, int threshold, Dictionary<string, int> counts)
    {
        if (opt.Algorithm != SgaCorrectionAlgorithm.Overlap)
        {
            var (corrected, ok) = SgaKmerCorrection(index, seq, quality, opt, threshold, counts);
            if (ok || opt.Algorithm == SgaCorrectionAlgorithm.Kmer)
                return (corrected, ok, false);
        }

        var (consensus, passed) = SgaOverlapCorrection(index, indexReads, seq, opt);
        return (consensus, false, passed);
    }

    private static int SgaCountBothStrands(ReadFmIndex index, string kmer, Dictionary<string, int> cache)
    {
        if (!cache.TryGetValue(kmer, out int count))
            cache[kmer] = count = index.CountOccurrencesBothStrands(kmer);
        return count;
    }

    /// <summary><c>ErrorCorrectProcess::kmerCorrection</c> with <c>CorrectionThresholds</c>.</summary>
    private static (string Sequence, bool Passed) SgaKmerCorrection(
        ReadFmIndex index, string original, string? quality, SgaCorrectOptions opt, int baseSupport, Dictionary<string, int> cache)
    {
        int k = opt.KmerLength;
        int n = original.Length;
        if (n < k)
            return (original, false);

        int Required(int phred) => phred >= 20 ? baseSupport : baseSupport + 1;
        int Phred(int i) => quality is null ? 15 : quality[i] - 33;

        int nk = n - k + 1;
        var minPhred = new int[nk];
        for (int i = 0; i < nk; i++)
        {
            int min = int.MaxValue;
            for (int j = i; j < i + k; j++)
                min = Math.Min(min, Phred(j));
            minPhred[i] = min;
        }

        var seq = original.ToCharArray();
        var countVector = new int[nk];
        var solid = new bool[n];
        bool allSolid;
        int rounds = 0;
        bool done = false;
        do
        {
            Array.Clear(solid);
            string current = new(seq);
            for (int i = 0; i < nk; i++)
            {
                int count = SgaCountBothStrands(index, current.Substring(i, k), cache);
                countVector[i] = count;
                if (count >= Required(minPhred[i]))
                    Array.Fill(solid, true, i, k);
            }

            allSolid = Array.TrueForAll(solid, s => s);
            if (allSolid || rounds++ > opt.KmerRounds)
                break;

            bool corrected = false;
            for (int i = 0; i < n; i++)
            {
                if (solid[i])
                    continue;
                int need = Required(Phred(i));
                int left = i + 1 >= k ? i + 1 - k : 0;
                corrected = SgaAttemptKmerCorrection(index, i, left, Math.Max(countVector[left] + opt.CountOffset, need), seq, k, cache);
                if (corrected)
                    break;
                int right = Math.Min(i, n - k);
                corrected = SgaAttemptKmerCorrection(index, i, right, Math.Max(countVector[right] + opt.CountOffset, need), seq, k, cache);
                if (corrected)
                    break;
            }

            done = !corrected;
        }
        while (!done);

        return allSolid ? (new string(seq), true) : (original, false);
    }

    private static bool SgaAttemptKmerCorrection(ReadFmIndex index, int i, int start, int minCount, char[] seq, int k, Dictionary<string, int> cache)
    {
        var kmer = new char[k];
        Array.Copy(seq, start, kmer, 0, k);
        char original = seq[i];
        char best = '\0';
        foreach (char b in "ACGT")
        {
            if (b == original)
                continue;
            kmer[i - start] = b;
            if (SgaCountBothStrands(index, new string(kmer), cache) >= minCount)
            {
                if (best != '\0')
                    return false;
                best = b;
            }
        }

        if (best == '\0')
            return false;
        seq[i] = best;
        return true;
    }

    /// <summary><c>KmerDistribution::findErrorBoundaryByRatio(2.0)</c> over the k-mer counts of 10000 reads drawn with <c>rand()</c>.</summary>
    private static int SgaLearnKmerThreshold(ReadFmIndex index, string[] indexReads, SgaCorrectOptions opt)
    {
        var random = new Infrastructure.GlibcRandom(opt.LearnSeed != 0 ? opt.LearnSeed : unchecked((uint)DateTimeOffset.UtcNow.ToUnixTimeSeconds()));
        var histogram = new int[1001];
        var cache = new Dictionary<string, int>(StringComparer.Ordinal);
        for (int i = 0; i < 10000; i++)
        {
            string s = indexReads[random.Next() % indexReads.Length];
            for (int j = 0; j + opt.KmerLength <= s.Length; j++)
            {
                int count = SgaCountBothStrands(index, s.Substring(j, opt.KmerLength), cache);
                if (count <= 1000)
                    histogram[count]++;
            }
        }

        int mode = -1, modeCount = -1;
        for (int i = 5; i < histogram.Length; i++)
            if (histogram[i] > modeCount)
            {
                modeCount = histogram[i];
                mode = i;
            }

        for (int i = 1; i < mode - 1; i++)
            if ((double)histogram[i] / histogram[i + 1] < 2.0)
                return i;
        throw new InvalidOperationException("Error k-mer threshold learning failed: the k-mer may be too long or the coverage too low.");
    }

    // ---------------------------------------------------------------- overlap correction

    /// <summary><c>ErrorCorrectProcess::overlapCorrectionNew</c>.</summary>
    private static (string Sequence, bool Passed) SgaOverlapCorrection(ReadFmIndex index, string[] indexReads, string original, SgaCorrectOptions opt)
    {
        string current = original;
        string consensus = string.Empty;
        double minIdentity = 1.0 - Math.Max(opt.ErrorRate, 0.0);
        for (int round = 0; round < opt.OverlapRounds; round++)
        {
            var maf = new SgaMultipleAlignment(current);
            foreach (var (match, overlap) in SgaRetrieveMatches(index, indexReads, current, opt.KmerLength, opt.MinOverlap, minIdentity, 20))
                maf.Add(match, overlap);
            maf.FilterByCount(opt.ConflictCutoff);
            string next = maf.Consensus(opt.BaseThreshold, opt.MinCountMaxBase);
            // an unchanged sequence is a fixed point: every later round would return it again
            if (round == opt.OverlapRounds - 1 || next == current)
            {
                consensus = next;
                break;
            }
            else
                current = next;
        }

        return consensus.Length != 0 ? (consensus, true) : (original, false);
    }

    /// <summary><c>Overlapper::SequenceOverlap</c>: inclusive match interval of both strings and the column operations (M, I = gap in the first, D = gap in the second).</summary>
    private sealed record SgaPairOverlap(int Start0, int End0, int Start1, int End1, string Ops, int EditDistance);

    /// <summary><c>KmerOverlaps::retrieveMatches</c>.</summary>
    private static List<(string Sequence, SgaPairOverlap Overlap)> SgaRetrieveMatches(
        ReadFmIndex index, string[] reads, string query, int k, int minOverlap, double minIdentity, int bandwidth)
    {
        var result = new List<(string, SgaPairOverlap)>();
        if (query.Length < k)
            return result;

        const int MaxIntervalSize = 200;
        // KmerMatchMap: std::unordered_map<KmerMatch, bool> keyed by (row, strand) with hash = row; its iteration order decides which k-mer position stands for a matched read
        var prematch = new Dictionary<(int Row, bool Reverse), int>();
        var order = new LibstdcxxUnorderedKeys<(int Row, bool Reverse)>(key => (ulong)key.Row);
        var positions = new List<int>();
        var visited = new List<bool>();
        for (int i = 0; i + k <= query.Length; i++)
        {
            string kmer = query.Substring(i, k);
            for (int strand = 0; strand < 2; strand++)
            {
                var (lo, hi) = index.FindInterval(strand == 0 ? kmer : ReverseComplement(kmer));
                if (hi < lo || hi - lo + 1 >= MaxIntervalSize)
                    continue;
                for (int j = lo; j <= hi; j++)
                    if (prematch.TryAdd((j, strand == 1), positions.Count))
                    {
                        order.Add((j, strand == 1));
                        positions.Add(i);
                        visited.Add(false);
                    }
            }
        }

        var bwt = index.Forward;
        var matches = new SortedDictionary<(int Read, bool Reverse), int>();
        foreach (var key in order.Keys)
        {
            int slot = prematch[key];
            if (visited[slot])
                continue;
            visited[slot] = true;
            int row = key.Row;
            while (true)
            {
                int b = bwt.Char(row);
                row = bwt.Pc(b) + bwt.Occ(b, row - 1);
                if (prematch.TryGetValue((row, key.Reverse), out int other))
                {
                    if (visited[other])
                        break;
                    visited[other] = true;
                }

                if (b == 0)
                {
                    // row is now the rank of the read among the '$' symbols of the BWT: lookupLexoRank
                    matches.TryAdd((bwt.ReadOfRank(row), key.Reverse), positions[slot]);
                    break;
                }
            }
        }

        foreach (var ((read, reverse), position) in matches)
        {
            string match = reads[read];
            if (reverse)
                match = ReverseComplement(match);
            if (match == query)
                continue;

            string seed = query.Substring(position, k);
            int pos0 = query.IndexOf(seed, StringComparison.Ordinal);
            int pos1 = match.IndexOf(seed, StringComparison.Ordinal);
            if (pos1 < 0)
                throw new InvalidOperationException("SGA assertion pos_1 != std::string::npos failed.");
            bool repeated = query.IndexOf(seed, pos0 + 1, StringComparison.Ordinal) >= 0 || match.IndexOf(seed, pos1 + 1, StringComparison.Ordinal) >= 0;
            var overlap = repeated ? SgaComputeOverlap(query, match) : SgaExtendMatch(query, match, pos0, pos1, bandwidth);
            double identity = (double)(overlap.Ops.Length - overlap.EditDistance) * 100.0 / overlap.Ops.Length;
            if (overlap.Ops.Length >= minOverlap && identity / 100 >= minIdentity)
                result.Add((match, overlap));
        }

        return result;
    }

    /// <summary><c>Overlapper::computeOverlap</c> with <c>default_params</c> (match 2, gap -6, mismatch -3; end gaps free).</summary>
    private static SgaPairOverlap SgaComputeOverlap(string s1, string s2)
    {
        const int Match = 2, Gap = -6, Mismatch = -3;
        int cols = s1.Length + 1, rows = s2.Length + 1;
        var m = new int[cols, rows];
        for (int i = 1; i < cols; i++)
            for (int j = 1; j < rows; j++)
            {
                int diagonal = m[i - 1, j - 1] + (s1[i - 1] == s2[j - 1] ? Match : Mismatch);
                m[i, j] = Math.Max(Math.Max(diagonal, m[i, j - 1] + Gap), m[i - 1, j] + Gap);
            }

        return SgaTraceback(s1, s2, (i, j) => m[i, j], Match, Mismatch, Gap);
    }

    /// <summary>The end selection and traceback shared by <c>computeOverlap</c> and <c>extendMatch</c>.</summary>
    private static SgaPairOverlap SgaTraceback(string s1, string s2, Func<int, int, int> score, int match, int mismatch, int gap)
    {
        int cols = s1.Length + 1, rows = s2.Length + 1;
        int maxRow = int.MinValue, maxColumn = int.MinValue, maxRowIndex = 0, maxColumnIndex = 0;
        for (int i = 1; i < cols; i++)
        {
            int v = score(i, rows - 1);
            if (v > maxRow)
            {
                maxRow = v;
                maxRowIndex = i;
            }
        }

        for (int j = 1; j < rows; j++)
        {
            int v = score(cols - 1, j);
            if (v > maxColumn)
            {
                maxColumn = v;
                maxColumnIndex = j;
            }
        }

        int x = maxColumn > maxRow ? cols - 1 : maxRowIndex;
        int y = maxColumn > maxRow ? maxColumnIndex : rows - 1;
        int end0 = x - 1, end1 = y - 1;
        var ops = new List<char>();
        int edits = 0;
        while (x > 0 && y > 0)
        {
            bool isMatch = s1[x - 1] == s2[y - 1];
            int current = score(x, y);
            if (current == unchecked(score(x, y - 1) + gap))
            {
                ops.Add('I');
                y--;
                edits++;
            }
            else if (current == unchecked(score(x - 1, y) + gap))
            {
                ops.Add('D');
                x--;
                edits++;
            }
            else
            {
                if (current != unchecked(score(x - 1, y - 1) + (isMatch ? match : mismatch)))
                    throw new InvalidOperationException("SGA assertion failed in the overlap traceback.");
                if (!isMatch)
                    edits++;
                ops.Add('M');
                x--;
                y--;
            }
        }

        ops.Reverse();
        return new SgaPairOverlap(x, end0, y, end1, new string(ops.ToArray()), edits);
    }

    /// <summary><c>Overlapper::extendMatch</c>: banded extension (match 2, mismatch -3, gap -5) around the diagonal of a seed.</summary>
    private static SgaPairOverlap SgaExtendMatch(string s1, string s2, int start1, int start2, int bandWidth)
    {
        const int Match = 2, Gap = -5, Mismatch = -3;
        const int Invalid = int.MinValue;
        int cols = s1.Length + 1, rows = s2.Length + 1;
        int half = bandWidth / 2;
        int width = half * 2 + 1;
        var cells = new int[cols * width];
        int origin = start2 - start1 + 1 - (half + 1);

        int Index(int i, int j)
        {
            int r = j - (origin + i);
            return r >= 0 && r < width ? i * width + r : -1;
        }

        for (int i = 1; i < cols; i++)
        {
            int j = origin + i;
            int endRow = j + width;
            if (j < 1)
                j = 1;
            if (endRow > rows)
                endRow = rows;
            if (endRow <= 0 || j >= rows || j >= endRow)
                continue;

            int curr = Index(i, j);
            int left = Index(i - 1, j);
            int diag = Index(i - 1, j - 1);
            if (curr < 0 || diag < 0)
                throw new InvalidOperationException("SGA assertion failed in Overlapper::extendMatch (band).");
            int diagonal = cells[diag] + (s1[i - 1] == s2[j - 1] ? Match : Mismatch);
            int leftScore = left != -1 ? cells[left] + Gap : Invalid;
            cells[curr] = Math.Max(leftScore, diagonal);
            curr++;
            left = left == -1 ? Index(i - 1, j + 1) : left + 1;
            diag++;
            j++;
            while (j < endRow - 1)
            {
                diagonal = cells[diag] + (s1[i - 1] == s2[j - 1] ? Match : Mismatch);
                cells[curr] = Math.Max(Math.Max(diagonal, cells[left] + Gap), cells[curr - 1] + Gap);
                curr++;
                left++;
                diag++;
                j++;
            }

            if (j != endRow)
            {
                diagonal = cells[diag] + (s1[i - 1] == s2[j - 1] ? Match : Mismatch);
                cells[curr] = Math.Max(diagonal, cells[curr - 1] + Gap);
            }
        }

        return SgaTraceback(s1, s2, (i, j) =>
        {
            int idx = Index(i, j);
            return idx >= 0 ? cells[idx] : Invalid;
        }, Match, Mismatch, Gap);
    }

    /// <summary><c>MultipleAlignment</c>: rows as padded strings with leading and trailing column counts.</summary>
    private sealed class SgaMultipleAlignment
    {
        private sealed class Row
        {
            public required StringBuilder Padded;
            public int Leading, Trailing;

            public int Columns => Leading + Padded.Length + Trailing;

            public char Symbol(int column) => column < Leading || column >= Leading + Padded.Length ? '\0' : Padded[column - Leading];

            public void InsertGapBefore(int column)
            {
                if (column <= Leading)
                {
                    Leading++;
                }
                else
                {
                    int at = column - Leading;
                    if (at < Padded.Length)
                        Padded.Insert(at, '-');
                    else
                        Trailing++;
                }
            }
        }

        private readonly List<Row> _rows;

        public SgaMultipleAlignment(string query) => _rows = new List<Row> { new() { Padded = new StringBuilder(query) } };

        public void Add(string sequence, SgaPairOverlap overlap)
        {
            var template = _rows[0];
            int templateIndex = -1;
            for (int i = 0, bases = 0; i < template.Padded.Length; i++)
            {
                if (template.Padded[i] == '-')
                    continue;
                if (bases++ == overlap.Start0)
                {
                    templateIndex = i;
                    break;
                }
            }

            if (templateIndex < 0)
                throw new InvalidOperationException("SGA assertion failed: base index out of bounds.");
            int incoming = overlap.Start1;
            int templateLeading = template.Leading;
            int incomingLeading = templateIndex + templateLeading;
            var padded = new StringBuilder();
            string ops = overlap.Ops;
            int c = 0;
            while (c < ops.Length)
            {
                if (templateIndex < template.Padded.Length && template.Padded[templateIndex] == '-')
                {
                    if (ops[c] == 'I')
                    {
                        padded.Append(sequence[incoming++]);
                        c++;
                    }
                    else
                    {
                        padded.Append('-');
                    }

                    templateIndex++;
                    continue;
                }

                switch (ops[c])
                {
                    case 'M':
                        padded.Append(sequence[incoming++]);
                        break;
                    case 'I':
                        foreach (var row in _rows)
                            row.InsertGapBefore(templateIndex + templateLeading);
                        padded.Append(sequence[incoming++]);
                        break;
                    default:
                        padded.Append('-');
                        break;
                }

                c++;
                templateIndex++;
            }

            _rows.Add(new Row { Padded = padded, Leading = incomingLeading, Trailing = template.Columns - padded.Length - incomingLeading });
        }

        private static int SymbolIndex(char c) => c switch { 'A' => 0, 'C' => 1, 'G' => 2, 'T' => 3, '-' => 5, _ => 4 };

        private void ColumnCounts(int column, Span<int> counts)
        {
            counts.Clear();
            foreach (var row in _rows)
            {
                char s = row.Symbol(column);
                if (s != '\0')
                    counts[SymbolIndex(s)]++;
            }
        }

        public void FilterByCount(int minCount)
        {
            var query = _rows[0];
            int start = query.Leading, end = query.Columns - query.Trailing - 1;
            var keep = new bool[_rows.Count];
            Array.Fill(keep, true);
            Span<int> counts = stackalloc int[6];
            for (int c = start; c <= end; c++)
            {
                ColumnCounts(c, counts);
                char baseSymbol = query.Symbol(c);
                if (baseSymbol == '\0')
                    continue;
                int above = 0;
                foreach (int n in counts)
                    if (n >= minCount)
                        above++;
                if (above > 1 && counts[SymbolIndex(baseSymbol)] >= minCount)
                {
                    for (int i = 1; i < _rows.Count; i++)
                    {
                        char s = _rows[i].Symbol(c);
                        if (s != '\0' && s != baseSymbol && counts[SymbolIndex(s)] >= minCount)
                            keep[i] = false;
                    }
                }
            }

            var filtered = _rows.Where((_, i) => keep[i]).ToList();
            _rows.Clear();
            _rows.AddRange(filtered);

            // trimEmptyColumns: the query row covers every column it had, so only leading/trailing columns can be empty
            bool Empty(int column) => _rows.TrueForAll(r => r.Symbol(column) == '\0');
            int total = _rows[0].Columns;
            int leading = 0;
            while (Empty(leading))
                leading++;
            int trailing = 0;
            while (Empty(total - 1 - trailing))
                trailing++;
            foreach (var row in _rows)
            {
                row.Leading -= leading;
                row.Trailing -= trailing;
            }
        }

        /// <summary><c>preqc generate_errors_per_base</c>: per base of the query, whether it differs from the column majority, is seen fewer than 4 times and the majority at least 3 times.</summary>
        public bool[] QueryErrors()
        {
            var query = _rows[0];
            var flags = new List<bool>();
            Span<int> counts = stackalloc int[6];
            for (int c = 0; c < query.Columns; c++)
            {
                char symbol = query.Symbol(c);
                if (symbol is '-' or '\0')
                    continue;
                ColumnCounts(c, counts);
                int own = 0, max = 0;
                char maxSymbol = '\0';
                for (int a = 0; a < 6; a++)
                {
                    if (counts[a] == 0)
                        continue;
                    if ("ACGTN-"[a] == symbol)
                        own = counts[a];
                    if (counts[a] > max)
                    {
                        max = counts[a];
                        maxSymbol = "ACGTN-"[a];
                    }
                }

                flags.Add(symbol != maxSymbol && own < 4 && max >= 3);
            }

            return flags.ToArray();
        }

        /// <summary><c>calculateBaseConsensusMinCoverage(base_threshold, 0, min_count_max_base)</c>.</summary>
        public string Consensus(int baseThreshold, int minCountMaxBase)
        {
            var query = _rows[0];
            var sb = new StringBuilder();
            int start = query.Leading, end = query.Columns - query.Trailing - 1;
            int lastGood = -1;
            Span<int> counts = stackalloc int[6];
            for (int c = start; c <= end; c++)
            {
                ColumnCounts(c, counts);
                char maxSymbol = '\0';
                int maxCount = -1, possible = 0;
                for (int a = 0; a < 6; a++)
                {
                    char symbol = "ACGTN-"[a];
                    if (symbol == 'N')
                        continue;
                    if (counts[a] >= minCountMaxBase)
                        possible++;
                    if (counts[a] > maxCount)
                    {
                        maxSymbol = symbol;
                        maxCount = counts[a];
                    }
                }

                char baseSymbol = query.Symbol(c);
                int baseCount = counts[SymbolIndex(baseSymbol)];
                char consensus = maxCount > baseCount && baseCount < baseThreshold && maxCount >= minCountMaxBase && possible == 1 ? maxSymbol : baseSymbol;
                if (consensus != '-')
                    sb.Append(consensus);
                lastGood = Math.Max(lastGood, sb.Length - 1);
            }

            return lastGood >= 0 ? sb.ToString(0, lastGood + 1) : string.Empty;
        }
    }

    /// <summary>Test hook: the iteration order of the keys after inserting them into the <c>std::unordered_map</c> model with the identity hash (as <c>KmerMatchKey</c>).</summary>
    internal static IReadOnlyList<int> ReplayLibstdcxxUnorderedKeys(IEnumerable<int> keys)
    {
        var order = new LibstdcxxUnorderedKeys<int>(k => (ulong)k);
        var seen = new HashSet<int>();
        foreach (int k in keys)
            if (seen.Add(k))
                order.Add(k);
        return order.Keys.ToList();
    }

    /// <summary>The <c>--metrics</c> counters of <c>ErrorCorrectPostProcess</c>.</summary>
    private sealed class SgaCorrectMetrics
    {
        private readonly SortedDictionary<long, (long Samples, long Errors)> _position = new();
        private readonly SortedDictionary<char, (long Samples, long Errors)> _base = new();
        private readonly SortedDictionary<string, (long Samples, long Errors)> _preceding = new(StringComparer.Ordinal);
        private readonly SortedDictionary<char, (long Samples, long Errors)> _quality = new();

        private static void Count<TKey>(SortedDictionary<TKey, (long Samples, long Errors)> map, TKey key, long samples, long errors) where TKey : notnull
        {
            map.TryGetValue(key, out var v);
            map[key] = (v.Samples + samples, v.Errors + errors);
        }

        public void Collect(string original, string corrected, string? quality)
        {
            const int Preceding = 2;
            for (int i = 0; i < original.Length; i++)
            {
                // a consensus may be shorter than the read; the program then reads past its end ('\0' differs from every base)
                bool error = i >= corrected.Length || original[i] != corrected[i];
                long e = error ? 1 : 0;
                Count(_position, i, 1, e);
                if (quality != null)
                    Count(_quality, quality[i], 1, e);
                Count(_base, original[i], 1, e);
                if (i > Preceding)
                    Count(_preceding, original.Substring(i - Preceding, Preceding), 1, e);
            }
        }

        public string Text()
        {
            var sb = new StringBuilder();
            void Write<TKey>(SortedDictionary<TKey, (long Samples, long Errors)> map, string leader, string header) where TKey : notnull
            {
                sb.Append(leader).Append(header).Append("\tsamples\terrors\tfraction\n");
                foreach (var (key, v) in map)
                    sb.Append(Convert.ToString(key, CultureInfo.InvariantCulture)).Append('\t').Append(v.Samples.ToString(CultureInfo.InvariantCulture)).Append('\t')
                      .Append(v.Errors.ToString(CultureInfo.InvariantCulture)).Append('\t').Append(CppDouble((double)v.Errors / v.Samples)).Append('\n');
            }

            Write(_position, "Bases corrected by position\n", "pos");
            Write(_base, "\nOriginal base that was corrected\n", "base");
            Write(_preceding, "\nkmer preceding the corrected base\n", "kmer");
            Write(_quality, "\nBases corrected by quality value\n\n", "quality");
            return sb.ToString();
        }
    }

    #endregion
}
