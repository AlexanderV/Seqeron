namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-TRIM-001 (B10 R19d, F1700-F1709) - seqtk `trimfq` (Phred error-probability trimming): the behaviour of the installed seqtk 1.4 (apt) is the reference; its
// source text is not opened, so the rules below were derived from the binary and are locked by tools/review/oracles/B10/seqtk_trimfq_oracle.py (>= 3000 reads over
// 40 option sets). Rules: the quality characters give the error probability p = 10^(-Q/10) with Q = max(char - 33, 3) (a character below Q3 is scored as Q3,
// p = 0.5012); the kept part is the maximum-scoring segment of the running sum s += (-q) - p (Mott / Durbin modified-Mott trimming, an empty segment when the sum never
// becomes positive); a segment shorter than `-l` is replaced by the window of exactly `-l` bases with the largest sum of raw quality characters (first on ties), or by
// the first `-l` bases when the segment is empty; a read not longer than `-l` is kept whole. `-b`/`-e`/`-L` (fixed trimming, any non-zero value disables the quality
// rule) cut `-b` bases from the left, `-e` from the right and keep at most `-L` bases of what is left (a read that would be empty becomes empty).
public static partial class SequenceAssembler
{
    // seqtk stk_trimfq: quality characters below Q3 are scored as Q3 (error probability 10^-0.3).
    private const int SeqtkMinQuality = 3;

    /// <summary>Options of <see cref="TrimFastqPhred"/> (<c>seqtk trimfq</c> defaults).</summary>
    /// <param name="ErrorRate"><c>-q</c>: error threshold <c>q</c> of the running sum <c>s += q - p</c> (default 0.05).</param>
    /// <param name="MinLength"><c>-l</c>: trim at most down to this many bases (default 30).</param>
    /// <param name="Left"><c>-b</c>: bases removed from the left; non-zero switches the quality rule off.</param>
    /// <param name="Right"><c>-e</c>: bases removed from the right; non-zero switches the quality rule off.</param>
    /// <param name="RetainLength"><c>-L</c>: keep at most this many bases from the 5' end (after <c>-b</c>); non-zero switches the quality rule off.</param>
    /// <param name="PhredOffset">ASCII offset of the quality characters (seqtk fixes 33).</param>
    public sealed record SeqtkTrimOptions(double ErrorRate = 0.05, int MinLength = 30, int Left = 0, int Right = 0, int RetainLength = 0, int PhredOffset = PhredAsciiOffset);

    /// <summary>
    /// <c>seqtk trimfq</c>: trims reads by Phred error probability (<see cref="SeqtkTrimOptions"/>), or by fixed lengths (<c>-b -e -L</c>).
    /// </summary>
    /// <param name="reads">Reads as (sequence, quality); a null or empty quality (FASTA input) is only trimmed by the fixed lengths.</param>
    /// <param name="options">Options; null = the defaults of the program.</param>
    /// <returns>One trimmed read per input read (seqtk writes empty reads too), in input order.</returns>
    /// <exception cref="ArgumentException">A quality string whose length differs from the sequence, or a quality character below the offset.</exception>
    public static IReadOnlyList<TrimmedRead> TrimFastqPhred(IReadOnlyList<(string sequence, string? quality)> reads, SeqtkTrimOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(reads);
        var o = options ?? new SeqtkTrimOptions();
        ArgumentOutOfRangeException.ThrowIfNegative(o.Left);
        ArgumentOutOfRangeException.ThrowIfNegative(o.Right);
        ArgumentOutOfRangeException.ThrowIfNegative(o.RetainLength);
        ArgumentOutOfRangeException.ThrowIfNegative(o.MinLength);
        var result = new List<TrimmedRead>(reads.Count);
        foreach (var (sequence, quality) in reads)
        {
            ArgumentNullException.ThrowIfNull(sequence);
            bool hasQuality = !string.IsNullOrEmpty(quality);
            if (hasQuality && quality!.Length != sequence.Length)
                throw new ArgumentException("Sequence and quality lengths must match.", nameof(reads));
            int beg, end;
            if (o.Left > 0 || o.Right > 0 || o.RetainLength > 0)
            {
                // fixed trimming: -b from the left, -e from the right (empty when nothing is left), then at most -L bases from the 5' end
                beg = o.Left;
                end = sequence.Length > o.Right ? sequence.Length - o.Right : 0;
                if (beg >= end) beg = end = 0;
                if (o.RetainLength > 0 && end - beg > o.RetainLength) end = beg + o.RetainLength;
            }
            else if (!hasQuality)
            {
                beg = 0;
                end = sequence.Length;
            }
            else
            {
                (beg, end) = PhredTrimIndex(quality!, o.ErrorRate, o.MinLength, o.PhredOffset);
            }

            result.Add(new TrimmedRead(sequence[beg..end], hasQuality ? quality![beg..end] : string.Empty));
        }

        return result;
    }

    /// <summary>
    /// The interval kept by the quality rule of <c>seqtk trimfq</c> (see <see cref="TrimFastqPhred"/>): half-open <c>[Start, Stop)</c>.
    /// </summary>
    /// <param name="quality">Quality characters.</param>
    /// <param name="errorRate"><c>-q</c> threshold.</param>
    /// <param name="minLength"><c>-l</c> minimum kept length.</param>
    /// <param name="phredOffset">ASCII offset of the quality characters.</param>
    public static (int Start, int Stop) PhredTrimIndex(string quality, double errorRate = 0.05, int minLength = 30, int phredOffset = PhredAsciiOffset)
    {
        ArgumentNullException.ThrowIfNull(quality);
        int n = quality.Length;
        double s = 0.0, max = 0.0;
        int beg = 0, end = 0, tmp = 0;
        for (int i = 0; i < n; i++)
        {
            int q = quality[i] - phredOffset;
            if (q < 0) throw new ArgumentException($"Quality character below the offset {phredOffset} at position {i}.", nameof(quality));
            s += errorRate - Math.Pow(10.0, -Math.Max(q, SeqtkMinQuality) / 10.0);
            if (s > max)
            {
                max = s;
                beg = tmp;
                end = i + 1;
            }
            else if (s < 0.0)
            {
                s = 0.0;
                tmp = i + 1;
            }
        }

        if (end - beg >= minLength) return (beg, end);
        if (n <= minLength) return (0, n);
        if (end == beg) return (0, minLength);
        // window of exactly minLength bases with the largest quality sum (first on ties)
        long window = 0;
        for (int i = 0; i < minLength; i++) window += quality[i];
        long best = window;
        int bestStart = 0;
        for (int i = minLength; i < n; i++)
        {
            window += quality[i] - quality[i - minLength];
            if (window > best)
            {
                best = window;
                bestStart = i - minLength + 1;
            }
        }

        return (bestStart, bestStart + minLength);
    }
}
