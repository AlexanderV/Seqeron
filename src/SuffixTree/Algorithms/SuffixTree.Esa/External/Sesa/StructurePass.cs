using System.Security.Cryptography;

namespace SuffixTree.Esa.External;

/// <summary>
/// The structure pass of the reader (ADR-003 section 6, work packages 1b.7f and S2.8): the arrays of a container agree with each other and with the text, in a pass that is linear in the length of the text, at 4-byte and 5-byte positions, for any
/// text that the container format holds. The suffix array is a permutation of 0..n with <c>SA[0] = n</c> (a bitmap of n + 1 bits) and every adjacent pair is in strictly ascending order, compared from the stored LCP on (<see cref="CheckSuffixArray{TPos}"/>);
/// the LCP array and the PSI array equal what the text and the suffix array define (<see cref="StructureLcpStage"/>: Kasai's scan in text order over Phi, the predecessor of every position, which the suffix array scanned once and distributed into
/// scratch files by the chunk of the text gives to each chunk: the distribution of PH4, 12 bytes per symbol of scratch, no random read of any section); the RMQ levels equal the minima of the LCP array; the child table equals the one the LCP array
/// defines and the header statistics are recomputed (<see cref="StructureChildCheck"/>: the lcp-interval scan with a stack that spills to a file when the tree is deeper than the memory limit); every packed symbol is below sigma and the symbol counts
/// equal a recount; BUILD_INFO has the lines it claims. An adversarial container that is consistent in every check cannot be told from a valid one; the threat model of this level is accidental damage and the damage that the tests of the reader
/// inject (a file from an untrusted source stays memory safe in <see cref="EsaAccessMode.Checked"/> mode either way).
/// </summary>
internal static class StructurePass
{
    private const int TextBlock = 1 << 16;

    /// <summary>The prefix of the subdirectory that one opening makes in the work directory (the files of the distribution and the spill of the scan stack live there).</summary>
    internal const string ScratchPrefix = "esa-structure-";

    /// <summary>The words of the permutation bitmap of a text of <paramref name="symbols"/> symbols (n + 1 bits).</summary>
    /// <exception cref="NotSupportedException">The text is longer than <see cref="IndexLimits.MaxStructureLevel"/>: the bitmap is one array.</exception>
    internal static int BitmapWords(long symbols)
    {
        if (symbols > IndexLimits.MaxStructureLevel)
            throw new NotSupportedException($"the structure pass of a text of {symbols} symbols needs a bitmap of {(symbols + 64) >> 6} words, more than one array of the pass holds ({IndexLimits.Quote(nameof(IndexLimits.MaxStructureLevel), IndexLimits.MaxStructureLevel)})");
        return checked((int)((symbols + 1 + 63) >> 6));
    }

    /// <summary>Runs the pass over <paramref name="input"/>.</summary>
    /// <exception cref="InvalidDataException">An array of the container disagrees with another or with the text.</exception>
    /// <exception cref="NotSupportedException">The text is longer than <see cref="IndexLimits.MaxStructureLevel"/>.</exception>
    /// <exception cref="IOException">The work directory cannot be made or written.</exception>
    internal static StructureResult Run<TPos>(StructureInput<TPos> input)
        where TPos : struct, IPosReader
    {
        ArgumentNullException.ThrowIfNull(input);
        long n = input.N;
        int words = BitmapWords(n);
        long buffers = 0;
        long saScans = 0;
        long scratchPeak = 0;
        CheckText(input);
        if (n > 0)
        {
            var bits = new ulong[words];
            CheckSuffixArray(input, bits, ref saScans);
            using (var scratch = new ScratchDirectory(input.WorkDirectory ?? SesaVerifierTuning.SpillDirectory ?? Path.GetTempPath()))
            {
                var counters = new IoCounters();
                buffers += StructureLcpStage.Run(input, scratch, counters, ref saScans);
                scratchPeak = counters.ScratchPeakBytes;
                CheckRmqValues(input);
                Array.Clear(bits);
                buffers += StructureChildCheck.Run(input, bits, scratch);
            }
        }
        else
        {
            CheckEmpty(input);
        }
        CheckBuildInfo(input);
        return new StructureResult((long)words * sizeof(ulong), buffers + TextBlock, saScans, scratchPeak);
    }

    // ---------------------------------------------------------------- empty text

    private static void CheckEmpty<TPos>(StructureInput<TPos> input)
        where TPos : struct, IPosReader
    {
        if (input.Sa.Get(0) != 0) throw new InvalidDataException("the suffix array of an empty text must be [0]: the file is damaged");
        if (input.HasPsi && (input.Psi.Get(0) != 0 || input.PsiPrimaryRow != 0)) throw new InvalidDataException("the PSI array of an empty text must be [0] with the primary row 0: the file is damaged");
        if (input.Lcp[0L] != 0) throw new InvalidDataException("LCP[0] must be 0: the file is damaged");
        if (input.Child.Get(0) != 0) throw new InvalidDataException("the child table of an empty text must be [0]: the file is damaged");
    }

    // ---------------------------------------------------------------- text

    /// <summary>The text stage: every symbol is below sigma, every letter occurs, the counts and the hash are those of a recount.</summary>
    internal static void CheckText<TPos>(StructureInput<TPos> input)
        where TPos : struct, IPosReader
    {
        long n = input.N;
        int sigma = input.Sigma;
        var seen = new long[sigma];
        var block = new byte[TextBlock];
        bool hash = input.VerifyTextSha256 && input.TextSha256.AsSpan().IndexOfAnyExcept((byte)0) >= 0;
        using IncrementalHash? sha = hash ? IncrementalHash.CreateHash(HashAlgorithmName.SHA256) : null;
        MappedTextReader text = input.Text;
        for (long at = 0; at < n; at += block.Length)
        {
            int take = checked((int)Math.Min(block.Length, n - at));
            text.ReadSymbols(at, block.AsSpan(0, take));
            for (int k = 0; k < take; k++)
            {
                byte s = block[k];
                if (s >= sigma) throw new InvalidDataException($"the text holds the symbol {s} at position {at + k}, which is not below SIGMA = {sigma}: the file is damaged");
                seen[s]++;
                if (sha is not null) block[k] = (byte)input.Letters[s];
            }
            sha?.AppendData(block.AsSpan(0, take));
        }
        for (int s = 0; s < sigma; s++)
        {
            if (seen[s] == 0) throw new InvalidDataException($"the letter {s} of the alphabet does not occur in the text: the file is damaged");
            if (input.Counts is { } counts && counts[s] != (ulong)seen[s]) throw new InvalidDataException($"COUNTS says the symbol {s} occurs {counts[s]} times, the text has {seen[s]}: the file is damaged");
        }
        if (sha is not null && !sha.GetHashAndReset().AsSpan().SequenceEqual(input.TextSha256)) throw new InvalidDataException("TEXT_SHA256 differs from the SHA-256 of the text: the file is damaged");
    }

    private static void CheckBuildInfo<TPos>(StructureInput<TPos> input)
        where TPos : struct, IPosReader
    {
        if (input.BuildInfo is not { } payload) return;
        if (!System.Text.Unicode.Utf8.IsValid(payload)) throw new InvalidDataException("BUILD_INFO is not UTF-8: the file is damaged");
        if (payload.AsSpan().Count((byte)'\n') != input.BuildInfoLines) throw new InvalidDataException($"BUILD_INFO has {payload.AsSpan().Count((byte)'\n')} lines but its entry says {input.BuildInfoLines}: the file is damaged");
    }

    // ---------------------------------------------------------------- suffix array: permutation, order

    /// <summary>The suffix array stage: a permutation of 0..n (the bitmap <paramref name="bits"/>, from <see cref="BitmapWords"/>, comes back with every bit set) and every adjacent pair in strictly ascending order from the stored LCP on.</summary>
    internal static void CheckSuffixArray<TPos>(StructureInput<TPos> input, ulong[] bits, ref long saScans)
        where TPos : struct, IPosReader
    {
        long n = input.N;
        TPos sa = input.Sa;
        MappedTextReader text = input.Text;
        CompactLcp lcp = input.Lcp;
        ulong first = sa.Get(0);
        if (first != (ulong)n) throw new InvalidDataException($"SA[0] is {first}, not n = {n}: the suffix array must start with the empty suffix");
        if (lcp[0L] != 0 || lcp[1L] != 0) throw new InvalidDataException($"LCP[0] and LCP[1] must be 0, they are {lcp[0L]} and {lcp[1L]}: the file is damaged");
        bits[n >> 6] |= StructureTuples.Bit(n);
        CompactLcp.LongCursor cursor = lcp.CreateLongCursor();
        long steps = 0;
        long previous = n;
        saScans++;
        for (long r = 1; r <= n; r++)
        {
            ulong stored = sa.Get(r);
            if (stored >= (ulong)n) throw new InvalidDataException($"SA[{r}] is {stored}: a position of the text is 0..{n - 1}, and {n} is the empty suffix at rank 0 only: the file is damaged");
            long b = (long)stored;
            ref ulong word = ref bits[b >> 6];
            ulong mask = StructureTuples.Bit(b);
            if ((word & mask) != 0) throw new InvalidDataException($"the position {b} occurs twice in the suffix array (second time at rank {r}): it is not a permutation, the file is damaged");
            word |= mask;
            long l = cursor.Get(r);
            if (l < 0 || l > n - (previous == n ? 0 : Math.Max(previous, b))) throw new InvalidDataException($"LCP[{r}] is {l}, longer than the shorter of the two suffixes: the file is damaged");
            if (previous == n)
            {
                if (l != 0) throw new InvalidDataException($"LCP[{r}] is {l}: the empty suffix shares nothing with the first suffix");
            }
            else if (text.CompareSuffixes(previous, b, l, ref steps, out long m) >= 0 || m != l)
            {
                throw new InvalidDataException($"the suffixes at ranks {r - 1} and {r} (positions {previous} and {b}) are not in strictly ascending order after their {l} common symbols: the suffix array or the LCP array is damaged");
            }
            previous = b;
        }
    }

    // ---------------------------------------------------------------- the RMQ levels

    /// <summary>
    /// The levels of the RMQ section (kind 9) are the block minima of the LCP array, and the LCP array has just been verified against the text: every entry of level 0 is the minimum of its block of the (verified) LCP entries, every entry of
    /// the levels above the minimum of its block of the level below (which has been compared first), so that a level that is not what its definition says is damage that this level refuses, and not a pyramid that the first walk through it believes
    /// (work package S2.5c: the sealed damage of one level entry was a wrong answer of Parent, the suffix link and the range queries, seen by no level; a raised entry hides an entry below a bound, a lowered one is seen only by the walk that descends
    /// into its block). The section costs one more pass over the LCP array and over itself (0.13 bytes per symbol).
    /// </summary>
    internal static void CheckRmqValues<TPos>(StructureInput<TPos> input)
        where TPos : struct, IPosReader
    {
        if (input.RmqEntry is not { } levels) return;
        CompactLcp lcp = input.Lcp;
        long fanout = input.RmqFanout;
        long belowCount = input.N + 1L;
        long below = -1; // the level below the current one in the section; -1 for the LCP array itself
        long here = 0;
        int level = 0;
        while (belowCount > 1)
        {
            long hereCount = (belowCount + fanout - 1) / fanout;
            for (long b = 0; b < hereCount; b++)
            {
                long min = long.MaxValue;
                long end = Math.Min(belowCount, (b + 1) * fanout);
                for (long j = b * fanout; j < end; j++)
                {
                    long value = below < 0 ? lcp[j] : levels(below + j);
                    if (value < min) min = value;
                }
                long stored = levels(here + b);
                if (stored != min)
                    throw new InvalidDataException($"the RMQ section holds {stored} at entry {here + b} (level {level}, block {b}), but the minimum of the {(below < 0 ? "LCP entries" : "entries of the level below")} that it covers is {min}: the file is damaged");
            }
            below = here;
            here += hereCount;
            belowCount = hereCount;
            level++;
        }
    }

    /// <summary>
    /// The subdirectory of one opening in the work directory: made when the pass first needs a file in it (the distribution of a text that does not fit its write buffers, or the spill of a deep stack: a text of a few thousand symbols needs neither, so a container that is small
    /// opens at this level without touching the file system, as it did in S1), removed (when empty: the owners of the files have deleted theirs) when the pass ends.
    /// </summary>
    internal sealed class ScratchDirectory(string root) : IDisposable
    {
        private string? _path;

        /// <summary>The subdirectory; made at the first call.</summary>
        internal string Path
        {
            get
            {
                if (_path is null)
                {
                    Directory.CreateDirectory(root);
                    string made = System.IO.Path.Combine(root, ScratchPrefix + Guid.NewGuid().ToString("N"));
                    Directory.CreateDirectory(made);
                    _path = made;
                }
                return _path;
            }
        }

        public void Dispose()
        {
            if (_path is null) return;
            try
            {
                Directory.Delete(_path);
            }
            catch (Exception e) when (e is IOException or UnauthorizedAccessException)
            {
                // what is left in it is the business of the failure that is being reported; the directory is not ours to force
            }
        }
    }
}
