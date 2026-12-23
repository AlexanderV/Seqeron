using System.Buffers;
using System.Diagnostics.CodeAnalysis;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;

namespace Seqeron.Genomics.Core;

/// <summary>
/// High-performance extension methods for sequence operations.
/// Provides Span-based overloads and CancellationToken support.
/// </summary>
public static class SequenceExtensions
{
    #region Span-based GC Content

    /// <summary>
    /// Calculates GC content as a percentage (0-100).
    /// Formula: (G + C) / (A + T + G + C + U) × 100
    /// Non-nucleotide characters are excluded from both numerator and denominator.
    /// Returns 0 for empty sequences or sequences with no valid nucleotides.
    /// </summary>
    /// <remarks>
    /// Matches the Wikipedia GC-content formula. Equals Biopython <c>gc_fraction(seq, "remove")</c> for any
    /// sequence without the IUPAC codes S/W; unlike Biopython, S (G|C) and W (A|T) are excluded here
    /// like every other ambiguity code — use <see cref="CalculateGcFraction(ReadOnlySpan{char},GcAmbiguityMode)"/>
    /// with <see cref="GcAmbiguityMode.Remove"/> for exact Biopython parity.
    /// Valid nucleotides: A, T, G, C, U (case-insensitive).
    /// </remarks>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double CalculateGcContent(this ReadOnlySpan<char> sequence)
    {
        // Single source of truth: percentage = fraction × 100 (bit-identical to (gc / valid) × 100).
        return sequence.CalculateGcFraction() * 100;
    }

    /// <summary>
    /// Counts the G/C nucleotides (numerator) and the valid A/T/G/C/U nucleotides (denominator)
    /// used by <see cref="CalculateGcFraction(ReadOnlySpan{char})"/> and
    /// <see cref="CalculateGcContent(ReadOnlySpan{char})"/> (case-insensitive; every other
    /// character, including IUPAC ambiguity codes, gaps and N, is excluded from both counts).
    /// Canonical counting primitive for callers that must report the raw counts.
    /// </summary>
    /// <param name="sequence">Nucleotide sequence.</param>
    /// <returns>(<c>GcCount</c> = #G + #C, <c>ValidCount</c> = #A + #T + #G + #C + #U).</returns>
    public static (int GcCount, int ValidCount) CountGcAndValidNucleotides(this ReadOnlySpan<char> sequence)
    {
        int gcCount = 0;
        int validCount = 0;
        for (int i = 0; i < sequence.Length; i++)
        {
            switch (sequence[i])
            {
                case 'G':
                case 'g':
                case 'C':
                case 'c':
                    gcCount++;
                    validCount++;
                    break;
                case 'A':
                case 'a':
                case 'T':
                case 't':
                case 'U':
                case 'u':
                    validCount++;
                    break;
            }
        }

        return (gcCount, validCount);
    }

    /// <summary>
    /// Calculates GC content for a string using Span optimization.
    /// Returns percentage (0-100).
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double CalculateGcContentFast(this string sequence)
    {
        return sequence.AsSpan().CalculateGcContent();
    }

    /// <summary>
    /// Calculates GC content as a fraction (0-1).
    /// Formula: (G + C) / (A + T + G + C + U)
    /// Non-nucleotide characters are excluded from both numerator and denominator.
    /// Returns 0 for empty sequences or sequences with no valid nucleotides.
    /// </summary>
    /// <remarks>
    /// Matches the Wikipedia GC-content formula. Equals Biopython <c>gc_fraction(seq, "remove")</c> for any
    /// sequence without the IUPAC codes S/W; unlike Biopython, S (G|C) and W (A|T) are excluded here
    /// like every other ambiguity code — use <see cref="CalculateGcFraction(ReadOnlySpan{char},GcAmbiguityMode)"/>
    /// with <see cref="GcAmbiguityMode.Remove"/> for exact Biopython parity.
    /// Valid nucleotides: A, T, G, C, U (case-insensitive).
    /// </remarks>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double CalculateGcFraction(this ReadOnlySpan<char> sequence)
    {
        var (gcCount, validCount) = sequence.CountGcAndValidNucleotides();
        return validCount == 0 ? 0 : (double)gcCount / validCount;
    }

    /// <summary>
    /// Calculates GC content as a fraction (0-1) for a string using Span optimization.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static double CalculateGcFractionFast(this string sequence)
    {
        return sequence.AsSpan().CalculateGcFraction();
    }

    #endregion

    #region Biopython-compatible GC fraction (IUPAC ambiguity modes)

    /// <summary>
    /// Strategy for handling IUPAC ambiguity codes when computing GC content, mirroring the
    /// <c>ambiguous</c> parameter of Biopython <c>Bio.SeqUtils.gc_fraction</c>.
    /// </summary>
    /// <remarks>
    /// Source: Biopython <c>Bio/SeqUtils/__init__.py</c> (master) <c>gc_fraction(seq, ambiguous="remove")</c>,
    /// retrieved 2026-06-23 from
    /// https://raw.githubusercontent.com/biopython/biopython/master/Bio/SeqUtils/__init__.py .
    /// "Ambiguous nucleotides in this context are those different from ATCGSWU (S is G or C, and W is A or T)."
    /// </remarks>
    public enum GcAmbiguityMode
    {
        /// <summary>
        /// Biopython default. Numerator counts C, G and S; denominator counts only A, T, G, C, S, W, U.
        /// All other ambiguity codes (B,D,H,K,M,N,R,V,X,Y) are excluded from both numerator and denominator.
        /// </summary>
        Remove,

        /// <summary>
        /// Numerator counts only C, G and S; denominator is the FULL sequence length (every character),
        /// matching Biopython <c>ambiguous="ignore"</c>.
        /// </summary>
        Ignore,

        /// <summary>
        /// Ambiguity codes contribute their mean GC value (e.g. N/X = 0.5, V/B = 2/3, H/D = 1/3) to the
        /// numerator; denominator is the full sequence length. Matches Biopython <c>ambiguous="weighted"</c>.
        /// </summary>
        Weighted
    }

    // Weighted GC contribution of each IUPAC code, verbatim from Biopython _gc_values
    // (Bio/SeqUtils/__init__.py, master; retrieved 2026-06-23). Used only by GcAmbiguityMode.Weighted.
    // S=1 (G|C), W=0 (A|T); M/R/Y/K/X/N=0.5; V/B=2/3; H/D=1/3.
    private const double WeightedV = 2.0 / 3.0;
    private const double WeightedB = 2.0 / 3.0;
    private const double WeightedH = 1.0 / 3.0;
    private const double WeightedD = 1.0 / 3.0;
    private const double WeightedHalf = 0.5; // M, R, Y, K, X, N

    /// <summary>
    /// Calculates GC content as a fraction (0-1) using the IUPAC-ambiguity handling convention of
    /// Biopython <c>Bio.SeqUtils.gc_fraction(seq, ambiguous=...)</c>. This is an opt-in compatibility
    /// overload; the parameterless <see cref="CalculateGcFraction(ReadOnlySpan{char})"/> keeps the
    /// existing default behaviour (A/T/G/C/U only).
    /// </summary>
    /// <param name="sequence">Nucleotide sequence (case-insensitive).</param>
    /// <param name="mode">Ambiguity-handling mode; see <see cref="GcAmbiguityMode"/>.</param>
    /// <returns>GC fraction in [0,1]; 0 for an empty sequence or zero-length denominator.</returns>
    /// <remarks>
    /// Source: Biopython <c>gc_fraction</c> (master), retrieved 2026-06-23. For <c>Remove</c>:
    /// <c>gc = count(C,G,S)</c>, <c>length = gc + count(A,T,W,U)</c>. For <c>Ignore</c>:
    /// <c>gc = count(C,G,S)</c>, <c>length = len(seq)</c>. For <c>Weighted</c>: <c>gc</c> additionally
    /// adds <c>count(x)·_gc_values[x]</c> for x in BDHKMNRVXY, <c>length = len(seq)</c>.
    /// </remarks>
    public static double CalculateGcFraction(this ReadOnlySpan<char> sequence, GcAmbiguityMode mode)
    {
        if (sequence.IsEmpty) return 0;

        double gc = 0;        // numerator (may be fractional in Weighted mode)
        int strongWeakCount = 0; // A,T,G,C,S,W,U — the denominator for Remove mode
        int totalLength = sequence.Length; // denominator for Ignore/Weighted modes

        for (int i = 0; i < sequence.Length; i++)
        {
            // ASCII-only folding: char.ToUpperInvariant maps U+017F 'ſ' onto 'S' (strong), which Biopython
            // gc_fraction does not count (it matches the literal letters "CGScgs"; gc_fraction("ſ", "ignore") = 0).
            char c = ToUpperAscii(sequence[i]);
            switch (c)
            {
                case 'G':
                case 'C':
                case 'S': // S = strong (G|C) -> full GC per Biopython "CGScgs"
                    gc += 1.0;
                    strongWeakCount++;
                    break;
                case 'A':
                case 'T':
                case 'U':
                case 'W': // W = weak (A|T) -> denominator only
                    strongWeakCount++;
                    break;
                default:
                    if (mode == GcAmbiguityMode.Weighted)
                        gc += WeightedGcValue(c);
                    break;
            }
        }

        double length = mode == GcAmbiguityMode.Remove ? strongWeakCount : totalLength;
        return length > 0 ? gc / length : 0;
    }

    /// <summary>
    /// String overload of <see cref="CalculateGcFraction(ReadOnlySpan{char},GcAmbiguityMode)"/>.
    /// Opt-in Biopython <c>gc_fraction</c> compatibility; null/empty returns 0.
    /// </summary>
    public static double CalculateGcFraction(this string sequence, GcAmbiguityMode mode)
    {
        return string.IsNullOrEmpty(sequence) ? 0 : sequence.AsSpan().CalculateGcFraction(mode);
    }

    private static double WeightedGcValue(char upper) => upper switch
    {
        'V' => WeightedV,
        'B' => WeightedB,
        'H' => WeightedH,
        'D' => WeightedD,
        'M' or 'R' or 'Y' or 'K' or 'X' or 'N' => WeightedHalf,
        _ => 0.0 // any character not in the IUPAC weighted set contributes nothing
    };

    #endregion

    #region DNA Complement Core

    /// <summary>
    /// Gets the complement of a single DNA nucleotide (IUPAC-complete).
    /// Standard: A ↔ T, C ↔ G, U → A.
    /// Ambiguity codes per IUPAC NC-IUB 1984: R ↔ Y, S ↔ S, W ↔ W, K ↔ M, B ↔ V, D ↔ H, N ↔ N.
    /// Case-insensitive input, always returns uppercase.
    /// Non-IUPAC characters (gaps, etc.) pass through unchanged.
    /// </summary>
    /// <remarks>
    /// Source: Wikipedia Nucleic acid notation — IUPAC complement table.
    /// Cross-verified with Biopython complement() examples.
    /// </remarks>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static char GetComplementBase(char nucleotide) => nucleotide switch
    {
        'A' or 'a' => 'T',
        'T' or 't' => 'A',
        'G' or 'g' => 'C',
        'C' or 'c' => 'G',
        'U' or 'u' => 'A', // RNA: U pairs with A
        'R' or 'r' => 'Y', // Purine (A|G) → Pyrimidine (C|T)
        'Y' or 'y' => 'R', // Pyrimidine (C|T) → Purine (A|G)
        'S' or 's' => 'S', // Strong (C|G) → Strong (C|G)
        'W' or 'w' => 'W', // Weak (A|T) → Weak (A|T)
        'K' or 'k' => 'M', // Keto (G|T) → Amino (A|C)
        'M' or 'm' => 'K', // Amino (A|C) → Keto (G|T)
        'B' or 'b' => 'V', // Not A (C|G|T) → Not T (A|C|G)
        'D' or 'd' => 'H', // Not C (A|G|T) → Not G (A|C|T)
        'H' or 'h' => 'D', // Not G (A|C|T) → Not C (A|G|T)
        'V' or 'v' => 'B', // Not T (A|C|G) → Not A (C|G|T)
        'N' or 'n' => 'N', // Any nucleotide → Any nucleotide
        _ => nucleotide     // Non-IUPAC (gaps, etc.) pass through
    };

    /// <summary>
    /// Gets the complement of a single RNA nucleotide (IUPAC-complete).
    /// Standard: A ↔ U, C ↔ G, T → A (T accepted, pairs with A).
    /// Ambiguity codes per IUPAC NC-IUB 1984 (emitting RNA alphabet, U not T):
    /// R ↔ Y, S ↔ S, W ↔ W, K ↔ M, B ↔ V, D ↔ H, N ↔ N.
    /// Case-insensitive input, always returns uppercase for recognized bases.
    /// Non-IUPAC characters (gaps, etc.) pass through unchanged.
    /// </summary>
    /// <remarks>
    /// Matches Biopython complement_rna() behavior. The ambiguity complements are
    /// identical to the DNA path; only the base alphabet differs (T → U).
    /// Cross-verified against Biopython: complement_rna("ACGTUacgtuXYZxyz") → "UGCAAugcaaXRZxrz"
    /// (recognized bases uppercased here; unknowns pass through verbatim).
    /// See: https://biopython.org/docs/latest/api/Bio.Seq.html
    /// </remarks>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static char GetRnaComplementBase(char nucleotide) => nucleotide switch
    {
        'A' or 'a' => 'U',
        'U' or 'u' => 'A',
        'G' or 'g' => 'C',
        'C' or 'c' => 'G',
        'T' or 't' => 'A', // T pairs with A (Biopython: complement_rna("T") → "A")
        'R' or 'r' => 'Y', // Purine (A|G) → Pyrimidine (C|U)
        'Y' or 'y' => 'R', // Pyrimidine (C|U) → Purine (A|G)
        'S' or 's' => 'S', // Strong (G|C) → Strong (G|C)
        'W' or 'w' => 'W', // Weak (A|U) → Weak (A|U)
        'K' or 'k' => 'M', // Keto (G|U) → Amino (A|C)
        'M' or 'm' => 'K', // Amino (A|C) → Keto (G|U)
        'B' or 'b' => 'V', // Not A (C|G|U) → Not U (A|C|G)
        'D' or 'd' => 'H', // Not C (A|G|U) → Not G (A|C|U)
        'H' or 'h' => 'D', // Not G (A|C|U) → Not C (A|G|U)
        'V' or 'v' => 'B', // Not U (A|C|G) → Not A (C|G|U)
        'N' or 'n' => 'N', // Any nucleotide → Any nucleotide
        _ => nucleotide    // Non-IUPAC (gaps, etc.) pass through unchanged
    };

    #endregion

    #region Span-based Complement

    /// <summary>
    /// Gets the DNA complement into a destination span.
    /// </summary>
    /// <returns>True if successful, false if destination is too small.</returns>
    public static bool TryGetComplement(this ReadOnlySpan<char> sequence, Span<char> destination)
    {
        if (destination.Length < sequence.Length)
            return false;

        for (int i = 0; i < sequence.Length; i++)
        {
            destination[i] = GetComplementBase(sequence[i]);
        }

        return true;
    }

    /// <summary>
    /// IUPAC reverse complement (<see cref="GetComplementBase(char)"/>) that keeps the letter case of every ASCII letter, so
    /// soft-masked (lower-case) bases stay lower-case, as Biopython <c>Seq.reverse_complement</c> does (<c>U</c> reads as the DNA
    /// complement <c>A</c>); non-IUPAC characters pass through unchanged.
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="sequence"/> is null.</exception>
    public static string ReverseComplementKeepingCase(string sequence)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        return string.Create(sequence.Length, sequence, static (dest, src) =>
        {
            for (int i = 0; i < src.Length; i++)
            {
                char c = src[src.Length - 1 - i];
                char complement = GetComplementBase(c);
                dest[i] = char.IsAsciiLetterLower(c) ? Infrastructure.SequenceCase.ToLowerAscii(complement) : complement;
            }
        });
    }

    /// <summary>
    /// Reverses the characters of a sequence (3'→5' reading of the same strand, no complementing). Not an extension on
    /// <see cref="string"/> named <c>Reverse</c>, which would shadow LINQ's <c>Reverse()</c> at every call site.
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="sequence"/> is null.</exception>
    public static string ReverseSequence(string sequence)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        return string.Create(sequence.Length, sequence, static (dest, src) =>
        {
            src.AsSpan().CopyTo(dest);
            dest.Reverse();
        });
    }

    /// <summary>
    /// Gets the DNA reverse complement into a destination span.
    /// </summary>
    public static bool TryGetReverseComplement(this ReadOnlySpan<char> sequence, Span<char> destination)
    {
        if (destination.Length < sequence.Length)
            return false;

        for (int i = 0; i < sequence.Length; i++)
        {
            destination[i] = GetComplementBase(sequence[sequence.Length - 1 - i]);
        }

        return true;
    }

    /// <summary>
    /// Strict A/C/G/T complement for assembler graph code (the reference programs complement exactly four letters):
    /// A↔T, C↔G through <see cref="GetComplementBase(char)"/>; every other character becomes
    /// <paramref name="nonAcgt"/>, or stays unchanged when <paramref name="nonAcgt"/> is <see langword="null"/>.
    /// Only the ASCII letters a/c/g/t are accepted when <paramref name="foldCase"/> is set (no Unicode fold: U+212A Kelvin
    /// sign and U+017F long s stay non-ACGT); the result is upper case for a/c/g/t input.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static char ComplementAcgt(char nucleotide, char? nonAcgt = null, bool foldCase = false)
    {
        char c = foldCase ? ToUpperAscii(nucleotide) : nucleotide;
        return c is 'A' or 'C' or 'G' or 'T' ? GetComplementBase(c) : nonAcgt ?? nucleotide;
    }

    /// <summary>
    /// Reverse complement with the strict A/C/G/T rule of <see cref="ComplementAcgt(char, char?, bool)"/>
    /// (non-ACGT → <paramref name="nonAcgt"/>, or kept when null; optional ASCII case folding).
    /// </summary>
    public static string ReverseComplementAcgt(ReadOnlySpan<char> sequence, char? nonAcgt = null, bool foldCase = false)
    {
        if (sequence.IsEmpty)
            return string.Empty;
        var buffer = new char[sequence.Length];
        for (int i = 0; i < buffer.Length; i++)
            buffer[i] = ComplementAcgt(sequence[sequence.Length - 1 - i], nonAcgt, foldCase);
        return new string(buffer);
    }

    #endregion

    #region Span-based K-mer Operations

    /// <summary>
    /// Counts the L − k + 1 overlapping k-mers of <paramref name="sequence"/> (case-insensitive; keys are
    /// upper-case).
    /// </summary>
    /// <remarks>
    /// The input is upper-cased once (ASCII letters only, see <see cref="ToUpperAscii(char)"/>), and each
    /// window is looked up as a span through <see cref="Dictionary{TKey,TValue}.GetAlternateLookup{TAlternateKey}"/>
    /// with <see cref="CollectionsMarshal.GetValueRefOrAddDefault{TKey,TValue,TAlternateKey}"/>, so a string is
    /// allocated only for the first occurrence of each distinct k-mer (previously one string per window, two
    /// for lower-case input). Keys enumerate in order of first occurrence. Non-ASCII characters are kept as
    /// they are: U+017F 'ſ' is not counted as 'S' (Seqeron alphabets are ASCII; consistent with
    /// <c>IupacDnaSequence</c> and <c>CalculateGcFraction</c>).
    /// </remarks>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="k"/> ≤ 0.</exception>
    public static Dictionary<string, int> CountKmersSpan(this ReadOnlySpan<char> sequence, int k)
    {
        if (k <= 0)
            throw new ArgumentOutOfRangeException(nameof(k), "K must be positive.");

        var counts = new Dictionary<string, int>();

        if (sequence.Length < k)
            return counts;

        if (sequence.IndexOfAnyInRange('a', 'z') < 0)
        {
            CountUpperCaseWindows(sequence, k, counts);
        }
        else if (sequence.Length <= StackallocCharThreshold)
        {
            Span<char> buffer = stackalloc char[sequence.Length];
            Infrastructure.SequenceCase.ToUpperAscii(sequence, buffer);
            CountUpperCaseWindows(buffer, k, counts);
        }
        else
        {
            char[] rented = ArrayPool<char>.Shared.Rent(sequence.Length);
            try
            {
                Span<char> buffer = rented.AsSpan(0, sequence.Length);
                Infrastructure.SequenceCase.ToUpperAscii(sequence, buffer);
                CountUpperCaseWindows(buffer, k, counts);
            }
            finally
            {
                ArrayPool<char>.Shared.Return(rented);
            }
        }

        return counts;
    }

    /// <summary>Adds every window of the already upper-cased <paramref name="upper"/> to <paramref name="counts"/>.</summary>
    private static void CountUpperCaseWindows(ReadOnlySpan<char> upper, int k, Dictionary<string, int> counts)
    {
        var lookup = counts.GetAlternateLookup<ReadOnlySpan<char>>();
        for (int i = 0; i <= upper.Length - k; i++)
            CollectionsMarshal.GetValueRefOrAddDefault(lookup, upper.Slice(i, k), out _)++;
    }

    private const int StackallocCharThreshold = 256;

    /// <summary>
    /// Enumerates k-mers without allocating strings (yields spans).
    /// Use with caution - spans are only valid during enumeration.
    /// </summary>
    /// <remarks>
    /// Yields the L − k + 1 overlapping windows, i.e. the same k-mers counted by <see cref="CountKmersSpan"/>
    /// (case preserved). k must be ≥ 1, as in <see cref="CountKmersSpan"/> and scikit-bio
    /// <c>Sequence.iter_kmers</c> ("k must be greater than 0"); previously k = 0 yielded L + 1 empty spans
    /// and k &lt; 0 failed lazily inside <c>Current</c>.
    /// </remarks>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="k"/> ≤ 0.</exception>
    public static KmerEnumerator EnumerateKmers(this ReadOnlySpan<char> sequence, int k)
    {
        if (k <= 0)
            throw new ArgumentOutOfRangeException(nameof(k), "K must be positive.");
        return new KmerEnumerator(sequence, k);
    }

    #endregion

    #region Span-based Hamming Distance

    /// <summary>
    /// Calculates Hamming distance between two spans of equal length (case-insensitive).
    /// </summary>
    /// <remarks>
    /// Number of positions whose characters differ after upper-casing ASCII letters only
    /// (<see cref="ToUpperAscii(char)"/>), i.e. scipy <c>hamming(list(a.upper()), list(b.upper())) · n</c> for
    /// ASCII input. Non-ASCII characters are compared as they are, so U+017F 'ſ' vs 'S' is a mismatch
    /// (Seqeron alphabets are ASCII; consistent with <c>IupacDnaSequence</c> and <c>CalculateGcFraction</c>).
    /// </remarks>
    /// <exception cref="ArgumentException">The spans differ in length.</exception>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static int HammingDistance(this ReadOnlySpan<char> s1, ReadOnlySpan<char> s2)
    {
        if (s1.Length != s2.Length)
            throw new ArgumentException("Spans must have equal length for Hamming distance.");

        int distance = 0;
        for (int i = 0; i < s1.Length; i++)
        {
            if (ToUpperAscii(s1[i]) != ToUpperAscii(s2[i]))
                distance++;
        }

        return distance;
    }

    #endregion

    #region Validation

    /// <summary>
    /// Validates that a span contains only unambiguous DNA nucleotides A, C, G, T (case-insensitive).
    /// </summary>
    /// <remarks>
    /// Alphabet = IUPAC-IUB (1970) DNA bases = Biopython <c>IUPACData.unambiguous_dna_letters</c> ("GATC").
    /// IUPAC ambiguity codes (N, R, Y, …), U, gaps, whitespace and any other character are rejected;
    /// use <see cref="IsValidIupacDna"/> to accept incompletely specified bases. Only ASCII
    /// lower-case letters fold to upper case. An empty span is valid (vacuous truth; Biopython:
    /// "Zero-length sequences are always considered to be defined").
    /// </remarks>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsValidDna(this ReadOnlySpan<char> sequence)
        => IndexOfInvalidDna(sequence) < 0;

    /// <summary>
    /// Validates that a span contains only unambiguous RNA nucleotides A, C, G, U (case-insensitive).
    /// </summary>
    /// <remarks>
    /// Alphabet = IUPAC-IUB (1970) RNA bases = Biopython <c>IUPACData.unambiguous_rna_letters</c> ("GAUC").
    /// Same conventions as <see cref="IsValidDna"/> (T is rejected; empty span is valid).
    /// </remarks>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static bool IsValidRna(this ReadOnlySpan<char> sequence)
        => IndexOfInvalidRna(sequence) < 0;

    /// <summary>
    /// Returns the index of the first character that is not an unambiguous DNA nucleotide
    /// (A, C, G, T; ASCII case-insensitive), or -1 when every character is valid.
    /// Canonical predicate behind <see cref="IsValidDna"/> and <see cref="DnaSequence"/> validation.
    /// </summary>
    public static int IndexOfInvalidDna(this ReadOnlySpan<char> sequence)
    {
        for (int i = 0; i < sequence.Length; i++)
        {
            if (sequence[i] is not ('A' or 'C' or 'G' or 'T' or 'a' or 'c' or 'g' or 't'))
                return i;
        }
        return -1;
    }

    /// <summary>
    /// Returns the index of the first character that is not an unambiguous RNA nucleotide
    /// (A, C, G, U; ASCII case-insensitive), or -1 when every character is valid.
    /// Canonical predicate behind <see cref="IsValidRna"/> and <see cref="RnaSequence"/> validation.
    /// </summary>
    public static int IndexOfInvalidRna(this ReadOnlySpan<char> sequence)
    {
        for (int i = 0; i < sequence.Length; i++)
        {
            if (sequence[i] is not ('A' or 'C' or 'G' or 'U' or 'a' or 'c' or 'g' or 'u'))
                return i;
        }
        return -1;
    }

    /// <summary>
    /// Validates that a span contains only IUPAC DNA nucleotide codes — the 4 bases A, C, G, T plus the
    /// 11 NC-IUB (1984) incompletely-specified-base codes R, Y, S, W, K, M, B, D, H, V, N
    /// (ASCII case-insensitive).
    /// </summary>
    /// <remarks>
    /// Alphabet = Biopython <c>IUPACData.ambiguous_dna_letters</c> ("GATCRYWSMKHBVDN") = scikit-bio
    /// <c>DNA.definite_chars ∪ DNA.degenerate_chars</c>. U, gap symbols ('-', '.'), X and any other
    /// character are rejected (NC-IUB 1984 defines no gap symbol). Empty span is valid.
    /// </remarks>
    public static bool IsValidIupacDna(this ReadOnlySpan<char> sequence)
        => IndexOfInvalidIupacDna(sequence) < 0;

    /// <summary>
    /// Returns the index of the first character that is not an IUPAC DNA nucleotide code
    /// (the alphabet of <see cref="IsValidIupacDna"/>: A, C, G, T, R, Y, S, W, K, M, B, D, H, V, N;
    /// ASCII case-insensitive), or -1 when every character is valid. Canonical predicate behind
    /// <see cref="IsValidIupacDna"/>; lets callers report the offending symbol and position.
    /// </summary>
    public static int IndexOfInvalidIupacDna(this ReadOnlySpan<char> sequence)
    {
        for (int i = 0; i < sequence.Length; i++)
        {
            char c = ToUpperAscii(sequence[i]);
            if (c == 'U' || !IupacHelper.IsNucleotideCode(c))
                return i;
        }
        return -1;
    }

    /// <summary>
    /// Validates an IUPAC nucleotide string (A C G T U R Y S W K M B D H V N, ASCII case-insensitive) and returns its upper-case
    /// DNA spelling (U read as T) — the alphabet of the IUPAC-aware string overloads of <c>Translator.FindOrfs</c> and
    /// <c>GenomicAnalyzer.FindOpenReadingFrames</c>. Canonical helper behind the validate-and-normalise loops that
    /// <c>Translator</c> and <c>GenomicAnalyzer</c> used to carry privately (B09 A1-23, "B09 for B01").
    /// </summary>
    /// <param name="sequence">Nucleotide string.</param>
    /// <param name="paramName">Parameter name reported by the exceptions (default <c>sequence</c>).</param>
    /// <exception cref="ArgumentNullException"><paramref name="sequence"/> is null.</exception>
    /// <exception cref="ArgumentException">A character is not an IUPAC nucleotide code (the message names the symbol and its 0-based position).</exception>
    public static string NormalizeIupacDna(string sequence, string paramName = "sequence")
    {
        if (sequence is null)
            throw new ArgumentNullException(paramName);
        string upper = Infrastructure.SequenceCase.ToUpperDna(sequence);
        int bad = upper.AsSpan().IndexOfInvalidIupacDna();
        if (bad >= 0)
            throw new ArgumentException(
                $"Invalid nucleotide '{sequence[bad]}' at position {bad}: expected an IUPAC nucleotide code " +
                "(A, C, G, T, U, R, Y, S, W, K, M, B, D, H, V, N).", paramName);

        return upper;
    }

    /// <summary>
    /// Validates that a span contains only IUPAC RNA nucleotide codes — A, C, G, U plus
    /// R, Y, S, W, K, M, B, D, H, V, N (ASCII case-insensitive).
    /// </summary>
    /// <remarks>
    /// Alphabet = Biopython <c>IUPACData.ambiguous_rna_letters</c> ("GAUCRYWSMKHBVDN") = scikit-bio
    /// <c>RNA.definite_chars ∪ RNA.degenerate_chars</c>. T, gaps and any other character are rejected.
    /// Empty span is valid.
    /// </remarks>
    public static bool IsValidIupacRna(this ReadOnlySpan<char> sequence)
        => IndexOfInvalidIupacRna(sequence) < 0;

    /// <summary>
    /// Returns the index of the first character that is not an IUPAC RNA nucleotide code
    /// (the alphabet of <see cref="IsValidIupacRna"/>: A, C, G, U, R, Y, S, W, K, M, B, D, H, V, N;
    /// ASCII case-insensitive), or -1 when every character is valid. Canonical predicate behind
    /// <see cref="IsValidIupacRna"/>.
    /// </summary>
    public static int IndexOfInvalidIupacRna(this ReadOnlySpan<char> sequence)
    {
        for (int i = 0; i < sequence.Length; i++)
        {
            char c = ToUpperAscii(sequence[i]);
            if (c == 'T' || !(c == 'U' || IupacHelper.IsNucleotideCode(c)))
                return i;
        }
        return -1;
    }

    /// <summary>
    /// Upper-cases an ASCII letter (<c>a</c>–<c>z</c> → <c>A</c>–<c>Z</c>); every other character,
    /// including every non-ASCII one, is returned unchanged.
    /// </summary>
    /// <param name="c">The character to fold.</param>
    /// <returns>The ASCII upper-case form of <paramref name="c"/>, or <paramref name="c"/> itself.</returns>
    /// <remarks>
    /// This is the case folding every Seqeron sequence type and comparison uses. Unlike
    /// <see cref="char.ToUpperInvariant(char)"/> it never maps a non-ASCII character onto an ASCII
    /// sequence symbol (.NET's invariant culture folds U+017F 'ſ' onto 'S', an IUPAC code), so such a
    /// character stays invalid instead of silently reading as a nucleotide or amino-acid symbol.
    /// Delegates to the canonical <see cref="Infrastructure.SequenceCase.ToUpperAscii(char)"/>.
    /// Public since review 2026-09 (B08 for B01) so other assemblies fold exactly as Core does
    /// instead of keeping private copies.
    /// </remarks>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static char ToUpperAscii(char c) => Infrastructure.SequenceCase.ToUpperAscii(c);

    /// <summary>
    /// String form of <see cref="ToUpperAscii(char)"/>: upper-cases ASCII letters only. Length-preserving.
    /// </summary>
    /// <param name="s">The text to fold; may be <see langword="null"/>.</param>
    /// <returns>
    /// <paramref name="s"/> itself when it is <see langword="null"/> or contains no ASCII lower-case
    /// letter (no allocation); otherwise a new string with every <c>a</c>–<c>z</c> upper-cased and every
    /// other character unchanged.
    /// </returns>
    /// <remarks>
    /// Unlike the canonical <see cref="Infrastructure.SequenceCase.ToUpperAscii(string)"/>, which throws on
    /// <see langword="null"/>, this overload passes <see langword="null"/> through (its long-standing Core
    /// contract). Public since review 2026-09 (B08 for B01).
    /// </remarks>
    [return: NotNullIfNotNull(nameof(s))]
    public static string? ToUpperAscii(string? s) => s is null ? null : Infrastructure.SequenceCase.ToUpperAscii(s);

    #endregion
}

/// <summary>
/// Enumerator for iterating k-mers as spans without string allocation.
/// </summary>
public ref struct KmerEnumerator
{
    private readonly ReadOnlySpan<char> _sequence;
    private readonly int _k;
    private int _position;

    internal KmerEnumerator(ReadOnlySpan<char> sequence, int k)
    {
        _sequence = sequence;
        _k = k;
        _position = -1;
    }

    public ReadOnlySpan<char> Current => _sequence.Slice(_position, _k);

    /// <summary>
    /// 0-based start of <see cref="Current"/> in the enumerated sequence (valid after a successful
    /// <see cref="MoveNext"/>); lets callers build positional k-mer / seed indexes without a second scan.
    /// </summary>
    public int Position => _position;

    public bool MoveNext()
    {
        _position++;
        return _position <= _sequence.Length - _k;
    }

    public KmerEnumerator GetEnumerator() => this;
}
