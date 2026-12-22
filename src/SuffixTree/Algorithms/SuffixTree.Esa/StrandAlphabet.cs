using System.Runtime.CompilerServices;

namespace SuffixTree.Esa;

/// <summary>
/// The complement of a letter, for the search of both strands (work package S3.2, ADR-006 section 2): a table over the code units of the letters of the index, so a complement is one read and a reverse complement allocates
/// nothing. <see cref="Dna"/> pairs A-T, C-G, R-Y, K-M, B-V, D-H and has the self-complementary S, W and N, upper case; <see cref="Rna"/> is the same with U for T. <b>N and the IUPAC letters are ordinary letters</b>: the table
/// makes a reverse complement total over the alphabet, it does not make them wildcards (a degenerate match is stage S4's). <b>Nothing is case-folded</b>: <c>a</c> has no complement in <see cref="Dna"/>, <c>T</c> none in
/// <see cref="Rna"/>, <c>U</c> none in <see cref="Dna"/>, and the separator <c>#</c> none in either. A letter without a complement is refused by name (the letter, its code, its index), never searched silently.
/// A custom alphabet is made by <see cref="Create"/> from a dictionary that is an involution (the complement of the complement of a letter is the letter). Instances are immutable and safe for concurrent use.
/// </summary>
public sealed class StrandAlphabet
{
    private const int MinimumTable = 128;

    private readonly int[] _table;

    private StrandAlphabet(string name, int[] table)
    {
        Name = name;
        _table = table;
    }

    /// <summary>The DNA alphabet: A-T, C-G, R-Y, K-M, B-V, D-H, and S, W, N (self-complementary), upper case.</summary>
    public static StrandAlphabet Dna { get; } = Build("Dna", "AT CG RY KM BV DH SS WW NN");

    /// <summary>The RNA alphabet: the same as <see cref="Dna"/> with U in place of T (T has no complement in it).</summary>
    public static StrandAlphabet Rna { get; } = Build("Rna", "AU CG RY KM BV DH SS WW NN");

    /// <summary>The name of the alphabet (<c>Dna</c>, <c>Rna</c>, or the name given to <see cref="Create"/>).</summary>
    public string Name { get; }

    private static StrandAlphabet Build(string name, string pairs)
    {
        var map = new Dictionary<char, char>();
        foreach (string pair in pairs.Split(' '))
        {
            map[pair[0]] = pair[1];
            map[pair[1]] = pair[0];
        }

        return Create(map, name);
    }

    /// <summary>Makes a custom alphabet from a table of complements. The table is copied: later changes to <paramref name="complements"/> do not change the alphabet.</summary>
    /// <param name="complements">For every letter that has a complement, its complement. It must be an involution: if <c>a</c> maps to <c>b</c> then <c>b</c> is in the table and maps to <c>a</c> (a letter may map to itself).</param>
    /// <param name="name">The name that messages use; <c>Custom</c> when null.</param>
    /// <returns>The alphabet.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="complements"/> is null.</exception>
    /// <exception cref="ArgumentException">The table is not an involution; the message names the letter, its complement and what the complement maps to (or that it has no entry).</exception>
    public static StrandAlphabet Create(IReadOnlyDictionary<char, char> complements, string? name = null)
    {
        ArgumentNullException.ThrowIfNull(complements);
        int size = MinimumTable;
        foreach (KeyValuePair<char, char> entry in complements)
        {
            if (!complements.TryGetValue(entry.Value, out char back))
                throw new ArgumentException($"The complement table is not an involution: '{entry.Key}' (U+{(int)entry.Key:X4}) maps to '{entry.Value}' (U+{(int)entry.Value:X4}), which has no entry; it must map back to '{entry.Key}'.", nameof(complements));
            if (back != entry.Key)
                throw new ArgumentException($"The complement table is not an involution: '{entry.Key}' (U+{(int)entry.Key:X4}) maps to '{entry.Value}' (U+{(int)entry.Value:X4}), which maps to '{back}' (U+{(int)back:X4}), not back to '{entry.Key}'.", nameof(complements));
            size = Math.Max(size, Math.Max(entry.Key, entry.Value) + 1);
        }

        var table = new int[size];
        Array.Fill(table, -1);
        foreach (KeyValuePair<char, char> entry in complements) table[entry.Key] = entry.Value;
        return new StrandAlphabet(name ?? "Custom", table);
    }

    /// <summary>The complement of <paramref name="letter"/>, when it has one.</summary>
    /// <param name="letter">The letter (a UTF-16 code unit).</param>
    /// <param name="complement">The complement; <c>'\0'</c> when the letter has none.</param>
    /// <returns>True when the letter has a complement.</returns>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public bool TryComplement(char letter, out char complement)
    {
        int c = Lookup(letter);
        complement = c < 0 ? '\0' : (char)c;
        return c >= 0;
    }

    /// <summary>The complement of <paramref name="letter"/>.</summary>
    /// <param name="letter">The letter (a UTF-16 code unit).</param>
    /// <returns>Its complement.</returns>
    /// <exception cref="ArgumentException">The letter has no complement in this alphabet; the message names the letter and its code.</exception>
    public char Complement(char letter)
    {
        int c = Lookup(letter);
        return c >= 0 ? (char)c : throw new ArgumentException($"The letter '{letter}' (U+{(int)letter:X4}) has no complement in the {Name} alphabet.", nameof(letter));
    }

    /// <summary>
    /// Writes the reverse complement of <paramref name="source"/> to the start of <paramref name="destination"/> (the letters in reverse order, each complemented). Allocates nothing. The two spans must not overlap.
    /// </summary>
    /// <param name="source">The letters.</param>
    /// <param name="destination">At least <c>source.Length</c> letters long; what it holds after a refusal is undefined.</param>
    /// <exception cref="ArgumentException">A letter has no complement (the message names the first such letter by index, its code and its index), or <paramref name="destination"/> is shorter than <paramref name="source"/>.</exception>
    public void ReverseComplement(ReadOnlySpan<char> source, Span<char> destination)
    {
        int bad = Translate(source, destination);
        if (bad >= 0) throw Refused(source[bad], bad, nameof(source));
    }

    /// <summary>The same as <see cref="ReverseComplement(ReadOnlySpan{char}, Span{char})"/>, with a <c>false</c> result in place of the exception for a letter without a complement.</summary>
    /// <param name="source">The letters.</param>
    /// <param name="destination">At least <c>source.Length</c> letters long.</param>
    /// <returns>True when every letter has a complement and the reverse complement was written.</returns>
    /// <exception cref="ArgumentException"><paramref name="destination"/> is shorter than <paramref name="source"/>.</exception>
    public bool TryReverseComplement(ReadOnlySpan<char> source, Span<char> destination) => Translate(source, destination) < 0;

    /// <summary>The reverse complement of <paramref name="s"/> as a string (one allocation: the string).</summary>
    /// <param name="s">The letters.</param>
    /// <returns>The reverse complement.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="s"/> is null.</exception>
    /// <exception cref="ArgumentException">A letter has no complement; the message names the first such letter by index, its code and its index.</exception>
    public string ReverseComplement(string s)
    {
        ArgumentNullException.ThrowIfNull(s);
        for (int i = 0; i < s.Length; i++)
        {
            if (Lookup(s[i]) < 0) throw Refused(s[i], i, nameof(s));
        }

        return s.Length == 0 ? string.Empty : string.Create(s.Length, (this, s), static (span, state) => state.Item1.Translate(state.s, span));
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private int Lookup(char letter) => letter < _table.Length ? _table[letter] : -1;

    /// <summary>Writes the reverse complement; returns the index of the first letter (by index) without a complement, or -1.</summary>
    private int Translate(ReadOnlySpan<char> source, Span<char> destination)
    {
        int n = source.Length;
        if (destination.Length < n) throw new ArgumentException($"The destination holds {destination.Length} letters and the reverse complement needs {n}.", nameof(destination));
        for (int i = 0; i < n; i++)
        {
            int c = Lookup(source[i]);
            if (c < 0) return i;
            destination[n - 1 - i] = (char)c;
        }

        return -1;
    }

    private ArgumentException Refused(char letter, int index, string parameter)
        => new($"The letter '{letter}' (U+{(int)letter:X4}) at index {index} has no complement in the {Name} alphabet.", parameter);
}
