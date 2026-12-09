using System.Numerics;

namespace Seqeron.Genomics.Alignment;

/// <summary>The sequence types a Bio.SeqFeature <c>extract</c> accepts as parent sequence: a <c>str</c>, a <c>Seq</c> or a <c>MutableSeq</c> (the last two hold ASCII).</summary>
public enum PythonSeqKind
{
    /// <summary>A Python <c>str</c>.</summary>
    Str,
    /// <summary><c>Bio.Seq.Seq</c>.</summary>
    Seq,
    /// <summary><c>Bio.Seq.MutableSeq</c>.</summary>
    MutableSeq,
}

/// <summary>
/// A sequence value of the types <see cref="PythonSeqKind"/> with the operations that <c>extract</c> of Biopython 1.88 uses: the slice (same type), <c>reverse_complement</c> (the DNA table of <c>Bio.Seq</c>, a <c>str</c> must be ASCII)
/// and <c>+</c> (a <c>Seq</c> wins over a <c>str</c>). A <c>MutableSeq</c> sliced by a location becomes a <c>Seq</c>.
/// </summary>
/// <param name="Kind">The Python type.</param>
/// <param name="Value">The letters.</param>
public sealed record PythonSeq(PythonSeqKind Kind, string Value)
{
    // Bio.Seq._dna_complement_table: A<->T, C<->G, B<->V, D<->H, K<->M, R<->Y, U->A (both cases)
    private const string From = "ABCDGHKMRTUVYabcdghkmrtuvy";
    private const string To = "TVGHCDMKYAABRtvghcdmkyaabr";

    /// <summary>The Python type name (<c>str</c>, <c>Seq</c>, <c>MutableSeq</c>).</summary>
    public string TypeName => Kind == PythonSeqKind.Str ? "str" : Kind.ToString();

    /// <summary>A <c>Seq</c> / <c>MutableSeq</c> needs ASCII (its constructor encodes it).</summary>
    /// <exception cref="ArgumentException">A non-ASCII letter (<c>UnicodeEncodeError</c>).</exception>
    public static PythonSeq Create(PythonSeqKind kind, string value)
    {
        ArgumentNullException.ThrowIfNull(value);
        if (kind != PythonSeqKind.Str)
            PythonText.EnsureAscii(value);
        return new PythonSeq(kind, value);
    }

    /// <summary><c>sequence[start:stop]</c> (any integers): the same type, except that a <c>MutableSeq</c> slice is turned into a <c>Seq</c> by <c>extract</c>.</summary>
    internal PythonSeq Slice(BigInteger start, BigInteger stop)
    {
        var (a, b) = PythonInt.SliceBounds(start, stop, PythonText.Length(Value));
        return this with { Value = PythonText.Slice(Value, a, b) };
    }

    /// <summary><c>Bio.Seq.reverse_complement(sequence)</c> of a <c>str</c> or <c>Seq</c>.</summary>
    internal PythonSeq ReverseComplement()
    {
        if (Kind == PythonSeqKind.Str)
            PythonText.EnsureAscii(Value);
        char[] letters = Value.ToCharArray();
        for (int i = 0; i < letters.Length; i++)
        {
            int k = From.IndexOf(letters[i]);
            if (k >= 0)
                letters[i] = To[k];
        }

        Array.Reverse(letters);
        return this with { Value = new string(letters) };
    }

    /// <summary><c>left + right</c> of two extracted pieces (<c>str</c> + <c>str</c> stays a <c>str</c>, anything with a <c>Seq</c> is a <c>Seq</c>).</summary>
    internal static PythonSeq Add(PythonSeq left, PythonSeq right)
    {
        if (left.Kind == PythonSeqKind.Str && right.Kind == PythonSeqKind.Str)
            return left with { Value = left.Value + right.Value };
        if (left.Kind == PythonSeqKind.Str)
            PythonText.EnsureAscii(left.Value);
        if (right.Kind == PythonSeqKind.Str)
            PythonText.EnsureAscii(right.Value);
        return new PythonSeq(left.Kind == PythonSeqKind.Str ? right.Kind : left.Kind, left.Value + right.Value);
    }
}
