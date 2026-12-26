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
/// <param name="Value">The letters (empty when <paramref name="Content"/> is given).</param>
/// <param name="Content">A <c>Seq</c> whose letters are undefined or partially defined (<c>Seq(None, length=n)</c>, <c>Seq({start: letters}, length=n)</c>; B09 WP108c, F408), else null.</param>
public sealed record PythonSeq(PythonSeqKind Kind, string Value, SeqContent? Content = null)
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
        if (Content is not null)
            return Of(Kind, Content.Slice(start, stop));
        var (a, b) = PythonInt.SliceBounds(start, stop, PythonText.Length(Value));
        return this with { Value = PythonText.Slice(Value, a, b) };
    }

    /// <summary><c>Bio.Seq.reverse_complement(sequence)</c> of a <c>str</c> or <c>Seq</c>.</summary>
    internal PythonSeq ReverseComplement()
    {
        if (Content is not null)
            return Of(Kind, Content.ReverseComplement());
        if (Kind == PythonSeqKind.Str)
            PythonText.EnsureAscii(Value);
        return this with { Value = ReverseComplementText(Value) };
    }

    /// <summary>A <c>Seq</c> of the given storage (a defined one keeps its letters in <see cref="Value"/>).</summary>
    public static PythonSeq Of(PythonSeqKind kind, SeqContent content)
    {
        ArgumentNullException.ThrowIfNull(content);
        return content.IsDefined ? new PythonSeq(kind, content.Text) : new PythonSeq(kind, "", content);
    }

    /// <summary>The letters as a <see cref="SeqContent"/> (a <c>str</c> must be ASCII).</summary>
    /// <exception cref="ArgumentException">A non-ASCII letter (<c>UnicodeEncodeError</c>).</exception>
    public SeqContent ToContent()
    {
        if (Content is not null)
            return Content;
        PythonText.EnsureAscii(Value);
        return SeqContent.Defined(Value);
    }

    /// <summary>The DNA complement of <c>Bio.Seq</c> (the translation table without the reversal).</summary>
    internal static string ComplementText(string text)
    {
        char[] letters = text.ToCharArray();
        for (int i = 0; i < letters.Length; i++)
        {
            int k = From.IndexOf(letters[i]);
            if (k >= 0)
                letters[i] = To[k];
        }

        return new string(letters);
    }

    internal static string ReverseComplementText(string text)
    {
        char[] letters = ComplementText(text).ToCharArray();
        Array.Reverse(letters);
        return new string(letters);
    }

    /// <summary><c>left + right</c> of two extracted pieces (<c>str</c> + <c>str</c> stays a <c>str</c>, anything with a <c>Seq</c> is a <c>Seq</c>).</summary>
    internal static PythonSeq Add(PythonSeq left, PythonSeq right)
    {
        if (left.Content is not null || right.Content is not null)
            return Of(left.Kind == PythonSeqKind.Str ? right.Kind : left.Kind, left.ToContent().Add(right.ToContent()));
        if (left.Kind == PythonSeqKind.Str && right.Kind == PythonSeqKind.Str)
            return left with { Value = left.Value + right.Value };
        if (left.Kind == PythonSeqKind.Str)
            PythonText.EnsureAscii(left.Value);
        if (right.Kind == PythonSeqKind.Str)
            PythonText.EnsureAscii(right.Value);
        return new PythonSeq(left.Kind == PythonSeqKind.Str ? right.Kind : left.Kind, left.Value + right.Value);
    }
}
