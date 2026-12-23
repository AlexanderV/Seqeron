using System.Globalization;

namespace Seqeron.Genomics.Core;

/// <summary>One CIGAR element (SAMv1 §1.4.6): a length and one of the operations <c>MIDNSHP=X</c>.</summary>
/// <param name="Length">Number of bases (0 to <see cref="Cigar.MaxOperationLength"/>).</param>
/// <param name="Operation">The operation character.</param>
public readonly record struct CigarOperation(int Length, char Operation)
{
    /// <summary>The operation steps along the query (SEQ): M, I, S, =, X.</summary>
    public bool ConsumesQuery => Operation is 'M' or 'I' or 'S' or '=' or 'X';

    /// <summary>The operation steps along the reference: M, D, N, =, X.</summary>
    public bool ConsumesReference => Operation is 'M' or 'D' or 'N' or '=' or 'X';

    /// <summary>The element as written in a CIGAR string, e.g. <c>35M</c>.</summary>
    public override string ToString() => Length.ToString(CultureInfo.InvariantCulture) + Operation;
}

/// <summary>
/// The CIGAR strings of SAMv1: grammar <c>\*|([0-9]+[MIDNSHP=X])+</c> (§1.4), the operation table and clipping
/// rules of §1.4.6, and the 28-bit operation length of BAM (§4.2, also the limit of htslib for SAM text).
/// htslib's extra <c>B</c> operation is not part of the specification and is rejected.
/// </summary>
public static class Cigar
{
    /// <summary>Largest operation length: BAM stores <c>op_len&lt;&lt;4|op</c> in 32 bits.</summary>
    public const int MaxOperationLength = (1 << 28) - 1;

    /// <summary>
    /// Parses a CIGAR string against the grammar. <c>*</c> (unavailable) gives no operations. Clip placement is a
    /// separate rule, see <see cref="HasValidClipping"/>.
    /// </summary>
    /// <param name="cigar">The CIGAR string.</param>
    /// <param name="operations">The operations; empty when the method returns false.</param>
    /// <param name="error">Why the string is not a CIGAR, otherwise null.</param>
    public static bool TryParse(string? cigar, out IReadOnlyList<CigarOperation> operations, out string? error)
    {
        operations = [];
        error = null;
        if (cigar == "*")
            return true;
        if (string.IsNullOrEmpty(cigar))
        {
            error = "empty CIGAR";
            return false;
        }

        var result = new List<CigarOperation>();
        int length = 0;
        bool hasLength = false;
        foreach (char c in cigar)
        {
            if (char.IsAsciiDigit(c))
            {
                if (length > (MaxOperationLength - (c - '0')) / 10)
                {
                    error = $"CIGAR operation length too large in '{cigar}'";
                    return false;
                }

                length = length * 10 + (c - '0');
                hasLength = true;
                continue;
            }

            if (!hasLength || !IsOperation(c))
            {
                error = $"invalid CIGAR '{cigar}'";
                return false;
            }

            result.Add(new CigarOperation(length, c));
            length = 0;
            hasLength = false;
        }

        if (hasLength)
        {
            error = $"invalid CIGAR '{cigar}'";
            return false;
        }

        operations = result;
        return true;
    }

    /// <summary>Parses a CIGAR string against the grammar; see <see cref="TryParse"/>.</summary>
    /// <exception cref="ArgumentNullException"><paramref name="cigar"/> is null.</exception>
    /// <exception cref="FormatException">The string is not a CIGAR.</exception>
    public static IReadOnlyList<CigarOperation> Parse(string cigar)
    {
        ArgumentNullException.ThrowIfNull(cigar);
        return TryParse(cigar, out var operations, out var error) ? operations : throw new FormatException(error + ".");
    }

    /// <summary>True for one of the nine operations <c>MIDNSHP=X</c>.</summary>
    public static bool IsOperation(char operation) =>
        operation is 'M' or 'I' or 'D' or 'N' or 'S' or 'H' or 'P' or '=' or 'X';

    /// <summary>
    /// SAMv1 §1.4.6: H can only be the first and/or last operation; S may only have H operations between it and an
    /// end of the CIGAR string.
    /// </summary>
    public static bool HasValidClipping(IReadOnlyList<CigarOperation> operations)
    {
        ArgumentNullException.ThrowIfNull(operations);
        int first = 0, last = operations.Count - 1;
        if (first <= last && operations[first].Operation == 'H') first++;
        if (first <= last && operations[last].Operation == 'H') last--;
        if (first <= last && operations[first].Operation == 'S') first++;
        if (first <= last && operations[last].Operation == 'S') last--;
        for (int i = first; i <= last; i++)
        {
            if (operations[i].Operation is 'H' or 'S')
                return false;
        }

        return true;
    }

    /// <summary>Sum of the lengths of the M, I, S, = and X operations: the length of SEQ (§1.4.6).</summary>
    public static long QueryLength(IReadOnlyList<CigarOperation> operations)
    {
        ArgumentNullException.ThrowIfNull(operations);
        long total = 0;
        foreach (var operation in operations)
        {
            if (operation.ConsumesQuery)
                total += operation.Length;
        }

        return total;
    }

    /// <summary>Sum of the lengths of the M, D, N, = and X operations: the reference bases the alignment covers.</summary>
    public static long ReferenceLength(IReadOnlyList<CigarOperation> operations)
    {
        ArgumentNullException.ThrowIfNull(operations);
        long total = 0;
        foreach (var operation in operations)
        {
            if (operation.ConsumesReference)
                total += operation.Length;
        }

        return total;
    }
}
