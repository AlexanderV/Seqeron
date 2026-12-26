namespace Seqeron.Genomics.Metagenomics;

/// <summary>Sequence-text helpers shared by the metagenomics ports.</summary>
internal static class SequenceText
{
    /// <summary>
    /// The one FASTA splitter of the reference-specific readers: lines are split at <c>\n</c> and trimmed, a line starting with
    /// <c>&gt;</c> opens a record, every other line after the first header is appended as it is (inner blanks and <c>;</c> lines
    /// included) and text before the first header is ignored. Every header gives a record, also with an empty sequence.
    /// The reference tools differ only in <paramref name="header"/>, the name taken from the definition line (without
    /// <c>&gt;</c>). <c>Seqeron.Genomics.IO.FastaParser</c> is not used: it removes inner white space, skips <c>;</c> lines
    /// and trims the header.
    /// </summary>
    internal static IEnumerable<(string Header, string Sequence)> FastaRecords(string text, Func<string, string> header)
    {
        string? name = null;
        var sequence = new System.Text.StringBuilder();
        foreach (var raw in text.Split('\n'))
        {
            string line = raw.Trim();
            if (line.StartsWith('>'))
            {
                if (name is not null)
                    yield return (name, sequence.ToString());
                name = header(line[1..]);
                sequence.Clear();
            }
            else if (name is not null)
            {
                sequence.Append(line);
            }
        }

        if (name is not null)
            yield return (name, sequence.ToString());
    }

    /// <summary>
    /// Upper-cases A, C, G, T and replaces every other symbol by <paramref name="mask"/>; with <paramref name="uracilAsT"/>
    /// U is read as T.
    /// </summary>
    internal static string MaskNonAcgt(string sequence, char mask, bool uracilAsT = false)
        => string.Create(sequence.Length, (sequence, mask, uracilAsT), static (span, state) =>
        {
            for (int i = 0; i < span.Length; i++)
            {
                char c = SequenceCase.ToUpperAscii(state.sequence[i]);
                if (c == 'U' && state.uracilAsT)
                    c = 'T';
                span[i] = c is 'A' or 'C' or 'G' or 'T' ? c : state.mask;
            }
        });
}
