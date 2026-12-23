using System.Text;

namespace Seqeron.Genomics.IO;

/// <summary>
/// PHYLIP and Clustal multiple-alignment formats.
/// </summary>
public static partial class SequenceIO
{
    #region Phylip Format

    /// <summary>The PHYLIP dialects (names follow Biopython's <c>AlignIO</c> formats).</summary>
    public enum PhylipFormat
    {
        /// <summary>
        /// Biopython <c>phylip</c>: ten-character names, interleaved blocks. A file with each sequence on one
        /// line is read by this as well.
        /// </summary>
        Interleaved,

        /// <summary>Biopython <c>phylip-sequential</c>: ten-character names, each sequence complete (over one or
        /// more lines) before the next one.</summary>
        Sequential,

        /// <summary>Biopython <c>phylip-relaxed</c>: interleaved, the name is the first whitespace-delimited word
        /// (any length).</summary>
        Relaxed
    }

    private const int PhylipNameWidth = 10;

    /// <summary>
    /// Parses a PHYLIP alignment in the interleaved layout (<see cref="PhylipFormat.Interleaved"/>).
    /// Wrapped sequential files need <see cref="PhylipFormat.Sequential"/>: the two layouts cannot be told apart
    /// reliably (PHYLIP itself asks the user).
    /// </summary>
    public static IEnumerable<(string Name, string Sequence)> ParsePhylip(TextReader reader) =>
        ParsePhylip(reader, PhylipFormat.Interleaved);

    /// <summary>
    /// Parses a PHYLIP file. The header's sequence and site counts are enforced. Blanks and digits inside sequence
    /// data are ignored (PHYLIP sequence documentation); in the ten-character formats a TAB ends a shorter name.
    /// The sequences of further data sets in the same file follow those of the first one.
    /// </summary>
    /// <exception cref="FormatException">Bad header, wrong counts, a truncated block, or a "." in a sequence.</exception>
    public static IEnumerable<(string Name, string Sequence)> ParsePhylip(TextReader reader, PhylipFormat format)
    {
        ArgumentNullException.ThrowIfNull(reader);
        if (!Enum.IsDefined(format))
            throw new ArgumentOutOfRangeException(nameof(format));
        return ParsePhylipIterator(reader, format);
    }

    private static IEnumerable<(string Name, string Sequence)> ParsePhylipIterator(TextReader reader, PhylipFormat format)
    {
        var header = ReadNonBlankLine(reader);
        while (header != null)
        {
            var (count, length) = ParsePhylipHeader(header)
                ?? throw new FormatException($"PHYLIP: the first line must hold two positive integers, found '{header}'.");

            var names = new List<string>();
            var sequences = new List<StringBuilder>();

            void Append(int index, string data)
            {
                var sequence = sequences[index];
                foreach (var c in data)
                {
                    if (char.IsWhiteSpace(c) || char.IsAsciiDigit(c))
                        continue;
                    if (c == '.')
                        throw new FormatException("PHYLIP: '.' is not allowed in a sequence.");
                    sequence.Append(c);
                }

                if (sequence.Length > length)
                    throw new FormatException($"PHYLIP: sequence '{names[index]}' is longer than the {length} sites of the header.");
            }

            void ReadNamedLine()
            {
                var line = ReadNonBlankLine(reader)
                    ?? throw new FormatException($"PHYLIP: the header announces {count} sequences, found {names.Count}.");
                var (name, data) = SplitPhylipName(line, format);
                names.Add(name);
                sequences.Add(new StringBuilder());
                Append(names.Count - 1, data);
            }

            FormatException Truncated(int index) => new(
                $"PHYLIP: sequence '{names[index]}' has {sequences[index].Length} sites, the header announces {length}.");

            if (format == PhylipFormat.Sequential)
            {
                for (int i = 0; i < count; i++)
                {
                    ReadNamedLine();
                    while (sequences[i].Length < length)
                        Append(i, ReadNonBlankLine(reader) ?? throw Truncated(i));
                }
            }
            else
            {
                for (int i = 0; i < count; i++)
                    ReadNamedLine();

                while (sequences.Any(s => s.Length < length))
                {
                    for (int i = 0; i < count; i++)
                        Append(i, ReadNonBlankLine(reader) ?? throw Truncated(i));
                }
            }

            header = ReadNonBlankLine(reader);
            if (header != null && ParsePhylipHeader(header) is null)
                throw new FormatException(
                    $"PHYLIP: unexpected line after the data: '{header}'" +
                    (format == PhylipFormat.Sequential ? "." : " (a sequential file needs PhylipFormat.Sequential)."));

            for (int i = 0; i < count; i++)
                yield return (names[i], sequences[i].ToString());
        }
    }

    private static string? ReadNonBlankLine(TextReader reader)
    {
        string? line;
        do
        {
            line = reader.ReadLine();
        }
        while (line != null && string.IsNullOrWhiteSpace(line));

        return line;
    }

    private static (int Count, int Length)? ParsePhylipHeader(string line)
    {
        var parts = line.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
        return parts.Length == 2 && int.TryParse(parts[0], out var count) && int.TryParse(parts[1], out var length) &&
               count > 0 && length > 0
            ? (count, length)
            : null;
    }

    private static (string Name, string Data) SplitPhylipName(string line, PhylipFormat format)
    {
        if (format == PhylipFormat.Relaxed)
        {
            var parts = line.Split((char[]?)null, 2, StringSplitOptions.RemoveEmptyEntries);
            return (parts[0], parts.Length > 1 ? parts[1] : "");
        }

        int tab = line.IndexOf('\t');
        if (tab >= 0 && tab < PhylipNameWidth)
            return (line[..tab].Trim(), line[(tab + 1)..]);
        return line.Length <= PhylipNameWidth
            ? (line.Trim(), "")
            : (line[..PhylipNameWidth].Trim(), line[PhylipNameWidth..]);
    }

    /// <summary>
    /// Writes sequences in PHYLIP format: <see cref="PhylipFormat.Interleaved"/> when
    /// <paramref name="interleaved"/>, else <see cref="PhylipFormat.Sequential"/> (one line per sequence).
    /// </summary>
    public static string ToPhylip(IEnumerable<(string Name, string Sequence)> sequences, bool interleaved = false) =>
        ToPhylip(sequences, interleaved ? PhylipFormat.Interleaved : PhylipFormat.Sequential);

    /// <summary>
    /// Writes an alignment as Biopython's PHYLIP writers do. Names are trimmed, "[](),"  are removed and ":;"
    /// become "|"; the ten-character formats truncate them to ten. An empty input gives an empty string.
    /// </summary>
    /// <exception cref="ArgumentException">
    /// Sequences of different or zero length, a "." or line break in a sequence, names that coincide after the
    /// cleaning and truncation, a control character in a name, or (relaxed) an empty name or whitespace in a name.
    /// </exception>
    public static string ToPhylip(IEnumerable<(string Name, string Sequence)> sequences, PhylipFormat format)
    {
        ArgumentNullException.ThrowIfNull(sequences);
        if (!Enum.IsDefined(format))
            throw new ArgumentOutOfRangeException(nameof(format));

        var list = sequences.ToList();
        if (list.Count == 0) return "";

        int length = list[0].Sequence.Length;
        if (length == 0)
            throw new ArgumentException("PHYLIP: sequences must not be empty.", nameof(sequences));
        if (list.Any(s => s.Sequence.Length != length))
            throw new ArgumentException("PHYLIP: sequences must all have the same length.", nameof(sequences));
        if (list.Any(s => s.Sequence.AsSpan().IndexOfAny('.', '\r', '\n') >= 0))
            throw new ArgumentException("PHYLIP: a sequence must not contain '.' or a line break.", nameof(sequences));

        int width = PhylipNameWidth;
        if (format == PhylipFormat.Relaxed)
        {
            if (list.Any(s => s.Name.Trim().Length == 0 || s.Name.Trim().Any(char.IsWhiteSpace)))
                throw new ArgumentException("PHYLIP relaxed: names must be non-empty and without whitespace.", nameof(sequences));
            width = list.Max(s => s.Name.Trim().Length) + 1;
        }

        var names = new List<string>(list.Count);
        var used = new HashSet<string>(StringComparer.Ordinal);
        foreach (var (original, _) in list)
        {
            var name = SanitizePhylipName(original, width);
            if (name.Any(char.IsControl))
                throw new ArgumentException($"PHYLIP: control character in name '{original}'.", nameof(sequences));
            if (!used.Add(name))
                throw new ArgumentException(
                    $"PHYLIP: repeated name '{name}' (originally '{original}'), possibly due to truncation.", nameof(sequences));
            names.Add(name.PadRight(width));
        }

        var sb = new StringBuilder();
        sb.AppendLine($" {list.Count} {length}");

        if (format == PhylipFormat.Sequential)
        {
            for (int i = 0; i < list.Count; i++)
                sb.Append(names[i]).AppendLine(list[i].Sequence);
            return sb.ToString();
        }

        // Interleaved: 50 sites per line in groups of ten, blocks separated by a blank line.
        for (int block = 0; block * 50 < length; block++)
        {
            if (block > 0)
                sb.AppendLine();
            for (int i = 0; i < list.Count; i++)
            {
                if (block == 0)
                    sb.Append(names[i]);
                else
                    sb.Append(' ', width);

                for (int chunk = 0; chunk < 5; chunk++)
                {
                    int start = block * 50 + chunk * 10;
                    sb.Append(' ');
                    if (start < length)
                        sb.Append(list[i].Sequence, start, Math.Min(10, length - start));
                    if (start + 10 > length)
                        break;
                }

                sb.AppendLine();
            }
        }

        return sb.ToString();
    }

    private static string SanitizePhylipName(string name, int width)
    {
        var sb = new StringBuilder();
        foreach (var c in name.Trim())
        {
            if (c is '[' or ']' or '(' or ')' or ',')
                continue;
            sb.Append(c is ':' or ';' ? '|' : c);
        }

        return sb.Length > width ? sb.ToString(0, width) : sb.ToString();
    }

    #endregion

    #region Clustal Format

    private static readonly string[] ClustalHeaders =
        { "CLUSTAL", "CLUSTALW", "PROBCONS", "MUSCLE", "MSAPROBS", "Kalign", "Biopython" };

    /// <summary>
    /// Parses a Clustal format alignment (Biopython <c>AlignIO</c> "clustal"). The file starts with a CLUSTAL (or
    /// compatible program) header; blocks hold one <c>name sequence [residue count]</c> line per sequence, in the
    /// same order in every block; lines starting with whitespace are the conservation line. Residues are kept as
    /// written, including '.', '*' and ':'. Concatenated alignments are returned one after another.
    /// </summary>
    /// <exception cref="FormatException">Unknown header, malformed line, names out of order, incomplete block,
    /// unequal row lengths or a wrong residue count.</exception>
    public static IEnumerable<(string Name, string Sequence)> ParseClustal(TextReader reader)
    {
        ArgumentNullException.ThrowIfNull(reader);
        return ParseClustalIterator(reader);
    }

    private static IEnumerable<(string Name, string Sequence)> ParseClustalIterator(TextReader reader)
    {
        var header = ReadNonBlankLine(reader);
        while (header != null)
        {
            if (!IsClustalHeader(header))
                throw new FormatException($"Clustal: '{header}' is not a known CLUSTAL header.");

            var names = new List<string>();
            var sequences = new List<StringBuilder>();
            var residueCounts = new List<int>(); // non-gap characters of each sequence so far
            int row = 0;            // next sequence line of the current block
            int blockLength = 0;    // row length of the current block
            bool firstBlock = true;
            string? line;

            // A blank or conservation line, the next header and the end of file close a block.
            void CloseBlock()
            {
                if (row == 0)
                    return;
                if (row != names.Count)
                    throw new FormatException($"Clustal: a block holds {row} of {names.Count} sequences.");
                firstBlock = false;
                row = 0;
            }

            header = null;
            while ((line = reader.ReadLine()) != null)
            {
                if (string.IsNullOrWhiteSpace(line) || char.IsWhiteSpace(line[0]))
                {
                    CloseBlock();
                    continue;
                }

                var fields = line.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
                if (row == 0 && !firstBlock && fields[0] != names[0] && IsClustalHeader(line))
                {
                    header = line;
                    break;
                }

                if (fields.Length is < 2 or > 3)
                    throw new FormatException($"Clustal: could not parse line '{line}'.");

                if (firstBlock)
                {
                    names.Add(fields[0]);
                    sequences.Add(new StringBuilder());
                    residueCounts.Add(0);
                }
                else
                {
                    if (row == names.Count)
                        row = 0; // next block without a separating line
                    if (fields[0] != names[row])
                        throw new FormatException($"Clustal: identifiers out of order, got '{fields[0]}' but expected '{names[row]}'.");
                }

                if (row == 0)
                    blockLength = fields[1].Length;
                else if (fields[1].Length != blockLength)
                    throw new FormatException($"Clustal: rows of a block differ in length at '{fields[0]}'.");

                sequences[row].Append(fields[1]);
                residueCounts[row] += fields[1].Length - fields[1].AsSpan().Count('-');

                if (fields.Length == 3 &&
                    (!int.TryParse(fields[2], out var residues) || residues != residueCounts[row]))
                    throw new FormatException($"Clustal: bad sequence number in line '{line}'.");

                row++;
            }

            CloseBlock();

            for (int i = 0; i < names.Count; i++)
                yield return (names[i], sequences[i].ToString());
        }
    }

    private static bool IsClustalHeader(string line)
    {
        var words = line.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
        return words.Length > 0 && ClustalHeaders.Contains(words[0], StringComparer.Ordinal);
    }

    #endregion
}
