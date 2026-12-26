using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Metagenomics;

/// <summary>
/// The text files of the acquired / disinfectant search: <c>ResFinder.results_to_str</c> of ResFinder 4.7.3 and the
/// <c>psql</c> table layout of <c>tabulate</c> 0.10.0 it prints with.
/// </summary>
public static partial class MetagenomicsAnalyzer
{
    private static readonly string[] ResFinderColumns =
    [
        "Resistance gene", "Identity", "Alignment Length/Gene Length", "Coverage", "Position in reference", "Contig",
        "Position in contig", "Phenotype", "Accession no.",
    ];

    private static ResFinderTextFiles ResFinderResultText(ResFinderSearch search, Dictionary<string, string> phenotypes)
    {
        var tab = new StringBuilder(string.Join('\t', ResFinderColumns) + "\n");
        var table = new StringBuilder();
        var text = new StringBuilder();
        var reference = new StringBuilder();
        var inGenome = new StringBuilder();
        var rows = new List<(string Database, string Profile, List<string[]> Rows, List<(string, ResFinderHit)> Alignments)>();
        // ResFinder never clears this list between databases.
        var split = new OrderedDictionary<string, List<string[]>>(StringComparer.Ordinal);

        foreach (var (database, profile, hits) in search.Databases)
        {
            if (hits.Count == 0)
            {
                table.Append(profile).Append("\nNo hit found\n\n");
                continue;
            }

            table.Append(profile).Append('\n').AppendJoin('\t', ResFinderColumns).Append('\n');
            var databaseRows = new List<string[]>();
            var alignments = new List<(string, ResFinderHit)>();
            rows.Add((database, profile, databaseRows, alignments));

            foreach (var hit in hits)
            {
                var gene = hit.Gene;
                var parts = gene.ReferenceId.Split('_');
                string name = parts[0], accession = string.Join('_', parts.Skip(2));
                string identity = PyFloat(gene.PercentIdentity);
                string identity2 = gene.PercentIdentity.ToString("F2", CultureInfo.InvariantCulture);
                string coverage = PyFloat(gene.Coverage);
                string length = gene.AlignmentLength.ToString(CultureInfo.InvariantCulture);
                string geneLength = gene.ReferenceLength.ToString(CultureInfo.InvariantCulture);
                string inReference = $"{gene.ReferenceStart}..{gene.ReferenceEnd}";
                string contig = gene.ContigId ?? "NA";
                string inContig = gene.ContigId is null ? "NA..NA" : $"{gene.QueryStart}..{gene.QueryEnd}";
                string pheno = (phenotypes.GetValueOrDefault(name)
                    ?? "Warning: gene is missing from Notes file. Please inform curator.").Trim();

                string[] Row(string id, string alignedLength)
                    => [name, id, $"{alignedLength}/{geneLength}", coverage, inReference, contig, inContig, pheno, accession];

                if (gene.SplitLength is { } total)
                {
                    if (!split.TryGetValue(gene.ReferenceId, out var pieces))
                        split[gene.ReferenceId] = pieces = new();
                    pieces.Add([name, identity, total.ToString(CultureInfo.InvariantCulture), geneLength, coverage,
                        inReference, contig, inContig, pheno, accession]);
                    tab.AppendJoin('\t', Row(identity, length)).Append('\n');
                }
                else
                {
                    table.AppendJoin('\t', Row(identity2, length)).Append('\n');
                    tab.AppendJoin('\t', Row(identity2, length)).Append('\n');
                    databaseRows.Add(Row(identity, length));
                }

                reference.Append('>').Append(name).Append('_').Append(accession).Append('\n');
                AppendWrapped(reference, hit.Subject);

                string title = $"{name}, ID: {identity2} %, Alignment Length/Gene Length: {length}/{geneLength}, " +
                               $"Coverage: {coverage}, Positions in reference: {inReference}, Contig name: {contig}, " +
                               $"Position: {inContig}";
                inGenome.Append('>').Append(title).Append('\n');
                AppendWrapped(inGenome, hit.Query);
                alignments.Add((title, hit));
            }

            foreach (var pieces in split.Values)
            {
                var first = pieces[0];
                var identity = new StringBuilder(first[1]);
                foreach (var piece in pieces.Skip(1))
                {
                    identity.Append(", ").Append(double.Parse(piece[1], CultureInfo.InvariantCulture)
                        .ToString("F2", CultureInfo.InvariantCulture));
                }

                string Joined(int column) => string.Join(", ", pieces.Select(p => p[column]));

                string[] row =
                [
                    first[0], identity.ToString(), $"{first[2]}/{first[3]}", first[4], Joined(5), Joined(6), Joined(7),
                    first[8], first[9],
                ];
                table.AppendJoin('\t', row).Append('\n');
                databaseRows.Add(row);
            }

            table.Append('\n');
        }

        foreach (var database in rows)
            text.Append(ResFinderTextTable(database.Profile, ResFinderColumns, database.Rows));

        foreach (var database in rows)
        {
            text.Append("##################### ").Append(database.Database).Append(" #####################\n");
            foreach (var (title, hit) in database.Alignments)
            {
                text.Append(title).Append("\n\n");
                for (int i = 0; i < hit.Subject.Length; i += 60)
                {
                    text.Append(PySlice(hit.Subject, i, i + 60)).Append('\n');
                    text.Append(PySlice(hit.Homology, i, i + 60)).Append('\n');
                    text.Append(PySlice(hit.Query, i, i + 60)).Append("\n\n");
                }

                text.Append('\n');
            }
        }

        return new ResFinderTextFiles(tab.ToString(), table.ToString(), text.ToString(), reference.ToString(),
            inGenome.ToString());
    }

    private static void AppendWrapped(StringBuilder output, string sequence)
    {
        for (int i = 0; i < sequence.Length; i += 60)
            output.Append(PySlice(sequence, i, i + 60)).Append('\n');
    }

    // ResFinder.text_table: tabulate(rows, headers, tablefmt="psql") with a title box on top.
    private static string ResFinderTextTable(string title, IReadOnlyList<string> headers, IReadOnlyList<string[]> rows)
    {
        int columns = headers.Count;
        var cells = new string[columns][];
        var widths = new int[columns];
        var numeric = new bool[columns];
        for (int c = 0; c < columns; c++)
        {
            var values = rows.Select(r => r[c]).ToArray();
            // The least generic type of the column: empty < int < float < text.
            int type = values.Select(TabulateType).DefaultIfEmpty(0).Max();
            numeric[c] = type is 1 or 2;
            if (type == 2)
                values = values.Select(v => v.Length == 0 ? v : TabulateGeneral(v)).ToArray();

            if (numeric[c])
            {
                var decimals = values.Select(TabulateAfterPoint).ToArray();
                int most = decimals.DefaultIfEmpty(0).Max();
                values = values.Select((v, i) => v + new string(' ', most - decimals[i])).ToArray();
            }
            else
            {
                values = values.Select(v => v.Trim()).ToArray();
            }

            int width = values.Select(v => v.Length).Append(headers[c].Length + 2).Max();
            widths[c] = width;
            cells[c] = values.Select(v => numeric[c] ? v.PadLeft(width) : v.PadRight(width)).ToArray();
        }

        string border = "+" + string.Join("+", widths.Select(w => new string('-', w + 2))) + "+";
        var lines = new List<string>
        {
            border,
            "| " + string.Join(" | ", headers.Select((h, c) => numeric[c] ? h.PadLeft(widths[c]) : h.PadRight(widths[c]))) + " |",
            "|" + string.Join("+", widths.Select(w => new string('-', w + 2))) + "|",
        };
        for (int r = 0; r < rows.Count; r++)
            lines.Add("| " + string.Join(" | ", cells.Select(c => c[r])) + " |");
        lines.Add(border);

        int tableWidth = lines[0].Length;
        if (title.Length + 4 > tableWidth)
            title = title[..(tableWidth - 4)];
        int spaces = tableWidth - 2 - title.Length;
        string left = new(' ', spaces / 2);
        return "+" + new string('-', tableWidth - 2) + "+\n|" + left + title + new string(' ', spaces - left.Length) +
               "|\n" + string.Join('\n', lines) + "\n\n";
    }

    private static readonly System.Text.RegularExpressions.Regex ThousandsNumber = new(
        @"^(([+-]?[0-9]{1,3})(?:,([0-9]{3}))*)?(?(1)\.[0-9]*|\.[0-9]+)?\z",
        System.Text.RegularExpressions.RegexOptions.Compiled);

    private static readonly System.Text.RegularExpressions.Regex PythonInt = new(
        @"^\s*[+-]?[0-9]+(_[0-9]+)*\s*\z", System.Text.RegularExpressions.RegexOptions.Compiled);

    private static readonly System.Text.RegularExpressions.Regex PythonFloat = new(
        @"^\s*[+-]?(([0-9]+(_[0-9]+)*(\.([0-9]+(_[0-9]+)*)?)?|\.[0-9]+(_[0-9]+)*)([eE][+-]?[0-9]+(_[0-9]+)*)?)\s*\z",
        System.Text.RegularExpressions.RegexOptions.Compiled);

    // tabulate _type: 0 empty, 1 int, 2 float, 3 text.
    private static int TabulateType(string value)
    {
        if (value.Length == 0)
            return 0;
        bool thousands = ThousandsNumber.IsMatch(value);
        if (PythonInt.IsMatch(value) || (thousands && !value.Contains('.')))
            return 1;
        return TabulateIsNumber(value) || thousands ? 2 : 3;
    }

    // tabulate _isnumber: a finite float literal, or exactly "inf", "-inf" or "nan".
    private static bool TabulateIsNumber(string value)
        => value.ToLowerInvariant() is "inf" or "-inf" or "nan"
           || (PythonFloat.IsMatch(value) && double.IsFinite(ParsePythonFloat(value)));

    private static double ParsePythonFloat(string value)
        => double.Parse(value.Replace("_", string.Empty, StringComparison.Ordinal).Trim(), CultureInfo.InvariantCulture);

    private static int TabulateAfterPoint(string value)
    {
        if (!(TabulateIsNumber(value) || (value.Length > 0 && ThousandsNumber.IsMatch(value))) || PythonInt.IsMatch(value))
            return -1;
        int position = value.LastIndexOf('.');
        if (position < 0)
            position = value.ToLowerInvariant().LastIndexOf('e');
        return position < 0 ? -1 : value.Length - position - 1;
    }

    // format(float(value), "g").
    private static string TabulateGeneral(string value)
    {
        string plain = value.Replace(",", string.Empty, StringComparison.Ordinal);
        double number = plain.ToLowerInvariant() switch
        {
            "inf" => double.PositiveInfinity,
            "-inf" => double.NegativeInfinity,
            "nan" => double.NaN,
            _ => ParsePythonFloat(plain),
        };
        if (double.IsNaN(number))
            return "nan";
        if (double.IsInfinity(number))
            return number > 0 ? "inf" : "-inf";

        string scientific = number.ToString("E5", CultureInfo.InvariantCulture);
        int e = scientific.IndexOf('E');
        int exponent = int.Parse(scientific[(e + 1)..], NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture);
        if (exponent < -4 || exponent >= 6)
        {
            string mantissa = TrimZeros(scientific[..e]);
            return $"{mantissa}e{(exponent < 0 ? '-' : '+')}{Math.Abs(exponent).ToString("00", CultureInfo.InvariantCulture)}";
        }

        return TrimZeros(number.ToString("F" + (5 - exponent).ToString(CultureInfo.InvariantCulture), CultureInfo.InvariantCulture));

        static string TrimZeros(string text)
            => text.Contains('.') ? text.TrimEnd('0').TrimEnd('.') : text;
    }
}
