using System.Globalization;
using System.Text;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.IO;

/// <summary>A column of an autoSql definition (Kent &amp; Brumbaugh, AutoSql; kent <c>asParse.c</c>).</summary>
/// <param name="Type">Low-level type: int, uint, short, ushort, byte, ubyte, bigint, float, double, char, string,
/// lstring, enum, set, object, table or simple.</param>
/// <param name="Name">Column name.</param>
/// <param name="Comment">The quoted description.</param>
public sealed record AutoSqlColumn(string Type, string Name, string Comment)
{
    /// <summary>The <c>[n]</c> size of a fixed array or <c>char[n]</c>, or null.</summary>
    public int? FixedSize { get; init; }

    /// <summary>The <c>[otherColumn]</c> that holds the length of this list, or null.</summary>
    public string? SizeColumn { get; init; }

    /// <summary>The symbols of an <c>enum</c> or <c>set</c>.</summary>
    public IReadOnlyList<string> Values { get; init; } = Array.Empty<string>();

    /// <summary>The object type of an <c>object</c>, <c>table</c> or <c>simple</c> column, or null.</summary>
    public string? ObjectName { get; init; }

    /// <summary>The <c>primary</c>, <c>unique</c> or <c>index</c> keyword, or null.</summary>
    public string? Index { get; init; }

    /// <summary>The column is declared <c>auto</c>.</summary>
    public bool AutoIncrement { get; init; }

    /// <summary>A comma-separated list (<c>char[n]</c> is a string, not a list).</summary>
    public bool IsList => (FixedSize is not null || SizeColumn is not null) && !(Type == "char" && FixedSize is > 0);
}

/// <summary>One <c>table</c>, <c>object</c> or <c>simple</c> declaration of an autoSql (<c>.as</c>) text.</summary>
/// <param name="Kind">"table", "object" or "simple".</param>
public sealed record AutoSqlDefinition(string Kind, string Name, string Comment, IReadOnlyList<AutoSqlColumn> Columns)
{
    private static readonly HashSet<string> Types = new(StringComparer.OrdinalIgnoreCase)
    {
        "double", "float", "char", "int", "uint", "short", "ushort", "byte", "ubyte", "bigint", "string",
        "lstring", "enum", "set", "object", "table", "simple"
    };

    /// <summary>The first declaration of an autoSql text (the one a bigBed uses).</summary>
    /// <exception cref="FormatException">The text is not valid autoSql.</exception>
    public static AutoSqlDefinition Parse(string text) =>
        ParseAll(text) is [var first, ..] ? first : throw new FormatException("The autoSql text declares nothing.");

    /// <summary>All declarations of an autoSql text.</summary>
    /// <exception cref="FormatException">The text is not valid autoSql.</exception>
    public static IReadOnlyList<AutoSqlDefinition> ParseAll(string text)
    {
        ArgumentNullException.ThrowIfNull(text);
        var tokens = new Tokens(text);
        var result = new List<AutoSqlDefinition>();
        while (!tokens.AtEnd)
        {
            var definition = ParseDefinition(tokens);
            if (result.Any(d => d.Name.Equals(definition.Name, StringComparison.OrdinalIgnoreCase)))
                throw new FormatException($"Duplicate definition of {definition.Name}.");
            result.Add(definition);
        }

        foreach (var column in result.SelectMany(d => d.Columns).Where(c => c.ObjectName is not null))
        {
            if (!result.Any(d => d.Name.Equals(column.ObjectName, StringComparison.OrdinalIgnoreCase)))
                throw new FormatException($"{column.ObjectName} used but not defined.");
        }

        return result;
    }

    private static AutoSqlDefinition ParseDefinition(Tokens tokens)
    {
        string kind = tokens.Next().ToLowerInvariant();
        if (kind is not ("table" or "object" or "simple"))
            throw new FormatException($"Expecting 'table' or 'object', got '{kind}'.");
        string name = tokens.Next();
        string comment = tokens.Next();
        tokens.Expect("(");

        var columns = new List<AutoSqlColumn>();
        while (tokens.Peek() != ")")
            columns.Add(ParseColumn(tokens, columns));
        tokens.Next();
        return new AutoSqlDefinition(kind, name, comment, columns);
    }

    private static AutoSqlColumn ParseColumn(Tokens tokens, List<AutoSqlColumn> previous)
    {
        string type = tokens.Next();
        if (!Types.Contains(type))
            throw new FormatException($"Unknown autoSql type '{type}'.");
        type = type.ToLowerInvariant();
        string? objectName = type is "object" or "table" or "simple" ? tokens.Next() : null;

        int? fixedSize = null;
        string? sizeColumn = null;
        var values = new List<string>();
        if (tokens.Peek() == "[")
        {
            tokens.Next();
            string size = tokens.Next();
            if (int.TryParse(size, NumberStyles.None, CultureInfo.InvariantCulture, out int fixedValue))
                fixedSize = fixedValue;
            else if (previous.Any(c => c.Name.Equals(size, StringComparison.OrdinalIgnoreCase)))
                sizeColumn = previous.First(c => c.Name.Equals(size, StringComparison.OrdinalIgnoreCase)).Name;
            else
                throw new FormatException($"Array size '{size}' is neither a number nor an earlier column.");
            tokens.Expect("]");
        }
        else if (tokens.Peek() == "(")
        {
            tokens.Next();
            while (tokens.Peek() != ")")
            {
                values.Add(tokens.Next());
                if (tokens.Peek() == ",")
                    tokens.Next();
                else if (tokens.Peek() != ")")
                    throw new FormatException($"Expected ',' or ')', got '{tokens.Peek()}'.");
            }

            tokens.Next();
        }

        string name = tokens.Next();
        if (previous.Any(c => c.Name.Equals(name, StringComparison.OrdinalIgnoreCase)))
            throw new FormatException($"Duplicate column name '{name}'.");

        string? index = null;
        if (tokens.Peek() is "primary" or "unique" or "index")
        {
            index = tokens.Next();
            if (tokens.Peek() == "[")
            {
                tokens.Next();
                tokens.Next();
                tokens.Expect("]");
            }
        }

        bool auto = tokens.Peek() == "auto";
        if (auto)
        {
            tokens.Next();
            if (!IsInteger(type))
                throw new FormatException($"'auto' on the non-integer column '{name}'.");
        }

        tokens.Expect(";");
        string comment = tokens.Next();
        return new AutoSqlColumn(type, name, comment)
        {
            FixedSize = fixedSize,
            SizeColumn = sizeColumn,
            Values = values,
            ObjectName = objectName,
            Index = index,
            AutoIncrement = auto
        };
    }

    /// <summary>
    /// The definition kent builds for a BED file without autoSql (<c>bedAsDef</c>): the first
    /// <paramref name="definedFieldCount"/> standard columns (3-15), further columns named <c>field&lt;n+1&gt;</c>.
    /// </summary>
    public static AutoSqlDefinition ForBed(int definedFieldCount, int totalFieldCount)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(definedFieldCount, 3);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(definedFieldCount, 15);
        return Parse(BedText(definedFieldCount, totalFieldCount));
    }

    // The text of kent bedAsDef, byte for byte: bedToBigBed stores it in a file written without -as.
    internal static string BedText(int definedFieldCount, int totalFieldCount)
    {
        var text = new StringBuilder("table bed\n\"Browser Extensible Data\"\n   (\n");
        for (int i = 0; i < definedFieldCount; i++)
            text.Append(StandardBedColumns[i]).Append('\n');
        for (int i = definedFieldCount + 1; i <= totalFieldCount; i++)
            text.Append(CultureInfo.InvariantCulture, $"lstring field{i + 1};\t\"Undocumented field\"\n");
        return text.Append("   )\n").ToString();
    }

    private static readonly string[] StandardBedColumns =
    [
        "   string chrom;       \"Reference sequence chromosome or scaffold\"",
        "   uint   chromStart;  \"Start position in chromosome\"",
        "   uint   chromEnd;    \"End position in chromosome\"",
        "   string name;        \"Name of item.\"",
        "   uint score;          \"Score (0-1000)\"",
        "   char[1] strand;     \"+ or - for strand\"",
        "   uint thickStart;   \"Start of where display should be thick (start codon)\"",
        "   uint thickEnd;     \"End of where display should be thick (stop codon)\"",
        "   uint reserved;     \"Used as itemRgb as of 2004-11-22\"",
        "   int blockCount;    \"Number of blocks\"",
        "   int[blockCount] blockSizes; \"Comma separated list of block sizes\"",
        "   int[blockCount] chromStarts; \"Start positions relative to chromStart\"",
        "   int expCount;\t\"Experiment count\"",
        "   int[expCount] expIds;\t\"Comma separated list of experiment ids. Always 0,1,2,3....\"",
        "   float[expCount] expScores; \"Comma separated list of experiment scores.\""
    ];

    /// <summary>
    /// Type check of the columns from <paramref name="firstColumn"/> on, with the rules
    /// <c>bedToBigBed -as</c> applies to custom fields (kent <c>loadAndValidateBed</c>): integers must fit their
    /// type, floats must be numbers, a <c>string</c> holds at most 255 characters, and a list must have as many
    /// items as its fixed size or size column says (at least one for integer lists). As there, <c>char</c>,
    /// <c>enum</c>, <c>set</c>, <c>lstring</c> and object columns are not checked.
    /// </summary>
    /// <returns>The problems found, empty when the row is valid.</returns>
    public IReadOnlyList<string> Validate(IReadOnlyList<string> fields, int firstColumn = 0)
    {
        ArgumentNullException.ThrowIfNull(fields);
        ArgumentOutOfRangeException.ThrowIfNegative(firstColumn);

        var errors = new List<string>();
        if (fields.Count != Columns.Count)
        {
            errors.Add($"expecting {Columns.Count} columns, found {fields.Count}");
            return errors;
        }

        for (int i = firstColumn; i < Columns.Count; i++)
        {
            var column = Columns[i];
            string value = fields[i];
            if (!column.IsList)
            {
                if (IsInteger(column.Type) && !FitsInteger(value, column.Type))
                    errors.Add($"'{value}' is not a valid {column.Type} for {column.Name}");
                else if (column.Type is "float" or "double" && !StrtodText.IsMatch(value))
                    errors.Add($"'{value}' is not a number for {column.Name}");
                else if (column.Type == "string" && Encoding.UTF8.GetByteCount(value) > 255)
                    errors.Add($"{column.Name} is longer than 255 characters");
                continue;
            }

            if (column.Type is not ("float" or "double") && !IsInteger(column.Type))
                continue;

            var items = ListItems(value);
            if (IsInteger(column.Type) && items.FirstOrDefault(v => !FitsInteger(v, column.Type)) is { } bad)
            {
                errors.Add($"'{bad}' is not a valid {column.Type} in the list {column.Name}");
                continue;
            }

            long expected;
            if (column.FixedSize is { } size)
            {
                expected = size;
            }
            else
            {
                int link = 0;
                while (Columns[link].Name != column.SizeColumn)
                    link++;
                if (!long.TryParse(fields[link], NumberStyles.None, CultureInfo.InvariantCulture, out expected))
                {
                    errors.Add($"size column {column.SizeColumn} of {column.Name} is not a count");
                    continue;
                }

                if (expected < 1 && IsInteger(column.Type))
                    errors.Add($"invalid list size {expected} for {column.Name}: empty lists are not allowed");
            }

            if (items.Length != expected)
                errors.Add($"expecting {expected} elements in {column.Name} list, found {items.Length}");
        }

        return errors;
    }

    // The final separator is optional (kent countSeparatedItems).
    private static string[] ListItems(string value)
    {
        if (value.Length == 0)
            return Array.Empty<string>();
        return value.EndsWith(',') ? value[..^1].Split(',') : value.Split(',');
    }

    private static bool IsInteger(string type) =>
        type is "int" or "uint" or "short" or "ushort" or "byte" or "ubyte" or "bigint";

    // kent lineFileCheckAllIntsNoAbort: digits only, with '-' for the signed types.
    private static bool FitsInteger(string value, string type)
    {
        int bytes = type switch { "byte" or "ubyte" => 1, "short" or "ushort" => 2, "bigint" => 8, _ => 4 };
        bool signed = type is "int" or "short" or "byte" or "bigint";
        bool minus = signed && value.StartsWith('-');
        if (!ulong.TryParse(minus ? value.AsSpan(1) : value, NumberStyles.None, CultureInfo.InvariantCulture, out ulong magnitude))
            return false;

        ulong limit = ulong.MaxValue >> (8 * (8 - bytes));
        if (signed)
            limit = (limit >> 1) + (minus ? 1UL : 0UL);
        return magnitude <= limit;
    }

    // What C strtod reads in full: decimal and hexadecimal numbers, inf / infinity, nan[(chars)].
    private static readonly Regex StrtodText = new(
        @"^\s*[+-]?(?:(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:e[+-]?[0-9]+)?" +
        @"|0x(?:[0-9a-f]+(?:\.[0-9a-f]*)?|\.[0-9a-f]+)(?:p[+-]?[0-9]+)?|inf(?:inity)?|nan(?:\([0-9a-z_]*\))?)\z",
        RegexOptions.IgnoreCase | RegexOptions.CultureInvariant | RegexOptions.NonBacktracking);

    // kent tokenizer: words, quoted strings (quotes removed), single punctuation characters; '#' comments.
    private sealed class Tokens
    {
        private readonly List<string> _tokens = new();
        private int _position;

        public Tokens(string text)
        {
            int i = 0;
            while (i < text.Length)
            {
                char c = text[i];
                if (char.IsWhiteSpace(c))
                {
                    i++;
                }
                else if (c == '#')
                {
                    while (i < text.Length && text[i] != '\n')
                        i++;
                }
                else if (char.IsLetterOrDigit(c) || c == '_')
                {
                    int start = i;
                    while (i < text.Length && (char.IsLetterOrDigit(text[i]) || text[i] == '_'))
                        i++;
                    _tokens.Add(text[start..i]);
                }
                else if (c is '"' or '\'')
                {
                    int start = ++i;
                    while (i < text.Length && text[i] != '\n' && !(text[i] == c && !IsEscaped(text, i)))
                        i++;
                    _tokens.Add(text[start..i]);
                    if (i < text.Length && text[i] == c)
                        i++;
                }
                else
                {
                    _tokens.Add(c.ToString());
                    i++;
                }
            }
        }

        private static bool IsEscaped(string text, int quote) =>
            quote > 0 && text[quote - 1] == '\\' && !(quote > 1 && text[quote - 2] == '\\');

        public bool AtEnd => _position >= _tokens.Count;

        public string Peek() => AtEnd ? throw new FormatException("Unexpected end of autoSql text.") : _tokens[_position];

        public string Next()
        {
            string token = Peek();
            _position++;
            return token;
        }

        public void Expect(string token)
        {
            string found = Next();
            if (found != token)
                throw new FormatException($"Expected '{token}' in autoSql text, got '{found}'.");
        }
    }
}
