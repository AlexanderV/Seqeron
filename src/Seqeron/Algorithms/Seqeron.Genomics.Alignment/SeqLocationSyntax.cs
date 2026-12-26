using System.Numerics;
using System.Text;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The location parser of Bio.SeqFeature of Biopython 1.88 (B09 WP108, R15-7a item 3): <c>Position.fromstring</c>, <c>SimpleLocation.fromstring</c> and <c>Location.fromstring</c> for the INSDC feature table location syntax of GenBank, EMBL and DDBJ files
/// (<c>123..456</c>, <c>complement(&lt;1..&gt;9)</c>, <c>join(1..5,order...)</c>, <c>(9.10)..(20.25)</c>, <c>123^124</c>, <c>one-of(5,8)..12</c>, <c>bond(5)</c>, <c>REF:1..5</c>, an origin-spanning location of a circular record).
/// The regular expressions are those of <c>Bio/SeqFeature.py</c> (the Python and .NET engines agree on them: leftmost alternative, Unicode decimal digits for <c>\d</c>, <c>$</c> before a final newline); integers are unbounded
/// (<see cref="BigInteger"/>) with Python's 4300 digit limit for <c>int(str)</c>. The warnings of <c>BiopythonParserWarning</c> are appended to the list given by the caller. Two branches of <c>Location.fromstring</c>
/// (a part that fails to parse and the ",)" repair) are unreachable in the original (<c>SimpleLocation.fromstring</c> never returns <c>None</c>) and therefore absent.
/// </summary>
public static class SeqLocationSyntax
{
    private const string Reference = @"(?:[a-zA-Z][a-zA-Z0-9_\.\|]*[a-zA-Z0-9]?\:)";
    private const string OneOfPositionPlain = @"one\-of\(\d+[,\d+]+\)";
    private const string OneOfLocationPlain = $@"[<>]?(?:\d+|{OneOfPositionPlain})\.\.[<>]?(?:\d+|{OneOfPositionPlain})";
    private const string AnyLocation = $@"({Reference}?{OneOfLocationPlain}|complement\({OneOfLocationPlain}\)|[^,]+|complement\([^,]+\))";
    private const string WithinPositionPlain = @"\(\d+\.\d+\)";
    private const string PairLocation = @"[<>]?-?\d+\.\.[<>]?-?\d+";
    private const string BetweenLocation = @"\d+\^\d+";
    private const string WithinLocation = $@"([<>]?\d+|{WithinPositionPlain})\.\.([<>]?\d+|{WithinPositionPlain})";
    private const string OneOfLocation = $@"([<>]?\d+|{OneOfPositionPlain})\.\.([<>]?\d+|{OneOfPositionPlain})";
    private const string SoloLocation = @"[<>]?\d+";
    private const string SoloBond = $@"bond\({SoloLocation}\)";

    private static readonly Regex SplitLocations = new(AnyLocation, RegexOptions.CultureInvariant);
    private static readonly Regex WithinPositionRegex = new(@"\A\((\d+)\.(\d+)\)", RegexOptions.CultureInvariant);
    private static readonly Regex OneOfPositionRegex = new(@"\Aone\-of\((\d+[,\d+]+)\)", RegexOptions.CultureInvariant);
    private static readonly Regex Category = new(
        $@"\A(?:^(?<pair>{PairLocation})|(?<between>{BetweenLocation})|(?<within>{WithinLocation})|(?<oneof>{OneOfLocation})|(?<bond>{SoloBond})|(?<solo>{SoloLocation})$)",
        RegexOptions.CultureInvariant);

    /// <summary>The Python warning category of the parser.</summary>
    public const string WarningCategory = "BiopythonParserWarning";

    /// <summary><c>Position.fromstring(text, offset)</c>.</summary>
    /// <param name="text">The position text (<c>5</c>, <c>&lt;5</c>, <c>&gt;5</c>, <c>?</c>, <c>?5</c>, <c>(3.9)</c>, <c>one-of(5,8)</c>).</param>
    /// <param name="offset">0 for an end position, -1 for a start position (one-based to zero-based).</param>
    /// <exception cref="ArgumentException"><c>ValueError</c>: an offset other than 0 or -1, a text that is no integer.</exception>
    public static Position ParsePosition(string text, int offset = 0)
    {
        ArgumentNullException.ThrowIfNull(text);
        if (offset != 0 && offset != -1)
            throw new ArgumentException("To convert one-based indices to zero-based indices, offset must be either 0 (for end positions) or -1 (for start positions).");
        if (text == "?")
            return Position.Unknown();
        if (text.StartsWith('?'))
            return Position.Uncertain(PythonInt.Parse(text[1..]) + offset);
        if (text.StartsWith('<'))
            return Position.Before(PythonInt.Parse(text[1..]) + offset);
        if (text.StartsWith('>'))
            return Position.After(PythonInt.Parse(text[1..]) + offset);
        var (shadow, map) = Shadow(text);
        var within = WithinPositionRegex.Match(shadow);
        if (within.Success)
        {
            BigInteger left = PythonInt.Parse(Original(text, map, within.Groups[1])) + offset;
            BigInteger right = PythonInt.Parse(Original(text, map, within.Groups[2])) + offset;
            return Position.Within(offset == -1 ? left : right, left, right);
        }

        var oneOf = OneOfPositionRegex.Match(shadow);
        if (oneOf.Success)
        {
            var parts = Original(text, map, oneOf.Groups[1]).Split(',').Select(p => Position.Exact(PythonInt.Parse(p) + offset)).ToList();
            var values = parts.Select(p => p.Value).ToList();
            return Position.OneOf(offset == -1 ? values.Min() : values.Max(), parts);
        }

        return Position.Exact(PythonInt.Parse(text) + offset);
    }

    /// <summary><c>SimpleLocation.fromstring(text, length, circular)</c>: a <see cref="SimpleLocation"/>, or for an origin-spanning location of a circular record a two-part <see cref="CompoundLocation"/>.</summary>
    /// <param name="text">The location text.</param>
    /// <param name="length">The record length (needed for <c>N^1</c> and for origin wrapping), null for none.</param>
    /// <param name="circular">Whether the record is circular.</param>
    /// <param name="warnings">Receives <c>"BiopythonParserWarning: message"</c> lines.</param>
    /// <exception cref="LocationParserException">A text that is no location.</exception>
    public static ISeqLocation ParseSimple(string text, BigInteger? length = null, bool circular = false, IList<string>? warnings = null)
    {
        ArgumentNullException.ThrowIfNull(text);
        int? strand = null;
        if (text.StartsWith("complement(", StringComparison.Ordinal))
        {
            text = StripEnds(text, 11);
            strand = -1;
        }

        // the simple case first (the original's speed path: any failure falls through to the general case)
        string[] simple = text.Split("..");
        if (simple.Length == 2 && TryInt(simple[0], out var s0) && TryInt(simple[1], out var e0))
        {
            s0 -= 1;
            if (s0 >= 0 && s0 < e0)
                return new SimpleLocation(s0, e0, strand);
        }

        string? reference = null;
        string[] colon = text.Split(':');
        if (colon.Length == 2)
        {
            reference = colon[0];
            text = colon[1];
        }

        var (shadow, _) = Shadow(text);
        var m = Category.Match(shadow);
        if (!m.Success)
            throw new LocationParserException($"Could not parse feature location '{text}'");
        string key = new[] { "pair", "between", "within", "oneof", "bond", "solo" }.First(k => m.Groups[k].Success);
        if (m.Groups[key].Length != shadow.Length)
            throw new PythonAssertionErrorException();
        Position sPos, ePos;
        switch (key)
        {
            case "bond":
                Warn(warnings, "Dropping bond qualifier in feature location");
                text = StripEnds(text, 5);
                sPos = ParsePosition(text, -1);
                ePos = ParsePosition(text);
                break;
            case "solo":
                sPos = ParsePosition(text, -1);
                ePos = ParsePosition(text);
                break;
            case "between":
            {
                string[] sides = text.Split('^');
                BigInteger s = PythonInt.Parse(sides[0]);
                BigInteger e = PythonInt.Parse(sides[1]);
                if (s + 1 == e || (length is { } l && s == l && e == 1))
                {
                    sPos = Position.Exact(s);
                    ePos = sPos;
                }
                else
                {
                    throw new LocationParserException($"invalid feature location '{text}'");
                }

                break;
            }

            default:
            {
                string[] sides = text.Split("..");
                sPos = ParsePosition(sides[0], -1);
                ePos = ParsePosition(sides[1]);
                if (ePos.Value <= sPos.Value && length is { } len && !len.IsZero && sPos.Value < len)
                {
                    if (!circular)
                        throw new LocationParserException($"it appears that '{text}' is a feature that spans the origin, but the sequence topology is undefined");
                    Warn(warnings, $"Attempting to fix invalid location {PythonText.ReprString(text)} as it looks like incorrect origin wrapping. Please fix input file, this could have unintended behavior.");
                    var f1 = new SimpleLocation(sPos, Position.Exact(len), strand);
                    var f2 = new SimpleLocation(Position.Exact(0), ePos, strand);
                    return strand == -1 ? f2.Add(f1) : f1.Add(f2);
                }

                break;
            }
        }

        if (sPos.Value < 0)
            throw new LocationParserException($"negative starting position in feature location '{text}'");
        return new SimpleLocation(sPos, ePos, strand, reference);
    }

    /// <summary><c>Location.fromstring(text, length, circular, stranded)</c>: any location of the INSDC feature table (single, <c>complement(...)</c>, <c>join(...)</c>, <c>order(...)</c>, <c>bond(...)</c>).</summary>
    /// <param name="text">The location text.</param>
    /// <param name="length">The record length (needed for <c>N^1</c> and for origin wrapping), null for none.</param>
    /// <param name="circular">Whether the record is circular.</param>
    /// <param name="stranded">False for a protein (no strand unless complemented).</param>
    /// <param name="warnings">Receives <c>"BiopythonParserWarning: message"</c> lines.</param>
    /// <exception cref="LocationParserException">A text that is no location.</exception>
    /// <exception cref="ArgumentException">A <c>complement(</c> without closing bracket, an empty or one-part <c>join</c>.</exception>
    public static ISeqLocation Parse(string text, BigInteger? length = null, bool circular = false, bool stranded = true, IList<string>? warnings = null)
    {
        ArgumentNullException.ThrowIfNull(text);
        int? strand;
        if (text.StartsWith("complement(", StringComparison.Ordinal))
        {
            if (LastCodePoint(text) != ")")
                throw new ArgumentException($"closing bracket missing in '{text}'");
            text = StripEnds(text, 11);
            strand = -1;
        }
        else
        {
            strand = stranded ? 1 : null;
        }

        string? op = new[] { "join", "order", "bond" }.FirstOrDefault(o => text.StartsWith(o + "(", StringComparison.Ordinal));
        if (op is null)
        {
            var single = ParseSimple(text, length, circular, warnings).WithStrand(strand);
            return strand == -1 && single is CompoundLocation c ? new CompoundLocation(Enumerable.Reverse(c.Parts), c.Operator) : single;
        }

        var parts = SplitParts(StripEnds(text, op.Length + 1));
        var locs = new List<SimpleLocation>();
        ISeqLocation? last = null;
        foreach (string part in parts)
        {
            var loc = ParseSimple(part, length, circular, warnings);
            if (loc.Strand == -1)
            {
                if (strand == -1)
                    throw new LocationParserException("double complement in '{text}'?");
            }
            else
            {
                loc = loc.WithStrand(strand);
            }

            locs.AddRange(loc.Parts);
            last = loc;
        }

        if (locs.Count == 1)
            return last!;
        if (strand == -1)
            locs.Reverse();
        return new CompoundLocation(locs, op);
    }

    private static List<string> SplitParts(string text)
    {
        var (shadow, map) = Shadow(text);
        return [.. SplitLocations.Matches(shadow).Select(m => Original(text, map, m.Groups[1]))];
    }

    // Python's \d matches every Unicode decimal digit of any plane, .NET's only the Basic Multilingual Plane: the regular expressions run on a copy of the text
    // in which a supplementary-plane digit is one ASCII digit of the same value (the same width as one Python character), and the matches are mapped back to the original text.
    private static (string Shadow, int[] Map) Shadow(string text)
    {
        var sb = new StringBuilder(text.Length);
        var map = new List<int>(text.Length + 1);
        int i = 0;
        foreach (var rune in text.EnumerateRunes())
        {
            if (rune.IsBmp)
            {
                sb.Append((char)rune.Value);
                map.Add(i);
                i++;
            }
            else if (Rune.IsDigit(rune))
            {
                sb.Append((char)('0' + (int)Rune.GetNumericValue(rune)));
                map.Add(i);
                i += 2;
            }
            else
            {
                sb.Append(rune.ToString());
                map.Add(i);
                map.Add(i + 1);
                i += 2;
            }
        }

        map.Add(i);
        return (sb.ToString(), [.. map]);
    }

    private static string Original(string text, int[] map, Group group) => text[map[group.Index]..map[group.Index + group.Length]];

    private static void Warn(IList<string>? warnings, string message) => warnings?.Add($"{WarningCategory}: {message}");

    private static bool TryInt(string text, out BigInteger value)
    {
        // the speed path of SimpleLocation.fromstring: any ValueError (also the digit limit) just leaves the path
        value = default;
        try
        {
            value = PythonInt.Parse(text);
            return true;
        }
        catch (PythonValueErrorException)
        {
            return false;
        }
    }

    /// <summary><c>text[start:-1]</c> by code points.</summary>
    private static string StripEnds(string text, int start)
    {
        string body = PythonText.Slice(text, start, long.MaxValue);
        int n = PythonText.Length(body);
        return n == 0 ? "" : PythonText.Slice(body, 0, n - 1);
    }

    private static string LastCodePoint(string text)
        => text.Length >= 2 && char.IsLowSurrogate(text[^1]) && char.IsHighSurrogate(text[^2]) ? text[^2..] : text[^1..];
}
