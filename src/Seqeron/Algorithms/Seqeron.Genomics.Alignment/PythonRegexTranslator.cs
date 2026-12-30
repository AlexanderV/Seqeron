using System.Globalization;
using System.Text;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// Translates a CPython 3.12 <c>re</c> <c>str</c> pattern into a .NET pattern that matches the same way on ASCII text (F4053; used by cutadapt's
/// <c>--length-tag</c>, whose names are ASCII). The parser follows <c>Lib/re/_parser.py</c>: it rejects what <c>re.compile</c> rejects, with
/// <see cref="ArgumentException"/>, and translates the constructs the two dialects read differently: <c>{,n}</c> and literal braces, possessive
/// quantifiers, character sets (no .NET set subtraction or <c>\p</c>), <c>\s</c> (Python's also holds U+001C-U+001F unless the ASCII flag is on),
/// <c>\Z</c>, octal / hexadecimal / <c>\U</c> / <c>\N{name}</c> escapes (<see cref="PythonUnicodeNames"/>), verbose mode, group numbering (every capturing group <c>n</c> becomes the named group
/// <c>g{n}</c>), conditionals and look-behinds (fixed width, matched left to right as in Python).
/// </summary>
internal sealed class PythonRegexTranslator
{
    private const long MaxWidth = long.MaxValue / 4;
    private const string SpecialChars = ".\\[{()*+?^$|";

    private readonly string _source;
    private readonly List<(long Lo, long Hi)?> _groupWidths = new() { null };
    private readonly Dictionary<string, int> _groupNames = new(StringComparer.Ordinal);
    private int _position;
    private int? _lookBehindGroups;
    private int _largestConditionGroup;

    private PythonRegexTranslator(string source) => _source = source;

    /// <summary>The .NET pattern, the number of capturing groups and the group number of every named group.</summary>
    internal static (string Pattern, int GroupCount, IReadOnlyDictionary<string, int> Names) Translate(string pattern)
    {
        var parser = new PythonRegexTranslator(pattern);
        var result = parser.ParseAlternation(verbose: false, ascii: false, depth: 0);
        if (parser._position < pattern.Length) throw Error("unbalanced parenthesis");
        if (parser._largestConditionGroup >= parser._groupWidths.Count) throw Error($"invalid group reference {parser._largestConditionGroup}");
        return (result.Text, parser._groupWidths.Count - 1, parser._groupNames);
    }

    /// <summary>
    /// CPython <c>Pattern.sub</c> over <paramref name="input"/> for a translated pattern. Its iteration differs from <see cref="Regex.Replace(string, MatchEvaluator)"/>
    /// after an empty match: CPython searches the same position again for a non-empty match, .NET moves on. <paramref name="nonEmptyHere"/> is
    /// <see cref="NonEmptyAt"/> of the same pattern.
    /// </summary>
    internal static string Sub(Regex regex, Regex nonEmptyHere, string input, MatchEvaluator replacement)
    {
        var result = new StringBuilder();
        int position = 0, copied = 0;
        bool mustAdvance = false;
        while (position <= input.Length)
        {
            Match match;
            if (!mustAdvance) match = regex.Match(input, position);
            else
            {
                match = nonEmptyHere.Match(input, position);
                if (!match.Success)
                {
                    if (position == input.Length) break;
                    match = regex.Match(input, position + 1);
                }
            }

            if (!match.Success) break;
            result.Append(input, copied, match.Index - copied).Append(replacement(match));
            position = copied = match.Index + match.Length;
            mustAdvance = match.Length == 0;
        }

        return result.Append(input, copied, input.Length - copied).ToString();
    }

    /// <summary>The pattern that matches only non-empty text starting at the search position.</summary>
    internal static string NonEmptyAt(string translated) => $@"\G(?:{translated})(?!\G)";

    private static ArgumentException Error(string message) => new($"Invalid Python regular expression: {message}.");

    private enum Kind { Atom, Anchor, Repeat }

    private readonly record struct Node(string Text, long Lo, long Hi, Kind Kind);

    private bool AtEnd => _position >= _source.Length;

    private bool Match(char c)
    {
        if (AtEnd || _source[_position] != c) return false;
        _position++;
        return true;
    }

    private char Get(string what) => AtEnd ? throw Error(what) : _source[_position++];

    private string GetUntil(char terminator, string what)
    {
        int end = _source.IndexOf(terminator, _position);
        if (end < 0) throw Error($"missing {terminator}, unterminated {what}");
        if (end == _position) throw Error($"missing {what}");
        string result = _source[_position..end];
        _position = end + 1;
        return result;
    }

    private static long Add(long a, long b) => Math.Min(MaxWidth, a + b);

    private static long Multiply(long a, long b)
    {
        if (a == 0 || b == 0) return 0;
        return a > MaxWidth / b ? MaxWidth : a * b;
    }

    private Node ParseAlternation(bool verbose, bool ascii, int depth)
    {
        var branches = new List<Node>();
        do branches.Add(ParseSequence(verbose, ascii, depth));
        while (Match('|'));
        if (branches.Count == 1) return branches[0];
        return new Node(string.Join('|', branches.Select(b => b.Text)), branches.Min(b => b.Lo), branches.Max(b => b.Hi), Kind.Atom);
    }

    private Node ParseSequence(bool verbose, bool ascii, int depth)
    {
        var nodes = new List<Node>();
        while (!AtEnd && _source[_position] is not ('|' or ')'))
        {
            char c = _source[_position++];
            if (verbose)
            {
                if (c is ' ' or '\t' or '\n' or '\r' or '\v' or '\f') continue;
                if (c == '#')
                {
                    int newline = _source.IndexOf('\n', _position);
                    _position = newline < 0 ? _source.Length : newline + 1;
                    continue;
                }
            }

            if (c == '\\') nodes.Add(ParseEscape(ascii));
            else if (!SpecialChars.Contains(c)) nodes.Add(Literal(c));
            else if (c == '[') nodes.Add(ParseSet(ascii));
            else if (c == '.') nodes.Add(new Node(".", 1, 1, Kind.Atom));
            else if (c == '^') nodes.Add(new Node("^", 0, 0, Kind.Anchor));
            else if (c == '$') nodes.Add(new Node("$", 0, 0, Kind.Anchor));
            else if (c == '(') { if (ParseGroup(verbose, ascii, depth) is { } group) nodes.Add(group); }
            else if (!ParseRepeat(c, nodes)) nodes.Add(Literal(c));
        }

        return new Node(string.Concat(nodes.Select(n => n.Text)), nodes.Aggregate(0L, (w, n) => Add(w, n.Lo)), nodes.Aggregate(0L, (w, n) => Add(w, n.Hi)), Kind.Atom);
    }

    // Applies *, +, ?, {m,n} to the last node; false = the brace is a literal.
    private bool ParseRepeat(char c, List<Node> nodes)
    {
        long min = 0;
        long max = -1; // -1 = no upper bound
        if (c == '?') max = 1;
        else if (c == '+') min = 1;
        else if (c == '{')
        {
            int here = _position;
            if (!AtEnd && _source[_position] == '}') return false;
            string lo = Digits();
            string hi = Match(',') ? Digits() : lo;
            if (!Match('}'))
            {
                _position = here;
                return false;
            }

            if (lo.Length > 0) min = RepeatCount(lo);
            if (hi.Length > 0)
            {
                max = RepeatCount(hi);
                if (max < min) throw Error("min repeat greater than max repeat");
            }
        }

        if (nodes.Count == 0 || nodes[^1].Kind == Kind.Anchor) throw Error("nothing to repeat");
        var item = nodes[^1];
        if (item.Kind == Kind.Repeat) throw Error("multiple repeat");
        string text = $"(?:{item.Text}){Quantifier(min, max)}";
        if (Match('?')) text += "?";
        else if (Match('+')) text = $"(?>{text})";
        long high = max >= 0 ? Multiply(item.Hi, max) : Multiply(item.Hi, MaxWidth);
        nodes[^1] = new Node(text, Multiply(item.Lo, min), high, Kind.Repeat);
        return true;
    }

    private static string Quantifier(long min, long max)
    {
        static string Clamp(long n) => Math.Min(n, int.MaxValue).ToString(CultureInfo.InvariantCulture);
        if (max < 0)
        {
            if (min == 0) return "*";
            return min == 1 ? "+" : $"{{{Clamp(min)},}}";
        }

        return min == 0 && max == 1 ? "?" : $"{{{Clamp(min)},{Clamp(max)}}}";
    }

    private string Digits()
    {
        int start = _position;
        while (!AtEnd && char.IsAsciiDigit(_source[_position])) _position++;
        return _source[start.._position];
    }

    private static long RepeatCount(string digits)
        => long.TryParse(digits, NumberStyles.None, CultureInfo.InvariantCulture, out long n) && n < uint.MaxValue ? n : throw Error("the repetition number is too large");

    // A character as a .NET pattern element, valid inside and outside a set.
    private static string Escaped(int code) => char.IsAsciiLetterOrDigit((char)code) ? ((char)code).ToString() : $"\\u{code:x4}";

    private static Node Literal(int code)
    {
        // A character outside the BMP never occurs in the ASCII text the pattern is applied to.
        return new Node(code > 0xFFFF ? "(?!)" : Escaped(code), 1, 1, Kind.Atom);
    }

    private static string Space(bool ascii) => ascii ? @"\t\n\r\f\v " : @"\s\u001c-\u001f";

    private Node ParseEscape(bool ascii)
    {
        char c = Get("bad escape (end of pattern)");
        switch (c)
        {
            case 'A': return new Node(@"\A", 0, 0, Kind.Anchor);
            case 'Z': return new Node(@"\z", 0, 0, Kind.Anchor);
            case 'b': return new Node(@"\b", 0, 0, Kind.Anchor);
            case 'B': return new Node(@"\B", 0, 0, Kind.Anchor);
            case 'd' or 'D' or 'w' or 'W': return new Node($"\\{c}", 1, 1, Kind.Atom);
            case 's': return new Node($"[{Space(ascii)}]", 1, 1, Kind.Atom);
            case 'S': return new Node($"[^{Space(ascii)}]", 1, 1, Kind.Atom);
        }

        if (c == '0') return Literal(Octal(0, 2));
        if (char.IsAsciiDigit(c))
        {
            string digits = c.ToString();
            if (!AtEnd && char.IsAsciiDigit(_source[_position]))
            {
                digits += _source[_position++];
                if (IsOctal(digits[0]) && IsOctal(digits[1]) && !AtEnd && IsOctal(_source[_position]))
                    return Literal(CheckedOctal(Convert.ToInt32(digits + _source[_position++], 8)));
            }

            int number = int.Parse(digits, CultureInfo.InvariantCulture);
            if (number >= _groupWidths.Count) throw Error($"invalid group reference {number}");
            return GroupReference(number);
        }

        return Literal(CharacterEscape(c));
    }

    private Node GroupReference(int number)
    {
        if (_groupWidths[number] is not { } width) throw Error("cannot refer to an open group");
        CheckLookBehindGroup(number);
        return new Node($"\\k<g{number}>", width.Lo, width.Hi, Kind.Atom);
    }

    private void CheckLookBehindGroup(int number)
    {
        if (_lookBehindGroups is not { } first) return;
        if (number >= _groupWidths.Count || _groupWidths[number] is null) throw Error("cannot refer to an open group");
        if (number >= first) throw Error("cannot refer to group defined in the same lookbehind subpattern");
    }

    private static bool IsOctal(char c) => c is >= '0' and <= '7';

    private static int CheckedOctal(int value) => value <= 0xFF ? value : throw Error("octal escape value outside of range 0-0o377");

    private int Octal(int value, int more)
    {
        for (int i = 0; i < more && !AtEnd && IsOctal(_source[_position]); i++) value = value * 8 + (_source[_position++] - '0');
        return value;
    }

    // The escapes shared by sets and the pattern: \a \f \n \r \t \v \\ \x \u \U \N{name} and escaped punctuation.
    private int CharacterEscape(char c)
    {
        int length = c switch { 'x' => 2, 'u' => 4, 'U' => 8, _ => 0 };
        if (length > 0)
        {
            int start = _position;
            while (_position < start + length && !AtEnd && char.IsAsciiHexDigit(_source[_position])) _position++;
            if (_position != start + length) throw Error($"incomplete escape \\{c}{_source[start.._position]}");
            long value = long.Parse(_source[start.._position], NumberStyles.HexNumber, CultureInfo.InvariantCulture);
            return value <= 0x10FFFF ? (int)value : throw Error($"bad escape \\{c}");
        }

        if (c == 'N')
        {
            if (!Match('{')) throw Error("missing {");
            string name = GetUntil('}', "character name");
            int code = PythonUnicodeNames.Lookup(name);
            return code >= 0 ? code : throw Error($"undefined character name '{name}'");
        }

        int escape = "abfnrtv\\".IndexOf(c);
        if (escape >= 0) return "\a\b\f\n\r\t\v\\"[escape];
        if (char.IsAsciiLetterOrDigit(c)) throw Error($"bad escape \\{c}");
        return c;
    }

    // One member of a set: a character (Code >= 0) or a category (.NET set text).
    private (int Code, string? Category) SetMember(char c, bool ascii)
    {
        if (c != '\\') return (c, null);
        char e = Get("bad escape (end of pattern)");
        switch (e)
        {
            case 'd' or 'D' or 'w' or 'W': return (-1, $"\\{e}");
            case 's': return (-1, Space(ascii));
            case 'S': return (-1, "S");
        }

        if (IsOctal(e)) return (CheckedOctal(Octal(e - '0', 2)), null);
        if (char.IsAsciiDigit(e)) throw Error($"bad escape \\{e}");
        return (CharacterEscape(e), null);
    }

    private Node ParseSet(bool ascii)
    {
        var members = new StringBuilder();
        bool nonSpace = false;
        bool negate = Match('^');
        bool any = false;
        void Add((int Code, string? Category) m)
        {
            any = true;
            if (m.Category == "S") nonSpace = true;
            else if (m.Category is not null) members.Append(m.Category);
            else if (m.Code <= 0xFFFF) members.Append(Escaped(m.Code));
        }

        while (true)
        {
            char c = Get("unterminated character set");
            if (c == ']' && any) break;
            var first = SetMember(c, ascii);
            if (!Match('-'))
            {
                Add(first);
                continue;
            }

            char d = Get("unterminated character set");
            if (d == ']')
            {
                Add(first);
                Add(('-', null));
                break;
            }

            var second = SetMember(d, ascii);
            if (first.Category is not null || second.Category is not null || second.Code < first.Code) throw Error("bad character range");
            any = true;
            if (first.Code <= 0xFFFF) members.Append(Escaped(first.Code)).Append('-').Append(Escaped(Math.Min(second.Code, 0xFFFF)));
        }

        return new Node(SetText(members.ToString(), negate, nonSpace, ascii), 1, 1, Kind.Atom);
    }

    private static string SetText(string members, bool negate, bool nonSpace, bool ascii)
    {
        if (!nonSpace)
        {
            if (members.Length > 0) return negate ? $"[^{members}]" : $"[{members}]";
            return negate ? @"[\s\S]" : "(?!)";
        }

        // \S cannot be a member of a .NET set next to the Python meaning of \s: an alternation instead.
        string other = $"[^{Space(ascii)}]";
        string union = members.Length > 0 ? $"(?:[{members}]|{other})" : other;
        return negate ? $"(?:(?!{union})[\\s\\S])" : union;
    }

    // A construct that starts with '('; null = it adds nothing (comment).
    private Node? ParseGroup(bool verbose, bool ascii, int depth)
    {
        if (depth > 200) throw Error("the pattern is nested too deeply");
        string? name = null;
        bool capture = true;
        string open = "(?:";
        bool subVerbose = verbose;
        bool subAscii = ascii;
        if (Match('?'))
        {
            char c = Get("unexpected end of pattern");
            if (c == 'P')
            {
                if (Match('<'))
                {
                    name = GetUntil('>', "group name");
                    CheckGroupName(name);
                }
                else if (Match('='))
                {
                    string reference = GetUntil(')', "group name");
                    CheckGroupName(reference);
                    return _groupNames.TryGetValue(reference, out int number) ? GroupReference(number) : throw Error($"unknown group name '{reference}'");
                }
                else
                {
                    throw Error($"unknown extension ?P{Get("unexpected end of pattern")}");
                }
            }
            else if (c == ':') capture = false;
            else if (c == '#')
            {
                SkipComment();
                return null;
            }
            else if (c is '=' or '!' or '<') return ParseLookAround(c, verbose, ascii, depth);
            else if (c == '(') return ParseConditional(verbose, ascii, depth);
            else if (c == '>') { capture = false; open = "(?>"; }
            else if (c == '-' || "imsxaLut".Contains(c))
            {
                (open, subVerbose, subAscii) = ParseFlags(c, verbose, ascii);
                capture = false;
            }
            else throw Error($"unknown extension ?{c}");
        }

        int group = 0;
        if (capture)
        {
            group = _groupWidths.Count;
            _groupWidths.Add(null);
            if (name is not null && !_groupNames.TryAdd(name, group)) throw Error($"redefinition of group name '{name}'");
            open = $"(?<g{group}>";
        }

        var body = ParseAlternation(subVerbose, subAscii, depth + 1);
        if (!Match(')')) throw Error("missing ), unterminated subpattern");
        if (capture) _groupWidths[group] = (body.Lo, body.Hi);
        return new Node($"{open}{body.Text})", body.Lo, body.Hi, Kind.Atom);
    }

    private void SkipComment()
    {
        int end = _source.IndexOf(')', _position);
        _position = end >= 0 ? end + 1 : throw Error("missing ), unterminated comment");
    }

    private static void CheckGroupName(string name)
    {
        // str.isidentifier
        bool Start(char c) => char.IsLetter(c) || c == '_' || char.GetUnicodeCategory(c) == UnicodeCategory.LetterNumber;
        bool Part(char c) => Start(c) || char.GetUnicodeCategory(c) is UnicodeCategory.DecimalDigitNumber or UnicodeCategory.NonSpacingMark
            or UnicodeCategory.SpacingCombiningMark or UnicodeCategory.ConnectorPunctuation;
        if (name.Length == 0 || !Start(name[0]) || !name.All(Part)) throw Error($"bad character in group name '{name}'");
    }

    private Node ParseLookAround(char c, bool verbose, bool ascii, int depth)
    {
        bool behind = c == '<';
        if (behind)
        {
            c = Get("unexpected end of pattern");
            if (c is not ('=' or '!')) throw Error($"unknown extension ?<{c}");
        }

        int? outer = _lookBehindGroups;
        if (behind) _lookBehindGroups ??= _groupWidths.Count;
        var body = ParseAlternation(verbose, ascii, depth + 1);
        if (behind) _lookBehindGroups = outer;
        if (!Match(')')) throw Error("missing ), unterminated subpattern");
        if (!behind) return new Node($"(?{c}{body.Text})", 0, 0, Kind.Atom);
        if (body.Lo != body.Hi || body.Lo > int.MaxValue) throw Error("look-behind requires fixed-width pattern");
        // .NET reads a look-behind right to left; stepping back first and matching forward keeps Python's captures and back-references.
        return new Node($"(?<{c}(?=(?:{body.Text}))[\\s\\S]{{{body.Lo}}})", 0, 0, Kind.Atom);
    }

    private Node ParseConditional(bool verbose, bool ascii, int depth)
    {
        string condition = GetUntil(')', "group name");
        int group;
        if (condition.All(char.IsAsciiDigit))
        {
            if (!int.TryParse(condition, NumberStyles.None, CultureInfo.InvariantCulture, out group)) throw Error($"invalid group reference {condition}");
            if (group == 0) throw Error("bad group number");
            _largestConditionGroup = Math.Max(_largestConditionGroup, group);
        }
        else
        {
            CheckGroupName(condition);
            if (!_groupNames.TryGetValue(condition, out group)) throw Error($"unknown group name '{condition}'");
        }

        CheckLookBehindGroup(group);
        var yes = ParseSequence(verbose, ascii, depth + 1);
        Node? no = null;
        if (Match('|'))
        {
            no = ParseSequence(verbose, ascii, depth + 1);
            if (!AtEnd && _source[_position] == '|') throw Error("conditional backref with more than two branches");
        }

        if (!Match(')')) throw Error("missing ), unterminated subpattern");
        long lo = no is { } a ? Math.Min(yes.Lo, a.Lo) : 0;
        long hi = no is { } b ? Math.Max(yes.Hi, b.Hi) : yes.Hi;
        // A forward reference to a group that is defined later is only unmatched; .NET reads (?(name)) as a group test when the group exists in the pattern.
        return new Node($"(?(g{group})(?:{yes.Text})|(?:{no?.Text}))", lo, hi, Kind.Atom);
    }

    // _parse_flags: (?aiLmsux-imsx:...). Global flags are an error here because they are never at the start of the expression (\b precedes the tag).
    private (string Open, bool Verbose, bool Ascii) ParseFlags(char c, bool verbose, bool ascii)
    {
        const string Known = "imsxaLut";
        var add = new HashSet<char>();
        var remove = new HashSet<char>();
        if (c != '-')
        {
            while (true)
            {
                if (c == 'L') throw Error("bad inline flags: cannot use 'L' flag with a str pattern");
                add.Add(c);
                if (c is 'a' or 'u' && add.Contains('a') && add.Contains('u')) throw Error("bad inline flags: flags 'a', 'u' and 'L' are incompatible");
                c = Get("missing -, : or )");
                if (c is ')' or '-' or ':') break;
                if (!Known.Contains(c)) throw Error(char.IsLetter(c) ? "unknown flag" : "missing -, : or )");
            }
        }

        if (c == ')') throw Error("global flags not at the start of the expression");
        if (add.Contains('t')) throw Error("bad inline flags: cannot turn on global flag");
        if (c == '-')
        {
            c = Get("missing flag");
            if (!Known.Contains(c)) throw Error(char.IsLetter(c) ? "unknown flag" : "missing flag");
            while (true)
            {
                if (c is 'a' or 'u' or 'L') throw Error("bad inline flags: cannot turn off flags 'a', 'u' and 'L'");
                remove.Add(c);
                c = Get("missing :");
                if (c == ':') break;
                if (!Known.Contains(c)) throw Error(char.IsLetter(c) ? "unknown flag" : "missing :");
            }
        }

        if (remove.Contains('t')) throw Error("bad inline flags: cannot turn off global flag");
        if (add.Overlaps(remove)) throw Error("bad inline flags: flag turned on and off");
        string Options(HashSet<char> set) => string.Concat("ims".Where(set.Contains));
        string on = Options(add), off = Options(remove);
        string open = "(?" + on + (off.Length > 0 ? "-" + off : "") + ":";
        return (open, (verbose || add.Contains('x')) && !remove.Contains('x'), add.Contains('a') || (ascii && !add.Contains('u')));
    }
}
