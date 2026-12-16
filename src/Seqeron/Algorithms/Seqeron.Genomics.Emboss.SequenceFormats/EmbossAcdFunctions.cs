// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Globalization;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

/// <summary>
/// The functions of the ACD expressions <c>@(...)</c> (<c>ajacd.c</c>: <c>acdFunResolve</c> and <c>acdExpPlus</c>, <c>acdExpMinus</c>, <c>acdExpStar</c>, <c>acdExpDiv</c>, <c>acdExpNot</c>, <c>acdExpEqual</c>, <c>acdExpNotEqual</c>,
/// <c>acdExpGreater</c>, <c>acdExpLesser</c>, <c>acdExpOr</c>, <c>acdExpAnd</c>, <c>acdExpCond</c>, <c>acdExpOneof</c>, <c>acdExpCase</c>, <c>acdExpFilename</c>, <c>acdExpExists</c>, <c>acdExpValue</c>; B09 WP112r, R15-12t).
/// The text of an expression is tried against the functions in that order, the first whose pattern matches gives the result; a text that matches none is the result itself with the warning
/// "ACD expression invalid @(text)". The patterns are those of the library; an integer pattern <c>[0-9+-]+</c> comes before the float pattern <c>[0-9.+-]+</c>, then the text pattern.
/// </summary>
internal static class EmbossAcdFunctions
{
    private const RegexOptions O = RegexOptions.CultureInvariant;

    private static Regex Bin(string chars, string op) => new("^[ \t]*([" + chars + "]+)[ \t]*" + op + "[ \t]*([" + chars + "]+)[ \t]*$", O);

    private static readonly Regex PlusI = Bin("0-9+-", "[+]"), PlusD = Bin("0-9.+-", "[+]");
    private static readonly Regex MinusI = Bin("0-9+-", "[-]"), MinusD = Bin("0-9.+-", "[-]");
    private static readonly Regex StarI = Bin("0-9+-", "[*]"), StarD = Bin("0-9.+-", "[*]");
    private static readonly Regex DivI = Bin("0-9+-", "[/]"), DivD = Bin("0-9.+-", "[/]");
    private static readonly Regex NotR = new("^[ \t]*(!|[Nn][Oo][Tt])[ \t]*([A-Za-z0-9]+)[ \t]*$", O);
    private static readonly Regex EqI = Bin("0-9+-", "[=][=]"), EqD = Bin("0-9.+-", "[=][=]");
    private static readonly Regex EqT = new("^[ \t]*([^ \t]+)[ \t]*[=][=][ \t]*([^ \t{}]+)[ \t]*$", O);
    private static readonly Regex NeI = Bin("0-9+-", "[!][=]"), NeD = Bin("0-9.+-", "[!][=]");
    private static readonly Regex NeT = new("^[ \t]*([^ \t]+)[ \t]*[!][=][ \t]*([^ \t{}]+)[ \t]*$", O);
    private static readonly Regex GtI = Bin("0-9+-", "[>]"), GtD = Bin("0-9.+-", "[>]");
    private static readonly Regex GtT = new("^[ \t]*([^ \t]+)[ \t]*[>][ \t]*([^ \t]+)[ \t]*$", O);
    private static readonly Regex LtI = Bin("0-9+-", "[<]"), LtD = Bin("0-9.+-", "[<]");
    private static readonly Regex LtT = new("^[ \t]*([^ \t]+)[ \t]*[<][ \t]*([^ \t]+)[ \t]*$", O);
    private static readonly Regex OrI = Bin("0-9+-", "[|]"), OrD = Bin("0-9.+-", "[|]");
    private static readonly Regex OrT = new("^[ \t]*([^ \t]+)[ \t]*[|][ \t]*([^ \t]+)[ \t]*$", O);
    private static readonly Regex AndI = Bin("0-9+-", "[&]"), AndD = Bin("0-9.+-", "[&]");
    private static readonly Regex AndT = new("^[ \t]*([^ \t]+)[ \t]*[&][ \t]*([^ \t]+)[ \t]*$", O);
    private static readonly Regex CondR = new("^[ \t]*([.A-Za-z0-9+-]*)[ \t]*[?][ \t]*([^: \t]+)[ \t]*[:][ \t]*([^: \t]+)[ \t]*$", O);
    private static readonly Regex OneofCase = new("^[ \t]*([A-Za-z0-9+-]+)[ \t]*([!=])[=][ \t]*[{]", O);
    private static readonly Regex OneofList = new("^[ \t]*([^| \t]+)[ \t]*[|}]", O);
    private static readonly Regex CaseCase = new("^[ \t]*([A-Za-z0-9+-]+)[ \t]*[=]", O);
    private static readonly Regex CaseList = new("^[ \t]*([^: \t]+)[ \t]*[:]+[ \t]*([^: \t,]+)[ \t,]*", O);
    private static readonly Regex FilenameR = new("^[ \t]*[Ff][Ii][Ll][Ee]:[ \t]*([^ \t]+)[ \t]*$", O);
    private static readonly Regex ExistsR = new("^[ \t]*[Ii][Ss]:[ \t]*([^ \t]*)[ \t]*$", O);
    private static readonly Regex ValueR = new("^[ \t]*[Vv][Aa][Ll][Uu][Ee]:[ \t]*([^ \t]*)[ \t]*$", O);
    private static readonly Regex TrimEntry = new(":([A-Za-z0-9_-]+)$", O);
    private static readonly Regex TrimFile = new("([A-Za-z0-9_-]+)[.][A-Za-z0-9_-]+$", O);
    private static readonly Regex TrimRest = new("([A-Za-z0-9_-]+)[^A-Za-z0-9_-]*$", O);

    /// <summary><c>acdFunResolve</c>: the value of the expression <paramref name="text"/>; <paramref name="warn"/> gets the library's warning when no function matches; <paramref name="variable"/> is <c>ajNamGetValueS</c> / <c>ajNamGetenvS</c> (null = none).</summary>
    /// <exception cref="InvalidOperationException">An integer division by zero (the reference program stops with SIGFPE).</exception>
    public static string Resolve(string text, Action<string> warn, Func<string, string?> variable)
    {
        foreach (var function in Functions)
        {
            if (function(text, variable) is { } result)
                return result;
        }

        warn($"Warning: ACD expression invalid @({text})");
        return text;
    }

    private static readonly Func<string, Func<string, string?>, string?>[] Functions =
    [
        (s, _) => Plus(s), (s, _) => Minus(s), (s, _) => Star(s), (s, _) => Div(s), (s, _) => Not(s), (s, _) => Equal(s), (s, _) => NotEqual(s),
        (s, _) => Greater(s), (s, _) => Lesser(s), (s, _) => Or(s), (s, _) => And(s), (s, _) => Cond(s), (s, _) => Oneof(s), (s, _) => Case(s),
        (s, _) => Filename(s), (s, _) => Exists(s), Value,
    ];

    // ---- the C conversions -------------------------------------------------------------------------------------------------

    private static int Int(string s) => AcdCommandLine.TryToInt(s, out int v) ? v : 0;             // ajStrToInt: 0 when the text is no integer

    /// <summary><c>ajStrToDouble</c> (<c>strtod</c> of the whole text, 0 when part of it is left or the value is out of range).</summary>
    private static double Double(string s)
    {
        var m = Regex.Match(s, @"^[+-]?([0-9]+[.]?[0-9]*|[.][0-9]+)$", O);
        if (!m.Success)
            return 0.0;
        double d = double.Parse(s, NumberStyles.Float, CultureInfo.InvariantCulture);
        return double.IsInfinity(d) ? 0.0 : d;
    }

    private static string B(bool v) => v ? "Y" : "N";

    /// <summary><c>%f</c> of <c>ajFmtPrintS</c>: six decimals; infinities and NaN as the library prints them (<c>000inf</c>, <c>-000nan</c>).</summary>
    private static string F(double d)
    {
        if (double.IsNaN(d))
            return (double.IsNegative(d) ? "-" : "") + "000nan";
        if (double.IsInfinity(d))
            return (d < 0 ? "-" : "") + "000inf";
        return d.ToString("F6", CultureInfo.InvariantCulture);
    }

    private static bool Bool(string s)
    {
        AcdCommandLine.TryToBool(s, out bool v);
        return v;
    }

    private static int CmpCase(string a, string b)
    {
        int n = Math.Min(a.Length, b.Length);
        for (int i = 0; i < n; i++)
        {
            char x = char.ToUpperInvariant(a[i]), y = char.ToUpperInvariant(b[i]);
            if (x != y)
                return x > y ? 1 : -1;
        }

        return a.Length.CompareTo(b.Length);
    }

    // ---- the functions ------------------------------------------------------------------------------------------------------

    private static string? Plus(string s)
    {
        if (PlusI.Match(s) is { Success: true } mi)
            return (unchecked(Int(mi.Groups[1].Value) + Int(mi.Groups[2].Value))).ToString(CultureInfo.InvariantCulture);
        if (PlusD.Match(s) is { Success: true } md)
            return F(Double(md.Groups[1].Value) + Double(md.Groups[2].Value));
        return null;
    }

    private static string? Minus(string s)
    {
        if (MinusI.Match(s) is { Success: true } mi)
            return (unchecked(Int(mi.Groups[1].Value) - Int(mi.Groups[2].Value))).ToString(CultureInfo.InvariantCulture);
        if (MinusD.Match(s) is { Success: true } md)
            return F(Double(md.Groups[1].Value) - Double(md.Groups[2].Value));
        return null;
    }

    private static string? Star(string s)
    {
        if (StarI.Match(s) is { Success: true } mi)
            return (unchecked(Int(mi.Groups[1].Value) * Int(mi.Groups[2].Value))).ToString(CultureInfo.InvariantCulture);
        if (StarD.Match(s) is { Success: true } md)
            return F(Double(md.Groups[1].Value) * Double(md.Groups[2].Value));
        return null;
    }

    private static string? Div(string s)
    {
        if (DivI.Match(s) is { Success: true } mi)
        {
            int a = Int(mi.Groups[1].Value), b = Int(mi.Groups[2].Value);
            if (b == 0 || (a == int.MinValue && b == -1))
                throw new InvalidOperationException("@(a/b): the integer division of the library (acdExpDiv: ia/ib) by zero (or INT_MIN by -1) stops the reference program with SIGFPE (status 136): the run has no defined result.");
            return (a / b).ToString(CultureInfo.InvariantCulture);
        }

        if (DivD.Match(s) is { Success: true } md)
            return F(Double(md.Groups[1].Value) / Double(md.Groups[2].Value));
        return null;
    }

    private static string? Not(string s) => NotR.Match(s) is { Success: true } m ? B(!(AcdCommandLine.TryToBool(m.Groups[2].Value, out bool v) && v)) : null;

    private static string? Equal(string s)
    {
        if (EqI.Match(s) is { Success: true } mi)
            return B(Int(mi.Groups[1].Value) == Int(mi.Groups[2].Value));
        if (EqD.Match(s) is { Success: true } md)
            return B(Double(md.Groups[1].Value) == Double(md.Groups[2].Value));
        if (EqT.Match(s) is { Success: true } mt)
            return B(CmpCase(mt.Groups[1].Value, mt.Groups[2].Value) == 0);
        return null;
    }

    private static string? NotEqual(string s)
    {
        if (NeI.Match(s) is { Success: true } mi)
            return B(Int(mi.Groups[1].Value) != Int(mi.Groups[2].Value));
        if (NeD.Match(s) is { Success: true } md)
            return B(Double(md.Groups[1].Value) != Double(md.Groups[2].Value));
        if (NeT.Match(s) is { Success: true } mt)
            return B(CmpCase(mt.Groups[1].Value, mt.Groups[2].Value) != 0);
        return null;
    }

    private static string? Greater(string s)
    {
        if (GtI.Match(s) is { Success: true } mi)
            return B(Int(mi.Groups[1].Value) > Int(mi.Groups[2].Value));
        if (GtD.Match(s) is { Success: true } md)
            return B(Double(md.Groups[1].Value) > Double(md.Groups[2].Value));
        if (GtT.Match(s) is { Success: true } mt)
            return B(CmpCase(mt.Groups[2].Value, mt.Groups[1].Value) < 0);
        return null;
    }

    private static string? Lesser(string s)
    {
        if (LtI.Match(s) is { Success: true } mi)
            return B(Int(mi.Groups[1].Value) < Int(mi.Groups[2].Value));
        if (LtD.Match(s) is { Success: true } md)
            return B(Double(md.Groups[1].Value) < Double(md.Groups[2].Value));
        if (LtT.Match(s) is { Success: true } mt)
            return B(CmpCase(mt.Groups[2].Value, mt.Groups[1].Value) > 0);
        return null;
    }

    private static string? Or(string s)
    {
        if (OrI.Match(s) is { Success: true } mi)
            return B(Int(mi.Groups[1].Value) != 0 || Int(mi.Groups[2].Value) != 0);
        if (OrD.Match(s) is { Success: true } md)
            return B(Double(md.Groups[1].Value) != 0 || Double(md.Groups[2].Value) != 0);
        if (OrT.Match(s) is { Success: true } mt)
            return B(Bool(mt.Groups[2].Value) || Bool(mt.Groups[1].Value));
        return null;
    }

    private static string? And(string s)
    {
        if (AndI.Match(s) is { Success: true } mi)
            return B(Int(mi.Groups[1].Value) != 0 && Int(mi.Groups[2].Value) != 0);
        if (AndD.Match(s) is { Success: true } md)
            return B(Double(md.Groups[1].Value) != 0 && Double(md.Groups[2].Value) != 0);
        if (AndT.Match(s) is { Success: true } mt)
            return B(Bool(mt.Groups[2].Value) && Bool(mt.Groups[1].Value));
        return null;
    }

    private static string? Cond(string s)
    {
        var m = CondR.Match(s);
        if (!m.Success)
            return null;
        return Bool(m.Groups[1].Value) ? m.Groups[2].Value : m.Groups[3].Value;
    }

    private static string? Oneof(string s)
    {
        var m = OneofCase.Match(s);
        if (!m.Success)
            return null;
        string testvar = m.Groups[1].Value, notvar = m.Groups[2].Value;
        string rest = s[(m.Index + m.Length)..];
        // ajRegPost: false when the match ends at offset 0 (never here)
        while (OneofList.Match(rest) is { Success: true } item)
        {
            if (item.Groups[1].Value == testvar)
                return notvar[0] == '=' ? "Y" : "N";
            rest = rest[(item.Index + item.Length)..];
        }

        return notvar[0] == '=' ? "N" : "Y";
    }

    private static string? Case(string s)
    {
        var m = CaseCase.Match(s);
        if (!m.Success)
            return null;
        string testvar = m.Groups[1].Value;
        string rest = s[(m.Index + m.Length)..];
        string elsevar = "", result = "";
        int found = 0;
        while (CaseList.Match(rest) is { Success: true } item)
        {
            string label = item.Groups[1].Value;
            if (label == "else")
                elsevar = item.Groups[2].Value;
            if (label == testvar)
                return item.Groups[2].Value;
            if (testvar.StartsWith(label, StringComparison.Ordinal))
            {
                found++;
                result = item.Groups[2].Value;
            }

            rest = rest[(item.Index + item.Length)..];
        }

        return found > 0 ? result : elsevar;
    }

    private static string? Filename(string s)
    {
        var m = FilenameR.Match(s);
        if (!m.Success)
            return null;
        return TrimAll(m.Groups[1].Value).ToLowerInvariant();
    }

    /// <summary><c>ajFilenameTrimAll</c>: the entry name after a colon, else the name in front of the last extension, else the last word, else empty.</summary>
    internal static string TrimAll(string name)
    {
        if (TrimEntry.Match(name) is { Success: true } e)
            return e.Groups[1].Value;
        if (TrimFile.Match(name) is { Success: true } f)
            return f.Groups[1].Value;
        if (TrimRest.Match(name) is { Success: true } r)
            return r.Groups[1].Value;
        return "";
    }

    private static string? Exists(string s)
    {
        var m = ExistsR.Match(s);
        return m.Success ? B(m.Groups[1].Value.Length > 0) : null;
    }

    private static string? Value(string s, Func<string, string?> variable)
    {
        var m = ValueR.Match(s);
        return m.Success ? variable(m.Groups[1].Value) ?? "" : null;
    }
}
