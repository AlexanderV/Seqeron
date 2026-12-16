// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Globalization;
using System.Text;
using System.Text.RegularExpressions;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

/// <summary>
/// The text of <c>-help</c> (<c>acdHelp</c>, <c>acdHelpAppend</c>, <c>acdHelpAssoc</c>, <c>acdHelpText</c>, <c>acdHelpExpect*</c>, <c>acdHelpValid*</c>, <c>acdHelpShow</c> of <c>ajacd.c</c>; B09 WP112u, F478) made from the
/// ACD file of the program (<see cref="AcdFile"/>): the prose of the lines (help, information, prompt, documentation) is the text of the ACD file of the run, it is never part of the port (owner decision O-15).
/// </summary>
internal static partial class EmbossAcdHelp
{
    private const int SectionWidth = 45, SectionMargin = 34;

    /// <summary>The graph devices of the installation of the reference (<c>ajGraphicsListDevices</c>, the Debian build with X11 and PNG).</summary>
    private const string GraphDevices = "ps, hpgl, hp7470, hp7580, meta, cps, x11, tek, tekt, none, data, xterm, png, gif, pdf, svg";

    private static readonly (string Name, bool Gaps, char Kind)[] SeqTypes =
    [
        ("any", false, 'A'), ("gapany", true, 'A'), ("dna", false, 'N'), ("puredna", false, 'N'), ("gapdna", true, 'N'), ("gapdnaphylo", true, 'N'), ("rna", false, 'N'), ("purerna", false, 'N'), ("gaprna", true, 'N'),
        ("gaprnaphylo", true, 'N'), ("nucleotide", false, 'N'), ("purenucleotide", false, 'N'), ("gapnucleotide", true, 'N'), ("gapnucleotidephylo", true, 'N'), ("gapnucleotidesimple", true, 'N'), ("protein", false, 'P'),
        ("pureprotein", false, 'P'), ("stopprotein", false, 'P'), ("gapprotein", true, 'P'), ("gapstopprotein", true, 'P'), ("gapproteinphylo", true, 'P'), ("proteinstandard", false, 'P'), ("stopproteinstandard", false, 'P'),
        ("gapproteinstandard", true, 'P'), ("gapproteinsimple", true, 'P'),
    ];

    [GeneratedRegex(@"^(.*)\$\(([a-zA-Z0-9_.]+)\)")]
    private static partial Regex VarName();

    [GeneratedRegex(@"^(.*)@\(([^()]+)\)")]
    private static partial Regex Function();

    /// <summary>The coded prompts and help texts of <c>codes.english</c> (<c>acdCodeInit</c>): the code in lower case and its text.</summary>
    internal static Dictionary<string, string> ReadCodes(string text)
    {
        var joined = new StringBuilder();
        foreach (string raw in text.Split('\n'))
        {
            string line = raw.TrimEnd('\r');
            int hash = line.IndexOf('#', StringComparison.Ordinal);
            if (hash >= 0)
                line = line[..hash];
            if (line.Trim(' ', '\t').Length > 0)
                joined.Append(line).Append(' ');
        }

        var table = new Dictionary<string, string>(StringComparer.OrdinalIgnoreCase);
        string rest = joined.ToString();
        var entry = CodeEntry().Match(rest);
        while (entry.Success && entry.Index == 0)
        {
            table[entry.Groups[1].Value.ToLowerInvariant()] = entry.Groups[2].Value;
            rest = rest[(entry.Index + entry.Length)..];
            entry = CodeEntry().Match(rest);
        }

        return table;
    }

    [GeneratedRegex("^ *([^ ]+) +\"([^\"]*)\"")]
    private static partial Regex CodeEntry();

    /// <summary><c>ajStrRemoveWhiteSpaces</c>: tabs become blanks, the blanks at the start and one line end at the end go, runs of blanks become one.</summary>
    internal static string RemoveWhiteSpaces(string s)
    {
        s = s.Replace('\t', ' ').TrimStart(' ');
        if (s.EndsWith('\n'))
            s = s[..^1];
        s = s.TrimEnd(' ');
        var sb = new StringBuilder();
        for (int i = 0; i < s.Length; i++)
        {
            if (s[i] == ' ' && sb.Length > 0 && sb[^1] == ' ')
                continue;
            sb.Append(s[i]);
        }

        return sb.ToString();
    }

    private static bool IsSpace(char c) => c is ' ' or '\t' or '\n' or '\v' or '\f' or '\r';

    /// <summary><c>acdTextFormat</c>: the characters <c> \ </c> are a line break.</summary>
    internal static string TextFormat(string s) => s.Replace(" \\ ", "\n", StringComparison.Ordinal);

    /// <summary><c>ajStrFmtWrapLeft</c>: the text broken at blanks so that a line is at most <paramref name="width"/> long, behind <paramref name="margin"/> blanks.</summary>
    internal static string WrapLeft(string text, int width, int margin, int indent)
    {
        var sb = new StringBuilder(new string(' ', margin));
        int i = 0, isp = 0, leftMargin = margin, maxWidth = width + indent;
        foreach (char ch in text)
        {
            if (ch == '\n')
            {
                sb.Append('\n').Append(' ', leftMargin);
                i = indent;
                isp = 0;
                leftMargin = margin + indent;
                continue;
            }

            if (ch is ' ' or '\t')
                isp = sb.Length;
            if (++i >= maxWidth)
            {
                if (isp > 0)
                {
                    if (isp == sb.Length)
                        sb.Append('\n');
                    else
                        sb[isp] = '\n';
                    leftMargin = margin + indent;
                }
                else
                {
                    sb.Append(ch);
                    continue;
                }

                for (int j = 0; j < leftMargin; j++)
                {
                    isp++;
                    sb.Insert(isp, ' ');
                }

                i = sb.Length - isp + indent;
                isp = 0;
                if (!IsSpace(ch))
                    sb.Append(ch);
            }
            else
            {
                sb.Append(ch);
            }
        }

        return sb.ToString();
    }

    /// <summary><c>ajStrFmtTitle</c>: lower case with the first letter in upper case.</summary>
    internal static string Title(string s)
    {
        var c = s.ToLowerInvariant().ToCharArray();
        for (int i = 0; i < c.Length; i++)
        {
            if (c[i] is >= 'a' and <= 'z')
            {
                c[i] = char.ToUpperInvariant(c[i]);
                break;
            }
        }

        return new string(c);
    }

    private static bool Unresolved(string text) => VarName().IsMatch(text) || Function().IsMatch(text);

    private static NotSupportedException Expression(AcdNode node, string attribute) =>
        new($"-help: the attribute '{attribute}' of '{node.Name}' is an expression ($(...) or @(...)); its value is the row R15-12t2 of the review (B09 WP112u).");

    /// <summary>The documentation line of the application (<c>acdSetAppl</c>: wrapped at 75, with its line end) that a run without <c>-auto</c> prints first; empty when the application has none.</summary>
    internal static string DocumentationLine(AcdFile file)
    {
        string doc = file.Application.AttrValueStr("documentation", "");
        if (doc.Length == 0)
            return "";
        if (Unresolved(doc))
            throw new NotSupportedException("The documentation of the application is an expression ($(...) or @(...)); its value is the row R15-12t2 of the review (B09 WP112u).");
        return EmbossStrFmt.Wrap(doc, 75) + "\n";
    }

    /// <summary>
    /// <c>acdHelp</c>: the text the program writes to the error stream for <c>-help</c>. <paramref name="file"/> holds the defaults as the command line left them (<c>acdDef</c>); <paramref name="codes"/> is the text of
    /// <c>codes.english</c> (null = the run has none: a help text that needs a code is the O-15 case).
    /// </summary>
    internal static string Render(AcdFile file, string? codes, bool auto, bool verbose)
    {
        Dictionary<string, string>? codeTable = null;
        Dictionary<string, string> Codes()
        {
            if (codeTable is not null)
                return codeTable;
            if (codes is null)
                throw new NotSupportedException("-help: the help text of an item without help text of its own is a coded text of the file acd/codes.english, which is third-party prose that is not part of the port (owner decision O-15); the files of the run must hold it.");
            return codeTable = ReadCodes(codes);
        }

        var req = new StringBuilder();
        var opt = new StringBuilder();
        var adv = new StringBuilder();
        var ass = new StringBuilder();
        var gen = new StringBuilder();
        bool flagReq = false, flagOpt = false;
        string applDoc = "", applVersion = "";
        for (int index = 0; index < file.List.Count; index++)
        {
            var pa = file.List[index];
            if (pa.IsStype)
                continue;
            char flag = ' ';
            string helpType = "ADV";
            if (pa.Level == AcdLevel.Appl)
                helpType = "APP";
            else if (!pa.IsQtype)
                continue;
            var def = pa.DefStr;
            if (def is not null && def[AcdNode.DefAdditional].Length > 0)
            {
                bool b;
                if (!Unresolved(def[AcdNode.DefAdditional]))
                {
                    if (!AcdFile.ToBool(def[AcdNode.DefAdditional], out b))
                        throw FileError(file, pa, "Bad additional flag " + def[AcdNode.DefAdditional]);
                }
                else
                {
                    b = true;
                    flag = '*';
                    flagOpt = true;
                }

                if (b)
                    helpType = "OPT";
            }

            if (def is not null && def[AcdNode.DefStandard].Length > 0)
            {
                bool b;
                if (!Unresolved(def[AcdNode.DefStandard]))
                {
                    if (!AcdFile.ToBool(def[AcdNode.DefStandard], out b))
                        throw FileError(file, pa, "Bad standard flag " + def[AcdNode.DefStandard]);
                }
                else
                {
                    b = true;
                    flag = '*';
                    flagReq = true;
                }

                if (b)
                    helpType = "REQ";
            }

            if (pa.Assoc)
                helpType = "ASS";
            switch (helpType)
            {
                case "APP":
                    applDoc = pa.AttrValueStr("documentation", "");
                    applVersion = pa.AttrValueStr("versionnumber", "");
                    break;
                case "REQ":
                    Append(pa, req, flag, file.Program, Codes);
                    break;
                case "OPT":
                    Append(pa, opt, flag, file.Program, Codes);
                    break;
                case "ADV":
                    Append(pa, adv, flag, file.Program, Codes);
                    break;
            }

            if (pa.AssocQuals is not null)
            {
                if (helpType == "APP")
                    HelpAssoc(pa, gen, verbose ? null : "help");
                else if (verbose)
                    HelpAssoc(pa, ass, null);
            }
        }

        var sb = new StringBuilder();
        if (!auto && applDoc.Length > 0)
        {
            if (Unresolved(applDoc))
                throw new NotSupportedException("-help: the documentation of the application is an expression ($(...) or @(...)); its value is the row R15-12t2 of the review (B09 WP112u).");
            sb.Append(EmbossStrFmt.Wrap(applDoc, 75)).Append('\n');
        }

        string version = "EMBOSS:6.6.0";
        if (version.Length < 14)
            version += ".0";
        if (applVersion.Length > 0)
            version += " " + file.Program + ":" + applVersion;
        sb.Append("Version: ").Append(version).Append("\n\n");
        Show(sb, req, flagReq ? "Standard (Mandatory) qualifiers (* if not always prompted)" : "Standard (Mandatory) qualifiers");
        Show(sb, opt, flagOpt ? "Additional (Optional) qualifiers (* if not always prompted)" : "Additional (Optional) qualifiers");
        Show(sb, adv, "Advanced (Unprompted) qualifiers");
        if (verbose)
            Show(sb, ass, "Associated qualifiers");
        Show(sb, gen, "General qualifiers");
        return sb.ToString();
    }

    private static EmbossAcdFileException FileError(AcdFile file, AcdNode node, string message) =>
        new([$"Error: File {file.FileName} line {node.LineNum}: {message}"]);

    private static void Show(StringBuilder sb, StringBuilder block, string title)
    {
        if (block.Length == 0)
            sb.Append("   ").Append(title).Append(": (none)\n");
        else
            sb.Append("   ").Append(title).Append(":\n").Append(block).Append('\n');
    }

    /// <summary><c>acdHelpAssoc</c>: the lines of the associated qualifiers of an item (or of the general qualifiers of the application).</summary>
    private static void HelpAssoc(AcdNode node, StringBuilder str, string? only)
    {
        IReadOnlyList<EmbossAcdLibrary.QualDef> quals;
        if (node.Level == AcdLevel.Appl)
        {
            quals = EmbossAcdLibrary.GeneralQualifiers;
        }
        else
        {
            str.Append("\n   \"-").Append(node.Name).Append("\" associated qualifiers\n");
            quals = node.Type!.Qualifiers;
        }

        foreach (var q in quals)
        {
            if (only is not null && only != q.Name)
                continue;
            string name = node.PNum > 0 ? $" -{q.Name}{node.PNum}" : $" -{q.Name}";
            string line = $"  {name,-20} {q.Type,-10} ";
            string text = WrapLeft(TextFormat(q.Help), SectionWidth, SectionMargin, 0)[SectionMargin..];
            str.Append(line).Append(text).Append('\n');
        }
    }

    /// <summary><c>acdHelpAppend</c>: the line of an item (the text is wrapped to 45 characters behind a margin of 34).</summary>
    private static void Append(AcdNode node, StringBuilder str, char flag, string program, Func<Dictionary<string, string>> codes)
    {
        string typeName = node.Type!.Name == "list" ? "menu" : node.Type.Name;
        string defstr = node.DefStr is not null ? node.OrigStr : "";
        string no = "";
        if (node.IsQtype && node.Type.Name is "boolean" or "toggle" && AcdFile.ToBool(defstr, out bool b) && b)
            no = "[no]";

        string name = node.Level == AcdLevel.Param ? $"[-{no}{node.Name}]" : $" -{no}{node.Name}";
        string line = $"{flag} {name,-20} {typeName,-10} ";
        string text = Expect(node, program);
        if (text.Length > 0)
            text = "[" + text + "] ";
        text += HelpText(node, codes);
        if (text.Length > 0)
            text += " ";
        text = Valid(node, text);
        text = RemoveWhiteSpaces(text);
        text = TextFormat(text);
        text = WrapLeft(text, SectionWidth, SectionMargin, 0)[SectionMargin..];
        str.Append(line).Append(text).Append('\n');
    }

    private static string Value(AcdNode node, string attribute, string dflt, out bool found)
    {
        string v = node.AttrValueStr(attribute, dflt, out found);
        return v;
    }

    /// <summary><c>acdHelpExpect</c>.</summary>
    private static string Expect(AcdNode node, string program)
    {
        if (node.AssocQuals is null)
        {
            string e = Value(node, "expected", "", out bool f);
            if (f)
                return e;
        }

        string d = Value(node, "default", "", out bool fd);
        if (fd)
            return d;
        string result = "";
        switch (node.Type!.Name)
        {
            case "align" or "outfile" or "outobo" or "outresource" or "report":
                result = "*." + program;
                break;
            case "codon":
                result = Value(node, "name", "", out _);
                break;
            case "dirlist":
                result = ".";
                break;
            case "featout":
                result = "unknown.gff";
                break;
            case "float":
                {
                    string p = Value(node, "precision", "3", out _);
                    result = CFormat.Fixed(0.0, AcdCommandLine.TryToInt(p, out int prec) ? prec : 3);
                    break;
                }

            case "integer":
                result = "0";
                break;
            case "graph" or "xygraph":
                result = "$EMBOSS_GRAPHICS value, or x11";
                break;
            case "matrix" or "matrixf":
                result = "EBLOSUM62 for protein, EDNAFULL for DNA";
                break;
            case "range":
                result = "(full sequence)";
                break;
            case "seqout" or "seqoutall" or "seqoutset":
                result = "<sequence>.<format>";
                break;
        }

        if (result.Length > 0)
            return result;
        return node.DefStr![AcdNode.DefDefault];
    }

    /// <summary><c>acdHelpText</c> (<c>acdHelpTextSeq</c> and the others of the types): the help of the item.</summary>
    private static string HelpText(AcdNode node, Func<Dictionary<string, string>> codes)
    {
        var def = node.DefStr!;
        string msg;
        if (def[AcdNode.DefHelp].Length > 0)
        {
            msg = def[AcdNode.DefHelp];
        }
        else if (def[AcdNode.DefCode].Length > 0)
        {
            msg = codes().TryGetValue(def[AcdNode.DefCode], out string? c) ? c : "";
        }
        else if (def[AcdNode.DefInfo].Length > 0)
        {
            msg = def[AcdNode.DefInfo];
        }
        else if (def[AcdNode.DefPrompt].Length > 0)
        {
            msg = def[AcdNode.DefPrompt];
        }
        else if (node.Type!.HelpFunction.Length > 0 || node.Type.Name is "sequence" or "seqall" or "seqset" or "seqsetall" or "seqout" or "seqoutall" or "seqoutset")
        {
            msg = TypeHelp(node);
        }
        else if (codes().TryGetValue("help" + node.Type.Name, out string? coded))
        {
            msg = coded;
        }
        else
        {
            msg = node.Assoc ? node.Type.Name + " value" : "(no help text) " + node.Type.Name + " value";
        }

        if (Unresolved(msg))
            throw Expression(node, "help");
        return msg;
    }

    internal static (string Kind, bool Gaps) SeqTypeInfo(string type) => SeqTypeSummary(type);

    private static (string Kind, bool Gaps) SeqTypeSummary(string type)
    {
        string t = type.ToLowerInvariant();
        foreach (var (name, gaps, kind) in SeqTypes)
        {
            if (name == t)
            {
                string summary = "";
                if (kind == 'N')
                    summary = "nucleotide";
                else if (kind == 'P')
                    summary = "protein";
                return (summary, gaps);
            }
        }

        return ("", false);
    }

    private static bool AttrBool(AcdNode node, string attribute, bool dflt)
    {
        string v = Value(node, attribute, "", out bool found);
        if (!found)
            return dflt;
        if (Unresolved(v))
            throw Expression(node, attribute);
        return AcdFile.ToBool(v, out bool b) ? b : dflt;
    }

    private static int AttrInt(AcdNode node, string attribute, int dflt)
    {
        string v = Value(node, attribute, "", out bool found);
        if (!found)
            return dflt;
        if (Unresolved(v))
            throw Expression(node, attribute);
        return AcdCommandLine.TryToInt(v, out int i) ? i : dflt;
    }

    /// <summary>The help text of the types that have one of their own (<c>HelpSet</c> of the type table).</summary>
    private static string TypeHelp(AcdNode node)
    {
        string name = node.Type!.Name;
        if (name is "sequence" or "seqall" or "seqset" or "seqsetall" or "seqout" or "seqoutall" or "seqoutset")
        {
            var (kind, gaps) = SeqTypeSummary(node.AttrValue("type") ?? "");
            string s = kind.Length > 0 ? kind + " sequence" : "sequence";
            bool output = name.StartsWith("seqout", StringComparison.Ordinal);
            if (name is "seqset" or "seqsetall")
            {
                gaps = AttrBool(node, "aligned", gaps);
                s += name == "seqset" ? " set" : " set(s)";
                if (gaps)
                    s = "(aligned) " + s;
            }
            else if (name == "seqoutset")
            {
                s += " set";
                if (gaps)
                    s = "(aligned) " + s;
            }
            else if (name == "seqoutall")
            {
                s += " set(s)";
                if (gaps)
                    s = "(aligned) " + s;
            }
            else if (name == "seqall")
            {
                s += "(s)";
                if (gaps)
                    s = "(gapped) " + s;
            }
            else if (gaps)
            {
                s = "(gapped) " + s;
            }

            return Title(s) + (output ? " filename and optional format (output USA)" : " filename and optional format, or reference (input USA)");
        }

        string word = name switch
        {
            "obo" => "obo term",
            "taxon" => "taxon",
            "text" => "text",
            "url" => "url",
            "variation" => "variation",
            "xml" => "xml",
            "resource" => "data resource",
            _ => name,
        };
        return Title(AttrInt(node, "maxreads", 1) <= 1 ? word : word + "(s)") + " filename and optional format, or reference (input query)";
    }

    /// <summary><c>acdHelpValid</c>: the text of the valid values behind the help of the item.</summary>
    private static string Valid(AcdNode node, string text)
    {
        string v = Value(node, "valid", "", out bool found);
        if (found)
            return text + "(" + v + ")";
        switch (node.Type!.Name)
        {
            case "align":
                text += DefaultFormat(node, "aformat", "aformat");
                break;
            case "report":
                text += DefaultFormat(node, "rformat", "rformat");
                break;
            case "integer":
                text += ValidInt(node);
                break;
            case "float":
                text += ValidFloat(node);
                break;
            case "graph" or "xygraph":
                text += " (" + GraphDevices + ")";
                break;
            case "string":
                text += ValidString(node);
                break;
            case "regexp":
                text = ValidRegexp(node);        // acdHelpValidRegexp assigns the text (the help text in front of it is lost)
                break;
            case "list":
                text += ValidList(node);
                break;
            case "select":
                text = ValidSelect(node, text);
                break;
        }

        if (text.Length > 0)
            return text;
        return text + node.Type.Valid;
    }

    private static string DefaultFormat(AcdNode node, string token, string text)
    {
        // acdGetValueAssocDefault: the default of the associated qualifier (the item's own attribute or the command line)
        var assoc = AssocOf(node, token);
        string fmt = assoc?.DefStr?[AcdNode.DefDefault] ?? "";
        return fmt.Length > 0 ? $"(default -{text} {fmt})" : "";
    }

    private static AcdNode? AssocOf(AcdNode node, string token)
    {
        for (var pa = node.AssocQuals; pa is not null && pa.Assoc; pa = pa.Next)
        {
            if (pa.Token == token)
                return pa;
        }

        return null;
    }

    private static string ValidInt(AcdNode node)
    {
        bool hasMin = AcdCommandLine.TryToInt(Value(node, "minimum", "$", out _), out int imin);
        bool hasMax = AcdCommandLine.TryToInt(Value(node, "maximum", "$", out _), out int imax);
        string s = " (";
        if (hasMax)
            s += hasMin ? $"Integer from {imin} to {imax}" : $"Integer up to {imax}";
        else
            s += hasMin ? $"Integer {imin} or more" : "Any integer value";
        return s + ")";
    }

    private static string ValidFloat(AcdNode node)
    {
        bool hasMin = CStr.ToFloat(Value(node, "minimum", "$", out _), out float fmin);
        bool hasMax = CStr.ToFloat(Value(node, "maximum", "$", out _), out float fmax);
        int prec = AcdCommandLine.TryToInt(Value(node, "precision", "$", out _), out int p) ? p : 3;
        string s = " (";
        if (hasMax)
            s += hasMin ? $"Number from {CFormat.Fixed(fmin, prec)} to {CFormat.Fixed(fmax, prec)}" : $"Number up to {CFormat.Fixed(fmax, prec)}";
        else
            s += hasMin ? $"Number {CFormat.Fixed(fmin, prec)} or more" : "Any numeric value";
        return s + ")";
    }

    private static string ValidString(AcdNode node)
    {
        int minlen = AcdCommandLine.TryToInt(Value(node, "minlength", "0", out _), out int a) ? a : 0;
        int maxlen = AcdCommandLine.TryToInt(Value(node, "maxlength", "0", out _), out int b) ? b : 0;
        string w = Value(node, "word", "0", out _);
        if (!AcdFile.ToBool(w, out bool word))
            throw new EmbossAcdDieException(["Died: Bad boolean value"]);
        var s = new StringBuilder(" (");
        s.Append(word ? "Any word" : "Any string");
        if (maxlen > 0)
            s.Append(minlen > 0 ? $" from {minlen} to {maxlen} characters" : $" up to {maxlen} characters");
        else if (minlen > 0)
            s.Append($" of at least {minlen} characters");
        string pattern = Value(node, "pattern", "", out _);
        if (pattern.Length > 0)
            s.Append($", matching regular expression /{pattern}/");
        return s.Append(')').ToString();
    }

    private static string ValidRegexp(AcdNode node)
    {
        int minlen = AcdCommandLine.TryToInt(Value(node, "minlength", "0", out _), out int a) ? a : 0;
        int maxlen = AcdCommandLine.TryToInt(Value(node, "maxlength", "0", out _), out int b) ? b : 0;
        string s;
        if (maxlen > 0)
            s = minlen > 0 ? $"A regular expression pattern from {minlen} to {maxlen} characters" : $"A regular expression pattern up to {maxlen} characters";
        else
            s = minlen > 0 ? $"A regular expression pattern of at least {minlen} characters" : "Any regular expression pattern is accepted";
        return s + ")";
    }

    /// <summary><c>ajStrTokenNextFind</c>: the text between the delimiter strings.</summary>
    private static List<string> Tokens(string text, string delim)
    {
        var list = new List<string>();
        int pos = 0;
        while (pos < text.Length)
        {
            int q = delim.Length == 0 ? -1 : text.IndexOf(delim, pos, StringComparison.Ordinal);
            if (q < 0)
            {
                list.Add(text[pos..]);
                break;
            }

            list.Add(text[pos..q]);
            pos = q + delim.Length;
        }

        return list;
    }

    private static string ValidList(AcdNode node)
    {
        string delim = Value(node, "delimiter", ";", out _);
        string value = Value(node, "value", "", out bool found);
        if (!found)
            throw new EmbossAcdFileException(["Error: No value defined for list"]);
        string codeDelim = Value(node, "codedelimiter", ":", out _);
        var s = new StringBuilder(" (Values: ");
        foreach (string line in Tokens(value, delim))
        {
            // ajStrTokenNextParse (character set of codedelimiter), then ajStrTokenNextParseS (character set of delimiter)
            int pos = 0;
            string code = ParseToken(line, ref pos, codeDelim);
            string desc = ParseToken(line, ref pos, delim);
            s.Append(code.Trim(' ', '\t', '\n', '\r')).Append(" (").Append(desc.Trim(' ', '\t', '\n', '\r')).Append("); ");
        }

        s.Length -= 2;
        return s.Append(')').ToString();
    }

    private static string ParseToken(string text, ref int pos, string charset)
    {
        if (pos >= text.Length)
            return "";
        int end = pos;
        while (end < text.Length && !charset.Contains(text[end], StringComparison.Ordinal))
            end++;
        string token = text[pos..end];
        pos = end;
        while (pos < text.Length && charset.Contains(text[pos], StringComparison.Ordinal))
            pos++;
        return token;
    }

    private static string ValidSelect(AcdNode node, string text)
    {
        string delim = Value(node, "delimiter", ";", out _);
        string value = Value(node, "value", "", out bool found);
        if (!found)
            throw new EmbossAcdFileException(["Error: No value defined for selection"]);
        var sb = new StringBuilder(text);
        foreach (string desc in Tokens(value, delim))
        {
            if (sb.Length > 0)
                sb.Append(' ');
            sb.Append(desc.Trim(' ', '\t', '\n', '\r'));
        }

        return sb.ToString();
    }
}
