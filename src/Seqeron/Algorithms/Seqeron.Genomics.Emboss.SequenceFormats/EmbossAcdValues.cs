// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Globalization;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

/// <summary>
/// The attribute values of the items of a parsed ACD file (<c>ajacd.c</c>: <c>acdVarResolve</c>, <c>acdGetAttr</c>, <c>acdFindItem</c>; B09 WP112u, F480, row R15-12t2). A reference <c>$(name)</c> is the <c>ValStr</c> of an item the
/// library has processed (the command-line value or the resolved default, read by the type of the item), <c>$(name.attribute)</c> is the text of an attribute of the item in the ACD file (the <c>default</c> of an item
/// that was given on the command line is the command-line value, as <c>acdDef</c> stores it), the variables <c>today</c> and the application, the <c>variable:</c> items of the file and <c>isdefined</c>. The functions
/// <c>@(...)</c> are those of <see cref="EmbossAcdFunctions"/>. The value of a sequence set, a calculated attribute of a sequence (<c>begin</c>, <c>end</c>, <c>name</c>, <c>usa</c>, <c>weight</c>) needs the sequence itself:
/// <see cref="NotSupportedException"/> (row R15-12t3).
/// </summary>
internal sealed class AcdValues(AcdFile acd, EmbossAcdArgs parsed, string file, Func<string, string?> named, IReadOnlyDictionary<string, string> files)
{
    internal static readonly Regex Reference = new(@"^(.*)\$\(([a-zA-Z0-9_.]+)\)", RegexOptions.CultureInvariant);
    internal static readonly Regex Function = new(@"^(.*)\@\(([^()]+)\)", RegexOptions.CultureInvariant);

    private readonly Dictionary<AcdNode, string> _valStr = [];

    /// <summary>The warnings of the expressions (<c>Warning: ...</c> lines of the library).</summary>
    public List<string> Warnings { get; } = [];

    /// <summary>
    /// The entry <c>acdSetAll</c> is processing when a text is resolved BEFORE the items of the program (B09 WP112w, R15-12n2): the general qualifier <c>help</c> (<c>acdHelp</c>) or the application
    /// (<c>acdSetAppl</c>: the documentation line). Null = the values are resolved while the items are processed (prompts).
    /// </summary>
    public AcdNode? Early { get; init; }

    // the longest text and the most substitutions of a resolution; beyond them the references do not end (an item whose default refers to itself): the reference loops until its memory is exhausted
    private const int MaxResolvedLength = 1 << 16, MaxSubstitutions = 10_000;

    private static void Guard(int substitutions, string text)
    {
        if (substitutions > MaxSubstitutions || text.Length > MaxResolvedLength)
            throw new InvalidOperationException("The references of the ACD file do not end (acdVarResolve replaces a reference by a text that holds it again): the reference program never stops.");
    }

    /// <summary>The text holds a variable or function reference.</summary>
    public static bool HasReference(string text) => text.Contains("$(", StringComparison.Ordinal) || text.Contains("@(", StringComparison.Ordinal);

    /// <summary><c>acdVarResolve</c> of <paramref name="text"/> (the value of an attribute of <paramref name="current"/>).</summary>
    /// <exception cref="EmbossAcdDieException"><c>acdError</c>: the reference cannot be resolved or names an item that is processed later.</exception>
    public string Resolve(AcdNode current, string text)
    {
        string v = text;
        int substitutions = 0;
        for (Match m = Reference.Match(v); m.Success; m = Reference.Match(v))
        {
            string token = m.Groups[2].Value;
            int dot = token.IndexOf('.', StringComparison.Ordinal);
            string name = dot > 0 ? token[..dot] : token;
            string attribute = dot > 0 ? token[(dot + 1)..] : "";
            v = m.Groups[1].Value + (Early is null ? Attribute(current, name, attribute) : EarlyAttribute(Early, name, attribute)) + v[(m.Index + m.Length)..];
            Guard(++substitutions, v);
        }

        for (Match f = Function.Match(v); f.Success; f = Function.Match(v))
        {
            string result = EmbossAcdFunctions.Resolve(f.Groups[2].Value, Warnings.Add, named);
            v = f.Groups[1].Value + result + v[(f.Index + f.Length)..];
            Guard(++substitutions, v);
        }

        return v;
    }

    private EmbossAcdDieException Error(AcdNode current, string message) => new([$"Error: File {file} line {current.LineNum}: {message}\n"]);

    /// <summary><c>acdErrorAcd</c>: the error of the entry <paramref name="node"/> (its line and name).</summary>
    internal EmbossAcdDieException ItemError(AcdNode node, string message) => new([$"Error: File {file} line {node.LineNum}: ({node.Name}) {message}"]);

    // acdGetAttr before the items are processed: the general qualifiers that acdSetAll has passed and the variables of the file have a value (ValStr); everything else has none yet. -help takes the default attribute of such an
    // entry ("..." when it is empty) whatever attribute was asked for; outside -help the reference is an error.
    private string EarlyAttribute(AcdNode at, string name, string attribute)
    {
        string lower = name.ToLowerInvariant();
        int end = lower.Length;
        while (end > 0 && char.IsAsciiDigit(lower[end - 1]))
            end--;
        long number = 0;
        if (end == 0)
            throw new InvalidOperationException($"The variable '$({name})' is a number: the reference program reads in front of the string (undefined).");
        if (end < lower.Length)
        {
            if (!long.TryParse(lower[end..], NumberStyles.None, CultureInfo.InvariantCulture, out number))
                number = -1;
            lower = lower[..end];
        }

        // acdFindItem over the whole list but the sections: the exact name, else the one entry that has the text as its prefix
        AcdNode? found = null;
        var prefixed = new List<AcdNode>();
        foreach (var n in acd.List)
        {
            if (n.IsStype || !n.Name.StartsWith(lower, StringComparison.Ordinal) || (number != 0 && number != n.PNum))
                continue;
            if (n.Name == lower)
            {
                found = n;
                break;
            }

            prefixed.Add(n);
        }

        if (found is null && prefixed.Count == 1)
            found = prefixed[0];
        if (found is null && prefixed.Count > 1)
            Warnings.Add($"Warning: ambiguous item {lower} ({string.Join(',', prefixed.Select(n => n.Name))})");
        if (found is null)
            throw Error(at, $"Failed to resolve variable '{name}'");

        string? value = null;
        int index = acd.List.IndexOf(found);
        if (found.Level == AcdLevel.Var)
            value = found.Name == "today" ? Today("") : found.ValStr ?? "";
        else if (found.Assoc && index < acd.List.IndexOf(acd.Application) && index <= acd.List.IndexOf(at))
            value = parsed.Bool(found.Name, AcdCommandLine.TryToBool(found.DefStr![AcdNode.DefDefault], out bool dflt) && dflt) ? "Yes" : "No";      // a general qualifier that acdSetAll has set
        if (value is null)
        {
            if (at.Level == AcdLevel.Appl)
                throw Error(at, $"Variable '{name}' not yet defined");
            if (found.DefStr is null)
                throw ItemError(found, "Unknown attribute default\n");          // the application, a relations entry
            return found.AttrValueStr("default", "...");
        }

        if (attribute.Length == 0)
            return value;
        if (found.DefStr is not null && EarlyIndex(EmbossAcdLibrary.DefaultAttributes, attribute) is var d and >= 0)
            return found.DefStr[d];
        if (found.IsQtype && EarlyIndex(found.AttrTable, attribute) is var t and >= 0)
            return found.AttrStr[t];
        if (attribute.Equals("isdefined", StringComparison.OrdinalIgnoreCase))
            return value.Length > 0 ? "Y" : "N";
        return "";
    }

    // acdFindAttr with its warning for an abbreviation of several attributes
    private int EarlyIndex(IReadOnlyList<EmbossAcdLibrary.AttrDef> table, string attribute)
    {
        var matches = new List<string>();
        int i = EmbossAcdLibrary.FindAttribute(table, attribute, matches);
        if (i < 0 && matches.Count > 1)
            Warnings.Add($"Warning: Ambiguous attribute {attribute} ({string.Join(',', matches)})");
        return i;
    }

    private string Attribute(AcdNode current, string name, string attribute)
    {
        string lower = name.ToLowerInvariant();
        if (char.IsAsciiDigit(lower[^1]))
            throw new NotSupportedException($"The variable '$({name})' is a numbered item (row R15-12t3).");
        // acdFindItem: the exact name, else the one item that has the text as its prefix
        AcdNode? found = null;
        int ambiguous = 0;
        foreach (var n in acd.List)
        {
            string itemName = Lower(n);
            if (itemName.Length == 0 || n.Assoc || !itemName.StartsWith(lower, StringComparison.Ordinal))
                continue;
            if (itemName == lower)
            {
                found = n;
                ambiguous = 0;
                break;
            }

            found = n;
            ambiguous++;
        }

        if (ambiguous > 1)
            throw new NotSupportedException($"The variable '$({name})' is ambiguous (the library warns and does not find it; row R15-12t3).");
        if (found is null)
            throw Error(current, $"Failed to resolve variable '{name}'");
        if (found.Level == AcdLevel.Var)
            return found.Name.Equals("today", StringComparison.OrdinalIgnoreCase) ? Today(attribute) : Select(found.ValStr ?? "", attribute);
        int here = acd.List.IndexOf(current);
        if (found.IsQtype && acd.List.IndexOf(found) >= here)
            throw Error(current, $"Variable '{name}' not yet defined");
        if (attribute.Length == 0)
            return ValStr(found);
        return ItemAttribute(found, attribute);
    }

    private static string Lower(AcdNode n) => n.Level is AcdLevel.Appl or AcdLevel.Param or AcdLevel.Qual or AcdLevel.Var ? n.Name.ToLowerInvariant() : "";

    private static string Select(string text, string attribute)
    {
        if (attribute.Length == 0)
            return text;
        if (!attribute.Equals("isdefined", StringComparison.OrdinalIgnoreCase))
            return "";
        return text.Length > 0 ? "Y" : "N";
    }

    private static string Today(string attribute)
    {
        string text = (EmbossRunEnvironment.Current.RunDate ?? DateTime.Now).ToString("dd/MM/yy", CultureInfo.InvariantCulture);
        return Select(text, attribute);
    }

    private string ItemAttribute(AcdNode item, string attribute)
    {
        // acdGetAttr: the attributes of every item (the default holds the command-line value), then those of the type, then the calculated ones, then isdefined
        if (item.DefStr is not null)
        {
            int i = EmbossAcdLibrary.FindAttribute(EmbossAcdLibrary.DefaultAttributes, attribute);
            if (i >= 0)
                return i == AcdNode.DefDefault ? Given(item) ?? Default(item) : item.DefStr[i];
        }

        int t = EmbossAcdLibrary.FindAttribute(item.AttrTable, attribute);
        if (t >= 0)
            return item.AttrStr[t];
        if (attribute.Equals("isdefined", StringComparison.OrdinalIgnoreCase))
            return ValStr(item).Length > 0 ? "Y" : "N";
        string lower = attribute.ToLowerInvariant();
        bool calculated = lower is "begin" or "end" or "length" or "protein" or "nucleic" or "name" or "usa" or "weight" or "count";
        if (item.Type?.Name is "sequence" or "seqall" && calculated)
            return Sequence(item, lower);
        if (item.Type?.Name is "seqset" or "seqsetall" && (calculated || lower is "totweight" or "multicount"))
            return Set(item, lower);
        if (item.Type?.Name is "features" && (calculated || lower is "totweight" or "multicount" or "fbegin" or "fend" or "flength" or "fprotein" or "fnucleic" or "fname" or "fsize"))
            throw new NotSupportedException($"The calculated attribute '{attribute}' of the item '{item.Name}' of type '{item.Type.Name}' (row R15-12t3).");
        if (item.Type?.Name == "string" && lower == "length")
            return ValStr(item).Length.ToString(CultureInfo.InvariantCulture);
        return "";
    }

    private readonly HashSet<AcdNode> _read = [];

    private readonly Dictionary<AcdNode, Dictionary<string, string>> _sets = [];

    /// <summary>The calculated attributes of a sequence set given on the command line (<c>acdSetSeqset</c>: begin, end, length, protein, nucleic, name, usa, totweight, count).</summary>
    private string Set(AcdNode item, string attribute)
    {
        ReadSet(item);
        _sets[item].TryGetValue(attribute == "weight" ? "totweight" : attribute, out string? v);
        return v ?? "";
    }

    /// <summary><c>acdSetSeqset</c> of a set given on the command line: the set is read, the name of the first input is saved for the output files.</summary>
    /// <exception cref="EmbossAcdDieException">The set cannot be read.</exception>
    public void ReadSet(AcdNode item)
    {
        if (_sets.ContainsKey(item))
            return;
        string usa = Given(item) ?? throw new NotSupportedException($"The sequence set '{item.Name}' that is not on the command line (row R15-12t3).");
        string type = Resolve(item, item.AttrValueStr("type", "")).ToLowerInvariant();
        bool aligned = AcdFile.ToBool(Resolve(item, item.AttrValueStr("aligned", "N")), out bool a) && a;
        var context = new EmbossFeatureReadContext { Program = acd.Program };
        int sets = 1;
        EmbossSeqset? set;
        if (item.Type!.Name == "seqsetall")
        {
            var all = EmbossSeqset.ReadAll(acd.Program, usa, files, parsed.Sequence(item.Name), context, type, false);
            set = all?.FirstOrDefault();
            sets = all?.Count ?? 0;
        }
        else
        {
            set = EmbossSeqset.Read(acd.Program, usa, files, parsed.Sequence(item.Name), context, type, aligned);
        }

        if (set is null)
            throw new EmbossAcdDieException([.. context.Messages, $"Died: {acd.Program} terminated: Bad value for '-{item.Name}' and no prompt"]);
        if (context.Messages.Count > 0)
            throw new NotSupportedException($"The messages of the reading of the sequence set '{item.Name}' (row R15-12t3).");
        parsed.RecordSet(item.Name, set);
        int len = set.Length;
        int begin = 1;
        if (set.Begin != 0)
            begin = 1 + EmbossInputSequence.PositionStart(len, 0, set.Begin > 0 ? set.Begin - 1 : set.Begin);
        int end = len;
        if (set.End != 0)
            end = 1 + EmbossInputSequence.PositionStart(len, begin - 1, set.End > 0 ? set.End - 1 : set.End);
        string first = set.Seqs.Count > 0 ? set.Seqs[0].Name : "";
        _sets[item] = new Dictionary<string, string>(StringComparer.Ordinal)
        {
            ["begin"] = begin.ToString(CultureInfo.InvariantCulture),
            ["end"] = end.ToString(CultureInfo.InvariantCulture),
            ["length"] = len.ToString(CultureInfo.InvariantCulture),
            ["protein"] = set.IsProt ? "Y" : "N",
            ["nucleic"] = set.IsNuc ? "Y" : "N",
            ["name"] = first,
            ["usa"] = usa,
            ["totweight"] = CFormat.Fixed(set.Seqs.Sum(x => x.Weight), 3),
            ["count"] = set.Seqs.Count.ToString(CultureInfo.InvariantCulture),
            ["multicount"] = sets.ToString(CultureInfo.InvariantCulture),
        };
        parsed.SaveInput("", usa);                  // a set read from a file has no name of its own: the name of the file names the outputs
    }

    /// <summary>A calculated attribute of the sequence item that is read (<c>Y</c> / <c>N</c> for <c>nucleic</c>).</summary>
    public string Calculated(AcdNode item, string attribute) => parsed.CalculatedOf(item.Name, attribute) ?? "";

    /// <summary>The calculated attributes of a sequence given on the command line (<c>acdSetSeq</c> / <c>acdSetSeqall</c> read the first sequence when the item is processed).</summary>
    private string Sequence(AcdNode item, string attribute)
    {
        string? usa = Given(item);
        if (usa is null)
            throw new NotSupportedException($"The calculated attribute '{attribute}' of the sequence item '{item.Name}' that is not on the command line (row R15-12t3).");
        ReadSequence(item);
        return parsed.CalculatedOf(item.Name, attribute) ?? "";
    }

    /// <summary>
    /// <c>acdSetSeq</c> / <c>acdSetSeqall</c> of a sequence item given on the command line: the first sequence is read (the name of the first input is saved for the output files, the calculated attributes are set).
    /// </summary>
    /// <exception cref="EmbossAcdDieException">The sequence cannot be read: the messages of the library and the death without a prompt.</exception>
    public void ReadSequence(AcdNode item)
    {
        if (!_read.Add(item))
            return;
        string type = Resolve(item, item.AttrValueStr("type", "")).ToLowerInvariant();
        bool features = AcdFile.ToBool(Resolve(item, item.AttrValueStr("features", "N")), out bool f) && f;
        var context = new EmbossFeatureReadContext { Program = acd.Program };
        var all = EmbossProgramBase.Open(acd.Program, parsed, files, context, type, item.Name, item.Type!.Name == "sequence", features);
        if (all is null)
            throw new EmbossAcdDieException([.. context.Messages, $"Died: {acd.Program} terminated: Bad value for '-{item.Name}' and no prompt"]);
        if (context.Messages.Count > 0)
            throw new NotSupportedException($"The messages of the reading of the sequence of the item '{item.Name}' (row R15-12t3).");
    }

    /// <summary>The attribute <c>default</c> of a processed item: the text of the ACD file, else the default the type of the item stored (<c>acdReplyInitC</c> assigns it to the attribute).</summary>
    private static string Default(AcdNode item)
    {
        string d = item.DefStr![AcdNode.DefDefault];
        if (d.Length > 0)
            return d;
        switch (item.Type?.Name)
        {
            case "boolean" or "toggle":
                return "N";
            case "integer":
                return "0";
            case "float":
                return "0.0";
            case "string" or "list" or "select" or "range" or "sequence" or "seqall" or "seqset" or "seqsetall" or "features" or "infile":
                return "";
            default:
                throw new NotSupportedException($"The default that the library stores in an item of type '{item.Type?.Name}' (row R15-12t3).");
        }
    }

    private string? Given(AcdNode item) => item.Assoc ? null : parsed.Raw(item.Name);

    /// <summary><c>ValStr</c> of a processed item: the command-line value or the resolved default, read by the type (<c>acdSetBool</c> ... <c>acdSetString</c>).</summary>
    public string ValStr(AcdNode item)
    {
        if (_valStr.TryGetValue(item, out string? cached))
            return cached;
        string type = item.Type?.Name ?? "";
        string? given = Given(item);
        string text = given ?? Resolve(item, item.DefStr?[AcdNode.DefDefault] ?? "");
        string result;
        switch (type)
        {
            case "boolean" or "toggle":
                {
                    bool b = AcdCommandLine.TryToBool(text.Length == 0 ? "N" : text, out bool parsedBool) && parsedBool;
                    result = b ? "Yes" : "No";
                    break;
                }
            case "integer":
                {
                    int i = 0;
                    if (text.Length > 0 && !AcdCommandLine.TryToInt(text, out i))
                        throw new NotSupportedException($"A bad integer '{text}' of the item '{item.Name}' (row R15-12t3).");
                    result = i.ToString(CultureInfo.InvariantCulture);
                    break;
                }
            case "float":
                if (item.AttrValueStr("precision", "").Length > 0)
                    throw new NotSupportedException($"The precision of the float item '{item.Name}' (row R15-12t3).");
                {
                    float f = 0f;
                    if (text.Length > 0 && !CStr.ToFloat(text, out f))
                        throw new NotSupportedException($"A bad float '{text}' of the item '{item.Name}' (row R15-12t3).");
                    result = CFormat.Fixed(f, 3);
                    break;
                }
            case "string" or "sequence" or "seqall" or "seqset" or "seqsetall" or "infile" or "outfile" or "list":
                result = text;
                break;
            default:
                throw new NotSupportedException($"The value of the item '{item.Name}' of type '{type}' (row R15-12t3).");
        }

        _valStr[item] = result;
        return result;
    }
}
