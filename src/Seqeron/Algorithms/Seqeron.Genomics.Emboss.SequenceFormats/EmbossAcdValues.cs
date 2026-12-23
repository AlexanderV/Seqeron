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

    /// <summary>The resolved attribute <c>default</c> of the item <paramref name="name"/> of the program; null = no such item or it has no such attribute (see <see cref="EmbossAcdArgs.FileDefault"/>).</summary>
    public string? FileDefault(string name)
        => ProgramItem(name) is { } node && node.DefStr?[AcdNode.DefDefault] is { Length: > 0 } text ? Resolve(node, text) : null;

    /// <summary>The warnings of the values that are reset to the limits of their items (<c>Warning: ... out of range ...</c>), in the order the items are checked.</summary>
    public List<string> RangeWarnings { get; } = [];

    /// <summary>The value of an item as <see cref="Read"/> reads it: its <c>ValStr</c> and, for a boolean (1 / 0) or a number, the number the program gets.</summary>
    internal readonly record struct ItemValue(string Text, double Number = 0);

    /// <summary>The run has <c>-auto</c> (the death message of a bad value names it); false: "and no prompt".</summary>
    public bool Auto { get; set; }

    /// <summary>
    /// The value of the item <paramref name="name"/> (a boolean, number, list or string of the program) and the warnings of its reading; null = the ACD file of the run has no such item.
    /// </summary>
    public (ItemValue Value, IReadOnlyList<string> Warnings)? ReadItem(string name)
    {
        if (ProgramItem(name) is not { Type.Name: "boolean" or "toggle" or "integer" or "float" or "list" or "string" } node)
            return null;
        int before = RangeWarnings.Count;
        var value = Read(node);
        return (value, RangeWarnings.GetRange(before, RangeWarnings.Count - before));
    }

    // the item of the program with this name (the general qualifiers come before the application)
    private AcdNode? ProgramItem(string name)
    {
        for (int i = acd.List.IndexOf(acd.Application) + 1; i < acd.List.Count; i++)
        {
            var node = acd.List[i];
            if (node.IsQtype && !node.Assoc && node.Name == name)
                return node;
        }

        return null;
    }

    /// <summary>
    /// <c>acdSetBool</c>, <c>acdSetInt</c>, <c>acdSetFloat</c>, <c>acdSetList</c>, <c>acdSetString</c> of an item that is not prompted: the value (the command line, else the default) is read by the type of the item; a value that
    /// cannot be read ends the program, a number outside <c>minimum</c> / <c>maximum</c> is reset with a warning.
    /// </summary>
    /// <exception cref="EmbossAcdDieException">The value is bad (there is no prompt to repeat) or the limits are.</exception>
    public ItemValue Read(AcdNode item)
    {
        string type = item.Type?.Name ?? "";
        // the limits of a number are checked before the default of the item is resolved (acdSetInt, acdSetFloat: acdReplyInitC follows)
        if (type is "integer" or "float")
            CheckRange(item, type == "integer" ? Whole : FixedPoint(item));
        string attribute = item.DefStr?[AcdNode.DefDefault] ?? "";
        string? given = Given(item);
        string text = given ?? (attribute.Length > 0 ? Resolve(item, attribute) : type switch { "boolean" or "toggle" => "N", "integer" => "0", "float" => "0.0", _ => "" });
        switch (type)
        {
            case "boolean" or "toggle":
                if (!AcdCommandLine.TryToBool(text, out bool b))
                    throw Bad(item, $"Error: Invalid Y/N value '{text}'");
                return new ItemValue(b ? "Yes" : "No", b ? 1 : 0);
            case "integer":
                {
                    if (!AcdCommandLine.TryToInt(text, out int i))
                        throw Bad(item, $"Error: Invalid integer value '{text}'");
                    double value = Limited(item, i, "integer", Whole);
                    return new ItemValue(Whole(value), value);
                }

            case "float":
                {
                    if (!CStr.ToFloat(text, out float f))
                        throw Bad(item, $"Error: Invalid decimal value '{text}', please try again");
                    var fixedPoint = FixedPoint(item);
                    double value = Limited(item, f, "floating point", fixedPoint);
                    return new ItemValue(fixedPoint(value), value);
                }

            case "list":
                {
                    string values = Resolve(item, item.AttrValueStr("value", item.AttrValueStr("values", "")));
                    if (values.Length == 0)
                        throw new NotSupportedException($"The known values of the list item '{item.Name}' (row R15-12o2).");
                    int min = Number(item, "minimum") is { } low ? (int)low : 1;
                    int max = Number(item, "maximum") is { } high ? (int)high : 1;
                    var (codes, messages) = EmbossAcdArgs.MenuValues(text, values, item.AttrValueStr("delimiter", ";"), item.AttrValueStr("codedelimiter", ":")[0], min, max);
                    if (messages.Count > 0)
                        throw Bad(item, [.. messages]);
                    return new ItemValue(string.Join(';', codes));
                }

            case "string":
                CheckString(item, text);
                return new ItemValue(text);
            default:
                return new ItemValue(text);
        }
    }

    private static string Whole(double value) => value.ToString("F0", CultureInfo.InvariantCulture);

    // the text of a float: the attribute precision (3)
    private Func<double, string> FixedPoint(AcdNode item)
    {
        int precision = Number(item, "precision") is { } p ? (int)p : 3;
        return v => CFormat.Fixed((float)v, precision);
    }

    // failrange (the default): limits that exclude every value end the run when the item is set
    private void CheckRange(AcdNode item, Func<double, string> format)
    {
        if (Number(item, "minimum") is { } min && Number(item, "maximum") is { } max && min > max
            && (!AcdFile.ToBool(Resolve(item, item.AttrValueStr("failrange", "Y")), out bool fail) || fail))
        {
            string message = Resolve(item, item.AttrValueStr("rangemessage", ""));
            throw ItemError(item, message.Length > 0 ? $"Invalid range: {message}" : $"Invalid range: minimum value {format(min)} more than maximum {format(max)}");
        }
    }

    private EmbossAcdDieException Bad(AcdNode item, params string[] messages)
        => new([.. messages, $"Died: {acd.Program} terminated: Bad value for '-{item.Name}' " + (Auto ? "with -auto defined" : "and no prompt")]);

    // a numeric attribute of the item, its references resolved; null = not set
    private double? Number(AcdNode item, string attribute)
    {
        string text = item.AttrValueStr(attribute, "");
        if (text.Length == 0)
            return null;
        text = Resolve(item, text);
        return double.TryParse(text, NumberStyles.Float, CultureInfo.InvariantCulture, out double v) ? v : null;
    }

    private double Limited(AcdNode item, double value, string kind, Func<double, string> format)
    {
        string warnrange = item.AttrValueStr("warnrange", "Y");
        bool warn = !AcdFile.ToBool(Resolve(item, warnrange), out bool w) || w;
        if (Number(item, "minimum") is { } min && value < min)
        {
            if (warn)
                RangeWarnings.Add($"Warning: {kind} value out of range {format(value)} less than (reset to) {format(min)}");
            value = min;
        }

        if (Number(item, "maximum") is { } max && value > max)
        {
            if (warn)
                RangeWarnings.Add($"Warning: {kind} value out of range {format(value)} more than (reset to) {format(max)}");
            value = max;
        }

        return value;
    }

    // acdSetString: the checks of minlength, maxlength, pattern and word
    private void CheckString(AcdNode item, string text)
    {
        if (Number(item, "minlength") is { } min && text.Length < min)
            throw Bad(item, $"Error: Too short ({item.Name}) - minimum length is {(int)min} characters");
        if (Number(item, "maxlength") is { } max && text.Length > max)
            throw Bad(item, $"Error: Too long ({item.Name}) - maximum length is {(int)max} characters");
        string pattern = Resolve(item, item.AttrValueStr("pattern", ""));
        if (pattern.Length > 0 && !Regex.IsMatch(text, pattern, RegexOptions.CultureInvariant))
            throw Bad(item, $"Error: String does not match pattern '{pattern}'");
        if (AcdFile.ToBool(Resolve(item, item.AttrValueStr("word", "N")), out bool word) && word && text.Any(char.IsWhiteSpace))
            throw Bad(item, "Error: String contains disallowed whitespace characters");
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
            if (itemName.Length == 0 || (n.Assoc && !IsGeneral(n)) || !itemName.StartsWith(lower, StringComparison.Ordinal))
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
        if (IsGeneral(found) && attribute.Length == 0)
            return parsed.Bool(found.Name, AcdCommandLine.TryToBool(found.DefStr![AcdNode.DefDefault], out bool on) && on) ? "Yes" : "No";      // acdSetAll sets the general qualifiers first
        int here = acd.List.IndexOf(current);
        if (found.IsQtype && acd.List.IndexOf(found) >= here)
            throw Error(current, $"Variable '{name}' not yet defined");
        if (attribute.Length == 0)
            return ValStr(found);
        return ItemAttribute(found, attribute);
    }

    // a general qualifier: it comes before the application item
    private bool IsGeneral(AcdNode node) => node.Assoc && acd.List.IndexOf(node) < acd.List.IndexOf(acd.Application);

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

    private string? Given(AcdNode item) => item.Assoc && !IsGeneral(item) ? null : parsed.Raw(item.Name);

    /// <summary><c>ValStr</c> of a processed item: the command-line value or the resolved default, read by the type (<c>acdSetBool</c> ... <c>acdSetString</c>).</summary>
    public string ValStr(AcdNode item)
    {
        if (_valStr.TryGetValue(item, out string? cached))
            return cached;
        if (IsGeneral(item))
            return Attribute(item, item.Name, "");
        string type = item.Type?.Name ?? "";
        string result;
        switch (type)
        {
            case "float" when item.AttrValueStr("precision", "").Length > 0:
                throw new NotSupportedException($"The precision of the float item '{item.Name}' (row R15-12t3).");
            case "boolean" or "toggle" or "integer" or "float" or "list" or "string":
                result = Read(item).Text;
                break;
            case "sequence" or "seqall" or "seqset" or "seqsetall" or "infile" or "outfile":
                result = Given(item) ?? Resolve(item, item.DefStr?[AcdNode.DefDefault] ?? "");
                break;
            default:
                throw new NotSupportedException($"The value of the item '{item.Name}' of type '{type}' (row R15-12t3).");
        }

        _valStr[item] = result;
        return result;
    }
}
