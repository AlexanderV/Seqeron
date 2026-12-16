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
/// <see cref="NotSupportedException"/> (row WP112w).
/// </summary>
internal sealed class AcdValues(AcdFile acd, EmbossAcdArgs parsed, string file, Func<string, string?> named, IReadOnlyDictionary<string, string> files)
{
    private static readonly Regex Reference = new(@"^(.*)\$\(([a-zA-Z0-9_.]+)\)", RegexOptions.CultureInvariant);
    private static readonly Regex Function = new(@"^(.*)\@\(([^()]+)\)", RegexOptions.CultureInvariant);

    private readonly Dictionary<AcdNode, string> _valStr = [];

    /// <summary>The warnings of the expressions (<c>Warning: ...</c> lines of the library).</summary>
    public List<string> Warnings { get; } = [];

    /// <summary>The text holds a variable or function reference.</summary>
    public static bool HasReference(string text) => text.Contains("$(", StringComparison.Ordinal) || text.Contains("@(", StringComparison.Ordinal);

    /// <summary><c>acdVarResolve</c> of <paramref name="text"/> (the value of an attribute of <paramref name="current"/>).</summary>
    /// <exception cref="EmbossAcdDieException"><c>acdError</c>: the reference cannot be resolved or names an item that is processed later.</exception>
    public string Resolve(AcdNode current, string text)
    {
        string v = text;
        for (Match m = Reference.Match(v); m.Success; m = Reference.Match(v))
        {
            string token = m.Groups[2].Value;
            int dot = token.IndexOf('.', StringComparison.Ordinal);
            string name = dot > 0 ? token[..dot] : token;
            string attribute = dot > 0 ? token[(dot + 1)..] : "";
            v = m.Groups[1].Value + Attribute(current, name, attribute) + v[(m.Index + m.Length)..];
        }

        for (Match f = Function.Match(v); f.Success; f = Function.Match(v))
        {
            string result = EmbossAcdFunctions.Resolve(f.Groups[2].Value, Warnings.Add, named);
            v = f.Groups[1].Value + result + v[(f.Index + f.Length)..];
        }

        return v;
    }

    private EmbossAcdDieException Error(AcdNode current, string message) => new([$"Error: File {file} line {current.LineNum}: {message}\n"]);

    private string Attribute(AcdNode current, string name, string attribute)
    {
        string lower = name.ToLowerInvariant();
        if (char.IsAsciiDigit(lower[^1]))
            throw new NotSupportedException($"The variable '$({name})' is a numbered item (row WP112w).");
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
            throw new NotSupportedException($"The variable '$({name})' is ambiguous (the library warns and does not find it; row WP112w).");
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
                return i == AcdNode.DefDefault ? Given(item) ?? item.DefStr[i] : item.DefStr[i];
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
        if (item.Type?.Name is "seqset" && lower is "length" or "protein" or "nucleic" or "count")
            return Set(item, lower);
        if (item.Type?.Name is "seqset" or "seqsetall" or "features" && calculated)
            throw new NotSupportedException($"The calculated attribute '{attribute}' of the item '{item.Name}' of type '{item.Type.Name}' (row WP112w).");
        return "";
    }

    private readonly HashSet<AcdNode> _read = [];

    /// <summary>The calculated attributes of a sequence set given on the command line (<c>acdSetSeqset</c>: length, protein, nucleic and count; <c>begin</c>, <c>end</c>, <c>name</c>, <c>usa</c>, <c>totweight</c> are not kept: row WP112w).</summary>
    private string Set(AcdNode item, string attribute)
    {
        string? usa = Given(item);
        if (usa is null)
            throw new NotSupportedException($"The calculated attribute '{attribute}' of the sequence set '{item.Name}' that is not on the command line (row WP112w).");
        if (_read.Add(item))
        {
            string type = Resolve(item, item.AttrValueStr("type", "")).ToLowerInvariant();
            bool aligned = AcdFile.ToBool(Resolve(item, item.AttrValueStr("aligned", "N")), out bool a) && a;
            var context = new EmbossFeatureReadContext { Program = acd.Program };
            var set = EmbossSeqset.Read(acd.Program, usa, files, parsed.Sequence(item.Name), context, type, aligned);
            if (set is null)
                throw new EmbossAcdDieException([.. context.Messages, $"Died: {acd.Program} terminated: Bad value for '-{item.Name}' and no prompt"]);
            parsed.RecordSet(item.Name, set);
        }

        return parsed.CalculatedOf(item.Name, attribute) ?? "";
    }

    /// <summary>A calculated attribute of the sequence item that is read (<c>Y</c> / <c>N</c> for <c>nucleic</c>).</summary>
    public string Calculated(AcdNode item, string attribute) => parsed.CalculatedOf(item.Name, attribute) ?? "";

    /// <summary>The calculated attributes of a sequence given on the command line (<c>acdSetSeq</c> / <c>acdSetSeqall</c> read the first sequence when the item is processed).</summary>
    private string Sequence(AcdNode item, string attribute)
    {
        string? usa = Given(item);
        if (usa is null)
            throw new NotSupportedException($"The calculated attribute '{attribute}' of the sequence item '{item.Name}' that is not on the command line (row WP112w).");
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
            throw new NotSupportedException($"The messages of the reading of the sequence of the item '{item.Name}' (row WP112w).");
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
                        throw new NotSupportedException($"A bad integer '{text}' of the item '{item.Name}' (row WP112w).");
                    result = i.ToString(CultureInfo.InvariantCulture);
                    break;
                }
            case "float":
                if (item.AttrValueStr("precision", "").Length > 0)
                    throw new NotSupportedException($"The precision of the float item '{item.Name}' (row WP112w).");
                {
                    float f = 0f;
                    if (text.Length > 0 && !CStr.ToFloat(text, out f))
                        throw new NotSupportedException($"A bad float '{text}' of the item '{item.Name}' (row WP112w).");
                    result = CFormat.Fixed(f, 3);
                    break;
                }
            case "string" or "sequence" or "seqall" or "infile" or "outfile" or "list":
                result = text;
                break;
            default:
                throw new NotSupportedException($"The value of the item '{item.Name}' of type '{type}' (row WP112w).");
        }

        _valStr[item] = result;
        return result;
    }
}
