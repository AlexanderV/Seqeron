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
    private static readonly Regex AnyReference = new(@"\$\(([a-zA-Z0-9_.]+)\)", RegexOptions.CultureInvariant);

    // what acdSetAll has left in the entries it has processed: ValStr, the default that the setter stored in the attribute (acdReplyInitC, acdReplyInitS) and the calculated attributes (SetAttr / SetStr, in the order of
    // the table of the type); the run of the program takes them over (Adopt)
    private readonly Dictionary<AcdNode, string> _valStr = [];
    private readonly Dictionary<AcdNode, string> _stored = [];
    private readonly Dictionary<AcdNode, IReadOnlyList<(string Name, string Value)>> _calculated = [];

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

    // the attributes each acdSet<Type> function of ajacd.c reads (acdAttrResolve, acdAttrTo*) before anything else of the item, in the order of its calls, with what the call makes of the text:
    // b acdAttrToBool, i acdAttrToInt, l acdAttrToLong, u acdAttrToUint, f acdAttrToFloat, d acdAttrToDouble, s the text
    private static string SetterAttributes(string type) => type switch
    {
        "align" => "nullok:b nulldefault:b type:s minseqs:i maxseqs:i multiple:b",
        "array" => "minimum:f maximum:f sum:f tolerance:f precision:i failrange:b rangemessage:s warnrange:b sumtest:b trueminimum:b size:u",
        "assembly" or "refseq" or "variation" => "nullok:b entry:b",
        "codon" or "cpdb" => "name:s nullok:b",
        "datafile" => "name:s extension:s directory:s nullok:b",
        "directory" => "fullpath:b nullok:b nulldefault:b",
        "dirlist" => "fullpath:b nullok:b",
        "discretestates" => "nullok:b size:i length:i characters:s",
        "distances" => "nullok:b size:i missval:b",
        "featout" => "name:s extension:s nullok:b nulldefault:b type:s",
        "features" => "maxreads:i entry:b type:s",
        "filelist" => "nullok:b",
        "float" => "minimum:d maximum:d precision:i failrange:b warnrange:b large:b trueminimum:b rangemessage:s",
        "frequencies" => "nullok:b size:i continuous:b genedata:b within:b",
        "graph" => "nullok:b nulldefault:b sequence:b",
        "infile" => "directory:s nullok:b trydefault:b",
        "integer" => "minimum:l maximum:l failrange:b warnrange:b large:b trueminimum:b rangemessage:s",
        "list" or "selection" => "minimum:i maximum:i",
        "matrix" or "matrixf" => "protein:b pname:s nname:s",
        "obo" or "resource" or "taxon" or "text" or "url" or "xml" => "nullok:b maxreads:i entry:b",
        "outdir" => "fullpath:b nullok:b create:b",
        "outfile" => "name:s extension:s nullok:b nulldefault:b append:b",
        "pattern" or "regexp" => "minlength:i maxlength:i upper:b lower:b type:s maxsize:i",
        "properties" => "nullok:b length:i size:i characters:s",
        "range" => "minimum:u maximum:u minsize:u size:u failrange:b warnrange:b rangemessage:s",
        "report" => "nullok:b nulldefault:b type:s taglist:s multiple:b precision:i",
        "scop" => "name:s",
        "sequence" or "seqall" => "nullok:b type:s features:b entry:b",
        "seqout" or "seqoutall" or "seqoutset" => "name:s extension:s features:b nullok:b nulldefault:b type:s",
        "seqset" or "seqsetall" => "nullok:b aligned:b type:s features:b",
        "string" => "minlength:i maxlength:i pattern:s upper:b lower:b word:b",
        "tree" => "nullok:b size:i",
        "xygraph" => "nullok:b nulldefault:b multi:i sequence:b",
        _ => "",
    };

    /// <summary>
    /// The attributes the setter of the item reads are resolved and read when it reads them, whether the run needs their values or not: a variable that names no item or an item that is processed later, and a text that
    /// is not of the kind of the attribute, end the program there (B09 WP112z2: an ACD file that lacks an item another one refers to, or gives an item another type).
    /// </summary>
    /// <exception cref="EmbossAcdDieException"><c>acdError</c> / <c>acdErrorAcd</c>.</exception>
    internal void CheckSetterAttributes(AcdNode item)
    {
        // the warnings of the expressions are those of the run that reads the values (they are not printed twice); a run that ends here has printed those of the attributes read so far
        int warnings = Warnings.Count;
        foreach (string read in SetterAttributes(item.Type!.Name).Split(' ', StringSplitOptions.RemoveEmptyEntries))
        {
            string attribute = read[..^2];
            char kind = read[^1];
            string text = item.AttrValueStr(attribute, "");
            if (HasReference(text))
                text = ResolveAttribute(item, text);
            if (text.Length > 0 && !OfKind(kind, text))
            {
                string what = kind switch { 'b' => "boolean", 'i' => "integer", 'l' => "long integer", 'u' => "unsigned integer", 'f' => "float", _ => "double" };
                throw ItemError(item, $"{(kind == 'b' ? item.Name + ": " : "")}Bad attribute {what} value {attribute} = {text}\n");
            }
        }

        Warnings.RemoveRange(warnings, Warnings.Count - warnings);
    }

    // acdAttrResolve: the missing variable is reported as the library does (the last reference of the text first)
    private string ResolveAttribute(AcdNode item, string text)
    {
        foreach (Match m in AnyReference.Matches(text).Reverse())
        {
            string token = m.Groups[1].Value;
            int dot = token.IndexOf('.', StringComparison.Ordinal);
            string name = dot > 0 ? token[..dot] : token;
            if (FindItem(name, out _) is not { } found || StoredValue(item, found) is null)
                Attribute(item, name, dot > 0 ? token[(dot + 1)..] : "");             // throws the message of the library
        }

        return Resolve(item, text);
    }

    // ajStrToBool (else ajStrToInt), ajStrToInt / Long / Uint / Float / Double of the whole text
    private static bool OfKind(char kind, string text) => kind switch
    {
        'b' => AcdFile.ToBool(text, out _) || CStr.ToInt(text, out _),
        'i' or 'l' => CStr.ToInt(text, out _),
        'u' => CStr.ToUint(text, out _),
        'f' => CStr.ToFloat(text, out _),
        'd' => CStr.ToFloat(text, out _) || (double.TryParse(text, NumberStyles.Float, CultureInfo.InvariantCulture, out double v) && double.IsFinite(v)),
        _ => true,
    };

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

    /// <summary>What takes the messages of a sequence or set that is read (the pass of <c>acdSetAll</c> prints them); null = such a message is refused (<see cref="NotSupportedException"/>).</summary>
    public Action<IReadOnlyList<string>>? ReadingMessages { get; set; }

    /// <summary>The value the library stored in <paramref name="item"/> (<c>ValStr</c>: the variables of the later items read it).</summary>
    public void Record(AcdNode item, string value) => _valStr[item] = value;

    /// <summary>The attribute <c>default</c> of <paramref name="item"/> once it is set: the text of the command line or of the ACD file (its references unresolved), else the default the setter made and stored there.</summary>
    public void StoreDefault(AcdNode item, string value) => _stored[item] = value;

    /// <summary>The calculated attributes of <paramref name="item"/> (<c>SetStr</c>), by their names; they are kept in the order of the table of the type.</summary>
    public void RecordCalculated(AcdNode item, IReadOnlyDictionary<string, string> attributes)
    {
        string[] names = CalculatedAttributes.GetValueOrDefault(item.Type?.Name ?? "") ?? [.. attributes.Keys];
        _calculated[item] = [.. names.Where(attributes.ContainsKey).Select(n => (n, attributes[n]))];
    }

    /// <summary>Takes over what <paramref name="pass"/> (the pass of <c>acdSetAll</c> over another parse of the same ACD file) has stored in its entries.</summary>
    public void Adopt(AcdValues pass)
    {
        var mine = acd.List;
        AcdNode Same(AcdNode other) => mine[pass.Index(other)];
        foreach (var (node, value) in pass._valStr)
            _valStr[Same(node)] = value;
        foreach (var (node, value) in pass._stored)
            _stored[Same(node)] = value;
        foreach (var (node, value) in pass._calculated)
            _calculated[Same(node)] = value;
    }

    private Dictionary<AcdNode, int>? _index;

    // the position of an entry in the list
    private int Index(AcdNode node)
    {
        _index ??= acd.List.Select((n, i) => (n, i)).ToDictionary(x => x.n, x => x.i);
        return _index[node];
    }

    /// <summary>
    /// <c>acdGetAttr</c>, the name of a reference: lower case, a trailing number is the number of the entry (<c>strtol</c> with base 0: a leading zero makes it octal, a digit that is none stops it; 0 = any), then
    /// <c>acdFindItem</c> over every entry but the sections: the exact name, else the one entry that has the text as its prefix. Null = no entry, or several (<paramref name="warning"/> says which).
    /// </summary>
    /// <exception cref="InvalidOperationException">The name is a number: the reference program reads in front of the string.</exception>
    internal AcdNode? FindItem(string name, out string? warning)
    {
        warning = null;
        var (lower, number) = SplitName(name);
        AcdNode? found = null;
        var prefixed = new List<string>();
        foreach (var n in acd.List)
        {
            if (n.IsStype || !n.Name.StartsWith(lower, StringComparison.Ordinal) || (number != 0 && number != n.PNum))
                continue;
            if (n.Name == lower)
                return n;
            found = n;
            prefixed.Add(n.Name);
        }

        if (prefixed.Count <= 1)
            return found;
        warning = $"Warning: ambiguous item {lower} ({string.Join(',', prefixed)})";
        return null;
    }

    /// <summary>The name and the number of a reference (see <see cref="FindItem"/>).</summary>
    internal static (string Name, int Number) SplitName(string name)
    {
        string lower = name.ToLowerInvariant();
        int end = lower.Length;
        while (end > 0 && char.IsAsciiDigit(lower[end - 1]))
            end--;
        if (end == lower.Length)
            return (lower, 0);
        if (end == 0)
            throw new InvalidOperationException($"The variable '$({name})' is a number: the reference program reads in front of the string (undefined).");

        // number = (ajint) strtol(digits, NULL, 0): saturates at LONG_MAX, then the low 32 bits are taken
        int radix = lower[end] == '0' ? 8 : 10;
        long value = 0;
        for (int i = end; i < lower.Length; i++)
        {
            int digit = lower[i] - '0';
            if (digit >= radix)
                break;
            value = value > (long.MaxValue - digit) / radix ? long.MaxValue : (value * radix) + digit;
        }

        return (lower[..end], unchecked((int)value));
    }

    /// <summary>
    /// The value of the item <paramref name="name"/> (a boolean, number, list or string of the program) and the warnings of its reading; null = the ACD file of the run has no such item.
    /// </summary>
    public (ItemValue Value, IReadOnlyList<string> Warnings)? ReadItem(string name)
    {
        if (ProgramItem(name) is not { Type.Name: "boolean" or "toggle" or "integer" or "float" or "list" or "string" } node)
            return null;
        int before = RangeWarnings.Count;
        var value = Read(node);
        Record(node, value.Text);                            // the later items that name it read the stored value (its warning is made once)
        return (value, RangeWarnings.GetRange(before, RangeWarnings.Count - before));
    }

    /// <summary>The default the item <paramref name="name"/> gives to its associated qualifier <paramref name="qualifier"/> (<c>gdesc: "..."</c> of a graph), its variables resolved; null = none.</summary>
    public string? AssocAttribute(string name, string qualifier)
    {
        if (ProgramItem(name) is not { } node)
            return null;
        for (var pa = node.AssocQuals; pa is not null && pa.Assoc; pa = pa.Next)
        {
            if (pa.Token != qualifier)
                continue;
            string text = pa.DefStr![AcdNode.DefDefault];
            if (HasReference(text))
                text = Resolve(node, text);
            return text.Length == 0 ? null : text;
        }

        return null;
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
        // the limits of a number are read before the default of the item is resolved (acdSetInt, acdSetFloat: acdReplyInitC follows)
        NumberLimits? limits = type is "integer" or "float" ? Limits(item) : null;
        string attribute = item.DefStr?[AcdNode.DefDefault] ?? "";
        string? given = Given(item);
        string text = given ?? (attribute.Length > 0 ? Resolve(item, attribute) : type switch { "boolean" or "toggle" => "N", "integer" => "0", "float" => "0.0", _ => "" });
        var (value, errors) = Convert(item, text, limits);
        return errors.Count == 0 ? value : throw Bad(item, errors[0]);
    }

    /// <summary>The attributes <c>minimum</c>, <c>maximum</c>, <c>precision</c>, <c>failrange</c> and <c>warnrange</c> of a number item, resolved once when the item is set.</summary>
    internal readonly record struct NumberLimits(double? Min, double? Max, bool Warn, Func<double, string> Format);

    /// <summary><c>acdSetInt</c> / <c>acdSetFloat</c> before the reply: the limits; limits that exclude every value end the run when <c>failrange</c> (the default) is set.</summary>
    /// <exception cref="EmbossAcdDieException">The limits exclude every value.</exception>
    internal NumberLimits Limits(AcdNode item)
    {
        bool whole = item.Type?.Name == "integer";
        double? min = Number(item, "minimum"), max = Number(item, "maximum");
        var format = whole ? (Func<double, string>)Whole : FixedPoint(item);
        if (min is { } low && max is { } high && low > high
            && (!AcdFile.ToBool(Resolve(item, item.AttrValueStr("failrange", "Y")), out bool fail) || fail))
        {
            string message = Resolve(item, item.AttrValueStr("rangemessage", ""));
            throw ItemError(item, message.Length > 0 ? $"Invalid range: {message}" : $"Invalid range: minimum value {format(low)} more than maximum {format(high)}");
        }

        bool warn = !AcdFile.ToBool(Resolve(item, item.AttrValueStr("warnrange", "Y")), out bool w) || w;
        // acdSetInt / acdSetFloat read "large" and "trueminimum" here: a variable that cannot be resolved ends the run
        _ = Resolve(item, item.AttrValueStr("large", ""));
        _ = Resolve(item, item.AttrValueStr("trueminimum", ""));
        return new NumberLimits(min, max, warn, format);
    }

    /// <summary>
    /// The value that the type of a boolean, toggle, integer, float, list or string item makes of <paramref name="text"/> (the reply of <c>acdSetXxx</c>): the lines of every <c>acdBadVal</c> call that the text fails (a string is checked for
    /// its length, its pattern and <c>word</c> one after the other); no call = the value is taken (a number outside the limits is reset with a warning).
    /// </summary>
    internal (ItemValue Value, List<string[]> Errors) Convert(AcdNode item, string text, NumberLimits? limits)
    {
        var errors = new List<string[]>();
        switch (item.Type?.Name ?? "")
        {
            case "boolean" or "toggle":
                if (!AcdCommandLine.TryToBool(text, out bool b))
                    errors.Add([$"Error: Invalid Y/N value '{text}'"]);
                return (new ItemValue(b ? "Yes" : "No", b ? 1 : 0), errors);
            case "integer":
                {
                    if (string.Equals(text, "default", StringComparison.Ordinal))
                        text = "0";
                    if (!AcdCommandLine.TryToInt(text, out int i))
                    {
                        errors.Add([$"Error: Invalid integer value '{text}'"]);
                        return (default, errors);
                    }

                    var n = limits ?? Limits(item);
                    double value = Limited(n, i, "integer");
                    return (new ItemValue(n.Format(value), value), errors);
                }

            case "float":
                {
                    if (!CStr.ToFloat(text, out float f))
                    {
                        errors.Add([$"Error: Invalid decimal value '{text}', please try again"]);
                        return (default, errors);
                    }

                    var n = limits ?? Limits(item);
                    double value = Limited(n, f, "floating point");
                    return (new ItemValue(n.Format(value), value), errors);
                }

            case "list":
                {
                    string values = ListValues(item);
                    int min = Number(item, "minimum") is { } low ? (int)low : 1;
                    int max = Number(item, "maximum") is { } high ? (int)high : 1;
                    var (codes, messages) = EmbossAcdArgs.MenuValues(text, values, item.AttrValueStr("delimiter", ";"), item.AttrValueStr("codedelimiter", ":")[0], min, max);
                    if (messages.Count > 0)
                        errors.Add([.. messages]);
                    return (new ItemValue(string.Join(';', codes)), errors);
                }

            case "string":
                errors.AddRange(StringErrors(item, text));
                return (new ItemValue(text), errors);
            default:
                return (new ItemValue(text), errors);
        }
    }

    /// <summary>
    /// The attribute <c>values</c> of a list item, its references resolved; an empty one is replaced by the values of the resource of the known type (<c>acdKnownValueList</c>: the known type <c>genetic code</c> only, the resource
    /// <c>genetic_code</c> of the configuration files).
    /// </summary>
    /// <exception cref="EmbossAcdDieException">The list has no values (<c>No value defined for list</c>).</exception>
    /// <exception cref="InvalidOperationException">The configuration files define no resource <c>genetic_code</c>: the reference program reads a null pointer.</exception>
    internal string ListValues(AcdNode item, string of = "list")
    {
        string values = Resolve(item, item.AttrValueStr("value", item.AttrValueStr("values", "")));
        if (values.Length > 0)
            return values;
        if (string.Equals(item.AttrValue("knowntype"), "genetic code", StringComparison.OrdinalIgnoreCase))
        {
            var resource = Resources?.Invoke("genetic_code")
                ?? throw new InvalidOperationException("The list of the known type 'genetic code' has no values and the configuration files define no resource genetic_code: the reference program reads a null pointer (ajNamRsListValue).");
            if (resource.TryGetValue("type", out string? type) && type.Equals("list", StringComparison.OrdinalIgnoreCase) && resource.TryGetValue("value", out string? list) && list.Length > 0
                && ResourceList(item, list) is { Length: > 0 } known)
                return known;
        }

        throw new EmbossAcdDieException([$"Error: File {file} line {item.LineNum}: No value defined for {of}\n"]) { Exits = true };
    }

    /// <summary>The configuration files: the attributes of a <c>RESOURCE</c> definition by its name; null = none.</summary>
    internal Func<string, IReadOnlyDictionary<string, string>?>? Resources { get; set; }

    // acdResourceList: "@file" a data file of "code description" lines, else the text with ';' and ':' replaced by the delimiters of the item
    private string? ResourceList(AcdNode item, string list)
    {
        char delim = item.AttrValueStr("delimiter", ";")[0], codeDelim = item.AttrValueStr("codedelimiter", ":")[0];
        if (list[0] != '@')
            return list.Replace(';', '\u0001').Replace(':', '\u0002').Replace('\u0001', delim).Replace('\u0002', codeDelim);
        string name = list[1..];
        if (!files.TryGetValue(name, out string? text) && !files.TryGetValue(".embossdata/" + name, out text) && !files.TryGetValue(EmbossRunEnvironment.Current.DataDir + name, out text))
            return null;
        var sb = new System.Text.StringBuilder();
        foreach (string raw in text.Split('\n'))
        {
            string line = raw.Trim(' ', '\t', '\n', '\v', '\f', '\r');
            if (line.StartsWith('#') || line.Length == 0)
                continue;
            int blank = line.IndexOf(' ');
            if (sb.Length > 0)
                sb.Append(delim);
            sb.Append(blank < 0 ? line : line[..blank]).Append(codeDelim).Append(blank < 0 ? "" : line[(blank + 1)..].TrimStart(' '));
        }

        return sb.ToString();
    }

    private static string Whole(double value) => value.ToString("F0", CultureInfo.InvariantCulture);

    // the text of a float: the attribute precision (3)
    private Func<double, string> FixedPoint(AcdNode item)
    {
        int precision = Number(item, "precision") is { } p ? (int)p : 3;
        return v => CFormat.Fixed((float)v, precision);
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

    private double Limited(NumberLimits n, double value, string kind)
    {
        if (n.Min is { } min && value < min)
        {
            if (n.Warn)
                RangeWarnings.Add($"Warning: {kind} value out of range {n.Format(value)} less than (reset to) {n.Format(min)}");
            value = min;
        }

        if (n.Max is { } max && value > max)
        {
            if (n.Warn)
                RangeWarnings.Add($"Warning: {kind} value out of range {n.Format(value)} more than (reset to) {n.Format(max)}");
            value = max;
        }

        return value;
    }

    // acdSetString: the checks of minlength, maxlength, pattern and word, one acdBadVal each
    private List<string[]> StringErrors(AcdNode item, string text)
    {
        var errors = new List<string[]>();
        if (Number(item, "minlength") is { } min && text.Length < min)
            errors.Add([$"Error: Too short ({item.Name}) - minimum length is {(int)min} characters"]);
        if (Number(item, "maxlength") is { } max && text.Length > max)
            errors.Add([$"Error: Too long ({item.Name}) - maximum length is {(int)max} characters"]);
        string pattern = Resolve(item, item.AttrValueStr("pattern", ""));
        if (pattern.Length > 0 && !Regex.IsMatch(text, pattern, RegexOptions.CultureInvariant))
            errors.Add([$"Error: String does not match pattern '{pattern}'"]);
        // ajStrIsWord: an empty string is no word either
        if (AcdFile.ToBool(Resolve(item, item.AttrValueStr("word", "N")), out bool word) && word && (text.Length == 0 || text.Any(char.IsWhiteSpace)))
            errors.Add(["Error: String contains disallowed whitespace characters"]);
        return errors;
    }

    private EmbossAcdDieException Error(AcdNode current, string message) => new([$"Error: File {file} line {current.LineNum}: {message}\n"]) { Exits = true };

    /// <summary><c>acdErrorAcd</c>: the error of the entry <paramref name="node"/> (its line and name).</summary>
    internal EmbossAcdDieException ItemError(AcdNode node, string message) => new([$"Error: File {file} line {node.LineNum}: ({node.Name}) {message}"]) { Exits = true };

    /// <summary><c>acdError</c> without the name of the item.</summary>
    internal EmbossAcdDieException TypeError(AcdNode node, string message) => new([$"Error: File {file} line {node.LineNum}: {message}"]) { Exits = true };

    // acdGetAttr before the items are processed: the general qualifiers that acdSetAll has passed and the variables of the file have a value (ValStr); everything else has none yet. -help takes the default attribute of such an
    // entry ("..." when it is empty) whatever attribute was asked for; outside -help the reference is an error.
    private string EarlyAttribute(AcdNode at, string name, string attribute)
    {
        // acdFindItem over the whole list but the sections
        var found = FindItem(name, out string? warning);
        if (warning is not null)
            Warnings.Add(warning);
        if (found is null)
            throw Error(at, $"Failed to resolve variable '{name}'");

        string? value = null;
        int index = acd.List.IndexOf(found);
        if (found.Level == AcdLevel.Var)
            value = found.Name == "today" ? Today() : found.ValStr ?? "";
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
        if (found.DefStr is not null && AttributeIndex(EmbossAcdLibrary.DefaultAttributes, attribute) is var d and >= 0)
            return found.DefStr[Place(found, d)];
        if (found.IsQtype && AttributeIndex(found.AttrTable, attribute) is var t and >= 0)
            return found.AttrStr[t];
        if (attribute.Equals("isdefined", StringComparison.OrdinalIgnoreCase))
            return value.Length > 0 ? "Y" : "N";
        return "";
    }

    // acdFindAttr with its warning for an abbreviation of several attributes
    private int AttributeIndex(IReadOnlyList<EmbossAcdLibrary.AttrDef> table, string attribute)
    {
        var matches = new List<string>();
        int i = EmbossAcdLibrary.FindAttribute(table, attribute, matches);
        if (i < 0 && matches.Count > 1)
            Warnings.Add($"Warning: Ambiguous attribute {attribute} ({string.Join(',', matches)})");
        return i;
    }

    // acdGetAttr while the items are processed (and, after the pass, while the program reads them)
    private string Attribute(AcdNode current, string name, string attribute)
    {
        var found = FindItem(name, out string? warning);
        if (found is null)
        {
            var error = Error(current, $"Failed to resolve variable '{name}'");
            throw warning is null ? error : new EmbossAcdDieException([warning, .. error.Messages]) { Exits = true };
        }

        string value = StoredValue(current, found) ?? throw Error(current, $"Variable '{name}' not yet defined");
        return attribute.Length == 0 ? value : EntryAttribute(found, value, attribute);
    }

    // ValStr of the entry while current is processed; null = the entry has none yet
    private string? StoredValue(AcdNode current, AcdNode found)
    {
        bool later = Index(found) >= Index(current);
        if (found.Level == AcdLevel.Var)        // a variable holds its text from the start (acdSetVarDef), its value once it is set
        {
            if (!later && _valStr.TryGetValue(found, out string? set))
                return set;
            return found.Name == "today" ? Today() : found.ValStr ?? "";
        }

        if (later)
            return null;
        if (_valStr.TryGetValue(found, out string? recorded))
            return recorded;
        // the pass has not been made, or the program reads the entry itself
        return found.Level == AcdLevel.Appl ? found.Name : ValStr(found);
    }

    // the place of a default attribute: the last name (comment) has none (the reference reads behind the allocation)
    private static int Place(AcdNode entry, int attribute) => attribute < AcdNode.DefPlaces
        ? attribute
        : throw new InvalidOperationException($"The variable '$({entry.Name}.comment)' reads behind the default attributes of the entry: undefined in the reference program.");

    // a general qualifier: it comes before the application item
    private bool IsGeneral(AcdNode node) => node.Assoc && Index(node) < Index(acd.Application);

    // the entry an associated qualifier belongs to: the next one that is none
    private AcdNode MasterOf(AcdNode node) => acd.List.Skip(Index(node)).First(n => !n.Assoc);

    /// <summary>The text of the variable <c>today</c> (<c>dd/mm/yy</c>).</summary>
    internal static string Today() => (EmbossRunEnvironment.Current.RunDate ?? DateTime.Now).ToString("dd/MM/yy", CultureInfo.InvariantCulture);

    // acdGetAttr with an attribute name: the attributes of every item (default, information ...), those of the type, the calculated ones, then isdefined
    private string EntryAttribute(AcdNode entry, string value, string attribute)
    {
        if (entry.DefStr is not null && AttributeIndex(EmbossAcdLibrary.DefaultAttributes, attribute) is var d and >= 0)
            return d == AcdNode.DefDefault ? StoredDefault(entry) : entry.DefStr[Place(entry, d)];
        if (entry.AttrStr.Length > 0)
        {
            // the application item is no item of a type: it reads the table of the type whose number its keyword has, the second one (array)
            var table = entry.IsQtype ? entry.AttrTable : EmbossAcdLibrary.Types[1].Attributes;
            if (AttributeIndex(table, attribute) is var t and >= 0)
                return t < entry.AttrStr.Length ? entry.AttrStr[t] : throw new InvalidOperationException($"The variable '$({entry.Name}.{attribute})' reads behind the attributes of the entry: undefined in the reference program.");
        }

        if (CalculatedEntry(entry, attribute) is { } calculated)
            return calculated;
        if (attribute.Equals("isdefined", StringComparison.OrdinalIgnoreCase))
            return value.Length > 0 ? "Y" : "N";
        return "";
    }

    // the attribute default: what the pass has stored, else (no pass) the command line, else the attribute or the default of the type
    private string StoredDefault(AcdNode entry)
    {
        if (_stored.TryGetValue(entry, out string? stored))
            return stored;
        string? typed = entry.Assoc && !IsGeneral(entry) ? parsed.TypedAssoc(MasterOf(entry).Name, entry.Name, entry.PNum) : parsed.Typed(entry.Name);
        return typed is not null && !parsed.IsTyped(entry.Name) ? typed : Default(entry);
    }

    // SetStr by name (acdFindAttr over the calculated attributes of the type: the exact name, else the one name that begins with the text; several: a warning, none); null = the entry has no such attribute
    private string? CalculatedEntry(AcdNode entry, string attribute)
    {
        var values = _calculated.GetValueOrDefault(entry) ?? CalculateNow(entry);
        foreach (var (name, value) in values)
        {
            if (name == attribute)
                return value;
        }

        var found = values.Where(v => v.Name.StartsWith(attribute, StringComparison.Ordinal)).ToList();
        if (found.Count > 1)
            Warnings.Add($"Warning: Ambiguous attribute {attribute} ({string.Join(',', found.Select(v => v.Name))})");
        return found.Count == 1 ? found[0].Value : null;
    }

    // the calculated attributes of an entry that no pass has recorded (a run whose pass of acdSetAll could not be made): the sequences and sets of the command line are read
    private IReadOnlyList<(string Name, string Value)> CalculateNow(AcdNode entry)
    {
        if (!entry.IsQtype && !entry.Assoc)
            return [];
        switch (entry.Type?.Name)
        {
            case "sequence" or "seqall":
                if (Given(entry) is null)
                    throw new NotSupportedException($"The calculated attributes of the sequence item '{entry.Name}' that the run has not read.");
                ReadSequence(entry);
                RecordCalculated(entry, parsed.CalculatedAll(entry.Name));
                break;
            case "seqset" or "seqsetall":
                ReadSet(entry);
                break;
            case "string" or "pattern" or "regexp":
                RecordCalculated(entry, Length(ValStr(entry)));
                break;
            case "features" or "tree" or "distances" or "frequencies" or "discretestates" or "properties":
                throw new NotSupportedException($"The calculated attributes of the item '{entry.Name}' of type '{entry.Type!.Name}' that the run has not read.");
        }

        return _calculated.GetValueOrDefault(entry) ?? [];
    }

    /// <summary>The calculated attribute <c>length</c> of a string, pattern or regular expression (<c>strlen</c> of the reply).</summary>
    internal static Dictionary<string, string> Length(string reply) => new(StringComparer.Ordinal) { ["length"] = reply.Length.ToString(CultureInfo.InvariantCulture) };

    // acdCalcSeq, acdCalcSeqset, acdCalcSeqsetall, acdCalcFeat, acdCalcString, acdCalcRegexp, acdCalcTree, acdCalcDistances, acdCalcFrequencies, acdCalcDiscrete, acdCalcProperties
    private static readonly string[] SequenceCalculated = ["begin", "end", "length", "protein", "nucleic", "name", "usa"];

    private static readonly Dictionary<string, string[]> CalculatedAttributes = new(StringComparer.Ordinal)
    {
        ["sequence"] = SequenceCalculated,
        ["seqall"] = SequenceCalculated,
        ["seqset"] = [.. SequenceCalculated, "totweight", "count"],
        ["seqsetall"] = [.. SequenceCalculated, "totweight", "count", "multicount"],
        ["features"] = ["fbegin", "fend", "flength", "fprotein", "fnucleic", "fname", "fsize"],
        ["string"] = ["length"],
        ["pattern"] = ["length"],
        ["regexp"] = ["length"],
        ["tree"] = ["treecount", "speciescount", "haslengths"],
        ["distances"] = ["distancecount", "distancesize", "replicates", "hasmissing"],
        ["frequencies"] = ["freqlength", "freqsize", "freqloci", "freqgenedata", "freqcontinuous", "freqwithin"],
        ["discretestates"] = ["discretelength", "discretesize", "discretecount"],
        ["properties"] = ["propertylength", "propertysize"],
    };

    private readonly HashSet<AcdNode> _read = [];

    private readonly Dictionary<AcdNode, Dictionary<string, string>> _sets = [];

    // an input that cannot be read: the reply is refused (another one is asked for); a fatal error of the library (ajFatal: "USA List too deep") ends the program with its message
    private EmbossAcdDieException Unread(AcdNode item, EmbossFeatureReadContext context) => context.Fatal
        ? new EmbossAcdDieException([.. context.Messages]) { Exits = true }
        : new EmbossAcdDieException([.. context.Messages, $"Died: {acd.Program} terminated: Bad value for '-{item.Name}' and no prompt"]);

    /// <summary><c>acdSetSeqset</c> of a set given on the command line: the set is read, the name of the first input is saved for the output files.</summary>
    /// <exception cref="EmbossAcdDieException">The set cannot be read.</exception>
    public void ReadSet(AcdNode item)
    {
        if (_sets.ContainsKey(item))
            return;
        string usa = Given(item) ?? throw new NotSupportedException($"The sequence set '{item.Name}' that the run has not read.");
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
            throw Unread(item, context);
        if (context.Messages.Count > 0)
        {
            var take = ReadingMessages ?? throw new NotSupportedException($"The messages of the reading of the sequence set '{item.Name}' outside the pass of acdSetAll.");
            take(context.Messages);
        }

        parsed.RecordSet(item.Name, set);
        int len = set.Length;
        string first = set.Seqs.Count > 0 ? set.Seqs[0].Name : "";
        _sets[item] = new Dictionary<string, string>(StringComparer.Ordinal)
        {
            ["length"] = len.ToString(CultureInfo.InvariantCulture),
            ["protein"] = set.IsProt ? "Y" : "N",
            ["nucleic"] = set.IsNuc ? "Y" : "N",
            ["name"] = first,
            ["usa"] = usa,
            ["totweight"] = CFormat.Fixed(set.Seqs.Sum(x => x.Weight), 3),
            ["count"] = set.Seqs.Count.ToString(CultureInfo.InvariantCulture),
            ["multicount"] = sets.ToString(CultureInfo.InvariantCulture),
        };
        var q = parsed.Sequence(item.Name);
        RangeOfSet(item, q.Begin, q.End, set.Seqs.Count > 0 && set.Seqs[0].Reversed);
        parsed.SaveInput("", set.Usa);              // a set read from a file has no name of its own: the name of the file names the outputs
    }

    /// <summary>
    /// <c>$(set.begin)</c> and <c>$(set.end)</c> of a set that has been read, from the range of the set (<c>-sbegin</c> / <c>-send</c> or the replies of <c>-sask</c>), mirrored as <c>ajSeqsetReverse</c> mirrors it.
    /// </summary>
    public void RangeOfSet(AcdNode item, int rangeBegin, int rangeEnd, bool reversed)
    {
        if (!_sets.TryGetValue(item, out var set) || !int.TryParse(set["length"], NumberStyles.Integer, CultureInfo.InvariantCulture, out int len))
            return;
        if (reversed)
            (rangeBegin, rangeEnd) = (rangeEnd != 0 ? -rangeEnd : rangeBegin, rangeBegin != 0 ? -rangeBegin : rangeEnd);
        var (begin, end) = Range(len, rangeBegin, rangeEnd);
        set["begin"] = begin.ToString(CultureInfo.InvariantCulture);
        set["end"] = end.ToString(CultureInfo.InvariantCulture);
        RecordCalculated(item, set);
    }

    /// <summary><c>ajSeqGetBegin</c> and <c>ajSeqGetEnd</c>: the first and the last position (from 1) of the range begin..end of <paramref name="len"/> residues; 0 = not set, a negative position counts from the end.</summary>
    internal static (int Begin, int End) Range(int len, int rangeBegin, int rangeEnd)
    {
        int begin = 1;
        if (rangeBegin != 0)
            begin = 1 + EmbossInputSequence.PositionStart(len, 0, rangeBegin > 0 ? rangeBegin - 1 : rangeBegin);
        int end = len;
        if (rangeEnd != 0)
            end = 1 + EmbossInputSequence.PositionStart(len, begin - 1, rangeEnd > 0 ? rangeEnd - 1 : rangeEnd);
        return (begin, end);
    }

    /// <summary>A calculated attribute of the sequence item that is read (<c>Y</c> / <c>N</c> for <c>nucleic</c>).</summary>
    public string Calculated(AcdNode item, string attribute) => parsed.CalculatedOf(item.Name, attribute) ?? "";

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
        {
            _read.Remove(item);                                    // the reply that is refused is followed by another one
            throw Unread(item, context);
        }

        if (context.Messages.Count > 0)
        {
            var take = ReadingMessages ?? throw new NotSupportedException($"The messages of the reading of the sequence of the item '{item.Name}' outside the pass of acdSetAll.");
            take(context.Messages);
        }
    }

    /// <summary>The attribute <c>default</c> of an item no pass has recorded: the text of the ACD file, else the default of the types that store a constant one.</summary>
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
            case "tree" or "distances" or "frequencies" or "discretestates" or "properties" or "assembly" or "obo" or "refseq" or "resource" or "taxon" or "url" or "variation" or "text" or "xml":
                return "";
            default:
                throw new NotSupportedException($"The default that the library stores in an item of type '{item.Type?.Name}' that the run has not set.");
        }
    }

    private string? Given(AcdNode item) => item.Assoc && !IsGeneral(item) ? null : parsed.Raw(item.Name);

    /// <summary><c>ValStr</c> of an item no pass has recorded: the command-line value or the resolved default, read by the type (<c>acdSetBool</c> ... <c>acdSetString</c>).</summary>
    public string ValStr(AcdNode item)
    {
        if (_valStr.TryGetValue(item, out string? cached))
            return cached;
        if (IsGeneral(item))
            return parsed.Bool(item.Name, AcdCommandLine.TryToBool(item.DefStr![AcdNode.DefDefault], out bool on) && on) ? "Yes" : "No";
        if (item.Assoc)
            throw new NotSupportedException($"The value of the associated qualifier '{item.Name}' that the run has not set.");
        string type = item.Type?.Name ?? "";
        string result = type switch
        {
            "boolean" or "toggle" or "integer" or "float" or "list" or "string" => Read(item).Text,
            "sequence" or "seqall" or "seqset" or "seqsetall" or "infile" or "outfile" => Given(item) ?? Resolve(item, item.DefStr?[AcdNode.DefDefault] ?? ""),
            _ => throw new NotSupportedException($"The value of the item '{item.Name}' of type '{type}' that the run has not set."),
        };

        _valStr[item] = result;
        return result;
    }

    /// <summary><c>acdVarResolve</c> of the value the command line gave to an item (<c>acdReplyInit</c>): the entry of that item is the current one.</summary>
    public string ResolveGiven(AcdItem item, string value) => Resolve(NodeOf(item), value);

    // the entry of an item of the profile of the run
    private AcdNode NodeOf(AcdItem item)
    {
        if (item.General)
            return acd.List.First(n => n.Assoc && n.Name == item.Name);
        if (item.Master is not { } master)
            return ProgramItem(item.Name) ?? throw new InvalidOperationException($"The ACD file of the run has no item '{item.Name}'.");
        for (var pa = ProgramItem(master.Name)?.AssocQuals; pa is { Assoc: true }; pa = pa.Next)
        {
            if (pa.Name == item.Name)
                return pa;
        }

        throw new InvalidOperationException($"The item '{master.Name}' of the ACD file of the run has no qualifier '{item.Name}'.");
    }
}
