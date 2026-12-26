// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Analysis;

/// <summary>The program dies on a value of an ACD item (<c>acdSet*</c>: "Died: prog terminated: Bad value for '-name' with -auto defined"), after the messages of the library.</summary>
public sealed class EmbossAcdDieException(IReadOnlyList<string> messages) : Exception("The EMBOSS program died on a command-line value.")
{
    public IReadOnlyList<string> Messages { get; } = messages;

    /// <summary>The library ends the program where the error is found (<c>acdError</c>: <c>ajExitBad</c>): the reply that was being read is not followed by another one and there is no <c>Died:</c> line.</summary>
    public bool Exits { get; init; }
}

/// <summary>
/// The command line of an EMBOSS program resolved by the ACD library (<c>acdArgsParse</c>, <see cref="AcdCommandLine"/>) and read as <c>acdSetInt</c> / <c>acdSetBool</c> / <c>acdSetListSingle</c> read the items:
/// the typed values with the library's messages when a value is invalid (B09 WP61, F280).
/// </summary>
public sealed class EmbossAcdArgs
{
    private readonly AcdProfile _profile;
    private readonly AcdCommandLine _line;
    private readonly string _program;

    private EmbossAcdArgs(string program, AcdProfile profile, AcdCommandLine line)
    {
        _program = program;
        _profile = profile;
        _line = line;
        // ajUtilGetCmdline: the arguments of the run (the oracle runs every program with -auto)
        // acdArgSave: the qualifiers as typed (a value that is no word, or holds one of * ? [ ] { } | ! & ^, in double quotes)
        CommandLine = line.SavedCommandLine;
    }

    /// <summary>The arguments of the run as the library keeps them (<c>ajUtilGetCmdline</c>).</summary>
    public string CommandLine { get; }

    /// <summary>The arguments of the run one entry per argument, as the header of a report prints them.</summary>
    public IReadOnlyList<string> CommandLineEntries => _line.SavedEntries;

    /// <summary>Resolves the tokens of a command line (the qualifiers; the parameters are given as <c>-name value</c>).</summary>
    /// <exception cref="ArgumentException">A token the library would refuse (unknown or ambiguous qualifier, missing value).</exception>
    public static EmbossAcdArgs Parse(string program, IReadOnlyList<string> args)
    {
        var profile = EmbossAcdProfiles.Get(program);
        var line = new AcdCommandLine(profile, tied: false);
        line.Run(args);
        var args2 = new EmbossAcdArgs(program, profile, line);
        line.Resolver = (item, value) => args2.ResolveValue(item, value);
        return args2;
    }

    public AcdItem? Find(string name) => _profile.List.FirstOrDefault(i => i.Master is null && i.Name == name);

    private AcdItem? FindAssoc(string master, string name, int pnum) => _profile.List.FirstOrDefault(i => i.Master?.Name == master && i.Name == name && (pnum == 0 || i.PNum == pnum));

    private AcdItem? _stdoutItem, _stdinItem;
    private readonly HashSet<string> _opened = new(StringComparer.Ordinal);
    private string? _savedName, _savedSpec;
    private bool _savedFixed, _savedByObject;

    /// <summary>True when an input has given the output files their name for good (<c>acdInFileSet</c>): a later input does not change it.</summary>
    internal bool InputNameFixed => _savedFixed;

    /// <summary>The name of the input object that names the output files (<c>acdInFileSave</c>): null until an input has been opened.</summary>
    internal string? SavedInputName => _savedName;

    /// <summary>The USA of the first input (see <see cref="SavedInputName"/>).</summary>
    internal string? SavedInputSpec => _savedSpec;

    /// <summary>
    /// <c>acdInFileSave</c>: the input that names the output files of the program (<c>acdOutFilename</c>) - the name of its object (the first sequence, the feature table), else its USA. An input that does not
    /// <paramref name="fix"/> the name (a codon usage file) gives it only when there is none, and a later input replaces it.
    /// </summary>
    internal void SaveInput(string objectName, string inputSpec, bool fix = true, bool noSequence = false)
    {
        if (_savedFixed || (!fix && _savedName is not null) || (objectName.Length == 0 && inputSpec.Length == 0))
            return;
        _savedName = objectName;
        _savedSpec = inputSpec;
        _savedFixed = fix;
        _savedByObject = noSequence;
    }

    /// <summary>The saved input when it is no sequence (a file, a feature table, a codon usage file): the outputs are named after it, not after the sequence a program names them after. Else null.</summary>
    internal (string Name, string Spec)? NamingInput => _savedByObject ? (_savedName ?? "", _savedSpec ?? "") : null;

    /// <summary>The ACD file of the run (null: the files of the run hold none).</summary>
    internal AcdFile? FileOfRun { get; set; }

    /// <summary>
    /// The attribute <c>default</c> of the item in the ACD file of the run, its references resolved (<c>acdReplyInitC</c>): for the items the program reads as text (input files, sequence outputs); the booleans, numbers, lists and
    /// strings are read through <see cref="FileItem"/>. Null = the files of the run hold no ACD file or the item has no such attribute.
    /// </summary>
    internal Func<string, string?>? FileDefault { get; set; }

    /// <summary>The text of an item: the command line, else the default of the ACD file of the run (<see cref="FileDefault"/>); null = the program uses the default of its installed file.</summary>
    public string? RawOrDefault(string name) => Raw(name) ?? FileDefault?.Invoke(name);

    /// <summary>The default an item of the ACD file of the run gives to one of its associated qualifiers (the attribute <c>gdesc:</c> of a graph); null = no ACD file, or none.</summary>
    internal Func<string, string, string?>? FileAssocDefault { get; set; }

    /// <summary>The reply of an output item that is not on the command line as the ACD file of the run makes it (<c>EmbossAcdPrompts.OutputDefault</c>); null = the program uses the name of its installed file.</summary>
    internal Func<string, string?>? FileOutput { get; set; }

    /// <summary>The value of the output item <paramref name="name"/>: the command line, else the reply of the ACD file of the run; null = the program uses the name of its installed file.</summary>
    internal string? OutputValue(string name)
    {
        string? given = Raw(name);
        // an empty value of a nullok and nulldefault output is the default name (acdDefinedEmpty)
        return given is null || (given.Length == 0 && FileFlag(name, "nullok") && FileFlag(name, "nulldefault")) ? FileOutput?.Invoke(name) ?? given : given;
    }

    /// <summary>Whether the ACD file of the run holds the item <paramref name="name"/>.</summary>
    internal bool HasFileItem(string name) => FileOfRun?.List.Any(n => !n.Assoc && n.IsQtype && n.Name == name) == true;

    /// <summary>Whether the item <paramref name="name"/> of the ACD file of the run sets the flag attribute <paramref name="attribute"/> (<c>nullok</c>, <c>nulldefault</c>).</summary>
    public bool FileFlag(string name, string attribute)
        => FileOfRun?.List.FirstOrDefault(n => !n.Assoc && n.IsQtype && n.Name == name) is { } node && AcdFile.ToBool(node.AttrValueStr(attribute, "N"), out bool set) && set;

    /// <summary>
    /// The value of a boolean, number, list or string item as the ACD file of the run sets it (its default, limits and menu: <c>AcdValues.ReadItem</c>); null = the files of the run hold no ACD file or no such item.
    /// </summary>
    internal Func<string, (AcdValues.ItemValue Value, IReadOnlyList<string> Warnings)?>? FileItem { get; set; }

    private AcdValues.ItemValue? FromFile(string name, EmbossFeatureReadContext? context)
    {
        if (FileItem?.Invoke(name) is not { } read)
            return null;
        if (context is not null)
        {
            foreach (string warning in read.Warnings)
                ItemWarn(name, context, warning["Warning: ".Length..]);
        }

        Record(name, read.Value.Text);
        return read.Value;
    }

    /// <summary>The warnings of the ACD expressions of the command line (<c>ACD expression invalid @(...)</c>): <c>acdSetAll</c> resolves every value of the command line before the program reads its items, so they come first on the error stream.</summary>
    internal List<string> AcdMessages { get; } = [];

    private readonly Dictionary<AcdItem, string> _valStr = [];
    private readonly Dictionary<AcdItem, Dictionary<string, string>> _calculated = [];

    /// <summary>The variables of the configuration files for <c>@(value:name)</c> (<c>ajNamGetValueS</c>); null = none.</summary>
    internal Func<string, string?>? NamedValues { get; set; }

    /// <summary><c>ajNamGetValueS</c>, else <c>ajNamGetenvS</c> of the name (the environment of the machine is not part of the port).</summary>
    internal string? NamedValue(string name) => NamedValues?.Invoke(name);

    /// <summary>The item has been processed and holds <paramref name="valStr"/> (<c>ValStr</c> of <c>acdSetXxx</c>: what <c>$(item)</c> gives).</summary>
    internal void Record(string name, string valStr)
    {
        if (Find(name) is { } item)
            _valStr[item] = valStr;
    }

    private static string YesNo(bool v) => v ? "Yes" : "No";

    /// <summary>
    /// <c>ValStr</c> of an item as <c>acdGetAttr</c> gives it: the value the program read, else the command line's text read by the type of the item (a general qualifier, an associated qualifier of a sequence: the
    /// default of its type); null = the port does not keep the value of the item (row R15-12t2).
    /// </summary>
    internal string? ValStr(AcdItem item)
    {
        if (_valStr.TryGetValue(item, out string? recorded))
            return recorded;
        string? given = _line.Value(item);
        bool boolean = item.Type is "boolean" or "toggle";
        if (given is null)
        {
            if (item.General && boolean)
                return YesNo(item.Name is "auto" or "warning" or "error" or "fatal" or "die");      // the oracle runs with -auto
            return item.Master is { } master ? AssocDefault(master, item) : null;
        }

        if (boolean)
            return AcdCommandLine.TryToBool(given, out bool b) ? YesNo(b) : null;
        if (item.Type == "integer")
            return AcdCommandLine.TryToInt(given, out int i) ? i.ToString(System.Globalization.CultureInfo.InvariantCulture) : null;
        if (item.Type == "float")
            return CStr.ToFloat(given, out float f) ? CFormat.Fixed(f, 3) : null;
        return item.Type is "string" or "sequence" or "seqall" ? given : null;
    }

    // the value of an associated qualifier that was not given: the value the ACD file of the program gives it, else the default of the table of the type of its item (null = an expression the port does not evaluate)
    private string? AssocDefault(AcdItem master, AcdItem item)
    {
        string kind, text;
        if (EmbossAcdAssocDefaults.Override(_program, master.Name, item.Name) is { } fromFile)
        {
            if (fromFile == "\0")
                return null;
            (kind, text) = (item.Type, fromFile);
        }
        else if (!EmbossAcdAssocDefaults.TryGet(master.Type, item.Name, out kind, out text))
        {
            return null;
        }

        if (kind == "boolean")
        {
            if (text.Length == 0)
                return "No";
            return AcdCommandLine.TryToBool(text, out bool b) ? YesNo(b) : null;
        }

        if (kind == "integer")
            return text.Length == 0 ? "0" : text;
        return kind == "string" ? text : null;
    }

    /// <summary>The calculated attributes of an input of data (<c>acdSetTree</c> ...: <c>SetStr</c>).</summary>
    internal void RecordCalculated(string name, Dictionary<string, string> attributes)
    {
        if (Find(name) is { } item)
            _calculated[item] = attributes;
    }

    /// <summary>The calculated attributes of the item <paramref name="name"/> that the reading recorded (none: empty).</summary>
    internal IReadOnlyDictionary<string, string> CalculatedAll(string name) => Find(name) is { } item && _calculated.TryGetValue(item, out var attributes) ? attributes : new Dictionary<string, string>();

    /// <summary>
    /// The values of the command line are resolved by <paramref name="resolve"/>: the pass of <c>acdSetAll</c> over the ACD file of the run resolves a reference in the value of an item when it processes the item
    /// (B09 WP112z).
    /// </summary>
    internal void ResolveWith(Func<AcdItem, string, string> resolve) =>
        _line.Resolver = (item, value) =>
        {
            if (_resolved.TryGetValue(item, out var cached) && cached.Raw == value)
                return cached.Result;
            string result = resolve(item, value);
            _resolved[item] = (value, result);
            return result;
        };

    /// <summary>The values of the command line that have been resolved.</summary>
    internal IReadOnlyDictionary<AcdItem, (string Raw, string Result)> Resolved => _resolved;

    /// <summary>The program takes over the values that the pass of <c>acdSetAll</c> resolved: a failure of a reference has ended the run in the pass, its warnings are printed there.</summary>
    internal void AdoptResolved(IReadOnlyDictionary<AcdItem, (string Raw, string Result)> pass)
    {
        foreach (var (item, resolved) in pass)
            _resolved[item] = resolved;
        (_pending, _pendingIndex) = (null, int.MaxValue);
    }

    /// <summary>The calculated attribute of the sequence item <paramref name="name"/> (see <see cref="Calculated"/>); null = no such attribute or the item is not recorded.</summary>
    internal string? CalculatedOf(string name, string attribute) => Find(name) is { } item ? Calculated(item, attribute) : null;

    /// <summary>A calculated attribute of the sequence item (<c>acdSetSeq</c> ... <c>SetStr</c>: <c>begin end length protein nucleic name usa</c>); null = no such attribute or the item has none.</summary>
    internal string? Calculated(AcdItem item, string attribute) =>
        _calculated.TryGetValue(item, out var attributes) && attributes.TryGetValue(attribute.ToLowerInvariant(), out string? value) ? value : null;

    /// <summary>
    /// The sequence input <paramref name="parameter"/> has been opened (<c>acdSetSeq</c> / <c>acdSetSeqall</c>): its value is the USA as it was given, its calculated attributes those of the first sequence
    /// (<paramref name="first"/> null: no sequence, all zero and empty).
    /// </summary>
    /// <summary>The value of a sequence set item (<c>$(sequence)</c>, the associated qualifiers' defaults) once the program has read it; the attributes of a set are not kept.</summary>
    public void RecordSet(string parameter, EmbossSeqset? set = null)
    {
        if (Find(parameter) is not { } item)
            return;
        _valStr[item] = _line.Value(item) ?? "";
        if (set is null)
            return;
        string yn(bool v) => v ? "Y" : "N";
        // acdSetSeqset: length (ajSeqsetGetLen), protein, nucleic and count of the set; the other attributes (begin, end, name, usa, weight) are not kept
        _calculated[item] = new Dictionary<string, string>(StringComparer.Ordinal)
        {
            ["length"] = set.Length.ToString(System.Globalization.CultureInfo.InvariantCulture),
            ["protein"] = yn(set.IsProt),
            ["nucleic"] = yn(set.IsNuc),
            ["count"] = set.Seqs.Count.ToString(System.Globalization.CultureInfo.InvariantCulture),
        };
    }

    internal void RecordSequence(string parameter, EmbossSeq? first, bool single)
    {
        if (Find(parameter) is not { } item)
            return;
        _valStr[item] = _line.Value(item) ?? "";
        string yn(bool v) => v ? "Y" : "N";
        var attributes = new Dictionary<string, string>(StringComparer.Ordinal);
        if (first is null)
        {
            attributes["begin"] = attributes["end"] = attributes["length"] = "0";
            attributes["nucleic"] = attributes["protein"] = "N";
            attributes["name"] = attributes["usa"] = "";
        }
        else
        {
            int length = first.Seq.Length;
            int begin = EmbossSeqRange.GetBegin(first), end = EmbossSeqRange.GetEnd(first);
            if (single && first.Rev && !first.Reversed)
                (begin, end) = (length - end + 1, length - begin + 1);                 // ajSeqReverseDo: the range of the reversed sequence
            attributes["begin"] = begin.ToString(System.Globalization.CultureInfo.InvariantCulture);
            attributes["end"] = end.ToString(System.Globalization.CultureInfo.InvariantCulture);
            attributes["length"] = length.ToString(System.Globalization.CultureInfo.InvariantCulture);
            attributes["nucleic"] = yn(EmbossSeqType.IsNuc(first.Type, first.Seq.ToString()));
            attributes["protein"] = yn(EmbossSeqType.IsProt(first.Type, first.Seq.ToString()));
            attributes["name"] = first.Name;
            attributes["usa"] = single ? SequenceUsa(first) : _line.Value(item) ?? "";
        }

        _calculated[item] = attributes;
        if (first is null)
        {
            _ranges.Remove(item);
            return;
        }

        // the range as it was given: ajSeqReverseDo has mirrored the range of a sequence that is reversed
        var (rangeBegin, rangeEnd) = first.Reversed ? (-first.End, -first.Begin) : (first.Begin, first.End);
        _ranges[item] = new SequenceRange(first.Seq.Length, rangeBegin, rangeEnd, first.Rev || first.Reversed, single, single ? SequenceUsaName(first) : "");
    }

    private readonly Dictionary<string, int> _objectFormats = new(StringComparer.Ordinal);

    /// <summary><c>thys-&gt;Format</c> of the sequence object of the input <paramref name="parameter"/> (0 = none), see <see cref="EmbossFeatureReadContext.ObjectFormat"/>.</summary>
    internal int ObjectFormat(string parameter) => _objectFormats.GetValueOrDefault(parameter);

    internal void SetObjectFormat(string parameter, int format) => _objectFormats[parameter] = format;

    internal IReadOnlyDictionary<string, int> ObjectFormats => _objectFormats;

    internal void CopyObjectFormats(IReadOnlyDictionary<string, int> formats)
    {
        foreach (var (parameter, format) in formats)
            _objectFormats[parameter] = format;
    }

    private sealed record SequenceRange(int Length, int Begin, int End, bool Reverse, bool Single, string UsaName);

    private readonly Dictionary<AcdItem, SequenceRange> _ranges = [];

    /// <summary>
    /// The replies of <c>-sask</c> to a sequence item that has been read (0 = not asked): its calculated <c>begin</c>, <c>end</c> and <c>usa</c> are those of the range that the replies set (<c>acdSetSeq</c> reverses the
    /// sequence before it keeps them, <c>acdSetSeqall</c> does not).
    /// </summary>
    internal void RecordAsked(string parameter, int begin, int end, bool reverse)
    {
        if (Find(parameter) is not { } item || !_ranges.TryGetValue(item, out var range) || !_calculated.TryGetValue(item, out var attributes))
            return;
        int givenBegin = begin != 0 ? begin : range.Begin, givenEnd = end != 0 ? end : range.End;
        bool reversed = range.Reverse || reverse;
        var (first, last) = range.Single && reversed ? (-givenEnd, -givenBegin) : (givenBegin, givenEnd);
        var (calculatedBegin, calculatedEnd) = AcdValues.Range(range.Length, first, last);
        attributes["begin"] = calculatedBegin.ToString(System.Globalization.CultureInfo.InvariantCulture);
        attributes["end"] = calculatedEnd.ToString(System.Globalization.CultureInfo.InvariantCulture);
        if (range.Single)
            attributes["usa"] = range.UsaName + UsaRange(givenBegin, givenEnd, reversed);
    }

    // ajSeqGetUsaS of the sequence of acdSetSeq: seqMakeUsa with the range as the sequence holds it
    private static string SequenceUsa(EmbossSeq t) =>
        SequenceUsaName(t) + (t.Reversed ? UsaRange(-t.End, -t.Begin, true) : UsaRange(t.Begin, t.End, false));

    private static string SequenceUsaName(EmbossSeq t)
    {
        if (t.Db.Length > 0)
            return $"{t.Db}-id:{t.Entryname}";
        if (t.Entryname.Length > 0)
            return $"{t.Formatstr}::{t.Filename}:{t.Entryname}";
        return $"{t.Formatstr}::{t.Filename}";
    }

    // the range of a USA as it was given: "[begin:end]" with ":r" for a reversed sequence; nothing when the range is the whole sequence
    private static string UsaRange(int begin, int end, bool reversed)
    {
        string b = begin != 0 ? begin.ToString(System.Globalization.CultureInfo.InvariantCulture) : "";
        string e = end != 0 ? end.ToString(System.Globalization.CultureInfo.InvariantCulture) : "";
        string range = $"[{b}:{e}{(reversed ? ":r" : "")}]";
        return range.Length > 3 ? range : "";
    }

    private EmbossAcdDieException? _pending;
    private int _pendingIndex = int.MaxValue;

    /// <summary>The variable error of the command line that ends the run (null = none): see <see cref="ResolveReferences"/>.</summary>
    internal EmbossAcdDieException? Pending => _hit ? null : _pending;
    private bool _hit;

    /// <summary>
    /// The run died on an item that comes BEFORE the item whose variable fails (<see cref="Pending"/>): <c>acdSetAll</c> processes the items in order, so the death of the earlier item is what the library reports (the failing variable is never looked at).
    /// </summary>
    /// <param name="stderr">The error stream of the run (<c>Died: prog terminated: Bad value for '-item' with -auto defined</c>).</param>
    internal bool DiedBeforePending(string stderr)
    {
        if (_pending is null)
            return false;
        var m = System.Text.RegularExpressions.Regex.Match(stderr, @"Died: \S+ terminated: Bad value for '-([^']+)' with -auto defined", System.Text.RegularExpressions.RegexOptions.CultureInvariant);
        return m.Success && Find(m.Groups[1].Value) is { } item && IndexOf(item) < _pendingIndex;
    }

    /// <summary>
    /// <c>acdSetAll</c> processes every item of the ACD file in the order of the list, so a variable reference in a value that the command line gave fails whether or not the program reads the item (B09 WP112n, F460);
    /// with <paramref name="checkValues"/> (a run without the ACD file, whose pass cannot be made) so does a value that the type of a boolean or number item cannot read (B09 WP112y).
    /// The failure is kept: the program runs as usual until it reads the item that fails or one that follows it in the list (<see cref="Raw(string)"/> throws it then; what the earlier items did, their warnings and opened output
    /// files, happened before), and <see cref="Pending"/> is raised at the end of a run that read none.
    /// </summary>
    internal void ResolveReferences(bool checkValues)
    {
        for (int i = 0; i < _profile.Order.Count; i++)
        {
            if (_profile.Order[i].Item is not { } item || _line.Given(item) is not { } given)
                continue;
            try
            {
                var warnings = new List<string>();
                string value = EmbossAcdVariables.HasReference(given) ? EmbossAcdVariables.Resolve(_program, _profile, item, given, this, warnings.Add) : given;
                // the associated qualifiers of an item are read in the order of its library function (the writers of the run do that), not in the order of the list
                if (!checkValues || item.General || item.Master is not null || BadValue(item.Type, value) is not { } error)
                    continue;
                _pending = new EmbossAcdDieException([.. warnings, error, $"Died: {_program} terminated: Bad value for '-{item.Name}' with -auto defined"]);
                _pendingIndex = i;
                return;
            }
            catch (EmbossAcdDieException e)
            {
                _pending = e;
                _pendingIndex = i;
                return;
            }
            catch (NotSupportedException)
            {
                // the value of an item the port does not keep: the reading of the item reports it
            }
        }
    }

    /// <summary><c>acdBadVal</c> of a value that the type of a boolean or number item cannot read (<c>acdSetBool</c>, <c>acdSetInt</c>, <c>acdSetFloat</c>); null = it can, or the item is of another type.</summary>
    internal static string? BadValue(string type, string value) => type switch
    {
        "integer" => value == "default" || AcdCommandLine.TryToInt(value, out _) ? null : $"Error: Invalid integer value '{value}'",
        "float" => CStr.ToFloat(value, out _) ? null : $"Error: Invalid decimal value '{value}', please try again",
        "boolean" or "toggle" => AcdCommandLine.TryToBool(value, out _) ? null : $"Error: Invalid Y/N value '{value}'",
        _ => null,
    };

    // an item that comes after the first failing one is not looked at by acdSetAll: its reference is no error of the run
    private string ResolveValue(AcdItem item, string value)
    {
        if (_resolved.TryGetValue(item, out var cached) && cached.Raw == value)
            return cached.Result;
        if (_pending is not null)
        {
            bool before = false;
            for (int i = 0; i < _pendingIndex && !before; i++)
                before = ReferenceEquals(_profile.Order[i].Item, item);
            if (!before)
                return value;
        }

        // acdSetAll processes the items in the order of the list: the earlier items have been resolved (and their warnings printed) when this one is
        int index = _profile.Order.ToList().FindIndex(e => ReferenceEquals(e.Item, item));
        for (int i = 0; i < index; i++)
        {
            if (_profile.Order[i].Item is not { } earlier || _resolved.ContainsKey(earlier) || _line.Given(earlier) is not { } given || !EmbossAcdVariables.HasReference(given))
                continue;
            try
            {
                string unused = EmbossAcdVariables.Resolve(_program, _profile, earlier, given, this, m => AcdWarn(earlier, m));
                _resolved[earlier] = (given, unused);
            }
            catch (Exception e) when (e is EmbossAcdDieException or NotSupportedException)
            {
                // the failure of an item is reported when the program reads it (Barrier)
            }
        }

        // acdVarResolve of the value of the item as the library processes it: the warnings of the expressions come in the order of the items, between the messages of the items the program reads
        string result = EmbossAcdVariables.Resolve(_program, _profile, item, value, this, m => AcdWarn(item, m));
        _resolved[item] = (value, result);
        return result;
    }

    private readonly Dictionary<AcdItem, (string Raw, string Result)> _resolved = [];
    private EmbossFeatureReadContext? _context;

    private readonly List<(int Index, string Message)> _tags = [];
    private readonly Dictionary<AcdItem, int> _index = [];

    // the position of the item in the list the library processes (acdSetAll); a general or unknown name last
    private int IndexOf(AcdItem? item)
    {
        if (item is null)
            return int.MaxValue;
        if (_index.TryGetValue(item, out int known))
            return known;
        int i = _profile.Order.ToList().FindIndex(e => ReferenceEquals(e.Item, item));
        _index[item] = i < 0 ? int.MaxValue : i;
        return _index[item];
    }

    /// <summary>The warnings the items of the command line make (a range warning of a value, an expression that is no function) with the position of the item in the list the library processes, in the order the program read them.</summary>
    internal List<(int Index, string Message)> ItemWarnings { get; } = [];

    private int _sequenceIndex = -1, _openMessages;
    private int? _lateAt;

    /// <summary>A library call that reads the items of the command line as it needs them (a report whose qualifiers it reads after the features) has made <paramref name="messages"/> messages when it reads the next item.</summary>
    public void NoteReading(int messages) => _lateAt = messages;

    private void ItemWarn(string name, EmbossFeatureReadContext context, string text)
    {
        context.Warn(text);
        var entry = (IndexOf(Find(name)), "Warning: " + text);
        _tags.Add(entry);
        ItemWarnings.Add(entry);
    }

    /// <summary>The sequence input was opened: the messages the opening added (<paramref name="added"/>) belong to the item <paramref name="parameter"/>; <paramref name="ownWarnings"/> of the new messages are warnings of the items.</summary>
    internal void NoteOpening(string parameter, IReadOnlyList<string> added, int ownWarnings)
    {
        _sequenceIndex = IndexOf(Find(parameter));
        _openMessages = added.Count - ownWarnings;
        foreach (string message in added)
            _tags.Add((_sequenceIndex, message));
    }

    /// <summary>
    /// The messages of a library call that took the command line as text (it read the input again): the warnings of the items of the command line that the library call could not see are put where the library
    /// processes the items - those of the items in front of the sequence first, those of the later items after the messages of the opening of the sequence.
    /// </summary>
    internal IReadOnlyList<string> Compose(IReadOnlyList<string> requestMessages)
    {
        if (ItemWarnings.Count == 0)
            return requestMessages;
        int keep = Math.Min(Math.Max(_lateAt ?? _openMessages, 0), requestMessages.Count);
        var sorted = ItemWarnings.Select((w, i) => (w.Index, w.Message, Order: i)).OrderBy(w => w.Index).ThenBy(w => w.Order).ToList();
        int slot = _sequenceIndex;
        if (Find("features") is { Type: "features" } features)
            slot = Math.Max(slot, IndexOf(features));                   // the features of a separate item are read after the sequence
        var result = new List<string>();
        result.AddRange(sorted.Where(w => w.Index < slot).Select(w => w.Message));
        result.AddRange(requestMessages.Take(keep));
        result.AddRange(sorted.Where(w => w.Index >= slot).Select(w => w.Message));
        result.AddRange(requestMessages.Skip(keep));
        return result;
    }

    /// <summary>The lines of the error stream that are messages of items, in the order the library processes the items (the program read them in its own order).</summary>
    internal string OrderStderr(string stderr)
    {
        if (_tags.Count < 2 || stderr.Length == 0)
            return stderr;
        string[] lines = stderr.Split('\n');
        var slots = new List<(int Line, int Index, string Message)>();
        var used = new HashSet<int>();
        foreach (var (index, message) in _tags)
        {
            for (int j = 0; j < lines.Length; j++)
            {
                if (lines[j] != message || !used.Add(j))
                    continue;
                slots.Add((j, index, message));
                break;
            }
        }

        slots.Sort((x, y) => x.Line.CompareTo(y.Line));         // the lines the messages are in, in the order of the stream

        var ordered = slots.Select((s, i) => (s.Index, s.Message, Order: i)).OrderBy(s => s.Index).ThenBy(s => s.Order).ToList();
        for (int k = 0; k < slots.Count; k++)
            lines[slots[k].Line] = ordered[k].Message;
        return string.Join('\n', lines);
    }

    private void AcdWarn(AcdItem item, string message)
    {
        var entry = (IndexOf(item), message);
        _tags.Add(entry);
        ItemWarnings.Add(entry);
        if (_context is not null)
            _context.Messages.Add(message);
        else
            AcdMessages.Add(message);
    }

    /// <summary>The run state <paramref name="context"/> is the one whose messages the run prints (<see cref="Attach"/>).</summary>
    internal bool Holds(EmbossFeatureReadContext context) => ReferenceEquals(_context, context);

    /// <summary>The messages the program printed before an item died that it did not catch itself (the run state it attached).</summary>
    internal IReadOnlyList<string> PrintedMessages => _context?.Messages ?? [];

    /// <summary>The messages of the items in front of the item whose value failed (the run died there: what the program did later never happened), in the order of the items.</summary>
    internal IReadOnlyList<string> MessagesBeforePending() =>
        [.. _tags.Select((t, i) => (t.Index, t.Message, Order: i)).Where(t => t.Index < _pendingIndex).OrderBy(t => t.Index).ThenBy(t => t.Order).Select(t => t.Message)];

    private static readonly AsyncLocal<EmbossAcdArgs?> Running = new();

    /// <summary>The command line of the run in progress (<see cref="EmbossProgramRunner"/>): the run state a program creates is attached to it (<see cref="EmbossProgramBase.Context(string)"/>).</summary>
    internal static EmbossAcdArgs? CurrentRun
    {
        get => Running.Value;
        set => Running.Value = value;
    }

    /// <summary>The run state of the program: the warnings of the expressions that were resolved before it existed come first, the later ones go to it in the order of the items.</summary>
    internal void Attach(EmbossFeatureReadContext context)
    {
        if (ReferenceEquals(_context, context))
            return;
        _context = context;
        if (AcdMessages.Count > 0)
        {
            context.Messages.InsertRange(0, AcdMessages);
            AcdMessages.Clear();
        }
    }

    /// <summary>
    /// The values of the items of the command line that hold a reference and that the program did not read (<c>acdSetAll</c> resolves every item): their warnings, in the order of the items (a program that died
    /// stopped at an item: the items after it are not resolved).
    /// </summary>
    internal void ResolveUnread()
    {
        _context = null;                                    // the program has finished: the warnings go in front of its messages
        for (int i = 0; i < _profile.Order.Count; i++)
        {
            if (_profile.Order[i].Item is not { } item || _line.Given(item) is not { } given || !EmbossAcdVariables.HasReference(given) || _resolved.ContainsKey(item))
                continue;
            try
            {
                ResolveValue(item, given);
            }
            catch (Exception e) when (e is EmbossAcdDieException or NotSupportedException)
            {
                return;
            }
        }
    }

    private void Barrier(AcdItem item)
    {
        // the associated qualifiers of an item come in front of it in the list, but the program reads them right after the item itself: the failure of one of them is raised by that read
        if (_pending is null || _profile.Order[_pendingIndex].Item is { Master: { } owner } && ReferenceEquals(owner, item))
            return;
        for (int i = _pendingIndex; i < _profile.Order.Count; i++)
        {
            if (!ReferenceEquals(_profile.Order[i].Item, item))
                continue;
            _hit = true;
            throw _pending;
        }
    }

    /// <summary>The output files an item opened (the library creates a file when it opens the item, so it exists although a later item stops the program).</summary>
    internal IReadOnlyCollection<string> OpenedOutputs => _opened;

    private static readonly string[] DirectoryQualifiers = ["odirectory", "osdirectory", "ofdirectory", "rdirectory", "adirectory"];

    private static readonly HashSet<string> LateTypes = ["infile", "datafile", "filelist", "string"];

    /// <summary>The inputs read after the outputs are open whose name an output of the command line carries too are read empty (<see cref="EmbossRunDisk.ReadLate"/>).</summary>
    internal void NoteLateInputs(IReadOnlyDictionary<string, string> files)
    {
        var outputs = new HashSet<string>(StringComparer.Ordinal);
        foreach (var output in _profile.List.Where(i => i.Master is null && OutputTypes.Contains(i.Type)))
        {
            if (_line.Given(output) is not { Length: > 0 } typed)
                continue;
            // the directory qualifier of the output is put in front of a name that has none
            string directory = DirectoryQualifiers.Select(q => TypedAssoc(output.Name, q, 0)).FirstOrDefault(v => v is { Length: > 0 }) ?? "";
            outputs.Add(EmbossOutPath.Listed(EmbossOutPath.Combine(EmbossOutPath.FixDirectory(directory), EmbossProgramBase.SeqFileName(typed))));
        }

        if (outputs.Count == 0)
            return;
        foreach (var item in _profile.List.Where(i => i.Master is null && LateTypes.Contains(i.Type)))
        {
            if (_line.Given(item) is not { Length: > 0 } value || (item.Type == "string" && !value.StartsWith('@')))
                continue;
            string given = value.TrimStart('@');
            // a wildcard is opened in front of the outputs: it stands for the first of the files that are there then
            string name = EmbossOutPath.Listed(EmbossSeqall.IsWildName(given) && EmbossSeqall.Matching(files, given) is [var first, ..] ? first : given);
            if (outputs.Contains(name))
                Disk.ReadLate(name);
        }
    }

    /// <summary>The files of the run that are both read and written.</summary>
    internal EmbossRunDisk Disk { get; set; } = new();

    /// <summary>An output of the program opens <paramref name="path"/>: the file is emptied for the inputs that read it (<c>fopen</c> "w").</summary>
    public void OutputOpens(string path) => Disk.Open(path);

    /// <summary>The output that opened <paramref name="path"/> gives the text it has written at any moment through <paramref name="written"/>: a program that reads its own output finds in the file what is written so far (whole blocks).</summary>
    public void OutputWritten(string path, Func<string> written) => Disk.Live(path, written);

    /// <summary>An output item opened <paramref name="path"/> (a name of the work directory; the standard streams and absolute names are no files of it); with <paramref name="append"/> the file keeps what it holds.</summary>
    public void NoteOpened(string path, bool append = false)
    {
        if (!append)
            Disk.Open(path);
        if (path.Length == 0 || path is "stdout" or "stderr" || path.StartsWith('/'))
            return;
        string name = string.Join('/', path.Split('/').Where(p => p.Length > 0 && p != "."));   // the name in the work directory: no empty or "." component
        if (name.Length > 0)
            _opened.Add(name);
    }

    private static readonly HashSet<string> OutputTypes = ["outfile", "align", "report", "seqout", "seqoutall", "seqoutset", "featout", .. EmbossAcdPrompts.OutTypes.Keys];
    private static readonly HashSet<string> InputTypes = ["sequence", "seqall", "seqset", "seqsetall"];

    /// <summary>
    /// <c>-stdout</c> / <c>-filter</c> (<c>acdOutFilename</c>, <c>acdSetAll</c>): the FIRST output of the program (in ACD order) is <c>stdout</c> unless the command line named it, and with <c>-filter</c> the first sequence input is
    /// <c>stdin</c> (empty in a run). The programs read the items through <see cref="Raw(string)"/>, so the defaults are given there (the saved command line, <see cref="CommandLine"/>, keeps only what was typed).
    /// </summary>
    internal void SetApplicationDefaults(bool stdout, bool filter)
    {
        if (stdout || filter)
            _stdoutItem = _profile.List.Where(i => i.Master is null && OutputTypes.Contains(i.Type)).OrderBy(i => i.IsParam ? i.PNum : int.MaxValue).FirstOrDefault();      // the parameters come first in the ACD files
        if (filter)
            _stdinItem = _profile.List.FirstOrDefault(i => i.Master is null && i.IsParam && InputTypes.Contains(i.Type));
    }

    /// <summary>The text of an item (a parameter or a qualifier) as the command line gave it; null = not given.</summary>
    public string? Raw(string name)
    {
        if (Find(name) is not { } item)
            return null;
        Barrier(item);
        string? given = _line.Value(item);
        if (given is null && ReferenceEquals(item, _stdoutItem))
            return "stdout";
        if (given is null && ReferenceEquals(item, _stdinItem))
            return "stdin";
        return given;
    }

    /// <summary>The text of an item as typed, its references not resolved: what <c>acdArgsParse</c> leaves in the default of the item (B09 WP112w: <c>-help</c> prints it); null = not given.</summary>
    internal string? Typed(string name) => Find(name) is { } item ? _line.Given(item) : null;

    /// <summary><see cref="Typed"/> of an associated qualifier.</summary>
    internal string? TypedAssoc(string master, string name, int pnum) => FindAssoc(master, name, pnum) is { } item ? _line.Given(item) : null;

    /// <summary>The text of an associated qualifier (<c>-osformat</c> of the output <c>outseq</c>, number 0: unnumbered); null = not given.</summary>
    public string? RawAssoc(string master, string name, int pnum = 0)
    {
        if (FindAssoc(master, name, pnum) is not { } item)
            return null;
        Barrier(item);
        return _line.Value(item);
    }

    /// <summary>A value the ACD file of the run gives to the qualifier <paramref name="name"/> of the application (<c>-auto</c>, <c>-stdout</c> ...): <c>acdSetQualAppl</c> reads it where the command line gave none.</summary>
    internal void SetApplicationValue(string name, string value)
    {
        if (Find(name) is { General: true } item)
            _line.SetFileValue(item, value);
    }

    /// <summary>The reply of a prompt for the item <paramref name="name"/> (<see cref="Raw(string)"/> gives it from now on).</summary>
    internal bool IsTyped(string name) => _typed.Contains(name);

    /// <summary>The value of the item <paramref name="name"/> was typed at its prompt (the validation of a value of the command line sets it as well: that one is not typed).</summary>
    internal void NoteTyped(string name) => _typed.Add(name);

    private readonly HashSet<string> _typed = new(StringComparer.Ordinal);

    internal void SetReply(string name, string value)
    {
        if (Find(name) is { } item)
            _line.SetReply(item, value);
    }

    /// <summary>The reply of a prompt for the associated qualifier <paramref name="name"/> of <paramref name="master"/> (the sequence questions of <c>-sask</c>).</summary>
    internal void SetReply(string master, string name, int pnum, string value)
    {
        if (FindAssoc(master, name, pnum) is { } item)
            _line.SetReply(item, value);
    }

    /// <summary>
    /// The replies of the run as <c>ajUtilGetInputs</c> keeps them (<c>acdUserSavereply</c>: <c>-item reply</c>, a reply that is no word in double quotes): the headers of the reports and alignments print them behind the command line.
    /// </summary>
    internal IReadOnlyList<string> SavedInputs { get; set; } = [];

    private readonly Dictionary<string, (int Begin, int End)> _setRanges = new(StringComparer.Ordinal);

    internal void SetRangeReply(string name, int begin, int end) => _setRanges[name] = (begin, end);

    /// <summary>
    /// The range the replies of <c>-sask</c> gave to a sequence set (<c>seqset-&gt;Begin</c> / <c>End</c>; 0 = none): it is the range of the set only, its members have been read and keep their residues (<c>acdSetSeqset</c>).
    /// </summary>
    public (int Begin, int End) SetRangeReplied(string name) => _setRanges.TryGetValue(name, out var range) ? range : default;

    internal void CopySetRanges(IReadOnlyDictionary<string, (int Begin, int End)> ranges)
    {
        foreach (var (name, range) in ranges)
            _setRanges[name] = range;
    }

    internal IReadOnlyDictionary<string, (int Begin, int End)> SetRanges => _setRanges;

    /// <summary>Dies as the library does when the value of <paramref name="name"/> is bad: the messages, then the death message.</summary>
    public EmbossAcdDieException Die(string name, params string[] messages) => new([.. messages, $"Died: {_program} terminated: Bad value for '-{name}' with -auto defined"]);

    /// <summary><c>acdSetInt</c>: a decimal integer (<c>ajStrToInt</c>).</summary>
    public int Int(string name, int dflt)
    {
        string? raw = Raw(name);
        if (FromFile(name, null) is { } file)
            return (int)file.Number;
        if (raw is null)
        {
            Record(name, dflt.ToString(System.Globalization.CultureInfo.InvariantCulture));
            return dflt;
        }

        if (!AcdCommandLine.TryToInt(raw, out int v))
            throw Die(name, $"Error: Invalid integer value '{raw}'");
        Record(name, v.ToString(System.Globalization.CultureInfo.InvariantCulture));
        return v;
    }

    /// <summary>
    /// <c>acdSetInt</c> with the attributes <c>minimum</c> / <c>maximum</c> and <c>failrange: N</c> (the usual case of the programs): a value outside the limits is reset to the limit with the warning
    /// "integer value out of range V less than (reset to) L" / "more than (reset to) L"; the default is not checked.
    /// </summary>
    public int IntLimited(string name, int dflt, long min, long max, EmbossFeatureReadContext context)
    {
        Attach(context);
        string? raw = Raw(name);
        if (FromFile(name, context) is { } file)
            return (int)file.Number;
        int v = dflt;                                   // acdSetInt checks the default against the limits as well
        if (raw is not null && !AcdCommandLine.TryToInt(raw, out v))
            throw Die(name, $"Error: Invalid integer value '{raw}'");
        if (v < min)
        {
            ItemWarn(name, context, $"integer value out of range {v} less than (reset to) {min}");
            v = (int)min;
        }
        else if (v > max)
        {
            ItemWarn(name, context, $"integer value out of range {v} more than (reset to) {max}");
            v = (int)max;
        }

        Record(name, v.ToString(System.Globalization.CultureInfo.InvariantCulture));
        return v;
    }

    /// <summary>
    /// <c>acdSetInt</c> with limits that are not failing (<c>failrange: N</c>) and the attributes <c>minimum</c> / <c>maximum</c>, the usual case of the programs: a value below the minimum is reset to it with the warning
    /// "integer value out of range V less than (reset to) L", and the value then checked against the maximum ("... more than (reset to) L"): both can happen for one value (the maximum may be below the minimum: a window longer than the sequence).
    /// B09 WP63, F282.
    /// </summary>
    public int IntClamped(string name, int dflt, long min, long max, EmbossFeatureReadContext context)
    {
        Attach(context);
        string? raw = Raw(name);
        if (FromFile(name, context) is { } file)
            return (int)file.Number;
        int v = dflt;
        if (raw is not null && !AcdCommandLine.TryToInt(raw, out v))
            throw Die(name, $"Error: Invalid integer value '{raw}'");
        long value = v;
        if (value < min)
        {
            ItemWarn(name, context, $"integer value out of range {value} less than (reset to) {min}");
            value = min;
        }

        if (value > max)
        {
            ItemWarn(name, context, $"integer value out of range {value} more than (reset to) {max}");
            value = max;
        }

        Record(name, value.ToString(System.Globalization.CultureInfo.InvariantCulture));
        return (int)value;
    }

    /// <summary>The integer value of an associated qualifier (<c>-rmaxall</c> of the report <c>outfile</c>); null = not given.</summary>
    public int? IntAssoc(string master, string name)
    {
        string? raw = RawAssoc(master, name);
        if (raw is null)
            return null;
        if (!AcdCommandLine.TryToInt(raw, out int v))
            throw Die(name, $"Error: Invalid integer value '{raw}'");
        return v;
    }

    /// <summary>The boolean value of an associated qualifier (<c>-raccshow</c> of the report <c>outfile</c>); null = not given.</summary>
    public bool? BoolAssoc(string master, string name)
    {
        string? raw = RawAssoc(master, name);
        if (raw is null)
            return null;
        if (!AcdCommandLine.TryToBool(raw, out bool v))
            throw Die(name, $"Error: Invalid Y/N value '{raw}'");
        return v;
    }

    /// <summary><c>acdSetFloat</c>.</summary>
    public float Float(string name, float dflt)
    {
        string? raw = Raw(name);
        if (FromFile(name, null) is { } file)
            return (float)file.Number;
        if (raw is null)
        {
            Record(name, CFormat.Fixed(dflt, 3));
            return dflt;
        }

        if (!CStr.ToFloat(raw, out float v))
            throw Die(name, $"Error: Invalid decimal value '{raw}', please try again");
        Record(name, CFormat.Fixed(v, 3));
        return v;
    }

    /// <summary>
    /// <c>acdSetFloat</c> with the attributes <c>minimum</c> / <c>maximum</c>: a value outside the limits is reset to the limit with the warning "floating point value out of range V less than (reset to) L" (B09 WP63, F282; moved here by WP110, F417).
    /// </summary>
    public float FloatClamped(string name, float dflt, float min, float max, EmbossFeatureReadContext context)
    {
        Attach(context);
        _ = Raw(name);
        if (FromFile(name, context) is { } file)
            return (float)file.Number;
        float v = Float(name, dflt);
        if (v < min)
        {
            ItemWarn(name, context, $"floating point value out of range {CFormat.Fixed(v, 3)} less than (reset to) {CFormat.Fixed(min, 3)}");
            v = min;
        }

        if (v > max)
        {
            ItemWarn(name, context, $"floating point value out of range {CFormat.Fixed(v, 3)} more than (reset to) {CFormat.Fixed(max, 3)}");
            v = max;
        }

        Record(name, CFormat.Fixed(v, 3));
        return v;
    }

    /// <summary><c>acdSetBool</c>.</summary>
    public bool Bool(string name, bool dflt)
    {
        string? raw = Raw(name);
        if (FromFile(name, null) is { } file)
            return file.Number != 0;
        if (raw is null)
        {
            Record(name, YesNo(dflt));
            return dflt;
        }

        if (!AcdCommandLine.TryToBool(raw, out bool v))
            throw Die(name, $"Error: Invalid Y/N value '{raw}'");
        Record(name, YesNo(v));
        return v;
    }

    /// <summary>The string of an item.</summary>
    public string String(string name, string dflt)
    {
        _ = Raw(name);
        if (FromFile(name, null) is { } file)
            return file.Text;
        string v = Raw(name) ?? dflt;
        Record(name, v);
        return v;
    }

    /// <summary>
    /// <c>acdSetString</c> with the attributes <c>minlength</c>, <c>maxlength</c> and <c>pattern</c> (a regular expression the whole value must match): the first failing check dies with its message ("Too short (name) - minimum length is N
    /// characters", "Too long (name) - maximum length is N characters", "String does not match pattern 'P'"; the checks run in that order and <c>-auto</c> stops at the first). B09 WP111, F440.
    /// </summary>
    public string StringChecked(string name, string dflt, int minLength, int maxLength, string? pattern)
    {
        _ = Raw(name);
        if (FromFile(name, null) is { } file)
            return file.Text;
        string v = Raw(name) ?? dflt;
        if (v.Length < minLength)
            throw Die(name, $"Error: Too short ({name}) - minimum length is {minLength} characters");
        if (v.Length > maxLength)
            throw Die(name, $"Error: Too long ({name}) - maximum length is {maxLength} characters");
        if (pattern is not null && !System.Text.RegularExpressions.Regex.IsMatch(v, pattern, System.Text.RegularExpressions.RegexOptions.CultureInvariant))
            throw Die(name, $"Error: String does not match pattern '{pattern}'");
        Record(name, v);
        return v;
    }

    /// <summary>
    /// <c>acdSetArray</c> with <c>size</c>, <c>minimum</c> and <c>sumtest: N</c>: the reply is read as <c>ajFloatParse</c> does (every run of <c>[+-]?[0-9.]+</c> is a value, one that is no number is 0, a reply without any value is invalid) and must hold
    /// <paramref name="size"/> values ("Bad array value, expected N values, found M"); a value below <paramref name="min"/> is reset to it with the warning "floating point value [i] out of range V less than (reset to) L" (precision
    /// <paramref name="precision"/>). B09 WP111, F440.
    /// </summary>
    public float[] FloatArray(string name, string dflt, int size, float min, int precision, EmbossFeatureReadContext context)
    {
        Attach(context);
        string reply = Raw(name) ?? dflt;
        var values = new List<float>();
        foreach (System.Text.RegularExpressions.Match m in System.Text.RegularExpressions.Regex.Matches(reply, "[+-]?[0-9.]+", System.Text.RegularExpressions.RegexOptions.CultureInvariant))
            values.Add(CStr.ToFloat(m.Value, out float t) ? t : 0f);
        if (values.Count == 0)
            throw Die(name, $"Error: Invalid array value '{reply}', please try again");
        if (values.Count != size)
            throw Die(name, $"Error: Bad array value, expected {size} values, found {values.Count}", $"Error: Invalid array value '{reply}', please try again");
        for (int i = 0; i < size; i++)
        {
            if (values[i] < min)
            {
                ItemWarn(name, context, $"floating point value [{i + 1}] out of range {CFormat.Fixed(values[i], precision)} less than (reset to) {CFormat.Fixed(min, precision)}");
                values[i] = min;
            }
        }

        return [.. values];
    }

    /// <summary><c>acdSetListSingle</c> with short codes: the value must be one of <paramref name="codes"/> (case-insensitive); with the ACD file of the run, a value may also be a description of the list or the beginning of one.</summary>
    public string Menu(string name, string dflt, params string[] codes)
    {
        string? raw = Raw(name);
        if (FromFile(name, null) is { } file)
            return file.Text;                                           // acdListValue with the values of the ACD file: a code, a description or the beginning of one
        if (raw is null)
        {
            Record(name, dflt);
            return dflt;
        }

        if (raw.Length == 0)
            throw Die(name, "Error: Menu needs 1 value", "Error: Bad menu option ''");   // acdListValue: no value matched, the minimum is one
        foreach (string c in codes)
        {
            if (string.Equals(c, raw, StringComparison.OrdinalIgnoreCase))
            {
                Record(name, c);
                return c;
            }
        }

        // a unique abbreviation of a code is accepted
        var starts = codes.Where(c => c.StartsWith(raw, StringComparison.OrdinalIgnoreCase)).ToList();
        if (raw.Length > 0 && starts.Count == 1)
        {
            Record(name, starts[0]);
            return starts[0];
        }
        if (raw.Length > 0 && starts.Count > 1)
            throw Die(name, $"Error: '{raw}' is ambiguous ({string.Join(",", starts)})", $"Error: Bad menu option '{raw}'");

        throw Die(name, $"Error: '{raw}' is not a valid menu option", "Accepted short codes are: " + string.Join(",", codes), $"Error: Bad menu option '{raw}'");
    }

    /// <summary>
    /// <c>acdSetList</c> / <c>acdListValue</c>: a list item with several values (<c>-point 2,3</c>): every value of the reply (separated by commas) is matched against the codes and the descriptions of
    /// <paramref name="values"/> (<c>"0:None; 1:Any of the following; 2:Insertions"</c>: delimiter <c>;</c>, code delimiter <c>:</c>): an exact code, an exact description, then a unique prefix; <c>*</c> is every code.
    /// The number of values is limited to <paramref name="min"/> .. <paramref name="max"/>. B09 WP62, F281.
    /// </summary>
    public IReadOnlyList<string> List(string name, string dflt, string values, int min, int max, string delimiter = ";")
    {
        string reply = Raw(name) ?? dflt;
        if (FromFile(name, null) is { } file)
            return file.Text.Split(';');
        var (result, messages) = MenuValues(reply, values, delimiter, ':', min, max);
        if (messages.Count > 0)
            throw Die(name, [.. messages]);
        return result;
    }

    /// <summary>
    /// <c>acdListValue</c>: the codes of the values of <paramref name="reply"/> (separated by commas) in the menu <paramref name="values"/>; the messages of the library when the reply is refused (empty: the reply is valid).
    /// </summary>
    internal static (List<string> Codes, List<string> Messages) MenuValues(string reply, string values, string delimiter, char codeDelimiter, int min, int max)
    {
        var lines = new List<(string Code, string Desc)>();
        foreach (string line in values.Split(delimiter.ToCharArray(), StringSplitOptions.RemoveEmptyEntries))
        {
            int colon = line.IndexOf(codeDelimiter, StringComparison.Ordinal);
            string code = colon < 0 ? line : line[..colon];
            string desc = colon < 0 ? "" : line[(colon + 1)..];
            lines.Add((code.Trim(' ', '\t', '\n', '\r'), desc.Trim(' ', '\t', '\n', '\r')));
        }

        var result = new List<string>();
        var messages = new List<string>();
        bool ok = true;
        foreach (string repstr in AcdTokens(reply, ','))
        {
            if (repstr == "*")
            {
                foreach (var (code, _) in lines)
                    result.Add(code);
                continue;
            }

            int ifound = 0, jfound = 0;
            string hit1 = "", hit2 = "";
            var ambig = new List<string>();
            var valid = new List<string>();
            foreach (var (code, desc) in lines)
            {
                valid.Add(code);
                if (string.Equals(code, repstr, StringComparison.OrdinalIgnoreCase))
                {
                    ifound = 1;
                    hit1 = code;
                    break;
                }

                if (string.Equals(desc, repstr, StringComparison.OrdinalIgnoreCase))
                {
                    jfound = 1;
                    hit2 = code;
                    break;
                }

                if (repstr.Length > 0 && code.StartsWith(repstr, StringComparison.OrdinalIgnoreCase))
                {
                    ifound++;
                    hit1 = code;
                    ambig.Add(code);
                }

                if (repstr.Length > 0 && desc.StartsWith(repstr, StringComparison.OrdinalIgnoreCase))
                {
                    jfound++;
                    hit2 = code;
                    ambig.Add(desc);
                }
            }

            if (ifound == 1)
                result.Add(hit1);
            else if (jfound == 1)
                result.Add(hit2);
            else
            {
                messages.Add(ifound > 0 || jfound > 0 ? $"Error: '{repstr}' is ambiguous ({string.Join(",", ambig)})" : $"Error: '{repstr}' is not a valid menu option");
                if (ifound == 0 && jfound == 0)
                    messages.Add("Accepted short codes are: " + string.Join(",", valid));
                ok = false;
                break;
            }
        }

        if (ok && result.Count < min)
        {
            messages.Add(min <= 1 ? $"Error: Menu needs {min} value" : $"Error: Menu needs {min} values");
            ok = false;
        }

        if (ok && result.Count > max)
        {
            messages.Add(max <= 1 ? $"Error: Menu allows no more than {max} value" : $"Error: Menu allows no more than {max} values");
            ok = false;
        }

        if (!ok)
            messages.Add($"Error: Bad menu option '{reply}'");
        return (result, messages);
    }

    /// <summary>
    /// <c>acdSelectValue</c>: the values of the menu <paramref name="values"/> that <paramref name="reply"/> (separated by commas; a value, the beginning of one, its number or <c>*</c>) selects; the messages of the library when the reply
    /// is refused (empty: the reply is valid).
    /// </summary>
    internal static (List<string> Selected, List<string> Messages) SelectValues(string reply, string values, string delimiter, bool exactCase, int min, int max)
    {
        var all = values.Split(delimiter.ToCharArray(), StringSplitOptions.RemoveEmptyEntries).Select(v => v.Trim(' ', '\t', '\n', '\r')).ToList();
        var comparison = exactCase ? StringComparison.Ordinal : StringComparison.OrdinalIgnoreCase;
        var result = new List<string>();
        var messages = new List<string>();
        var valid = new List<string>();                                // collected while the first word of the reply is tried
        bool first = true;
        foreach (string word in AcdTokens(reply, ','))
        {
            if (word == "*")
            {
                result.AddRange(all);
                first = false;
                continue;
            }

            int found = 0;
            string hit = "";
            var ambiguous = new List<string>();
            for (int i = 0; i < all.Count; i++)
            {
                if (first)
                    valid.Add(all[i]);
                if (string.Equals(all[i], word, comparison))
                {
                    found = 1;
                    hit = all[i];
                    break;
                }

                if (word.Length > 0 && all[i].StartsWith(word, comparison))
                {
                    found++;
                    hit = all[i];
                    ambiguous.Add(all[i]);
                }

                if (AcdCommandLine.TryToInt(word, out int number) && number == i + 1)
                {
                    found++;
                    hit = all[i];
                    ambiguous.Add(word);
                }
            }

            first = false;
            if (found != 1)
            {
                messages.Add(found > 0 ? $"Error: '{word}' is ambiguous ({string.Join(",", ambiguous)})" : $"Error: '{word}' is not a valid selection list option\nAccepted values are: {string.Join(",", valid)}");
                return (result, messages);
            }

            result.Add(hit);
        }

        if (result.Count < min)
            messages.Add(min <= 1 ? $"Error: Selection list needs {min} value" : $"Error: Selection list needs {min} values");
        if (result.Count > max)
            messages.Add(max <= 1 ? $"Error: Selection list allows no more than {max} value" : $"Error: Selection list allows no more than {max} values");
        return (result, messages);
    }

    /// <summary><c>ajStrTokenNextParse</c>: the tokens of a text separated by runs of the delimiter (a leading delimiter gives one empty token; a trailing run gives none).</summary>
    internal static IEnumerable<string> AcdTokens(string text, char delimiter)
    {
        int pos = 0;
        while (pos < text.Length)
        {
            int end = text.IndexOf(delimiter, pos);
            if (end < 0)
                end = text.Length;
            yield return text[pos..end];
            pos = end;
            while (pos < text.Length && text[pos] == delimiter)
                pos++;
        }
    }

    /// <summary>The qualifiers of the sequence input <paramref name="master"/> (<c>-sbegin1</c> ...), for a program that reads its sequences from files.</summary>
    public EmbossSequenceQualifiers Sequence(string master)
    {
        var item = Find(master) ?? throw new ArgumentException($"{_program} has no input '{master}'.");
        try
        {
            return EmbossSequenceQualifiers.FromAssociated(item, i => { Barrier(i); return _line.Value(i); }, fileInput: true);
        }
        catch (EmbossQualifierValueException e)
        {
            throw Die(e.Item, "Error: " + e.Detail);
        }
        catch (ArgumentException e)
        {
            throw Die(master, "Error: " + e.Message);
        }
    }

    /// <summary>As <see cref="Seqout(string)"/>; an output given no value is the file NAME.EXTENSION (<c>acdOutFilename</c>: the name of the first input, <c>-osname</c> first; the extension <c>-osextension</c>, else the format, else <c>fasta</c>).</summary>
    public EmbossOutseqOptions Seqout(string master, string inputSpec) => Seqout(master, "", inputSpec);

    /// <summary>As <see cref="Seqout(string, string)"/> for a program whose first input is a sequence stream (<c>seqall</c>): the file is named after the first sequence (<paramref name="firstSequenceName"/>), the USA only when it has no name.</summary>
    public EmbossOutseqOptions Seqout(string master, string firstSequenceName, string inputSpec)
    {
        var o = Seqout(master);
        return DefaultSeqoutName(o, master, firstSequenceName, inputSpec);
    }

    private EmbossOutseqOptions DefaultSeqoutName(EmbossOutseqOptions o, string master, string firstSequenceName, string inputSpec)
    {
        if (Raw(master) is not null || FileDefault?.Invoke(master) is not null)
            return o;
        // acdOutFilename: the name given (-osname, else the attribute of the ACD item) as a word (ajStrFmtWord), else the name of the first input
        string name = (o.Name ?? SeqoutAttribute(master, "name")) is { Length: > 0 } n ? EmbossOutPath.FmtWord(n) : "";
        if (name.Length == 0)
            name = EmbossOutPath.DefaultBaseName(firstSequenceName, inputSpec);
        string ext = "fasta";
        if (o.Extension is { Length: > 0 } e)
            ext = e;
        else if (o.Format is { Length: > 0 } f)
            ext = f;
        return o with { OutSeq = name + "." + ext };
    }

    // the attributes name: and extension: of the sequence outputs of the ACD files (acdSetSeqout: acdAttrResolve; the other ported outputs have none)
    private static readonly Dictionary<(string Program, string Attribute), string> SeqoutAttributes = new()
    {
        [("revseq", "extension")] = "rev",
        [("transeq", "extension")] = "pep",
        [("emma", "extension")] = "aln",
        [("getorf", "extension")] = "orf",
        [("megamerger", "extension")] = "merged",
        [("makenucseq", "name")] = "makeseq",
        [("makeprotseq", "name")] = "makeseq",
    };

    // an attribute of the ACD file of the run, else that of the installed file
    private string? SeqoutAttribute(string master, string attribute)
    {
        if (FileOfRun?.List.FirstOrDefault(n => !n.Assoc && n.IsQtype && n.Name == master) is { } node
            && node.AttrValueStr(attribute, "") is var text && !AcdValues.HasReference(text))
            return text.Length > 0 ? text : null;
        return master == "outseq" && SeqoutAttributes.TryGetValue((_program, attribute), out string? value) ? value : null;
    }

    /// <summary>The output qualifiers of the sequence output <paramref name="master"/> (<c>-osformat -ossingle -osextension -osdirectory -osdbname -osname</c>, with <paramref name="features"/> also <c>-oufo -offormat -ofname -ofdirectory</c>) and its value.</summary>
    public EmbossOutseqOptions Seqout(string master, bool features = false, IReadOnlyDictionary<string, string>? files = null)
    {
        string? format = RawAssoc(master, "osformat") is { Length: > 0 } fmt ? fmt : null;                // an empty format is the default one (ajStrAssignEmptyS in acdSetSeqout), no message
        string? single = RawAssoc(master, "ossingle");
        bool isSingle = false;
        if (single is not null && !AcdCommandLine.TryToBool(single, out isSingle))
            throw Die("ossingle", $"Error: Invalid Y/N value '{single}'");

        var result = new EmbossOutseqOptions(OutputValue(master) ?? "stdout", format, isSingle, RawAssoc(master, "osdirectory"), RawAssoc(master, "osextension") ?? SeqoutAttribute(master, "extension"), RawAssoc(master, "osdbname"), RawAssoc(master, "osname"))
        {
            CommandLine = CommandLine,
            RunDate = EmbossRunEnvironment.Current.RunDate,
            RefToday = EmbossRunEnvironment.Current.Now,
            Features = features,
            Ufo = RawAssoc(master, "oufo"),
            FeatFormat = RawAssoc(master, "offormat"),
            FeatName = RawAssoc(master, "ofname"),
            FeatDirectory = RawAssoc(master, "ofdirectory"),
            ExistingDirectories = files is null ? null : EmbossReportArgs.ExistingDirectories(files),
            Files = files,
        };
        // no value: the file is named after the first input (acdOutFilename); a program that read no input names it by the attribute name: or "outfile"
        if (files is not null && _savedName is not null)
            return DefaultSeqoutName(result, master, _savedName, _savedSpec ?? "");
        if (files is not null && !_profile.List.Any(i => i.Master is null && InputTypes.Contains(i.Type)))
            return DefaultSeqoutName(result, master, "", "");                                    // a program without a sequence input (makenucseq, makeprotseq ...): the attribute name:, else "outfile"
        return result;
    }
}
