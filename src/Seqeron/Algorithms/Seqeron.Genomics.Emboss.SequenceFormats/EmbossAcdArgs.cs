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
        line.Resolver = args2.ResolveValue;
        return args2;
    }

    public AcdItem? Find(string name) => _profile.List.FirstOrDefault(i => i.Master is null && i.Name == name);

    private AcdItem? FindAssoc(string master, string name, int pnum) => _profile.List.FirstOrDefault(i => i.Master?.Name == master && i.Name == name && (pnum == 0 || i.PNum == pnum));

    private AcdItem? _stdoutItem, _stdinItem;
    private readonly HashSet<string> _opened = new(StringComparer.Ordinal);
    private string? _savedName, _savedSpec;

    /// <summary>The name of the first sequence input (<c>acdInFileSave</c>): null until an input has been opened.</summary>
    internal string? SavedInputName => _savedName;

    /// <summary>The first input names the output files of the program (<c>acdOutFilename</c>): the name of its first sequence, else its USA.</summary>
    internal void SaveInput(string firstSequenceName, string inputSpec)
    {
        _savedName ??= firstSequenceName;
        _savedSpec ??= inputSpec;
    }

    private EmbossAcdDieException? _pending;
    private int _pendingIndex = int.MaxValue;

    /// <summary>The variable error of the command line that ends the run (null = none): see <see cref="ResolveReferences"/>.</summary>
    internal EmbossAcdDieException? Pending => _hit ? null : _pending;
    private bool _hit;

    /// <summary>
    /// <c>acdSetAll</c> processes every item of the ACD file in the order of the list, so a variable reference in a value that the command line gave fails whether or not the program reads the item (B09 WP112n, F460).
    /// The failure is kept: the program runs as usual until it reads the item that fails or one that follows it in the list (<see cref="Raw(string)"/> throws it then; what the earlier items did, their warnings and opened output
    /// files, happened before), and <see cref="Pending"/> is raised at the end of a run that read none.
    /// </summary>
    internal void ResolveReferences()
    {
        for (int i = 0; i < _profile.Order.Count; i++)
        {
            if (_profile.Order[i].Item is not { } item || _line.Given(item) is not { } given || !EmbossAcdVariables.HasReference(given))
                continue;
            try
            {
                EmbossAcdVariables.Resolve(_program, _profile, item, given);
            }
            catch (EmbossAcdDieException e)
            {
                _pending = e;
                _pendingIndex = i;
                return;
            }
        }
    }

    // an item that comes after the first failing one is not looked at by acdSetAll: its reference is no error of the run
    private string ResolveValue(AcdItem item, string value)
    {
        if (_pending is not null)
        {
            for (int i = 0; i < _pendingIndex; i++)
            {
                if (ReferenceEquals(_profile.Order[i].Item, item))
                    return EmbossAcdVariables.Resolve(_program, _profile, item, value);
            }

            return value;
        }

        return EmbossAcdVariables.Resolve(_program, _profile, item, value);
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

    /// <summary>An output item opened <paramref name="path"/> (a name of the work directory; the standard streams and absolute names are no files of it).</summary>
    internal void NoteOpened(string path)
    {
        if (path.Length == 0 || path is "stdout" or "stderr" || path.StartsWith('/'))
            return;
        string name = string.Join('/', path.Split('/').Where(p => p.Length > 0 && p != "."));   // the name in the work directory: no empty or "." component
        if (name.Length > 0)
            _opened.Add(name);
    }

    private static readonly HashSet<string> OutputTypes = ["outfile", "align", "report", "seqout", "seqoutall", "seqoutset", "featout"];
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

    /// <summary>The text of an associated qualifier (<c>-osformat</c> of the output <c>outseq</c>, number 0: unnumbered); null = not given.</summary>
    public string? RawAssoc(string master, string name, int pnum = 0)
    {
        if (FindAssoc(master, name, pnum) is not { } item)
            return null;
        Barrier(item);
        return _line.Value(item);
    }

    /// <summary>Dies as the library does when the value of <paramref name="name"/> is bad: the messages, then the death message.</summary>
    public EmbossAcdDieException Die(string name, params string[] messages) => new([.. messages, $"Died: {_program} terminated: Bad value for '-{name}' with -auto defined"]);

    /// <summary><c>acdSetInt</c>: a decimal integer (<c>ajStrToInt</c>).</summary>
    public int Int(string name, int dflt)
    {
        string? raw = Raw(name);
        if (raw is null)
            return dflt;
        if (!AcdCommandLine.TryToInt(raw, out int v))
            throw Die(name, $"Error: Invalid integer value '{raw}'");
        return v;
    }

    /// <summary>
    /// <c>acdSetInt</c> with the attributes <c>minimum</c> / <c>maximum</c> and <c>failrange: N</c> (the usual case of the programs): a value outside the limits is reset to the limit with the warning
    /// "integer value out of range V less than (reset to) L" / "more than (reset to) L"; the default is not checked.
    /// </summary>
    public int IntLimited(string name, int dflt, long min, long max, EmbossFeatureReadContext context)
    {
        string? raw = Raw(name);
        int v = dflt;                                   // acdSetInt checks the default against the limits as well
        if (raw is not null && !AcdCommandLine.TryToInt(raw, out v))
            throw Die(name, $"Error: Invalid integer value '{raw}'");
        if (v < min)
        {
            context.Warn($"integer value out of range {v} less than (reset to) {min}");
            return (int)min;
        }

        if (v > max)
        {
            context.Warn($"integer value out of range {v} more than (reset to) {max}");
            return (int)max;
        }

        return v;
    }

    /// <summary>
    /// <c>acdSetInt</c> with limits that are not failing (<c>failrange: N</c>) and the attributes <c>minimum</c> / <c>maximum</c>, the usual case of the programs: a value below the minimum is reset to it with the warning
    /// "integer value out of range V less than (reset to) L", and the value then checked against the maximum ("... more than (reset to) L"): both can happen for one value (the maximum may be below the minimum: a window longer than the sequence).
    /// B09 WP63, F282.
    /// </summary>
    public int IntClamped(string name, int dflt, long min, long max, EmbossFeatureReadContext context)
    {
        string? raw = Raw(name);
        int v = dflt;
        if (raw is not null && !AcdCommandLine.TryToInt(raw, out v))
            throw Die(name, $"Error: Invalid integer value '{raw}'");
        long value = v;
        if (value < min)
        {
            context.Warn($"integer value out of range {value} less than (reset to) {min}");
            value = min;
        }

        if (value > max)
        {
            context.Warn($"integer value out of range {value} more than (reset to) {max}");
            value = max;
        }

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
        if (raw is null)
            return dflt;
        if (!CStr.ToFloat(raw, out float v))
            throw Die(name, $"Error: Invalid decimal value '{raw}', please try again");
        return v;
    }

    /// <summary>
    /// <c>acdSetFloat</c> with the attributes <c>minimum</c> / <c>maximum</c>: a value outside the limits is reset to the limit with the warning "floating point value out of range V less than (reset to) L" (B09 WP63, F282; moved here by WP110, F417).
    /// </summary>
    public float FloatClamped(string name, float dflt, float min, float max, EmbossFeatureReadContext context)
    {
        float v = Float(name, dflt);
        if (v < min)
        {
            context.Warn($"floating point value out of range {CFormat.Fixed(v, 3)} less than (reset to) {CFormat.Fixed(min, 3)}");
            v = min;
        }

        if (v > max)
        {
            context.Warn($"floating point value out of range {CFormat.Fixed(v, 3)} more than (reset to) {CFormat.Fixed(max, 3)}");
            v = max;
        }

        return v;
    }

    /// <summary><c>acdSetBool</c>.</summary>
    public bool Bool(string name, bool dflt)
    {
        string? raw = Raw(name);
        if (raw is null)
            return dflt;
        if (!AcdCommandLine.TryToBool(raw, out bool v))
            throw Die(name, $"Error: Invalid Y/N value '{raw}'");
        return v;
    }

    /// <summary>The string of an item.</summary>
    public string String(string name, string dflt) => Raw(name) ?? dflt;

    /// <summary>
    /// <c>acdSetString</c> with the attributes <c>minlength</c>, <c>maxlength</c> and <c>pattern</c> (a regular expression the whole value must match): the first failing check dies with its message ("Too short (name) - minimum length is N
    /// characters", "Too long (name) - maximum length is N characters", "String does not match pattern 'P'"; the checks run in that order and <c>-auto</c> stops at the first). B09 WP111, F440.
    /// </summary>
    public string StringChecked(string name, string dflt, int minLength, int maxLength, string? pattern)
    {
        string v = Raw(name) ?? dflt;
        if (v.Length < minLength)
            throw Die(name, $"Error: Too short ({name}) - minimum length is {minLength} characters");
        if (v.Length > maxLength)
            throw Die(name, $"Error: Too long ({name}) - maximum length is {maxLength} characters");
        if (pattern is not null && !System.Text.RegularExpressions.Regex.IsMatch(v, pattern, System.Text.RegularExpressions.RegexOptions.CultureInvariant))
            throw Die(name, $"Error: String does not match pattern '{pattern}'");
        return v;
    }

    /// <summary>
    /// <c>acdSetArray</c> with <c>size</c>, <c>minimum</c> and <c>sumtest: N</c>: the reply is read as <c>ajFloatParse</c> does (every run of <c>[+-]?[0-9.]+</c> is a value, one that is no number is 0, a reply without any value is invalid) and must hold
    /// <paramref name="size"/> values ("Bad array value, expected N values, found M"); a value below <paramref name="min"/> is reset to it with the warning "floating point value [i] out of range V less than (reset to) L" (precision
    /// <paramref name="precision"/>). B09 WP111, F440.
    /// </summary>
    public float[] FloatArray(string name, string dflt, int size, float min, int precision, EmbossFeatureReadContext context)
    {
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
                context.Warn($"floating point value [{i + 1}] out of range {CFormat.Fixed(values[i], precision)} less than (reset to) {CFormat.Fixed(min, precision)}");
                values[i] = min;
            }
        }

        return [.. values];
    }

    /// <summary><c>acdSetListSingle</c> with short codes: the value must be one of <paramref name="codes"/> (case-insensitive).</summary>
    public string Menu(string name, string dflt, params string[] codes)
    {
        string? raw = Raw(name);
        if (raw is null)
            return dflt;
        if (raw.Length == 0)
            throw Die(name, "Error: Menu needs 1 value", "Error: Bad menu option ''");   // acdListValue: no value matched, the minimum is one
        foreach (string c in codes)
        {
            if (string.Equals(c, raw, StringComparison.OrdinalIgnoreCase))
                return c;
        }

        // a unique abbreviation of a code is accepted
        var starts = codes.Where(c => c.StartsWith(raw, StringComparison.OrdinalIgnoreCase)).ToList();
        if (raw.Length > 0 && starts.Count == 1)
            return starts[0];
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
        var lines = new List<(string Code, string Desc)>();
        foreach (string line in values.Split(delimiter))
        {
            int colon = line.IndexOf(':', StringComparison.Ordinal);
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
        {
            messages.Add($"Error: Bad menu option '{reply}'");
            throw Die(name, [.. messages]);
        }

        return result;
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
        if (Raw(master) is not null)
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
        [("makenucseq", "name")] = "makeseq",
        [("makeprotseq", "name")] = "makeseq",
    };

    private string? SeqoutAttribute(string master, string attribute) => master == "outseq" && SeqoutAttributes.TryGetValue((_program, attribute), out string? value) ? value : null;

    /// <summary>The output qualifiers of the sequence output <paramref name="master"/> (<c>-osformat -ossingle -osextension -osdirectory -osdbname -osname</c>, with <paramref name="features"/> also <c>-oufo -offormat -ofname -ofdirectory</c>) and its value.</summary>
    public EmbossOutseqOptions Seqout(string master, bool features = false, IReadOnlyDictionary<string, string>? files = null)
    {
        string? format = RawAssoc(master, "osformat") is { Length: > 0 } fmt ? fmt : null;                // an empty format is the default one (ajStrAssignEmptyS in acdSetSeqout), no message
        string? single = RawAssoc(master, "ossingle");
        bool isSingle = false;
        if (single is not null && !AcdCommandLine.TryToBool(single, out isSingle))
            throw Die("ossingle", $"Error: Invalid Y/N value '{single}'");

        var result = new EmbossOutseqOptions(Raw(master) ?? "stdout", format, isSingle, RawAssoc(master, "osdirectory"), RawAssoc(master, "osextension") ?? SeqoutAttribute(master, "extension"), RawAssoc(master, "osdbname"), RawAssoc(master, "osname"))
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
