// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Globalization;
using System.Text;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

using Seqeron.Genomics.Analysis;

/// <summary>
/// The reader of an item of a type whose library code lives in another assembly of the port (the regular expressions of the pattern programs): it reads the item through <paramref name="args"/> (the reply of a prompt is its value),
/// prints the messages of the reading to <paramref name="context"/> and throws <see cref="EmbossAcdDieException"/> when the value cannot be used.
/// </summary>
public delegate void EmbossAcdItemReader(EmbossAcdArgs args, IReadOnlyDictionary<string, string> files, EmbossFeatureReadContext context);

/// <summary>
/// <c>acdSetAll</c> of <c>ajacd.c</c> (B09 WP112y): every item of the ACD file of the run is set in the order of the file, before the program runs. A value that is required is asked for and read from the standard input
/// (<c>acdUserGet</c> / <c>ajUserGet</c>), a reply that cannot be used is refused (<c>acdBadVal</c>) and asked again (two tries, <c>acdPromptTry</c>; <c>no more retries</c>); a value of the command line or a default that cannot be
/// used ends the run at its item, whether or not the program reads it (under <c>-auto</c> as well). The replies become the values of the items the program reads and the lines that the headers of the reports print
/// (<c>acdUserSavereply</c>).
/// </summary>
internal static partial class EmbossAcdPrompts
{
    /// <summary>What the pass needs to know of the run.</summary>
    internal sealed record SetAllSettings
    {
        /// <summary><c>-options</c>: the additional items are required as well.</summary>
        public bool Options { get; init; }

        /// <summary><c>-auto</c> (or <c>-filter</c>): nothing is asked, a bad value ends the run at once.</summary>
        public bool Auto { get; init; }

        /// <summary><c>-filter</c>: the first sequence input is the standard input and the first output the standard output.</summary>
        public bool Filter { get; init; }

        /// <summary>The standard input of the run; null = empty.</summary>
        public string? Stdin { get; init; }

        /// <summary>The documentation line of the application (printed before the items are set).</summary>
        public string Documentation { get; init; } = "";

        /// <summary>The lines the library prints (<c>-warning</c>, <c>-error</c>, <c>-die</c>).</summary>
        public required EmbossApplicationQualifiers Flags { get; init; }

        /// <summary>The <c>RESOURCE</c> definitions of the configuration files by name (the known values of a list).</summary>
        public Func<string, IReadOnlyDictionary<string, string>?>? Resources { get; init; }

        /// <summary>The definitions of the configuration files (the databases a query of a data input names).</summary>
        public Func<EmbossNames>? Names { get; init; }

        /// <summary>The readers of items by the name of their type.</summary>
        public IReadOnlyDictionary<string, EmbossAcdItemReader>? Readers { get; init; }
    }

    /// <summary>What <c>acdSetAll</c> leaves: the end of the run, or the replies and the messages that are printed before the program runs.</summary>
    internal sealed class SetAllResult
    {
        /// <summary>The run ends while its items are set (a bad value, the end of the standard input); null = the program runs.</summary>
        public EmbossRunResult? End { get; set; }

        /// <summary>The error stream of the pass: the documentation line, the prompts and the messages, in order.</summary>
        public string Text { get; set; } = "";

        /// <summary>The messages of the items that the program prints again when it reads them (warnings of limits, of expressions and of readers).</summary>
        public IReadOnlyList<string> Repeated { get; set; } = [];

        /// <summary>The replies the user typed: the item, the associated qualifier (null: the item itself), its parameter number and the value.</summary>
        public List<(string Item, string? Assoc, int PNum, string Value)> Replies { get; } = [];

        /// <summary>The ranges the replies of <c>-sask</c> gave to sequence sets.</summary>
        public IReadOnlyDictionary<string, (int Begin, int End)> SetRanges { get; set; } = new Dictionary<string, (int, int)>();

        /// <summary>The format each sequence object of the pass was left with (<see cref="EmbossFeatureReadContext.ObjectFormat"/>).</summary>
        public IReadOnlyDictionary<string, int> ObjectFormats { get; set; } = new Dictionary<string, int>();

        /// <summary>The first input the items saved (<c>acdInFileSave</c>: its name and USA name the outputs); the name is null when no item saved one.</summary>
        public (string? Name, string Spec, bool NoSequence) FirstInput { get; set; }

        /// <summary><c>ajUtilGetInputs</c>: the lines <c>-item reply</c>.</summary>
        public IReadOnlyList<string> SavedInputs { get; set; } = [];

        /// <summary>The output files the items opened.</summary>
        public Dictionary<string, string> Opened { get; set; } = [];

        /// <summary>The characters of the standard input the replies used; the rest is the standard input of the program.</summary>
        public int StdinRead { get; set; }

        /// <summary>The library dies by a fault when it frees the data of an item at the end of the run.</summary>
        public bool CrashAtExit { get; set; }

        /// <summary>The items of the type <c>frequencies</c> in order: whether each has a value (the line <c>acdDelPhyloFreq</c> of the end of the run).</summary>
        public IReadOnlyList<bool> Frequencies { get; set; } = [];
    }

    /// <summary>Sets every item of the ACD file in order (<c>acdSetAll</c>); <paramref name="parsed"/> is a command line of its own (the replies are stored in it).</summary>
    internal static SetAllResult SetAll(AcdFile acd, EmbossAcdArgs parsed, IReadOnlyDictionary<string, string> files, SetAllSettings settings)
    {
        files.TryGetValue("acd/codes.english", out string? codesText);
        files.TryGetValue("acd/knowntypes.standard", out string? knownText);
        var state = new State(parsed, acd.Program, codesText is null ? null : EmbossAcdHelp.ReadCodes(codesText), knownText is null ? null : ReadKnownTypes(knownText));
        state.Values = new AcdValues(acd, parsed, "acd/" + acd.Program + ".acd", name => parsed.NamedValue(name), files)
        {
            Auto = settings.Auto,
            ReadingMessages = messages =>
            {
                foreach (string message in messages)
                    state.Say(message, true);
            },
            Resources = name => settings.Resources?.Invoke(name),
        };
        state.Files = files;
        state.Settings = settings;
        state.Stdin = settings.Stdin ?? "";
        state.Text.Append(settings.Documentation);
        // acdprompts: the number of tries of a reply ("SET acdprompts 3"), 2 by default, 1 with -auto
        state.Tries = Tries(parsed, settings.Auto);

        var result = new SetAllResult();
        try
        {
            foreach (var node in acd.List)
            {
                if (!node.IsQtype || node.Assoc || node.Level == AcdLevel.Appl || IsGeneral(acd, node))
                    continue;
                CheckAssociated(state, node);
                SetItem(state, node);
                state.Flush();
            }
        }
        catch (EmbossAcdDieException e)
        {
            state.Flush();
            foreach (string message in e.Messages)
                state.Say(settings.Auto ? message : message.Replace("' with -auto defined", "' and no prompt", StringComparison.Ordinal), false);
            result.End = new EmbossRunResult("", state.Text.ToString(), 1, state.OpenedFiles());
        }
        catch (EmbossProgramAbortException e)
        {
            state.Flush();
            state.Text.Append(e.Message);
            result.End = new EmbossRunResult("", state.Text.ToString(), e.ExitCode, state.OpenedFiles());
        }
        catch (Exception e) when (e is EmbossFatalException or EmbossProgramFatalException)
        {
            // ajFatal of a reader: the program ends at once (no "Died:" line)
            state.Flush();
            state.Say(e.Message, false);
            result.End = new EmbossRunResult("", state.Text.ToString(), 1, state.OpenedFiles());
        }

        result.Text = state.Text.ToString();
        result.Repeated = state.Repeat;
        result.SavedInputs = state.SavedInputs;
        result.SetRanges = state.Parsed.SetRanges;
        result.ObjectFormats = state.Parsed.ObjectFormats;
        result.FirstInput = (state.Parsed.SavedInputName, state.Parsed.SavedInputSpec ?? "", state.Parsed.NamingInput is not null);
        result.Replies.AddRange(state.Replies);
        result.Opened = state.OpenedFiles();
        result.StdinRead = state.SequenceStdin ?? state.StdinPos;
        result.CrashAtExit = state.CrashAtExit;
        result.Frequencies = state.Frequencies;
        return result;
    }

    private static int Tries(EmbossAcdArgs parsed, bool auto)
    {
        if (auto)
            return 1;
        return AcdCommandLine.TryToInt(parsed.NamedValue("acdprompts") ?? "", out int tries) ? Math.Max(tries, 1) : 2;
    }

    // the associated qualifiers of an item come in front of it in the list: acdSetInt, acdSetBool ... of a value the command line gave
    private static void CheckAssociated(State s, AcdNode node)
    {
        for (var pa = node.AssocQuals; pa is { Assoc: true }; pa = pa.Next)
        {
            string type = pa.Type?.Name ?? "";
            if (type is not ("integer" or "float" or "boolean" or "toggle") || s.Parsed.RawAssoc(node.Name, pa.Name, node.PNum) is not { } value)
                continue;
            s.Flush();
            if (EmbossAcdArgs.BadValue(type, value) is { } error)
                throw new EmbossAcdDieException([error, $"Died: {s.Program} terminated: Bad value for '-{pa.Name}' with -auto defined"]);
        }
    }

    private static void SetItem(State s, AcdNode node)
    {
        string type = node.Type!.Name;
        // the attributes of the limits are read before the item is asked (acdSetInt, acdSetFloat)
        AcdValues.NumberLimits? limits = type is "integer" or "float" ? s.Values.Limits(node) : null;
        s.Flush();
        bool defined = s.Parsed.Raw(node.Name) is not null;
        bool required = !defined && Required(s, node, s.Settings.Options);
        s.Flush();
        switch (type)
        {
            case "boolean" or "toggle" or "integer" or "float" or "string" or "list":
                SimpleItem(s, node, required, limits);
                break;
            case "array":
                ArrayItem(s, node, required);
                break;
            case "range":
                RangeItem(s, node, required);
                break;
            case "matrix" or "matrixf":
                MatrixItem(s, node, required);
                break;
            case "datafile":
                DataFileItem(s, node, required);
                break;
            case "codon":
                CodonItem(s, node, required);
                break;
            case "infile":
                InfileItem(s, node, required);
                break;
            case "directory":
                DirectoryItem(s, node, required);
                break;
            case "pattern" or "regexp":
                PatternItem(s, node, required);
                break;
            case "sequence" or "seqall" or "seqset" or "seqsetall":
                SequenceItem(s, node, required);
                break;
            case "features":
                FeaturesItem(s, node, required);
                break;
            case "outfile" or "seqout" or "seqoutall" or "seqoutset" or "align" or "report" or "featout":
            case var output when OutTypes.ContainsKey(output):
                OutputItem(s, node, required);
                break;
            case "graph" or "xygraph":
                GraphItem(s, node, required);
                break;
            case "selection":
                SelectItem(s, node, required);
                break;
            case "dirlist" or "filelist" or "outdir":
                PathItem(s, node, required);
                break;
            case "scop" or "cpdb":
                // acdSetScop, acdSetCpdb resolve the attribute name, which their types do not have: the library stops
                throw s.Values.ItemError(node, "Unknown attribute 'name'\n");
            case "tree" or "distances" or "frequencies" or "discretestates" or "properties":
                PhylogenyItem(s, node, required);
                break;
            default:                                             // assembly, obo, refseq, resource, taxon, text, url, variation, xml
                DataItem(s, node, required);
                break;
        }
    }

    /// <summary>The loop of <c>acdSetXxx</c>: the reply (else the default) is checked; a refused value ends the run when it was not asked for (or with <c>-auto</c>), else it is asked again.</summary>
    /// <remarks><paramref name="retry"/> gives the default of the next try when the check of a reply has changed it (the report: <c>acdQualToInt</c> writes <c>rmaxseq</c> into <c>acdReplyDef</c> inside the loop).</remarks>
    /// <returns>The accepted text and whether it is not the first default (typed by the user, or the default of a later try).</returns>
    private static (string Text, bool Typed) Loop(State s, AcdNode node, string std, bool required, string def, Func<string, List<string[]>> check, Func<string, string>? retry = null)
    {
        bool ask = required && !s.Settings.Auto;
        string first = def;
        for (int itry = s.Tries; itry > 0; itry--)
        {
            var (reply, typed) = ask ? UserGet(s, node, std, def) : (def, false);
            var errors = check(reply);
            s.Flush();
            if (errors.Count == 0)
                return (reply, typed || reply != first);
            foreach (string[] group in errors)
            {
                foreach (string line in group)
                    s.Say(line, false);
                if (!ask)
                    throw new EmbossAcdDieException([$"Died: {s.Program} terminated: Bad value for '-{node.Name}' " + (s.Settings.Auto ? "with -auto defined" : "and no prompt")]);
            }

            if (retry is not null && reply.Length > 0)
                def = retry(reply);
        }

        throw NoMoreRetries(s, node);
    }

    private static EmbossAcdDieException NoMoreRetries(State s, AcdNode node) => new([$"Died: {s.Program} terminated: Bad value for '-{node.Name}' and no more retries"]);

    /// <summary><c>acdUserGet</c>: the menu of a list, the message and the default, then one line of the standard input; an empty line keeps the default.</summary>
    private static (string Reply, bool Typed) UserGet(State s, AcdNode node, string std, string def)
    {
        s.Flush();
        string menu = Menu(s, node);
        string message = Message(s, node, std);
        menu += TakeWarnings(s);
        s.Text.Append(menu).Append(message);
        if (def.Length > 0)
            s.Text.Append(" [").Append(def).Append(']');
        s.Text.Append(": ");
        string reply = s.ReadReply();
        s.SaveReply(node.Name, reply);
        return reply.Length > 0 ? (reply, true) : (def, false);
    }

    /// <summary>The questions of <c>-sask</c> and <c>-fask</c> (<c>acdUserGetPrompt</c>): two tries (<c>acdPromptTry</c>); the default "start", "end" or "N".</summary>
    private static (string Value, bool Typed) AssocLoop(State s, AcdNode node, string qualifier, string prompt, string def, Func<string, string?> check)
    {
        for (int itry = s.Tries; itry > 0; itry--)
        {
            string value = def;
            bool typed = false;
            if (!s.Settings.Auto)
            {
                s.Text.Append("    ").Append(prompt).Append(" [").Append(def).Append("]: ");
                string reply = s.ReadReply();
                s.SaveReply(qualifier + "_" + node.Name, reply);
                if (reply.Length > 0)
                    (value, typed) = (reply, true);
            }

            if (check(value) is not { } error)
                return (value, typed);
            s.Say(error, false);
            if (s.Settings.Auto)
                throw new EmbossAcdDieException([$"Died: {s.Program} terminated: Bad value for '-{node.Name}' with -auto defined"]);
        }

        throw NoMoreRetries(s, node);
    }

    // acdReplyInit: the default of the reply - the command-line value, else the default attribute or what the type makes
    private static string Default(State s, AcdNode node)
    {
        string def = s.Parsed.Raw(node.Name) ?? ReplyDefault(s, node);
        s.Flush();
        return def;
    }

    // acdReplyInit of an input item: the command-line value, else the default attribute, else "stdin" for the first input of a run with -filter (acdInFilename counts every input item, given or not), else empty
    private static string InputDefault(State s, AcdNode node)
    {
        bool standardInput = s.Settings.Filter && s.FirstInput;
        s.FirstInput = false;
        if (s.Parsed.Raw(node.Name) is { } given)
            return given;
        if (node.DefStr![AcdNode.DefDefault].Length > 0)
            return ReplyDefault(s, node);
        return standardInput ? "stdin" : "";
    }

    private static void SimpleItem(State s, AcdNode node, bool required, AcdValues.NumberLimits? limits)
    {
        string type = node.Type!.Name;
        string std = StdPrompt(s, node);
        string def = Default(s, node);
        AcdValues.ItemValue value = default;
        var (text, typed) = Loop(s, node, std, required, def, reply =>
        {
            var (converted, errors) = s.Values.Convert(node, reply, limits);
            value = converted;
            return errors;
        });
        s.Flush();
        s.Values.Record(node, value.Text);
        if (!typed)
            return;
        s.Reply(node, type switch
        {
            "integer" when text == "default" => "0",
            "list" => string.Join(',', value.Text.Split(';')),        // the codes: a reply may name a description or its beginning
            _ => text,
        });
    }

    // acdSetSelect
    private static void SelectItem(State s, AcdNode node, bool required)
    {
        string std = StdPrompt(s, node);
        string def = Default(s, node);
        int min = AcdCommandLine.TryToInt(s.Attribute(node, "minimum"), out int low) ? low : 1;
        int max = AcdCommandLine.TryToInt(s.Attribute(node, "maximum"), out int high) ? high : 1;
        bool exactCase = Flag(s, node, "casesensitive");
        var (text, typed) = Loop(s, node, std, required, def, reply =>
        {
            string values = s.Values.ListValues(node, "selection");
            var (_, messages) = EmbossAcdArgs.SelectValues(reply, values, node.AttrValueStr("delimiter", ";"), exactCase, min, max);
            return messages.Count == 0 ? [] : [[.. messages, $"Error: Bad select option '{reply}'"]];
        });
        if (typed)
            s.Reply(node, text);
    }

    // acdSetDirlist, acdSetFilelist, acdSetOutdir: a name (of directories or files) that is checked, not read
    private static void PathItem(State s, AcdNode node, bool required)
    {
        string type = node.Type!.Name;
        bool nullok = Flag(s, node, "nullok");
        string std = StdPrompt(s, node);
        string def = Default(s, node);
        var (text, typed) = Loop(s, node, std, required, def, reply =>
        {
            if (reply.Length == 0)
            {
                return type switch
                {
                    _ when nullok => [],
                    "dirlist" => [["Error: Input file is required"]],
                    "filelist" => [["Error: File list is required"]],
                    _ => [["Error: Directory path is required"]],
                };
            }

            // the names of a file list are not looked up
            if (type == "filelist" || reply is "." or "./" || IsDirectory(s.Files, reply) || (type == "outdir" && Flag(s, node, "create")))
                return [];
            if (type == "outdir")
                return [[$"Error: Unable to open output directory '{reply}'"]];
            string fixedName = reply.EndsWith('/') ? reply : reply + "/";                     // ajDirnameFixExists
            return [[$"Error: Unable to open directories '{fixedName}' for input"]];
        });
        if (typed)
            s.Reply(node, text);
    }

    // acdSetTree, acdSetDistances, acdSetFrequencies, acdSetDiscretestates, acdSetProperties: the data is read by the reader of ajphylo.c (EmbossPhylo)
    private static void PhylogenyItem(State s, AcdNode node, bool required)
    {
        string type = node.Type!.Name;
        bool nullok = Flag(s, node, "nullok");
        var attributes = new EmbossPhylo.Attributes(
            IntAttribute(s, node, "size", type is "tree" or "distances" ? 0 : 1), Flag(s, node, "missval"), Flag(s, node, "continuous"), Flag(s, node, "genedata"),
            IntAttribute(s, node, "length", type == "properties" ? 0 : 1), type is "discretestates" or "properties" ? s.Attribute(node, "characters") : "");
        string std = StdPrompt(s, node);
        string def = InputDefault(s, node);
        s.Flush();
        EmbossPhylo.Value? value = null;
        var (text, typed) = Loop(s, node, std, required, def, reply =>
        {
            value = null;
            if (reply.Length == 0)
            {
                return nullok
                    ? []
                    : [[type switch
                    {
                        "distances" => "Error: Distances file is required",
                        "discretestates" => "Error: Input discrete states file is required",
                        "frequencies" => "Error: Input frequencies file is required",
                        _ => "Error: Input file is required",
                    }]];
            }

            value = ReadPhylogeny(s, type, reply, attributes);
            return value is not null
                ? []
                : [[type switch
                {
                    "tree" => $"Error: Unable to read tree data from '{reply}'",
                    "distances" => $"Error: Unable to read distances file '{reply}'",
                    "frequencies" => $"Error: Unable to read frequencies file '{reply}'",
                    "discretestates" => $"Error: Unable to read discrete states from '{reply}'",
                    _ => $"Error: Unable to read properties from '{reply}'",
                }]];
        });
        if (typed)
            s.Reply(node, text);
        s.Parsed.SaveInput("", text, noSequence: true);                  // acdInFileSave: the reply names the outputs
        SetData(s, node, value?.Text ?? "", value?.Calculated ?? EmbossPhylo.Empty(type));
        s.CrashAtExit |= value is { CrashAtExit: true };
        if (type == "frequencies")
            s.Frequencies.Add(value is not null);
    }

    private static EmbossPhylo.Value? ReadPhylogeny(State s, string type, string reply, EmbossPhylo.Attributes attributes)
    {
        var context = new EmbossFeatureReadContext { Program = s.Program };
        try
        {
            var file = EmbossLineFile.Open(s.Files, reply, s.Stdin, s.StdinPos, context);
            var value = EmbossPhylo.Read(type, file, reply, attributes, context);
            if (reply == "stdin")
                (s.StdinPos, s.StdinInUse) = (file!.Position, !file.Closed);
            return value;
        }
        catch (NotSupportedException e)
        {
            e.Data[UnreadInput] = reply;
            throw;
        }
        finally
        {
            foreach (string message in context.Messages)
                s.Say(message, false);
        }
    }

    // the value of an input of data ($(item)) and its calculated attributes
    private static void SetData(State s, AcdNode node, string value, Dictionary<string, string> calculated)
    {
        s.Values.Record(node, value);
        s.Parsed.Record(node.Name, value);
        s.Parsed.RecordCalculated(node.Name, calculated);
    }

    // acdAttrToInt
    private static int IntAttribute(State s, AcdNode node, string name, int fallback) => AcdCommandLine.TryToInt(s.Attribute(node, name), out int value) ? value : fallback;

    // acdSetArray: the values ([+-]?[0-9.]+ runs, ajFloatParse), their number, their limits and the sum
    private static void ArrayItem(State s, AcdNode node, bool required)
    {
        float Number(string attribute, float fallback)
            => CStr.ToFloat(s.Attribute(node, attribute), out float v) ? v : fallback;

        float min = Number("minimum", -float.MaxValue), max = Number("maximum", float.MaxValue), sum = Number("sum", 1.0f), tolerance = Number("tolerance", 0.01f);
        int precision = AcdCommandLine.TryToInt(s.Attribute(node, "precision"), out int p) ? p : 3;
        int size = AcdCommandLine.TryToInt(s.Attribute(node, "size"), out int n) ? n : 1;
        bool warnrange = s.BoolAttribute(node, "warnrange", true), sumtest = s.BoolAttribute(node, "sumtest", true);
        if (min > max && s.BoolAttribute(node, "failrange", true))
        {
            string message = s.Attribute(node, "rangemessage");
            throw s.Values.ItemError(node, message.Length > 0 ? $"Invalid range: {message}" : $"Invalid range: minimum value {CFormat.Fixed(min, 3)} more than maximum {CFormat.Fixed(max, 3)}");
        }

        if (size < 1)
            throw s.Values.ItemError(node, $"Array attribute size: {size} less than 1");
        string std = StdPrompt(s, node);
        string def = s.Parsed.Raw(node.Name) ?? (node.DefStr![AcdNode.DefDefault].Length > 0 ? ReplyDefault(s, node) : string.Join(' ', Enumerable.Repeat(CFormat.Fixed(sum / size, precision), size)));
        s.Flush();
        var (text, typed) = Loop(s, node, std, required, def, reply =>
        {
            var errors = new List<string[]>();
            var values = Regex.Matches(reply, "[+-]?[0-9.]+", RegexOptions.CultureInvariant).Select(m => CStr.ToFloat(m.Value, out float t) ? t : 0f).ToList();
            var messages = new List<string>();
            if (values.Count == 0)
                errors.Add([$"Error: Invalid array value '{reply}', please try again"]);
            else if (values.Count != size)
                errors.Add([$"Error: Bad array value, expected {size} values, found {values.Count}", $"Error: Invalid array value '{reply}', please try again"]);
            if (errors.Count > 0)
                return errors;
            float total = 0;
            for (int i = 0; i < size; i++)
            {
                float v = values[i];
                if (v < min)
                {
                    messages.Add($"Warning: floating point value [{i + 1}] out of range {CFormat.Fixed(v, precision)} less than (reset to) {CFormat.Fixed(min, precision)}");
                    v = min;
                }

                if (v > max)
                {
                    messages.Add($"Warning: floating point value [{i + 1}] out of range {CFormat.Fixed(v, precision)} more than (reset to) {CFormat.Fixed(max, precision)}");
                    v = max;
                }

                total += v;
            }

            if (warnrange)
            {
                foreach (string message in messages)
                    s.Say(message, true);
            }

            if (sumtest && Math.Abs(total - sum) > tolerance)
                errors.Add([$"Warning: Bad total {CFormat.Fixed(total, precision)}, required total is {CFormat.Fixed(sum, precision)} with tolerance {CFormat.Fixed(tolerance, precision)}", $"Error: Invalid array value '{reply}', please try again"]);
            return errors;
        });
        if (typed)
            s.Reply(node, text);
    }

    // acdSetRange: ajRangeNewStringLimits with the attributes minimum, maximum, minsize and size
    private static void RangeItem(State s, AcdNode node, bool required)
    {
        long Number(string attribute, long fallback)
            => long.TryParse(s.Attribute(node, attribute), NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out long v) ? v : fallback;

        long min = Number("minimum", 1), max = Number("maximum", uint.MaxValue), minsize = Number("minsize", 0), size = Number("size", 0);
        if (min > max && s.BoolAttribute(node, "failrange", true))
        {
            string message = s.Attribute(node, "rangemessage");
            throw s.Values.ItemError(node, message.Length > 0 ? $"Invalid range: {message}" : $"Invalid range: minimum value {min} more than maximum {max}");
        }

        string std = StdPrompt(s, node);
        string def = Default(s, node);
        var (text, typed) = Loop(s, node, std, required, def, reply =>
        {
            string? warning;
            try
            {
                var ranges = EmbossRangeSpec.Parse(reply, unchecked((int)min), max, name => s.Files.TryGetValue(name, out string? t) ? t : null);
                warning = RangeSize(2 * ranges.Count, size, minsize);
                if (warning is null)
                    return [];
            }
            catch (ArgumentException e)
            {
                warning = Regex.Replace(e.Message, @" \(Parameter '[^']*'\)$", "");
            }

            string error = $"Error: Bad range specification '{reply}'";
            return [warning.Length == 0 ? [error] : ["Warning: " + warning, error]];
        });
        if (typed)
            s.Reply(node, text);
    }

    // ajRangeNewStringLimits: the number of positions of a range
    private static string? RangeSize(long numbers, long size, long minsize)
    {
        if (size != 0)
            return numbers != size ? $"Range specification requires exactly {size} pairs" : null;
        return numbers < minsize ? $"Range specification requires at least {minsize} pairs" : null;
    }

    // acdSetMatrix, acdSetMatrixf: the matrix of the protein / nucleotide name of the item is read
    private static void MatrixItem(State s, AcdNode node, bool required)
    {
        bool protein = s.BoolAttribute(node, "protein", true);
        string name = s.Attribute(node, protein ? "pname" : "nname");
        if (name.Length == 0)
            name = protein ? "EBLOSUM62" : "EDNAFULL";
        string std = StdPrompt(s, node);
        string def = s.Parsed.Raw(node.Name) ?? (node.DefStr![AcdNode.DefDefault].Length > 0 ? ReplyDefault(s, node) : name);
        s.Flush();
        var (text, typed) = Loop(s, node, std, required, def, reply =>
        {
            if (reply.Length == 0)
                return [["Error: Matrix is required"]];
            var warnings = new List<string>();
            bool read = node.Type!.Name == "matrix"
                ? EmbossMatrix.NewFile(reply, s.Files, warnings.Add) is not null
                : EmbossMatrixf.NewFile(reply, s.Files, warnings.Add) is not null;
            foreach (string warning in warnings)
                s.Say("Warning: " + warning, true);
            return read ? [] : [[$"Error: Unable to read matrix '{reply}'"]];
        });
        if (typed)
            s.Reply(node, text);
    }

    // acdSetDatafile: the data file of the name (else the program) with the extension (else "dat") is opened
    private static void DataFileItem(State s, AcdNode node, bool required)
    {
        bool nullok = Flag(s, node, "nullok");
        string std = StdPrompt(s, node);
        string def = s.Parsed.Raw(node.Name) ?? ReplyDefault(s, node);
        s.Flush();
        string directory = s.Attribute(node, "directory");
        var (text, typed) = Loop(s, node, std, required, def, reply =>
        {
            if (reply.Length > 0)
                return DataFileExists(s, reply, directory) ? [] : [[$"Error: Unable to open data file '{reply}' for input"]];
            return nullok ? [] : [["Error: Input file is required"]];
        });
        if (typed)
            s.Reply(node, text);
    }

    // ajDatafileNewInNamePathS: the work directory, ./.embossdata, the directory of the item and the data directory (the files of the installation are found there)
    private static bool DataFileExists(State s, string name, string directory)
    {
        string data = EmbossRunEnvironment.Current.DataDir;
        string dir = EmbossOutPath.FixDirectory(directory);
        if (s.Files.ContainsKey(name) || s.Files.ContainsKey(".embossdata/" + name) || s.Files.ContainsKey(data + name) || (dir.Length > 0 && (s.Files.ContainsKey(dir + name) || s.Files.ContainsKey(data + dir + name))))
            return true;
        return EmbossMatrixf.IsUnheldDataFile(name) || SubstitutionMatrix.BuiltInNames.Contains(name, StringComparer.Ordinal) || EmbossMatrixf.ExtraMatrixText(name) is not null
            || name is "Etcode.dat" or "Emethylsites.dat" or "REBASE/embossre.equ" || IsDirectory(s.Files, name);
    }

    private static bool IsDirectory(IReadOnlyDictionary<string, string> files, string name)
    {
        string trimmed = name.TrimEnd('/');
        return trimmed.Length > 0 && (trimmed == "." || EmbossReportArgs.ExistingDirectories(files).Contains(trimmed) || files.Keys.Any(k => k.StartsWith(trimmed + "/", StringComparison.Ordinal)));
    }

    // acdSetCodon: the codon usage file (acdInFileSave: its name, when no input has been saved)
    private static void CodonItem(State s, AcdNode node, bool required)
    {
        bool nullok = Flag(s, node, "nullok");
        string format = s.Parsed.RawAssoc(node.Name, "format") ?? "";
        string std = StdPrompt(s, node);
        string def = Default(s, node);
        var (text, typed) = Loop(s, node, std, required, def, reply =>
        {
            if (reply.Length > 0)
                return EmbossCodonUsage.Read(reply, format, s.Files) is null ? [[$"Error: Unable to read codon usage '{reply}'"]] : [];
            return nullok ? [] : [["Error: Codon file is required"]];
        });
        if (typed)
            s.Reply(node, text);
        if (text.Length > 0)
            s.Parsed.SaveInput("", text, fix: false, noSequence: true);
    }

    // acdSetInfile: the file (in the directory of the item when the name has none) is opened; a nullok and trydefault default may be missing
    private static void InfileItem(State s, AcdNode node, bool required)
    {
        bool nullok = Flag(s, node, "nullok"), trydefault = Flag(s, node, "trydefault");
        string directory = s.Attribute(node, "directory");
        string std = StdPrompt(s, node);
        string def = InputDefault(s, node);
        s.Flush();
        var (text, typed) = Loop(s, node, std, required, def, reply =>
        {
            if (reply.Length == 0)
                return nullok ? [] : [["Error: Input file is required"]];
            bool path = reply.Contains('/', StringComparison.Ordinal);
            string opened = !path && directory.Length > 0 ? EmbossOutPath.FixDirectory(directory) + reply : reply;
            if (reply == "stdin" || s.Files.ContainsKey(opened) || IsDirectory(s.Files, opened) || (nullok && trydefault && reply == def))
                return [];
            string shown = directory.Length > 0 && !path ? directory + "/" + reply : reply;
            return [[$"Error: Unable to open file '{shown}' for input"]];
        });
        if (typed)
            s.Reply(node, text);
        if (text.Length > 0)
            s.Parsed.SaveInput("", text, noSequence: true);
    }

    // acdSetDirectory
    private static void DirectoryItem(State s, AcdNode node, bool required)
    {
        bool nullok = Flag(s, node, "nullok");
        string std = StdPrompt(s, node);
        // acdReplyInit of a directory: the default attribute, else "." (empty for a nullok and nulldefault item)
        string def = s.Parsed.Raw(node.Name) ?? ReplyDefault(s, node);
        s.Flush();
        var (text, typed) = Loop(s, node, std, required, def, reply =>
        {
            if (reply.Length == 0)
                return nullok ? [] : [["Error: Directory path is required"]];
            if (reply is "." or "./" || IsDirectory(s.Files, reply))
                return [];
            string fixedName = reply.EndsWith('/') ? reply : reply + "/";
            return [[$"Error: Unable to open directory '{fixedName}'"]];
        });
        if (typed)
            s.Reply(node, text);
    }

    // acdSetPattern, acdSetRegexp: the length, then the reading of the pattern (or of the file of "@file")
    private static void PatternItem(State s, AcdNode node, bool required)
    {
        string type = node.Type!.Name;
        int min = AcdCommandLine.TryToInt(s.Attribute(node, "minlength"), out int low) ? low : 1;
        int max = AcdCommandLine.TryToInt(s.Attribute(node, "maxlength"), out int high) ? high : int.MaxValue;
        string std = StdPrompt(s, node);
        string def = Default(s, node);
        var (text, typed) = Loop(s, node, std, required, def, reply =>
        {
            var errors = new List<string[]>();
            if (reply.Length < min)
                errors.Add([$"Error: Too short ({node.Name}) - minimum length is {min} characters"]);
            if (reply.Length > max)
                errors.Add([$"Error: Too long ({node.Name}) - maximum length is {max} characters"]);
            if (errors.Count > 0)
                return errors;
            if (s.Settings.Readers is { } readers && readers.TryGetValue(type, out var reader))
            {
                s.Parsed.SetReply(node.Name, reply);
                var context = new EmbossFeatureReadContext { Program = s.Program };
                try
                {
                    reader(s.Parsed, s.Files, context);
                    foreach (string message in context.Messages)
                        s.Say(message, true);
                }
                catch (EmbossAcdDieException e)
                {
                    errors.Add([.. context.Messages, .. e.Messages.Where(m => !m.StartsWith("Died: ", StringComparison.Ordinal))]);
                }

                return errors;
            }

            if (type == "regexp")
                throw Unsupported("the regular expressions of this program have no reader");
            string? format = s.Parsed.RawAssoc(node.Name, "pformat");
            if (!string.IsNullOrEmpty(format) && !format.Equals("fasta", StringComparison.OrdinalIgnoreCase) && !format.Equals("simple", StringComparison.OrdinalIgnoreCase))
                s.Say($"Error: Unrecognized pattern file format '{format}'", true);
            if (reply.StartsWith('@') && !s.Files.ContainsKey(reply[1..]))
                errors.Add([$"Error: Unable to open pattern file '{reply[1..]}'", $"Error: Bad pattern definition:\n   '{reply}'"]);
            return errors;
        });
        if (typed)
            s.Reply(node, text);
    }

    // acdSetSeq, acdSetSeqall, acdSetSeqset, acdSetSeqsetall: the input is read, then -sask asks for begin, end and reverse
    private static void SequenceItem(State s, AcdNode node, bool required)
    {
        string type = node.Type!.Name;
        bool nullok = Flag(s, node, "nullok");
        string std = StdPrompt(s, node);
        string def = InputDefault(s, node);
        s.Flush();
        var (usa, typed) = Loop(s, node, std, required, def, reply =>
        {
            if (reply.Length == 0)
                return nullok ? [] : [["Error: Failed to open filename ''", "Error: Unable to read sequence ''"]];
            s.Parsed.SetReply(node.Name, reply);
            bool standardInput = reply == "stdin" || reply.EndsWith("::stdin", StringComparison.Ordinal);
            int start = s.StdinPos;
            using var scope = standardInput ? EmbossRunEnvironment.Enter(EmbossRunEnvironment.Current with { Stdin = s.Stdin[start..] }) : null;
            try
            {
                if (type is "sequence" or "seqall")
                    s.Values.ReadSequence(node);
                else
                    s.Values.ReadSet(node);
            }
            catch (EmbossAcdDieException e)
            {
                return [[.. e.Messages.Where(m => !m.StartsWith("Died: ", StringComparison.Ordinal))]];
            }

            if (standardInput)
            {
                // the whole standard input is read; a stream of sequences keeps it open ("Standard input in use")
                s.SequenceStdin = start;
                s.StdinPos = s.Stdin.Length;
                s.StdinInUse = type == "seqall";
            }

            return [];
        });
        if (usa.Length == 0)
            return;
        if (typed)
            s.Reply(node, usa);
        Ask(s, node, usa);
    }

    /// <summary><c>sask</c>: after the sequence is read the program asks for the begin, the end and (a nucleotide sequence) the reverse strand, with the replies <c>start</c>, <c>end</c> and <c>N</c>.</summary>
    private static void Ask(State s, AcdNode node, string usa)
    {
        string? given = s.Parsed.RawAssoc(node.Name, "sask", node.PNum) ?? AssocDefault(node, "sask");
        if (given is null || !AcdFile.ToBool(given, out bool ask) || !ask)
            return;
        string type = node.Type!.Name;
        string invalid = type == "sequence" ? "Invalid sequence position" : "Invalid integer value";
        // a range of the USA ("file[2:9]", "file[2:9:r]") sets begin, end and reverse
        var range = Regex.Match(usa, @"\[(-?[0-9]*):(-?[0-9]*)(:r)?\]$", RegexOptions.CultureInvariant);
        bool Set(string qualifier, int group)
            => s.Parsed.RawAssoc(node.Name, qualifier, node.PNum) is { Length: > 0 } || (range.Success && int.TryParse(range.Groups[group].Value, NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out int v) && v != 0);

        bool set = type is "seqset" or "seqsetall";

        // the value of a reply (0 = the whole length, or no question). acdSetSeq / acdSetSeqall set the range of the reader, so the sequences have it; acdSetSeqset / acdSetSeqsetall set it on the set that has been read
        int Position(string qualifier, string prompt, string word, int group)
        {
            if (Set(qualifier, group))
                return 0;
            int position = 0;
            var (_, typed) = AssocLoop(s, node, qualifier, prompt, word, reply =>
            {
                string v = reply.Equals(word, StringComparison.OrdinalIgnoreCase) ? "0" : reply;
                return AcdCommandLine.TryToInt(v, out position) ? null : $"Error: {invalid} '{v}'";
            });
            if (!typed || position == 0)
                return 0;
            if (!set)
                s.ReplyAssociated(node, qualifier, position.ToString(CultureInfo.InvariantCulture));
            return position;
        }

        int begin = Position("sbegin", " Begin at position", "start", 1);
        int end = Position("send", "   End at position", "end", 2);
        bool reverse = false;
        if (s.Values.Calculated(node, "nucleic") == "Y" && s.Parsed.RawAssoc(node.Name, "sreverse", node.PNum) is not { Length: > 0 } && !range.Groups[3].Success)
        {
            var (_, answered) = AssocLoop(s, node, "sreverse", "    Reverse strand", "N", reply => AcdCommandLine.TryToBool(reply, out reverse) ? null : $"Error: Invalid Y/N value '{reply}'");
            if (answered && reverse)
                s.ReplyAssociated(node, "sreverse", "Y");
            else
                reverse = false;
        }

        if (!set && (begin != 0 || end != 0 || reverse))
            s.Parsed.RecordAsked(node.Name, begin, end, reverse);
        if (set && (begin != 0 || end != 0))
        {
            s.Parsed.SetRangeReply(node.Name, begin, end);
            s.Values.RangeOfSet(node, begin, end, reverse);
        }
    }

    // acdSetFeatures: a feature table that cannot be read is no acdBadVal - the tries run out; then -fask asks for begin, end and reverse
    private static void FeaturesItem(State s, AcdNode node, bool required)
    {
        string std = StdPrompt(s, node);
        string def = InputDefault(s, node);
        s.Flush();
        string? format = s.Parsed.RawAssoc(node.Name, "fformat"), openFile = s.Parsed.RawAssoc(node.Name, "fopenfile");
        for (int itry = s.Tries; itry > 0; itry--)
        {
            var (reply, typed) = required && !s.Settings.Auto ? UserGet(s, node, std, def) : (def, false);
            var context = new EmbossFeatureReadContext { Program = s.Program };
            var table = EmbossFeatureUfo.Read(reply, format, openFile, "", name => EmbossSeqall.InputText(s.Files, name), context);
            foreach (string message in context.Messages)
                s.Say(message, table is not null);
            if (table is null)
                continue;
            if (typed)
                s.Reply(node, reply);
            s.Parsed.SaveInput(table.SeqId, reply, noSequence: true);         // nothing, when a sequence in front has given the name
            if (s.Parsed.RawAssoc(node.Name, "fask") is { } fask && AcdFile.ToBool(fask, out bool ask) && ask)
                AskFeatures(s, node, table.Length);
            return;
        }

        throw NoMoreRetries(s, node);
    }

    private static void AskFeatures(State s, AcdNode node, int length)
    {
        void Number(string qualifier, string prompt, string word)
        {
            if (s.Parsed.RawAssoc(node.Name, qualifier) is { Length: > 0 })
                return;
            int value = 0;
            var (_, typed) = AssocLoop(s, node, qualifier, prompt, word, reply => AcdCommandLine.TryToInt(reply, out value) ? null : $"Error: Invalid integer value '{reply}'");
            if (typed)
                s.ReplyAssociated(node, qualifier, value.ToString(CultureInfo.InvariantCulture));
        }

        Number("fbegin", " Begin at position", "1");
        Number("fend", "   End at position", length.ToString(CultureInfo.InvariantCulture));
        if (s.Parsed.RawAssoc(node.Name, "freverse") is { Length: > 0 })
            return;
        bool reverse = false;
        var (_, answered) = AssocLoop(s, node, "freverse", "    Reverse strand", "N", reply => AcdCommandLine.TryToBool(reply, out reverse) ? null : $"Error: Invalid Y/N value '{reply}'");
        if (answered && reverse)
            s.ReplyAssociated(node, "freverse", "Y");
    }

    // acdSetOutfile, acdSetSeqout, acdSetAlign, acdSetReport, acdSetFeatout, acdSetOutresource: the default name is made (acdOutFilename) and the file is opened
    private static void OutputItem(State s, AcdNode node, bool required)
    {
        string type = node.Type!.Name;
        if (OutTypes.ContainsKey(type))
        {
            // acdSetOutproperties passes a type that acdSetOutType does not know; the other types without an attribute name stop when acdSetOutType resolves it
            if (type == "outproperties")
                throw s.Values.TypeError(node, "Unknown output type 'properties'");
            if (!EmbossAcdAttributeNames.IsAttribute(type, "name"))
                throw s.Values.ItemError(node, "Unknown attribute 'name'\n");
        }

        string? given = s.Parsed.Raw(node.Name);
        bool nullDefault = NullDefault(s, node);
        bool definedEmpty = given is { Length: 0 } && nullDefault;
        string attribute = node.DefStr![AcdNode.DefDefault];
        string def;
        if (definedEmpty)
            def = OutputName(s, node);
        else if (given is not null)
            def = given;
        else if (attribute.Length == 0 && nullDefault)
            def = "";
        else
            def = ReplyDefault(s, node);                              // the default attribute, else the name acdOutFilename makes
        if (CallsOutFilename(s, node))
            s.OutFiles++;
        s.Flush();
        string std = StdPrompt(s, node);
        bool nullok = Flag(s, node, "nullok");
        string full = "";
        var (text, typed) = Loop(s, node, std, required, def, reply =>
        {
            if (reply.Length == 0)
                return nullok ? [] : [[type switch
                {
                    "report" => "Error: Report file is required",
                    "align" => "Error: Alignment file is required",
                    "seqout" or "seqoutall" or "seqoutset" => "Error: Output USA is required",
                    "featout" => "Error: Output UFO is required",
                    _ => "Error: Output file is required",
                }]];
            return OpenOutput(s, node, reply, out full);
        }, type == "report" ? _ => ReportRetryDefault(s, node) : null);
        if (typed)
            s.Reply(node, text);
        s.Values.Record(node, full);
    }

    // acdSetReport reads its associated qualifiers inside the loop, each into acdReplyDef: the next try has the last of them, rmaxseq, for its default
    private static string ReportRetryDefault(State s, AcdNode node)
    {
        string value = s.Parsed.RawAssoc(node.Name, "rmaxseq") ?? AssocDefault(node, "rmaxseq") ?? "";
        return value.Length == 0 || value == "default" ? "0" : value;
    }

    // the opening of the file of an output item: the errors of the library; an opened file is noted
    private static List<string[]> OpenOutput(State s, AcdNode node, string reply, out string full)
    {
        string type = node.Type!.Name;
        full = reply;
        if (type is "seqout" or "seqoutall" or "seqoutset" or "featout")
        {
            bool sequences = type != "featout";
            string directory = EmbossOutPath.FixDirectory(s.Parsed.RawAssoc(node.Name, sequences ? "osdirectory" : "ofdirectory"));
            string name = reply, format = "";
            var split = Regex.Match(reply, "^([A-Za-z0-9-]*)::?(.*)$", RegexOptions.CultureInvariant | RegexOptions.Singleline);
            if (split.Success)
                (format, name) = (split.Groups[1].Value, split.Groups[2].Value);   // ajSeqoutUsaProcess, ajFeattabOutOpen: "format::file"
            if (sequences)
            {
                if ((s.Parsed.RawAssoc(node.Name, "ossingle") ?? AssocDefault(node, "ossingle")) is { } single && AcdFile.ToBool(single, out bool one) && one)
                    return [];                                               // with -ossingle (seqretsplit: by default) the files are opened when the sequences are written
                if (split.Success && format.Length > 0 && EmbossSeqWrite.Find(format) is null)
                    return [[$"Error: Unable to write sequence to '{directory}{reply}'"]];
            }
            else if (s.Parsed.RawAssoc(node.Name, "ofopenfile") is { Length: > 0 } openFile)
            {
                name = openFile;
            }

            if (name is "stdout" or "stderr" or "")
                return [];
            string path = EmbossOutPath.Combine(directory, name);
            int error = EmbossOutPath.OpenError(s.Files, path);
            if (error == 0)
            {
                s.Open(path);
                return [];
            }

            if (sequences)
            {
                var context = new EmbossFeatureReadContext { Program = s.Program };
                EmbossOutPath.OpenFailed(context, name, directory, reply, error);
                return [[.. context.Messages]];
            }

            return [[$"Warning: Failed to open output file '{name}' in directory '{directory}' error:{error} '{EmbossOutPath.ErrorText(error)}'", $"Error: Unable to open features output '{directory}{reply}'"]];
        }

        if (OutTypes.ContainsKey(type))
            return OpenResource(s, node, reply, out full);
        if (type == "align")
            CheckAlignment(s, node);
        // ajFilenameReplacePathS: the directory of -odirectory / -rdirectory / -adirectory is put in front of a name without one, "stdout" included (it is a file of that name then)
        string qualifier = type switch { "report" => "rdirectory", "align" => "adirectory", _ => "odirectory" };
        string dir = EmbossOutPath.FixDirectory(s.Parsed.RawAssoc(node.Name, qualifier));
        full = dir.Length > 0 && !reply.Contains('/', StringComparison.Ordinal) ? dir + reply : reply;
        bool append = type == "outfile" && Flag(s, node, "append");
        if (!append && full is "stdout" or "stderr")
            return [];
        int failed = EmbossOutPath.OpenError(s.Files, full);
        if (failed == 0)
        {
            s.Open(full);
            return [];
        }

        string warning = $"Warning: Failed to open output file '{full}' error:{failed} '{EmbossOutPath.ErrorText(failed)}'";
        return [type switch
        {
            "report" => [warning, $"Error: Unable to open report file '{full}'"],
            "align" => [warning, $"Error: Unable to open alignment file '{full}'"],
            _ => append ? [$"Error: Unable to open file '{full}' for output"] : [warning, $"Error: Unable to open file '{full}' for output"],
        }];
    }

    // acdSetOutType: ajOutfileNewNameS takes "format::file" (a file that cannot be opened ends the reference by a fault), then the format is validated
    private static List<string[]> OpenResource(State s, AcdNode node, string reply, out string full)
    {
        string type = node.Type!.Name;
        string format = s.Parsed.RawAssoc(node.Name, "oformat") ?? OutTypes[type].Format;
        string directory = EmbossOutPath.FixDirectory(s.Parsed.RawAssoc(node.Name, "odirectory"));
        full = directory.Length > 0 && !reply.Contains('/', StringComparison.Ordinal) ? directory + reply : reply;
        int split = full.IndexOf("::", StringComparison.Ordinal);
        if (split > 0)
        {
            format = full[..split];
            full = split + 2 < full.Length ? full[(split + 2)..] : full[^1..];
        }

        if (full != "stdout")
        {
            int failed = EmbossOutPath.OpenError(s.Files, full);
            if (failed != 0)
                throw new InvalidOperationException($"An output file of the type '{type}' that cannot be opened (error {failed}): the reference program dies by a segmentation fault.");
            s.Open(full);
        }

        var (formats, listed) = OutFormats[type];
        if (formats.Contains(format, StringComparer.OrdinalIgnoreCase))
            return [];
        string died = $"Died: Output option -{node.Name}: Format validation failed for type '{type}'";
        throw new EmbossAcdDieException(listed && format.Length > 0 ? [$"Error: Unknown output format '{format}'", died] : [died]);
    }

    // ajAlignValid of acdSetAlign: an unknown format ends the run, a width below 10 is reset
    private static void CheckAlignment(State s, AcdNode node)
    {
        string format = s.Parsed.RawAssoc(node.Name, "aformat") ?? AssocDefault(node, "aformat") ?? "";
        if (format.Length > 0 && !EmbossAlignmentWriter.TryParseFormat(format, out _))
            throw new EmbossAcdDieException([$"Error: Unknown alignment format '{format}'", $"Died: Alignment option -{node.Name}: Validation failed"]);
        if (s.Parsed.RawAssoc(node.Name, "awidth") is { } width && AcdCommandLine.TryToInt(width, out int w) && w < 10)
            s.Say($"Warning: Alignment width (-awidth={w.ToString(CultureInfo.InvariantCulture)}) too narrow, reset to 10", true);
    }

    // acdSetGraph, acdSetXygraph: the value names a device
    private static void GraphItem(State s, AcdNode node, bool required)
    {
        bool nullok = Flag(s, node, "nullok");
        string std = StdPrompt(s, node);
        string def = Default(s, node);
        var (text, typed) = Loop(s, node, std, required, def, reply =>
        {
            if (reply.Length == 0)
                return nullok ? [] : [["Error: Graph is required"]];
            var context = new EmbossFeatureReadContext { Program = s.Program };
            if (EmbossGraphXy.FindDevice(reply, true, context) >= 0)
                return [];
            EmbossGraphXy.DumpDevices(context);
            string kind = node.Type!.Name == "xygraph" ? "XY graph" : "graph";      // acdSetGraph, acdSetGraphxy
            return [[.. context.Messages, $"Error: Invalid {kind} value '{reply}'"]];
        });
        if (typed)
            s.Reply(node, text);
    }

    // acdSetAssembly, acdSetObo, acdSetRefseq, acdSetResource, acdSetTaxon, acdSetText, acdSetUrl, acdSetVariation, acdSetXml: the input is opened and read by the reader of its type (EmbossDataInput)
    private static void DataItem(State s, AcdNode node, bool required)
    {
        string type = node.Type!.Name;
        bool nullok = Flag(s, node, "nullok");
        int maxreads = type is "assembly" or "refseq" ? 0 : IntAttribute(s, node, "maxreads", int.MaxValue);
        string std = StdPrompt(s, node);
        string def = InputDefault(s, node);
        s.Flush();
        var context = new EmbossFeatureReadContext { Program = s.Program };
        var environment = DataEnvironment(s, context);
        var data = new EmbossDataInput(type, environment);
        string reply = def;
        bool typed = false, read = false, omitted = false;
        for (int itry = s.Tries; itry > 0 && !read && !omitted; itry--)
        {
            (reply, typed) = required && !s.Settings.Auto ? UserGet(s, node, std, def) : (def, false);
            omitted = reply.Length == 0 && nullok;
            if (!omitted)
                read = ReadData(s, node, data, environment, context, reply);
        }

        if (!read && !omitted)
            throw NoMoreRetries(s, node);
        if (type == "refseq")                                             // acdSetRefseq deletes the input: the standard input is free again
        {
            data.Delete();
            (s.StdinPos, s.StdinInUse) = (environment.StdinPosition, environment.StdinOpen);
        }

        // an input that is left out has no object, which these types use all the same
        if (omitted && (type is "assembly" or "text" or "url" or "variation" || (maxreads > 1)))
            throw new InvalidOperationException($"The reference program dies by a fault here (the {type} input '{node.Name}' is left out and its object is used).");
        if (typed)
            s.Reply(node, reply);
        if (type != "text")                                              // acdInFileSave: the name of the entry names the outputs; an XML input has none
            s.Parsed.SaveInput(omitted || type == "xml" ? "" : data.Entry.Id, reply, noSequence: true);
        SetData(s, node, reply, []);
        s.CrashAtExit |= data.CrashAtExit;
    }

    /// <summary>The key of <see cref="Exception.Data"/> that marks a failure of an input that only <c>acdSetAll</c> reads.</summary>
    internal const string UnreadInput = "input";

    // one try of a data input: the query of the reply with its associated qualifiers is opened and read; the messages of the library follow
    private static bool ReadData(State s, AcdNode node, EmbossDataInput data, EmbossDataEnvironment environment, EmbossFeatureReadContext context, string reply)
    {
        string? Associated(string qualifier) => s.Parsed.RawAssoc(node.Name, qualifier, node.PNum) ?? AssocDefault(node, qualifier);
        bool Set(string qualifier) => Associated(qualifier) is { } value && AcdFile.ToBool(value, out bool on) && on;
        data.SetQuery(reply);
        if (data.Kind == "url")
        {
            data.Swiss = Set("swiss");
            data.Embl = Set("embl");
            data.Accession = Associated("accession") ?? "";
            data.IdentifierTypes = Associated("identifier") ?? "";
        }

        data.Textin.Formatstr = Associated("iformat") ?? "";
        if (data.Kind != "url")
        {
            data.Textin.QryFields = Associated("iquery") ?? "";
            if (Associated("ioffset") is { } offset && EmbossQueryParse.ToLong(offset, out long position))
                data.Textin.Fpos = position;
        }

        (environment.StdinPosition, environment.StdinOpen) = (s.StdinPos, s.StdinInUse);
        try
        {
            return data.Read();
        }
        catch (NotSupportedException e)
        {
            // no program reads these items again, so what cannot be read here must not be passed over with -auto
            e.Data[UnreadInput] = node.Name;
            throw;
        }
        finally
        {
            (s.StdinPos, s.StdinInUse) = (environment.StdinPosition, environment.StdinOpen);
            foreach (string message in context.Messages)
                s.Say(message, false);
            context.Messages.Clear();
        }
    }

    // what a data input reads: the files of the run, the files of the installation that the databases name, the standard input and the sequences of a reference sequence
    private static EmbossDataEnvironment DataEnvironment(State s, EmbossFeatureReadContext context)
    {
        var names = s.Settings.Names?.Invoke();
        string? Text(string name) => EmbossSeqall.RunFileText(s.Files, name) ?? EmbossObo.File(name);
        var query = new EmbossQueryEnv
        {
            Files = name => name == "stdin" ? s.Stdin : Text(name),
            Names = names,
            IsDatabase = name => names?.IsDatabase(name) ?? false,
            IsServer = name => names?.IsServerName(name) ?? false,
            Directory = dir => EmbossSeqall.ListDirectory(s.Files, dir),
            Matching = pattern => Matching(s.Files, pattern),
        };
        return new EmbossDataEnvironment
        {
            Query = query,
            Context = context,
            Files = Text,
            Matching = pattern => Matching(s.Files, pattern),
            Stdin = s.Stdin,
            SequenceLength = usa => SequenceLength(s, usa, context),
        };
    }

    // the files a name with wildcards stands for (the order of a directory is that of the file system: the port takes the ordinal order)
    private static IReadOnlyList<string> Matching(IReadOnlyDictionary<string, string> files, string pattern)
    {
        int slash = pattern.LastIndexOf('/');
        string directory = pattern[..(slash + 1)], name = pattern[(slash + 1)..];
        return [.. files.Keys
            .Where(key => key.StartsWith(directory, StringComparison.Ordinal) && !key.AsSpan(directory.Length).Contains('/') && EmbossWild.MatchCase(key[directory.Length..], name))
            .Order(StringComparer.Ordinal)];
    }

    // the sequence that a range of a reference sequence names, read as ajSeqRead reads it; what the reading reports goes in front of the message of the reference sequence reader
    private static long? SequenceLength(State s, string usa, EmbossFeatureReadContext context)
    {
        var reading = new EmbossFeatureReadContext { Program = s.Program };
        var sequence = EmbossSeqall.Open(s.Program, usa, s.Files, new EmbossSequenceQualifiers(), false, reading, single: true);
        context.Messages.AddRange(reading.Messages.Where(m => !m.StartsWith("Error: Unable to read sequence ", StringComparison.Ordinal)));
        if (sequence is null)
            return null;
        var first = sequence.Peek();
        EmbossSeqRange.Trim(first);
        return first.Seq.Length;
    }
}
