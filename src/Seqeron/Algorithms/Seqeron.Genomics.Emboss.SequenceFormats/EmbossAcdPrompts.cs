// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Text;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

/// <summary>
/// The prompts of the ACD library for a run without <c>-auto</c> (B09 WP112u, F479; <c>acdSetAll</c>, <c>acdIsRequired</c>, <c>acdUserGet</c>, <c>acdPrompt*</c> of <c>ajacd.c</c>): the items of the ACD file are set in the order of the
/// file; an item that is required (not on the command line, <c>standard</c> true or, with <c>-options</c>, <c>additional</c> true) is asked for with the message of its code, prompt, information, standard prompt or help
/// (<c>"%S [%S]: "</c> with the default of the reply) and answered from the standard input. The prose of the messages is the text of the ACD file of the run and of <c>acd/codes.english</c>, <c>acd/knowntypes.standard</c> (owner decision O-15).
/// Only the end of the standard input is answered here: <c>Error: Unable to get reply from user - end of standard input</c>, status 1.
/// </summary>
internal static partial class EmbossAcdPrompts
{
    private static NotSupportedException Unsupported(string what) => new($"The prompts of the ACD library (B09 WP112u): {what}.");

    /// <summary><c>ajStrCutComments</c> and the table of <c>acdReadKnowntype</c>: the description (the fourth column) of a known type, by its name in lower case with blanks for underscores.</summary>
    internal static Dictionary<string, string> ReadKnownTypes(string text)
    {
        var table = new Dictionary<string, string>(StringComparer.OrdinalIgnoreCase);
        foreach (string raw in text.Split('\n'))
        {
            string line = raw.TrimEnd('\r');
            int hash = line.IndexOf('#', StringComparison.Ordinal);
            if (hash >= 0)
                line = line[..hash];
            if (line.Trim(' ', '\t').Length == 0)
                continue;
            string[] f = line.Split('|', 4);
            if (f.Length < 4)
                continue;
            table[Excess(f[0]).Replace('_', ' ')] = Excess(f[3]);
        }

        return table;
    }

    /// <summary><c>ajStrRemoveWhiteExcess</c>.</summary>
    private static string Excess(string s) => Regex.Replace(s.Trim(' ', '\t', '\n', '\r'), @"[ \t\n\r]+", " ");

    private sealed class State(EmbossAcdArgs parsed, string program, Dictionary<string, string>? codes, Dictionary<string, string>? knownTypes)
    {
        public readonly Dictionary<string, int> Counts = [];
        public string Doc = "";                              // the documentation line
        public int OutFiles;
        public int OtherInputs;                              // inputs whose object name (not the file name) names the outputs: the port does not read them
        public string OtherName = "";
        public readonly List<string> Opened = [];
        public AcdValues Values { get; set; } = null!;

        public EmbossAcdArgs Parsed => parsed;
        public string Program => program;

        public Dictionary<string, string> Codes => codes ?? throw Unsupported("the coded texts are third-party prose of the file acd/codes.english, which the files of the run must hold (owner decision O-15)");

        public string? KnownType(AcdNode node)
        {
            string known = node.AttrValue("knowntype") ?? "";
            if (known.Length == 0)
                return null;
            if (knownTypes is null)
                throw Unsupported("the descriptions of the known types are third-party prose of the file acd/knowntypes.standard, which the files of the run must hold (owner decision O-15)");
            return knownTypes.TryGetValue(known, out string? d) ? d : null;
        }

        public int Next(string function) => Counts[function] = Counts.GetValueOrDefault(function) + 1;
    }

    /// <summary>
    /// The prompts of the run: null when no prompt ends the run (the items are all answered by the command line and the defaults), else the result of the program that stopped at the first prompt (the standard input is empty).
    /// </summary>
    internal static EmbossRunResult? Run(AcdFile acd, EmbossAcdArgs parsed, IReadOnlyDictionary<string, string> files, bool options, string? stdin, string doc)
    {
        files.TryGetValue("acd/codes.english", out string? codesText);
        files.TryGetValue("acd/knowntypes.standard", out string? knownText);
        var state = new State(parsed, acd.Program, codesText is null ? null : EmbossAcdHelp.ReadCodes(codesText), knownText is null ? null : ReadKnownTypes(knownText));
        state.Values = new AcdValues(acd, parsed, "acd/" + acd.Program + ".acd", name => parsed.NamedValue(name), files);
        state.Doc = doc;
        try
        {
            return Items(acd, parsed, state, options, stdin);
        }
        catch (EmbossAcdDieException e)
        {
            return new EmbossRunResult("", state.Doc + EmbossRunResult.Join([.. state.Values.RangeWarnings, .. e.Messages]), 1, new Dictionary<string, string>());
        }
    }

    private static EmbossRunResult? Items(AcdFile acd, EmbossAcdArgs parsed, State state, bool options, string? stdin)
    {
        foreach (var node in acd.List)
        {
            if (!node.IsQtype || node.Assoc || node.Level == AcdLevel.Appl || IsGeneral(acd, node))
                continue;
            string std = StdPrompt(state, node);
            bool defined = parsed.Raw(node.Name) is not null;
            bool required = !defined && Required(state, node, options);
            if (state.Values.Warnings.Count > 0)
                throw Unsupported("a warning of an expression of the ACD file (row R15-12o2)");
            if (required)
            {
                // the warnings of the expressions are printed where the library resolves them: the reply (before the menu), the values of a list (behind its header), the message (behind the menu)
                string reply = ReplyDefault(state, node);
                string replyWarnings = TakeWarnings(state);
                string menu = replyWarnings + Menu(state, node);
                string message = Message(state, node, std);
                menu += TakeWarnings(state);
                string prompt = reply.Length > 0 ? $"{message} [{reply}]: " : $"{message}: ";
                string doc = state.Doc + EmbossRunResult.Join(state.Values.RangeWarnings);
                if (!string.IsNullOrEmpty(stdin))
                    throw Unsupported("the replies of the standard input (row R15-12o2)");
                return new EmbossRunResult("", doc + menu + prompt + "Error: Unable to get reply from user - end of standard input\n", 1, OpenedFiles(state));
            }

            if (!defined && node.Type!.Name is "sequence" or "seqall" or "seqset" or "seqsetall" && !Flag(state, node, "nullok"))
            {
                // acdSetSeq without a value that is not required: the empty USA is read (ajSeqRead fails) and acdBadVal dies without a prompt
                string def = node.DefStr![AcdNode.DefDefault];
                if (def.Length > 0)
                    throw Unsupported("a default USA of a sequence item that is not required (row R15-12o2)");
                return new EmbossRunResult("", state.Doc + EmbossRunResult.Join(state.Values.RangeWarnings) + $"Error: Failed to open filename ''\nError: Unable to read sequence ''\nDied: {state.Program} terminated: Bad value for '-{node.Name}' and no prompt\n", 1, new Dictionary<string, string>());
            }

            // the value of an item that is not asked for is read when the item is processed: a bad one ends the run here, before the later prompts
            if (!required && node.Type!.Name is "integer" or "float" or "boolean" or "toggle" or "list" or "string")
                state.Values.Read(node);

            string done = state.Doc + EmbossRunResult.Join(state.Values.RangeWarnings);
            if (!defined && !required && node.Type!.Name == "infile" && !Flag(state, node, "nullok") && node.DefStr![AcdNode.DefDefault].Length == 0 && node.AttrValueStr("name", "").Length == 0)
                return new EmbossRunResult("", done + $"Error: Input file is required\nDied: {state.Program} terminated: Bad value for '-{node.Name}' and no prompt\n", 1, OpenedFiles(state));
            if (defined)
            {
                var asked = ReadInput(state, node, done);
                if (asked is not null)
                    return asked;
            }

            if (node.Type!.Name is "outfile" or "seqout" or "seqoutall" or "seqoutset" or "align" or "report" or "featout")
                Opened(state, node, parsed.Raw(node.Name));
        }

        return null;
    }

    /// <summary>An item of an input type given on the command line: the sequence is read (the first input names the outputs); <c>-sask</c> asks for begin, end and reverse.</summary>
    private static EmbossRunResult? ReadInput(State s, AcdNode node, string doc)
    {
        string type = node.Type!.Name;
        if (type is "sequence" or "seqall")
        {
            s.Values.ReadSequence(node);
            return Ask(s, node, doc);
        }

        if (type is "seqset" or "seqsetall")
        {
            s.Values.ReadSet(node);
            return null;
        }

        // acdInFileSave: the first input that saves a name keeps it (the sequence inputs, above, and these). A file input saves the name of its file; codon, features and the inputs of the data resources save the name of their object, which
        // the port does not read; the other types (matrix, datafile, lists of files, patterns ...) save nothing
        if (s.Parsed.SavedInputName is null && s.Parsed.Raw(node.Name) is { Length: > 0 } given)
        {
            if (type is "infile" or "discretestates" or "distances" or "frequencies" or "properties" or "tree" or "xml")
            {
                s.Parsed.SaveInput("", given);
            }
            else if (type is "assembly" or "codon" or "features" or "obo" or "refseq" or "resource" or "taxon" or "url" or "variation")
            {
                s.OtherInputs++;
                s.OtherName = node.Name + ":" + type;
            }
        }

        return null;
    }

    /// <summary><c>sask</c>: after the sequence is read the program asks for the begin, the end and (a nucleotide sequence) the reverse strand, with the replies <c>start</c>, <c>end</c> and <c>N</c>.</summary>
    private static EmbossRunResult? Ask(State s, AcdNode node, string doc)
    {
        string? given = s.Parsed.RawAssoc(node.Name, "sask");
        bool ask;
        if (given is not null)
        {
            ask = AcdFile.ToBool(given, out bool b) && b;
        }
        else
        {
            string def = AssocDefault(node, "sask") ?? "";
            ask = def.Length > 0 && AcdFile.ToBool(def, out bool b) && b;
        }

        if (!ask)
            return null;
        if (node.Type!.Name != "sequence")
            throw Unsupported("-sask of a sequence stream (row R15-12o2)");
        string prompt = null!;
        if (s.Parsed.RawAssoc(node.Name, "sbegin") is null)
            prompt = "     Begin at position [start]: ";
        else if (s.Parsed.RawAssoc(node.Name, "send") is null)
            prompt = "       End at position [end]: ";
        else if (s.Values.Calculated(node, "nucleic") == "Y")
            prompt = "        Reverse strand [N]: ";
        if (prompt is null)
            return null;
        return new EmbossRunResult("", doc + prompt + "Error: Unable to get reply from user - end of standard input\n", 1, new Dictionary<string, string>());
    }

    /// <summary>An output item that is processed opens its file (empty until the program writes): the files that exist when a later prompt ends the run.</summary>
    private static void Opened(State s, AcdNode node, string? given)
    {
        bool definedEmpty = given is { Length: 0 } && NullDefault(s, node);       // nullok and nulldefault given an empty value: the default name is made (acdDefinedEmpty)
        if (given is null && NullDefault(s, node) && node.DefStr![AcdNode.DefDefault].Length == 0)
            return;                                                  // nullok and nulldefault without a default attribute: left empty
        // the reply of the item: its default attribute, else the name made of the input and the extension (acdOutFilename), which a value defined empty always gets
        string name = definedEmpty ? OutputName(s, node) : given ?? ReplyDefault(s, node);
        if (CallsOutFilename(s, node))
            s.OutFiles++;
        string type = node.Type!.Name;
        bool sequences = type is "seqout" or "seqoutall" or "seqoutset";
        bool usa = sequences || type == "featout";
        if (usa)
        {
            var split = System.Text.RegularExpressions.Regex.Match(name, "^[A-Za-z0-9-]*::?(.*)$", System.Text.RegularExpressions.RegexOptions.CultureInvariant | System.Text.RegularExpressions.RegexOptions.Singleline);
            if (split.Success)
                name = split.Groups[1].Value;                        // ajSeqoutUsaProcess, ajFeattabOutOpen: "format::file"
            if (sequences && s.Parsed.RawAssoc(node.Name, "ossingle") is { } single && AcdFile.ToBool(single, out bool one) && one)
                return;                                              // ajSeqoutOpen: with -ossingle the files are opened when the sequences are written
        }

        if (usa)
        {
            if (name is "stdout" or "stderr" or "")
                return;
            name = EmbossOutPath.Combine(EmbossOutPath.FixDirectory(s.Parsed.RawAssoc(node.Name, sequences ? "osdirectory" : "ofdirectory")), name);
        }
        else
        {
            // ajFilenameReplacePathS: the directory of -odirectory / -rdirectory / -adirectory is put in front of a name without one, "stdout" included (it is a file of that name then)
            string qualifier = type switch { "report" => "rdirectory", "align" => "adirectory", _ => "odirectory" };
            string directory = EmbossOutPath.FixDirectory(s.Parsed.RawAssoc(node.Name, qualifier));
            if (directory.Length > 0 && name.Length > 0 && !name.Contains('/', StringComparison.Ordinal))
                name = directory + name;
            if (name is "stdout" or "stderr" or "")
                return;
        }

        if (name is "/dev/null" or "/dev/stdout" or "/dev/stderr")
            return;                                                  // the devices leave no file

        while (name.StartsWith("./", StringComparison.Ordinal))
            name = name[2..];
        if (!s.Opened.Contains(name))
            s.Opened.Add(name);
    }

    // acdSetOutfile, acdSetSeqout, ...: acdOutFilename makes the default name of every output item whether a value is given or not, except of a nullok and nulldefault item (unless it is given an empty value)
    private static bool CallsOutFilename(State s, AcdNode node) => !NullDefault(s, node) || s.Parsed.Raw(node.Name) is { Length: 0 };

    /// <summary>
    /// The reply of the output item <paramref name="item"/> that is not on the command line (the value the program gets): the default attribute of the ACD file of the run, else the name that <c>acdOutFilename</c> makes of the name and
    /// extension attributes and of the first input. Null = the files of the run hold no such output item, no input has been read, or the item is left empty (nullok and nulldefault).
    /// </summary>
    internal static string? OutputDefault(AcdFile acd, EmbossAcdArgs parsed, AcdValues values, string item)
    {
        var state = new State(parsed, acd.Program, null, null) { Values = values };
        foreach (var node in acd.List)
        {
            if (!node.IsQtype || node.Assoc || node.Type!.Name is not ("outfile" or "seqout" or "seqoutall" or "seqoutset" or "align" or "report" or "featout"))
                continue;
            if (node.Name == item)
            {
                string given = node.DefStr![AcdNode.DefDefault];
                if (NullDefault(state, node))
                {
                    if (parsed.Raw(item) is { Length: 0 })
                        return parsed.SavedInputName is null ? null : OutputName(state, node);
                    return given.Length > 0 ? values.Resolve(node, given) : null;
                }

                if (given.Length > 0)
                    return values.Resolve(node, given);
                return parsed.SavedInputName is null ? null : OutputName(state, node);
            }

            if (CallsOutFilename(state, node))
                state.OutFiles++;
        }

        return null;
    }

    private static Dictionary<string, string> OpenedFiles(State s) => s.Opened.Distinct().ToDictionary(n => n, _ => "");

    private static bool IsGeneral(AcdFile acd, AcdNode node) => acd.List.IndexOf(node) < acd.List.FindIndex(n => n.Level == AcdLevel.Appl);

    /// <summary><c>acdIsRequired</c>: the attributes <c>standard</c> / <c>additional</c> are resolved in place (<c>acdVarResolve</c>).</summary>
    private static bool Required(State s, AcdNode node, bool options)
    {
        var def = node.DefStr;
        if (def is null)
            return false;
        if (def[AcdNode.DefStandard].Length > 0)
        {
            def[AcdNode.DefStandard] = s.Values.Resolve(node, def[AcdNode.DefStandard]);
            if (!AcdFile.ToBool(def[AcdNode.DefStandard], out bool b))
                throw new EmbossAcdDieException([$"Error: File acd/{s.Program}.acd line {node.LineNum}: Bad standard flag {def[AcdNode.DefStandard]}\n"]);
            return b;
        }

        if (options && def[AcdNode.DefAdditional].Length > 0)
        {
            def[AcdNode.DefAdditional] = s.Values.Resolve(node, def[AcdNode.DefAdditional]);
            if (!AcdFile.ToBool(def[AcdNode.DefAdditional], out bool b))
                throw new EmbossAcdDieException([$"Error: File acd/{s.Program}.acd line {node.LineNum}: Bad additional flag {def[AcdNode.DefAdditional]}\n"]);
            return b;
        }

        return false;
    }

    // acdAttrToBool: a flag attribute of the item (an expression is resolved first)
    private static bool Flag(State s, AcdNode node, string attribute)
    {
        string v = node.AttrValueStr(attribute, "N");
        if (AcdValues.HasReference(v))
            v = s.Values.Resolve(node, v);
        return AcdFile.ToBool(v, out bool b) && b;
    }

    private static string TakeWarnings(State s)
    {
        string text = EmbossRunResult.Join(s.Values.Warnings);
        s.Values.Warnings.Clear();
        return text;
    }

    /// <summary><c>acdListPrompt</c> / <c>acdSelectPrompt</c>: the header and the menu that precede the prompt of a list item.</summary>
    private static string Menu(State s, AcdNode node)
    {
        string type = node.Type!.Name;
        if (type is not ("list" or "select"))
            return "";
        var sb = new StringBuilder();
        string header = node.AttrValueStr("header", "");
        if (header.Length > 0)
            sb.Append(header).Append('\n');
        string delim = node.AttrValueStr("delimiter", ";");
        string values = s.Values.Resolve(node, node.AttrValueStr("value", node.AttrValueStr("values", "")));
        sb.Append(TakeWarnings(s));
        if (values.Length == 0)
            throw Unsupported("the known values of a list (row R15-12o2)");
        string[] lines = Tokens(values, delim);
        if (type == "select")
        {
            int n = 0;
            foreach (string line in lines)
                sb.Append($"  {++n,5} : {line.Trim(' ', '\t', '\n', '\r')}\n");
            return sb.ToString();
        }

        string codeDelim = node.AttrValueStr("codedelimiter", ":");
        int margin = 8;
        var parts = new List<(string Code, string Desc)>();
        foreach (string line in lines)
        {
            string[] cd = line.Split(codeDelim[0], 2);
            string code = cd[0].Trim(' ', '\t', '\n', '\r');
            string desc = cd.Length > 1 ? cd[1].Trim(' ', '\t', '\n', '\r') : "";
            margin = Math.Max(margin, code.Length);
            parts.Add((code, desc));
        }

        foreach (var (code, desc) in parts)
            sb.Append("  ").Append(code.PadLeft(margin)).Append(" : ").Append(desc).Append('\n');
        return sb.ToString();
    }

    /// <summary><c>ajStrTokenNextFind</c>: the pieces between delimiter characters (an empty piece is skipped).</summary>
    private static string[] Tokens(string text, string delim) => text.Split(delim.ToCharArray(), StringSplitOptions.RemoveEmptyEntries);

    /// <summary><c>acdUserGet</c>: the message of the prompt.</summary>
    private static string Message(State s, AcdNode node, string std)
    {
        var def = node.DefStr!;
        string msg;
        if (def[AcdNode.DefCode].Length > 0)
            msg = s.Codes.TryGetValue(def[AcdNode.DefCode], out string? c) ? c : "";
        else if (def[AcdNode.DefPrompt].Length > 0)
            msg = def[AcdNode.DefPrompt];
        else if (def[AcdNode.DefInfo].Length > 0)
            msg = def[AcdNode.DefInfo];
        else if (std.Length > 0)
            msg = std;
        else if (def[AcdNode.DefHelp].Length > 0)
            msg = def[AcdNode.DefHelp];
        else if (s.Codes.TryGetValue("def" + node.Type!.Name, out string? coded))
            msg = $"-{node.Name} : {coded}";
        else
            msg = $"-{node.Name} : enter {node.Type.Name} value";
        return AcdValues.HasReference(msg) ? s.Values.Resolve(node, msg) : msg;
    }

    /// <summary><c>acdReplyInit*</c>: the default of the reply (the text in brackets).</summary>
    private static string ReplyDefault(State s, AcdNode node)
    {
        string d = node.DefStr![AcdNode.DefDefault];
        if (d.Length > 0)
            return AcdValues.HasReference(d) ? s.Values.Resolve(node, d) : d;

        switch (node.Type!.Name)
        {
            case "integer":
                return "0";
            case "float":
                return "0.0";
            case "boolean" or "toggle":
                return "N";
            case "string" or "list" or "range" or "pattern" or "sequence" or "seqall" or "seqset" or "seqsetall" or "infile" or "features":
                return "";
            case "outfile" or "seqout" or "seqoutall" or "seqoutset" or "align" or "report" or "featout":
                return OutputName(s, node);
            case "directory":
                return NullDefault(s, node) ? "" : ".";
            case "codon":
                return s.Values.Resolve(node, node.AttrValueStr("name", ""));
            case "graph" or "xygraph":
                return NullDefault(s, node) ? "" : s.Parsed.NamedValue("GRAPHICS") ?? "x11";
            default:
                throw Unsupported($"the default of the reply of an item of type '{node.Type.Name}' (row R15-12o2)");
        }
    }

    /// <summary><c>acdOutFilename</c>: the default name of an output item (the name of the item, the name saved from the input, <c>outfile</c>, then the extension).</summary>
    private static string OutputName(State s, AcdNode node)
    {
        // acdOutFilename: the first output of a run with -stdout is the standard output, whatever its name and extension
        if (s.OutFiles == 0 && s.Parsed.Bool("stdout", false) && CallsOutFilename(s, node))
            return "stdout";
        if (s.OtherInputs > 0)
            throw Unsupported($"the default name of an output that follows an input whose object names it ({s.OtherName}; row R15-12o2)");
        string name, ext;
        string type = node.Type!.Name;
        if (type == "outfile")
        {
            name = node.AttrValueStr("name", "");
            ext = node.AttrValueStr("extension", "");
        }
        else if (type == "report" || type == "align")
        {
            string p = type == "report" ? "r" : "a";
            name = Assoc(s, node, p + "name") ?? "";
            ext = Assoc(s, node, p + "extension") ?? "";
        }
        else if (type == "featout")
        {
            name = Assoc(s, node, "ofname") ?? node.AttrValueStr("name", "");
            ext = Assoc(s, node, "offormat") ?? node.AttrValueStr("extension", "");
            if (ext.Length == 0)
                ext = "gff";
        }
        else
        {
            name = Assoc(s, node, "osname") ?? node.AttrValueStr("name", "");
            ext = Assoc(s, node, "osextension") ?? node.AttrValueStr("extension", "");
            if (ext.Length == 0)
                ext = Assoc(s, node, "osformat") ?? "";
            if (ext.Length == 0)
                ext = "fasta";
        }

        if (!CallsOutFilename(s, node))
            return "";
        if (name.Length > 0)
            name = EmbossOutPath.FmtWord(name);                      // ajStrFmtWord: blanks become underscores, a leading "...:" is cut
        else if (s.Parsed.SavedInputName is not null)
            name = EmbossOutPath.DefaultBaseName(s.Parsed.SavedInputName, s.Parsed.SavedInputSpec ?? "");
        else
            name = "outfile";
        if (s.OutFiles == 0 && ext.Length == 0)
            ext = s.Program;
        if (ext.Length == 0)
            ext = "out" + (s.OutFiles + 1);
        return name + "." + ext;
    }

    private static bool NullDefault(State s, AcdNode node) => Flag(s, node, "nullok") && Flag(s, node, "nulldefault");

    // acdGetValueAssoc: the value of an associated qualifier on the command line, else its default
    private static string? Assoc(State s, AcdNode node, string token) => s.Parsed.RawAssoc(node.Name, token) ?? AssocDefault(node, token);

    private static string? AssocDefault(AcdNode node, string token)
    {
        for (var pa = node.AssocQuals; pa is not null && pa.Assoc; pa = pa.Next)
        {
            if (pa.Token == token)
                return pa.DefStr![AcdNode.DefDefault].Length > 0 ? pa.DefStr[AcdNode.DefDefault] : null;
        }

        return null;
    }

    /// <summary>The standard prompt of the type (<c>acdPrompt*</c>; the counter of the function decides "Second", "Third", ...); the functions are called for every item, whether it is prompted or not.</summary>
    private static string StdPrompt(State s, AcdNode node)
    {
        string type = node.Type!.Name;
        string function = type switch
        {
            "sequence" or "seqall" or "seqset" or "seqsetall" => "Seq",
            "seqout" or "seqoutall" or "seqoutset" => "Seqout",
            "infile" => "Infile",
            "outfile" => "Outfile",
            "align" => "Align",
            "report" => "Report",
            "featout" => "Featout",
            "features" => "Features",
            "graph" or "xygraph" => "Graph",
            "codon" => "Codon",
            "directory" => "Directory",
            _ => "",
        };
        if (function.Length == 0)
            return "";
        var def = node.DefStr!;
        string known = s.KnownType(node) ?? "";
        bool hasKnown = s.KnownType(node) is not null;
        int count = s.Next(function);
        string result;
        switch (function)
        {
            case "Seq":
                result = SeqPrompt(node, type, known, hasKnown, count, def, false);
                break;
            case "Seqout":
                result = SeqPrompt(node, type, known, hasKnown, count, def, true);
                break;
            default:
                result = Standard(function, known, hasKnown, count, def);
                break;
        }

        // " (optional)": nullok is defined and there is no default. acdReplyInit has stored the computed reply as the default before the prompt is made, so an output or codon item has "no default" only when that reply is empty
        bool noReply = function switch
        {
            "Outfile" or "Seqout" or "Align" or "Report" or "Featout" or "Directory" or "Graph" => NullDefault(s, node),
            "Codon" => s.Values.Resolve(node, node.AttrValueStr("name", "")).Length == 0,
            _ => true,
        };
        if (def[AcdNode.DefDefault].Length == 0 && (node.AttrValue("nullok") ?? "").Length > 0 && noReply)
            result += " (optional)";
        return result;
    }

    private static string SeqPrompt(AcdNode node, string type, string known, bool hasKnown, int count, string[] def, bool output)
    {
        var (kind, gaps) = SeqTypeSummary(node.AttrValue("type") ?? "");
        bool aligned = false;
        if (type.StartsWith(output ? "seqoutset" : "seqset", StringComparison.Ordinal))
        {
            string a = node.AttrValueStr("aligned", "");
            if (a.Length > 0)
                aligned = AcdFile.ToBool(a, out bool b) && b;
        }

        var alt = new StringBuilder();
        if (known.Length > 0)
            alt.Append(known).Append(' ');
        if (kind.Length > 0)
            alt.Append(kind).Append(' ');
        alt.Append(output ? "output sequence" : "sequence");
        string s = alt.ToString();
        if (type is "seqset" or "seqoutset")
        {
            s += " set";
            if (aligned)
                s = "(aligned) " + s;
        }
        else if (type == "seqsetall")
        {
            s += " set(s)";
            if (aligned)
                s = "(aligned) " + s;
        }
        else if (type is "seqall" or "seqoutall")
        {
            s += "(s)";
            if (gaps)
                s = "(gapped) " + s;
        }
        else if (gaps)
        {
            s = "(gapped) " + s;
        }

        if (hasKnown)
            return def[AcdNode.DefPrompt].Length > 0 ? "" : s;
        return Alt(def, count, output ? s : "Input " + s, s);
    }

    private static string Ordinal(int count, string text) => count switch
    {
        2 => "Second " + text,
        3 => "Third " + text,
        _ => throw Unsupported("the fourth and later prompt of one kind prints the address of a counter (%d of a pointer in acdPromptStandard): not a defined text"),
    };

    private static string Alt(string[] def, int count, string first, string alt)
    {
        if (def[AcdNode.DefPrompt].Length > 0)
            return "";
        return count == 1 ? first : Ordinal(count, alt);
    }

    private static string Standard(string function, string known, bool hasKnown, int count, string[] def)
    {
        (string plain, string suffixCheck, string appendIfMissing, string appendIfPresent) = function switch
        {
            "Infile" => ("input file", " file", " file", ""),
            "Outfile" => ("output file", " output", " output file", " file"),
            "Align" => ("output alignment", " output", " output alignment", " alignment"),
            "Report" => ("output report", " output", " output report", " report"),
            "Featout" => ("features output", " features", " output", " output"),
            "Features" => ("input feature table", " feature table", " feature table", ""),
            "Graph" => ("graph type", " graph", " graph", ""),
            "Codon" => ("Codon usage file", " file", " file", ""),
            "Directory" => ("Directory of input files", " directory", " directory", ""),
            _ => throw Unsupported("the standard prompt of '" + function + "'"),
        };
        if (hasKnown)
        {
            string text = known;
            if (function is "Outfile" or "Align" or "Report")
                text += known.EndsWith(suffixCheck, StringComparison.Ordinal) ? appendIfPresent : appendIfMissing;
            else if (function == "Featout")
                text += (known.EndsWith(suffixCheck, StringComparison.Ordinal) ? " features" : "") + " output";
            else if (!known.EndsWith(suffixCheck, StringComparison.Ordinal))
                text += appendIfMissing;
            return def[AcdNode.DefPrompt].Length > 0 ? "" : text;
        }

        if (def[AcdNode.DefPrompt].Length > 0)
            return "";
        string withCount = count switch
        {
            1 => EmbossAcdHelp.Title(plain),
            2 or 3 => Ordinal(count, plain),
            _ => throw Unsupported("the fourth and later prompt of one kind prints the address of a counter (%d of a pointer in acdPromptStandard): not a defined text"),
        };
        if (function == "Features")
            withCount = withCount.Length > 0 ? withCount : plain;
        return withCount;
    }

    private static (string Kind, bool Gaps) SeqTypeSummary(string type) => EmbossAcdHelp.SeqTypeInfo(type);
}
