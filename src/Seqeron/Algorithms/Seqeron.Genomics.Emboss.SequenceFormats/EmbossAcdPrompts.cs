// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of the EMBOSS 6.6.0 AJAX / NUCLEUS libraries (library source files carry the GNU Lesser General Public License, version 2.1 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU Lesser General Public License, version 2.1 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Text;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Emboss.SequenceFormats;

/// <summary>
/// The prompts of the ACD library (B09 WP112u, F479; <c>acdIsRequired</c>, <c>acdUserGet</c>, <c>acdPrompt*</c>, <c>acdReplyInit*</c>, <c>acdOutFilename</c> of <c>ajacd.c</c>): an item that is required (not on the command line,
/// <c>standard</c> true or, with <c>-options</c>, <c>additional</c> true) is asked for with the message of its code, prompt, information, standard prompt or help (<c>"%S [%S]: "</c> with the default of the reply) and answered
/// from the standard input (the setting of the items: <c>EmbossAcdPrompts.Items.cs</c>). The prose of the messages is the text of the ACD file of the run and of <c>acd/codes.english</c>, <c>acd/knowntypes.standard</c> (owner decision O-15).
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
        public int OutFiles;
        private readonly List<string> _opened = [];
        public AcdValues Values { get; set; } = null!;

        public EmbossAcdArgs Parsed => parsed;
        public string Program => program;

        // the pass of acdSetAll (EmbossAcdPrompts.Items.cs)
        public IReadOnlyDictionary<string, string> Files = null!;
        public SetAllSettings Settings = null!;
        public readonly List<(string Item, string? Assoc, int PNum, string Value)> Replies = [];
        public readonly StringBuilder Text = new();
        public readonly List<string> Repeat = [];
        public string Stdin = "";
        public int StdinPos;
        public int? SequenceStdin;                           // where a sequence that was read from the standard input starts
        public bool StdinInUse;
        public int Tries = 2;
        public bool FirstInput = true;
        public bool CrashAtExit;
        public readonly List<bool> Frequencies = [];
        public string? TypedDefault;                          // the text the command line gave to the item that is set
        public string LastOutputName = "";                    // acdOutFullFName
        public bool SequenceTypeSaved, FeatureTypeSaved;      // acdInTypeSeqName, acdInTypeFeatName are set: an input has been met (its type, perhaps empty, is the type of the outputs that have none)
        private int _rangeWarnings;

        // acdUserSavereply: the lines "-item reply"; a second reply of the same item replaces the first
        private readonly StringBuilder _inputs = new();
        private string _inputName = "";
        private int _inputLength;

        public Dictionary<string, string> Codes => codes ?? throw Unsupported("the coded texts are third-party prose of the file acd/codes.english, which the files of the run must hold (owner decision O-15)");

        public IReadOnlyList<string> SavedInputs => _inputs.Length == 0 ? [] : _inputs.ToString().Split('\n');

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

        /// <summary>A line of the library (<c>ajErr</c>, <c>ajWarn</c>, <c>ajDie</c>: printed while its flag is on); <paramref name="repeated"/>: the program prints it again when it reads the item.</summary>
        public void Say(string message, bool repeated)
        {
            if (!Settings.Flags.Filter([message]).Any())
                return;
            Text.Append(message).Append('\n');
            if (repeated)
                Repeat.Add(message);
        }

        /// <summary>Prints the warnings that have been made: of the values of the command line, of the expressions and of the limits.</summary>
        public void Flush()
        {
            foreach (string warning in Parsed.AcdMessages)
                Say(warning, true);
            Parsed.AcdMessages.Clear();
            foreach (string warning in Values.Warnings)
                Say(warning, true);
            Values.Warnings.Clear();
            for (; _rangeWarnings < Values.RangeWarnings.Count; _rangeWarnings++)
                Say(Values.RangeWarnings[_rangeWarnings], true);
        }

        /// <summary><c>ajUserGet</c>: one line of the standard input without its ends of line and the white space around it.</summary>
        public string ReadReply()
        {
            if (StdinInUse)
            {
                Text.Append("(Standard input in use: using default)\n");
                return "";
            }

            if (StdinPos >= Stdin.Length)
                throw new EmbossAcdDieException(["Error: Unable to get reply from user - end of standard input"]);       // ajUserGet: ajExitBad
            int end = Stdin.IndexOf('\n', StdinPos);
            string line = end < 0 ? Stdin[StdinPos..] : Stdin[StdinPos..end];
            StdinPos = end < 0 ? Stdin.Length : end + 1;
            return line.Trim(' ', '\t', '\n', '\v', '\f', '\r');
        }

        public void SaveReply(string name, string reply)
        {
            if (_inputName == name)
            {
                _inputs.Length = _inputLength;
            }
            else
            {
                _inputName = name;
                _inputLength = _inputs.Length;
            }

            if (reply.Length == 0)
                return;
            if (_inputLength > 0)
                _inputs.Append('\n');
            _inputs.Append('-').Append(name).Append(' ');
            bool word = !reply.Any(char.IsWhiteSpace) && reply.IndexOfAny(['*', '?', '[', ']', '{', '}', '|', '!', '&', '^']) < 0;
            _inputs.Append(word ? reply : "\"" + reply + "\"");
        }

        public void Reply(AcdNode node, string value)
        {
            Parsed.SetReply(node.Name, value);
            Parsed.NoteTyped(node.Name);
            Replies.Add((node.Name, null, 0, value));
        }

        public void ReplyAssociated(AcdNode node, string qualifier, string value)
        {
            Parsed.SetReply(node.Name, qualifier, node.PNum, value);
            Replies.Add((node.Name, qualifier, node.PNum, value));
        }

        /// <summary>An attribute of the item, its references resolved (<c>acdAttrResolve</c>); empty = not set.</summary>
        public string Attribute(AcdNode node, string name)
        {
            string value = node.AttrValueStr(name, "");
            return AcdValues.HasReference(value) ? Values.Resolve(node, value) : value;
        }

        public bool BoolAttribute(AcdNode node, string name, bool fallback)
            => AcdFile.ToBool(Attribute(node, name), out bool value) ? value : fallback;

        public void Open(string path)
        {
            if (path.StartsWith('/'))
                return;                                                  // the devices leave no file
            path = EmbossOutPath.Listed(path);
            if (path.Length > 0 && !_opened.Contains(path))
                _opened.Add(path);
        }

        public Dictionary<string, string> OpenedFiles() => _opened.ToDictionary(n => n, _ => "");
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
                throw s.Values.ItemError(node, $"Bad standard flag {def[AcdNode.DefStandard]}\n");
            return b;
        }

        if (options && def[AcdNode.DefAdditional].Length > 0)
        {
            def[AcdNode.DefAdditional] = s.Values.Resolve(node, def[AcdNode.DefAdditional]);
            if (!AcdFile.ToBool(def[AcdNode.DefAdditional], out bool b))
                throw s.Values.ItemError(node, $"Bad additional flag {def[AcdNode.DefAdditional]}\n");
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

    // the warnings of the expressions that are resolved while a prompt is made; the program prints them again when it reads the item
    private static string TakeWarnings(State s)
    {
        string[] printed = [.. s.Settings.Flags.Filter(s.Values.Warnings)];
        s.Repeat.AddRange(printed);
        s.Values.Warnings.Clear();
        return EmbossRunResult.Join(printed);
    }

    /// <summary><c>acdListPrompt</c> / <c>acdSelectPrompt</c>: the header and the menu that precede the prompt of a list item.</summary>
    private static string Menu(State s, AcdNode node)
    {
        string type = node.Type!.Name;
        if (type is not ("list" or "selection"))
            return "";
        var sb = new StringBuilder();
        string header = node.AttrValueStr("header", "");
        if (header.Length > 0)
            sb.Append(header).Append('\n');
        string delim = node.AttrValueStr("delimiter", ";");
        string values = type == "list" ? s.Values.ListValues(node) : s.Values.ListValues(node, "selection");
        sb.Append(TakeWarnings(s));
        string[] lines = Tokens(values, delim);
        if (type == "selection")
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
        else if (std.Contains(CounterAddress, StringComparison.Ordinal))
            throw Unsupported("the fourth and later prompt of one kind prints the address of a counter (%d of a pointer in acdPromptStandard): not a defined text");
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
            case "string" or "list" or "range" or "pattern" or "regexp" or "sequence" or "seqall" or "seqset" or "seqsetall" or "infile" or "features":
                return "";
            case "outfile" or "seqout" or "seqoutall" or "seqoutset" or "align" or "report" or "featout":
                return OutputName(s, node);
            case var output when OutTypes.ContainsKey(output):
                return OutputName(s, node);
            case "selection" or "filelist":
            case "assembly" or "obo" or "refseq" or "resource" or "taxon" or "url" or "variation" or "text" or "xml" or "tree" or "distances" or "frequencies" or "discretestates" or "properties":
                return "";
            case "dirlist" or "outdir":
                return ".";
            case "datafile":
                return DataFileDefault(s, node);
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

    // acdDataFilename: the name attribute, else the program (nothing for a nullok item); its extension is replaced by the extension attribute, else (not nullok) by "dat"
    private static string DataFileDefault(State s, AcdNode node)
    {
        string name = s.Attribute(node, "name"), extension = s.Attribute(node, "extension");
        bool nullok = Flag(s, node, "nullok");
        if (name.Length == 0 && !nullok)
            name = s.Program;
        if (extension.Length == 0)
        {
            if (nullok)
                return name;
            extension = "dat";
        }

        int dot = name.LastIndexOf('.');                             // ajFilenameReplaceExtS: the last point behind the last directory
        if (dot > name.LastIndexOf('/'))
            name = name[..dot];
        return name + "." + extension;
    }

    /// <summary><c>acdOutFilename</c>: the default name of an output item (the name of the item, the name saved from the input, <c>outfile</c>, then the extension).</summary>
    private static string OutputName(State s, AcdNode node)
    {
        // acdOutFilename: the first output of a run with -stdout is the standard output, whatever its name and extension
        if (s.OutFiles == 0 && (s.Parsed.Bool("stdout", false) || s.Parsed.Bool("filter", false)) && CallsOutFilename(s, node))
            return "stdout";
        string name, ext;
        string type = node.Type!.Name;
        if (type == "outfile")
        {
            name = s.Attribute(node, "name");
            ext = s.Attribute(node, "extension");
        }
        else if (type == "report" || type == "align")
        {
            string p = type == "report" ? "r" : "a";
            name = Assoc(s, node, p + "name") ?? "";
            ext = Assoc(s, node, p + "extension") ?? "";
        }
        else if (type == "featout")
        {
            name = Assoc(s, node, "ofname") ?? s.Attribute(node, "name");
            ext = Assoc(s, node, "offormat") ?? s.Attribute(node, "extension");
            if (ext.Length == 0)
                ext = "gff";
        }
        else if (OutTypes.TryGetValue(type, out var output))
        {
            name = s.Attribute(node, "name");
            ext = s.Attribute(node, "extension");
            if (ext.Length == 0)
                ext = Assoc(s, node, "oformat") ?? output.Format;           // the default format of the output type
        }
        else
        {
            name = Assoc(s, node, "osname") ?? s.Attribute(node, "name");
            ext = Assoc(s, node, "osextension") ?? s.Attribute(node, "extension");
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
    private static string? Assoc(State s, AcdNode node, string token)
    {
        if (s.Parsed.RawAssoc(node.Name, token) is { } given)
            return given;
        return AssocDefault(node, token) is { } text && AcdValues.HasReference(text) ? s.Values.Resolve(node, text) : AssocDefault(node, token);
    }

    private static string? AssocDefault(AcdNode node, string token)
    {
        for (var pa = node.AssocQuals; pa is not null && pa.Assoc; pa = pa.Next)
        {
            if (pa.Token == token)
                return pa.DefStr![AcdNode.DefDefault].Length > 0 ? pa.DefStr[AcdNode.DefDefault] : null;
        }

        return null;
    }

    // acdOuttype: the default format and the standard prompt (the words after a known type, the words without one) of the types that acdSetOutType sets
    internal static readonly Dictionary<string, (string Format, string Known, string Plain)> OutTypes = new(StringComparer.Ordinal)
    {
        ["outassembly"] = ("bam", " output file", "assembly output file"),
        ["outcodon"] = ("cut", " output file", "codon usage output file"),
        ["outcpdb"] = ("cpdb", " output file", "clean PDB output file"),
        ["outdata"] = ("text", " output file", "output data file"),
        ["outdiscrete"] = ("phylip", " output discrete data file", "discrete data output file"),
        ["outdistance"] = ("phylip", " distance data output file", "output distance data file"),
        ["outfreq"] = ("phylip", " frequency data output file", "frequency data output file"),
        ["outmatrix"] = ("emboss", " matrix output file", "matrix output file"),
        ["outmatrixf"] = ("emboss", " matrix output file", "matrix output file"),
        ["outobo"] = ("obo", " obo output file", "obo output file"),
        ["outproperties"] = ("phylip", " properties data output file", "properties data output file"),
        ["outrefseq"] = ("embl", " output file", "reference sequence output file"),
        ["outresource"] = ("drcat", " data resource output file", "data resource output file"),
        ["outscop"] = ("scop", " scop output file", "scop output file"),
        ["outtaxon"] = ("tax", " taxon output file", "taxon output file"),
        ["outtext"] = ("text", " text output file", "text output file"),
        ["outtree"] = ("phylip", " tree output file", "tree output file"),
        ["outurl"] = ("url", " URL output file", "URL output file"),
        ["outvariation"] = ("vcf", " variation output file", "variation output file"),
        ["outxml"] = ("xml", " output file", "xml output file"),
    };

    // acdOuttype: the output formats the validator of every type knows (compared without case); a validator of the library (Listed) reports an unknown
    // format before the program ends, the others say nothing
    internal static readonly Dictionary<string, (string[] Formats, bool Listed)> OutFormats = new(StringComparer.Ordinal)
    {
        ["outassembly"] = (["bam", "list", "maf", "sam"], true),                               // ajAssemoutformatFind
        ["outcodon"] = (["emboss", "cut", "gcg", "cutg", "cutgaa", "spsum", "cherry", "transterm", "codehop", "staden", "numstaden"], false),
        ["outcpdb"] = (["cpdb"], false),
        ["outdata"] = (["text"], false),
        ["outdiscrete"] = (["phylip"], false),
        ["outdistance"] = (["phylip"], false),
        ["outfreq"] = (["phylip"], false),
        ["outmatrix"] = (["emboss"], false),
        ["outmatrixf"] = (["emboss"], false),
        ["outobo"] = (["obo", "brief", "list", "html", "xml", "json", "excel"], true),          // ajObooutformatFind
        ["outproperties"] = (["phylip"], false),
        ["outrefseq"] = (["embl", "list"], true),                                              // ajRefseqoutformatFind
        ["outresource"] = (["drcat", "basic", "wsbasic", "list", "webpage"], true),            // ajResourceoutformatFind
        ["outscop"] = (["scop"], false),
        ["outtaxon"] = (["ncbi", "ebi", "tax", "excel"], true),                                // ajTaxoutformatFind
        ["outtext"] = (["text", "html", "xml", "json", "list"], true),                         // ajTextoutformatFind
        ["outtree"] = (["phylip", "newick"], false),
        ["outurl"] = (["url", "html"], true),                                                  // ajUrloutformatFind
        ["outvariation"] = (["bcf", "vcf40", "vcf", "vcf41"], true),                           // ajVaroutformatFind
        ["outxml"] = (["xml", "xmlpretty"], true),                                             // ajXmloutformatFind
    };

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
            "dirlist" => "Dirlist",
            "filelist" => "Filelist",
            "tree" => "Tree",
            "outdir" => "Outdir",
            "discretestates" or "distances" or "frequencies" or "properties" => "Infile",       // acdSetDiscretestates ...: the prompt of an input file
            "outmatrixf" => "outmatrix",                                                       // one function, one counter
            // the prompt of the table of the output types (acdSetDatafile, acdSetMatrix, acdSetPattern, acdSetRegexp and the other input types make none)
            _ => OutTypes.ContainsKey(type) ? type : "",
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
            "Dirlist" or "Outdir" => false,                                                     // the reply is "."
            "Tree" => !(s.Settings.Filter && s.FirstInput),
            _ => !OutTypes.ContainsKey(function) || NullDefault(s, node),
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
        _ => CounterAddress,
    };

    // the fourth and later prompt of one kind prints the address of a counter (%d of a pointer in acdPromptStandard); the text is refused where it is printed (Message)
    private const string CounterAddress = "\u0001";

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
            "Dirlist" => ("Directories with files", " directories", " directories", ""),
            "Filelist" => ("Comma-separated file list", " file list", " file list", ""),
            "Tree" => ("tree file", " file", " file", ""),
            "Outdir" => ("output directory", " file", " file output directory", " output directory"),
            "Infile" => ("input file", " file", " file", ""),
            "Outfile" => ("output file", " output", " output file", " file"),
            "Align" => ("output alignment", " output", " output alignment", " alignment"),
            "Report" => ("output report", " output", " output report", " report"),
            "Featout" => ("features output", " features", " output", " output"),
            "Features" => ("input feature table", " feature table", " feature table", ""),
            "Graph" => ("graph type", " graph", " graph", ""),
            "Codon" => ("Codon usage file", " file", " file", ""),
            "Directory" => ("Directory of input files", " directory", " directory", ""),
            _ when OutTypes.TryGetValue(function, out var output) => (output.Plain, "", output.Known, output.Known),
            _ => throw Unsupported("the standard prompt of '" + function + "'"),
        };
        if (hasKnown)
        {
            string text = known;
            if (function is "Outfile" or "Align" or "Report" or "Outdir" || OutTypes.ContainsKey(function))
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
            1 when function == "Tree" => "Input tree file",                                     // acdPromptStandardAlt: the first prompt has words of its own
            1 => EmbossAcdHelp.Title(plain),
            2 or 3 => Ordinal(count, plain),
            _ => CounterAddress,
        };
        if (function == "Features")
            withCount = withCount.Length > 0 ? withCount : plain;
        return withCount;
    }

    private static (string Kind, bool Gaps) SeqTypeSummary(string type) => EmbossAcdHelp.SeqTypeInfo(type);
}
