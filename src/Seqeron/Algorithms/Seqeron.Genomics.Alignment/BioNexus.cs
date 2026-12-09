using System.Globalization;
using System.Numerics;
using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>One command line of a NEXUS block (<c>Bio.Nexus.Nexus.Commandline</c>): the lower-case command and its options (a trimmed string for the commands Biopython keeps as text, otherwise the <c>key=value</c> / bare-token dictionary).</summary>
/// <param name="Command">The command, lower case.</param>
/// <param name="Text">The option text of a text command (null for a dictionary command).</param>
/// <param name="Options">The options of a dictionary command (null for a text command); a bare token has a null value.</param>
public sealed record NexusCommandLine(string Command, string? Text, IReadOnlyList<KeyValuePair<string, string?>>? Options);

/// <summary>A NEXUS block that Biopython 1.88 reads as a list of command lines (<c>Bio.Nexus.Nexus.Block</c>); the title of a block outside <see cref="BioNexus.KnownBlocks"/> is kept with its raw lines.</summary>
/// <param name="Title">The lower-case block title.</param>
/// <param name="CommandLines">The parsed command lines (known blocks).</param>
/// <param name="RawLines">The lines (unknown blocks).</param>
public sealed record NexusBlock(string Title, IReadOnlyList<NexusCommandLine> CommandLines, IReadOnlyList<string>? RawLines);

/// <summary>
/// <c>Bio.Nexus.Nexus.Nexus</c> of Biopython 1.88 (B09 WP106, F398): the NEXUS reader and the matrix writer. The text goes through <c>cnexus.scanfile</c> (comments, quotes, <c>;</c>), is cut into command lines and blocks, and every command of the <c>data</c> /
/// <c>characters</c> / <c>taxa</c> / <c>sets</c> / <c>trees</c> / <c>codons</c> blocks is handled as <c>Nexus._&lt;command&gt;</c> does: dimensions, format (datatype, symbols, missing, gap, matchchar, interleave, equate, labels), matrix (interleaved, matchchar,
/// parenthesised ambiguity codes, <c>standard</c> multistate / uncertain codings), charlabels, charstatelabels, taxset, charset, taxpartition, charpartition, codonposset, translate and tree. Every refusal is the exception Python raises with its message
/// (<see cref="NexusException"/> for <c>NexusError</c>, <see cref="ArgumentException"/> for <c>ValueError</c>, <see cref="PythonTypeErrorException"/>, <see cref="IndexOutOfRangeException"/>, <see cref="KeyNotFoundException"/>, <see cref="PythonStopIterationException"/>).
/// The matrix writer (<see cref="AddSequence"/>, <see cref="WriteNexusData"/>) is the one <c>Bio.AlignIO.NexusIO</c> and <c>Bio.Align.nexus</c> use. The analysis helpers of the original class are in <c>BioNexus.Analysis.cs</c> (WP108, F401: <c>combine</c>, <c>constant</c>, <c>cstatus</c>, <c>weighted_stepmatrix</c>, <c>crop_matrix</c>, <c>bootstrap</c>, the PHYLIP / FASTA exports, <see cref="NexusStepMatrix"/>), the commands named like an internal helper in <c>BioNexus.Helpers.cs</c>; a text for which the reference never returns raises <see cref="PythonNonTerminationException"/>.
/// </summary>
public sealed partial class BioNexus
{
    /// <summary>The block titles that are parsed (<c>KNOWN_NEXUS_BLOCKS</c>).</summary>
    public static readonly IReadOnlyList<string> KnownBlocks = ["trees", "data", "characters", "taxa", "sets", "codons"];

    private static readonly string[] SpecialCommands =
    [
        "charstatelabels", "charlabels", "taxlabels", "taxset", "charset", "charpartition", "taxpartition", "matrix", "tree", "utree", "translate", "codonposset", "title",
    ];

    private const string CharSet = "chars";
    private const string TaxSet = "taxa";
    private const string DefaultNexus = "#NEXUS\nbegin data; dimensions ntax=0 nchar=0; format datatype=dna; end; ";

    private List<string> _unalteredTaxLabels = [];
    private List<string> _taxLabels = [];
    private PyDict<long, string?>? _charLabels;
    private PyDict<long, List<string?>>? _stateLabels;
    private PyDict<string, object>? _matrix; // the rows: string or NexusStandardData
    private List<NexusBlock> _unknownBlocks = [];
    private PyDict<string, List<string>> _taxSets = new();
    private PyDict<string, List<long>> _charSets = new();
    private PyDict<string, PyDict<string, List<long>>> _charPartitions = new();
    private PyDict<string, PyDict<string, List<string>>> _taxPartitions = new();
    private List<NexusTree> _trees = [];
    private PyDict<long, string?>? _translate;
    private List<NexusBlock> _structured = [];
    private PyDict<string, string?> _set = new();
    private PyDict<string, string?> _options = new();
    private PyDict<string, string?>? _eliminate;
    private PyDict<string, string> _ambiguousValues = new();
    private bool _hasAmbiguousValues;
    private string _unambiguousLetters = "";
    private string _validCharacters = "";
    private Dictionary<string, string>? _revAmbiguousValues;

    /// <summary>Reads NEXUS text (or the default empty data block without text) as <c>Nexus.Nexus(input)</c>.</summary>
    /// <param name="input">The NEXUS text; null or empty reads the default.</param>
    /// <param name="fromHandle">The text comes from a file handle (<see cref="Filename"/> is <c>Unknown_nexus_file</c>), not from a string (<c>input_string</c>).</param>
    public BioNexus(string? input = null, bool fromHandle = false)
    {
        _options["gapmode"] = "missing";
        Read(string.IsNullOrEmpty(input) ? DefaultNexus : input, fromHandle);
    }

    /// <summary><c>nexus.ntax</c>.</summary>
    public BigInteger Ntax { get; private set; }

    /// <summary><c>nexus.nchar</c>.</summary>
    public BigInteger Nchar { get; private set; }

    /// <summary><c>nexus.unaltered_taxlabels</c>: the taxon names as written.</summary>
    public IReadOnlyList<string> UnalteredTaxLabels => _unalteredTaxLabels;

    /// <summary><c>nexus.taxlabels</c>: the unique taxon names.</summary>
    public IReadOnlyList<string> TaxLabels => _taxLabels;

    /// <summary><c>nexus.charlabels</c> (null for <c>None</c>): character index (0-based) to label (null for <c>None</c>).</summary>
    public IReadOnlyList<KeyValuePair<long, string?>>? GetCharLabels() => _charLabels?.Items.ToList();

    /// <summary><c>nexus.statelabels</c> (null for <c>None</c>): character index to the state labels.</summary>
    public IReadOnlyList<KeyValuePair<long, IReadOnlyList<string?>>>? GetStateLabels() => _stateLabels?.Items.Select(kv => new KeyValuePair<long, IReadOnlyList<string?>>(kv.Key, kv.Value)).ToList();

    /// <summary><c>nexus.datatype</c>.</summary>
    public string DataType { get; private set; } = "dna";

    /// <summary><c>nexus.respectcase</c>.</summary>
    public bool RespectCase { get; private set; }

    /// <summary><c>nexus.missing</c>.</summary>
    public string Missing { get; private set; } = "?";

    /// <summary><c>nexus.gap</c>.</summary>
    public string Gap { get; private set; } = "-";

    /// <summary><c>nexus.symbols</c>: a string, a list of strings (<c>List&lt;string&gt;</c>) or null.</summary>
    public object? Symbols { get; private set; }

    /// <summary><c>nexus.equate</c>.</summary>
    public string? Equate { get; private set; }

    /// <summary><c>nexus.matchchar</c>.</summary>
    public string? MatchChar { get; private set; }

    /// <summary><c>nexus.labels</c>.</summary>
    public string? Labels { get; private set; }

    /// <summary><c>nexus.transpose</c> (never set by the reader).</summary>
    public bool Transpose { get; }

    /// <summary><c>nexus.interleave</c>.</summary>
    public bool Interleave { get; private set; }

    /// <summary><c>nexus.tokens</c>.</summary>
    public bool Tokens { get; private set; }

    /// <summary><c>nexus.eliminate</c>: the options of the command (null for <c>None</c>).</summary>
    public IReadOnlyList<KeyValuePair<string, string?>>? GetEliminate() => _eliminate?.Items.ToList();

    /// <summary><c>nexus.matrix</c> (null for <c>None</c>): taxon to <c>str(sequence)</c>, in the order of the first block.</summary>
    public IReadOnlyList<KeyValuePair<string, string>>? GetMatrix() => _matrix?.Items.Select(kv => new KeyValuePair<string, string>(kv.Key, kv.Value.ToString()!)).ToList();

    /// <summary><c>nexus.unknown_blocks</c>.</summary>
    public IReadOnlyList<NexusBlock> UnknownBlocks => _unknownBlocks;

    /// <summary><c>nexus.taxsets</c>.</summary>
    public IReadOnlyList<KeyValuePair<string, IReadOnlyList<string>>> TaxSets => [.. _taxSets.Items.Select(kv => new KeyValuePair<string, IReadOnlyList<string>>(kv.Key, kv.Value))];

    /// <summary><c>nexus.charsets</c>.</summary>
    public IReadOnlyList<KeyValuePair<string, IReadOnlyList<long>>> CharSets => [.. _charSets.Items.Select(kv => new KeyValuePair<string, IReadOnlyList<long>>(kv.Key, kv.Value))];

    /// <summary><c>nexus.charpartitions</c>.</summary>
    public IReadOnlyList<KeyValuePair<string, IReadOnlyList<KeyValuePair<string, IReadOnlyList<long>>>>> CharPartitions =>
        [.. _charPartitions.Items.Select(kv => new KeyValuePair<string, IReadOnlyList<KeyValuePair<string, IReadOnlyList<long>>>>(kv.Key, [.. kv.Value.Items.Select(p => new KeyValuePair<string, IReadOnlyList<long>>(p.Key, p.Value))]))];

    /// <summary><c>nexus.taxpartitions</c>.</summary>
    public IReadOnlyList<KeyValuePair<string, IReadOnlyList<KeyValuePair<string, IReadOnlyList<string>>>>> TaxPartitions =>
        [.. _taxPartitions.Items.Select(kv => new KeyValuePair<string, IReadOnlyList<KeyValuePair<string, IReadOnlyList<string>>>>(kv.Key, [.. kv.Value.Items.Select(p => new KeyValuePair<string, IReadOnlyList<string>>(p.Key, p.Value))]))];

    /// <summary><c>nexus.trees</c>.</summary>
    public IReadOnlyList<NexusTree> Trees => _trees;

    /// <summary><c>nexus.translate</c> (null for <c>None</c>): the number to taxon table of a trees block.</summary>
    public IReadOnlyList<KeyValuePair<long, string?>>? GetTranslate() => _translate?.Items.ToList();

    /// <summary><c>nexus.structured</c>: the blocks as they were split into command lines.</summary>
    public IReadOnlyList<NexusBlock> Structured => _structured;

    /// <summary><c>nexus.set</c>: the options of the <c>set</c> command.</summary>
    public IReadOnlyList<KeyValuePair<string, string?>> GetSet() => _set.Items.ToList();

    /// <summary><c>nexus.options</c>: the options of the <c>options</c> command (initially <c>gapmode=missing</c>).</summary>
    public IReadOnlyList<KeyValuePair<string, string?>> GetOptions() => _options.Items.ToList();

    /// <summary><c>nexus.codonposset</c>: the name of the character partition of codon positions.</summary>
    public string? CodonPosSet { get; private set; }

    /// <summary><c>nexus.filename</c>.</summary>
    public string Filename { get; set; } = "input_string";

    // ------------------------------------------------------------- reading ----

    private void Read(string input, bool fromHandle)
    {
        Filename = fromHandle ? "Unknown_nexus_file" : "input_string";
        string contents = PythonText.Strip(input);
        if (contents.StartsWith("#NEXUS", StringComparison.Ordinal))
            contents = contents[6..];
        var commandLines = GetCommandLines(contents);
        for (int i = 0; i < commandLines.Count; i++)
        {
            string cl = commandLines[i];
            if (cl.Length >= 6 && cl[..6].Equals("#NEXUS", StringComparison.OrdinalIgnoreCase))
                commandLines[i] = PythonText.Strip(cl[6..]);
        }

        ForEachNexusBlock(commandLines, (title, lines) =>
        {
            if (KnownBlocks.Contains(title))
                ParseNexusBlock(title, lines);
            else
                _unknownBlocks.Add(new NexusBlock(title, [], lines));
        });
    }

    // cnexus.scanfile + _adjust_lines
    private static List<string> GetCommandLines(string text)
    {
        if (text.Contains('\0', StringComparison.Ordinal))
            throw new ArgumentException("embedded null character");
        char quote = '\0';
        bool special = false;
        int comment = 0;
        var sb = new StringBuilder(text.Length);
        for (int i = 0; i < text.Length; i++)
        {
            char t = text[i];
            if (!(comment > 0 || special) && quote != '\0' && t == quote)
            {
                quote = '\0';
            }
            else if (quote == '\0' && !(comment > 0 || special) && t is '\'' or '"')
            {
                quote = t;
            }
            else if (quote == '\0' && t == '[')
            {
                if (i + 1 < text.Length && text[i + 1] == '&' && !(comment > 0 || special))
                    special = true;
                else
                    comment++;
            }
            else if (quote == '\0' && t == ']')
            {
                if (special)
                {
                    special = false;
                }
                else
                {
                    comment--;
                    if (comment < 0)
                        throw new NexusException("Unmatched ]");
                    continue;
                }
            }

            if (comment == 0)
                sb.Append(t == ';' && !(quote != '\0' || special) ? '\a' : t);
        }

        if (comment > 0)
            throw new NexusException("Unmatched [");
        string decommented = sb.ToString();
        if (decommented is "[" or "]")
            throw new NexusException($"Unmatched {decommented}");
        var formatted = new List<string>();
        foreach (string piece in decommented.Split('\a'))
        {
            string line = PythonText.Strip(piece.Replace("\r\n", "\n", StringComparison.Ordinal).Replace('\r', '\n'));
            if (line.StartsWith("matrix", StringComparison.OrdinalIgnoreCase))
            {
                formatted.Add(line);
            }
            else
            {
                line = line.Replace('\n', ' ');
                if (line.Length > 0)
                    formatted.Add(line);
            }
        }

        return formatted;
    }

    // Nexus._get_nexus_block: every block is handed over (and parsed) before the next one is looked at
    private static void ForEachNexusBlock(List<string> commandLines, Action<string, List<string>> onBlock)
    {
        bool inBlock = false;
        string title = "";
        var blockLines = new List<string>();
        foreach (string cl in commandLines)
        {
            if (cl.StartsWith("begin", StringComparison.OrdinalIgnoreCase))
            {
                if (inBlock)
                    throw new NexusException($"Illegal block nesting in block {title}");
                inBlock = true;
                var words = PythonText.Split(cl);
                if (words.Count < 2)
                    throw new PythonIndexErrorException("list index out of range");
                title = words[1].ToLowerInvariant();
            }
            else if (cl.StartsWith("end", StringComparison.OrdinalIgnoreCase))
            {
                if (!inBlock)
                    throw new NexusException("Unmatched 'end'.");
                inBlock = false;
                onBlock(title, blockLines);
                blockLines = [];
            }
            else if (inBlock)
            {
                blockLines.Add(cl);
            }
        }
    }

    // Commandline.__init__
    private static NexusCommandLine MakeCommandLine(string line)
    {
        string command;
        string options;
        string stripped = PythonText.Strip(line);
        int nl = stripped.IndexOf('\n', StringComparison.Ordinal);
        if (nl >= 0)
        {
            command = stripped[..nl];
            options = stripped[(nl + 1)..];
        }
        else
        {
            var words = PythonText.Split(line);
            command = words[0];
            options = string.Join(' ', words.Skip(1));
        }

        command = PythonText.Strip(command).ToLowerInvariant();
        if (SpecialCommands.Contains(command))
            return new NexusCommandLine(command, PythonText.Strip(options), null);
        var dict = new PyDict<string, string?>();
        if (options.Length > 0)
        {
            var tokens = PythonText.Split(options.Replace("=", " = ", StringComparison.Ordinal));
            var valued = new List<(int, int, int)>();
            for (int n = 0; n < tokens.Count; n++)
            {
                if (tokens[n] == "=" && n != 0)
                    valued.Add((n - 1, n, n + 1));
            }

            var used = new HashSet<int>(valued.SelectMany(v => new[] { v.Item1, v.Item2, v.Item3 }));
            foreach (var (k, _, v) in valued)
            {
                if (v >= tokens.Count)
                    throw new PythonIndexErrorException("list index out of range");
                dict[tokens[k].ToLowerInvariant()] = tokens[v];
            }

            for (int n = 0; n < tokens.Count; n++)
            {
                if (!used.Contains(n))
                    dict[tokens[n].ToLowerInvariant()] = null;
            }
        }

        return new NexusCommandLine(command, null, [.. dict.Items]);
    }

    private void ParseNexusBlock(string title, List<string> lines)
    {
        var commandLines = lines.Select(MakeCommandLine).ToList();
        _structured.Add(new NexusBlock(title, commandLines, null));
        foreach (var line in commandLines)
        {
            try
            {
                Dispatch(line);
            }
            catch (PythonAttributeErrorException)
            {
                throw new NexusException($"Unknown command: {line.Command} ");
            }
        }
    }

    private void Dispatch(NexusCommandLine line)
    {
        string? text = line.Text;
        var options = new PyDict<string, string?>();
        if (line.Options is not null)
        {
            foreach (var kv in line.Options)
                options[kv.Key] = kv.Value;
        }

        switch (line.Command)
        {
            case "title" or "link" or "taxlabels" or "statelabels" or "codeset" or "stateset" or "changeset" or "treeset" or "treepartition":
                break;
            case "dimensions":
                Dimensions(options);
                break;
            case "format":
                Format(options);
                break;
            case "set":
                _set = options;
                break;
            case "options":
                _options = options;
                break;
            case "eliminate":
                _eliminate = options;
                break;
            case "charlabels":
                CharLabelsCommand(text!);
                break;
            case "charstatelabels":
                CharStateLabelsCommand(text!);
                break;
            case "matrix":
                MatrixCommand(text!);
                break;
            case "translate":
                TranslateCommand(text!);
                break;
            case "utree" or "tree":
                TreeCommand(text!);
                break;
            case "taxset":
                {
                    var (name, taxa) = GetIndices(text!, TaxSet);
                    _taxSets[name] = MakeUnique(taxa.Cast<string>().ToList());
                    break;
                }

            case "charset":
                {
                    var (name, sites) = GetIndices(text!, CharSet);
                    _charSets[name] = MakeUniqueLong(sites.Cast<long>().ToList());
                    break;
                }

            case "taxpartition":
                TaxPartitionCommand(text!);
                break;
            case "charpartition":
                CharPartitionCommand(text!);
                break;
            case "codonposset":
                CodonPosSetCommand(text!);
                break;
            default:
                if (!HelperCommand(line.Command, options))
                    throw new PythonAttributeErrorException();
                break;
        }
    }

    private static BigInteger ParseCount(string? value)
    {
        if (value is null)
            throw new PythonTypeErrorException("int() can't convert non-string with explicit base");
        if (!PythonText.TryParseInt(value, out var number))
            throw new ArgumentException($"invalid literal for int() with base 10: {PythonText.ReprString(value)}");
        return number;
    }

    private void Dimensions(PyDict<string, string?> options)
    {
        if (options.TryGetValue("ntax", out var ntax))
            Ntax = ParseCount(ntax);
        if (options.TryGetValue("nchar", out var nchar))
            Nchar = ParseCount(nchar);
    }

    private static string FirstChar(string? value) => value is null ? throw new PythonTypeErrorException("'NoneType' object is not subscriptable") : value[..1];

    private void Format(PyDict<string, string?> options)
    {
        if (options.ContainsKey("respectcase"))
            RespectCase = true;
        if (options.TryGetValue("symbols", out var symbols))
        {
            if (symbols is null)
                throw new PythonAttributeErrorException();
            string joined = string.Concat(PythonText.Split(symbols));
            if ((joined.StartsWith('"') && joined.EndsWith('"')) || (joined.StartsWith('\'') && joined.EndsWith('\'')))
                joined = joined.Length >= 2 ? joined[1..^1] : "";
            Symbols = RespectCase ? joined : joined.ToUpperInvariant().Select(c => c.ToString()).ToList();
        }

        if (options.TryGetValue("datatype", out var datatype))
        {
            if (datatype is null)
                throw new PythonAttributeErrorException();
            DataType = datatype.ToLowerInvariant();
            switch (DataType)
            {
                case "dna" or "nucleotide":
                    _ambiguousValues = Iupac.Dna();
                    _unambiguousLetters = "GATC";
                    break;
                case "rna":
                    _ambiguousValues = Iupac.Rna();
                    _unambiguousLetters = "GAUC";
                    break;
                case "protein":
                    _ambiguousValues = new PyDict<string, string>();
                    _ambiguousValues["B"] = "DN";
                    _ambiguousValues["Z"] = "EQ";
                    _ambiguousValues["X"] = Iupac.ProteinLetters;
                    _unambiguousLetters = Iupac.ProteinLetters + "*";
                    break;
                case "standard":
                    _ambiguousValues = new PyDict<string, string>();
                    if (SymbolsEmpty())
                        throw new NexusException("Symbols must be defined when using standard datatype. Please remove any whitespace (spaces, tabs, etc.) between values for symbols as this confuses the Nexus parser.");
                    _unambiguousLetters = SymbolsText();
                    if (!RespectCase)
                        _unambiguousLetters += _unambiguousLetters.ToLowerInvariant();
                    break;
                default:
                    throw new NexusException("Unsupported datatype: " + DataType);
            }

            _hasAmbiguousValues = true;
            _validCharacters = string.Concat(_ambiguousValues.Keys) + _unambiguousLetters;
            if (!RespectCase)
                _validCharacters = _validCharacters.ToLowerInvariant() + _validCharacters.ToUpperInvariant();
            var rev = new List<(string Value, string Key)>();
            foreach (var kv in _ambiguousValues.Items)
            {
                if (kv.Key != "X")
                    rev.Add((kv.Value, kv.Key));
            }

            // {v: k ...}: a repeated value keeps its first position and takes the last key
            var revMap = new PyDict<string, string>();
            foreach (var (v, k) in rev)
                revMap[v] = k;
            _revAmbiguousValues = [];
            foreach (var kv in revMap.Items)
            {
                var chars = kv.Key.ToCharArray();
                Array.Sort(chars);
                _revAmbiguousValues[new string(chars)] = kv.Value;
            }
        }

        if (DataType is "dna" or "nucleotide" or "rna")
        {
            Symbols = DataType == "rna" ? "GAUCRYWSMKHBVDN" : "GATCRYWSMKHBVDN";
            if (!_hasAmbiguousValues)
                throw new PythonAttributeErrorException();
            if (!_ambiguousValues.ContainsKey(Missing))
                _ambiguousValues[Missing] = _unambiguousLetters + Gap;
            _ambiguousValues[Gap] = Gap;
        }

        if (options.TryGetValue("missing", out var missing))
            Missing = FirstChar(missing);
        if (options.TryGetValue("gap", out var gap))
            Gap = FirstChar(gap);
        if (options.TryGetValue("equate", out var equate))
            Equate = equate;
        if (options.TryGetValue("matchchar", out var matchChar))
            MatchChar = FirstChar(matchChar);
        if (options.TryGetValue("labels", out var labels))
            Labels = labels;
        if (options.TryGetValue("interleave", out var interleave) && (interleave is null || interleave.ToLowerInvariant() == "yes"))
            Interleave = true;
        if (options.ContainsKey("tokens"))
            Tokens = true;
        if (options.ContainsKey("notokens"))
            Tokens = false;
    }

    private bool SymbolsEmpty() => Symbols switch { null => true, string s => s.Length == 0, List<string> l => l.Count == 0, _ => true };

    private string SymbolsText() => Symbols switch { string s => s, List<string> l => string.Concat(l), _ => "" };

    private int SymbolCount() => Symbols switch { string s => s.Length, List<string> l => l.Count, _ => 0 };

    private static string? QuoteStrip(string? word)
    {
        if (string.IsNullOrEmpty(word))
            return null;
        while ((word.StartsWith('\'') && word.EndsWith('\'')) || (word.StartsWith('"') && word.EndsWith('"')))
            word = word.Length >= 2 ? word[1..^1] : "";
        return word;
    }

    /// <summary><c>Bio.Nexus.Nexus.safename</c>: a taxon identifier as the NEXUS standard writes it (quotes around names with punctuation or white space and doubled single quotes; <paramref name="mrBayes"/> keeps letters, digits and underscores only).</summary>
    public static string SafeName(string name, bool mrBayes = false)
    {
        ArgumentNullException.ThrowIfNull(name);
        if (mrBayes)
            return new string([.. name.Replace(' ', '_').Where(c => "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ1234567890_".Contains(c, StringComparison.Ordinal))]);
        string safe = name.Replace("'", "''", StringComparison.Ordinal);
        if (safe.Any(c => NexusCharBuffer.IsWhitespace(c) || NexusCharBuffer.IsPunctuation(c)))
            safe = "'" + safe + "'";
        return safe;
    }

    /// <summary><c>Nexus._unique_label</c>: the label with <c>.copy</c> / <c>.copyN</c> appended until it is not in <paramref name="previous"/>.</summary>
    public static string UniqueLabel(IReadOnlyCollection<string> previous, string label)
    {
        ArgumentNullException.ThrowIfNull(previous);
        ArgumentNullException.ThrowIfNull(label);
        while (previous.Contains(label))
        {
            var split = label.Split('.');
            string last = split[^1];
            if (last.StartsWith("copy", StringComparison.Ordinal))
            {
                BigInteger copyNum = 1;
                if (last != "copy")
                {
                    if (!PythonText.TryParseInt(last[4..], out var parsed))
                        throw new ArgumentException($"invalid literal for int() with base 10: {PythonText.ReprString(last[4..])}");
                    copyNum = parsed + 1;
                }

                label = string.Join('.', split[..^1]) + ".copy" + copyNum.ToString(CultureInfo.InvariantCulture);
            }
            else
            {
                label = string.Concat(label, ".copy");
            }
        }

        return label;
    }

    private static List<string> MakeUnique(List<string> values)
    {
        var set = new SortedSet<string>(StringComparer.Ordinal);
        foreach (string v in values)
            set.Add(v);
        return [.. set];
    }

    private static List<long> MakeUniqueLong(List<long> values) => [.. values.Distinct().Order()];

    private string? CheckTaxLabels(string? taxon)
    {
        if (taxon is null)
            throw new PythonAttributeErrorException();
        var map = new Dictionary<string, string>();
        foreach (string t in _taxLabels)
            map[t.Replace(' ', '_')] = t;
        return map.TryGetValue(taxon.Replace(' ', '_'), out var found) ? found : null;
    }

    // ---------------------------------------------------- labels commands ----

    // a long identifier or the list of a character set: the key of charlabels
    private static long LabelKey(object identifier) => identifier is long l ? l : throw new PythonTypeErrorException("unhashable type: 'list'");

    private void CharLabelsCommand(string options)
    {
        _charLabels = new PyDict<long, string?>();
        var opts = new NexusCharBuffer(options);
        while (true)
        {
            string? w = opts.NextWord();
            if (w is null)
                break;
            object identifier = Resolve(w, CharSet);
            string? state = QuoteStrip(opts.NextWord());
            _charLabels[LabelKey(identifier)] = state;
            char? c = opts.NextNonWhitespace();
            if (c is null)
                break;
            if (c != ',')
                throw new NexusException($"Missing ',' in line {options}.");
        }
    }

    private void CharStateLabelsCommand(string options)
    {
        _charLabels = new PyDict<long, string?>();
        _stateLabels = new PyDict<long, List<string?>>();
        var opts = new NexusCharBuffer(options);
        if (SymbolsEmpty())
            throw new NexusException("Symbols must be defined when using character states");
        while (true)
        {
            string? w = opts.NextWord();
            if (w is null)
                break;
            long key = LabelKey(Resolve(w, CharSet));
            string? character = QuoteStrip(opts.NextWord());
            _charLabels[key] = character;
            _stateLabels[key] = [];
            char? c = opts.NextNonWhitespace();
            if (c is null)
                break;
            if (c != ',')
            {
                if (c != '/')
                    throw new NexusException($"Missing ',' in line {options}.");
                string? state = QuoteStrip(opts.NextWord());
                if (state is null)
                    throw new NexusException($"Missing character state in line {options}.");
                while (true)
                {
                    if (_stateLabels[key].Count > SymbolCount())
                        throw new NexusException($"Character states exceed number of available symbols in line {options}.");
                    _stateLabels[key].Add(state);
                    state = QuoteStrip(opts.NextWord());
                    if (state is null)
                        return;
                    if (state == ",")
                        break;
                }
            }
        }
    }

    // ------------------------------------------------------------- trees ----

    private void TranslateCommand(string options)
    {
        _translate = new PyDict<long, string?>();
        var opts = new NexusCharBuffer(options);
        while (true)
        {
            try
            {
                string? word = opts.NextWord();
                if (word is null)
                    throw new PythonTypeErrorException("int() argument must be a string, a bytes-like object or a real number, not 'NoneType'");
                if (!PythonText.TryParseInt(word, out var id) || id < long.MinValue || id > long.MaxValue)
                    throw new ArgumentException($"invalid literal for int() with base 10: {PythonText.ReprString(word)}");
                string? label = QuoteStrip(opts.NextWord());
                _translate[(long)id] = label;
                char? c = opts.NextNonWhitespace();
                if (c is null)
                    break;
                if (c != ',')
                    throw new NexusException($"Missing ',' in line {options}.");
            }
            catch (NexusException)
            {
                throw;
            }
            catch (Exception ex) when (ex is not InvalidOperationException { Message: var m } || !m.StartsWith("Unterminated", StringComparison.Ordinal))
            {
                throw new NexusException($"Format error in line {options}.");
            }
        }
    }

    private void TreeCommand(string options)
    {
        var opts = new NexusCharBuffer(options);
        if (opts.PeekNonWhitespace() == '*')
            opts.NextNonWhitespace();
        string? name = opts.NextWord();
        if (opts.NextNonWhitespace() != '=')
            throw new NexusException($"Syntax error in tree description: {Head(options, 50)}");
        bool rooted = false;
        double weight = 1.0;
        while (opts.PeekNonWhitespace() == '[')
        {
            opts.NextNonWhitespace();
            char? symbol = opts.Next();
            if (symbol != '&')
                throw new NexusException($"Illegal special comment [{symbol}...] in tree description: {Head(options, 50)}");
            char? special = opts.Next();
            string? value = opts.NextUntil("]");
            opts.Next();
            if (special == 'R')
            {
                rooted = true;
            }
            else if (special == 'U')
            {
                rooted = false;
            }
            else if (special == 'W')
            {
                if (value is null)
                    throw new PythonTypeErrorException("float() argument must be a string or a real number, not 'NoneType'");
                if (!PythonText.TryParseFloat(value, out weight))
                    throw new ArgumentException($"could not convert string to float: {PythonText.ReprString(value)}");
            }
        }

        var tree = new NexusTree(PythonText.Strip(opts.Rest()), weight, rooted, name);
        if (_translate is { Count: > 0 })
        {
            foreach (int n in tree.GetTerminals())
            {
                string? taxon = tree.Node(n).Data.Taxon;
                if (taxon is null)
                    throw new PythonTypeErrorException("int() argument must be a string, a bytes-like object or a real number, not 'NoneType'");
                if (!PythonText.TryParseInt(taxon, out var number) || number < long.MinValue || number > long.MaxValue || !_translate.TryGetValue((long)number, out var label))
                    throw new NexusException($"Unable to substitute {taxon} using 'translate' data.");
                if (label is null)
                    throw new PythonAttributeErrorException();
                tree.Node(n).Data.Taxon = SafeName(label);
            }
        }

        _trees.Add(tree);
    }

    private static string Head(string text, int n) => text.Length <= n ? text : text[..n];

    // -------------------------------------------------------------- sets ----

    private void TaxPartitionCommand(string options) => _taxPartitions[PartitionName(options, TaxSet, out var parts)] = ToTaxPartition(parts);

    private void CharPartitionCommand(string options) => _charPartitions[PartitionName(options, CharSet, out var parts)] = ToCharPartition(parts);

    private static PyDict<string, List<string>> ToTaxPartition(List<(string Name, List<object> Indices)> parts)
    {
        var d = new PyDict<string, List<string>>();
        foreach (var (n, idx) in parts)
            d[n] = MakeUnique(idx.Cast<string>().ToList());
        return d;
    }

    private static PyDict<string, List<long>> ToCharPartition(List<(string Name, List<object> Indices)> parts)
    {
        var d = new PyDict<string, List<long>>();
        foreach (var (n, idx) in parts)
            d[n] = MakeUniqueLong(idx.Cast<long>().ToList());
        return d;
    }

    // the common part of _taxpartition / _charpartition: the name and the sub-sets (the sub-set errors come in the order of the text)
    private string PartitionName(string options, string setType, out List<(string Name, List<object> Indices)> parts)
    {
        parts = [];
        bool quote = false;
        var opts = new NexusCharBuffer(options);
        string? name = NameAndVector(opts, "=");
        if (string.IsNullOrEmpty(name))
            throw new NexusException($"Formatting error in {(setType == TaxSet ? "taxpartition" : "charpartition")}: {options} ");
        var sub = new StringBuilder();
        while (true)
        {
            char? w = opts.Next();
            if (w is null || (w == ',' && !quote))
            {
                var (subName, subIndices) = GetIndices(sub.ToString(), setType, ":");
                parts.Add((subName, subIndices));
                sub.Clear();
                if (w is null)
                    break;
            }
            else
            {
                if (w == '\'')
                    quote = !quote;
                sub.Append(w.Value);
            }
        }

        return name;
    }

    private void CodonPosSetCommand(string options)
    {
        var previous = _charPartitions.Keys.ToList();
        CharPartitionCommand(options);
        var codonName = _charPartitions.Keys.Where(n => !previous.Contains(n)).ToList();
        if (codonName.Count != 1)
            throw new NexusException($"Formatting Error in codonposset: {options} ");
        CodonPosSet = codonName[0];
    }

    private (string Name, List<object> Indices) GetIndices(string options, string setType, string separator = "=")
    {
        var opts = new NexusCharBuffer(options);
        string name = NameAndVector(opts, separator)!;
        var indices = ParseList(opts, setType) ?? throw new NexusException($"Formatting error in line: {options} ");
        return (name, indices);
    }

    private static string? NameAndVector(NexusCharBuffer opts, string separator)
    {
        string rest = opts.Rest();
        string? name = opts.NextWord();
        if (name == "*")
            name = opts.NextWord();
        if (string.IsNullOrEmpty(name))
            throw new NexusException($"Formatting error in line: {rest} ");
        name = QuoteStrip(name);
        char? sep = opts.NextNonWhitespace();
        if (sep is null || sep.Value.ToString() != separator)
            throw new NexusException($"Formatting error in line: {rest} ");
        return name;
    }

    // returns null where Python's generic except returns None
    private List<object>? ParseList(INexusWordSource buffer, string setType)
    {
        var plain = new List<object>();
        if (buffer.PeekNonWhitespaceItem() is not null)
        {
            try
            {
                while (true)
                {
                    string? identifier = buffer.NextWord();
                    if (string.IsNullOrEmpty(identifier))
                        break;
                    object start = Resolve(identifier, setType);
                    if (buffer.PeekNonWhitespaceItem() == "-")
                    {
                        long step = 1;
                        buffer.NextNonWhitespaceItem();
                        object end = Resolve(buffer.NextWord(), setType);
                        if (setType == CharSet)
                        {
                            if (buffer.PeekNonWhitespaceItem() == "\\")
                            {
                                buffer.NextNonWhitespaceItem();
                                string? stepWord = buffer.NextWord();
                                if (stepWord is null || !PythonText.TryParseInt(stepWord, out var stepValue))
                                    throw new ArgumentException("step");
                                step = (long)stepValue;
                            }

                            if (start is not long s || end is not long e)
                                throw new PythonTypeErrorException("range");
                            if (step == 0)
                                throw new ArgumentException("range() arg 3 must not be zero");
                            if (step > 0)
                            {
                                for (long v = s; v < e + 1; v += step)
                                    plain.Add(v);
                            }
                            else
                            {
                                for (long v = s; v > e + 1; v += step)
                                    plain.Add(v);
                            }
                        }
                        else
                        {
                            if (start is not string a || end is not string b)
                                throw new NexusException($"Name if character sets not allowed in range definition: {identifier}");
                            int ia = _taxLabels.IndexOf(a);
                            int ib = _taxLabels.IndexOf(b);
                            if (ia < 0 || ib < 0)
                                throw new ArgumentException("not in list");
                            // taxlabels[ia:ib+1]
                            for (int i = ia; i < Math.Min(ib + 1, _taxLabels.Count); i++)
                                plain.Add(_taxLabels[i]);
                        }
                    }
                    else if (start is System.Collections.IEnumerable list and not string)
                    {
                        foreach (object item in list)
                            plain.Add(item);
                    }
                    else
                    {
                        plain.Add(start);
                    }
                }
            }
            catch (NexusException)
            {
                throw;
            }
            catch (InvalidOperationException ex) when (ex.Message.StartsWith("Unterminated", StringComparison.Ordinal))
            {
                throw;
            }
            catch (Exception)
            {
                return null;
            }
        }

        return plain;
    }

    // Nexus._resolve: a long (character index), a string (taxon), or the list of a set
    private object Resolve(string? identifier, string setType)
    {
        identifier = QuoteStrip(identifier);
        if (setType == CharSet)
        {
            if (identifier is null)
                throw new PythonTypeErrorException("int() argument must be a string, a bytes-like object or a real number, not 'NoneType'");
            if (!PythonText.TryParseInt(identifier, out var n))
            {
                if (_charLabels is { Count: > 0 } && _charLabels.Values.Contains(identifier))
                {
                    foreach (var kv in _charLabels.Items)
                    {
                        if (kv.Value == identifier)
                            return kv.Key;
                    }
                }
                else if (_charSets.Count > 0 && _charSets.TryGetValue(identifier, out var set))
                {
                    return set;
                }

                throw new NexusException($"Unknown character identifier: {identifier}");
            }

            if (n <= Nchar)
                return (long)(n - 1);
            throw new PythonTypeErrorException("%d format: a real number is required, not str");
        }

        if (identifier is null)
            throw new PythonTypeErrorException("int() argument must be a string, a bytes-like object or a real number, not 'NoneType'");
        if (!PythonText.TryParseInt(identifier, out var tn))
        {
            string? present = CheckTaxLabels(identifier);
            if (!string.IsNullOrEmpty(present))
                return present;
            if (_taxSets.Count > 0 && _taxSets.TryGetValue(identifier, out var set))
                return set;
            throw new NexusException($"Unknown taxon identifier: {identifier}");
        }

        if (tn > 0 && tn <= Ntax)
            return tn - 1 < _taxLabels.Count ? _taxLabels[(int)(tn - 1)] : throw new PythonIndexErrorException("list index out of range");
        throw new PythonTypeErrorException("%d format: a real number is required, not str");
    }
}

/// <summary>The ambiguity tables of <c>Bio.Data.IUPACData</c> that the NEXUS reader uses (insertion order as in the original).</summary>
internal static class Iupac
{
    internal const string ProteinLetters = "ACDEFGHIKLMNPQRSTVWY";

    internal static PyDict<string, string> Dna() => Make("T");

    internal static PyDict<string, string> Rna() => Make("U");

    private static PyDict<string, string> Make(string t)
    {
        var d = new PyDict<string, string>
        {
            ["A"] = "A",
            ["C"] = "C",
            ["G"] = "G",
            [t] = t,
            ["M"] = "AC",
            ["R"] = "AG",
            ["W"] = "A" + t,
            ["S"] = "CG",
            ["Y"] = "C" + t,
            ["K"] = "G" + t,
            ["V"] = "ACG",
            ["H"] = "AC" + t,
            ["D"] = "AG" + t,
            ["B"] = "CG" + t,
            ["X"] = "GA" + t + "C",
            ["N"] = "GA" + t + "C",
        };
        return d;
    }
}
