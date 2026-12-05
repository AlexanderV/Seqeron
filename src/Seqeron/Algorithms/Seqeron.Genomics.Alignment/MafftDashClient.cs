#pragma warning disable S3776, S1541, S138, S107, S1854, S1481, S3358, S4136, CA1822, S2325, IDE0059, S1144, S125, S127, S1075, S3376, S3871, S1643
using Seqeron.Genomics.Infrastructure;
using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>The result of a run of <see cref="MafftDashClient"/>: the exit status of the program, what it wrote to standard output and standard error (as two texts and as the chronological list of the two streams) and the files it wrote.</summary>
/// <param name="ExitCode">0, or 1 after a fatal error ("----" and the message on standard error).</param>
/// <param name="Stdout">The text on standard output.</param>
/// <param name="Stderr">The text on standard error.</param>
/// <param name="Files">The files the run wrote (<c>-sequences</c>, <c>-hat3</c>) by name.</param>
public sealed record MafftDashClientResult(int ExitCode, string Stdout, string Stderr, IReadOnlyDictionary<string, string> Files)
{
    /// <summary>The two streams in the order the program wrote them (the script appends standard output to the progress file and leaves standard error alone, so the order of the messages in the output of the script is this one).</summary>
    internal IReadOnlyList<(bool IsError, string Text)> Events { get; init; } = Array.Empty<(bool, string)>();
}

/// <summary>
/// The Go program <c>dash_client</c> (<c>core/dash_client.go</c>, MAFFT 7.505, "MAFFT-DASH Client v 1.1") that <c>mafft --dash</c> calls as <c>dash_client -url URL -i dashin -sequences dashsequences -hat3 hat3.seed</c>: it asks the DASH server for the
/// structural templates of the query sequences (<c>chain_search_sequence?limit=5</c>), splits every template chain into domains (<c>domains</c>), fetches the chain sequences (<c>chains</c>) and the structural alignments of all pairs of domains
/// (<c>domain_alignments</c>, 10 000 pairs per request), re-aligns every pair of template chains on the equivalences of the domain alignments (a BLOSUM62 background scaled by <c>alpha</c> = 0.75, the dynamic program <c>AlignMatrix</c>) and writes the
/// blocks of the pairs as lines of kind 'k' (<c>hat3.seed</c>) and the templates as <c>&gt;DASH_ID||start||end||n</c> records (<c>dashsequences</c>, in front of the query sequences). The server is the <see cref="IDashService"/>; nothing here opens a connection.
/// </summary>
/// <remarks>
/// What the program does that depends on the machine and is not reproduced: the order of the domains of a chain is that of the answer of the server (the Go program takes it from a map, i.e. at random; the result does not depend on it because the domains of
/// a chain do not overlap), and the file of the raw alignments (<c>-alignments</c>, a debugging aid nobody reads) is not written. The panics of the Go runtime (an index out of range on an answer that breaks the protocol) end as
/// <see cref="InvalidOperationException"/>. The flags are those of the program and are read like Go's <c>flag</c> package reads them (<c>-help</c> prints the defaults; a mistake in a flag prints the message and the usage on standard error and ends the program with status 2).
/// </remarks>
public static class MafftDashClient
{
    /// <summary>The version the program prints.</summary>
    public const string Version = "1.1";

    /// <summary>The default address of the DASH REST service (<c>-url</c>).</summary>
    public const string DefaultUrl = "https://sysimm.org/dash/REST1.0/";

    /// <summary>Runs the program.</summary>
    /// <param name="arguments">The command line without the program name (<c>-url URL -i dashin -sequences dashsequences -hat3 hat3.seed</c>).</param>
    /// <param name="files">The text of the files it reads: <c>-i</c> (the FASTA input) and <c>-templates</c>.</param>
    /// <param name="service">The service that answers the requests.</param>
    /// <param name="cancellationToken">Cancels the run.</param>
    /// <param name="programName">The name the program was started as (<c>os.Args[0]</c>), written in the usage text that Go's <c>flag</c> package prints after a mistake in a flag.</param>
    public static MafftDashClientResult Run(IReadOnlyList<string> arguments, IReadOnlyDictionary<string, string> files, IDashService service, CancellationToken cancellationToken = default, string programName = "dash_client")
    {
        ArgumentNullException.ThrowIfNull(arguments);
        ArgumentNullException.ThrowIfNull(files);
        ArgumentNullException.ThrowIfNull(service);
        return new Session(arguments, files, service, programName, cancellationToken).Execute();
    }

    private sealed class DashExit(int code) : Exception
    {
        internal int Code { get; } = code;
    }

    private sealed class Sequence(string label, string text)
    {
        internal string Label = label;
        internal string Text = text;
    }

    private sealed class Domain
    {
        internal int StatusCode;
        internal string StatusMessage = "", DomainId = "", PdbId = "", Sequence = "", Segments = "", ResidueNumbers = "";
        internal int Length, Start, End, SliceStart, SliceEnd;
        internal int[] ResidueNumberInts = [];

        public override string ToString() => "{" + string.Join(" ", StatusCode.ToString(CultureInfo.InvariantCulture), StatusMessage, DomainId, PdbId, Length.ToString(CultureInfo.InvariantCulture), Sequence, Segments, ResidueNumbers,
            Start.ToString(CultureInfo.InvariantCulture), End.ToString(CultureInfo.InvariantCulture), SliceStart.ToString(CultureInfo.InvariantCulture), SliceEnd.ToString(CultureInfo.InvariantCulture),
            "[" + string.Join(" ", ResidueNumberInts.Select(x => x.ToString(CultureInfo.InvariantCulture))) + "]") + "}";
    }

    private sealed class Input
    {
        internal string PdbId = "", FullId = "", Sequence = "";
        internal int Hat3Index, Start, End;
        internal List<Domain> Domains = [];
    }

    private sealed class Alignment
    {
        internal int StatusCode;
        internal string StatusMessage = "", Id1 = "", Id2 = "", Prims1 = "", Secos1 = "", Prims2 = "", Secos2 = "", Equivalence = "";
        internal int Score;
        internal bool LowSimilarity;

        internal Alignment Copy() => (Alignment)MemberwiseClone();

        /// <summary><c>Reverse()</c>: the two sides are exchanged (the equivalence string is symmetric).</summary>
        internal void Reverse()
        {
            (Id1, Id2) = (Id2, Id1);
            (Prims1, Prims2) = (Prims2, Prims1);
            (Secos1, Secos2) = (Secos2, Secos1);
        }

        public override string ToString() => "{" + string.Join(" ", StatusCode.ToString(CultureInfo.InvariantCulture), StatusMessage, Score.ToString(CultureInfo.InvariantCulture), Id1, Id2, Prims1, Secos1, Prims2, Secos2, Equivalence, LowSimilarity ? "true" : "false") + "}";
    }

    private static readonly (string, MafftDashGo.FieldKind)[] SearchFields = [("StatusCode", MafftDashGo.FieldKind.Int), ("StatusMessage", MafftDashGo.FieldKind.String), ("ID", MafftDashGo.FieldKind.String), ("Start", MafftDashGo.FieldKind.Int), ("End", MafftDashGo.FieldKind.Int)];

    private static readonly (string, MafftDashGo.FieldKind)[] DomainFields =
    [
        ("StatusCode", MafftDashGo.FieldKind.Int), ("StatusMessage", MafftDashGo.FieldKind.String), ("DomainID", MafftDashGo.FieldKind.String), ("PDBID", MafftDashGo.FieldKind.String), ("Length", MafftDashGo.FieldKind.Int),
        ("Sequence", MafftDashGo.FieldKind.String), ("Segments", MafftDashGo.FieldKind.String), ("ResidueNumbers", MafftDashGo.FieldKind.String), ("Start", MafftDashGo.FieldKind.Int), ("End", MafftDashGo.FieldKind.Int),
        ("SliceStart", MafftDashGo.FieldKind.Int), ("SliceEnd", MafftDashGo.FieldKind.Int),
    ];

    private static readonly (string, MafftDashGo.FieldKind)[] ChainFields =
    [
        ("StatusCode", MafftDashGo.FieldKind.Int), ("StatusMessage", MafftDashGo.FieldKind.String), ("PDBID", MafftDashGo.FieldKind.String), ("DepositionDate", MafftDashGo.FieldKind.String), ("Sequence", MafftDashGo.FieldKind.String),
        ("Length", MafftDashGo.FieldKind.Int),
    ];

    private static readonly (string, MafftDashGo.FieldKind)[] AlignmentFields =
    [
        ("StatusCode", MafftDashGo.FieldKind.Int), ("StatusMessage", MafftDashGo.FieldKind.String), ("SCORE", MafftDashGo.FieldKind.Int), ("ID1", MafftDashGo.FieldKind.String), ("ID2", MafftDashGo.FieldKind.String),
        ("PRIMS1", MafftDashGo.FieldKind.String), ("SECOS1", MafftDashGo.FieldKind.String), ("PRIMS2", MafftDashGo.FieldKind.String), ("SECOS2", MafftDashGo.FieldKind.String), ("EQUIVALENCE", MafftDashGo.FieldKind.String),
        ("LOWSIMILARITY", MafftDashGo.FieldKind.Bool),
    ];

    private sealed class Session(IReadOnlyList<string> arguments, IReadOnlyDictionary<string, string> files, IDashService service, string programName, CancellationToken ct)
    {
        private const int NumberOfQueryTries = 12;
        private const int SequenceLimit = 3000;
        private const int AlignmentLimit = 10000;
        private readonly List<(bool IsError, string Text)> _events = [];
        private readonly StringBuilder _sequencesFile = new();
        private readonly StringBuilder _hat3File = new();
        private string _sequencesPath = "./dash_sequences.fa";
        private string _hat3Path = "./hat3";
        private bool _sequencesWritten, _hat3Written;

        private void Out(string text) => _events.Add((false, text));

        private void Println(string text) => Out(text + "\n");

        private void ErrLine(string text) => _events.Add((true, text + "\n"));

        private Exception Fatal(string message)
        {
            ErrLine("----");
            ErrLine(message);
            return new DashExit(1);
        }

        private void NonFatal(string message) => ErrLine(message);

        private static string Name(string path) => path.StartsWith("./", StringComparison.Ordinal) ? path[2..] : path;

        internal MafftDashClientResult Execute()
        {
            int code;
            try
            {
                code = Main();
            }
            catch (DashExit e)
            {
                code = e.Code;
            }
            var outFiles = new Dictionary<string, string>();
            if (_sequencesWritten)
                outFiles[Name(_sequencesPath)] = _sequencesFile.ToString();
            if (_hat3Written)
                outFiles[Name(_hat3Path)] = _hat3File.ToString();
            return new MafftDashClientResult(code, string.Concat(_events.Where(e => !e.IsError).Select(e => e.Text)), string.Concat(_events.Where(e => e.IsError).Select(e => e.Text)), outFiles) { Events = _events };
        }

        #region flags

        private string ReadFile(string path)
        {
            if (files.TryGetValue(path, out var text))
                return text;
            throw Fatal("open " + path + ": no such file or directory");
        }

        private int Main()
        {
            Println("------------------");
            Println("MAFFT-DASH Client v " + Version);
            Println("------------------");
            string inputPath = "", templateListPath = "", dashUrl = DefaultUrl, hat3Path = "./hat3", sequencesPath = "./dash_sequences.fa", alignmentsPath = "./dash_alignments";
            bool help = false, slice = true, structureOnly = false;
            double filter = 22.5, equivalenceThreshold = 1.0, equivalenceScale = 1.0, blosumAlpha = 0.75;
            long minimumSegmentLength = 5, equivalenceLookaround = 0;
            var strings = new Dictionary<string, Action<string>>
            {
                ["i"] = v => inputPath = v, ["url"] = v => dashUrl = v, ["templates"] = v => templateListPath = v, ["hat3"] = v => hat3Path = v, ["alignments"] = v => alignmentsPath = v, ["sequences"] = v => sequencesPath = v,
            };
            var bools = new Dictionary<string, Action<bool>> { ["help"] = v => help = v, ["slice"] = v => slice = v, ["structure-only"] = v => structureOnly = v };
            var floats = new Dictionary<string, Action<double>> { ["filter"] = v => filter = v, ["threshold"] = v => equivalenceThreshold = v, ["scale"] = v => equivalenceScale = v, ["alpha"] = v => blosumAlpha = v };
            var ints = new Dictionary<string, Action<long>> { ["length"] = v => minimumSegmentLength = v, ["lookaround"] = v => equivalenceLookaround = v };
            // Go's flag.Parse (flag.CommandLine, ExitOnError): a mistake prints the message and the usage on standard error and ends the program with status 2; `-h` (not defined by the program) prints the usage and ends it with status 0
            int FlagFailure(string message)
            {
                ErrLine(message);
                PrintUsage();
                return 2;
            }
            for (int a = 0; a < arguments.Count; a++)
            {
                string arg = arguments[a];
                if (arg.Length < 2 || arg[0] != '-')
                    break;
                int minuses = 1;
                if (arg[1] == '-')
                {
                    minuses = 2;
                    if (arg.Length == 2)
                        break; // "--" ends the flags
                }
                string name = arg[minuses..];
                if (name.Length == 0 || name[0] is '-' or '=')
                    return FlagFailure("bad flag syntax: " + arg);
                string? value = null;
                int eq = name.IndexOf('=', 1);
                if (eq >= 0)
                {
                    value = name[(eq + 1)..];
                    name = name[..eq];
                }
                if (bools.TryGetValue(name, out var setBool))
                {
                    if (value == null)
                    {
                        setBool(true);
                    }
                    else
                    {
                        bool? b = MafftDashGoFlags.ParseBool(value);
                        if (b == null)
                            return FlagFailure("invalid boolean value " + MafftDashGo.Quote(value) + " for -" + name + ": " + MafftDashGoFlags.ParseError);
                        setBool(b.Value);
                    }
                    continue;
                }
                if (!strings.ContainsKey(name) && !floats.ContainsKey(name) && !ints.ContainsKey(name))
                {
                    if (name is "help" or "h")
                    {
                        PrintUsage();
                        return 0;
                    }
                    return FlagFailure("flag provided but not defined: -" + name);
                }
                if (value == null)
                {
                    if (a + 1 >= arguments.Count)
                        return FlagFailure("flag needs an argument: -" + name);
                    value = arguments[++a];
                }
                if (strings.TryGetValue(name, out var setString))
                {
                    setString(value);
                }
                else if (floats.TryGetValue(name, out var setFloat))
                {
                    var (f, error) = MafftDashGoFlags.ParseFloat(value);
                    if (error != null)
                        return FlagFailure("invalid value " + MafftDashGo.Quote(value) + " for flag -" + name + ": " + error);
                    setFloat(f);
                }
                else
                {
                    var (iv, error) = MafftDashGoFlags.ParseInt(value);
                    if (error != null)
                        return FlagFailure("invalid value " + MafftDashGo.Quote(value) + " for flag -" + name + ": " + error);
                    ints[name](iv);
                }
            }
            _sequencesPath = sequencesPath;
            _hat3Path = hat3Path;
            if (inputPath == "" && templateListPath == "")
            {
                Println("Please submit a FASTA sequence file with -i or a template list with -templates.");
                Println("------------------");
                PrintDefaults();
                return 0;
            }
            if (help)
            {
                PrintDefaults();
                return 0;
            }
            if (structureOnly)
                blosumAlpha = 0.0;
            Println("Querying from " + dashUrl);
            return Pipeline(inputPath, templateListPath, dashUrl, slice, filter, equivalenceThreshold, equivalenceScale, blosumAlpha, minimumSegmentLength, equivalenceLookaround);
        }

        /// <summary>The default <c>flag.Usage</c> of the program: "Usage of PROGRAM:" and the defaults (standard error).</summary>
        private void PrintUsage()
        {
            ErrLine("Usage of " + programName + ":");
            PrintDefaults();
        }

        /// <summary><c>flag.PrintDefaults()</c> (to standard error in Go, the flags sorted by name).</summary>
        private void PrintDefaults()
        {
            var b = new StringBuilder();
            void F(string name, string type, string usage, string def)
            {
                b.Append("  -").Append(name);
                if (type.Length > 0)
                    b.Append(' ').Append(type);
                b.Append("\n    \t").Append(usage);
                if (def.Length > 0)
                    b.Append(" (default ").Append(def).Append(')');
                b.Append('\n');
            }
            F("alignments", "string", "Output path for raw alignments for debug purposes.", "\"./dash_alignments\"");
            F("alpha", "float", "Background sequence BLOSUM multiplier.", "0.75");
            F("filter", "float", "Filter sequences/hat3 where sequence is aligned to less than this percentage of the inputs.", "22.5");
            F("hat3", "string", "Output path for hat3 file.", "\"./hat3\"");
            F("help", "", "Display this help message.", "");
            F("i", "string", "Path to FASTA sequence file. (REQUIRED!) (Limit of 3000 sequences)", "");
            F("length", "int", "Only use equivalences when the number of consecutive residues >= the threshold are >= this length.", "5");
            F("lookaround", "int", "Output the average of this many surrounding values instead of raw equivalence. (default 0)", "");
            F("scale", "float", "Multiply equivalence values by this value before outputting to hat3.", "1");
            F("sequences", "string", "Output path for template sequences for debug purposes.", "\"./dash_sequences.fa\"");
            F("slice", "", "Slice alignments/sequences according to start/end positions.", "true");
            F("structure-only", "", "Output alignments with only residues which exist in the structure. Sets BLOSUM Alpha to 0.0", "");
            F("templates", "string", "Path to explicit list of DASH templates (Debug-only).", "");
            F("threshold", "float", "Only use equivalence values >= this value for hat3.", "1");
            F("url", "string", "URL for DASH REST service.", "\"https://sysimm.org/dash/REST1.0/\"");
            ErrLine(b.ToString().TrimEnd('\n'));
        }

        #endregion

        #region http

        private DashHttpResponse HttpQuery(string method, string url, StringBuilder? body)
        {
            // dash_client.go http_query: the buffer is read by the attempt that reaches the server; the next attempts are sent with what is left of it (nothing)
            string pending = body?.ToString() ?? "";
            if (body != null)
                body.Clear();
            int retryCount = NumberOfQueryTries;
            int statusCode = 404;
            DashHttpResponse? response = null;
            while (statusCode != 200)
            {
                ct.ThrowIfCancellationRequested();
                if (retryCount != NumberOfQueryTries)
                {
                    Println("Retrying DASH request...");
                    service.Wait(TimeSpan.FromSeconds(10), ct);
                }
                if (retryCount == 0)
                    break;
                try
                {
                    response = service.Send(new DashHttpRequest(method, url, pending), ct);
                }
                catch (IOException)
                {
                    statusCode = 404;
                    retryCount--;
                    continue;
                }
                pending = "";
                statusCode = response.StatusCode;
            }
            if (statusCode != 200)
            {
                string message = "Client was unable to connect to DASH server after " + NumberOfQueryTries.ToString(CultureInfo.InvariantCulture) + " retries.";
                message += "\nPlease check https://sysimm.org for information about possible maintenance.";
                message += "\nIf there is no scheduled maintenance occuring right now you may submit a bug report by contacting us at https://sysimm.org";
                throw Fatal(message);
            }
            return response!;
        }

        #endregion

        #region parsing

        private int GoAtoi(string s)
        {
            var (v, e) = MafftDashGo.Atoi(s);
            if (e != null)
                throw Fatal(e);
            return v;
        }

        private Dictionary<string, object> Decode(string text, string type, IReadOnlyList<(string, MafftDashGo.FieldKind)> fields)
        {
            var (values, error) = MafftDashGo.Unmarshal(text, type, fields);
            if (error != null)
                throw Fatal(error);
            return values;
        }

        private static string S(Dictionary<string, object> v, string k) => v.TryGetValue(k, out var o) ? (string)o : "";

        private static int I(Dictionary<string, object> v, string k) => v.TryGetValue(k, out var o) ? (int)o : 0;

        private int[] ParseResidueNumbers(string residueNumbers)
        {
            var result = new List<int>();
            foreach (string startAndEnd in residueNumbers.Split("; "))
            {
                var parts = startAndEnd.Split('-');
                int start = GoAtoi(parts[0]);
                if (parts.Length < 2)
                    throw new InvalidOperationException("dash_client panics: index out of range [1] with length 1 (the residue numbers '" + residueNumbers + "' of a domain have no range).");
                int end = GoAtoi(parts[1]);
                for (int n = start; n <= end; n++)
                    result.Add(n);
            }
            return [.. result];
        }

        private static string ReplaceNonStandardResidues(string sequence) => SequenceCase.ToUpperAscii(sequence).Replace('U', 'X').Replace('J', 'X').Replace('O', 'X');

        private static List<Sequence> ParseFasta(string text)
        {
            var sequences = new List<Sequence>();
            string label = "";
            var buffer = new StringBuilder();
            foreach (string raw in MafftDashGo.ScanLines(text, 10 * 1024 * 1024))
            {
                string line = raw.Trim(' ', '\t', '\n', '\v', '\f', '\r');
                if (line == "")
                    continue;
                if (line[0] == '>')
                {
                    if (buffer.Length > 0)
                        sequences.Add(new Sequence(label, buffer.ToString()));
                    buffer.Clear();
                    label = line[1..];
                }
                else
                {
                    buffer.Append(line);
                }
            }
            if (buffer.Length > 0)
                sequences.Add(new Sequence(label, buffer.ToString()));
            return sequences;
        }

        #endregion

        #region the program

        private int Pipeline(string inputPath, string templateListPath, string dashUrl, bool slice, double filter, double equivalenceThreshold, double equivalenceScale, double blosumAlpha, long minimumSegmentLength, long equivalenceLookaround)
        {
            var sequences = new List<Sequence>();
            if (inputPath != "")
            {
                sequences = ParseFasta(ReadFile(inputPath));
                if (sequences.Count > SequenceLimit)
                    throw Fatal("Number of sequences greater than sequence limit of " + SequenceLimit.ToString(CultureInfo.InvariantCulture) + ".");
            }
            string templateList = "";
            if (templateListPath != "")
            {
                Println("Using local template list from " + templateListPath);
                var tb = new StringBuilder();
                int n = 0;
                foreach (string raw in MafftDashGo.ScanLines(ReadFile(templateListPath)))
                {
                    n++;
                    string line = raw.Trim(' ', '\t', '\n', '\v', '\f', '\r');
                    if (line == "")
                        continue;
                    var split = line.Split("||");
                    if (split.Length != 3)
                        throw Fatal("Line " + n.ToString(CultureInfo.InvariantCulture) + " contains wrong number of fields.");
                    int start = GoAtoi(split[1]);
                    int end = GoAtoi(split[2]);
                    tb.Append("{\"StatusCode\":-1,\"StatusMessage\":\"\",\"ID\":").Append(JsonString(split[0])).Append(",\"Start\":").Append(start.ToString(CultureInfo.InvariantCulture)).Append(",\"End\":").Append(end.ToString(CultureInfo.InvariantCulture)).Append("}\n");
                }
                templateList = tb.ToString();
            }
            else if (inputPath != "")
            {
                Println("Building query for template selection.");
                var request = new StringBuilder();
                for (int i = 0; i < sequences.Count; i++)
                {
                    string label = i.ToString(CultureInfo.InvariantCulture);
                    if (sequences[i].Label != "")
                        label = sequences[i].Label;
                    request.Append('>').Append(label).Append('\n').Append(sequences[i].Text).Append('\n');
                }
                Println("Sending query for template selection...");
                var response = HttpQuery("POST", DashUrlChainSearch(dashUrl), request);
                templateList = response.Body;
                Println("Waiting for response from server...");
            }

            var dashInputs = new List<Input>();
            var idMap = new HashSet<string>(StringComparer.Ordinal);
            foreach (string line in MafftDashGo.ScanLines(templateList))
            {
                var v = Decode(line, "RESTSearch", SearchFields);
                if (I(v, "StatusCode") != -1)
                    throw Fatal("{" + I(v, "StatusCode").ToString(CultureInfo.InvariantCulture) + " " + S(v, "StatusMessage") + " " + S(v, "ID") + " " + I(v, "Start").ToString(CultureInfo.InvariantCulture) + " " + I(v, "End").ToString(CultureInfo.InvariantCulture) + "}");
                var input = new Input { PdbId = S(v, "ID"), Start = I(v, "Start"), End = I(v, "End") };
                input.FullId = input.PdbId + "||" + input.Start.ToString(CultureInfo.InvariantCulture) + "||" + input.End.ToString(CultureInfo.InvariantCulture);
                if (idMap.Add(input.FullId))
                    dashInputs.Add(input);
            }
            dashInputs.Sort((x, y) => string.CompareOrdinal(x.FullId, y.FullId));

            // split the chains into domains
            var domainIds = new List<string>();
            var seenDomain = new HashSet<string>(StringComparer.Ordinal);
            for (int i = 0; i < dashInputs.Count; i++)
            {
                if (i % 25 == 0)
                    Println("Querying DASH for domains - [" + (i * 100 / dashInputs.Count).ToString(CultureInfo.InvariantCulture) + "%]");
                var input = dashInputs[i];
                input.Hat3Index = i;
                input.Domains = GetChainDomains(dashUrl, input);
                foreach (var d in input.Domains)
                    if (seenDomain.Add(d.DomainId))
                        domainIds.Add(d.DomainId);
            }
            Println("Querying DASH for domains - [100%]");

            _sequencesWritten = true;
            _hat3Written = true;

            // the sequences and the self-alignments
            for (int i = 0; i < dashInputs.Count; i++)
            {
                if (i % 25 == 0)
                    Println("Querying DASH for sequences - [" + (i * 100 / dashInputs.Count).ToString(CultureInfo.InvariantCulture) + "%]");
                var input = dashInputs[i];
                var alignment = GetChainSelfAlignment(dashUrl, input.PdbId);
                if (slice)
                    alignment = SliceAlignment(alignment, input.Start, input.End, input.Start, input.End);
                input.Sequence = alignment.Prims1;
                _sequencesFile.Append(">DASH_").Append(input.FullId).Append('\n').Append(alignment.Prims1).Append('\n');
            }
            Println("Querying DASH for sequences - [100%]");

            // the alignments of the domain pairs, in batches
            var alignmentMap = new Dictionary<string, Alignment>(StringComparer.Ordinal);
            var requestBody = new StringBuilder();
            int alignmentCount = 0, chunkIndex = 0;
            long numberOfDomains = domainIds.Count;
            long numberOfDomainAlignments = numberOfDomains * (numberOfDomains - 1) / 2;
            for (int x = 0; x < domainIds.Count; x++)
            {
                for (int y = x + 1; y < domainIds.Count; y++)
                {
                    requestBody.Append(domainIds[x]).Append('_').Append(domainIds[y]).Append('\n');
                    alignmentCount++;
                    if (alignmentCount >= AlignmentLimit)
                    {
                        long currentProgress = (long)chunkIndex * AlignmentLimit;
                        Println("Downloading alignments - [" + (currentProgress * 100 / numberOfDomainAlignments).ToString(CultureInfo.InvariantCulture) + "%]");
                        DownloadAlignments(dashUrl, requestBody, alignmentMap);
                        chunkIndex++;
                        alignmentCount = 0;
                        requestBody.Clear();
                    }
                }
            }
            if (alignmentCount > 0)
            {
                long currentProgress = (long)chunkIndex * AlignmentLimit;
                Println("Downloading alignments - [" + (currentProgress * 100 / numberOfDomainAlignments).ToString(CultureInfo.InvariantCulture) + "%]");
                DownloadAlignments(dashUrl, requestBody, alignmentMap);
            }
            Println("Downloading alignments - [100%]");

            // the alignments of the chains
            long numberOfChains = dashInputs.Count;
            long numberOfChainAlignments = numberOfChains * (numberOfChains - 1) / 2;
            alignmentCount = 0;
            for (int x = 0; x < dashInputs.Count; x++)
            {
                for (int y = x + 1; y < dashInputs.Count; y++)
                {
                    ct.ThrowIfCancellationRequested();
                    if (alignmentCount % AlignmentLimit == 0)
                        Println("Combining domain alignments - [" + ((long)alignmentCount * 100 / numberOfChainAlignments).ToString(CultureInfo.InvariantCulture) + "%]");
                    alignmentCount++;
                    CombinePair(dashInputs[x], dashInputs[y], alignmentMap, blosumAlpha, equivalenceThreshold, equivalenceScale, minimumSegmentLength, equivalenceLookaround);
                }
            }
            Println("Combining domain alignments - [100%]");

            Println("Filtering structural restraint(hat3) file...");
            FilterSequencesAndHat3(filter);

            Println("Combining original sequences with DASH sequences...");
            var dashSequences = ParseFasta(_sequencesFile.ToString());
            var final = new StringBuilder();
            foreach (var s in dashSequences)
                final.Append('>').Append(s.Label).Append('\n').Append(s.Text).Append('\n');
            foreach (var s in sequences)
                final.Append('>').Append(s.Label).Append('\n').Append(s.Text).Append('\n');
            _sequencesFile.Clear().Append(final);

            Println("------------------");
            Println("Ready to run MAFFT:");
            Println("  mafft --seedtable " + _hat3Path + " --localpair --maxiterate 100 " + _sequencesPath);
            return 0;
        }

        private static string JsonString(string s)
        {
            var sb = new StringBuilder("\"");
            foreach (char c in s)
            {
                switch (c)
                {
                    case '"': sb.Append("\\\""); break;
                    case '\\': sb.Append("\\\\"); break;
                    case '\n': sb.Append("\\n"); break;
                    case '\r': sb.Append("\\r"); break;
                    case '\t': sb.Append("\\t"); break;
                    case '<': sb.Append("\\u003c"); break;
                    case '>': sb.Append("\\u003e"); break;
                    case '&': sb.Append("\\u0026"); break;
                    default:
                        if (c < 0x20)
                            sb.Append("\\u00").Append(((int)c).ToString("x2", CultureInfo.InvariantCulture));
                        else
                            sb.Append(c);
                        break;
                }
            }
            return sb.Append('"').ToString();
        }

        private static string DashUrlChainSearch(string url) => url + "chain_search_sequence?limit=5";

        private void DownloadAlignments(string dashUrl, StringBuilder body, Dictionary<string, Alignment> map)
        {
            var response = HttpQuery("POST", dashUrl + "domain_alignments?format=JSON", body);
            foreach (string line in MafftDashGo.ScanLines(response.Body))
            {
                var alignment = ParseDomainAlignment(line);
                if (alignment.StatusCode == -1)
                    map[alignment.Id1 + "_" + alignment.Id2] = alignment;
            }
        }

        private Alignment ParseDomainAlignment(string json)
        {
            var v = Decode(json, "RESTAlignment", AlignmentFields);
            var a = new Alignment
            {
                StatusCode = I(v, "StatusCode"), StatusMessage = S(v, "StatusMessage"), Score = I(v, "SCORE"), Id1 = S(v, "ID1"), Id2 = S(v, "ID2"), Prims1 = S(v, "PRIMS1"), Secos1 = S(v, "SECOS1"), Prims2 = S(v, "PRIMS2"),
                Secos2 = S(v, "SECOS2"), Equivalence = S(v, "EQUIVALENCE"), LowSimilarity = v.TryGetValue("LOWSIMILARITY", out var ls) && (bool)ls,
            };
            if (a.StatusCode == -1)
            {
                a.Prims1 = ReplaceNonStandardResidues(a.Prims1);
                a.Prims2 = ReplaceNonStandardResidues(a.Prims2);
            }
            else if (a.StatusCode == 17)
            {
                a.LowSimilarity = true;
            }
            else
            {
                NonFatal(a.ToString());
            }
            return a;
        }

        private List<Domain> GetChainDomains(string dashUrl, Input input)
        {
            var unique = new Dictionary<string, Domain>(StringComparer.Ordinal);
            var order = new List<string>();
            var response = HttpQuery("GET", dashUrl + "domains?format=JSON&filter=pdbid=" + input.PdbId, null);
            foreach (string line in MafftDashGo.ScanLines(response.Body))
            {
                var v = Decode(line, "RESTDomain", DomainFields);
                var domain = new Domain
                {
                    StatusCode = I(v, "StatusCode"), StatusMessage = S(v, "StatusMessage"), DomainId = S(v, "DomainID"), PdbId = S(v, "PDBID"), Length = I(v, "Length"), Sequence = S(v, "Sequence"), Segments = S(v, "Segments"),
                    ResidueNumbers = S(v, "ResidueNumbers"), Start = I(v, "Start"), End = I(v, "End"), SliceStart = I(v, "SliceStart"), SliceEnd = I(v, "SliceEnd"),
                };
                if (domain.StatusCode != -1)
                    throw Fatal(domain.ToString());
                domain.ResidueNumberInts = ParseResidueNumbers(domain.ResidueNumbers);
                foreach (int residueNumber in domain.ResidueNumberInts)
                {
                    if (residueNumber >= input.Start && residueNumber <= input.End && !unique.ContainsKey(domain.DomainId))
                    {
                        unique[domain.DomainId] = domain;
                        order.Add(domain.DomainId);
                    }
                }
            }
            return order.Select(id => unique[id]).ToList();
        }

        private Alignment GetChainSelfAlignment(string dashUrl, string pdbId)
        {
            var response = HttpQuery("GET", dashUrl + "chains?format=JSON&filter=pdbid=" + pdbId, null);
            var v = Decode(response.Body, "RESTChain", ChainFields);
            if (I(v, "StatusCode") != -1)
                throw Fatal("{" + string.Join(" ", I(v, "StatusCode").ToString(CultureInfo.InvariantCulture), S(v, "StatusMessage"), S(v, "PDBID"), S(v, "DepositionDate"), S(v, "Sequence"), I(v, "Length").ToString(CultureInfo.InvariantCulture)) + "}");
            string sequence = S(v, "Sequence");
            var a = new Alignment { Id1 = S(v, "PDBID"), Id2 = S(v, "PDBID"), Prims1 = ReplaceNonStandardResidues(sequence) };
            a.Prims2 = a.Prims1;
            a.Secos1 = new string(' ', sequence.Length);
            a.Secos2 = a.Secos1;
            a.Equivalence = new string('9', sequence.Length);
            return a;
        }

        private (string Prims, int StartIndex, int EndIndex) DummyPrims(string prims, int start, int end)
        {
            var bytes = new char[prims.Length];
            Array.Fill(bytes, '-');
            int startIndex = -1, endIndex = -1, count = 0;
            for (int i = 0; i < prims.Length; i++)
            {
                if (count > end)
                    break;
                if (prims[i] != '-')
                    count++;
                if (prims[i] != '-' && count >= start && count <= end)
                    bytes[i] = prims[i];
                if (count == start && startIndex == -1)
                    startIndex = i;
                if (count == end && endIndex == -1)
                    endIndex = i;
            }
            return (new string(bytes), startIndex, endIndex + 1);
        }

        private Alignment SliceAlignment(Alignment alignment, int queryStart, int queryEnd, int subjectStart, int subjectEnd)
        {
            alignment = alignment.Copy();
            var (newQuery, startIndex, endIndex) = DummyPrims(alignment.Prims1, queryStart, queryEnd);
            var (newSubject, subjectStartIndex, subjectEndIndex) = DummyPrims(alignment.Prims2, subjectStart, subjectEnd);
            alignment.Prims1 = newQuery;
            alignment.Prims2 = newSubject;
            if (subjectStartIndex < startIndex)
                startIndex = subjectStartIndex;
            if (subjectEndIndex > endIndex)
                endIndex = subjectEndIndex;
            if (startIndex < 0 || endIndex < startIndex || endIndex > alignment.Prims1.Length || endIndex > alignment.Equivalence.Length || endIndex > alignment.Secos1.Length)
                throw new InvalidOperationException("dash_client panics: slice bounds out of range [" + startIndex.ToString(CultureInfo.InvariantCulture) + ":" + endIndex.ToString(CultureInfo.InvariantCulture) + "] (the template range does not fit the chain).");
            alignment.Prims1 = alignment.Prims1[startIndex..endIndex];
            alignment.Prims2 = alignment.Prims2[startIndex..endIndex];
            alignment.Secos1 = alignment.Secos1[startIndex..endIndex];
            alignment.Secos2 = alignment.Secos2[startIndex..endIndex];
            alignment.Equivalence = alignment.Equivalence[startIndex..endIndex];
            var eq = new char[alignment.Equivalence.Length];
            for (int i = 0; i < alignment.Prims1.Length; i++)
                eq[i] = alignment.Prims1[i] != '-' && alignment.Prims2[i] != '-' ? alignment.Equivalence[i] : '0';
            alignment.Equivalence = new string(eq);
            int score = 0;
            foreach (char c in eq)
            {
                if (c < '0' || c > '9')
                    throw Fatal("strconv.Atoi: parsing " + MafftDashGo.Quote(c.ToString()) + ": invalid syntax");
                score += c - '0';
            }
            alignment.Score = score;
            return alignment;
        }

        #endregion

        #region combining

        private void CombinePair(Input a, Input b, Dictionary<string, Alignment> alignmentMap, double blosumAlpha, double threshold, double scale, long minimumSegmentLength, long lookaround)
        {
            int sizeA = a.Sequence.Length, sizeB = b.Sequence.Length;
            var matrix = new double[sizeA][];
            for (int i = 0; i < sizeA; i++)
                matrix[i] = new double[sizeB];
            bool lowSimilarity = true;
            for (int x = 0; x < sizeA; x++)
            {
                for (int y = 0; y < sizeB; y++)
                {
                    double blosum = MafftDashBlosum.Score(a.Sequence[x], b.Sequence[y]);
                    if (blosum > 0)
                    {
                        blosum = blosum / MafftDashBlosum.Max * 9.999;
                        matrix[x][y] = blosum * blosumAlpha;
                    }
                }
            }
            foreach (var domainA in a.Domains)
            {
                foreach (var domainB in b.Domains)
                {
                    string id = domainA.DomainId + "_" + domainB.DomainId;
                    bool exist = alignmentMap.TryGetValue(id, out var alignment);
                    if (!exist)
                    {
                        id = domainB.DomainId + "_" + domainA.DomainId;
                        exist = alignmentMap.TryGetValue(id, out alignment);
                        if (exist)
                        {
                            alignment = alignment!.Copy();
                            alignment.Reverse();
                        }
                    }
                    if (!exist)
                        continue;
                    lowSimilarity = false;
                    int indexA = -1, indexB = -1;
                    for (int i = 0; i < alignment!.Prims1.Length; i++)
                    {
                        if (alignment.Prims1[i] != '-')
                            indexA++;
                        if (alignment.Prims2[i] != '-')
                            indexB++;
                        if (alignment.Prims1[i] != '-' && alignment.Prims2[i] != '-')
                        {
                            if (indexA >= domainA.ResidueNumberInts.Length || indexB >= domainB.ResidueNumberInts.Length || i >= alignment.Equivalence.Length)
                                throw new InvalidOperationException("dash_client panics: index out of range (the alignment of " + alignment.Id1 + " and " + alignment.Id2 + " has more residues than the domain).");
                            int matrixIndexA = domainA.ResidueNumberInts[indexA] - a.Start;
                            int matrixIndexB = domainB.ResidueNumberInts[indexB] - b.Start;
                            var (equivalence, error) = MafftDashGo.ParseFloatChar(alignment.Equivalence[i]);
                            if (error != null)
                                throw Fatal(error);
                            if (matrixIndexA >= 0 && matrixIndexA < sizeA && matrixIndexB >= 0 && matrixIndexB < sizeB)
                                matrix[matrixIndexA][matrixIndexB] = equivalence;
                        }
                    }
                }
            }
            var aligned = MafftDashRealign.AlignMatrix(matrix);
            var prims1 = new char[aligned.Count];
            var prims2 = new char[aligned.Count];
            var eqc = new char[aligned.Count];
            Array.Fill(prims1, '-');
            Array.Fill(prims2, '-');
            Array.Fill(eqc, '0');
            for (int i = 0; i < aligned.Count; i++)
            {
                int indexA = (int)aligned[i][0], indexB = (int)aligned[i][1];
                if (indexA != -1 && indexB != -1)
                    eqc[i] = ((int)aligned[i][2]).ToString(CultureInfo.InvariantCulture)[0];
                if (indexA != -1)
                    prims1[i] = a.Sequence[indexA];
                if (indexB != -1)
                    prims2[i] = b.Sequence[indexB];
            }
            if (!lowSimilarity)
                OutputAlignmentHat3(a.Hat3Index, b.Hat3Index, new string(prims1), new string(prims2), new string(eqc), threshold, scale, minimumSegmentLength, lookaround);
        }

        private void OutputAlignmentHat3(int queryIndex, int templateIndex, string query, string template, string equivalenceString, double threshold, double scale, long minimumSegmentLength, long lookaround)
        {
            int n = query.Length;
            var equivalences = new double[n];
            var mask = new bool[n];
            for (int i = 0; i < n; i++)
            {
                var (equivalence, error) = MafftDashGo.Atoi(equivalenceString[i].ToString());
                if (error != null)
                    throw Fatal(error);
                double e = equivalence;
                if (e >= threshold)
                {
                    e = (e - threshold + 1) / (9 - threshold + 1) * 9.0;
                    e = e * scale;
                    equivalences[i] = e;
                }
            }
            int lastZeroIndex = -1;
            int lastIndex = n - 1;
            for (int x = 0; x < n; x++)
            {
                double e = equivalences[x];
                if (e <= 0)
                {
                    int length, startIndex;
                    if (lastZeroIndex == -1)
                    {
                        length = x;
                        startIndex = 0;
                    }
                    else
                    {
                        length = x - lastZeroIndex - 1;
                        startIndex = lastZeroIndex + 1;
                    }
                    if (length >= minimumSegmentLength)
                        for (; startIndex < x; startIndex++)
                            mask[startIndex] = true;
                    lastZeroIndex = x;
                }
                else if (x == lastIndex)
                {
                    int length, startIndex;
                    if (lastZeroIndex == -1)
                    {
                        length = n;
                        startIndex = 0;
                    }
                    else
                    {
                        length = x - lastZeroIndex;
                        startIndex = lastZeroIndex + 1;
                    }
                    if (length >= minimumSegmentLength)
                        for (; startIndex <= x; startIndex++)
                            mask[startIndex] = true;
                }
            }
            int queryI = -1, templateI = -1;
            var lines = new List<string>();
            for (int i = 0; i < n; i++)
            {
                if (query[i] != '-')
                    queryI++;
                if (template[i] != '-')
                    templateI++;
                if (mask[i])
                {
                    double windowed = AverageOverWindow(equivalences, i, lookaround);
                    lines.Add(queryIndex.ToString(CultureInfo.InvariantCulture) + " " + templateIndex.ToString(CultureInfo.InvariantCulture) + " 1 " + FormatF5(windowed) + " " + queryI.ToString(CultureInfo.InvariantCulture) + " "
                        + queryI.ToString(CultureInfo.InvariantCulture) + " " + templateI.ToString(CultureInfo.InvariantCulture) + " " + templateI.ToString(CultureInfo.InvariantCulture) + " k");
                }
            }
            if (lines.Count > 0)
                _hat3File.Append(string.Join("\n", lines)).Append('\n');
        }

        /// <summary><c>fmt.Sprintf("%0.5f", x)</c>.</summary>
        private static string FormatF5(double x)
            => double.IsNaN(x) ? "NaN" : double.IsPositiveInfinity(x) ? "+Inf" : double.IsNegativeInfinity(x) ? "-Inf" : x.ToString("F5", CultureInfo.InvariantCulture);

        private static double AverageOverWindow(double[] equivalences, int index, long lookaround)
        {
            if (lookaround == 0)
                return equivalences[index];
            long start = index - lookaround;
            if (start < 0)
                start = 0;
            long end = index + lookaround + 1;
            if (end > equivalences.Length)
                end = equivalences.Length;
            double total = 0.0, count = 0.0;
            for (long i = start; i < end; i++)
            {
                double e = equivalences[i];
                if (e > 0)
                {
                    total += e;
                    count += 1.0;
                }
            }
            return total / count;
        }

        private void FilterSequencesAndHat3(double minimumAlignmentPercent)
        {
            var data = new List<Sequence>();
            var seqLines = MafftDashGo.ScanLines(_sequencesFile.ToString());
            for (int i = 0; i < seqLines.Count; i++)
            {
                string id = seqLines[i].Trim(' ', '\t', '\n', '\v', '\f', '\r')[1..];
                string sequence = i + 1 < seqLines.Count ? seqLines[i + 1].Trim(' ', '\t', '\n', '\v', '\f', '\r') : "";
                i++;
                data.Add(new Sequence(id, sequence));
            }
            var hatLines = MafftDashGo.ScanLines(_hat3File.ToString());
            var idMap = new Dictionary<int, List<int>>();
            int previousQuery = -1, previousSubject = -1;
            foreach (string raw in hatLines)
            {
                string line = raw.Trim(' ', '\t', '\n', '\v', '\f', '\r');
                if (line == "")
                    continue;
                var fields = line.Split([' ', '\t', '\n', '\v', '\f', '\r'], StringSplitOptions.RemoveEmptyEntries);
                int query = GoAtoi(fields[0]);
                int subject = GoAtoi(fields[1]);
                if (query != previousQuery || subject != previousSubject)
                {
                    if (!idMap.TryGetValue(query, out var l1))
                        idMap[query] = l1 = [];
                    l1.Add(subject);
                    if (!idMap.TryGetValue(subject, out var l2))
                        idMap[subject] = l2 = [];
                    l2.Add(query);
                    previousQuery = query;
                    previousSubject = subject;
                }
            }
            foreach (var kv in idMap)
                data[kv.Key].Label += "||" + kv.Value.Count.ToString(CultureInfo.InvariantCulture);
            int cutoff = (int)(idMap.Count * minimumAlignmentPercent / 100.0);
            var filtered = new HashSet<int>();
            foreach (var kv in idMap)
            {
                if (kv.Value.Count >= cutoff)
                {
                    filtered.Add(kv.Key);
                    foreach (int subject in kv.Value)
                        if (idMap[subject].Count >= cutoff)
                            filtered.Add(subject);
                }
            }
            var existing = filtered.OrderBy(x => x).ToList();
            var oldNew = new Dictionary<int, int>();
            for (int n = 0; n < existing.Count; n++)
                oldNew[existing[n]] = n;
            var newHat3 = new StringBuilder();
            foreach (string raw in hatLines)
            {
                var fields = raw.Trim(' ', '\t', '\n', '\v', '\f', '\r').Split([' ', '\t', '\n', '\v', '\f', '\r'], StringSplitOptions.RemoveEmptyEntries);
                int query = GoAtoi(fields[0]);
                int subject = GoAtoi(fields[1]);
                if (oldNew.TryGetValue(query, out int nq) && oldNew.TryGetValue(subject, out int ns))
                {
                    fields[0] = nq.ToString(CultureInfo.InvariantCulture);
                    fields[1] = ns.ToString(CultureInfo.InvariantCulture);
                    newHat3.Append(string.Join(" ", fields)).Append('\n');
                }
            }
            var newSequences = new StringBuilder();
            foreach (int old in existing)
                newSequences.Append('>').Append(data[old].Label).Append('\n').Append(data[old].Text).Append('\n');
            _sequencesFile.Clear().Append(newSequences);
            _hat3File.Clear().Append(newHat3);
        }

        #endregion
    }
}
