using System.Security.Cryptography;
using System.Text;
using System.Text.Json;
using System.Text.RegularExpressions;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ALIGN-MULTI-001 (B09 WP117, F663 ff.): the runs of the script <c>mafft</c> that the port refused before and now does as the program does, against the installed Debian mafft 7.505-1
/// (<c>scripts/alignment/generate_mafft_wp117_oracle.py</c>, <c>mafft_wp117_oracle.jsonl.gz</c>): X-INS-i with its external aligners, the wrappers of DAFS and McCaskill with threads, --merge with numbers behind the table,
/// --dash with --add*, --retree 0 with --keeplength / --mapout, --blastpair (no BLAST in the installation) with model options, --weighti 0, the interactive questions, <c>--man</c> and numbers beyond int (atoi keeps their
/// low 32 bits). The groups recorded twice add --sp --add with '=', guide trees of --treein (long first line, nodes that name the sequence 0, sequences left out), empty sequences with --memsavetree, --scoreout,
/// --sparsepickup, --anchors with short lines, numbers far behind the table of --merge, --codonscore files that set no amino acid, --mpi (the script's mpiscript is not in the package) and --blastpair with BLAST supplied
/// (dndblast: blastall, formatdb). The groups made from listed seeds are the runs that the inventory of the refusals reached: --add --smoothing with the message "hit[i].end", rows behind the buffers of the FFT
/// (--treein), --sparsepickup with a reused --treein (disttbfast killed), --parttree with huge penalties (splittbfast killed, "okashii", "Input sequences must be aligned"), references without residues (addsingle killed),
/// --adjustdirectionaccurately with empty sequences (makedirectionlist killed), --maxiterate without any residue, --memsave with a row left empty, and the number options given nan / inf / huge values.
/// The programs that no package has, and blastall / formatdb, are stand-ins whose answers the oracle records; the tests replay them.
/// </summary>
[TestFixture]
[Parallelizable(ParallelScope.Children)]
[Category("Alignment")]
[Category("ALIGN-MULTI-001")]
public class SequenceAligner_MafftScriptPorts_Tests
{
    private static readonly Lazy<List<JsonElement>> Oracle = new(() =>
    {
        using var stream = TestDataResource.Open("Seqeron.Genomics.Tests.TestData.Alignment.mafft_wp117_oracle.jsonl") ?? throw new InvalidOperationException("oracle resource missing: mafft_wp117_oracle.jsonl");
        using var reader = new StreamReader(stream, Encoding.UTF8);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            using var doc = JsonDocument.Parse(line);
            rows.Add(doc.RootElement.Clone());
        }

        return rows;
    });

    private static IEnumerable<JsonElement> Of(string group) => Oracle.Value.Where(r => r.GetProperty("group").GetString() == group);

    [TestCase("xinsi", 240)]
    [TestCase("wrapper", 80)]
    [TestCase("merge", 80)]
    [TestCase("dash", 60)]
    [TestCase("add", 90)]
    [TestCase("wizard", 80)]
    [TestCase("man", 20)]
    [TestCase("atoi", 220)]
    [TestCase("equals", 240)]
    [TestCase("treefile", 240)]
    [TestCase("zeronode", 240)]
    [TestCase("emptyseq", 225)]
    [TestCase("scores", 240)]
    [TestCase("pickup", 240)]
    [TestCase("anchors", 240)]
    [TestCase("mergefar", 240)]
    [TestCase("lefttree", 237)]
    [TestCase("codon", 28)]
    [TestCase("mpi", 240)]
    [TestCase("blast", 338)]
    [TestCase("smoothing", 240)]
    [TestCase("longrow", 240)]
    [TestCase("pickcrash", 240)]
    [TestCase("splitcrash", 240)]
    [TestCase("splitsingle", 240)]
    [TestCase("splitaligned", 240)]
    [TestCase("emptyref", 240)]
    [TestCase("direction", 240)]
    [TestCase("noresidue", 240)]
    [TestCase("memsave", 240)]
    [TestCase("numopt", 240)]
    public void Run_Equals_TheInstalledScript(string group, int count)
    {
        var cases = Of(group).ToList();
        Assert.That(cases, Has.Count.EqualTo(count), "the recorded runs of the group");
        var failures = cases.AsParallel().WithDegreeOfParallelism(2).Select(Compare).Where(f => f != null).ToList();
        Assert.That(failures, Is.Empty, string.Join("\n", failures.Take(10)));
    }

    [Test]
    public void MissingProgramsOfTheInstallation_AreNamed()
    {
        var man = Assert.Throws<NotSupportedException>(() => MafftProgram.Run(["--man"]));
        Assert.That(man!.Message, Does.Contain("MafftInstallation.Man"));

        // the questions answered with an option that needs a shell (a redirection)
        var terminal = new ScriptedTerminal("/tmp", ["in.fa", "out.txt", "1", "1", "--quiet > other", "y", ""]);
        var files = new Dictionary<string, string> { ["in.fa"] = ">a\nACGT\n>b\nACGA\n" };
        var shell = Assert.Throws<NotSupportedException>(() => MafftProgram.Run([], MafftInstallation.Debian with { Terminal = terminal }, files));
        Assert.That(shell!.Message, Does.Contain("MafftInstallation.Shell"));
    }

    /// <summary>The library call of <c>--blastpair</c> gives the alignment of the script when the same programs are supplied, and names them when they are not.</summary>
    [Test]
    public void Blast_LibraryCall_EqualsTheInstalledScript_AndNamesTheMissingPrograms()
    {
        var r = Of("blast").First(x => x.GetProperty("args").GetArrayLength() == 1 && x.GetProperty("rc").GetInt32() == 0 && x.GetProperty("input").GetString()!.Count(c => c == '>') >= 4);
        static List<string> Records(string fasta) => fasta.Split('>', StringSplitOptions.RemoveEmptyEntries).Select(x => string.Concat(x.Split('\n')[1..])).ToList();
        var sequences = Records(r.GetProperty("input").GetString()!);
        var options = new MafftOptions { PairLibrary = MafftPairLibrary.Blast, BlastPrograms = new RecordedBlast(r.GetProperty("blast")) };

        var aligned = SequenceAligner.MultipleAlignMafft(sequences, options);

        Assert.That(aligned.AlignedSequences, Is.EqualTo(Records(r.GetProperty("out").GetString()!)).IgnoreCase);
        var missing = Assert.Throws<NotSupportedException>(() => SequenceAligner.MultipleAlignMafft(sequences, options with { BlastPrograms = null }));
        Assert.That(missing!.Message, Does.Contain("IBlastPrograms"));
    }

    [Test]
    public void WithoutATerminal_TheQuestionsFailAsAwkDoes()
    {
        var result = MafftProgram.Run([]);
        Assert.Multiple(() =>
        {
            Assert.That(result.ExitCode, Is.Zero);
            Assert.That(result.Stdout, Is.Empty);
            // recorded with setsid (no controlling terminal): the script ends with the message of awk and status 0
            Assert.That(result.Stderr, Is.EqualTo("awk: cannot open \"/dev/tty\" for output (No such device or address)\n"));
        });
    }

    // ---------------------------------------------------------------------------------------------- the replay of one recorded run

    private static Dictionary<string, string> Map(JsonElement r, string name) => r.GetProperty(name).EnumerateObject().ToDictionary(p => p.Name, p => p.Value.GetString()!);

    private static string? Text(JsonElement e) => e.ValueKind == JsonValueKind.Null ? null : e.GetString();

    /// <summary>The process id of a message of the shell about a killed program and the name of the temporary directory differ from run to run.</summary>
    private static string Norm(string s) => Regex.Replace(Regex.Replace(s, "(line \\d+: ) *(\\d+|<pid>)( Segm| Abort)", "$1<pid>$3"), "cannot stat '[^']*/mafft\\.\\w{10}/", "cannot stat '/tmp/mafft.XXXXXXXXXX/");

    /// <summary>The refusals of damage of the heap that runs of the oracle reach: the output of FOLDALIGN without the alignment of a pair; a node of a tree of <c>--treein</c> that two later nodes
    /// take; a second node, or a sequence behind a node "0 1", of a tree that names the sequence 0; a block of dndblast that lies behind its sequence (made from the lines of the hit before when a query has no hit); a degenerate
    /// tree of splittbfast that names sequences more often than its arrays hold.</summary>
    private static readonly string[] HeapRefusals = ["pairlocalalign -H writes", "is a child of two later nodes", "names the sequence 0", "after a node \"0 1\"", "lies outside the arrays of the alignment", "more members than the arrays of pairalign hold", "the tree order of splittbfast overruns"];

    private static string? Compare(JsonElement r)
    {
        string id = r.GetProperty("id").GetString()!;
        var args = r.GetProperty("args").EnumerateArray().Select(a => a.GetString()!).ToList();
        var files = Map(r, "files");
        files["in.fa"] = r.GetProperty("input").GetString()!;
        int rc = r.GetProperty("rc").GetInt32();
        string expectedOut = r.GetProperty("out").GetString()!;
        string expectedErr = r.GetProperty("err").GetString()!;
        ScriptedTerminal? terminal = null;
        MafftInstallation installation = Installation(r);
        if (r.TryGetProperty("tty", out var answers))
        {
            terminal = new ScriptedTerminal(r.GetProperty("pwd").GetString()!, answers.EnumerateArray().Select(Text).ToList());
            installation = installation with { Terminal = terminal };
        }

        if (r.TryGetProperty("blast", out var blast))
            installation = installation with { Blast = new RecordedBlast(blast) };
        bool noInput = terminal != null || r.TryGetProperty("man", out _);
        MafftProgramResult result;
        try
        {
            using var limit = new CancellationTokenSource(TimeSpan.FromMinutes(2));
            result = MafftProgram.Run(noInput ? args : [.. args, "in.fa"], installation, files, null, limit.Token);
        }
        catch (NotSupportedException e) when (HeapRefusals.Any(m => e.Message.Contains(m, StringComparison.Ordinal)))
        {
            // the program damages its heap here and glibc or the kernel kills it, with a text that depends on the heap: the port refuses, and the recorded run must have been killed
            bool killed = rc == 1 && expectedOut.Length == 0 && (expectedErr.Contains("Segmentation fault", StringComparison.Ordinal) || expectedErr.Contains("Aborted", StringComparison.Ordinal));
            return killed ? null : id + " " + string.Join(' ', args) + ": refused, but the program was not killed";
        }

        var wrong = new List<string>();
        if (r.TryGetProperty("errSha256", out var sha256))
        {
            // dndblast prints two debugging lines for every column of every hit: the record keeps the standard error without them, and the SHA-256 of all of it
            var (withoutDebug, sha) = DebugLines(result.Stderr);
            if (sha != sha256.GetString())
                wrong.Add("SHA-256 of the standard error");
            result = result with { Stderr = withoutDebug };
        }

        if (result.ExitCode != rc)
            wrong.Add($"exit status {result.ExitCode} instead of {rc}");
        if (result.Stdout != expectedOut)
            wrong.Add("standard output");
        // the worker threads of the wrappers report their jobs in any order
        if (!r.TryGetProperty("anyerr", out _) && Norm(result.Stderr) != Norm(expectedErr))
            wrong.Add("standard error");
        if (!result.Files.OrderBy(k => k.Key, StringComparer.Ordinal).SequenceEqual(Map(r, "outfiles").OrderBy(k => k.Key, StringComparer.Ordinal)))
            wrong.Add("files " + string.Join(",", result.Files.Keys));
        if (terminal != null && terminal.Screen != r.GetProperty("ttyout").GetString())
            wrong.Add("terminal text");
        return wrong.Count == 0 ? null : id + " " + string.Join(' ', args) + ": " + string.Join(", ", wrong);
    }

    /// <summary>The standard error of a run of dndblast as the oracle records it (the home directory, the process id and the addresses of <c>%p</c> replaced): without the debugging lines, and the SHA-256 of all of it.</summary>
    private static (string WithoutDebugLines, string Sha256) DebugLines(string stderr)
    {
        string full = stderr.Replace((Environment.GetEnvironmentVariable("HOME") ?? "") + "/tmp/", "HOME/tmp/", StringComparison.Ordinal);
        full = Regex.Replace(full, "localhompt = 0x[0-9a-f]+", "localhompt = 0x0");
        full = Regex.Replace(full, "(line \\d+: ) *(\\d+|<pid>)( Segm| Abort)", "$1<pid>$3");
        string sha = Convert.ToHexStringLower(SHA256.HashData(Encoding.UTF8.GetBytes(full)));
        return (Regex.Replace(full, "^(In in while loop|pt = ., ., st=\\d)\n", "", RegexOptions.Multiline), sha);
    }

    /// <summary>blastall and formatdb, answering with what the stand-ins answered in the recorded run.</summary>
    private sealed class RecordedBlast : IBlastPrograms
    {
        private readonly Dictionary<(string Database, bool Nucleotide), string> _format = new();
        private readonly Dictionary<(string Database, string Query, bool Nucleotide), MafftProgramResult> _search = new();

        internal RecordedBlast(JsonElement calls)
        {
            foreach (var c in calls.EnumerateArray())
            {
                if (c[0].GetString() == "fd")
                    _format[(c[1].GetString()!, c[2].GetBoolean())] = c[3].GetString()!;
                else
                    _search[(c[1].GetString()!, c[2].GetString()!, c[3].GetBoolean())] = new MafftProgramResult(c[4].GetInt32(), c[5].GetString()!, c[6].GetString()!, new Dictionary<string, string>());
            }
        }

        public string FormatDatabase(string databaseFasta, bool nucleotide) => _format[(databaseFasta, nucleotide)];

        public MafftProgramResult Search(string databaseFasta, string queryFasta, bool nucleotide) => _search[(databaseFasta, queryFasta, nucleotide)];
    }

    private static MafftInstallation Installation(JsonElement r)
    {
        var installation = MafftInstallation.Debian;
        switch (r.GetProperty("group").GetString())
        {
            case "man":
                return installation with { Man = path => new MafftProgramResult(3, "man: 1 argument(s): " + path + "\n", "note on stderr\n", new Dictionary<string, string>()) };
            case "dash":
                var recorded = SequenceAligner_MafftDash_Tests.Data.Value.Exchanges;
                return MafftInstallation.WithDash(new SearchOfAnyQuery(r.GetProperty("dash").EnumerateArray().Select(i => recorded[i.GetString()!]).ToList()));
            case "xinsi" or "wrapper":
                return ExternalPrograms(r, installation);
            default:
                return installation;
        }
    }

    /// <summary>The programs of the extensions, answering with what the stand-ins answered in the recorded run.</summary>
    private static MafftInstallation ExternalPrograms(JsonElement r, MafftInstallation installation)
    {
        var mx = r.TryGetProperty("canned_mx", out var m) ? m.EnumerateObject().ToDictionary(p => p.Name, p => p.Value.GetString()!) : new();
        var cf = r.TryGetProperty("canned_cf", out var c) ? c.EnumerateObject().ToDictionary(p => p.Name, p => Text(p.Value)) : new();
        var scarna = new Dictionary<string, string?>();
        var dafs = new Dictionary<string, string?>();
        var predicted = new Dictionary<string, string?>();
        var lara = new Dictionary<string, (string? Output, int Status)>();
        var foldalign = new Dictionary<string, string?>();
        if (r.TryGetProperty("pair", out var calls))
        {
            foreach (var call in calls.EnumerateArray())
            {
                switch (call[0].GetString())
                {
                    case "sa": scarna[call[1].GetString() + "\u0001" + call[2].GetString()] = Text(call[3]); break;
                    case "da": dafs[call[1].GetString() + "\u0001" + call[2].GetString()] = Text(call[3]); break;
                    case "dp": predicted[call[1].GetString()!] = Text(call[2]); break;
                    case "la": lara[call[1].GetString() + "\u0001" + call[2].GetString() + call[3].GetBoolean()] = (Text(call[4]), call[5].GetInt32()); break;
                    case "fo": foldalign[string.Join(' ', call[1].EnumerateArray().Select(x => x.GetString())) + "\u0001" + call[2].GetString()] = Text(call[3]); break;
                    default: throw new InvalidOperationException("unknown record");
                }
            }
        }

        static T Recorded<T>(Dictionary<string, T> answers, string key) => answers.TryGetValue(key, out var v) ? v : throw new InvalidOperationException("the run has no answer for this call");
        static string Answer(string? v) => v ?? throw new ArgumentException("the program failed");
        return installation with
        {
            Mxscarna = true,
            Dafs = true,
            DafsMafftInterface = true,
            Contrafold = true,
            MxscarnaPredictor = q => Recorded(mx, q),
            ContrafoldPredictor = (q, _) => Answer(Recorded(cf, q)),
            MxscarnaAligner = (bpp, q) => Answer(Recorded(scarna, bpp + "\u0001" + q)),
            DafsAligner = (bpp, q) => Answer(Recorded(dafs, bpp + "\u0001" + q)),
            DafsPredictor = q => Answer(Recorded(predicted, q)),
            Lara = (input, parameters, slara) =>
            {
                var (output, status) = Recorded(lara, input + "\u0001" + parameters + slara);
                return status != 0 ? throw new ArgumentException("the program failed") : output;
            },
            Foldalign = (options, input) => Answer(Recorded(foldalign, options.Trim() + "\u0001" + input)),
        };
    }

    /// <summary>The recorded DASH service; the search for a query of this run answers with the recorded answer of the search.</summary>
    private sealed class SearchOfAnyQuery(List<SequenceAligner_MafftDash_Tests.Exchange> exchanges) : IDashService
    {
        private readonly SequenceAligner_MafftDash_Tests.Replay _replay = new(exchanges);

        public DashHttpResponse Send(DashHttpRequest request, CancellationToken cancellationToken)
        {
            if (!request.Url.Contains("chain_search_sequence", StringComparison.Ordinal))
                return _replay.Send(request, cancellationToken);
            var search = exchanges.First(x => x.Path.Contains("chain_search_sequence", StringComparison.Ordinal) && x.Status == 200);
            return new DashHttpResponse(search.Status, search.ResponseBody);
        }

        public void Wait(TimeSpan delay, CancellationToken cancellationToken)
        {
            // the recorded service answered at once
        }
    }

    private sealed class ScriptedTerminal(string directory, List<string?> answers) : IMafftTerminal
    {
        private readonly StringBuilder _screen = new();
        private int _next;

        internal string Screen => _screen.ToString();

        public string WorkingDirectory => directory;

        public void Write(string text) => _screen.Append(text);

        public string? ReadLine() => _next < answers.Count ? answers[_next++] : throw new InvalidOperationException("no more answers");
    }
}
