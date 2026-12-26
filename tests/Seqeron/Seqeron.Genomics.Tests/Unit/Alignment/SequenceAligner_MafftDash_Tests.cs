using System.Text;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ALIGN-MULTI-001 (audit A2-19c-dash, B09 WP88, F379): <c>mafft --dash</c> and the program it calls, the Go client <c>dash_client</c> of MAFFT 7.505 (<c>core/dash_client.go</c>), against the third run of the Docker package <c>handoff/A2-19c-dash</c>
/// (the upstream source of MAFFT 7.505 built with <c>DASH_CLIENT = dash_client</c>, linux/amd64; <c>scripts/alignment/convert_dash_returned.py</c>, <c>mafft_dash_oracle.jsonl.gz</c>): 127 runs of <c>mafft --dash ...</c> and 37 runs of the client alone, every
/// HTTP exchange of the client with the real DASH server logged by a proxy (4 210 exchanges, 427 distinct ones). The server is the injected <see cref="IDashService"/>: the tests answer from the log (<see cref="Replay"/>), the library never opens a connection.
/// Part 4 of the package (B09 WP91, F382) adds 100 runs of <c>mafft --dash</c> with 20 more option lines and 36 runs of the client with 12 flag sets (2 828 exchanges; 512 distinct ones in all, 345 runs): the ids <c>mafft4/...</c> and <c>clientflags/...</c>.
/// <list type="bullet">
/// <item>The client alone (35 runs) and <c>mafft --dash</c> (the script: <c>dashin</c>, the call, the renaming of the templates, <c>hat3.seed</c> as the pair library of the iterative refinement, the removal of the templates from the output with <c>--originalseqonly</c>)
/// equal the programs in return code, standard output, standard error and every file, byte for byte.</item>
/// <item>The server is not deterministic: the same query gets the templates in another order (the client sorts them) and from time to time other templates; that is why the tests replay the log of the SAME run and never compare two runs with each other.
/// A run is refused (with its proof) where the program does not end (a status that is not 200 is retried for ever: the 5 sets of <c>--dashserver</c> without the final slash, 404; the two sets whose request for the structural alignments the server never answered) or
/// where the server's answers were not logged (the 45 runs that talked to <c>sysimm.org</c> without the proxy: replayed from the log of the sibling run of the same set, 39 equal, the 6 others differ by the server only).</item>
/// </list>
/// </summary>
[TestFixture]
[Parallelizable(ParallelScope.Children)]
[Category("Alignment")]
[Category("ALIGN-MULTI-001")]
public class SequenceAligner_MafftDash_Tests
{
    internal sealed record Exchange(string Id, string Method, string Path, string RequestBody, int Status, string ContentType, string ResponseBody);

    internal sealed record RunCase(string Id, string Group, string Kind, string[] Args, string Input, Dictionary<string, string> Files, int Rc, string Stdout, string Stderr, Dictionary<string, string> Out, string[] ExchangeIds,
        bool Replay, string Why, string Set, string Line, string Program);

    internal sealed class Oracle
    {
        internal Dictionary<string, Exchange> Exchanges { get; } = new();

        internal List<RunCase> Runs { get; } = new();

        internal List<Exchange> Of(RunCase c) => c.ExchangeIds.Select(i => Exchanges[i]).ToList();
    }

    internal static readonly Lazy<Oracle> Data = new(() =>
    {
        using var stream = TestDataResource.Open("Seqeron.Genomics.Tests.TestData.Alignment.mafft_dash_oracle.jsonl") ?? throw new InvalidOperationException("oracle resource missing: mafft_dash_oracle.jsonl");
        using var reader = new StreamReader(stream, Encoding.UTF8);
        var o = new Oracle();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0)
                continue;
            using var doc = JsonDocument.Parse(line);
            var r = doc.RootElement;
            string Str(string name) => r.GetProperty(name).GetString()!;
            Dictionary<string, string> Map(string name) => r.GetProperty(name).EnumerateObject().ToDictionary(p => p.Name, p => p.Value.GetString()!);
            if (Str("k") == "x")
            {
                o.Exchanges[Str("id")] = new Exchange(Str("id"), Str("m"), Str("u"), Str("q"), r.GetProperty("s").GetInt32(), Str("ct"), Str("r"));
            }
            else
            {
                o.Runs.Add(new RunCase(Str("id"), Str("g"), Str("kind"), r.GetProperty("args").EnumerateArray().Select(a => a.GetString()!).ToArray(), Str("input"), Map("files"), r.GetProperty("rc").GetInt32(), Str("stdout"), Str("stderr"), Map("out"),
                    r.GetProperty("x").EnumerateArray().Select(x => x.GetString()!).ToArray(), r.GetProperty("replay").GetBoolean(), Str("why"), r.TryGetProperty("set", out var set) ? set.GetString()! : "", r.TryGetProperty("line", out var ln) ? ln.GetString()! : "", r.TryGetProperty("program", out var pr) ? pr.GetString()! : "dash_client"));
            }
        }
        return o;
    });

    /// <summary>The server of a test: answers each request from the exchanges of one logged run, in the order of the log (a request that was answered twice - 599 of the proxy, then 200 - gets the two answers in turn). The Go program takes the domains of a chain from a map, in
    /// random order, so the lines of a request for the structural alignments of domain pairs come in any order: those are answered line by line from the logged answers (a pair in either orientation).</summary>
    internal sealed class Replay(List<Exchange> exchanges) : IDashService
    {
        private readonly bool[] _used = new bool[exchanges.Count];
        private Dictionary<string, string>? _pairLines;

        internal List<(string Method, string Path, string Body)> Requests { get; } = new();

        internal int Waits { get; private set; }

        private static string PathOf(string url)
        {
            int i = url.IndexOf("/dash/", StringComparison.Ordinal);
            return i < 0 ? url : url[i..];
        }

        public DashHttpResponse Send(DashHttpRequest request, CancellationToken cancellationToken)
        {
            string path = PathOf(request.Url);
            Requests.Add((request.Method, path, request.Body));
            for (int i = 0; i < exchanges.Count; i++)
            {
                var e = exchanges[i];
                if (!_used[i] && e.Method == request.Method && e.Path == path && e.RequestBody == request.Body)
                {
                    _used[i] = true;
                    return new DashHttpResponse(e.Status, e.ResponseBody);
                }
            }
            if (request.Method == "POST" && path.Contains("domain_alignments", StringComparison.Ordinal) && request.Body.Length > 0)
            {
                _pairLines ??= BuildPairLines();
                var wanted = request.Body.Split('\n', StringSplitOptions.RemoveEmptyEntries);
                if (wanted.All(_pairLines.ContainsKey))
                    return new DashHttpResponse(200, string.Concat(wanted.Select(w => _pairLines[w] + "\n")));
            }
            throw new InvalidOperationException("the log has no answer for: " + request.Method + " " + path + " (body of " + request.Body.Length + " bytes)");
        }

        public void Wait(TimeSpan delay, CancellationToken cancellationToken) => Waits++;

        private Dictionary<string, string> BuildPairLines()
        {
            var map = new Dictionary<string, string>();
            foreach (var e in exchanges.Where(x => x.Status == 200 && x.Path.Contains("domain_alignments", StringComparison.Ordinal)))
            {
                foreach (string l in e.ResponseBody.Split('\n', StringSplitOptions.RemoveEmptyEntries))
                {
                    using var doc = JsonDocument.Parse(l);
                    if (!doc.RootElement.TryGetProperty("ID1", out var id1) || !doc.RootElement.TryGetProperty("ID2", out var id2))
                        continue;
                    string a = id1.GetString()!, b = id2.GetString()!;
                    map[a + "_" + b] = l;
                    map.TryAdd(b + "_" + a, l);
                }
            }
            return map;
        }
    }

    private static IEnumerable<RunCase> Of(string group) => Data.Value.Runs.Where(r => r.Group == group);

    public static IEnumerable<TestCaseData> ClientRuns() => Data.Value.Runs.Where(r => r.Kind == "client" && r.Replay && r.Id.StartsWith("client/", StringComparison.Ordinal)).Select(r => new TestCaseData(r.Id).SetArgDisplayNames(r.Id));

    public static IEnumerable<TestCaseData> ClientFlagRuns() => Data.Value.Runs.Where(r => r.Id.StartsWith("clientflags/", StringComparison.Ordinal)).Select(r => new TestCaseData(r.Id).SetArgDisplayNames(r.Id));

    public static IEnumerable<TestCaseData> MafftRuns() => Data.Value.Runs.Where(r => r.Kind == "mafft" && r.Replay).Select(r => new TestCaseData(r.Id).SetArgDisplayNames(r.Id));

    [Test]
    public void Oracle_Shape()
    {
        var o = Data.Value;
        Assert.Multiple(() =>
        {
            Assert.That(o.Exchanges, Has.Count.EqualTo(512), "distinct exchanges (run 3: 427, part 4: 85 more)");
            Assert.That(Of("client-ok").Count() + Of("client-ok-retry").Count() + Of("client-hang").Count(), Is.EqualTo(37), "direct runs of the client");
            Assert.That(Of("client-ok-retry").Count(), Is.EqualTo(7), "runs that contain an answer with a status that is not 200 (599 of the proxy) and the client sent again");
            Assert.That(Of("client-hang").Count(), Is.EqualTo(2), "killed by the timeout of 1800 s");
            Assert.That(o.Runs.Count(r => r.Kind == "mafft" && r.Id.StartsWith("mafft/", StringComparison.Ordinal)), Is.EqualTo(127), "runs of mafft --dash through the logging proxy");
            Assert.That(Of("mafft-ok").Count(), Is.EqualTo(105));
            Assert.That(Of("mafft-error").Count(), Is.EqualTo(11), "the programs after the structure step stop (illegal character, --merge, --nuc)");
            Assert.That(Of("mafft-client-error").Count(), Is.EqualTo(4), "the server answered an HTML page");
            Assert.That(Of("mafft-nucleotide").Count(), Is.EqualTo(2));
            Assert.That(Of("mafft-loop").Count(), Is.EqualTo(5));
            Assert.That(Of("live-unlogged").Count(), Is.EqualTo(45));
            Assert.That(o.Runs.Where(r => r.Group == "mafft-ok").Select(r => r.Line).Distinct().Count(), Is.GreaterThanOrEqualTo(14), "the option lines of the oracle");
            // part 4 (WP91, F382): 20 option lines on 5 sets, 12 flag sets of the client on 3 sets
            Assert.That(o.Runs.Count(r => r.Id.StartsWith("mafft4/", StringComparison.Ordinal)), Is.EqualTo(100));
            Assert.That(Of("p4-mafft-ok").Count(), Is.EqualTo(83));
            Assert.That(Of("p4-mafft-ok-retry").Count(), Is.EqualTo(3), "a 599 of the proxy inside the run");
            Assert.That(Of("p4-mafft-error").Count(), Is.EqualTo(12), "5 x --large, 5 x --memsavetree (the script's own stop), 2 x --merge with a sequence number that does not exist");
            Assert.That(Of("p4-mafft-segfault").Count(), Is.EqualTo(2), "--excludehomologs --merge: tbfast writes behind its table");
            Assert.That(o.Runs.Count(r => r.Id.StartsWith("clientflags/", StringComparison.Ordinal)), Is.EqualTo(36));
            Assert.That(Of("cf-ok").Count(), Is.EqualTo(25));
            Assert.That(Of("cf-ok-retry").Count(), Is.EqualTo(4));
            Assert.That(Of("cf-help").Count(), Is.EqualTo(3));
            Assert.That(Of("cf-flag-error").Count(), Is.EqualTo(3), "-bogus");
            Assert.That(Of("cf-fatal-retry").Count(), Is.EqualTo(1), "lookaround2.mix-00");
        });
    }

    private static readonly System.Text.RegularExpressions.Regex PairLine = new(@"^(.+?_\d{2,})_([0-9A-Za-z]{4}_.+)$", System.Text.RegularExpressions.RegexOptions.CultureInvariant);

    /// <summary>The requests as a sorted list; the lines of a request for domain pairs are put in order and each pair is written with its smaller domain first.</summary>
    private static List<string> Canonical(IEnumerable<(string Method, string Path, string Body)> requests)
    {
        string Line(string l)
        {
            var m = PairLine.Match(l);
            return m.Success && StringComparer.Ordinal.Compare(m.Groups[1].Value, m.Groups[2].Value) > 0 ? m.Groups[2].Value + "_" + m.Groups[1].Value : l;
        }
        return requests.Select(q => q.Method + " " + q.Path + " " + (q.Path.Contains("domain_alignments", StringComparison.Ordinal) ? string.Join("\n", q.Body.Split('\n').Select(Line).Order(StringComparer.Ordinal)) : q.Body)).Order(StringComparer.Ordinal).ToList();
    }

    [TestCaseSource(nameof(ClientRuns))]
    public void Client_EqualsTheProgram(string id)
    {
        var c = Data.Value.Runs.Single(r => r.Id == id);
        var service = new Replay(Data.Value.Of(c));
        var r = MafftDashClient.Run(c.Args, new Dictionary<string, string> { ["dashin"] = c.Input }, service);
        Assert.Multiple(() =>
        {
            Assert.That(r.ExitCode, Is.EqualTo(c.Rc));
            Assert.That(r.Stdout, Is.EqualTo(c.Stdout));
            Assert.That(r.Stderr, Is.EqualTo(c.Stderr));
            Assert.That(r.Files["dashsequences"], Is.EqualTo(c.Out["dashsequences"]));
            Assert.That(r.Files["hat3.seed"], Is.EqualTo(c.Out["hat3.seed"]));
            Assert.That(service.Requests, Has.Count.EqualTo(c.ExchangeIds.Length), "the number of requests");
            Assert.That(service.Waits, Is.Zero, "no transport failure in the log");
            // the same requests; the lines of a request for domain pairs come in another order and orientation (the program takes the domains of a chain from a Go map: random order; the logs of the same chain differ)
            Assert.That(Canonical(service.Requests.Select(q => (q.Method, q.Path, q.Body))), Is.EqualTo(Canonical(Data.Value.Of(c).Select(q => (q.Method, q.Path, q.RequestBody)))));
        });
    }

    [TestCaseSource(nameof(ClientFlagRuns))]
    public void ClientFlags_EqualTheProgram(string id)
    {
        // part 4 of the package (WP91, F382): the 12 flag sets of dash_client on 3 sets, run directly: the flag package of Go (usage text, status 2), the options that change the hat3 lines, the exchanges (a 599 of the proxy answered by a retry without body)
        var c = Data.Value.Runs.Single(r => r.Id == id);
        var service = new Replay(Data.Value.Of(c));
        var r = MafftDashClient.Run(c.Args, new Dictionary<string, string> { ["dashin"] = c.Input }, service, default, c.Program);
        Assert.Multiple(() =>
        {
            Assert.That(r.ExitCode, Is.EqualTo(c.Rc));
            Assert.That(r.Stdout, Is.EqualTo(c.Stdout));
            Assert.That(r.Stderr, Is.EqualTo(c.Stderr));
            Assert.That(r.Files.Keys.Order().ToArray(), Is.EqualTo(c.Out.Keys.Order().ToArray()), "the files written");
            foreach (var f in c.Out)
                Assert.That(r.Files[f.Key], Is.EqualTo(f.Value), f.Key);
            Assert.That(service.Requests, Has.Count.EqualTo(c.ExchangeIds.Length), "the number of requests");
            Assert.That(service.Waits, Is.Zero, "no transport failure in the log");
            Assert.That(Canonical(service.Requests.Select(q => (q.Method, q.Path, q.Body))), Is.EqualTo(Canonical(Data.Value.Of(c).Select(q => (q.Method, q.Path, q.RequestBody)))));
        });
    }

    [TestCaseSource(nameof(MafftRuns))]
    public void Mafft_EqualsTheProgram(string id)
    {
        var c = Data.Value.Runs.Single(r => r.Id == id);
        var service = new Replay(Data.Value.Of(c));
        var files = new Dictionary<string, string>(c.Files) { ["in.fa"] = c.Input };
        var r = MafftProgram.Run([.. c.Args, "in.fa"], MafftInstallation.WithDash(service), files);
        Assert.Multiple(() =>
        {
            Assert.That(r.ExitCode, Is.EqualTo(c.Rc));
            Assert.That(r.Stdout, Is.EqualTo(c.Stdout));
            Assert.That(r.Stderr, Is.EqualTo(c.Stderr));
            foreach (var f in c.Out)
                Assert.That(r.Files.GetValueOrDefault(f.Key), Is.EqualTo(f.Value), f.Key);
            Assert.That(service.Requests, Has.Count.EqualTo(c.ExchangeIds.Length), "the number of requests");
        });
    }

    [Test]
    public void LoopingRuns_AreRefusedWithProof()
    {
        // `--dashserver http://.../REST1.0` (no final slash): the client asks for /dash/REST1.0chain_search_sequence and the server answers 404. dash_client.go http_query lowers retry_count only when the transport fails, so a status that is not 200 is asked again for ever
        // (no pause, no message): the oracle runs ended with the timeout (rc 124, "Terminated"). The port sends the logged requests in the logged order and asks once more where the log ends; the exception is the replay's, a live service would be asked again and again like the program does.
        var runs = Of("mafft-loop").ToList();
        Assert.That(runs, Has.Count.EqualTo(5));
        foreach (var c in runs)
        {
            var logged = Data.Value.Of(c);
            Assert.That(logged.Select(e => e.Status), Is.All.EqualTo(404).Or.EqualTo(599), c.Id + ": 404 of the server (599: the proxy did not reach it)");
            Assert.That(logged.Select(e => e.Path), Is.All.EqualTo("/dash/REST1.0chain_search_sequence?limit=5"), c.Id);
            Assert.That(logged.Skip(1).Select(e => e.RequestBody), Is.All.Empty, c.Id + ": the retries carry no body (the buffer was read by the first attempt)");
            var service = new Replay(logged);
            var files = new Dictionary<string, string>(c.Files) { ["in.fa"] = c.Input };
            Assert.Throws<InvalidOperationException>(() => MafftProgram.Run([.. c.Args, "in.fa"], MafftInstallation.WithDash(service), files), c.Id);
            Assert.That(service.Requests, Has.Count.EqualTo(logged.Count + 1), c.Id);
            Assert.That(service.Requests.Take(logged.Count).Select(q => (q.Method, q.Path, q.Body)), Is.EqualTo(logged.Select(e => (e.Method, e.Path, e.RequestBody))), c.Id);
            Assert.That(service.Waits, Is.Zero, c.Id + ": no pause for a status that is not 200");
            Assert.That(c.Rc, Is.EqualTo(124), c.Id);
        }
    }

    [Test]
    public void HangingRuns_AreRefusedWithProof()
    {
        // mix-06 and mix-09 of the direct runs: a GET of chains was never answered within 1800 s (the proxy logs an exchange when the server answered; the client has no timeout of its own). The port sends the logged requests and then that GET.
        var runs = Of("client-hang").ToList();
        Assert.That(runs, Has.Count.EqualTo(2));
        foreach (var c in runs)
        {
            var logged = Data.Value.Of(c);
            var service = new Replay(logged);
            Assert.Throws<InvalidOperationException>(() => MafftDashClient.Run(c.Args, new Dictionary<string, string> { ["dashin"] = c.Input }, service), c.Id);
            Assert.That(service.Requests, Has.Count.EqualTo(logged.Count + 1), c.Id);
            Assert.That(logged.Select(e => (e.Method, e.Path, e.RequestBody)), Does.Not.Contain(service.Requests[^1]), c.Id + ": the request that has no logged answer");
            Assert.That(c.Rc, Is.EqualTo(124), c.Id);
            Assert.That(c.Stdout, Does.Contain("Querying DASH for sequences - [0%]").And.Not.Contain("Downloading alignments"), c.Id + ": the client stopped in the phase of the chains");
        }
    }

    [Test]
    public void UnloggedLiveRuns_ReplayedFromTheLoggedSibling()
    {
        // 45 runs talked to sysimm.org without the proxy (the default address; the first attempt of run 3): their exchanges were not logged. The same set was run through the proxy: replaying its log gives the same output where the server gave the same answers.
        // The 6 runs that differ differ by the server: lines "Retrying DASH request..." (the live connection failed, the client waited 10 s), other templates (names of the DASH| sequences), a status 21 for a request that the retry sent without body.
        int equal = 0, explained = 0;
        foreach (var c in Of("live-unlogged").Where(r => r.Line != "dash-default-address" || r.Rc == 0))
        {
            var sibling = Data.Value.Runs.Single(r => r.Id == "mafft/dash." + c.Set);
            var service = new Replay(Data.Value.Of(sibling));
            var files = new Dictionary<string, string>(c.Files) { ["in.fa"] = c.Input };
            var r = MafftProgram.Run([.. c.Args, "in.fa"], MafftInstallation.WithDash(service), files);
            if (r.ExitCode == c.Rc && r.Stdout == c.Stdout && r.Stderr == c.Stderr)
            {
                equal++;
                continue;
            }
            string StripRetries(string s) => s.Replace("Retrying DASH request...\n", "", StringComparison.Ordinal);
            string[] Names(string s) => s.Split('\n').Where(l => l.StartsWith(">DASH|", StringComparison.Ordinal)).Order(StringComparer.Ordinal).ToArray();
            bool onlyRetries = r.ExitCode == c.Rc && r.Stdout == c.Stdout && StripRetries(c.Stderr) == r.Stderr;
            bool otherTemplates = !Names(c.Stdout).SequenceEqual(Names(r.Stdout));
            bool serverError = c.Rc != 0 && c.Stderr.Contains("{21 Missing or malformed", StringComparison.Ordinal);
            Assert.That(onlyRetries || otherTemplates || serverError, Is.True, c.Id + ": the difference is not the server's");
            explained++;
        }
        Assert.That(equal, Is.EqualTo(39));
        Assert.That(explained, Is.EqualTo(6));
    }

    [Test]
    public void WithoutAService_TheScriptPrintsItsInstallText_AndNothingIsSent()
    {
        // an installation without dash_client (the Debian package, MafftInstallation.Debian): the text of the script, exit status 1, no service is involved
        var r = MafftProgram.Run(["--dash", "in.fa"], new Dictionary<string, string> { ["in.fa"] = ">a\nMQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG\n>b\nMQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG\n" });
        Assert.That(r.ExitCode, Is.EqualTo(1));
        Assert.That(r.Stderr, Does.Contain("== Install DASH client ====").And.Contain("DASH_CLIENT = dash_client"));
        Assert.That(r.Stdout, Is.Empty);
    }

    [TestCase("--seed s1.fa", "The combination of --seed and --dash is impossible at present.\n")]
    [TestCase("--seedtable tab.txt", "The combination of --seed and --dash is impossible at present.\n")]
    [TestCase("--anysymbol --seed s1.fa", "inputfile = orig\n3 x 13 - 13 p\nThe combination of --seed and --dash is impossible at present.\n")]
    [TestCase("--quiet --seedtable tab.txt", "")]
    public void DashWithSeed_StopsBeforeTheClientIsCalled_AsTheScriptDoes(string options, string expectedStderr)
    {
        // installed mafft 7.505-1 (the script stops at mafft.tmpl 2326, after replaceu, before dash_client is looked for): the same with a service installed - nothing is sent
        var files = new Dictionary<string, string>
        {
            ["in.fa"] = ">x1\nMKVLAGIVGLLAX\n>x2\nMRVLAAGIVGLLL\n>x3\nMRVLAAGIVGLLI\n",
            ["s1.fa"] = ">s1\nMKV-LAAGIVG\n>s2\nMKVALAAGIVG\n>s3\nMRVLL-AGIVG\n",
            ["tab.txt"] = "0 1 1 9.0 0 1 0 1 k\n",
        };
        var args = new List<string>(options.Split(' ')) { "--dash", "in.fa" };
        var service = new Replay([]);
        foreach (var installation in new[] { MafftInstallation.Debian, MafftInstallation.WithDash(service) })
        {
            var r = MafftProgram.Run(args, installation, files);
            Assert.That(r.ExitCode, Is.EqualTo(1));
            Assert.That(r.Stdout, Is.Empty);
            Assert.That(r.Stderr, Is.EqualTo(expectedStderr));
        }
        Assert.That(service.Requests, Is.Empty);
    }

    [Test]
    public void ServerWithoutAnswer_IsNeverContactedByTheLibrary()
    {
        // the only way to the network is an IDashService the caller supplies; the library has no implementation of it
        var assembly = typeof(MafftDashClient).Assembly;
        Assert.That(assembly.GetTypes().Where(t => typeof(IDashService).IsAssignableFrom(t) && !t.IsInterface), Is.Empty, "no implementation of IDashService in the library");
        Assert.That(assembly.GetReferencedAssemblies().Select(a => a.Name), Does.Not.Contain("System.Net.Http"), "the library does not reference the HTTP client");
    }

    private sealed class ScriptedService(Func<DashHttpRequest, DashHttpResponse> send) : IDashService
    {
        internal List<DashHttpRequest> Requests { get; } = new();

        internal int Waits { get; private set; }

        public DashHttpResponse Send(DashHttpRequest request, CancellationToken cancellationToken)
        {
            Requests.Add(request);
            return send(request);
        }

        public void Wait(TimeSpan delay, CancellationToken cancellationToken)
        {
            Assert.That(delay, Is.EqualTo(TimeSpan.FromSeconds(10)));
            Waits++;
        }
    }

    [Test]
    public void Client_TransportFailure_IsRetried12Times_ThenFatal()
    {
        // dash_client.go http_query: a failed connection counts, "Retrying DASH request..." and a pause of 10 s precede every next attempt (12 messages), then the fatal message and exit status 1
        var service = new ScriptedService(_ => throw new IOException("connection refused"));
        var r = MafftDashClient.Run(["-url", "http://x/dash/REST1.0/", "-i", "dashin"], new Dictionary<string, string> { ["dashin"] = ">a\nMKV\n" }, service);
        Assert.Multiple(() =>
        {
            Assert.That(r.ExitCode, Is.EqualTo(1));
            Assert.That(service.Requests, Has.Count.EqualTo(12));
            Assert.That(service.Waits, Is.EqualTo(12));
            Assert.That(service.Requests.Select(q => q.Body), Is.All.EqualTo(">a\nMKV\n"), "a request that never reached the server is sent with its whole body again");
            Assert.That(r.Stdout, Does.Contain("Querying from http://x/dash/REST1.0/\nBuilding query for template selection.\nSending query for template selection...\nRetrying DASH request...\n"));
            Assert.That(r.Stdout.Split("Retrying DASH request...").Length - 1, Is.EqualTo(12));
            Assert.That(r.Stderr, Is.EqualTo("----\nClient was unable to connect to DASH server after 12 retries.\nPlease check https://sysimm.org for information about possible maintenance.\nIf there is no scheduled maintenance occuring right now you may submit a bug report by contacting us at https://sysimm.org\n"));
        });
    }

    [Test]
    public void Client_StatusThatIsNot200_IsSentAgainAtOnce_WithoutBody()
    {
        int n = 0;
        var service = new ScriptedService(_ => ++n < 3 ? new DashHttpResponse(503, "busy") : new DashHttpResponse(200, ""));
        var r = MafftDashClient.Run(["-url", "http://x/", "-i", "dashin", "-sequences", "dashsequences", "-hat3", "hat3.seed"], new Dictionary<string, string> { ["dashin"] = ">a\nMKV\n" }, service);
        Assert.Multiple(() =>
        {
            Assert.That(r.ExitCode, Is.Zero, r.Stderr);
            Assert.That(service.Requests.Select(q => q.Body), Is.EqualTo(new[] { ">a\nMKV\n", "", "" }));
            Assert.That(service.Waits, Is.Zero);
            Assert.That(r.Stdout, Does.Not.Contain("Retrying"));
            Assert.That(r.Files["dashsequences"], Is.EqualTo(">a\nMKV\n"));
            Assert.That(r.Files["hat3.seed"], Is.Empty);
        });
    }

    [TestCase("<html>", "invalid character '<' looking for beginning of value")]
    [TestCase("", "unexpected end of JSON input")]
    [TestCase("{\"StatusCode\":-1 \"x\":1}", "invalid character '\"' after object key:value pair")]
    [TestCase("{\"StatusCode\" -1}", "invalid character '-' after object key")]
    [TestCase("{1:2}", "invalid character '1' looking for beginning of object key string")]
    [TestCase("[1 2]", "invalid character '2' after array element")]
    [TestCase("{\"a\":tru}", "invalid character '}' in literal true (expecting 'e')")]
    [TestCase("{\"a\":1.}", "invalid character '}' after decimal point in numeric literal")]
    [TestCase("{\"a\":-x}", "invalid character 'x' in numeric literal")]
    [TestCase("{\"a\":1e}", "invalid character '}' in exponent of numeric literal")]
    [TestCase("{\"a\":\"\\q\"}", "invalid character 'q' in string escape code")]
    [TestCase("{\"a\":\"\\u12G4\"}", "invalid character 'G' in \\u hexadecimal character escape")]
    [TestCase("{} x", "invalid character 'x' after top-level value")]
    [TestCase("{\"a\":\"\n\"}", "invalid character '\\n' in string literal")]
    [TestCase("{\"a\":1", "unexpected end of JSON input")]
    public void GoJson_SyntaxErrors_HaveTheTextsOfEncodingJson(string text, string expected)
    {
        // the texts of encoding/json (scanner.go) of Go 1.19, the version the oracle program was built with
        var result = MafftDashGo.SyntaxError(text);
        Assert.That(result, Is.EqualTo(expected));
    }

    [TestCase("12", 12, null)]
    [TestCase("-3", -3, null)]
    [TestCase("+4", 4, null)]
    [TestCase("", 0, "strconv.Atoi: parsing \"\": invalid syntax")]
    [TestCase("1a", 0, "strconv.Atoi: parsing \"1a\": invalid syntax")]
    [TestCase("99999999999999999999", 0, "strconv.Atoi: parsing \"99999999999999999999\": value out of range")]
    public void GoAtoi_Texts(string text, int value, string? error)
    {
        var (v, e) = MafftDashGo.Atoi(text);
        Assert.That(v, Is.EqualTo(value));
        Assert.That(e, Is.EqualTo(error));
    }

    [Test]
    public void Client_StructuralAlignmentsOfTwoDomains_GiveBlocksOfKindK()
    {
        // a small synthetic server: two templates of one query, one domain each; the structural alignment gives the equivalences 9 for the 8 aligned residues
        const string seq = "MKVLAAGIVG";
        string Domain(string id, string pdb) => "{\"StatusCode\":-1,\"StatusMessage\":\"\",\"DomainID\":\"" + id + "\",\"PDBID\":\"" + pdb + "\",\"Length\":10,\"Sequence\":\"" + seq + "\",\"Segments\":\"1-10\",\"ResidueNumbers\":\"1-10\"}\n";
        string Chain(string pdb) => "{\"StatusCode\":-1,\"StatusMessage\":\"\",\"PDBID\":\"" + pdb + "\",\"Sequence\":\"" + seq + "\",\"Length\":10}\n";
        string alignmentLine = "{\"StatusCode\":-1,\"StatusMessage\":\"\",\"ID1\":\"1AAA_A_01\",\"ID2\":\"1BBB_A_01\",\"SCORE\":90,\"PRIMS1\":\"" + seq + "\",\"PRIMS2\":\"" + seq + "\",\"SECOS1\":\"          \",\"SECOS2\":\"          \",\"EQUIVALENCE\":\"9999999999\"}\n";
        var service = new ScriptedService(r => r.Url switch
        {
            var u when u.EndsWith("chain_search_sequence?limit=5", StringComparison.Ordinal) => new DashHttpResponse(200, "{\"StatusCode\":-1,\"ID\":\"1BBB_A\",\"Start\":1,\"End\":10}\n{\"StatusCode\":-1,\"ID\":\"1AAA_A\",\"Start\":1,\"End\":10}\n"),
            var u when u.EndsWith("filter=pdbid=1AAA_A", StringComparison.Ordinal) && u.Contains("domains", StringComparison.Ordinal) => new DashHttpResponse(200, Domain("1AAA_A_01", "1AAA_A")),
            var u when u.EndsWith("filter=pdbid=1BBB_A", StringComparison.Ordinal) && u.Contains("domains", StringComparison.Ordinal) => new DashHttpResponse(200, Domain("1BBB_A_01", "1BBB_A")),
            var u when u.EndsWith("filter=pdbid=1AAA_A", StringComparison.Ordinal) => new DashHttpResponse(200, Chain("1AAA_A")),
            var u when u.EndsWith("filter=pdbid=1BBB_A", StringComparison.Ordinal) => new DashHttpResponse(200, Chain("1BBB_A")),
            var u when u.Contains("domain_alignments", StringComparison.Ordinal) => new DashHttpResponse(200, alignmentLine),
            _ => throw new InvalidOperationException(r.Url),
        });
        var res = MafftDashClient.Run(["-url", "http://x/", "-i", "dashin"], new Dictionary<string, string> { ["dashin"] = ">q\n" + seq + "\n" }, service);
        Assert.That(res.ExitCode, Is.Zero, res.Stderr);
        Assert.That(service.Requests.Select(q => q.Url.Replace("http://x/", "", StringComparison.Ordinal)), Is.EqualTo(new[]
        {
            "chain_search_sequence?limit=5", "domains?format=JSON&filter=pdbid=1AAA_A", "domains?format=JSON&filter=pdbid=1BBB_A", "chains?format=JSON&filter=pdbid=1AAA_A", "chains?format=JSON&filter=pdbid=1BBB_A", "domain_alignments?format=JSON",
        }), "the templates are sorted by name");
        Assert.That(service.Requests[0].Body, Is.EqualTo(">q\n" + seq + "\n"));
        Assert.That(service.Requests[5].Body, Is.EqualTo("1AAA_A_01_1BBB_A_01\n"));
        Assert.That(res.Files["hat3"], Is.EqualTo(string.Concat(Enumerable.Range(0, 10).Select(i => "0 1 1 9.00000 " + i + " " + i + " " + i + " " + i + " k\n"))));
        Assert.That(res.Files["dash_sequences.fa"], Is.EqualTo(">DASH_1AAA_A||1||10||1\n" + seq + "\n>DASH_1BBB_A||1||10||1\n" + seq + "\n>q\n" + seq + "\n"));
        Assert.That(res.Stdout, Does.EndWith("------------------\nReady to run MAFFT:\n  mafft --seedtable ./hat3 --localpair --maxiterate 100 ./dash_sequences.fa\n"));
    }
    [Test]
    public void SegfaultRuns_AreRefusedWithProof()
    {
        // --dash --excludehomologs --merge: the script renames the templates (>DASH| ) in the same pipeline that drops the homologs, so `grep -c '>DASH_'` counts 0, the templates are NOT put in front of the input, and hat3.seed (written for the numbering with the
        // templates) names sequences that the alignment does not have: tbfast writes behind its table (installed tbfast 7.505-1 under valgrind, same hat3.seed: "Invalid write of size 1 ... 0 bytes after a block of size 4"; installed mafft, three runs: the shell
        // message carries the process id 3163 / 3276 / 3390 - not reproducible text). The port refuses the table (undefined behaviour) after it sent the logged requests.
        var runs = Of("p4-mafft-segfault").ToList();
        Assert.That(runs, Has.Count.EqualTo(2));
        foreach (var c in runs)
        {
            Assert.That(c.Rc, Is.EqualTo(1));
            Assert.That(c.Stderr, Does.Match(@"line \d+: \d+ Segmentation fault"), c.Id + ": the process id is part of the text");
            Assert.That(c.Replay, Is.False);
            var service = new Replay(Data.Value.Of(c));
            var files = new Dictionary<string, string>(c.Files) { ["in.fa"] = c.Input };
            var ex = Assert.Throws<NotSupportedException>(() => MafftProgram.Run([.. c.Args, "in.fa"], MafftInstallation.WithDash(service), files), c.Id);
            Assert.That(ex!.Message, Does.Contain("undefined behaviour"));
            Assert.That(service.Requests, Has.Count.EqualTo(c.ExchangeIds.Length), c.Id);
        }
    }

    [Test]
    public void ClientRetryAfter599_SendsAnEmptyBody_AndTheRunEndsWithStatus21()
    {
        // lookaround2.mix-00 of part 4 (the proxy answered 599 after more than 300 s on the POST of chain_search_sequence; the client sent the POST again with an EMPTY body - http_query reads the buffer once - and the server answered the status 21 of an empty query):
        // the same defect that run 3 showed in family-01 / globin-pair, here fatal. Modelled exactly as recorded: the 599 is a response that is not 200, the retry has no pause and no message.
        var c = Data.Value.Runs.Single(r => r.Id == "clientflags/lookaround2.mix-00");
        var logged = Data.Value.Of(c);
        Assert.That(logged.Select(e => e.Status), Is.EqualTo(new[] { 599, 200 }));
        Assert.That(logged[0].RequestBody, Is.Not.Empty);
        Assert.That(logged[1].RequestBody, Is.Empty);
        Assert.That(logged[1].ResponseBody, Does.Contain("\"StatusCode\":21"));
        Assert.That(c.Rc, Is.EqualTo(1));
        Assert.That(c.Stderr, Is.EqualTo("----\n{21 Missing or malformed FASTA input in HTTP POST body.  0 0}\n"));
        var service = new Replay(logged);
        var r = MafftDashClient.Run(c.Args, new Dictionary<string, string> { ["dashin"] = c.Input }, service, default, c.Program);
        Assert.That(r.ExitCode, Is.EqualTo(1));
        Assert.That(service.Requests.Select(q => q.Body.Length > 0), Is.EqualTo(new[] { true, false }));
        Assert.That(service.Waits, Is.Zero);
    }

    [Test]
    public void GoFlagValues_EqualTheGoStandardLibrary()
    {
        // strconv.ParseInt(s, 0, 64) / ParseFloat(s, 64) / ParseBool as Go 1.24 of the machine gives them (scripts/alignment/gen_go_flagvalue_oracle.py, own Go program, 575 strings)
        using var stream = TestDataResource.Open("Seqeron.Genomics.Tests.TestData.Alignment.go_flagvalue_oracle.tsv") ?? throw new InvalidOperationException("oracle resource missing");
        using var reader = new StreamReader(stream, Encoding.UTF8);
        int n = 0;
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            var f = line.Split('\t');
            string input = JsonSerializer.Deserialize<string>(f[0])!;
            n++;
            // int
            var (iv, ie) = MafftDashGoFlags.ParseInt(input);
            string expectedInt = f[1];
            if (expectedInt.Contains(':', StringComparison.Ordinal))
            {
                var parts = expectedInt.Split(':');
                Assert.That(ie, Is.EqualTo(parts[0]), "int error of '" + input + "'");
                Assert.That(iv, Is.EqualTo(long.Parse(parts[1], System.Globalization.CultureInfo.InvariantCulture)), "int value of '" + input + "'");
            }
            else
            {
                Assert.That(ie, Is.Null, "int of '" + input + "'");
                Assert.That(iv, Is.EqualTo(long.Parse(expectedInt, System.Globalization.CultureInfo.InvariantCulture)), "int of '" + input + "'");
            }
            // float
            var (fv, fe) = MafftDashGoFlags.ParseFloat(input);
            string expectedFloat = f[2];
            string bits = expectedFloat;
            if (expectedFloat.Contains(':', StringComparison.Ordinal))
            {
                var parts = expectedFloat.Split(':');
                Assert.That(fe, Is.EqualTo(parts[0]), "float error of '" + input + "'");
                bits = parts[1];
            }
            else
            {
                Assert.That(fe, Is.Null, "float of '" + input + "'");
            }
            double expected = BitConverter.Int64BitsToDouble(unchecked((long)ulong.Parse(bits, System.Globalization.NumberStyles.HexNumber, System.Globalization.CultureInfo.InvariantCulture)));
            if (double.IsNaN(expected))
                Assert.That(double.IsNaN(fv), Is.True, "float NaN of '" + input + "'");
            else
                Assert.That(BitConverter.DoubleToInt64Bits(fv), Is.EqualTo(BitConverter.DoubleToInt64Bits(expected)), "float of '" + input + "'");
            // bool
            bool? b = MafftDashGoFlags.ParseBool(input);
            Assert.That(b is null ? "parse error" : b.Value ? "true" : "false", Is.EqualTo(f[3]), "bool of '" + input + "'");
        }
        Assert.That(n, Is.EqualTo(575));
    }

    [TestCase("-bogus", 2, "flag provided but not defined: -bogus\nUsage of dash_client:\n")]
    [TestCase("---x", 2, "bad flag syntax: ---x\nUsage of dash_client:\n")]
    [TestCase("-=x", 2, "bad flag syntax: -=x\nUsage of dash_client:\n")]
    [TestCase("-length x", 2, "invalid value \"x\" for flag -length: parse error\nUsage of dash_client:\n")]
    [TestCase("-length 9223372036854775808", 2, "invalid value \"9223372036854775808\" for flag -length: value out of range\nUsage of dash_client:\n")]
    [TestCase("-filter 1e999", 2, "invalid value \"1e999\" for flag -filter: value out of range\nUsage of dash_client:\n")]
    [TestCase("-alpha", 2, "flag needs an argument: -alpha\nUsage of dash_client:\n")]
    [TestCase("-slice=maybe", 2, "invalid boolean value \"maybe\" for -slice: parse error\nUsage of dash_client:\n")]
    [TestCase("-h", 0, "Usage of dash_client:\n")]
    public void ClientFlags_Mistakes_AreReportedLikeGoFlagPackage(string flags, int rc, string stderrStart)
    {
        // the messages and the status of flag.Parse (ExitOnError) of Go 1.24 on a program with the flags of dash_client (checked on the machine with an own program of the same flags); the oracle of part 4 has -bogus (3 runs)
        var service = new Replay([]);
        var r = MafftDashClient.Run(["-i", "dashin", .. flags.Split(' ')], new Dictionary<string, string> { ["dashin"] = ">a\nMKV\n" }, service);
        Assert.That(r.ExitCode, Is.EqualTo(rc));
        Assert.That(r.Stderr, Does.StartWith(stderrStart));
        Assert.That(r.Stderr, Does.Contain("  -alignments string\n    \tOutput path for raw alignments for debug purposes. (default \"./dash_alignments\")\n"));
        Assert.That(service.Requests, Is.Empty);
    }

    [TestCase("-length 0x1F -slice=false -help")]
    [TestCase("-length=1_000 -alpha=0x1p-2 -filter inf -help")]
    public void ClientFlags_ValidValues_AreAccepted(string flags)
    {
        var r = MafftDashClient.Run(["-i", "dashin", .. flags.Split(' ')], new Dictionary<string, string> { ["dashin"] = ">a\nMKV\n" }, new Replay([]));
        Assert.That(r.ExitCode, Is.Zero, r.Stderr);
        Assert.That(r.Stderr, Does.StartWith("  -alignments string"));
    }

    [Test]
    public void ClientFlags_DoubleMinus_EndsTheFlags()
    {
        // flag.Parse: "--" ends the flags; what follows is an argument (Go 1.24: `-- -length 3` leaves ["-length" "3"]); no -i: the text of the program without input
        var r = MafftDashClient.Run(["--", "-bogus", "-help"], new Dictionary<string, string>(), new Replay([]));
        Assert.That(r.ExitCode, Is.Zero);
        Assert.That(r.Stdout, Does.EndWith("Please submit a FASTA sequence file with -i or a template list with -templates.\n------------------\n"));
        Assert.That(r.Stderr, Does.StartWith("  -alignments string"));
    }
}
