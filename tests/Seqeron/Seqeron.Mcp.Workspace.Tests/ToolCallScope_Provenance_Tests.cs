// MCP-WORKSPACE-001 - Per-call provenance record: ToolCallScope, ProvenanceLog (JSONL), bio-rigor block
// (research-grade, alpha, not for clinical or diagnostic use)
//
// Evidence: docs/Evidence/MCP-WORKSPACE-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-WORKSPACE-001.md   (M25, M26, M29, M30, M31, S2; INV-10, INV-12, INV-13)
// Source:   W3C PROV-O https://www.w3.org/TR/prov-o/ (Activity used Entities; wasGeneratedBy; wasAssociatedWith)
//           IETF RFC 8785 JCS (control characters escaped, so a record occupies one line) https://www.rfc-editor.org/rfc/rfc8785
//           bio-rigor provenance block layout: .claude/skills/bio-rigor/reference/provenance-format.md
//           NIST FIPS 180-4 'abc' digest ba7816bf...15ad (input fixture)
//
// Block format assumed here (TestSpec M31 "hand-written expected block from provenance-format.md layout"; the part after the arrow
// follows the worked examples "<tool>(param=value, ...) -> key = value"): parameters sorted ordinally by name,
//   N) tool(p1=v1, p2=v2) → status = <status>, outputs = [path1, path2]
// then "Envelope: <limitations joined by '; ' | none guarded>" and a "Caveat:" line carrying the research-grade disclaimer.

using System.Text;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Mcp.Workspace.Tests.Helpers;
using static Seqeron.Mcp.Workspace.Tests.Helpers.WorkspaceOracleData;

namespace Seqeron.Mcp.Workspace.Tests;

[TestFixture]
public class ToolCallScope_Provenance_Tests
{
    private const string Abc = "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad";
    private const string Disclaimer = "Research-grade, alpha, not for clinical or diagnostic use.";

    private ScratchDirectory _scratch = null!;
    private string _rootDir = null!;
    private WorkspaceContext _ws = null!;

    [SetUp]
    public void SetUp()
    {
        _scratch = new ScratchDirectory();
        _rootDir = Path.Combine(_scratch.Base, "root");
        Directory.CreateDirectory(_rootDir);
        _ws = new WorkspaceContext(WorkspaceRoot.Open(_rootDir), "Seqeron.Mcp.Test", "9.9.9");
    }

    [TearDown]
    public void TearDown() => _scratch.Dispose();

    private string LogPath => Path.Combine(_rootDir, ".seqeron", "provenance.jsonl");

    private static ProvenanceRecord Hand(string id, string tool = "t", string status = "ok", string? error = null,
        IReadOnlyDictionary<string, string>? parameters = null, IReadOnlyList<FileHandle>? outputs = null, IReadOnlyList<string>? limitations = null) =>
        new("seqeron.provenance/test", id, "Seqeron.Mcp.Test", tool, "1.0.0",
            new DateTimeOffset(2026, 12, 23, 10, 0, 0, 123, TimeSpan.Zero).AddTicks(4567),
            new DateTimeOffset(2026, 12, 23, 10, 0, 1, 500, TimeSpan.Zero),
            new[] { new FileHandle("reads/s1.fq", 3, Abc) },
            parameters ?? new Dictionary<string, string> { ["k"] = "21" },
            ProvenanceHash.InputsHash(tool, "1.0.0", new[] { new FileHandle("reads/s1.fq", 3, Abc) }, parameters ?? new Dictionary<string, string> { ["k"] = "21" }),
            outputs ?? Array.Empty<FileHandle>(), status, error, limitations ?? Array.Empty<string>(), Disclaimer);

    private static void AssertSame(ProvenanceRecord actual, ProvenanceRecord expected, string why)
    {
        Assert.Multiple(() =>
        {
            Assert.That(actual.Schema, Is.EqualTo(expected.Schema), why + ": Schema");
            Assert.That(actual.Id, Is.EqualTo(expected.Id), why + ": Id");
            Assert.That(actual.Server, Is.EqualTo(expected.Server), why + ": Server");
            Assert.That(actual.Tool, Is.EqualTo(expected.Tool), why + ": Tool");
            Assert.That(actual.ToolVersion, Is.EqualTo(expected.ToolVersion), why + ": ToolVersion");
            Assert.That(actual.StartedAt, Is.EqualTo(expected.StartedAt), why + ": StartedAt (instant)");
            Assert.That(actual.EndedAt, Is.EqualTo(expected.EndedAt), why + ": EndedAt (instant)");
            Assert.That(actual.Inputs, Is.EqualTo(expected.Inputs), why + ": Inputs");
            Assert.That(actual.Parameters, Is.EquivalentTo(expected.Parameters), why + ": Parameters");
            Assert.That(actual.InputsHash, Is.EqualTo(expected.InputsHash), why + ": InputsHash");
            Assert.That(actual.Outputs, Is.EqualTo(expected.Outputs), why + ": Outputs");
            Assert.That(actual.Status, Is.EqualTo(expected.Status), why + ": Status");
            Assert.That(actual.Error, Is.EqualTo(expected.Error), why + ": Error");
            Assert.That(actual.Limitations, Is.EqualTo(expected.Limitations), why + ": Limitations");
            Assert.That(actual.Disclaimer, Is.EqualTo(expected.Disclaimer), why + ": Disclaimer");
        });
    }

    private static string[] LogLines(string path)
    {
        string text = File.ReadAllText(path, Encoding.UTF8);
        Assert.That(text, Does.EndWith("\n"), "every record line is newline-terminated (JSON Lines)");
        return text[..^1].Split('\n');
    }

    #region ToolCallScope - one record per call (INV-10)

    // M25 - one input (fixture abc), one output, two parameters, Complete() -> one record in the log with all fields
    [Test]
    public void Complete_AppendsOneRecord_WithInputsOutputsParameters()
    {
        _ws.Root.Write("reads/s1.fq", Fixture("abc").Bytes);
        _ws.Root.Write("out/k.txt", "kmers"u8);

        ProvenanceRecord record;
        FileHandle input, output;
        using (ProvenanceScopeHelper.Begin(_ws, "kmer_count", "1.0.0", out ToolCallScope call))
        {
            input = call.Input("reads/s1.fq");
            output = call.Output("out/k.txt");
            call.Param("k", "21").Param("mode", "exact").Limitation("k within guarded range 1-31");
            record = call.Complete();
        }
        IReadOnlyList<ProvenanceRecord> log = _ws.Provenance.Read();

        Assert.Multiple(() =>
        {
            Assert.That(log, Has.Count.EqualTo(1), "INV-10: exactly one record for the call (also after Dispose following Complete)");
            Assert.That(input.Sha256, Is.EqualTo(Fixture("abc").Sha256), "Input() returns the described handle (oracle digest of 'abc')");
            Assert.That(record.Tool, Is.EqualTo("kmer_count"), "tool (PROV-O Activity)");
            Assert.That(record.ToolVersion, Is.EqualTo("1.0.0"), "tool version");
            Assert.That(record.Server, Does.Contain("Seqeron.Mcp.Test"), "server identity (PROV-O Agent wasAssociatedWith)");
            Assert.That(record.Inputs, Is.EqualTo(new[] { input }), "inputs the Activity used (PROV-O used)");
            Assert.That(record.Inputs[0].Sha256, Is.EqualTo(Abc), "input digest equals the FIPS 180-4 'abc' digest");
            Assert.That(record.Outputs, Is.EqualTo(new[] { output }), "outputs wasGeneratedBy the Activity");
            Assert.That(record.Parameters, Is.EquivalentTo(new Dictionary<string, string> { ["k"] = "21", ["mode"] = "exact" }), "parameters, caller-formatted strings");
            Assert.That(record.Limitations, Is.EqualTo(new[] { "k within guarded range 1-31" }), "envelope note recorded");
            Assert.That(record.Status, Is.EqualTo("ok"), "status ok");
            Assert.That(record.Error, Is.Null, "no error");
            Assert.That(record.StartedAt, Is.LessThanOrEqualTo(record.EndedAt), "StartedAt <= EndedAt");
            Assert.That(record.Schema, Is.Not.Null.And.Not.Empty, "schema string present");
            Assert.That(record.Id, Is.Not.Null.And.Not.Empty, "record id present");
            Assert.That(record.InputsHash, Is.EqualTo(ProvenanceHash.InputsHash("kmer_count", "1.0.0", record.Inputs, record.Parameters)),
                "INV-11: inputsHash of the record = hash of tool, version, inputs, parameters");
            AssertSame(log[0], record, "record read back from the log");
        });
    }

    // M26 - Fail(ex) -> status failed with the message; exactly one record
    [Test]
    public void Fail_AppendsFailedRecord_WithMessage()
    {
        ProvenanceRecord record;
        using (ProvenanceScopeHelper.Begin(_ws, "t", "1", out ToolCallScope call))
            record = call.Fail(new InvalidOperationException("boom"));

        Assert.Multiple(() =>
        {
            Assert.That(record.Status, Is.EqualTo("failed"), "S16: a failed call still leaves a record");
            Assert.That(record.Error, Does.Contain("boom"), "error message recorded");
            Assert.That(_ws.Provenance.Read(), Has.Count.EqualTo(1), "INV-10: exactly one record (Dispose after Fail adds nothing)");
        });
    }

    // M26 - Dispose without Complete -> a failed record
    [Test]
    public void Dispose_WithoutComplete_AppendsFailedRecord()
    {
        using (ProvenanceScopeHelper.Begin(_ws, "abandoned", "1", out ToolCallScope call))
            call.Param("k", "21");

        IReadOnlyList<ProvenanceRecord> log = _ws.Provenance.Read();

        Assert.Multiple(() =>
        {
            Assert.That(log, Has.Count.EqualTo(1), "INV-10: every call leaves exactly one record, even when abandoned");
            Assert.That(log[0].Status, Is.EqualTo("failed"), "abandoned scope -> failed");
            Assert.That(log[0].Tool, Is.EqualTo("abandoned"), "tool of the abandoned call");
            Assert.That(log[0].Parameters["k"], Is.EqualTo("21"), "parameters set before the abandonment are kept");
        });
    }

    // M26 - cancellation exception -> status cancelled
    [TestCase(typeof(OperationCanceledException))]
    [TestCase(typeof(TaskCanceledException))]
    public void Fail_WithCancellation_RecordsCancelled(Type exceptionType)
    {
        var ex = (Exception)Activator.CreateInstance(exceptionType)!;
        ProvenanceRecord record;
        using (ProvenanceScopeHelper.Begin(_ws, "t", "1", out ToolCallScope call))
            record = call.Fail(ex);

        Assert.Multiple(() =>
        {
            Assert.That(record.Status, Is.EqualTo("cancelled"), "S2 / S3: a cancelled call is recorded as cancelled");
            Assert.That(_ws.Provenance.Read(), Has.Count.EqualTo(1), "exactly one record");
        });
    }

    // M26 - Complete followed by Dispose adds no second record; two calls give two records in call order
    [Test]
    public void TwoCalls_TwoRecords_InCallOrder()
    {
        using (ProvenanceScopeHelper.Begin(_ws, "first", "1", out ToolCallScope a)) a.Complete();
        using (ProvenanceScopeHelper.Begin(_ws, "second", "1", out ToolCallScope b)) b.Complete();

        Assert.That(_ws.Provenance.Read().Select(r => r.Tool), Is.EqualTo(new[] { "first", "second" }),
            "bio-rigor: the log lists tools in call order (provenance-format.md 'In order')");
    }

    // M30 - every record carries the three phrases (campaign rule), for ok, failed and abandoned calls
    [Test]
    public void EveryRecord_CarriesTheResearchGradeDisclaimer()
    {
        using (ProvenanceScopeHelper.Begin(_ws, "ok", "1", out ToolCallScope a)) a.Complete();
        using (ProvenanceScopeHelper.Begin(_ws, "bad", "1", out ToolCallScope b)) b.Fail(new InvalidOperationException("x"));
        using (ProvenanceScopeHelper.Begin(_ws, "abandoned", "1", out _)) { }

        IReadOnlyList<ProvenanceRecord> log = _ws.Provenance.Read();

        Assert.That(log, Has.Count.EqualTo(3), "three calls, three records");
        foreach (ProvenanceRecord r in log)
            Assert.Multiple(() =>
            {
                Assert.That(r.Disclaimer, Does.Contain("research-grade").IgnoreCase, $"{r.Tool}: INV-13 'research-grade'");
                Assert.That(r.Disclaimer, Does.Contain("alpha").IgnoreCase, $"{r.Tool}: INV-13 'alpha'");
                Assert.That(r.Disclaimer, Does.Contain("not for clinical or diagnostic use").IgnoreCase, $"{r.Tool}: INV-13 'not for clinical or diagnostic use'");
            });
    }

    #endregion

    #region ProvenanceLog - append-only JSON Lines (INV-12)

    // M29 - N appends: N lines, each one JSON object; '\n' and '\r' inside a value stay on one line; earlier bytes unchanged; Read(last: 2)
    [Test]
    public void Log_IsAppendOnlyJsonLines_OneRecordPerLine()
    {
        var log = _ws.Provenance;
        var written = new List<ProvenanceRecord>();
        for (int i = 0; i < 5; i++)
        {
            var p = new Dictionary<string, string> { ["k"] = "21", ["note"] = i == 2 ? "line1\nline2\r\nline3\u2028" : "plain" };
            written.Add(Hand("id" + i, parameters: p, outputs: new[] { new FileHandle($"out/{i}.txt", i, Abc) }));
            log.Append(written[i]);
        }
        string[] lines = LogLines(LogPath);
        byte[] before = File.ReadAllBytes(LogPath);
        log.Append(Hand("id5"));
        byte[] after = File.ReadAllBytes(LogPath);

        Assert.Multiple(() =>
        {
            Assert.That(lines, Has.Length.EqualTo(5), "S14 item 3 / INV-12: one line per record");
            foreach (string line in lines)
                Assert.That(JsonDocument.Parse(line).RootElement.ValueKind, Is.EqualTo(JsonValueKind.Object), "each line parses as one JSON object");
            Assert.That(lines[2], Does.Not.Contain("\r"), "control characters are escaped, so the record stays on one line (RFC 8785)");
            Assert.That(after.Take(before.Length), Is.EqualTo(before), "INV-12: earlier lines are byte-identical after another append (append-only)");
            Assert.That(after.Length, Is.GreaterThan(before.Length), "the new record was appended");
            IReadOnlyList<ProvenanceRecord> all = log.Read();
            Assert.That(all, Has.Count.EqualTo(6), "Read() returns all records");
            for (int i = 0; i < 5; i++) AssertSame(all[i], written[i], $"record {i} read back");
            IReadOnlyList<ProvenanceRecord> lastTwo = log.Read(last: 2);
            Assert.That(lastTwo.Select(r => r.Id), Is.EqualTo(new[] { "id4", "id5" }), "Read(last: 2) returns the last two in order");
            AssertSame(lastTwo[0], written[4], "Read(last: 2)[0]");
        });
    }

    // M29 - the parameter value with line breaks survives the round trip exactly
    [Test]
    public void Log_RoundTripsLineBreaksInValues()
    {
        string tricky = "a\nb\r\nc\u2028d\"e\\f\u0001";
        var rec = Hand("tricky", parameters: new Dictionary<string, string> { ["v"] = tricky });

        _ws.Provenance.Append(rec);

        Assert.Multiple(() =>
        {
            Assert.That(LogLines(LogPath), Has.Length.EqualTo(1), "one line despite embedded line breaks");
            Assert.That(_ws.Provenance.Read().Single().Parameters["v"], Is.EqualTo(tricky), "INV-12: a record read back equals the record written");
        });
    }

    // S2 - 8 threads x 50 Append -> 400 intact lines
    [Test]
    public void Log_ConcurrentAppends_KeepEveryLineIntact()
    {
        var log = _ws.Provenance;

        Parallel.For(0, 8, new ParallelOptions { MaxDegreeOfParallelism = 8 }, t =>
        {
            for (int i = 0; i < 50; i++) log.Append(Hand($"t{t}-{i}"));
        });
        string[] lines = LogLines(LogPath);

        Assert.Multiple(() =>
        {
            Assert.That(lines, Has.Length.EqualTo(400), "INV-12: thread-safe append, 8 x 50 = 400 lines");
            Assert.That(lines.All(l => JsonDocument.Parse(l).RootElement.ValueKind == JsonValueKind.Object), Is.True, "every line is an intact JSON object");
            Assert.That(log.Read().Select(r => r.Id).Distinct().Count(), Is.EqualTo(400), "all 400 distinct records present");
        });
    }

    #endregion

    #region Lone surrogates never reach a record (M39; defect D3)

    // M39 - Param rejects an unpaired surrogate at the point of entry, so Complete() can never fail inside the RFC 8785
    // canonicaliser and INV-10 ("every scope leaves exactly one record") cannot be broken by a late error.
    [Test]
    public void Param_WithALoneSurrogate_IsRejected_AndTheScopeStillLeavesOneRecord()
    {
        ArgumentException? nameFailure = null;
        ArgumentException? valueFailure = null;

        using (ProvenanceScopeHelper.Begin(_ws, "t", "1", out ToolCallScope call))
        {
            nameFailure = Assert.Throws<ArgumentException>(() => call.Param("\uD800", "1"));
            valueFailure = Assert.Throws<ArgumentException>(() => call.Param("p", "a\uDC00b"));
            call.Param("ok", "\U0001F600").Complete();
        }
        IReadOnlyList<ProvenanceRecord> log = _ws.Provenance.Read();

        Assert.Multiple(() =>
        {
            Assert.That(nameFailure!.Message, Does.Contain("surrogate"), "RFC 8785 3.2.2.2: a parameter name must be valid Unicode");
            Assert.That(valueFailure!.Message, Does.Contain("surrogate"), "and so must a parameter value");
            Assert.That(log, Has.Count.EqualTo(1), "INV-10: the scope still leaves exactly one record");
            Assert.That(log[0].Parameters, Is.EquivalentTo(new Dictionary<string, string> { ["ok"] = "\U0001F600" }),
                "only the accepted parameter was recorded; a paired surrogate is fine");
        });
    }

    #endregion

    #region Cross-process append and tolerant Read (M38; defects D2 / D12)

    // M38 - the append takes an *operating-system* lock, not just a process-wide one. DEC-1's whole premise is one
    // helper shared by eleven separate server executables, and INV-12 says each record is one line, so an append must
    // exclude an appender in another process. The foreign lock below is taken through a second file descriptor, which
    // flock(2) treats exactly like one held by another process ("these file descriptors are treated independently").
    [Test]
    public void Append_WaitsForTheOsLock_AnotherProcessHolds()
    {
        _ws.Provenance.Append(Hand("first"));                       // creates .seqeron and the log
        string lockPath = Path.Combine(_rootDir, ".seqeron", ProvenanceLog.LockFileName);
        bool blocked;
        Task append;

        using (new FileStream(lockPath, FileMode.OpenOrCreate, FileAccess.ReadWrite, FileShare.None))
        {
            // precondition: an exclusive share mode really does exclude a second descriptor on this platform
            Assert.Throws<IOException>(() => new FileStream(lockPath, FileMode.OpenOrCreate, FileAccess.ReadWrite, FileShare.None).Dispose(),
                "precondition: FileShare.None is an exclusive, cross-process lock here");
            append = Task.Run(() => _ws.Provenance.Append(Hand("second")));
            blocked = !append.Wait(TimeSpan.FromMilliseconds(400));
        }

        Assert.Multiple(() =>
        {
            Assert.That(blocked, Is.True, "D2: an append must wait while another process holds the provenance lock");
            Assert.That(append.Wait(TimeSpan.FromSeconds(20)), Is.True, "and must complete once the other process releases it");
            Assert.That(LogLines(LogPath), Has.Length.EqualTo(2), "both records are present, each on its own line (INV-12)");
            Assert.That(_ws.Provenance.Read().Select(r => r.Id), Is.EqualTo(new[] { "first", "second" }), "in call order");
        });
    }

    // M38 / D12 - two logs of two different roots do not serialize against each other: the lock is per workspace, not
    // process-wide, so one server's provenance traffic cannot stall another's.
    [Test]
    public void Append_OfTwoDifferentRoots_IsNotSerializedProcessWide()
    {
        string otherDir = Path.Combine(_scratch.Base, "root2");
        Directory.CreateDirectory(otherDir);
        var other = new ProvenanceLog(WorkspaceRoot.Open(otherDir));
        string lockPath = Path.Combine(_rootDir, ".seqeron", ProvenanceLog.LockFileName);
        _ws.Provenance.Append(Hand("first"));

        using (new FileStream(lockPath, FileMode.OpenOrCreate, FileAccess.ReadWrite, FileShare.None))
        {
            Task blockedRoot = Task.Run(() => _ws.Provenance.Append(Hand("blocked")));
            Task otherRoot = Task.Run(() => other.Append(Hand("other")));

            Assert.Multiple(() =>
            {
                Assert.That(otherRoot.Wait(TimeSpan.FromSeconds(10)), Is.True, "D12: the other workspace's append is not blocked by this one's lock");
                Assert.That(blockedRoot.IsCompleted, Is.False, "the locked workspace's append is still waiting");
            });
        }
    }

    // M38 - Read() tolerates a line that is not a complete record (a torn write left by a process that was killed, or
    // the tail of an append that is still in flight) instead of throwing: it skips it and reports how many it skipped.
    // Before the fix this threw JsonException, which is neither ArgumentException nor FormatException, so the servers'
    // ToolErrorMessages filter left the SDK's generic "An error occurred invoking ..." text and the tools failed for good.
    [Test]
    public void Read_SkipsMalformedLines_AndReportsHowMany()
    {
        _ws.Provenance.Append(Hand("good1"));
        File.AppendAllText(LogPath, "{\"schema\":\"x\",\"id\":\"torn\",\"serv\n");          // torn write: truncated object
        File.AppendAllText(LogPath, "{\"forged\":1}\n");                                     // valid JSON, not a record
        File.AppendAllText(LogPath, "not json at all\n");
        _ws.Provenance.Append(Hand("good2"));

        IReadOnlyList<ProvenanceRecord> records = _ws.Provenance.Read(null, out int skipped);

        Assert.Multiple(() =>
        {
            Assert.That(records.Select(r => r.Id), Is.EqualTo(new[] { "good1", "good2" }), "every intact record is returned, in call order");
            Assert.That(skipped, Is.EqualTo(3), "the three unusable lines are reported, not silently dropped");
            Assert.DoesNotThrow(() => _ws.Provenance.Read(), "a damaged log never makes provenance_list / provenance_block fail permanently");
            Assert.That(_ws.Provenance.Read(last: 1).Single().Id, Is.EqualTo("good2"), "Read(last:) works on a damaged log too");
        });
    }

    // M40 - a negative 'last' is rejected: provenance_list.mcp.json declares "last": {"type":"integer","minimum":0} and
    // the SDK-emitted schema for int? carries no minimum, so the helper enforces it (ArgumentOutOfRangeException is an
    // ArgumentException, so the servers' filter passes the message to the model).
    [TestCase(-1)]
    [TestCase(-5)]
    [TestCase(int.MinValue)]
    public void Read_WithNegativeLast_IsRejected(int last)
    {
        _ws.Provenance.Append(Hand("only"));

        var ex = Assert.Throws<ArgumentOutOfRangeException>(() => _ws.Provenance.Read(last));

        Assert.Multiple(() =>
        {
            Assert.That(ex, Is.InstanceOf<ArgumentException>(), "INV-16: the model gets the message through the existing error filter");
            Assert.That(_ws.Provenance.Read(0), Is.Empty, "zero is the documented minimum and means 'no records'");
        });
    }

    #endregion

    #region Unicode line terminators and LF framing (S12; defect D7)

    // S12 - RFC 8785 section 3.2.2.2 requires every character outside U+0000-U+001F to be emitted "as is", so U+2028,
    // U+2029 and U+0085 MUST stay literal in the canonical text and cannot be escaped. The JSON Lines framing of the
    // log is therefore defined on U+000A (LF) alone: a reader must split on LF, never on "any Unicode line break"
    // (which is what Python str.splitlines() and java.util.Scanner do). This pins both halves.
    [Test]
    public void Log_IsFramedOnLineFeedOnly_UnicodeLineTerminatorsStayLiteral()
    {
        string value = "a\u2028b\u2029c\u0085d\u000be";
        _ws.Provenance.Append(Hand("u1", parameters: new Dictionary<string, string> { ["v"] = value }));
        _ws.Provenance.Append(Hand("u2", parameters: new Dictionary<string, string> { ["v"] = value }));

        string text = File.ReadAllText(LogPath, Encoding.UTF8);

        Assert.Multiple(() =>
        {
            Assert.That(text.Split('\n', StringSplitOptions.RemoveEmptyEntries), Has.Length.EqualTo(2),
                "INV-12: the log is framed on LF and holds exactly one record per LF-delimited line");
            Assert.That(text, Does.Contain("\u2028").And.Contain("\u2029").And.Contain("\u0085"),
                "RFC 8785 3.2.2.2: characters outside U+0000-U+001F are emitted as is, so they are NOT escaped");
            Assert.That(text.Contains('\u000b'), Is.False, "U+000B is a C0 control, so RFC 8785 escapes it as \\u000b");
            Assert.That(_ws.Provenance.Read().Select(r => r.Parameters["v"]), Is.EqualTo(new[] { value, value }),
                "INV-12: a record read back equals the record written, line terminators included");
        });
    }

    #endregion

    #region ProvenanceLog.RenderBlock - bio-rigor block

    // M31 - two records: header, numbered lines in call order, Envelope from limitations, Caveat
    [Test]
    public void RenderBlock_TwoRecords_MatchesBioRigorLayout()
    {
        var r1 = Hand("1", tool: "kmer_count", parameters: new Dictionary<string, string> { ["name"] = "x", ["k"] = "21" },
            outputs: new[] { new FileHandle("out/k.txt", 5, Abc), new FileHandle("out/k2.txt", 5, Abc) },
            limitations: new[] { "k within guarded range 1-31" });
        var r2 = Hand("2", tool: "gc_content", parameters: new Dictionary<string, string>());

        string[] lines = ProvenanceLog.RenderBlock(new[] { r1, r2 }).Replace("\r\n", "\n").TrimEnd('\n').Split('\n');

        Assert.Multiple(() =>
        {
            Assert.That(lines[0], Is.EqualTo("Provenance"), "provenance-format.md: block titled 'Provenance'");
            Assert.That(lines[1], Is.EqualTo("1) kmer_count(k=21, name=x) \u2192 status = ok, outputs = [out/k.txt, out/k2.txt]"),
                "provenance-format.md: '<tool>(param=value, ...) -> output', in call order, parameters explicit");
            Assert.That(lines[2], Is.EqualTo("2) gc_content() \u2192 status = ok, outputs = []"), "second call, no parameters, no outputs");
            Assert.That(lines[3], Is.EqualTo("Envelope: k within guarded range 1-31"), "Envelope line carries the Limitation notes");
            Assert.That(lines[4], Does.StartWith("Caveat:"), "Caveat line");
            Assert.That(lines[4], Does.Contain("research-grade").IgnoreCase.And.Contain("not for clinical or diagnostic use").IgnoreCase, "Caveat carries the research-grade disclaimer");
            Assert.That(lines, Has.Length.EqualTo(5), "no other lines");
        });
    }

    // M31 - no Limitation anywhere -> 'none guarded' (provenance-format.md); failed status is shown
    [Test]
    public void RenderBlock_WithoutLimitations_SaysNoneGuarded()
    {
        var r = Hand("1", tool: "t", status: "failed", error: "boom");

        string[] lines = ProvenanceLog.RenderBlock(new[] { r }).Replace("\r\n", "\n").TrimEnd('\n').Split('\n');

        Assert.Multiple(() =>
        {
            Assert.That(lines[1], Is.EqualTo("1) t(k=21) \u2192 status = failed, outputs = []"), "failed status visible in the block");
            Assert.That(lines[2], Is.EqualTo("Envelope: none guarded"), "provenance-format.md: 'none guarded' when no guarded unit was touched");
        });
    }

    #endregion

    private static class ProvenanceScopeHelper
    {
        internal static ToolCallScope Begin(WorkspaceContext ws, string tool, string version, out ToolCallScope scope) =>
            scope = ws.BeginCall(tool, version);
    }
}
