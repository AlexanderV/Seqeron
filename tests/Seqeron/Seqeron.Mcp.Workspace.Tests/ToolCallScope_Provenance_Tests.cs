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
