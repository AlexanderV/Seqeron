// MCP-WORKSPACE-001 - Architecture properties of the helper: stdout silence, no network dependency, error compatibility, no path leaks, DI wiring
// (research-grade, alpha, not for clinical or diagnostic use)
//
// Evidence: docs/Evidence/MCP-WORKSPACE-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-WORKSPACE-001.md   (M32, M33, M34, S1; INV-9, INV-14, INV-16; DI smoke test of AddSeqeronWorkspace)
// Source:   MCP specification 2026-07-28, stdio transport (stdout carries only MCP messages)
//           https://modelcontextprotocol.io/specification/2026-07-28/basic/transports/stdio.md
//           MCP Local Server Security https://modelcontextprotocol.io/docs/2026-07-28/tutorials/security/local-server-security.md
//           Repo convention: src/Seqeron/Mcp/Seqeron.Mcp.Population/ToolErrorMessages.cs (ArgumentException -> McpException(message))

using System.Reflection;
using System.Text.Json;
using Microsoft.Extensions.DependencyInjection;
using ModelContextProtocol;
using NUnit.Framework;
using Seqeron.Mcp.Workspace.Tests.Helpers;
using static Seqeron.Mcp.Workspace.Tests.Helpers.WorkspaceOracleData;

namespace Seqeron.Mcp.Workspace.Tests;

[TestFixture, NonParallelizable]
public class Workspace_Architecture_Tests
{
    private OracleTree _tree = null!;
    private WorkspaceRoot _root = null!;
    private WorkspaceContext _ws = null!;

    [SetUp]
    public void SetUp()
    {
        _tree = new OracleTree();
        _root = WorkspaceRoot.Open(_tree.Root);
        _ws = new WorkspaceContext(_root, "Seqeron.Mcp.Test", "9.9.9");
    }

    [TearDown]
    public void TearDown() => _tree.Dispose();

    #region Stdout silence (INV-9)

    // M32 - with Console.Out replaced, the operations of M8, M15, M19, M25 write nothing to stdout
    [Test]
    public async Task Operations_NeverWriteToStandardOutput()
    {
        TextWriter original = Console.Out;
        var captured = new StringWriter();
        Console.SetOut(captured);
        try
        {
            // M8 - resolve accepted rows
            foreach (PathCase c in PathTable().Cases.Where(c => c.Expected == "ok")) _root.Resolve(c.Input);
            // M15 - write / describe / overwrite
            _root.Write("new/sub/f.txt", "abc"u8);
            _root.Describe("new/sub/f.txt");
            _root.Write("new/sub/f.txt", "abd"u8, overwrite: true);
            // M19 - a job with progress
            var jobs = new JobManager();
            string id = jobs.Start("t", (p, _) => { p.Report(0.5); return Task.FromResult<IReadOnlyList<FileHandle>>(Array.Empty<FileHandle>()); });
            await jobs.WaitAsync(id);
            // M25 - a provenance record
            using (ToolCallScope call = _ws.BeginCall("t", "1"))
            {
                call.Input("a/b.txt");
                call.Param("k", "21");
                call.Complete();
            }
            ProvenanceLog.RenderBlock(_ws.Provenance.Read());
        }
        finally
        {
            Console.SetOut(original);
        }

        Assert.That(captured.ToString(), Is.Empty,
            "INV-9: a stdio MCP server's stdout carries only MCP messages; the helper must never write to Console.Out (stdio transport spec)");
    }

    #endregion

    #region No network dependency (INV-9)

    // M33 - the helper assembly references no System.Net.Http / Sockets / Primitives and exposes no System.Net type.
    // Scope (Stage-A note A5): this is a property of *this* assembly's own references and member signatures. The MCP
    // SDK and Microsoft.Extensions.Hosting do pull HTTP into the server process transitively, which no test of this
    // unit can prevent; INV-09 is therefore worded as "the helper itself makes no network call", not "the process
    // cannot reach the network".
    [Test]
    public void Assembly_HasNoNetworkDependency()
    {
        Assembly helper = typeof(WorkspaceRoot).Assembly;
        string[] forbidden = { "System.Net.Http", "System.Net.Sockets", "System.Net.Primitives" };

        string[] referenced = helper.GetReferencedAssemblies().Select(a => a.Name!).ToArray();
        var networkMembers = new List<string>();
        foreach (Type t in helper.GetTypes())
        {
            const BindingFlags all = BindingFlags.Public | BindingFlags.NonPublic | BindingFlags.Instance | BindingFlags.Static | BindingFlags.DeclaredOnly;
            var used = t.GetFields(all).Select(f => f.FieldType)
                .Concat(t.GetProperties(all).Select(p => p.PropertyType))
                .Concat(t.GetMethods(all).SelectMany(m => m.GetParameters().Select(p => p.ParameterType).Append(m.ReturnType)))
                .Concat(t.GetConstructors(all).SelectMany(c => c.GetParameters().Select(p => p.ParameterType)));
            networkMembers.AddRange(used.Where(u => u.Namespace?.StartsWith("System.Net", StringComparison.Ordinal) == true).Select(u => $"{t.Name}: {u.FullName}"));
        }

        Assert.Multiple(() =>
        {
            Assert.That(referenced.Intersect(forbidden), Is.Empty,
                "S6 item 2 / roadmap: servers stay local over stdio; patient data stays on the machine (no HTTP / socket assemblies referenced)");
            Assert.That(networkMembers, Is.Empty, "no member signature uses a System.Net type");
        });
    }

    #endregion

    #region Error compatibility (INV-16)

    // M34 - WorkspaceException is an ArgumentException and the repo's ToolErrorMessages filter shape turns it into an McpException with the message
    [Test]
    public void WorkspaceException_IsArgumentException_AndSurvivesTheToolErrorFilterShape()
    {
        var ex = Assert.Throws<WorkspaceException>(() => _root.Resolve("../x"));

        McpException? wrapped = null;
        try
        {
            // the filter of src/Seqeron/Mcp/Seqeron.Mcp.Population/ToolErrorMessages.cs: catch (ArgumentException or FormatException) -> McpException(message)
            try { _root.Resolve("../x"); }
            catch (Exception e) when (e is ArgumentException or FormatException) { throw new McpException(e.Message, e); }
        }
        catch (McpException m) { wrapped = m; }

        Assert.Multiple(() =>
        {
            Assert.That(ex, Is.InstanceOf<ArgumentException>(), "INV-16: WorkspaceException : ArgumentException, so the existing filter passes the message on");
            Assert.That(ex!.Message, Is.Not.Empty, "message present");
            Assert.That(wrapped, Is.Not.Null, "the filter catches it");
            Assert.That(wrapped!.Message, Is.EqualTo(ex.Message), "message preserved through McpException");
            Assert.That(ex.Error, Is.EqualTo(WorkspaceError.InvalidHandle), "error kind");
            Assert.That(ex.Violation, Is.EqualTo(PathViolation.ParentSegment), "violation of '..'");
        });
    }

    #endregion

    #region No absolute path leaks (INV-14)

    // S1 - exception messages of every violation row and of NotFound / AlreadyExists / StaleHandle / JobNotFound contain neither the root nor the scratch path nor /tmp
    [Test]
    public void ExceptionMessages_NeverContainAbsolutePaths()
    {
        var messages = new List<string>();
        foreach (PathCase c in PathTable().Cases.Where(c => c.Expected != "ok"))
        {
            try { _root.Resolve(c.Input); Assert.Fail($"{c.Input} should have been rejected"); }
            catch (WorkspaceException e) { messages.Add(e.Message); }
        }
        _root.Write("f.txt", "abc"u8);
        var errors = new Action[]
        {
            () => _root.Describe("missing.txt"),
            () => _root.Write("f.txt", "abc"u8),
            () => _root.Verify(new FileHandle("f.txt", 0, new string('0', 64))),
            () => WorkspaceRoot.Open(Path.Combine(_tree.Base, "no_such_dir")),
            () => new JobManager().Get("nope"),
            () => _root.OpenRead("a").Dispose(),
        };
        foreach (Action a in errors)
        {
            try { a(); }
            catch (WorkspaceException e) { messages.Add(e.Message); }
        }

        Assert.That(messages, Has.Count.GreaterThanOrEqualTo(48 + 5), "every rejected row and error kind produced a message");
        foreach (string m in messages)
            Assert.Multiple(() =>
            {
                Assert.That(m, Does.Not.Contain(_tree.Base), $"INV-14 (S6 item 1: do not reveal the machine layout): '{m}'");
                Assert.That(m, Does.Not.Contain(NUnit.Framework.TestContext.CurrentContext.WorkDirectory), $"work directory not in '{m}'");
                Assert.That(m, Does.Not.Contain("/tmp"), $"no /tmp prefix in '{m}'");
            });
    }

    // S1 - JSON of job snapshots and provenance records contains no absolute path
    [Test]
    public async Task SerializedSnapshotsAndRecords_NeverContainTheRootPath()
    {
        _root.Write("reads/s1.fq", "abc"u8);
        _root.Write("out/k.txt", "x"u8);
        using (ToolCallScope call = _ws.BeginCall("t", "1"))
        {
            call.Input("reads/s1.fq");
            call.Output("out/k.txt");
            call.Complete();
        }
        string id = _ws.Jobs.Start("t", (_, _) => Task.FromResult<IReadOnlyList<FileHandle>>(new[] { _root.Describe("out/k.txt") }));
        JobSnapshot snap = await _ws.Jobs.WaitAsync(id);

        string json = JsonSerializer.Serialize(new object[] { snap, _ws.Provenance.Read() });
        string block = ProvenanceLog.RenderBlock(_ws.Provenance.Read());

        Assert.Multiple(() =>
        {
            Assert.That(json, Does.Not.Contain(_tree.Base), "INV-14: no root / scratch path in job_status or provenance_list payloads");
            Assert.That(block, Does.Not.Contain(_tree.Base), "INV-14: no root path in the provenance block");
            Assert.That(json, Does.Contain("out/k.txt"), "root-relative handles are present instead");
        });
    }

    // S1 / A4 - the scope of INV-14. Every message the helper *raises* is free of absolute paths (asserted above), but a
    // message the helper only *stores* comes from the tool body: ToolCallScope.Fail(ex) keeps exception.Message verbatim
    // and JobManager keeps the message of whatever the work threw. That is the intended use by the domain servers, so
    // the invariant is scoped to helper-raised messages and the sanitisation duty sits with the tool author.
    [Test]
    public async Task ForeignExceptionMessages_AreStoredVerbatim_SoInv14CoversHelperRaisedMessagesOnly()
    {
        const string foreign = "the reference /etc/seqeron/ref.fa could not be opened";

        using (ToolCallScope call = _ws.BeginCall("t", "1"))
            call.Fail(new InvalidOperationException(foreign));
        string id = _ws.Jobs.Start("t", (_, _) => throw new InvalidOperationException(foreign));
        JobSnapshot failed = await _ws.Jobs.WaitAsync(id);
        var helperRaised = Assert.Throws<WorkspaceException>(() => _root.Describe("a/deep/missing.txt"));
        using (ToolCallScope call = _ws.BeginCall("t2", "1")) call.Fail(helperRaised!);

        Assert.Multiple(() =>
        {
            Assert.That(_ws.Provenance.Read()[0].Error, Is.EqualTo(foreign),
                "a provenance record keeps the tool body's own message unchanged (that is the diagnostic value of the record)");
            Assert.That(failed.Error, Is.EqualTo(foreign), "job_status reports the message the work threw, unchanged");
            Assert.That(_ws.Provenance.Read()[1].Error, Does.Not.Contain(_tree.Base).And.Contain("a/deep/missing.txt"),
                "INV-14 as scoped: a message the helper itself raises names only the handle, so storing it leaks nothing");
        });
    }

    #endregion

    #region AddSeqeronWorkspace (DI smoke test)

    // DI wiring: AddSeqeronWorkspace registers one WorkspaceContext singleton configured from SEQERON_WORKSPACE_ROOT with the given server identity
    [Test]
    public void AddSeqeronWorkspace_RegistersSingletonWorkspace()
    {
        string? original = Environment.GetEnvironmentVariable(WorkspaceRoot.EnvironmentVariable);
        try
        {
            Environment.SetEnvironmentVariable(WorkspaceRoot.EnvironmentVariable, _tree.Root);
            var services = new ServiceCollection();
            services.AddSeqeronWorkspace("Seqeron.Mcp.Test", "9.9.9");
            using ServiceProvider provider = services.BuildServiceProvider();

            WorkspaceContext a = provider.GetRequiredService<WorkspaceContext>();
            WorkspaceContext b = provider.GetRequiredService<WorkspaceContext>();

            Assert.Multiple(() =>
            {
                Assert.That(a, Is.SameAs(b), "TestSpec section 2: DI singleton");
                Assert.That(a.Root.Validate("a/b.txt"), Is.EqualTo(PathViolation.None), "root comes from the environment variable (DEC-2)");
                Assert.That(a.Jobs, Is.Not.Null, "job manager present");
                Assert.That(a.Provenance, Is.Not.Null, "provenance log present");
            });
        }
        finally
        {
            Environment.SetEnvironmentVariable(WorkspaceRoot.EnvironmentVariable, original);
        }
    }

    #endregion
}
