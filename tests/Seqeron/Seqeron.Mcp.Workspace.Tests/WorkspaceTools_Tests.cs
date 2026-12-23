// MCP-WORKSPACE-001 - MCP tool surface of the helper (WorkspaceTools): schema, binding, delegation
// (research-grade, alpha, not for clinical or diagnostic use)
//
// Evidence: docs/Evidence/MCP-WORKSPACE-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-WORKSPACE-001.md   (M35, S5)
// Source:   MCP specification 2026-07-28, Tools and Roots (tool annotations, handles passed as tool parameters)
//           https://modelcontextprotocol.io/specification/2026-07-28/client/roots.md
//           Repo convention: gold-standard tool binding (Name + Title + ReadOnly + Description), tests/Seqeron/Seqeron.Mcp.Tests.Contracts
//           NIST FIPS 180-4 'abc' digest (delegation check)

using System.ComponentModel;
using DescriptionAttribute = System.ComponentModel.DescriptionAttribute;
using System.Reflection;
using System.Text;
using ModelContextProtocol.Server;
using NUnit.Framework;
using Seqeron.Mcp.Workspace.Tests.Helpers;
using static Seqeron.Mcp.Workspace.Tests.Helpers.WorkspaceOracleData;

namespace Seqeron.Mcp.Workspace.Tests;

[TestFixture]
public class WorkspaceTools_Tests
{
    private ScratchDirectory _scratch = null!;
    private string _rootDir = null!;
    private WorkspaceContext _ws = null!;
    private WorkspaceTools _tools = null!;

    [SetUp]
    public void SetUp()
    {
        _scratch = new ScratchDirectory();
        _rootDir = Path.Combine(_scratch.Base, "root");
        Directory.CreateDirectory(_rootDir);
        _ws = new WorkspaceContext(WorkspaceRoot.Open(_rootDir), "Seqeron.Mcp.Test", "9.9.9");
        _tools = new WorkspaceTools(_ws);
    }

    [TearDown]
    public void TearDown() => _scratch.Dispose();

    // tool name -> (ReadOnly, parameter names)   (TestSpec section 2 comment on WorkspaceTools)
    private static readonly Dictionary<string, (bool ReadOnly, string[] Parameters)> Surface = new()
    {
        ["workspace_info"] = (true, Array.Empty<string>()),
        ["workspace_list"] = (true, new[] { "directory", "recursive" }),
        ["workspace_describe"] = (true, new[] { "handle" }),
        ["workspace_read_text"] = (true, new[] { "handle", "maxBytes" }),
        ["workspace_write_text"] = (false, new[] { "handle", "text", "overwrite" }),
        ["job_status"] = (true, new[] { "jobId" }),
        ["job_list"] = (true, Array.Empty<string>()),
        ["job_cancel"] = (false, new[] { "jobId" }),
        ["provenance_list"] = (true, new[] { "last" }),
        ["provenance_block"] = (true, new[] { "last" }),
    };

    private static IEnumerable<(MethodInfo Method, McpServerToolAttribute Tool)> RegisteredTools() =>
        typeof(WorkspaceTools).GetMethods(BindingFlags.Public | BindingFlags.Instance | BindingFlags.Static | BindingFlags.DeclaredOnly)
            .Select(m => (m, m.GetCustomAttribute<McpServerToolAttribute>()))
            .Where(t => t.Item2 is not null)
            .Select(t => (t.m, t.Item2!));

    #region Schema

    // M35 - the class is an MCP tool type and advertises exactly the ten documented tools
    [Test]
    public void ToolSurface_IsExactlyTheDocumentedTen()
    {
        string[] names = RegisteredTools().Select(t => t.Tool.Name!).ToArray();

        Assert.Multiple(() =>
        {
            Assert.That(typeof(WorkspaceTools).GetCustomAttribute<McpServerToolTypeAttribute>(), Is.Not.Null, "[McpServerToolType] on WorkspaceTools");
            Assert.That(names, Is.EquivalentTo(Surface.Keys), "TestSpec section 2: the ten workspace_* / job_* / provenance_* tools");
            Assert.That(names.Distinct().Count(), Is.EqualTo(names.Length), "unique names");
        });
    }

    // M35 - gold-standard binding per tool: Name, Title, ReadOnly flag, Description, parameter names with descriptions
    [TestCaseSource(nameof(ToolNames))]
    public void Tool_HasGoldStandardBinding(string toolName)
    {
        var (method, tool) = RegisteredTools().Single(t => t.Tool.Name == toolName);
        var expected = Surface[toolName];

        Assert.Multiple(() =>
        {
            Assert.That(tool.Title, Is.Not.Null.And.Not.Empty, $"{toolName}: explicit Title (repo convention)");
            Assert.That(tool.ReadOnly, Is.EqualTo(expected.ReadOnly), $"{toolName}: ReadOnly flag (TestSpec section 2)");
            Assert.That(method.GetCustomAttribute<DescriptionAttribute>()?.Description, Is.Not.Null.And.Not.Empty, $"{toolName}: [Description]");
            // a CancellationToken is injected by the SDK and never appears in the input schema, so it is not a model-facing parameter
            ParameterInfo[] modelFacing = method.GetParameters().Where(p => p.ParameterType != typeof(CancellationToken)).ToArray();
            Assert.That(modelFacing.Select(p => p.Name), Is.EqualTo(expected.Parameters), $"{toolName}: parameter names");
            foreach (ParameterInfo p in modelFacing)
                Assert.That(p.GetCustomAttribute<DescriptionAttribute>()?.Description, Is.Not.Null.And.Not.Empty, $"{toolName}.{p.Name}: [Description]");
        });
    }

    public static IEnumerable<string> ToolNames() => Surface.Keys;

    // M35 - input validation errors surface as WorkspaceException (an ArgumentException, so ToolErrorMessages passes the message on)
    [Test]
    public void InvalidHandles_SurfaceAsWorkspaceException()
    {
        var describe = Assert.Throws<WorkspaceException>(() => _tools.WorkspaceDescribe("../x"));
        var read = Assert.Throws<WorkspaceException>(() => _tools.WorkspaceReadText("/etc/passwd"));
        var write = Assert.Throws<WorkspaceException>(() => _tools.WorkspaceWriteText("a\\b.txt", "x"));
        var list = Assert.Throws<WorkspaceException>(() => _tools.WorkspaceList(".seqeron"));
        var job = Assert.Throws<WorkspaceException>(() => _tools.JobStatus("nope"));

        Assert.Multiple(() =>
        {
            Assert.That(describe!.Violation, Is.EqualTo(PathViolation.ParentSegment), "'..' (CWE-23)");
            Assert.That(read!.Violation, Is.EqualTo(PathViolation.Absolute), "absolute path (CWE-36)");
            Assert.That(write!.Violation, Is.EqualTo(PathViolation.Backslash), "backslash (CWE-184)");
            Assert.That(list!.Violation, Is.EqualTo(PathViolation.ReservedPath), "reserved directory (INV-15)");
            Assert.That(job!.Error, Is.EqualTo(WorkspaceError.JobNotFound), "unknown job id");
        });
    }

    #endregion

    #region Binding - delegation

    // M35 - workspace_describe of the abc fixture returns the oracle digest and size
    [Test]
    public void WorkspaceDescribe_Abc_ReturnsOracleDigestAndSize()
    {
        HashFixture abc = Fixture("abc");
        File.WriteAllBytes(Path.Combine(_rootDir, "abc.txt"), abc.Bytes);

        FileHandle h = _tools.WorkspaceDescribe("abc.txt");

        Assert.Multiple(() =>
        {
            Assert.That(h.Sha256, Is.EqualTo(abc.Sha256), "FIPS 180-4 'abc' digest ba7816bf...15ad (oracle)");
            Assert.That(h.Size, Is.EqualTo(abc.Size), "3 bytes");
            Assert.That(h.Path, Is.EqualTo("abc.txt"), "root-relative handle");
        });
    }

    // M35 - write_text then read_text round trip delegates to the root; list shows the file
    [Test]
    public void WriteText_ThenReadText_AndList_Delegate()
    {
        FileHandle w = _tools.WorkspaceWriteText("notes/n.txt", "abc");
        var read = _tools.WorkspaceReadText("notes/n.txt");
        var listed = _tools.WorkspaceList("notes");

        Assert.Multiple(() =>
        {
            Assert.That(w.Sha256, Is.EqualTo("ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"), "digest of the written UTF-8 'abc' (FIPS 180-4)");
            Assert.That(read.Text, Is.EqualTo("abc"), "text read back");
            Assert.That(read.Truncated, Is.False, "small file is not truncated");
            Assert.That(listed.Select(e => e.Path), Is.EqualTo(new[] { "notes/n.txt" }), "listing shows the file");
            Assert.Throws<WorkspaceException>(() => _tools.WorkspaceWriteText("notes/n.txt", "other"), "no silent overwrite (M15)");
            Assert.That(_tools.WorkspaceWriteText("notes/n.txt", "other", overwrite: true).Size, Is.EqualTo(5), "overwrite: true replaces");
        });
    }

    // M35 - job tools delegate to the JobManager
    [Test]
    public async Task JobTools_Delegate_ToJobManager()
    {
        var release = new TaskCompletionSource();
        string id = _ws.Jobs.Start("held", async (_, ct) => { await release.Task.WaitAsync(ct); return Array.Empty<FileHandle>(); });
        JobSnapshot working = _tools.JobStatus(id);
        int listedWhileWorking = _tools.JobList().Count;
        var cancelled = _tools.JobCancel(id);
        await _ws.Jobs.WaitAsync(id);

        Assert.Multiple(() =>
        {
            Assert.That(working.State, Is.EqualTo(JobState.Working), "job_status reports Working");
            Assert.That(listedWhileWorking, Is.EqualTo(1), "job_list lists the job");
            Assert.That(cancelled.Cancelled, Is.True, "job_cancel signals a working job (INV-8)");
            Assert.That(_tools.JobStatus(id).State, Is.EqualTo(JobState.Cancelled), "state after cancel");
            Assert.That(_tools.JobCancel(id).Cancelled, Is.False, "second cancel is false");
        });
    }

    // M35 - provenance tools delegate to the log; provenance_block renders the bio-rigor block
    [Test]
    public void ProvenanceTools_Delegate_ToLog()
    {
        _ws.Root.Write("reads/s1.fq", "abc"u8);
        using (ToolCallScope call = _ws.BeginCall("t", "1"))
        {
            call.Input("reads/s1.fq");
            call.Param("k", "21");
            call.Complete();
        }

        IReadOnlyList<ProvenanceRecord> records = _tools.ProvenanceList();
        string block = _tools.ProvenanceBlock();

        Assert.Multiple(() =>
        {
            Assert.That(records, Has.Count.EqualTo(1), "provenance_list returns the logged call");
            Assert.That(records[0].Inputs[0].Sha256, Is.EqualTo("ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"), "input digest (FIPS 180-4 'abc')");
            Assert.That(block.Replace("\r\n", "\n"), Does.StartWith("Provenance\n1) t(k=21)"), "bio-rigor block layout (provenance-format.md)");
            Assert.That(_tools.ProvenanceList(last: 1), Has.Count.EqualTo(1), "last parameter honoured");
        });
    }

    // M35 - workspace_info reports the server identity and reserved directory, no absolute path
    [Test]
    public void WorkspaceInfo_ReportsServerIdentity_WithoutRootPath()
    {
        var info = _tools.WorkspaceInfo();
        string json = System.Text.Json.JsonSerializer.Serialize(info);

        Assert.Multiple(() =>
        {
            Assert.That(json, Does.Contain("Seqeron.Mcp.Test"), "server name");
            Assert.That(json, Does.Contain("9.9.9"), "server version");
            Assert.That(json, Does.Contain("research-grade").IgnoreCase, "research-grade statement");
            Assert.That(json, Does.Not.Contain(_scratch.Base), "INV-14: no absolute root path");
        });
    }

    #endregion

    #region workspace_read_text cap

    // S5 - reading 1 MiB with a cap returns at most the cap and Truncated; a UTF-8 sequence is never split
    [Test]
    public void ReadText_Cap_TruncatesWithoutSplittingUtf8()
    {
        string text = string.Concat(Enumerable.Repeat("\u00e9", 524_288));          // 2 bytes each = 1 MiB
        File.WriteAllBytes(Path.Combine(_rootDir, "big.txt"), Encoding.UTF8.GetBytes(text));

        var read = _tools.WorkspaceReadText("big.txt", maxBytes: 1001);              // odd cap: byte 1001 would split the 501st 'é'
        int bytes = Encoding.UTF8.GetByteCount(read.Text);

        Assert.Multiple(() =>
        {
            Assert.That(bytes, Is.LessThanOrEqualTo(1001), "never above the cap");
            Assert.That(bytes, Is.EqualTo(1000), "largest whole-character prefix: 500 x 2 bytes");
            Assert.That(read.Truncated, Is.True, "truncated flag set (file is 1 MiB)");
            Assert.That(read.Text, Does.Not.Contain("\uFFFD"), "UTF-8 sequence never split (no replacement character)");
            Assert.That(read.Text, Is.EqualTo(text[..500]), "prefix of the file");
        });
    }

    // M41 - a maxBytes outside 1 ... 1,048,576 surfaces as a WorkspaceException with WorkspaceError.TooLarge: TestSpec
    // M35 says "input validation errors surface as WorkspaceException", and TooLarge is the published enum member for
    // "a size limit was exceeded" (it was dead code before).
    [TestCase(0)]
    [TestCase(-1)]
    [TestCase(WorkspaceTools.MaxReadBytesLimit + 1)]
    [TestCase(int.MaxValue)]
    public void ReadText_WithAnOutOfRangeCap_ThrowsWorkspaceExceptionTooLarge(int maxBytes)
    {
        File.WriteAllText(Path.Combine(_rootDir, "small.txt"), "abc");

        var ex = Assert.Throws<WorkspaceException>(() => _tools.WorkspaceReadText("small.txt", maxBytes));

        Assert.Multiple(() =>
        {
            Assert.That(ex!.Error, Is.EqualTo(WorkspaceError.TooLarge), "M35: the range violation is a WorkspaceException, not a bare ArgumentOutOfRangeException");
            Assert.That(ex, Is.InstanceOf<ArgumentException>(), "INV-16: the message reaches the model through the existing error filter");
            Assert.That(ex.Message, Does.Contain("1048576").Or.Contain("1,048,576"), "the message names the accepted range");
            Assert.That(ex.Message, Does.Not.Contain(_scratch.Base), "INV-14: no absolute path");
        });
    }

    // M42 - workspace_info reports both caps: maxReadBytes is the largest accepted value, defaultReadBytes what a call
    // that passes nothing gets. Reporting only the maximum made a client over-estimate the default by 16x (deviation 1).
    [Test]
    public void WorkspaceInfo_ReportsBothTheDefaultAndTheMaximumReadCap()
    {
        File.WriteAllText(Path.Combine(_rootDir, "info.txt"), "abc");
        WorkspaceInfoResult info = _tools.WorkspaceInfo();

        Assert.Multiple(() =>
        {
            Assert.That(info.MaxReadBytes, Is.EqualTo(WorkspaceTools.MaxReadBytesLimit), "largest accepted maxBytes");
            Assert.That(info.MaxReadBytes, Is.EqualTo(1_048_576), "documented value of workspace_info.mcp.json");
            Assert.That(info.DefaultReadBytes, Is.EqualTo(WorkspaceTools.DefaultMaxReadBytes), "what a call without maxBytes reads (ASM-02)");
            Assert.That(info.DefaultReadBytes, Is.EqualTo(65_536), "documented value of workspace_info.mcp.json");
            Assert.That(_tools.WorkspaceReadText("info.txt", info.DefaultReadBytes).Size, Is.EqualTo(3), "the reported default is an accepted cap");
            Assert.That(_tools.WorkspaceReadText("info.txt", info.MaxReadBytes).Size, Is.EqualTo(3), "the reported maximum is an accepted cap");
        });
    }

    // M37 - the tools that touch the file system take the CancellationToken the C# SDK injects on a cancellation
    // notification ("Server tool methods receive a CancellationToken ... Pass this token through to any async
    // operations so they stop promptly"); it is injected, not model-facing, so it carries no [Description].
    [TestCase("workspace_describe")]
    [TestCase("workspace_read_text")]
    [TestCase("workspace_write_text")]
    public void FileSystemTool_AcceptsTheInjectedCancellationToken(string toolName)
    {
        var (method, _) = RegisteredTools().Single(t => t.Tool.Name == toolName);
        ParameterInfo last = method.GetParameters()[^1];

        Assert.Multiple(() =>
        {
            Assert.That(last.ParameterType, Is.EqualTo(typeof(CancellationToken)),
                $"{toolName}: MCP cancellation must be able to stop the work (S2 / SDK docs)");
            Assert.That(last.GetCustomAttribute<DescriptionAttribute>(), Is.Null, $"{toolName}: the token is injected by the SDK, not a model-facing parameter");
            Assert.That(last.HasDefaultValue, Is.True, $"{toolName}: callers inside the process may omit it");
        });
    }

    // S5 - a file exactly at the cap is not truncated
    [Test]
    public void ReadText_FileWithinCap_NotTruncated()
    {
        File.WriteAllText(Path.Combine(_rootDir, "small.txt"), "abc");

        var read = _tools.WorkspaceReadText("small.txt", maxBytes: 3);

        Assert.Multiple(() =>
        {
            Assert.That(read.Text, Is.EqualTo("abc"), "whole content");
            Assert.That(read.Truncated, Is.False, "size == cap is not truncation");
        });
    }

    #endregion
}
