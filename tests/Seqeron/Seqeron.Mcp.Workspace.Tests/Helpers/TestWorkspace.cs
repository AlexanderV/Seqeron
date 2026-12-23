using System.Text.Json;

namespace Seqeron.Mcp.Workspace.Tests.Helpers;

/// <summary>A scratch directory below the NUnit work directory (never outside the test directory), deleted on dispose.</summary>
internal sealed class ScratchDirectory : IDisposable
{
    internal string Base { get; }

    internal ScratchDirectory()
    {
        Base = Path.Combine(NUnit.Framework.TestContext.CurrentContext.WorkDirectory, "ws_" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(Base);
    }

    public void Dispose()
    {
        try { Directory.Delete(Base, recursive: true); }
        catch (IOException) { /* best-effort clean-up of scratch data */ }
    }

    /// <summary>Canonical (all links followed) form of an existing-prefix path: the test's own reference, independent of the helper.</summary>
    internal static string Canonical(string path)
    {
        string full = Path.GetFullPath(path);
        string[] parts = full.Split(Path.DirectorySeparatorChar, StringSplitOptions.RemoveEmptyEntries);
        string current = Path.DirectorySeparatorChar.ToString();
        int budget = 64;
        var queue = new Queue<string>(parts);
        while (queue.Count > 0)
        {
            string part = queue.Dequeue();
            if (part == ".") continue;
            if (part == "..") { current = Path.GetDirectoryName(current) ?? current; continue; }
            string next = Path.Combine(current, part);
            FileSystemInfo info = Directory.Exists(next) ? new DirectoryInfo(next) : new FileInfo(next);
            if (info.LinkTarget is { } target)
            {
                if (--budget < 0) throw new IOException("link loop");
                string targetAbs = Path.IsPathRooted(target) ? target : Path.Combine(current, target);
                var rest = queue.ToList();
                queue.Clear();
                foreach (string p in targetAbs.Split(Path.DirectorySeparatorChar, StringSplitOptions.RemoveEmptyEntries)) queue.Enqueue(p);
                foreach (string p in rest) queue.Enqueue(p);
                current = Path.DirectorySeparatorChar.ToString();
                continue;
            }
            current = next;
        }
        return current;
    }

    internal static bool IsInside(string canonicalRoot, string canonicalPath) =>
        canonicalPath == canonicalRoot || canonicalPath.StartsWith(canonicalRoot + Path.DirectorySeparatorChar, StringComparison.Ordinal);

    /// <summary>Names of every entry below <paramref name="dir"/>, links not followed (to prove that nothing was created).</summary>
    internal static List<string> Snapshot(string dir)
    {
        var result = new List<string>();
        void Walk(string d)
        {
            foreach (string e in Directory.EnumerateFileSystemEntries(d).OrderBy(x => x, StringComparer.Ordinal))
            {
                result.Add(Path.GetRelativePath(dir, e));
                var info = new FileInfo(e);
                if (info.LinkTarget is null && Directory.Exists(e)) Walk(e);
            }
        }
        Walk(dir);
        return result;
    }
}

/// <summary>
/// Builds the oracle tree of workspace_path_cases (TREE of tools/review/oracles/B34/workspace_oracle.py) as
/// Base/root plus Base/outside and Base/root-evil, using POSIX symbolic links.
/// </summary>
internal sealed class OracleTree : IDisposable
{
    private readonly ScratchDirectory _scratch = new();
    internal string Base => _scratch.Base;
    internal string Root { get; }
    internal string Outside => Path.Combine(Base, "outside");

    public void Dispose() => _scratch.Dispose();

    internal OracleTree(bool buildLinks = true)
    {
        Root = Path.Combine(Base, "root");
        Directory.CreateDirectory(Root);
        JsonElement tree = WorkspaceOracleData.PathTable().Tree;
        foreach (JsonElement d in tree.GetProperty("dirs").EnumerateArray())
            Directory.CreateDirectory(Path.Combine(Root, d.GetString()!));
        foreach (JsonElement f in tree.GetProperty("files").EnumerateArray())
            File.WriteAllBytes(Path.Combine(Root, f.GetString()!), new byte[] { (byte)'x' });
        if (!buildLinks) return;
        foreach (JsonElement l in tree.GetProperty("links").EnumerateArray())
            File.CreateSymbolicLink(Path.Combine(Root, l[0].GetString()!), l[1].GetString()!);
    }
}

/// <summary>
/// Creates file kinds that the .NET base class library cannot create, through the POSIX utilities of the host
/// (<c>mkfifo</c>, <c>ln</c>). Used by the non-regular-file and hard-link edge tests (TestSpec M37, S14).
/// </summary>
internal static class PosixFileKinds
{
    /// <summary>Creates a FIFO (named pipe): <c>open(2)</c> on it blocks until the other end is opened.</summary>
    internal static void MakeFifo(string path) => Run("mkfifo", path);

    /// <summary>Creates a hard link at <paramref name="linkPath"/> pointing at the same inode as <paramref name="target"/>.</summary>
    internal static void MakeHardLink(string target, string linkPath) => Run("ln", target, linkPath);

    private static void Run(string file, params string[] arguments)
    {
        var start = new System.Diagnostics.ProcessStartInfo(file) { RedirectStandardError = true, UseShellExecute = false };
        foreach (string a in arguments) start.ArgumentList.Add(a);
        using System.Diagnostics.Process process = System.Diagnostics.Process.Start(start)
            ?? throw new IOException($"'{file}' could not be started");
        string error = process.StandardError.ReadToEnd();
        process.WaitForExit();
        if (process.ExitCode != 0) throw new IOException($"'{file}' failed with exit code {process.ExitCode}: {error}");
    }
}

/// <summary>Deterministic clock for retention tests (no wall clock in tests).</summary>
internal sealed class ManualTimeProvider : TimeProvider
{
    private DateTimeOffset _now;
    internal ManualTimeProvider(DateTimeOffset start) => _now = start;
    public override DateTimeOffset GetUtcNow() => _now;
    internal void Advance(TimeSpan by) => _now += by;
}
