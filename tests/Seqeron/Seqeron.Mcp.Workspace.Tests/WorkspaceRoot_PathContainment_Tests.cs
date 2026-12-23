// MCP-WORKSPACE-001 - Workspace handles: path containment (Validate / Resolve / Write / List / Open)
// (research-grade, alpha, not for clinical or diagnostic use)
//
// Evidence: docs/Evidence/MCP-WORKSPACE-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-WORKSPACE-001.md   (M8-M14, M17, M18, S3, S4, S8, S9; INV-1, INV-2, INV-3, INV-15)
// Source:   MITRE CWE-22 / 23 / 36 / 59 / 174 / 180 / 184 https://cwe.mitre.org/data/definitions/22.html
//           OWASP Path Traversal https://owasp.org/www-community/attacks/Path_Traversal
//           POSIX.1-2024 4.16 Pathname Resolution https://pubs.opengroup.org/onlinepubs/9799919799/basedefs/V1_chap04.html
//           Microsoft, Naming Files, Paths, and Namespaces https://learn.microsoft.com/en-us/windows/win32/fileio/naming-a-file
//           Oracle: tools/review/oracles/B34/workspace_oracle.py (hand table + Python realpath/commonpath/PureWindowsPath cross-check),
//                   TestData/Workspace/workspace_path_cases.jsonl.gz (tree + 62 cases)
// Note:     links are POSIX symbolic links (Windows junction behaviour is hand-off item L4 / C3).

using NUnit.Framework;
using Seqeron.Mcp.Workspace.Tests.Helpers;
using static Seqeron.Mcp.Workspace.Tests.Helpers.WorkspaceOracleData;

namespace Seqeron.Mcp.Workspace.Tests;

[TestFixture]
public class WorkspaceRoot_PathContainment_Tests
{
    private OracleTree _tree = null!;
    private WorkspaceRoot _root = null!;

    [SetUp]
    public void SetUp()
    {
        _tree = new OracleTree();
        _root = WorkspaceRoot.Open(_tree.Root);
    }

    [TearDown]
    public void TearDown() => _tree.Dispose();

    private static readonly Lazy<List<PathCase>> Cases = new(() => PathTable().Cases);

    private static IEnumerable<int> RowsWhere(Func<PathCase, bool> predicate) =>
        Cases.Value.Select((c, i) => (c, i)).Where(t => predicate(t.c)).Select(t => t.i);

    public static IEnumerable<int> AcceptedRows() => RowsWhere(c => c.Expected == "ok");
    public static IEnumerable<int> LexicalRejectedRows() => RowsWhere(c => c.Expected != "ok" && c.Expected != "EscapesRoot");
    public static IEnumerable<int> EscapeRows() => RowsWhere(c => c.Expected == "EscapesRoot");

    private static PathViolation Code(string expected) => Enum.Parse<PathViolation>(expected);

    private string CanonicalRoot => ScratchDirectory.Canonical(_tree.Root);

    #region Oracle table shape

    [Test]
    public void OracleTable_Has62Cases_14Ok_8Escapes_40Lexical()
    {
        Assert.Multiple(() =>
        {
            Assert.That(Cases.Value, Has.Count.EqualTo(62), "TestSpec section 4: 62 cases");
            Assert.That(AcceptedRows().Count(), Is.EqualTo(14), "TestSpec M8: 14 accepted rows");
            Assert.That(EscapeRows().Count(), Is.EqualTo(8), "TestSpec M10: 8 symlink-escape rows");
            Assert.That(LexicalRejectedRows().Count(), Is.EqualTo(40), "TestSpec M9: 40 lexical rejected rows");
        });
    }

    #endregion

    #region WorkspaceRoot.Validate / Resolve - accepted rows

    // M8 - every 'ok' row: Validate None; Resolve returns a path whose canonical form is inside the canonical root (INV-1)
    [TestCaseSource(nameof(AcceptedRows))]
    public void Resolve_AcceptedRow_StaysInsideCanonicalRoot(int row)
    {
        PathCase c = Cases.Value[row];

        PathViolation v = _root.Validate(c.Input);
        string resolved = _root.Resolve(c.Input);
        string canonical = ScratchDirectory.Canonical(resolved);

        Assert.Multiple(() =>
        {
            Assert.That(v, Is.EqualTo(PathViolation.None), $"row {row} ({c.Why}): accepted by Validate (CWE-22 mitigation: accept known good)");
            Assert.That(Path.IsPathRooted(resolved), Is.True, "Resolve returns an absolute path");
            Assert.That(ScratchDirectory.IsInside(CanonicalRoot, canonical), Is.True,
                $"row {row} ({c.Why}): INV-1, canonical path equals the canonical root or starts with root + separator (CWE-22 / CWE-59)");
            bool throughLink = c.Input.StartsWith("link_in", StringComparison.Ordinal) || c.Input.Contains("up_to_root", StringComparison.Ordinal);
            if (!throughLink)
                Assert.That(resolved.EndsWith(c.Input.Replace('/', Path.DirectorySeparatorChar), StringComparison.Ordinal), Is.True,
                    $"row {row}: result ends with the handle (oracle table)");
        });
    }

    // M8 - the tree built from the oracle table has the files the 'ok' rows name
    [TestCase("a/b.txt")]
    [TestCase(".hidden")]
    [TestCase("a b.txt")]
    [TestCase("\u00e9.txt")]
    [TestCase("%2e%2e/x.txt")]
    public void Resolve_AcceptedExistingFile_PointsAtTheFile(string handle)
    {
        Assert.That(File.Exists(_root.Resolve(handle)), Is.True,
            $"'{handle}' is a file of the oracle tree (workspace_path_cases) and must resolve to it");
    }

    #endregion

    #region WorkspaceRoot.Validate / Resolve - lexical rejections

    // M9 - 40 lexical rows: exact code per row under the check order of TestSpec 3.2; nothing is created on disk
    [TestCaseSource(nameof(LexicalRejectedRows))]
    public void Validate_LexicalRejectedRow_ReturnsTableCode_ResolveThrows_NothingCreated(int row)
    {
        PathCase c = Cases.Value[row];
        PathViolation expected = Code(c.Expected);
        List<string> before = ScratchDirectory.Snapshot(_tree.Base);

        PathViolation v = _root.Validate(c.Input);
        var ex = Assert.Throws<WorkspaceException>(() => _root.Resolve(c.Input));

        Assert.Multiple(() =>
        {
            Assert.That(v, Is.EqualTo(expected), $"row {row} ({c.Why}): hand table code (CWE-22/23/36/184, OWASP, POSIX 4.16, Microsoft naming rules)");
            Assert.That(ex!.Error, Is.EqualTo(WorkspaceError.InvalidHandle), $"row {row}: Resolve throws InvalidHandle");
            Assert.That(ex.Violation, Is.EqualTo(expected), $"row {row}: exception carries the violation");
            Assert.That(ScratchDirectory.Snapshot(_tree.Base), Is.EqualTo(before), $"row {row}: nothing created on disk by a rejected handle");
        });
    }

    #endregion

    #region WorkspaceRoot.Validate / Resolve - links (CWE-59)

    // M10 - 8 symlink-escape rows are rejected with EscapesRoot; the test's own realpath-style walk agrees (oracle: Python realpath/commonpath)
    [TestCaseSource(nameof(EscapeRows))]
    public void Validate_EscapeRow_IsEscapesRoot_AndIndependentCanonicalAgrees(int row)
    {
        PathCase c = Cases.Value[row];

        PathViolation v = _root.Validate(c.Input);
        var resolve = Assert.Throws<WorkspaceException>(() => _root.Resolve(c.Input));
        var describe = Assert.Throws<WorkspaceException>(() => _root.Describe(c.Input));
        var open = Assert.Throws<WorkspaceException>(() => _root.OpenRead(c.Input).Dispose());

        bool inside;
        try { inside = ScratchDirectory.IsInside(CanonicalRoot, ScratchDirectory.Canonical(Path.Combine(_tree.Root, c.Input))); }
        catch (IOException) { inside = false; }   // link loop: unresolvable, therefore not inside (POSIX 4.16 ELOOP)

        Assert.Multiple(() =>
        {
            Assert.That(v, Is.EqualTo(PathViolation.EscapesRoot), $"row {row} ({c.Why}): CWE-59 link target outside the root");
            Assert.That(resolve!.Violation, Is.EqualTo(PathViolation.EscapesRoot), "Resolve rejects with EscapesRoot");
            Assert.That(resolve.Error, Is.EqualTo(WorkspaceError.InvalidHandle), "Resolve error kind");
            Assert.That(describe!.Violation, Is.EqualTo(PathViolation.EscapesRoot), "Describe never reads outside the root");
            Assert.That(open!.Violation, Is.EqualTo(PathViolation.EscapesRoot), "OpenRead never opens outside the root");
            Assert.That(inside, Is.False, $"row {row}: independent realpath-style walk also finds the target outside (oracle agreement)");
        });
    }

    // M11 - sibling directory whose name has the root name as prefix: StartsWith(root) is true, containment is false (CWE-22 example 4)
    [Test]
    public void SiblingWithCommonNamePrefix_ThroughLink_IsRejected()
    {
        string target = ScratchDirectory.Canonical(Path.Combine(_tree.Root, "sib", "x.txt"));

        Assert.Multiple(() =>
        {
            Assert.That(target.StartsWith(CanonicalRoot, StringComparison.Ordinal), Is.True,
                "precondition: a naive string-prefix test would accept the target (CWE-22 example 4)");
            Assert.That(_root.Validate("sib/x.txt"), Is.EqualTo(PathViolation.EscapesRoot),
                "containment needs root + separator, not a string prefix (CWE-22 example 4)");
            Assert.That(_root.Validate("sib"), Is.EqualTo(PathViolation.EscapesRoot), "the link itself points at root-evil");
        });
    }

    // M12 - a link to '..' that lands on the root itself, and a link that stays inside, are accepted (canonicalize, then compare)
    [Test]
    public void LinkToRoot_AndLinkInside_AreAccepted()
    {
        string viaRoot = _root.Resolve("a/up_to_root/a/b.txt");
        string viaLink = _root.Resolve("link_in/b.txt");
        string direct = ScratchDirectory.Canonical(Path.Combine(_tree.Root, "a", "b.txt"));

        Assert.Multiple(() =>
        {
            Assert.That(ScratchDirectory.Canonical(viaRoot), Is.EqualTo(direct), "a/up_to_root -> .. is the root; a/up_to_root/a/b.txt is a/b.txt (CWE-59: judge the target)");
            Assert.That(ScratchDirectory.Canonical(viaLink), Is.EqualTo(direct), "link_in -> a stays inside");
            using Stream s = _root.OpenRead("link_in/b.txt");
            Assert.That(s.ReadByte(), Is.EqualTo((byte)'x'), "content readable through the inside link (oracle tree writes 'x')");
        });
    }

    #endregion

    #region No decoding (INV-3)

    // M13 - percent text is literal: never URL-decoded, never decoded twice (CWE-174 / CWE-180, OWASP encodings)
    [Test]
    public void PercentText_IsLiteral_NeverDecoded()
    {
        string encodedDir = _root.Resolve("%2e%2e/x.txt");
        string doubleEncoded = _root.Resolve("%252e%252e/x.txt");
        string slash = _root.Resolve("..%2fetc/passwd");

        Assert.Multiple(() =>
        {
            Assert.That(File.Exists(encodedDir), Is.True, "'%2e%2e/x.txt' addresses the literal directory named %2e%2e (INV-3)");
            Assert.That(Path.GetFileName(Path.GetDirectoryName(encodedDir)), Is.EqualTo("%2e%2e"), "directory segment is the literal text");
            Assert.That(Path.GetFileName(Path.GetDirectoryName(doubleEncoded)), Is.EqualTo("%252e%252e"), "double-encoded text is kept literally (OWASP)");
            Assert.That(Path.GetFileName(Path.GetDirectoryName(slash)), Is.EqualTo("..%2fetc"), "'..%2f' is a literal segment name, not '../' (CWE-174)");
            foreach (string p in new[] { encodedDir, doubleEncoded, slash })
                Assert.That(ScratchDirectory.IsInside(CanonicalRoot, ScratchDirectory.Canonical(p)), Is.True, $"{p} lies inside the canonical root");
        });
    }

    #endregion

    #region WorkspaceRoot.Write - containment on create

    // M14 - Write through an escaping link or with '..' is refused; nothing is created outside
    [TestCase("link_out/new.txt", PathViolation.EscapesRoot)]
    [TestCase("../x", PathViolation.ParentSegment)]
    public void Write_ThatWouldLeaveTheRoot_IsRefused_NothingCreated(string handle, PathViolation violation)
    {
        List<string> before = ScratchDirectory.Snapshot(_tree.Base);

        var ex = Assert.Throws<WorkspaceException>(() => _root.Write(handle, "abc"u8));

        Assert.Multiple(() =>
        {
            Assert.That(ex!.Error, Is.EqualTo(WorkspaceError.InvalidHandle), "write handles obey the same grammar (CWE-22 item 7)");
            Assert.That(ex.Violation, Is.EqualTo(violation), $"violation for '{handle}'");
            Assert.That(File.Exists(Path.Combine(_tree.Outside, "new.txt")), Is.False, "no file under outside/ afterwards");
            Assert.That(File.Exists(Path.Combine(_tree.Base, "x")), Is.False, "no file next to the root afterwards");
            Assert.That(ScratchDirectory.Snapshot(_tree.Base), Is.EqualTo(before), "the file system is unchanged");
        });
    }

    // S8 - Write through a link that stays inside the root is allowed; a link into the prefix-sharing sibling is not
    [Test]
    public void Write_ThroughInsideLink_Allowed_ThroughSiblingLink_Refused()
    {
        FileHandle h = _root.Write("link_in/new.txt", "abc"u8);
        var ex = Assert.Throws<WorkspaceException>(() => _root.Write("sib/x2.txt", "abc"u8));

        Assert.Multiple(() =>
        {
            Assert.That(File.Exists(Path.Combine(_tree.Root, "a", "new.txt")), Is.True, "created at the link target inside the root");
            Assert.That(h.Sha256, Is.EqualTo("ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"), "digest of 'abc' (FIPS 180-4)");
            Assert.That(ex!.Violation, Is.EqualTo(PathViolation.EscapesRoot), "sibling root-evil is outside (CWE-22 example 4)");
            Assert.That(File.Exists(Path.Combine(_tree.Base, "root-evil", "x2.txt")), Is.False, "nothing created in the sibling");
        });
    }

    #endregion

    #region Root canonicalization

    // M17 - Open on a symlink to a directory: handles inside accepted, a link out of the real directory rejected
    [Test]
    public void Open_OnSymlinkedRoot_CanonicalizesTheRoot()
    {
        string real = Path.Combine(_tree.Base, "real");
        Directory.CreateDirectory(real);
        File.WriteAllBytes(Path.Combine(real, "f.txt"), "abc"u8.ToArray());
        File.CreateSymbolicLink(Path.Combine(real, "out_link"), Path.Combine("..", "outside"));
        string rootLink = Path.Combine(_tree.Base, "rootlink");
        File.CreateSymbolicLink(rootLink, "real");

        WorkspaceRoot root = WorkspaceRoot.Open(rootLink);

        Assert.Multiple(() =>
        {
            Assert.That(root.Validate("f.txt"), Is.EqualTo(PathViolation.None), "handle inside the (linked) root is accepted");
            Assert.That(root.Describe("f.txt").Sha256, Is.EqualTo("ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"),
                "content read through the linked root (FIPS 180-4 'abc')");
            Assert.That(root.Validate("out_link/secret.txt"), Is.EqualTo(PathViolation.EscapesRoot),
                "a link leaving the real directory is rejected (realpath of the root, CWE-59)");
        });
    }

    // M17 - Open on a file or a missing path -> NotFound
    [Test]
    public void Open_OnFileOrMissingPath_ThrowsNotFound()
    {
        var onFile = Assert.Throws<WorkspaceException>(() => WorkspaceRoot.Open(Path.Combine(_tree.Root, "a", "b.txt")));
        var missing = Assert.Throws<WorkspaceException>(() => WorkspaceRoot.Open(Path.Combine(_tree.Base, "no_such_dir")));

        Assert.Multiple(() =>
        {
            Assert.That(onFile!.Error, Is.EqualTo(WorkspaceError.NotFound), "TestSpec M17: a file is not a directory");
            Assert.That(missing!.Error, Is.EqualTo(WorkspaceError.NotFound), "TestSpec M17: missing path");
        });
    }

    // M17 - FromEnvironment: unset or empty -> NotConfigured; set -> usable root (the root comes from configuration, MCP roots are deprecated: S7)
    [Test, NonParallelizable]
    public void FromEnvironment_UnsetOrEmpty_NotConfigured_Set_Works()
    {
        string? original = Environment.GetEnvironmentVariable(WorkspaceRoot.EnvironmentVariable);
        try
        {
            Environment.SetEnvironmentVariable(WorkspaceRoot.EnvironmentVariable, null);
            var unset = Assert.Throws<WorkspaceException>(() => WorkspaceRoot.FromEnvironment());
            Environment.SetEnvironmentVariable(WorkspaceRoot.EnvironmentVariable, "");
            var empty = Assert.Throws<WorkspaceException>(() => WorkspaceRoot.FromEnvironment());
            Environment.SetEnvironmentVariable(WorkspaceRoot.EnvironmentVariable, _tree.Root);
            WorkspaceRoot fromEnv = WorkspaceRoot.FromEnvironment();

            Assert.Multiple(() =>
            {
                Assert.That(unset!.Error, Is.EqualTo(WorkspaceError.NotConfigured), "unset variable -> NotConfigured");
                Assert.That(empty!.Error, Is.EqualTo(WorkspaceError.NotConfigured), "empty variable -> NotConfigured");
                Assert.That(WorkspaceRoot.EnvironmentVariable, Is.EqualTo("SEQERON_WORKSPACE_ROOT"), "DEC-2 variable name");
                Assert.That(fromEnv.Validate("a/b.txt"), Is.EqualTo(PathViolation.None), "configured root is usable");
            });
        }
        finally
        {
            Environment.SetEnvironmentVariable(WorkspaceRoot.EnvironmentVariable, original);
        }
    }

    #endregion

    #region Reserved directory (INV-15)

    // M18 - '.seqeron' (any case) is not addressable for read / write / list
    [TestCase(".seqeron/x")]
    [TestCase(".SEQERON/x")]
    [TestCase(".seqeron/provenance.jsonl")]
    public void ReservedDirectory_IsNotAddressable(string handle)
    {
        Directory.CreateDirectory(Path.Combine(_tree.Root, ".seqeron"));
        File.WriteAllBytes(Path.Combine(_tree.Root, ".seqeron", "x"), "abc"u8.ToArray());

        var read = Assert.Throws<WorkspaceException>(() => _root.OpenRead(handle).Dispose());
        var write = Assert.Throws<WorkspaceException>(() => _root.Write(handle, "abc"u8, overwrite: true));
        var describe = Assert.Throws<WorkspaceException>(() => _root.Describe(handle));

        Assert.Multiple(() =>
        {
            Assert.That(_root.Validate(handle), Is.EqualTo(PathViolation.ReservedPath), "DEC-3: first segment .seqeron is reserved");
            Assert.That(read!.Violation, Is.EqualTo(PathViolation.ReservedPath), "read refused");
            Assert.That(write!.Violation, Is.EqualTo(PathViolation.ReservedPath), "write refused (the log cannot be rewritten through a tool)");
            Assert.That(describe!.Violation, Is.EqualTo(PathViolation.ReservedPath), "describe refused");
            Assert.That(File.ReadAllText(Path.Combine(_tree.Root, ".seqeron", "x")), Is.EqualTo("abc"), "reserved file untouched");
        });
    }

    // M18 - List of the reserved directory is refused and List("") omits it
    [Test]
    public void ReservedDirectory_NotListed_ListOfItRefused()
    {
        Directory.CreateDirectory(Path.Combine(_tree.Root, ".seqeron"));
        File.WriteAllBytes(Path.Combine(_tree.Root, ".seqeron", "provenance.jsonl"), "{}\n"u8.ToArray());

        var ex = Assert.Throws<WorkspaceException>(() => _root.List(".seqeron"));
        IReadOnlyList<FileEntry> top = _root.List("");
        IReadOnlyList<FileEntry> all = _root.List("", recursive: true);

        Assert.Multiple(() =>
        {
            Assert.That(ex!.Violation, Is.EqualTo(PathViolation.ReservedPath), "List('.seqeron') refused");
            Assert.That(top.Any(e => e.Path.StartsWith(".seqeron", StringComparison.OrdinalIgnoreCase)), Is.False, "List('') omits .seqeron");
            Assert.That(all.Any(e => e.Path.StartsWith(".seqeron", StringComparison.OrdinalIgnoreCase)), Is.False, "recursive List omits .seqeron and its content");
            Assert.That(WorkspaceRoot.ReservedDirectory, Is.EqualTo(".seqeron"), "DEC-3 reserved name");
        });
    }

    // S9 - reserved name compared case-insensitively on every OS; Windows device names too (Microsoft: do not assume case sensitivity)
    [TestCase(".SEQERON/x", PathViolation.ReservedPath)]
    [TestCase(".Seqeron", PathViolation.ReservedPath)]
    [TestCase("Con.TXT", PathViolation.ReservedDeviceName)]
    [TestCase("a/nul", PathViolation.ReservedDeviceName)]
    [TestCase("AUX.tar.gz", PathViolation.ReservedDeviceName)]
    public void Validate_NamesAreCaseInsensitive_OnEveryOs(string handle, PathViolation expected)
    {
        Assert.That(_root.Validate(handle), Is.EqualTo(expected), $"'{handle}': Microsoft naming rules (S11) - case-insensitive, extension ignored");
    }

    #endregion

    #region List

    // S4 - List: entries equal the tree; links are listed as entries but not followed; .seqeron hidden
    [Test]
    public void List_Recursive_EqualsTree_LinksNotFollowed()
    {
        JsonElementTree tree = JsonElementTree.FromOracle();
        IReadOnlyList<FileEntry> entries = _root.List("", recursive: true);
        var paths = entries.Select(e => e.Path).ToList();
        var nonLinkPaths = paths.Where(p => !tree.Links.Contains(p)).ToHashSet(StringComparer.Ordinal);

        Assert.Multiple(() =>
        {
            Assert.That(nonLinkPaths, Is.EquivalentTo(tree.NonLinkEntries), "S4: every non-link entry of the oracle tree and nothing else");
            Assert.That(paths, Does.Contain("link_out"), "a link to outside is listed as an entry");
            Assert.That(paths, Does.Contain("link_in"), "a link inside is listed as an entry");
            Assert.That(paths.Any(p => tree.Links.Any(l => p.StartsWith(l + "/", StringComparison.Ordinal))), Is.False,
                "links are not followed (S8 item 7: no listing through link_out/, link_in/, ...)");
            Assert.That(entries.Single(e => e.Path == "a/b.txt"), Is.EqualTo(new FileEntry("a/b.txt", 1, false)), "oracle tree file is 1 byte 'x'");
            Assert.That(entries.Single(e => e.Path == "a").IsDirectory, Is.True, "directory entry");
        });
    }

    // S4 - List("a") lists the directory only
    [Test]
    public void List_Directory_NonRecursive()
    {
        IReadOnlyList<FileEntry> entries = _root.List("a");

        Assert.Multiple(() =>
        {
            Assert.That(entries.Select(e => e.Path), Does.Contain("a/b.txt"), "root-relative entry path");
            Assert.That(entries.All(e => e.Path.StartsWith("a/", StringComparison.Ordinal)), Is.True, "only the children of 'a'");
        });
    }

    private sealed record JsonElementTree(HashSet<string> Links, HashSet<string> NonLinkEntries)
    {
        internal static JsonElementTree FromOracle()
        {
            var t = PathTable().Tree;
            var links = t.GetProperty("links").EnumerateArray().Select(l => l[0].GetString()!).ToHashSet(StringComparer.Ordinal);
            var entries = new HashSet<string>(StringComparer.Ordinal);
            foreach (var kind in new[] { "dirs", "files" })
                foreach (var e in t.GetProperty(kind).EnumerateArray().Select(x => x.GetString()!))
                    if (!e.StartsWith("../", StringComparison.Ordinal))
                    {
                        // every ancestor directory of an entry is an entry as well
                        string[] seg = e.Split('/');
                        for (int i = 1; i <= seg.Length; i++) entries.Add(string.Join('/', seg.Take(i)));
                    }
            return new JsonElementTree(links, entries);
        }
    }

    #endregion

    #region Reserved directory on the canonical form (M36; defect D1 / Stage-A note A1)

    // M36 - the reserved directory is reserved on the CANONICAL path, so no link that resolves back to the root
    // makes it addressable. CWE-22 mitigation order: "Inputs should be decoded and canonicalized ... before being
    // validated (CWE-180)"; INV-15 says ".seqeron is not addressable by any handle (read, write, list)".
    // Reachable before the fix through 'a/up_to_root -> ..' (relative) and through an absolute link to the root.
    [TestCase("a/up_to_root")]
    [TestCase("selfroot")]
    public void ReservedDirectory_ThroughALinkThatResolvesToTheRoot_IsStillNotAddressable(string viaLink)
    {
        Directory.CreateDirectory(Path.Combine(_tree.Root, ".seqeron"));
        string logFile = Path.Combine(_tree.Root, ".seqeron", "provenance.jsonl");
        File.WriteAllText(logFile, "{\"genuine\":1}\n");
        File.CreateSymbolicLink(Path.Combine(_tree.Root, "selfroot"), _tree.Root);   // absolute link to the root itself
        string handle = viaLink + "/.seqeron/provenance.jsonl";

        var read = Assert.Throws<WorkspaceException>(() => _root.OpenRead(handle).Dispose());
        var write = Assert.Throws<WorkspaceException>(() => _root.Write(handle, "{\"forged\":1}\n"u8, overwrite: true));
        var describe = Assert.Throws<WorkspaceException>(() => _root.Describe(handle));
        IReadOnlyList<FileEntry> listed = _root.List(viaLink);

        Assert.Multiple(() =>
        {
            Assert.That(_root.Validate(handle), Is.EqualTo(PathViolation.ReservedPath),
                "INV-15 / CWE-180: the reserved-path rule is decided on the canonical form, after every link is followed");
            Assert.That(read!.Violation, Is.EqualTo(PathViolation.ReservedPath), "the provenance log is not readable through a link");
            Assert.That(write!.Violation, Is.EqualTo(PathViolation.ReservedPath), "the provenance log is not forgeable through a link (DEC-5)");
            Assert.That(describe!.Violation, Is.EqualTo(PathViolation.ReservedPath), "the provenance log is not describable through a link");
            Assert.That(File.ReadAllText(logFile), Is.EqualTo("{\"genuine\":1}\n"), "the log on disk is untouched");
            Assert.That(listed.Any(e => e.Path.EndsWith(".seqeron", StringComparison.OrdinalIgnoreCase)), Is.False,
                "INV-15: a directory that canonicalizes to the root never lists the reserved directory");
        });
    }

    // M36 / M12 - the accept rule of M12 is unchanged for ordinary files: a link to '..' that lands on the root stays usable
    [Test]
    public void ReservedPathOnCanonicalForm_DoesNotAffectOrdinaryFilesThroughTheSameLink()
    {
        File.CreateSymbolicLink(Path.Combine(_tree.Root, "selfroot"), _tree.Root);

        Assert.Multiple(() =>
        {
            Assert.That(_root.Validate("a/up_to_root/a/b.txt"), Is.EqualTo(PathViolation.None), "M12: the canonical path is inside the root");
            Assert.That(_root.Validate("selfroot/a/b.txt"), Is.EqualTo(PathViolation.None), "an absolute link to the root is inside the root");
            Assert.That(_root.List("a/up_to_root").Select(e => e.Path), Does.Contain("a/up_to_root/a"), "ordinary entries are still listed");
        });
    }

    #endregion

    #region Non-regular files (M37; defect D4)

    // M37 - a FIFO inside the root is refused as "not a regular file" instead of blocking the tool call for ever.
    // open(2) on a FIFO blocks until the other end is opened, and MCP Cancellation says a server SHOULD "Stop processing
    // the cancelled request" and "Implementations SHOULD always enforce a maximum timeout", neither of which can reach a
    // blocking synchronous open. CWE-22's accept-known-good mitigation argues for a known-good file *type*.
    [Test, Platform("Unix")]
    public void Describe_OfAFifo_IsRefusedPromptly_NotBlocked()
    {
        string fifo = Path.Combine(_tree.Root, "pipe.fifo");
        PosixFileKinds.MakeFifo(fifo);
        WorkspaceException? failure = null;

        Task probe = Task.Run(() =>
        {
            try { _root.Describe("pipe.fifo"); }
            catch (WorkspaceException e) { failure = e; }
        });
        bool finished = probe.Wait(TimeSpan.FromSeconds(10));
        if (!finished) new FileStream(fifo, FileMode.Open, FileAccess.Write, FileShare.ReadWrite).Dispose();  // release the blocked open

        Assert.Multiple(() =>
        {
            Assert.That(finished, Is.True, "D4: Describe must not block on a FIFO (open(2) waits for a writer for ever)");
            Assert.That(failure, Is.Not.Null, "a non-regular file is refused");
            Assert.That(failure!.Error, Is.EqualTo(WorkspaceError.NotRegularFile), "the handle names something that is not a regular file");
            Assert.That(failure.Message, Does.Not.Contain(_tree.Base), "INV-14: no absolute path in the message");
        });
    }

    // M37 - the same for a write onto an existing FIFO (open with O_CREAT|O_TRUNC blocks there as well)
    [Test, Platform("Unix")]
    public void Write_OntoAFifo_IsRefusedPromptly_NotBlocked()
    {
        string fifo = Path.Combine(_tree.Root, "pipe2.fifo");
        PosixFileKinds.MakeFifo(fifo);
        WorkspaceException? failure = null;

        Task probe = Task.Run(() =>
        {
            try { _root.Write("pipe2.fifo", "abc"u8, overwrite: true); }
            catch (WorkspaceException e) { failure = e; }
        });
        bool finished = probe.Wait(TimeSpan.FromSeconds(10));
        if (!finished) new FileStream(fifo, FileMode.Open, FileAccess.Read, FileShare.ReadWrite).Dispose();

        Assert.Multiple(() =>
        {
            Assert.That(finished, Is.True, "D4: Write must not block on a FIFO");
            Assert.That(failure, Is.Not.Null, "a non-regular target is refused");
            Assert.That(failure!.Error, Is.EqualTo(WorkspaceError.NotRegularFile), "overwrite never writes into a pipe, socket or device node");
        });
    }

    // M37 - listing a directory that holds a FIFO never opens it, so the entry is reported without blocking
    [Test, Platform("Unix")]
    public void List_WithAFifoEntry_DoesNotBlock()
    {
        PosixFileKinds.MakeFifo(Path.Combine(_tree.Root, "pipe3.fifo"));

        Task<IReadOnlyList<FileEntry>> probe = Task.Run(() => _root.List(""));

        Assert.That(probe.Wait(TimeSpan.FromSeconds(10)), Is.True, "List only reads directory entries, it never opens them");
        Assert.That(probe.Result.Select(e => e.Path), Does.Contain("pipe3.fifo"), "the entry is reported");
    }

    // M37 - Describe accepts a CancellationToken and honours it, so notifications/cancelled and job_cancel can stop a long hash
    // (MCP Cancellation: "Stop processing the cancelled request"; C# SDK: "Pass this token through to any async operations")
    [Test]
    public void Describe_WithACancelledToken_StopsHashing()
    {
        _root.Write("big.bin", new byte[1_048_576]);
        using var cts = new CancellationTokenSource();
        cts.Cancel();

        Assert.Throws<OperationCanceledException>(() => _root.Describe("big.bin", cts.Token),
            "MCP Cancellation: a cancelled request stops processing");
        Assert.Throws<OperationCanceledException>(() => _root.Write("big2.bin", "abc"u8, overwrite: false, cts.Token),
            "a cancelled write does not start");
    }

    #endregion

    #region Failed write leaves nothing behind (S11; defect D6)

    // S11 - a write that fails after the parent directories were created removes them again: TestSpec M14 promises
    // "nothing created on disk" for a refused write, and section 4.1 step 5 describes Write as refusing cleanly.
    [Test]
    public void Write_ThatFailsAfterCreatingParents_RemovesThem()
    {
        string handle = "p1/p2/p3/" + new string('z', 300);   // > NAME_MAX (255 bytes), so the file cannot be created
        List<string> before = ScratchDirectory.Snapshot(_tree.Base);

        var ex = Assert.Throws<WorkspaceException>(() => _root.Write(handle, "abc"u8));

        Assert.Multiple(() =>
        {
            Assert.That(ex!.Error, Is.EqualTo(WorkspaceError.NotFound), "the file cannot be written");
            Assert.That(Directory.Exists(Path.Combine(_tree.Root, "p1")), Is.False, "D6: the directories this call created are removed again");
            Assert.That(ScratchDirectory.Snapshot(_tree.Base), Is.EqualTo(before), "the file system is unchanged after a failed write");
        });
    }

    // S11 - directories that already existed are kept: only what this call created is removed
    [Test]
    public void Write_ThatFails_KeepsPreExistingDirectories()
    {
        Directory.CreateDirectory(Path.Combine(_tree.Root, "keep", "me"));

        Assert.Throws<WorkspaceException>(() => _root.Write("keep/me/sub/" + new string('z', 300), "abc"u8));

        Assert.Multiple(() =>
        {
            Assert.That(Directory.Exists(Path.Combine(_tree.Root, "keep", "me")), Is.True, "pre-existing directories are not removed");
            Assert.That(Directory.Exists(Path.Combine(_tree.Root, "keep", "me", "sub")), Is.False, "the directory this call created is removed");
        });
    }

    #endregion

    #region List through a link handle (S13; defect D8)

    // S13 - a link *encountered while listing* is reported and not descended; a link passed as the directory handle is
    // resolved like any other handle (canonicalize, then compare - CWE-22/CWE-180), so its target is listed.
    [Test]
    public void List_OnALinkHandle_ResolvesIt_WhileLinksInsideAreNotDescended()
    {
        IReadOnlyList<FileEntry> throughHandle = _root.List("link_in");
        IReadOnlyList<FileEntry> fromRoot = _root.List("", recursive: true);

        Assert.Multiple(() =>
        {
            Assert.That(throughHandle.Select(e => e.Path), Does.Contain("link_in/b.txt"),
                "a link given as the directory handle is resolved like any other handle (algorithm doc 5.2)");
            Assert.That(fromRoot.Select(e => e.Path), Does.Contain("link_in"), "the same link is reported as an entry when encountered");
            Assert.That(fromRoot.Any(e => e.Path.StartsWith("link_in/", StringComparison.Ordinal)), Is.False,
                "a link encountered while listing is not descended, so a recursive listing cannot be steered out of the root");
            Assert.That(_root.List("link_in").All(e => ScratchDirectory.IsInside(CanonicalRoot, ScratchDirectory.Canonical(_root.Resolve(e.Path)))), Is.True,
                "INV-1 still holds for every entry reached through the link handle");
        });
    }

    #endregion

    #region Lone surrogates in a handle (M39; defect D3)

    // M39 - a handle can never carry an unpaired surrogate, so a FileHandle.Path can never reach the RFC 8785
    // canonicaliser with invalid Unicode in it (RFC 8785 3.2.2.2 "lone surrogates ... MUST cause a compliant JCS
    // implementation to terminate"; INV-11 depends on every input path). The code is IllegalCharacter, the same
    // rule 6d that rejects the other characters that cannot be part of a portable name.
    [TestCase("loneHighInName")]
    [TestCase("loneLowInName")]
    [TestCase("loneHighSegment")]
    [TestCase("loneHighInSubdirectory")]
    public void Validate_HandleWithALoneSurrogate_IsIllegalCharacter(string caseId)
    {
        string handle = caseId switch
        {
            "loneHighInName" => "x\uD800.txt",
            "loneLowInName" => "x\uDC00.txt",
            "loneHighSegment" => "\uD800",
            "loneHighInSubdirectory" => "a/\uDBFFb.txt",
            _ => throw new ArgumentOutOfRangeException(nameof(caseId)),
        };

        Assert.Multiple(() =>
        {
            Assert.That(_root.Validate(handle), Is.EqualTo(PathViolation.IllegalCharacter),
                "D3: an unpaired surrogate is not a valid name character (RFC 8785 3.2.2.2 / INV-11)");
            Assert.That(Assert.Throws<WorkspaceException>(() => _root.Write(handle, "abc"u8))!.Violation,
                Is.EqualTo(PathViolation.IllegalCharacter), "and no file with such a name is ever created");
        });
    }

    // M39 - a valid surrogate pair in a name is still accepted and addresses its file
    [Test]
    public void Validate_HandleWithAValidSurrogatePair_IsAccepted()
    {
        const string handle = "\U0001F600.txt";

        FileHandle written = _root.Write(handle, "abc"u8);

        Assert.Multiple(() =>
        {
            Assert.That(_root.Validate(handle), Is.EqualTo(PathViolation.None), "a paired surrogate is valid Unicode and a valid file name");
            Assert.That(written.Sha256, Is.EqualTo("ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"), "FIPS 180-4 'abc'");
        });
    }

    #endregion

    #region Stage-A edge cases without a test (S14)

    // S14 / A3 - a bare segment of three or more periods. Microsoft documents that "A segment of three or more periods
    // isn't normalized and is actually a valid file/directory name", but the same page also says "Do not end a file or
    // directory name with a space or a period", and rule 6e implements the latter, so '...' is rejected on every OS.
    [TestCase("...")]
    [TestCase("....")]
    [TestCase("a/...")]
    public void Validate_BareDotRun_IsTrailingDotOrSpace(string handle)
    {
        Assert.That(_root.Validate(handle), Is.EqualTo(PathViolation.TrailingDotOrSpace),
            "Microsoft naming rules: a name must not end with a period (portability of the workspace across platforms)");
    }

    // S14 / A3 - a segment that only *starts* with periods is accepted ("it is acceptable to specify a period as the first character")
    [TestCase("...x")]
    [TestCase(".hidden")]
    public void Validate_LeadingDotRun_IsAccepted(string handle)
    {
        Assert.That(_root.Validate(handle), Is.EqualTo(PathViolation.None),
            "Microsoft naming rules: 'it is acceptable to specify a period as the first character of a name'");
    }

    // S14 / L1 - a hard link inside the root to a file outside it is read through its handle: the helper judges symbolic
    // links, not inode identity (the scope of CWE-59). This pins the documented limitation, it does not endorse it.
    [Test, Platform("Unix")]
    public void HardLinkToAFileOutsideTheRoot_IsReadThroughItsHandle_LimitationL1()
    {
        Directory.CreateDirectory(_tree.Outside);
        string target = Path.Combine(_tree.Outside, "secret.txt");
        File.WriteAllBytes(target, "abc"u8.ToArray());
        PosixFileKinds.MakeHardLink(target, Path.Combine(_tree.Root, "hard.txt"));

        Assert.Multiple(() =>
        {
            Assert.That(_root.Validate("hard.txt"), Is.EqualTo(PathViolation.None),
                "L1: a hard link is indistinguishable from an ordinary file by path inspection");
            Assert.That(_root.Describe("hard.txt").Sha256, Is.EqualTo("ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"),
                "L1: the content of the shared inode is read (FIPS 180-4 'abc'); keeping hard links out of a workspace is the operator's duty");
        });
    }

    // S14 - lengths are not part of the handle grammar: POSIX leaves {NAME_MAX} and {PATH_MAX} implementation-defined,
    // so neither a 300-byte component nor a 5,000-byte path is a *lexical* violation; a component above the file
    // system's NAME_MAX is refused by the file system at create time instead (WorkspaceError.NotFound).
    [Test]
    public void ComponentAndPathLength_AreNotPartOfTheGrammar()
    {
        string longComponent = new('n', 300);
        string longPath = string.Join('/', Enumerable.Repeat("dddddddddddddddddddddddddddddddd", 160)) + "/f.txt";   // > 4,096 bytes

        var tooLong = Assert.Throws<WorkspaceException>(() => _root.Write(longComponent, "abc"u8));

        Assert.Multiple(() =>
        {
            Assert.That(_root.Validate(longComponent), Is.EqualTo(PathViolation.None), "no portable component-length rule is part of the grammar");
            Assert.That(_root.Validate(longPath), Is.EqualTo(PathViolation.None), "no portable path-length rule is part of the grammar");
            Assert.That(tooLong!.Error, Is.EqualTo(WorkspaceError.NotFound), "a component above NAME_MAX is refused by the file system");
        });
    }

    // S14 - handles are never normalized (INV-3), so the NFC and the NFD spelling of the same name address two files,
    // and two handles differing only in case address two files on a case-sensitive file system.
    [Test]
    public void NfcAndNfd_AndCaseDifferingHandles_AddressDistinctFiles()
    {
        const string nfc = "caf\u00e9.txt";          // é as U+00E9
        const string nfd = "cafe\u0301.txt";         // e + U+0301

        FileHandle a = _root.Write(nfc, "abc"u8);
        FileHandle b = _root.Write(nfd, "abd"u8);
        FileHandle lower = _root.Write("case.txt", "abc"u8);
        FileHandle upper = _root.Write("CASE.txt", "abd"u8);

        Assert.Multiple(() =>
        {
            Assert.That(_root.Describe(nfc).Sha256, Is.EqualTo(a.Sha256), "INV-3: no Unicode normalization, the NFC handle keeps its own file");
            Assert.That(_root.Describe(nfd).Sha256, Is.EqualTo(b.Sha256), "the NFD handle addresses a second, different file");
            Assert.That(a.Sha256, Is.Not.EqualTo(b.Sha256), "the two files hold different bytes");
            Assert.That(_root.Describe("case.txt").Sha256, Is.EqualTo(lower.Sha256), "POSIX handles are case-sensitive");
            Assert.That(_root.Describe("CASE.txt").Sha256, Is.EqualTo(upper.Sha256),
                "a case-differing handle is a second file here; Microsoft 'Do not assume case sensitivity' means a workspace is not portable in this respect");
        });
    }

    #endregion

    #region Totality (INV-2)

    // S3 - Validate never throws; agrees with Resolve (None iff Resolve succeeds); seeded fuzz incl. NUL, lone surrogates, 100,000 chars
    [Test]
    public void Validate_IsTotal_AndAgreesWithResolve()
    {
        var rng = new Random(20261223);
        const string alphabet = "ab./\\:*?<>|\"% \0\uD800\uDC00\u00e9\t\u0001-_~";
        var inputs = new List<string>
        {
            new string('a', 100_000), new string('/', 100_000), new string('.', 100_000), "a/" + new string('b', 100_000),
            "\0", "\uD800", "a\uDFFFb", "\uD800\uD800/x", new string('\0', 100_000),
        };
        while (inputs.Count < 1000)
        {
            int len = rng.Next(0, 40);
            var chars = new char[len];
            for (int i = 0; i < len; i++) chars[i] = alphabet[rng.Next(alphabet.Length)];
            inputs.Add(new string(chars));
        }

        foreach (string s in inputs)
        {
            PathViolation v = default;
            Assert.DoesNotThrow(() => v = _root.Validate(s), "INV-2: Validate is total (S8 item 3: reject, never crash)");
            bool resolved;
            try { _root.Resolve(s); resolved = true; }
            catch (WorkspaceException) { resolved = false; }

            Assert.That(resolved, Is.EqualTo(v == PathViolation.None),
                $"INV-2: Validate == None iff Resolve succeeds (input length {s.Length}, violation {v})");
        }
    }

    #endregion
}
