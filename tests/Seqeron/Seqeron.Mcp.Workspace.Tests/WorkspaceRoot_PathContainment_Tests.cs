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
