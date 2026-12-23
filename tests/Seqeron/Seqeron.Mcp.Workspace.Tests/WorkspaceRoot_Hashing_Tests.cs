// MCP-WORKSPACE-001 - Workspace file handles: SHA-256 content hash, Describe / Verify / Write round trip
// (research-grade, alpha, not for clinical or diagnostic use)
//
// Evidence: docs/Evidence/MCP-WORKSPACE-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-WORKSPACE-001.md   (M1-M7, M15, M16)
// Source:   NIST FIPS 180-4 https://doi.org/10.6028/NIST.FIPS.180-4 (example "abc"; one million 'a')
//           IETF RFC 6234 https://www.rfc-editor.org/rfc/rfc6234 (section 8.5 TEST1, TEST2_1, TEST3)
//           NIST CAVP SHAVS 11.0 SHA256ShortMsg.rsp (Len = 0, 8, 16, 24)
//           Oracle: tools/review/oracles/B34/workspace_oracle.py (hashlib = GNU sha256sum), TestData/Workspace/workspace_sha256_fixtures.jsonl.gz

using System.Text;
using NUnit.Framework;
using Seqeron.Mcp.Workspace.Tests.Helpers;
using static Seqeron.Mcp.Workspace.Tests.Helpers.WorkspaceOracleData;

namespace Seqeron.Mcp.Workspace.Tests;

[TestFixture]
public class WorkspaceRoot_Hashing_Tests
{
    private ScratchDirectory _scratch = null!;
    private string _rootDir = null!;
    private WorkspaceRoot _root = null!;

    [SetUp]
    public void SetUp()
    {
        _scratch = new ScratchDirectory();
        _rootDir = Path.Combine(_scratch.Base, "root");
        Directory.CreateDirectory(_rootDir);
        _root = WorkspaceRoot.Open(_rootDir);
    }

    [TearDown]
    public void TearDown() => _scratch.Dispose();

    private FileHandle DescribeBytes(string name, byte[] data)
    {
        File.WriteAllBytes(Path.Combine(_rootDir, name), data);
        return _root.Describe(name);
    }

    public static IEnumerable<string> AllFixtureIds() => HashFixtures().Select(f => f.Id);

    #region WorkspaceRoot.Describe - published vectors

    // M1 - SHA-256("abc") from a FILE = ba7816bf...15ad, size 3 (FIPS 180-4 example; RFC 6234 TEST1)
    [Test]
    public void Describe_Abc_MatchesFips180Example()
    {
        FileHandle h = DescribeBytes("abc.txt", "abc"u8.ToArray());

        Assert.Multiple(() =>
        {
            Assert.That(h.Size, Is.EqualTo(3), "size of 'abc' (3 bytes)");
            Assert.That(h.Sha256, Is.EqualTo("ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"),
                "FIPS 180-4 example / RFC 6234 TEST1: SHA-256('abc')");
            Assert.That(h.Path, Is.EqualTo("abc.txt"), "handle path is root-relative and '/'-separated (TestSpec section 2)");
        });
    }

    // M2 - SHA-256 of the empty file = e3b0c442...b855, size 0 (CAVP Len = 0; sha256sum)
    [Test]
    public void Describe_EmptyFile_MatchesCavpLen0()
    {
        FileHandle h = DescribeBytes("empty.bin", Array.Empty<byte>());

        Assert.Multiple(() =>
        {
            Assert.That(h.Size, Is.EqualTo(0), "empty file has size 0");
            Assert.That(h.Sha256, Is.EqualTo("e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"),
                "NIST CAVP SHA256ShortMsg Len=0: SHA-256 of the empty message");
        });
    }

    // M3 - RFC 6234 TEST2_1: 56-byte (448-bit) message
    [Test]
    public void Describe_Rfc6234Test2_1_Matches()
    {
        FileHandle h = DescribeBytes("t2.txt", Encoding.ASCII.GetBytes("abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq"));

        Assert.Multiple(() =>
        {
            Assert.That(h.Size, Is.EqualTo(56), "448-bit message is 56 bytes (RFC 6234 TEST2_1)");
            Assert.That(h.Sha256, Is.EqualTo("248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1"),
                "RFC 6234 section 8.5 TEST2_1 / FIPS 180-4 two-block example");
        });
    }

    // M4 - one million 'a' read from a file through the streaming path (RFC 6234 TEST3)
    [Test]
    public void Describe_MillionA_StreamingMatchesRfc6234Test3()
    {
        var data = new byte[1_000_000];
        Array.Fill(data, (byte)'a');
        FileHandle h = DescribeBytes("million.bin", data);

        Assert.Multiple(() =>
        {
            Assert.That(h.Size, Is.EqualTo(1_000_000), "one million bytes");
            Assert.That(h.Sha256, Is.EqualTo("cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0"),
                "RFC 6234 TEST3 / FIPS 180-4: SHA-256 of one million 'a'");
        });
    }

    // M5 - NIST CAVP SHA256ShortMsg Len = 8, 16, 24
    [TestCase("d3", "28969cdfa74a12c82f3bad960b0b000aca2ac329deea5c2328ebc6f2ba9802c1")]
    [TestCase("11af", "5ca7133fa735326081558ac312c620eeca9970d1e70a4b95533d956f072d1f98")]
    [TestCase("b4190e", "dff2e73091f6c05e528896c4c831b9448653dc2ff043528f6769437bc7b975c2")]
    public void Describe_CavpShortMessages_Match(string messageHex, string expected)
    {
        byte[] msg = Convert.FromHexString(messageHex);
        FileHandle h = DescribeBytes("cavp.bin", msg);

        Assert.Multiple(() =>
        {
            Assert.That(h.Size, Is.EqualTo(msg.Length), "size equals message length (CAVP Len / 8)");
            Assert.That(h.Sha256, Is.EqualTo(expected), $"NIST CAVP SHA256ShortMsg.rsp, Msg = {messageHex}");
        });
    }

    #endregion

    #region WorkspaceRoot.Describe / Sha256Hex - oracle fixtures and entry-point consistency

    // M6 - all 10 oracle rows (published vectors + buffer-boundary fixtures ramp 65,537 / lcg 300,001 / zeros 1 MiB)
    [TestCaseSource(nameof(AllFixtureIds))]
    public void Describe_OracleFixture_MatchesHashlib(string id)
    {
        HashFixture f = Fixture(id);
        FileHandle h = DescribeBytes("fixture.bin", f.Bytes);

        Assert.Multiple(() =>
        {
            Assert.That(h.Size, Is.EqualTo(f.Size), $"{id}: size equals the oracle row");
            Assert.That(h.Sha256, Is.EqualTo(f.Sha256), $"{id}: digest equals Python hashlib = GNU sha256sum (oracle workspace_oracle.py)");
        });
    }

    [Test]
    public void OracleCorpus_HasTenRows()
    {
        Assert.That(HashFixtures(), Has.Count.EqualTo(10), "TestSpec section 4: workspace_sha256_fixtures has 10 rows");
    }

    // M7 - Sha256Hex(span) == Sha256Hex(stream) == Describe, 64 lower-case hex characters (INV-4)
    [TestCaseSource(nameof(AllFixtureIds))]
    public void Sha256Hex_AllEntryPointsAgree(string id)
    {
        HashFixture f = Fixture(id);
        FileHandle h = DescribeBytes("fixture.bin", f.Bytes);
        using var ms = new MemoryStream(f.Bytes);

        string fromSpan = WorkspaceRoot.Sha256Hex(f.Bytes.AsSpan());
        string fromStream = WorkspaceRoot.Sha256Hex(ms);

        Assert.Multiple(() =>
        {
            Assert.That(fromSpan, Is.EqualTo(f.Sha256), $"{id}: span entry point equals the oracle digest");
            Assert.That(fromStream, Is.EqualTo(f.Sha256), $"{id}: stream entry point equals the oracle digest");
            Assert.That(h.Sha256, Is.EqualTo(f.Sha256), $"{id}: Describe equals the oracle digest");
            Assert.That(fromSpan, Does.Match("^[0-9a-f]{64}$"), "FIPS 180-4: 256-bit digest as 64 lower-case hex characters (DEC-6)");
        });
    }

    // M7 / INV-5 - the result does not depend on the read-buffer size: a stream that returns 1 byte per Read gives the same digest
    [Test]
    public void Sha256Hex_Stream_IndependentOfChunking()
    {
        HashFixture f = Fixture("ramp_65537");
        using var oneByte = new OneByteAtATimeStream(f.Bytes);

        Assert.That(WorkspaceRoot.Sha256Hex(oneByte), Is.EqualTo(f.Sha256),
            "INV-5: streaming digest is independent of how many bytes each Read returns (hashlib oracle)");
    }

    private sealed class OneByteAtATimeStream(byte[] data) : MemoryStream(data)
    {
        public override int Read(byte[] buffer, int offset, int count) => base.Read(buffer, offset, Math.Min(count, 1));
        public override int Read(Span<byte> buffer) => base.Read(buffer[..Math.Min(buffer.Length, 1)]);
    }

    #endregion

    #region WorkspaceRoot.Write / Describe round trip

    // M15 - write the 'abc' fixture to new/sub/f.txt: handle equals oracle size + digest; parent directories created inside the root
    [Test]
    public void Write_ThenDescribe_RoundTripEqualsOracle()
    {
        HashFixture abc = Fixture("abc");

        FileHandle written = _root.Write("new/sub/f.txt", abc.Bytes);
        FileHandle described = _root.Describe("new/sub/f.txt");

        Assert.Multiple(() =>
        {
            Assert.That(written.Size, Is.EqualTo(abc.Size), "FIPS 180-4 'abc': 3 bytes");
            Assert.That(written.Sha256, Is.EqualTo(abc.Sha256), "digest of the written bytes equals the oracle (FIPS 180-4 example)");
            Assert.That(written.Path, Is.EqualTo("new/sub/f.txt"), "root-relative '/' separated path");
            Assert.That(described, Is.EqualTo(written), "Describe after Write returns the same handle");
            Assert.That(Directory.Exists(Path.Combine(_rootDir, "new", "sub")), Is.True, "parent directories are created inside the root");
            Assert.That(File.ReadAllBytes(Path.Combine(_rootDir, "new", "sub", "f.txt")), Is.EqualTo(abc.Bytes), "file content is the written bytes");
        });
    }

    // M15 - no silent overwrite (documented API contract): AlreadyExists, content unchanged
    [Test]
    public void Write_ExistingFile_WithoutOverwrite_ThrowsAlreadyExists()
    {
        _root.Write("f.txt", "abc"u8);

        var ex = Assert.Throws<WorkspaceException>(() => _root.Write("f.txt", "other"u8));

        Assert.Multiple(() =>
        {
            Assert.That(ex!.Error, Is.EqualTo(WorkspaceError.AlreadyExists), "TestSpec M15: second write without overwrite -> AlreadyExists");
            Assert.That(File.ReadAllText(Path.Combine(_rootDir, "f.txt")), Is.EqualTo("abc"), "the existing content is untouched");
        });
    }

    // M15 - overwrite: true replaces; the new handle is that of the new bytes (empty message digest, CAVP Len=0)
    [Test]
    public void Write_ExistingFile_WithOverwrite_Replaces()
    {
        _root.Write("f.txt", "abc"u8);

        FileHandle replaced = _root.Write("f.txt", ReadOnlySpan<byte>.Empty, overwrite: true);

        Assert.Multiple(() =>
        {
            Assert.That(replaced.Size, Is.EqualTo(0), "replaced by an empty file");
            Assert.That(replaced.Sha256, Is.EqualTo("e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"),
                "CAVP Len=0 digest of the empty message");
            Assert.That(new FileInfo(Path.Combine(_rootDir, "f.txt")).Length, Is.EqualTo(0), "file on disk is empty");
        });
    }

    #endregion

    #region WorkspaceRoot.Verify

    // M16 - unchanged -> same handle
    [Test]
    public void Verify_Unchanged_ReturnsSameHandle()
    {
        FileHandle h = _root.Write("v.txt", "abc"u8);

        Assert.That(_root.Verify(h), Is.EqualTo(h), "TestSpec M16: unchanged file -> same handle");
    }

    // M16 - one byte changed ('abc' -> 'abd': same size, different digest) -> StaleHandle
    [Test]
    public void Verify_OneByteChanged_ThrowsStaleHandle()
    {
        FileHandle h = _root.Write("v.txt", "abc"u8);
        File.WriteAllBytes(Path.Combine(_rootDir, "v.txt"), "abd"u8.ToArray());

        var ex = Assert.Throws<WorkspaceException>(() => _root.Verify(h));

        Assert.That(ex!.Error, Is.EqualTo(WorkspaceError.StaleHandle),
            "INV-4: different bytes give a different SHA-256 (FIPS 180-4), so the handle is stale");
    }

    // M16 - size changed -> StaleHandle (abc vs empty digests differ, S13)
    [Test]
    public void Verify_SizeChanged_ThrowsStaleHandle()
    {
        FileHandle h = _root.Write("v.txt", "abc"u8);
        File.WriteAllBytes(Path.Combine(_rootDir, "v.txt"), Array.Empty<byte>());

        var ex = Assert.Throws<WorkspaceException>(() => _root.Verify(h));

        Assert.That(ex!.Error, Is.EqualTo(WorkspaceError.StaleHandle), "size 3 -> 0 (and digest ba78... -> e3b0...) is stale");
    }

    // M16 - deleted -> NotFound
    [Test]
    public void Verify_Deleted_ThrowsNotFound()
    {
        FileHandle h = _root.Write("v.txt", "abc"u8);
        File.Delete(Path.Combine(_rootDir, "v.txt"));

        var ex = Assert.Throws<WorkspaceException>(() => _root.Verify(h));

        Assert.That(ex!.Error, Is.EqualTo(WorkspaceError.NotFound), "TestSpec M16: deleted -> NotFound");
    }

    // TestSpec section 2 (Describe notes): "NotFound if absent or a directory"
    [Test]
    public void Describe_AbsentOrDirectory_ThrowsNotFound()
    {
        Directory.CreateDirectory(Path.Combine(_rootDir, "d"));

        var absent = Assert.Throws<WorkspaceException>(() => _root.Describe("nope.txt"));
        var dir = Assert.Throws<WorkspaceException>(() => _root.Describe("d"));

        Assert.Multiple(() =>
        {
            Assert.That(absent!.Error, Is.EqualTo(WorkspaceError.NotFound), "absent file -> NotFound (TestSpec section 2)");
            Assert.That(dir!.Error, Is.EqualTo(WorkspaceError.NotFound), "a directory has no content hash -> NotFound (TestSpec section 2)");
        });
    }

    #endregion
}
