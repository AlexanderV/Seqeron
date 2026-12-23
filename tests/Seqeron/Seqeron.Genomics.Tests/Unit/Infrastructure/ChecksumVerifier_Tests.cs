// DATA-RESOURCES-001 - Resource provider layer: digest computation and file verification
// Evidence: docs/Evidence/DATA-RESOURCES-001-Evidence.md
// TestSpec: tests/TestSpecs/DATA-RESOURCES-001.md
// Source: RFC 1321 (MD5) test suite - https://www.rfc-editor.org/rfc/rfc1321 ; GNU coreutils md5sum / sha256sum (S13)
//         Oracle: tools/review/oracles/B29/data_resources_oracle.py (`digest` rows: hashlib = md5sum / sha1sum / sha256sum)

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Infrastructure;

[TestFixture]
public class ChecksumVerifier_Tests
{
    private static readonly string[] Ids = ["empty", "abc", "fasta", "bytes256", "gtf", "vcf"];

    private static string Expected(JsonElement row, ChecksumAlgorithm a) => row.GetProperty(a switch
    {
        ChecksumAlgorithm.Md5 => "md5",
        ChecksumAlgorithm.Sha1 => "sha1",
        _ => "sha256",
    }).GetString()!;

    /// <summary>Returns at most 3 bytes per read, so a streaming implementation sees many chunks (INV-1).</summary>
    private sealed class ChunkedStream : MemoryStream
    {
        public ChunkedStream(byte[] data) : base(data) { }
        public override int Read(byte[] buffer, int offset, int count) => base.Read(buffer, offset, Math.Min(count, 3));
        public override int Read(Span<byte> buffer) => base.Read(buffer[..Math.Min(buffer.Length, 3)]);
        public override ValueTask<int> ReadAsync(Memory<byte> buffer, CancellationToken cancellationToken = default) =>
            base.ReadAsync(buffer[..Math.Min(buffer.Length, 3)], cancellationToken);
        public override Task<int> ReadAsync(byte[] buffer, int offset, int count, CancellationToken cancellationToken) =>
            base.ReadAsync(buffer, offset, Math.Min(count, 3), cancellationToken);
    }

    #region ComputeHex(ReadOnlySpan<byte>, ChecksumAlgorithm)

    // M7 - every oracle digest row, all three algorithms, one-shot (hashlib = md5sum / sha256sum).
    [Test]
    public void ComputeHex_AllOracleRows_EqualHashlib()
    {
        Assert.Multiple(() =>
        {
            foreach (string id in Ids)
            {
                var row = ResourceKit.Row(ResourceKit.ChecksumCorpus, "digest", id);
                byte[] body = Convert.FromHexString(row.GetProperty("body_hex").GetString()!);
                foreach (var alg in Enum.GetValues<ChecksumAlgorithm>())
                    Assert.That(ChecksumVerifier.ComputeHex(body, alg), Is.EqualTo(Expected(row, alg)), $"oracle digest row '{id}', {alg} (hashlib)");
            }
        });
    }

    // M7 - RFC 1321 known answers: MD5("") and MD5("abc"); lower-case hex.
    [Test]
    public void ComputeHex_Md5KnownAnswers_Rfc1321()
    {
        Assert.Multiple(() =>
        {
            Assert.That(ChecksumVerifier.ComputeHex([], ChecksumAlgorithm.Md5), Is.EqualTo("d41d8cd98f00b204e9800998ecf8427e"), "RFC 1321 A.5: MD5(\"\")");
            Assert.That(ChecksumVerifier.ComputeHex("abc"u8, ChecksumAlgorithm.Md5), Is.EqualTo("900150983cd24fb0d6963f7d28e17f72"), "RFC 1321 A.5: MD5(\"abc\")");
        });
    }

    // M7 - the output is lower-case hex of the right width (32 / 40 / 64 digits).
    [Test]
    public void ComputeHex_OutputIsLowerCaseHexOfAlgorithmWidth()
    {
        Assert.Multiple(() =>
        {
            Assert.That(ChecksumVerifier.ComputeHex("abc"u8, ChecksumAlgorithm.Md5), Does.Match("^[0-9a-f]{32}$"), "md5 = 128 bit (RFC 1321)");
            Assert.That(ChecksumVerifier.ComputeHex("abc"u8, ChecksumAlgorithm.Sha1), Does.Match("^[0-9a-f]{40}$"), "sha1 = 160 bit");
            Assert.That(ChecksumVerifier.ComputeHex("abc"u8, ChecksumAlgorithm.Sha256), Does.Match("^[0-9a-f]{64}$"), "sha256 = 256 bit");
        });
    }

    #endregion

    #region ComputeHexAsync(Stream, ChecksumAlgorithm, CancellationToken)

    // M7 / INV-1 - streaming over 3-byte chunks equals the one-shot digest equals the oracle.
    [Test]
    public async Task ComputeHexAsync_ThreeByteChunks_EqualsOneShotAndOracle()
    {
        foreach (string id in Ids)
        {
            var row = ResourceKit.Row(ResourceKit.ChecksumCorpus, "digest", id);
            byte[] body = Convert.FromHexString(row.GetProperty("body_hex").GetString()!);
            foreach (var alg in Enum.GetValues<ChecksumAlgorithm>())
            {
                using var stream = new ChunkedStream(body);

                string streamed = await ChecksumVerifier.ComputeHexAsync(stream, alg);

                Assert.That(streamed, Is.EqualTo(Expected(row, alg)), $"INV-1: streaming digest of '{id}' ({alg}) equals hashlib");
                Assert.That(streamed, Is.EqualTo(ChecksumVerifier.ComputeHex(body, alg)), $"INV-1: streaming = one-shot for '{id}' ({alg})");
            }
        }
    }

    #endregion

    #region VerifyFileAsync(string, ChecksumAlgorithm, string, CancellationToken)

    // M7 - a file whose digest equals the oracle value verifies; a wrong digest does not.
    [Test]
    public async Task VerifyFileAsync_RightAndWrongDigest()
    {
        using var temp = new TempDir();
        var row = ResourceKit.Row(ResourceKit.ChecksumCorpus, "digest", "fasta");
        string path = temp.Write("fasta.bin", Convert.FromHexString(row.GetProperty("body_hex").GetString()!));
        string md5 = row.GetProperty("md5").GetString()!;
        string wrong = (md5[0] == '0' ? "1" : "0") + md5[1..];

        Assert.Multiple(async () =>
        {
            Assert.That(await ChecksumVerifier.VerifyFileAsync(path, ChecksumAlgorithm.Md5, md5), Is.True, "file digest = oracle md5 (hashlib)");
            Assert.That(await ChecksumVerifier.VerifyFileAsync(path, ChecksumAlgorithm.Sha256, row.GetProperty("sha256").GetString()!), Is.True, "file digest = oracle sha256");
            Assert.That(await ChecksumVerifier.VerifyFileAsync(path, ChecksumAlgorithm.Md5, wrong), Is.False, "one flipped hex digit must fail");
        });
    }

    // M7 - the empty file verifies against MD5("") (the IMGT self-entry value, Evidence S7.1).
    [Test]
    public async Task VerifyFileAsync_EmptyFile_VerifiesAgainstEmptyInputMd5()
    {
        using var temp = new TempDir();
        string path = temp.Write("empty.bin", []);

        Assert.That(await ChecksumVerifier.VerifyFileAsync(path, ChecksumAlgorithm.Md5, "d41d8cd98f00b204e9800998ecf8427e"), Is.True, "RFC 1321: MD5(\"\")");
    }

    #endregion
}
