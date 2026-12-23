// MHC-WEIGHTS-001 — shared inputs of the MHCflurry model-pack reader / converter / validator tests (B29, phase U4).
// Evidence: docs/Evidence/MHC-WEIGHTS-001-Evidence.md (S2, S4, S6, S7, "U2 addendum")
// TestSpec: tests/TestSpecs/MHC-WEIGHTS-001.md (§4 data paragraph, §5.3 "Helper (test-only)")
// Source: NumPy .npy/.npz binary format, numpy/lib/_format_impl.py
//         https://raw.githubusercontent.com/numpy/numpy/main/numpy/lib/_format_impl.py (S6 points 1-6)
//         MHCflurry 2.5.45 (Apache-2.0) common.py — numpy.savez(**{"array_%d" % i: w}) (S2 point 3)
//         FIPS 180-4 SHA-256 https://csrc.nist.gov/pubs/fips/180-4/upd1/final (S7)
// Oracle: tools/review/oracles/B29/mhc_weights_oracle.py (rows in TestData/Mhcflurry/mhc_weights_*_oracle.jsonl.gz;
//         committed artefacts mhcflurry_tiny_pack.bin / mhcflurry_tiny_model_dir.zip).
// Research-grade, alpha, not for clinical or diagnostic use.
//
// Nothing in this file is derived from the C# implementation: the .npy/.npz writers below are written from the
// NumPy format specification (S6) so that malformed-input cases can be hand-built byte by byte.

using System.IO.Compression;
using System.Security.Cryptography;
using System.Text;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

internal static class MhcflurryPackTestData
{
    /// <summary>Oracle corpus names (resolved by <see cref="OracleData"/>, stored gzipped).</summary>
    internal const string SyntheticOracle = "mhc_weights_synthetic_oracle.jsonl";

    internal const string NamesOracle = "mhc_weights_allele_names_oracle.jsonl";

    internal const string RealOracle = "mhc_weights_real_oracle.jsonl";

    /// <summary>The committed `MHCF` v1 pack of the 3 synthetic networks (69,112 B), written by the oracle.</summary>
    internal const string TinyPackResource = "Seqeron.Genomics.Tests.TestData.Mhcflurry.mhcflurry_tiny_pack.bin";

    /// <summary>The committed synthetic MHCflurry-2020-style model directory (zip of <c>models.combined/</c>).</summary>
    internal const string TinyModelDirResource = "Seqeron.Genomics.Tests.TestData.Mhcflurry.mhcflurry_tiny_model_dir.zip";

    /// <summary>Model names of the tiny directory, in manifest order (oracle <c>meta.model_names</c>).</summary>
    internal static readonly string[] TinyModelNames =
    [
        "PAN-CLASS1-1-00000000a11ce000",
        "PAN-CLASS1-1-00000000a11ce001",
        "PAN-CLASS1-1-00000000a11ce002",
    ];

    /// <summary>sha256 of the committed tiny pack body (oracle <c>meta.pack_sha256</c>).</summary>
    internal const string TinyPackSha256 = "ee656c75831a9a34bac9ace0e1ec051abb78233a47295d2e8e043e3827d9776e";

    /// <summary>The 37-residue HLA-A*02:01 pseudosequence of the 2020 release (S4 point 1).</summary>
    internal const string A0201 = "YFAMYGEKVAHTHVDTLYGVRYDHYYTWAVLAYTWYA";

    /// <summary>The 37-residue HLA-B*07:02 pseudosequence of the 2020 release (S4 point 1).</summary>
    internal const string B0702 = "YYSEYRNIYAQTDESNLYGLSYDDYYTWAERAYEWYA";

    /// <summary>Environment variable that points at the external 2020 pan <c>models.combined</c> directory (ASM-5).</summary>
    internal const string PanDirVariable = "SEQERON_MHCFLURRY_PAN_DIR";

    /// <summary>The Assume message of the external-data tests (TestSpec §4, ASM-5); never Assert.Ignore.</summary>
    internal const string ExternalDataReason =
        "requires external data: set SEQERON_MHCFLURRY_PAN_DIR (hand-off package)";

    #region Oracle rows

    /// <summary>All rows of an oracle corpus.</summary>
    internal static List<JsonElement> Rows(string corpus) => OracleData.ReadRows(corpus);

    /// <summary>The rows of one <c>kind</c> of an oracle corpus, in file order.</summary>
    internal static List<JsonElement> Rows(string corpus, string kind) =>
        OracleData.ReadRows(corpus).Where(r => r.GetProperty("kind").GetString() == kind).ToList();

    /// <summary>The single row of one <c>kind</c>.</summary>
    internal static JsonElement Row(string corpus, string kind) => Rows(corpus, kind).Single();

    /// <summary>A JSON number that the oracle writes as <c>null</c> for NaN.</summary>
    internal static double NumberOrNaN(JsonElement e) =>
        e.ValueKind == JsonValueKind.Null ? double.NaN : e.GetDouble();

    /// <summary>A JSON array of numbers (<c>null</c> = NaN).</summary>
    internal static double[] Numbers(JsonElement e) => e.EnumerateArray().Select(NumberOrNaN).ToArray();

    /// <summary>A JSON array of integers.</summary>
    internal static int[] Integers(JsonElement e) => e.EnumerateArray().Select(x => x.GetInt32()).ToArray();

    /// <summary>The <c>config_json</c> of one oracle <c>config_case</c> row (e.g. <c>ff_ok</c>, <c>skip_ok</c>).</summary>
    internal static string ConfigCase(string name) =>
        Rows(SyntheticOracle, "config_case")
            .Single(r => r.GetProperty("name").GetString() == name)
            .GetProperty("config_json").GetString()!;

    #endregion

    #region manifest.csv writing (RFC 4180, as Python's csv.writer stores it)

    /// <summary>
    /// Builds a <c>manifest.csv</c> with the required header and the given rows; the <c>config_json</c> field is
    /// quoted and its inner quotes doubled, exactly as <c>csv.writer</c> writes it (S2 point 4, RFC 4180).
    /// </summary>
    internal static string ManifestCsv(params (string ModelName, string Allele, string ConfigJson)[] rows)
    {
        var sb = new StringBuilder("model_name,allele,config_json\n");
        foreach ((string name, string allele, string config) in rows)
        {
            sb.Append(name).Append(',').Append(allele).Append(',')
              .Append('"').Append(config.Replace("\"", "\"\"", StringComparison.Ordinal)).Append('"').Append('\n');
        }
        return sb.ToString();
    }

    #endregion

    #region Committed artefacts

    /// <summary>Reads an embedded resource into memory.</summary>
    internal static byte[] Resource(string resourceName)
    {
        var asm = typeof(MhcflurryPackTestData).Assembly;
        using Stream s = asm.GetManifestResourceStream(resourceName)
            ?? throw new InvalidOperationException($"Embedded resource '{resourceName}' not found.");
        using var ms = new MemoryStream();
        s.CopyTo(ms);
        return ms.ToArray();
    }

    /// <summary>The committed tiny `MHCF` v1 pack (no checksum trailer).</summary>
    internal static byte[] TinyPack() => Resource(TinyPackResource);

    /// <summary>The committed tiny pack with the ASM-1 trailer <c>"MHCS" ‖ SHA-256(body)</c> appended.</summary>
    internal static byte[] TinyPackWithChecksum()
    {
        byte[] body = TinyPack();
        byte[] trailer = [.. "MHCS"u8, .. SHA256.HashData(body)];
        return [.. body, .. trailer];
    }

    /// <summary>A copy of <paramref name="pack"/> with one bit of byte <paramref name="offset"/> flipped.</summary>
    internal static byte[] FlipBit(byte[] pack, int offset, int bit)
    {
        byte[] copy = (byte[])pack.Clone();
        copy[offset] ^= (byte)(1 << bit);
        return copy;
    }

    /// <summary>Lower-case hex SHA-256 of a buffer (FIPS 180-4, S7).</summary>
    internal static string Sha256Hex(byte[] data) => Convert.ToHexStringLower(SHA256.HashData(data));

    #endregion

    #region Temporary model directories

    /// <summary>
    /// A temporary copy of the synthetic model directory. <see cref="ModelDirectory"/> is the extracted
    /// <c>models.combined</c> folder; the whole tree is deleted on <see cref="Dispose"/>.
    /// </summary>
    internal sealed class TempModelDirectory : IDisposable
    {
        internal TempModelDirectory(string root) => Root = root;

        internal string Root { get; }

        internal string ModelDirectory => Path.Combine(Root, "models.combined");

        internal string WeightsPath(string modelName) =>
            Path.Combine(ModelDirectory, $"weights_{modelName}.npz");

        internal string ManifestPath => Path.Combine(ModelDirectory, "manifest.csv");

        internal string ManifestText => File.ReadAllText(ManifestPath);

        internal void WriteManifest(string text) => File.WriteAllText(ManifestPath, text);

        internal void WriteWeights(string modelName, byte[] npz) => File.WriteAllBytes(WeightsPath(modelName), npz);

        public void Dispose()
        {
            try
            {
                if (Directory.Exists(Root)) { Directory.Delete(Root, recursive: true); }
            }
            catch (IOException)
            {
                // best effort: a leftover temp tree must never fail a test run
            }
            catch (UnauthorizedAccessException)
            {
                // best effort (see above)
            }
        }
    }

    /// <summary>Extracts the committed <c>mhcflurry_tiny_model_dir.zip</c> into a fresh temporary directory.</summary>
    internal static TempModelDirectory ExtractTinyModelDirectory()
    {
        string root = Path.Combine(Path.GetTempPath(), "seqeron-mhc-weights-" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(root);
        var dir = new TempModelDirectory(root);
        try
        {
            using var zip = new MemoryStream(Resource(TinyModelDirResource), writable: false);
            ZipFile.ExtractToDirectory(zip, root);
            return dir;
        }
        catch
        {
            dir.Dispose();
            throw;
        }
    }

    /// <summary>An empty temporary directory (for hand-built model directories and checksum files).</summary>
    internal static TempModelDirectory EmptyTempDirectory()
    {
        string root = Path.Combine(Path.GetTempPath(), "seqeron-mhc-weights-" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(Path.Combine(root, "models.combined"));
        return new TempModelDirectory(root);
    }

    #endregion

    #region NumPy .npy / .npz writers (from the format specification, S6)

    private static readonly byte[] NpyMagic = [0x93, (byte)'N', (byte)'U', (byte)'M', (byte)'P', (byte)'Y'];

    /// <summary>
    /// Builds a well-formed little-endian float32 C-order <c>.npy</c> (version 1.0) exactly as S6 points 2-4
    /// describe: magic, version, 2-byte header length, the <c>{'descr': ..., 'fortran_order': ..., 'shape': ...}</c>
    /// dictionary terminated by a newline and space-padded so that the header block is a multiple of 64 bytes.
    /// </summary>
    internal static byte[] Npy(int[] shape, float[] data)
    {
        var payload = new byte[data.Length * 4];
        Buffer.BlockCopy(data, 0, payload, 0, payload.Length);
        return NpyRaw("<f4", fortranOrder: false, shape, payload, major: 1);
    }

    /// <summary>
    /// Builds an arbitrary (possibly deliberately malformed) <c>.npy</c>: any <c>descr</c>, any
    /// <c>fortran_order</c>, any header version (1 = 2-byte length, 2/3 = 4-byte length) and any payload.
    /// </summary>
    internal static byte[] NpyRaw(string descr, bool fortranOrder, int[] shape, byte[] payload, int major)
    {
        string shapeText = shape.Length switch
        {
            0 => "()",
            1 => $"({shape[0]},)",
            _ => "(" + string.Join(", ", shape) + ")",
        };
        string dict =
            $"{{'descr': '{descr}', 'fortran_order': {(fortranOrder ? "True" : "False")}, 'shape': {shapeText}, }}";
        int lengthFieldSize = major == 1 ? 2 : 4;
        int prefix = NpyMagic.Length + 2 + lengthFieldSize;
        int headerLength = dict.Length + 1;
        headerLength += (64 - ((prefix + headerLength) % 64)) % 64;

        using var ms = new MemoryStream();
        ms.Write(NpyMagic, 0, NpyMagic.Length);
        ms.WriteByte((byte)major);
        ms.WriteByte(0);
        if (lengthFieldSize == 2)
        {
            ms.WriteByte((byte)(headerLength & 0xFF));
            ms.WriteByte((byte)((headerLength >> 8) & 0xFF));
        }
        else
        {
            for (int i = 0; i < 4; i++) { ms.WriteByte((byte)((headerLength >> (8 * i)) & 0xFF)); }
        }
        byte[] dictBytes = Encoding.UTF8.GetBytes(dict);
        ms.Write(dictBytes, 0, dictBytes.Length);
        for (int i = dictBytes.Length; i < headerLength - 1; i++) { ms.WriteByte((byte)' '); }
        ms.WriteByte((byte)'\n');
        ms.Write(payload, 0, payload.Length);
        return ms.ToArray();
    }

    /// <summary>Deterministic filler values, so hand-built arrays carry non-zero, position-dependent weights.</summary>
    internal static float[] Filler(int count, int seed)
    {
        var data = new float[count];
        for (int i = 0; i < count; i++) { data[i] = (((i * 7) + seed) % 17 - 8) * 0.01f; }
        return data;
    }

    /// <summary>An <c>.npz</c> (zip) whose members are <c>array_0.npy .. array_{n-1}.npy</c> with the given shapes.</summary>
    internal static byte[] NpzOfShapes(IReadOnlyList<int[]> shapes, CompressionLevel level = CompressionLevel.NoCompression)
    {
        var members = new List<(string Name, byte[] Bytes)>(shapes.Count);
        for (int i = 0; i < shapes.Count; i++)
        {
            int count = shapes[i].Aggregate(1, (a, b) => a * b);
            members.Add(($"array_{i}.npy", Npy(shapes[i], Filler(count, i + 1))));
        }
        return NpzOfMembers(members, level);
    }

    /// <summary>An <c>.npz</c> (zip) of explicit members, in the given order.</summary>
    internal static byte[] NpzOfMembers(
        IReadOnlyList<(string Name, byte[] Bytes)> members, CompressionLevel level = CompressionLevel.NoCompression)
    {
        using var ms = new MemoryStream();
        using (var zip = new ZipArchive(ms, ZipArchiveMode.Create, leaveOpen: true))
        {
            foreach ((string name, byte[] bytes) in members)
            {
                var entry = zip.CreateEntry(name, level);
                using Stream s = entry.Open();
                s.Write(bytes, 0, bytes.Length);
            }
        }
        return ms.ToArray();
    }

    /// <summary>
    /// The npz member shapes of a 2020-style pan model: the cleared <c>(0,777)</c> embedding, then a
    /// <c>(in,out)</c> kernel and an <c>(out)</c> bias per Dense layer (S4 point 2).
    /// </summary>
    internal static List<int[]> ModelShapes(params (int In, int Out)[] layers)
    {
        var shapes = new List<int[]>();
        shapes.Add([0, 777]);
        foreach ((int inDim, int outDim) in layers)
        {
            shapes.Add([inDim, outDim]);
            shapes.Add([outDim]);
        }
        return shapes;
    }

    #endregion

    #region Streaming sinks

    /// <summary>
    /// A write-only stream that hashes and counts, so the converter can be exercised on the 80 MB real
    /// directory without buffering the pack in memory (M28).
    /// </summary>
    internal sealed class Sha256Sink : Stream
    {
        private readonly IncrementalHash _hash = IncrementalHash.CreateHash(HashAlgorithmName.SHA256);
        private long _length;

        public override bool CanRead => false;

        public override bool CanSeek => false;

        public override bool CanWrite => true;

        public override long Length => _length;

        public override long Position
        {
            get => _length;
            set => throw new NotSupportedException();
        }

        internal string Hex => Convert.ToHexStringLower(_hash.GetCurrentHash());

        public override void Flush()
        {
            // nothing is buffered
        }

        public override int Read(byte[] buffer, int offset, int count) => throw new NotSupportedException();

        public override long Seek(long offset, SeekOrigin origin) => throw new NotSupportedException();

        public override void SetLength(long value) => throw new NotSupportedException();

        public override void Write(byte[] buffer, int offset, int count) =>
            Write(new ReadOnlySpan<byte>(buffer, offset, count));

        public override void Write(ReadOnlySpan<byte> buffer)
        {
            _hash.AppendData(buffer);
            _length += buffer.Length;
        }

        public override void WriteByte(byte value)
        {
            Span<byte> one = stackalloc byte[1];
            one[0] = value;
            Write((ReadOnlySpan<byte>)one);
        }

        protected override void Dispose(bool disposing)
        {
            if (disposing) { _hash.Dispose(); }
            base.Dispose(disposing);
        }
    }

    #endregion
}
