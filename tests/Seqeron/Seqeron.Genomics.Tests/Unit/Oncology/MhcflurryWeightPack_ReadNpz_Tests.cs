// MHC-WEIGHTS-001 — MHCflurry weight pack: NumPy .npz / .npy reader (M1-M4, S11)
// Evidence: docs/Evidence/MHC-WEIGHTS-001-Evidence.md (S4 point 2, S6 points 1-7, "Documented Corner Cases")
// TestSpec: tests/TestSpecs/MHC-WEIGHTS-001.md (M1, M2, M3, M4, S11)
// Source: NumPy .npy/.npz binary format, numpy/lib/_format_impl.py
//         https://raw.githubusercontent.com/numpy/numpy/main/numpy/lib/_format_impl.py
//         MHCflurry 2.5.45 (Apache-2.0) mhcflurry/common.py (numpy.savez "array_%d") https://pypi.org/project/mhcflurry/
//         Released archive models_class1_pan.selected.20200610 (sha256 8ad0f8ca...ac61), S4 point 2.
// Oracle: tools/review/oracles/B29/mhc_weights_oracle.py synthetic
//         (TestData/Mhcflurry/mhc_weights_synthetic_oracle.jsonl.gz, rows kind="network";
//          TestData/Mhcflurry/mhcflurry_tiny_model_dir.zip written by numpy.savez).
// Research-grade, alpha, not for clinical or diagnostic use.

using System.IO.Compression;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class MhcflurryWeightPack_ReadNpz_Tests
{
    private static float[] Floats(params float[] values) => values;

    private static double Sum(float[] data)
    {
        double sum = 0.0;
        foreach (float v in data) { sum += v; }
        return sum;
    }

    #region ReadNpz(Stream)

    // M1 — every weights_*.npz of the synthetic model directory (written by numpy.savez, S2 point 3) is read in
    // array_0..array_N index order with the shapes the oracle recorded: network 0 (feedforward [3,2])
    // [0,777] [1722,3] [3] [3,2] [2] [2,1] [1]; network 1 (with-skip-connections) [1725,2] for layer 1;
    // network 2 [0,777] [1722,2] [2] [2,1] [1]. Kernel/bias sums are the oracle's float64 sums of the same
    // float32 operands, so summing in double reproduces them to 1e-9 absolute.
    [Test]
    public void ReadNpz_TinyModelDirectory_ShapesAndSumsMatchOracle()
    {
        var rows = MhcflurryPackTestData.Rows(MhcflurryPackTestData.SyntheticOracle, "network");
        Assert.That(rows, Has.Count.EqualTo(3), "The oracle records three synthetic networks.");

        using var dir = MhcflurryPackTestData.ExtractTinyModelDirectory();

        Assert.Multiple(() =>
        {
            foreach (JsonElement row in rows)
            {
                string modelName = row.GetProperty("model_name").GetString()!;
                int[][] expectedShapes = row.GetProperty("npz_shapes").EnumerateArray()
                    .Select(MhcflurryPackTestData.Integers).ToArray();
                double[] kernelSums = MhcflurryPackTestData.Numbers(row.GetProperty("kernel_sum"));
                double[] biasSums = MhcflurryPackTestData.Numbers(row.GetProperty("bias_sum"));

                using FileStream npz = File.OpenRead(dir.WeightsPath(modelName));
                var arrays = MhcflurryWeightPack.ReadNpz(npz);

                Assert.That(arrays, Has.Count.EqualTo(expectedShapes.Length),
                    $"{modelName}: numpy.savez wrote {expectedShapes.Length} members array_0..array_N (oracle npz_shapes).");
                for (int i = 0; i < expectedShapes.Length; i++)
                {
                    Assert.That(arrays[i].Shape, Is.EqualTo(expectedShapes[i]),
                        $"{modelName}: array_{i} shape must equal the oracle npz_shapes[{i}] (S4 point 2: kernel (in,out) then bias (out)).");
                    long elements = expectedShapes[i].Aggregate(1L, (a, b) => a * b);
                    Assert.That(arrays[i].Data.Length, Is.EqualTo((int)elements),
                        $"{modelName}: array_{i} must hold shape-product float32 values (S6 point 5: contiguous C-order bytes).");
                }

                // arrays[0] is the cleared embedding; then (kernel, bias) per Dense layer.
                for (int layer = 0; layer < kernelSums.Length; layer++)
                {
                    Assert.That(Sum(arrays[1 + (2 * layer)].Data), Is.EqualTo(kernelSums[layer]).Within(1e-9),
                        $"{modelName}: kernel {layer} sum must equal the oracle kernel_sum[{layer}] (identical float32 operands).");
                    Assert.That(Sum(arrays[2 + (2 * layer)].Data), Is.EqualTo(biasSums[layer]).Within(1e-9),
                        $"{modelName}: bias {layer} sum must equal the oracle bias_sum[{layer}].");
                }
            }
        });
    }

    // M1 — "members array_0..array_{n-1} returned in index order" (TestSpec §2): the zip member order is not the
    // index order, so a reader that simply enumerates the archive would return array_10 before array_2.
    // MHCflurry itself reads `loaded["array_%d" % i] for i in range(len(loaded.keys()))` (S2 point 3).
    [Test]
    public void ReadNpz_MembersStoredOutOfOrder_ReturnedInIndexOrder()
    {
        var members = new List<(string Name, byte[] Bytes)>
        {
            ("array_2.npy", MhcflurryPackTestData.Npy([2], Floats(20f, 21f))),
            ("array_0.npy", MhcflurryPackTestData.Npy([1], Floats(0f))),
            ("array_1.npy", MhcflurryPackTestData.Npy([3], Floats(10f, 11f, 12f))),
        };
        using var npz = new MemoryStream(MhcflurryPackTestData.NpzOfMembers(members), writable: false);

        var arrays = MhcflurryWeightPack.ReadNpz(npz);

        Assert.Multiple(() =>
        {
            Assert.That(arrays, Has.Count.EqualTo(3), "Three members array_0..array_2 were written.");
            Assert.That(arrays[0].Data, Is.EqualTo(Floats(0f)),
                "array_0 must be returned first regardless of its position in the zip (S2 point 3 reads by index).");
            Assert.That(arrays[1].Data, Is.EqualTo(Floats(10f, 11f, 12f)), "array_1 must be the second element.");
            Assert.That(arrays[2].Data, Is.EqualTo(Floats(20f, 21f)), "array_2 must be the third element.");
        });
    }

    // M2 — the cleared allele embedding array_0 of shape (0,777) is valid input, not an error: MHCflurry stores an
    // Embedding layer whose weights were cleared before saving and injects the allele representation at predict
    // time (S2 corner case 5, S4 point 2). Every released pan model carries it.
    [Test]
    public void ReadNpz_EmptyEmbeddingArray_IsAcceptedWithZeroLengthData()
    {
        using var dir = MhcflurryPackTestData.ExtractTinyModelDirectory();

        Assert.Multiple(() =>
        {
            foreach (string modelName in MhcflurryPackTestData.TinyModelNames)
            {
                using FileStream npz = File.OpenRead(dir.WeightsPath(modelName));
                var arrays = MhcflurryWeightPack.ReadNpz(npz);

                Assert.That(arrays[0].Shape, Is.EqualTo(new[] { 0, 777 }),
                    $"{modelName}: array_0 is the cleared (0,777) allele embedding (S4 point 2).");
                Assert.That(arrays[0].Data, Is.Empty,
                    $"{modelName}: a (0,777) array holds no values and must not be treated as an error (S2 corner case 5).");
            }
        });
    }

    // S11 — ".npz files are zip files" (S6 point 1); numpy.savez_compressed writes deflated members. A reader must
    // decode both storage methods to the same arrays.
    [Test]
    public void ReadNpz_DeflatedMembers_ReadIdenticallyToStoredMembers()
    {
        var shapes = MhcflurryPackTestData.ModelShapes((1722, 3), (3, 2), (2, 1));
        byte[] stored = MhcflurryPackTestData.NpzOfShapes(shapes, CompressionLevel.NoCompression);
        byte[] deflated = MhcflurryPackTestData.NpzOfShapes(shapes, CompressionLevel.Optimal);

        using var storedStream = new MemoryStream(stored, writable: false);
        using var deflatedStream = new MemoryStream(deflated, writable: false);
        var fromStored = MhcflurryWeightPack.ReadNpz(storedStream);
        var fromDeflated = MhcflurryWeightPack.ReadNpz(deflatedStream);

        Assert.Multiple(() =>
        {
            Assert.That(deflated.Length, Is.LessThan(stored.Length),
                "The deflated archive must really be compressed (otherwise the case is not exercised).");
            Assert.That(fromDeflated, Has.Count.EqualTo(fromStored.Count), "Both archives hold the same member count.");
            for (int i = 0; i < fromStored.Count; i++)
            {
                Assert.That(fromDeflated[i].Shape, Is.EqualTo(fromStored[i].Shape),
                    $"array_{i}: deflate is a storage detail of the zip container (S6 point 1), not of the array.");
                Assert.That(fromDeflated[i].Data, Is.EqualTo(fromStored[i].Data),
                    $"array_{i}: the decompressed payload must be byte-identical to the stored one.");
            }
        });
    }

    // M4 — npz-level rejects: a member index gap (array_0, array_2) cannot be read as `array_%d for i in range(n)`
    // (S2 point 3), and an archive without any array_ member is not an MHCflurry weights file.
    [Test]
    public void ReadNpz_MalformedMemberSets_ThrowInvalidData()
    {
        byte[] gap = MhcflurryPackTestData.NpzOfMembers(
        [
            ("array_0.npy", MhcflurryPackTestData.Npy([1], Floats(1f))),
            ("array_2.npy", MhcflurryPackTestData.Npy([1], Floats(2f))),
        ]);
        byte[] noArrays = MhcflurryPackTestData.NpzOfMembers(
        [
            ("weights.npy", MhcflurryPackTestData.Npy([1], Floats(1f))),
        ]);
        byte[] empty = MhcflurryPackTestData.NpzOfMembers([]);

        Assert.Multiple(() =>
        {
            Assert.Throws<InvalidDataException>(
                () => MhcflurryWeightPack.ReadNpz(new MemoryStream(gap, writable: false)),
                "array_0 followed by array_2 leaves index 1 unresolvable (S2 point 3 reads array_0..array_{n-1}).");
            Assert.Throws<InvalidDataException>(
                () => MhcflurryWeightPack.ReadNpz(new MemoryStream(noArrays, writable: false)),
                "An archive without array_ members is not a numpy.savez weights file.");
            Assert.Throws<InvalidDataException>(
                () => MhcflurryWeightPack.ReadNpz(new MemoryStream(empty, writable: false)),
                "An empty zip carries no arrays.");
            Assert.Throws<InvalidDataException>(
                () => MhcflurryWeightPack.ReadNpz(new MemoryStream([0x50, 0x4B, 0x00, 0x01], writable: false)),
                "A truncated/!zip stream must be reported as malformed data, never as a raw I/O failure.");
            Assert.Throws<ArgumentNullException>(() => MhcflurryWeightPack.ReadNpz(null!),
                "A null stream is an argument error.");
        });
    }

    #endregion

    #region ReadNpy(Stream)

    // M3 — version 1.0 header exactly as S6 points 2-3 describe it: magic \x93NUMPY, version 1 0, little-endian
    // 2-byte HEADER_LEN, the dictionary {'descr': '<f4', 'fortran_order': False, 'shape': (2, 3), } terminated by a
    // newline and space-padded to a 64-byte multiple. The 6 values are stored in C order, so row 0 is 1,2,3.
    [Test]
    public void ReadNpy_Version10Header_ReadsShapeAndCOrderData()
    {
        byte[] npy = MhcflurryPackTestData.Npy([2, 3], Floats(1f, 2f, 3f, 4f, 5f, 6f));
        using var stream = new MemoryStream(npy, writable: false);

        var array = MhcflurryWeightPack.ReadNpy(stream);

        Assert.Multiple(() =>
        {
            Assert.That(npy.Length % 64, Is.EqualTo(24),
                "Header block is padded to a 64-byte multiple (S6 point 3); 6 float32 values follow it.");
            Assert.That(array.Shape, Is.EqualTo(new[] { 2, 3 }), "shape (2, 3) must be read from the header dictionary.");
            Assert.That(array.Data, Is.EqualTo(Floats(1f, 2f, 3f, 4f, 5f, 6f)),
                "fortran_order False means C order: row 0 = 1,2,3 and row 1 = 4,5,6 (S6 point 5).");
        });
    }

    // M3 — version 2.0 and 3.0 headers carry "a little-endian unsigned int" (4 bytes) instead of the 2-byte short
    // (S6 point 6). The same array must read identically through all three header versions.
    [TestCase(2)]
    [TestCase(3)]
    public void ReadNpy_LongHeaderVersions_ReadIdenticallyToVersion10(int major)
    {
        var data = Floats(1f, 2f, 3f, 4f, 5f, 6f);
        var payload = new byte[data.Length * 4];
        Buffer.BlockCopy(data, 0, payload, 0, payload.Length);
        byte[] npy = MhcflurryPackTestData.NpyRaw("<f4", fortranOrder: false, [2, 3], payload, major);
        using var stream = new MemoryStream(npy, writable: false);

        var array = MhcflurryWeightPack.ReadNpy(stream);

        Assert.Multiple(() =>
        {
            Assert.That(array.Shape, Is.EqualTo(new[] { 2, 3 }),
                $"A version {major}.0 header stores HEADER_LEN as a 4-byte little-endian unsigned int (S6 point 6).");
            Assert.That(array.Data, Is.EqualTo(data), $"Version {major}.0 payload is the same C-order float32 block.");
        });
    }

    // M3 — 1-D shapes are written as "(3,)" (the biases of every Dense layer, S4 point 2) and the cleared embedding
    // as "(0, 777)" with no payload at all. Both must parse.
    [Test]
    public void ReadNpy_OneDimensionalAndEmptyShapes_Parse()
    {
        byte[] bias = MhcflurryPackTestData.Npy([3], Floats(0.5f, -0.25f, 2f));
        byte[] embedding = MhcflurryPackTestData.Npy([0, 777], []);

        using var biasStream = new MemoryStream(bias, writable: false);
        using var embeddingStream = new MemoryStream(embedding, writable: false);
        var biasArray = MhcflurryWeightPack.ReadNpy(biasStream);
        var embeddingArray = MhcflurryWeightPack.ReadNpy(embeddingStream);

        Assert.Multiple(() =>
        {
            Assert.That(biasArray.Shape, Is.EqualTo(new[] { 3 }), "A 1-D bias is written as shape (3,) (S6 point 4).");
            Assert.That(biasArray.Data, Is.EqualTo(Floats(0.5f, -0.25f, 2f)), "Bias values must round-trip exactly.");
            Assert.That(embeddingArray.Shape, Is.EqualTo(new[] { 0, 777 }), "The cleared embedding has shape (0, 777).");
            Assert.That(embeddingArray.Data, Is.Empty, "A zero-row array has no data bytes (S4 point 2).");
        });
    }

    // M4 — "If the dtype contains Python objects ... the data is a Python pickle of the array" (S6 point 5): a safe
    // reader refuses object dtype rather than unpickling. Non-'<f4' dtypes, fortran_order=True (ASM-2: rejected
    // rather than transposed) and truncated payloads/headers are malformed input for this pack.
    [TestCase("|O", false, 24, Description = "object dtype is a pickle (S6 point 5)")]
    [TestCase(">f4", false, 24, Description = "big-endian float32 (S6 point 4; released files are '<f4')")]
    [TestCase("<f8", false, 48, Description = "float64 is not the pack's weight type (S4 point 2)")]
    [TestCase("<f4", true, 24, Description = "fortran_order True would need transposed reading (S6 point 4, ASM-2)")]
    public void ReadNpy_UnsupportedHeaderDictionary_ThrowsInvalidData(string descr, bool fortranOrder, int payloadBytes)
    {
        byte[] npy = MhcflurryPackTestData.NpyRaw(descr, fortranOrder, [2, 3], new byte[payloadBytes], major: 1);

        Assert.Throws<InvalidDataException>(
            () => MhcflurryWeightPack.ReadNpy(new MemoryStream(npy, writable: false)),
            $"descr '{descr}' / fortran_order {fortranOrder} is not representable as a C-order little-endian float32 array.");
    }

    // M4 — structural rejects: a stream that does not start with the 6-byte magic \x93NUMPY (S6 point 2); a payload
    // shorter than shape-product*4 bytes; a HEADER_LEN that points past the end of the stream. None of these may
    // yield a partially populated array.
    [Test]
    public void ReadNpy_BadMagicOrTruncatedStream_ThrowsInvalidData()
    {
        byte[] good = MhcflurryPackTestData.Npy([2, 3], Floats(1f, 2f, 3f, 4f, 5f, 6f));
        byte[] badMagic = (byte[])good.Clone();
        badMagic[0] = 0x94;
        byte[] shortPayload = MhcflurryPackTestData.NpyRaw("<f4", false, [2, 3], new byte[20], major: 1);
        byte[] headerPastEof = good[..(good.Length - 24 - 8)];

        Assert.Multiple(() =>
        {
            Assert.Throws<InvalidDataException>(
                () => MhcflurryWeightPack.ReadNpy(new MemoryStream(badMagic, writable: false)),
                "The first 6 bytes must be exactly \\x93NUMPY (S6 point 2).");
            Assert.Throws<InvalidDataException>(
                () => MhcflurryWeightPack.ReadNpy(new MemoryStream(shortPayload, writable: false)),
                "20 bytes cannot hold the 6 float32 values that shape (2, 3) declares.");
            Assert.Throws<InvalidDataException>(
                () => MhcflurryWeightPack.ReadNpy(new MemoryStream(headerPastEof, writable: false)),
                "A header block truncated before its terminating newline must be reported as malformed.");
            Assert.Throws<InvalidDataException>(
                () => MhcflurryWeightPack.ReadNpy(new MemoryStream([], writable: false)),
                "An empty stream has no magic string.");
            Assert.Throws<ArgumentNullException>(() => MhcflurryWeightPack.ReadNpy(null!),
                "A null stream is an argument error.");
        });
    }

    #endregion
}
