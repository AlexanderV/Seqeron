// MHC-WEIGHTS-001 — MHCflurry weight pack: round trip, checksum validation and the predictor delegate
//                   (M13, M14, M15, M16, M25, S3)
// Evidence: docs/Evidence/MHC-WEIGHTS-001-Evidence.md (S2 points 5, 7, 8; S7; "U2 addendum" 8;
//           "Dataset: tiny synthetic pack (hand computation)"; assumption register ASM-1)
// TestSpec: tests/TestSpecs/MHC-WEIGHTS-001.md (M13, M14, M15, M16, M25, S3; INV-1, INV-4, INV-7)
// Source: MHCflurry 2.5.45 / 2.0.6 (Apache-2.0) class1_neural_network.py make_network (tanh hidden, sigmoid output,
//         densenet skip rule concat(densenet_layers[-2:])), regression_target.py to_ic50 = 50000^(1-x),
//         ensemble_centrality.py + class1_affinity_predictor.predict_to_dataframe (exp(mean(log ic50)))
//         https://pypi.org/project/mhcflurry/
//         FIPS 180-4 SHA-256, known answer sha256("abc") = ba7816bf...15ad
//         https://csrc.nist.gov/pubs/fips/180-4/upd1/final
// Oracle: tools/review/oracles/B29/mhc_weights_oracle.py synthetic — TestData/Mhcflurry/mhcflurry_tiny_pack.bin and
//         mhc_weights_synthetic_oracle.jsonl.gz rows kind="predict" (per-network raw/ic50 and the geometric-mean
//         ensemble for 7 peptides x 2 pseudosequences, plain NumPy float64) and kind="meta".
// Research-grade, alpha, not for clinical or diagnostic use.

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class MhcflurryWeightPack_ValidatePack_Tests
{
    // float32 kernels are identical on both sides; only the accumulation differs (NumPy float64 vs .NET double).
    // The oracle observed agreement at 1e-15 relative (Evidence "U2 addendum" 8); 1e-9 is the TestSpec tolerance.
    private const double RelTol = 1e-9;

    private static JsonElement Meta => MhcflurryPackTestData.Row(MhcflurryPackTestData.SyntheticOracle, "meta");

    private static List<JsonElement> PredictRows() =>
        MhcflurryPackTestData.Rows(MhcflurryPackTestData.SyntheticOracle, "predict");

    private static IReadOnlyList<MhcflurryAffinityPredictor.Network> Load(byte[] pack)
    {
        using var ms = new MemoryStream(pack, writable: false);
        return MhcflurryWeightPack.LoadWeightPack(ms);
    }

    private static void AssertRelClose(double actual, double expected, double relTol, string because)
    {
        double rel = Math.Abs(actual - expected) / Math.Abs(expected);
        Assert.That(rel, Is.LessThanOrEqualTo(relTol),
            $"{because} (expected {expected}, actual {actual}, rel {rel:G4}).");
    }

    private static MhcflurryWeightPack.PackValidation Validate(byte[] pack)
    {
        using var ms = new MemoryStream(pack, writable: false);
        return MhcflurryWeightPack.ValidatePack(ms);
    }

    #region LoadWeightPack(Stream) round trip

    // M13 — the committed pack, read back, must reproduce every per-network IC50 the oracle computed from the same
    // float32 weights with plain NumPy: 7 peptides x {HLA-A*02:01, HLA-B*07:02} x 3 networks = 42 values. Example
    // SIINFEKL / HLA-A*02:01: 90.72432448610334, 26.50898459812111, 227.62468943646738 (oracle 'predict' rows).
    // INV-1: the round trip is bit-exact for the kernels, so the only difference is double-vs-float64 accumulation.
    [Test]
    public void LoadWeightPack_TinyPack_PerNetworkIc50MatchesOracle()
    {
        var rows = PredictRows();
        var plain = Load(MhcflurryPackTestData.TinyPack());
        var checksummed = Load(MhcflurryPackTestData.TinyPackWithChecksum());

        Assert.Multiple(() =>
        {
            Assert.That(rows, Has.Count.EqualTo(14), "The oracle records 7 peptides x 2 alleles.");
            Assert.That(plain, Has.Count.EqualTo(3), "The pack holds the three synthetic networks.");
            Assert.That(checksummed, Has.Count.EqualTo(3),
                "A pack with the ASM-1 trailer loads to the same ensemble (the trailer is verified, then skipped).");

            foreach (JsonElement row in rows)
            {
                string peptide = row.GetProperty("peptide").GetString()!;
                string pseudosequence = row.GetProperty("pseudosequence").GetString()!;
                string allele = row.GetProperty("allele").GetString()!;
                var networks = row.GetProperty("networks").EnumerateArray().ToList();

                for (int n = 0; n < networks.Count; n++)
                {
                    double expected = networks[n].GetProperty("ic50").GetDouble();
                    AssertRelClose(plain[n].PredictIc50(peptide, pseudosequence), expected, RelTol,
                        $"Network {n} IC50 for {peptide}/{allele} must match the oracle 'predict' row");
                    AssertRelClose(checksummed[n].PredictIc50(peptide, pseudosequence), expected, RelTol,
                        $"Network {n} IC50 for {peptide}/{allele} must be identical when the pack carries a trailer");
                }
            }
        });
    }

    // M13 — the per-network raw sigmoid outputs are in [0,1], so every IC50 = 50000^(1-y) lies in [1, 50000]
    // (INV-4), and the raw values themselves match the oracle.
    [Test]
    public void LoadWeightPack_TinyPack_RawOutputsMatchOracleAndStayInRange()
    {
        var networks = Load(MhcflurryPackTestData.TinyPack());
        double[] peptideInput = MhcflurryAffinityPredictor.EncodePeptide("SIINFEKL");
        double[] alleleInput = MhcflurryAffinityPredictor.EncodePseudosequence(MhcflurryPackTestData.A0201);
        var merged = new double[peptideInput.Length + alleleInput.Length];
        Array.Copy(peptideInput, 0, merged, 0, peptideInput.Length);
        Array.Copy(alleleInput, 0, merged, peptideInput.Length, alleleInput.Length);

        JsonElement row = PredictRows()
            .Single(r => r.GetProperty("peptide").GetString() == "SIINFEKL"
                && r.GetProperty("allele").GetString() == "HLA-A*02:01");
        var expected = row.GetProperty("networks").EnumerateArray().ToList();

        Assert.Multiple(() =>
        {
            for (int n = 0; n < networks.Count; n++)
            {
                double raw = networks[n].ForwardRaw(merged);
                AssertRelClose(raw, expected[n].GetProperty("raw").GetDouble(), RelTol,
                    $"Network {n} raw sigmoid output for SIINFEKL/HLA-A*02:01 must match the oracle");
                Assert.That(raw, Is.InRange(0.0, 1.0), $"Network {n}: a sigmoid output is in [0,1] (S2 point 5).");
                double ic50 = MhcflurryAffinityPredictor.ToIc50(raw);
                Assert.That(ic50, Is.InRange(1.0, 50000.0),
                    $"Network {n}: IC50 = 50000^(1-y) maps [0,1] onto [1, 50000] nM (INV-4, S2 point 7).");
            }
        });
    }

    // M14 — the ensemble is the geometric mean of the per-network IC50s, exp(mean(log ic50)) (S2 point 8). Named
    // oracle values: SIINFEKL/HLA-A*02:01 81.80478999830062, ACDEF/HLA-A*02:01 60.50864742202211,
    // NLVPMVATV/HLA-B*07:02 76.89533291154609.
    [Test]
    public void PredictIc50WithPseudosequence_TinyPack_EnsembleIsTheOracleGeometricMean()
    {
        var networks = Load(MhcflurryPackTestData.TinyPack());

        Assert.Multiple(() =>
        {
            foreach (JsonElement row in PredictRows())
            {
                string peptide = row.GetProperty("peptide").GetString()!;
                string pseudosequence = row.GetProperty("pseudosequence").GetString()!;
                double expected = row.GetProperty("ensemble_ic50").GetDouble();

                double actual = MhcflurryAffinityPredictor.PredictIc50WithPseudosequence(
                    networks, peptide, pseudosequence);

                AssertRelClose(actual, expected, RelTol,
                    $"Ensemble IC50 for {peptide}/{row.GetProperty("allele").GetString()} must equal the oracle geometric mean");
                double[] perNetwork = row.GetProperty("networks").EnumerateArray()
                    .Select(n => n.GetProperty("ic50").GetDouble()).ToArray();
                Assert.That(actual, Is.InRange(perNetwork.Min(), perNetwork.Max()),
                    $"INV-4: the geometric mean lies between the smallest and largest per-network IC50 ({peptide}).");
            }
        });
    }

    // M14 — a one-network ensemble is that network's IC50 exactly, and duplicating one network does not change the
    // value (the geometric mean of identical values is the value). This proves log-space averaging rather than an
    // arithmetic mean of outputs, and makes the ensemble invariant to network order (INV-4).
    [Test]
    public void PredictIc50WithPseudosequence_SingleAndDuplicatedNetwork_EqualThatNetworksIc50()
    {
        var networks = Load(MhcflurryPackTestData.TinyPack());
        var single = new List<MhcflurryAffinityPredictor.Network> { networks[1] };
        var twice = new List<MhcflurryAffinityPredictor.Network> { networks[1], networks[1] };
        var reversed = new List<MhcflurryAffinityPredictor.Network> { networks[2], networks[1], networks[0] };

        double direct = networks[1].PredictIc50("SIINFEKL", MhcflurryPackTestData.A0201);
        double one = MhcflurryAffinityPredictor.PredictIc50WithPseudosequence(
            single, "SIINFEKL", MhcflurryPackTestData.A0201);
        double two = MhcflurryAffinityPredictor.PredictIc50WithPseudosequence(
            twice, "SIINFEKL", MhcflurryPackTestData.A0201);
        double inOrder = MhcflurryAffinityPredictor.PredictIc50WithPseudosequence(
            networks, "SIINFEKL", MhcflurryPackTestData.A0201);
        double outOfOrder = MhcflurryAffinityPredictor.PredictIc50WithPseudosequence(
            reversed, "SIINFEKL", MhcflurryPackTestData.A0201);

        Assert.Multiple(() =>
        {
            AssertRelClose(one, direct, 1e-12, "A 1-network ensemble equals that network's IC50 exactly");
            AssertRelClose(two, one, 1e-12, "Two copies of one network give the same geometric mean");
            AssertRelClose(outOfOrder, inOrder, 1e-12, "INV-4: the ensemble IC50 is invariant to network order");
        });
    }

    // M15 — hand computation, independent of every oracle file: a network with one hidden tanh unit whose kernel is
    // all zeros and whose bias is 0.5 outputs tanh(0.5) regardless of the input; the output layer computes
    // sigmoid(2 * tanh(0.5) - 0.25). tanh(0.5) = 0.46211715726000974, z = 0.6742343145200195,
    // sigmoid(z) = 0.662450643704405 and IC50 = 50000^(1-y) = 38.55975805300838 (S2 points 5 and 7).
    [Test]
    public void WriteAndLoadPack_ZeroKernelNetwork_MatchesTheClosedFormHandComputation()
    {
        const int input = MhcflurryAffinityPredictor.NetworkInputLength;
        var hidden = new MhcflurryWeightPack.PackLayer(input, 1, new float[input], [0.5f]);
        var output = new MhcflurryWeightPack.PackLayer(1, 1, [2.0f], [-0.25f]);
        var network = new MhcflurryWeightPack.PackNetwork(false, [hidden, output]);
        using var ms = new MemoryStream();
        MhcflurryWeightPack.WritePack(ms, [network], appendChecksum: false);
        ms.Position = 0;
        var loaded = MhcflurryWeightPack.LoadWeightPack(ms);

        // Closed form from make_network (S2 point 5) and to_ic50 (S2 point 7), computed here, not read anywhere.
        double tanhHalf = Math.Tanh(0.5);
        double z = (2.0 * tanhHalf) - 0.25;
        double expectedRaw = 1.0 / (1.0 + Math.Exp(-z));
        double expectedIc50 = Math.Pow(50000.0, 1.0 - expectedRaw);

        double raw = loaded[0].ForwardRaw(new double[input]);
        double ic50 = loaded[0].PredictIc50("SIINFEKL", MhcflurryPackTestData.A0201);

        Assert.Multiple(() =>
        {
            Assert.That(tanhHalf, Is.EqualTo(0.46211715726000974).Within(1e-15), "tanh(0.5) (hand value).");
            Assert.That(z, Is.EqualTo(0.6742343145200195).Within(1e-15), "z = 2*tanh(0.5) - 0.25 (hand value).");
            Assert.That(expectedRaw, Is.EqualTo(0.662450643704405).Within(1e-15),
                "sigmoid(z) = 0.662450643704405 (hand value).");
            Assert.That(expectedIc50, Is.EqualTo(38.55975805300838).Within(1e-12),
                "IC50 = 50000^(1-y) = 38.55975805300838 (hand value).");
            AssertRelClose(raw, expectedRaw, 1e-12, "An all-zero kernel makes the hidden unit input-independent");
            AssertRelClose(ic50, expectedIc50, 1e-12,
                "The round-tripped network reproduces the closed-form IC50 for any peptide");
        });
    }

    #endregion

    #region ValidatePack(Stream)

    // M16 (a), (b) — a structurally sound pack validates, with HasChecksum reporting whether the ASM-1 trailer is
    // present. ValidatePack never throws, so a caller can triage an unknown file.
    [Test]
    public void ValidatePack_PlainAndChecksummedTinyPack_AreValid()
    {
        var plain = Validate(MhcflurryPackTestData.TinyPack());
        var checksummed = Validate(MhcflurryPackTestData.TinyPackWithChecksum());

        Assert.Multiple(() =>
        {
            Assert.That(plain.IsValid, Is.True, "The committed oracle pack is a valid `MHCF` v1 pack.");
            Assert.That(plain.NetworkCount, Is.EqualTo(3), "It declares three networks.");
            Assert.That(plain.HasChecksum, Is.False, "It was written with appendChecksum disabled.");
            Assert.That(plain.Error, Is.Null, "A valid pack reports no error.");
            Assert.That(checksummed.IsValid, Is.True, "The same body with a correct trailer is valid (ASM-1).");
            Assert.That(checksummed.NetworkCount, Is.EqualTo(3), "The trailer does not change the network count.");
            Assert.That(checksummed.HasChecksum, Is.True, "The 36-byte 'MHCS' trailer must be detected.");
            Assert.That(checksummed.Error, Is.Null, "A verified checksum reports no error.");
        });
    }

    // M16 (c), (d) — flipping a byte of the body, or of the stored digest, breaks the SHA-256 agreement. At the
    // offsets inside the weight payload the structure is still intact, so only the checksum can detect the change:
    // the error must say so. Offsets 0 and 4 fall in the magic/version fields, which fail structurally first.
    [TestCase(12, Description = "topology field of network 0 (structurally still valid)")]
    [TestCase(100, Description = "inside the first kernel's float32 values")]
    [TestCase(69111, Description = "the last byte of the body (final bias value)")]
    public void ValidatePack_FlippedBodyByte_IsReportedAsAChecksumFailure(int offset)
    {
        byte[] corrupted = MhcflurryPackTestData.FlipBit(MhcflurryPackTestData.TinyPackWithChecksum(), offset, 0);

        var validation = Validate(corrupted);

        Assert.Multiple(() =>
        {
            Assert.That(validation.IsValid, Is.False, $"A body byte flipped at offset {offset} invalidates the pack.");
            Assert.That(validation.Error, Is.Not.Null.And.Not.Empty, "An invalid pack must explain itself.");
            Assert.That(validation.Error, Does.Contain("checksum").IgnoreCase,
                $"Offset {offset} leaves the structure intact, so SHA-256 is what detects it (ASM-1, S7).");
        });
    }

    // M16 (c), (d) / INV-7 — flipping ANY single bit of a checksummed pack must be detected: sampled byte offsets
    // across the header, the weight payload and the 32 digest bytes, three bit positions each.
    [Test]
    public void ValidatePack_AnySampledBitFlip_IsDetected()
    {
        byte[] original = MhcflurryPackTestData.TinyPackWithChecksum();
        int[] offsets = [0, 4, 12, 100, 1000, 34556, 69111, 69112, 69120, 69147];

        Assert.Multiple(() =>
        {
            foreach (int offset in offsets)
            {
                foreach (int bit in new[] { 0, 3, 7 })
                {
                    var validation = Validate(MhcflurryPackTestData.FlipBit(original, offset, bit));
                    Assert.That(validation.IsValid, Is.False,
                        $"INV-7: bit {bit} of byte {offset} flipped must make the pack invalid (SHA-256, S7).");
                    Assert.That(validation.Error, Is.Not.Null.And.Not.Empty,
                        $"bit {bit} of byte {offset}: an invalid pack must carry a reason.");
                }
            }
        });
    }

    // M16 (e)-(i) — structural rejects, all without throwing: truncation (after the header and mid-layer), a wrong
    // magic, an unsupported version, trailing bytes that are not an exact 36-byte trailer, and a pack declaring no
    // networks at all (LoadWeightPack: "Weight pack contains no networks").
    [Test]
    public void ValidatePack_StructurallyBrokenPacks_AreInvalidWithoutThrowing()
    {
        byte[] body = MhcflurryPackTestData.TinyPack();
        byte[] badMagic = MhcflurryPackTestData.FlipBit(body, 0, 0);
        byte[] versionTwo = (byte[])body.Clone();
        versionTwo[4] = 0x02;
        byte[] noNetworks = [.. "MHCF"u8, 0x01, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00];
        byte[] shortTail = [.. body, (byte)'M', (byte)'H', (byte)'C', (byte)'S'];
        byte[] wrongTailMagic = [.. MhcflurryPackTestData.TinyPackWithChecksum()];
        wrongTailMagic[body.Length] = (byte)'X';

        Assert.Multiple(() =>
        {
            foreach ((string name, byte[] pack) in new (string, byte[])[]
            {
                ("truncated after 20 bytes", body[..20]),
                ("truncated mid-layer", body[..5000]),
                ("bad magic", badMagic),
                ("version 2", versionTwo),
                ("trailing bytes that are not a trailer", shortTail),
                ("trailer with a wrong magic", wrongTailMagic),
                ("zero networks", noNetworks),
                ("empty stream", []),
            })
            {
                MhcflurryWeightPack.PackValidation? validation = null;
                Assert.DoesNotThrow(() => validation = Validate(pack),
                    $"ValidatePack must never throw on corrupt content ({name}).");
                Assert.That(validation, Is.Not.Null, $"'{name}': ValidatePack must return a verdict.");
                Assert.That(validation!.IsValid, Is.False, $"'{name}' is not a valid `MHCF` v1 pack.");
                Assert.That(validation.Error, Is.Not.Null.And.Not.Empty, $"'{name}' must carry a reason.");
            }
            Assert.Throws<ArgumentNullException>(() => MhcflurryWeightPack.ValidatePack(null!),
                "A null stream is an argument error, not invalid content.");
        });
    }

    #endregion

    #region LoadWeightPack delegate (M25)

    // M25 — MhcflurryWeightPack.LoadWeightPack verifies the ASM-1 trailer when present and then delegates to the
    // unchanged MhcflurryAffinityPredictor.LoadWeightPack: the checksummed pack and the plain pack must produce
    // ensembles with identical predictions.
    [Test]
    public void LoadWeightPack_ChecksummedPack_EqualsThePredictorLoaderOnThePlainPack()
    {
        var viaWrapper = Load(MhcflurryPackTestData.TinyPackWithChecksum());
        using var plainStream = new MemoryStream(MhcflurryPackTestData.TinyPack(), writable: false);
        var viaPredictor = MhcflurryAffinityPredictor.LoadWeightPack(plainStream);

        Assert.Multiple(() =>
        {
            Assert.That(viaWrapper, Has.Count.EqualTo(viaPredictor.Count), "Both loaders see three networks.");
            foreach (JsonElement row in PredictRows())
            {
                string peptide = row.GetProperty("peptide").GetString()!;
                string pseudosequence = row.GetProperty("pseudosequence").GetString()!;
                for (int n = 0; n < viaPredictor.Count; n++)
                {
                    Assert.That(viaWrapper[n].PredictIc50(peptide, pseudosequence),
                        Is.EqualTo(viaPredictor[n].PredictIc50(peptide, pseudosequence)),
                        $"Network {n} for {peptide}: the trailer must not change a single bit of the weights (ASM-1).");
                }
            }
        });
    }

    // M25 / M16 — a pack whose body no longer matches its trailer must not be loaded at all: the wrapper raises
    // InvalidDataException instead of returning silently wrong weights.
    [Test]
    public void LoadWeightPack_CorruptedChecksum_ThrowsInvalidData()
    {
        byte[] corruptedBody = MhcflurryPackTestData.FlipBit(MhcflurryPackTestData.TinyPackWithChecksum(), 100, 0);
        byte[] corruptedDigest = MhcflurryPackTestData.FlipBit(
            MhcflurryPackTestData.TinyPackWithChecksum(), 69120, 0);

        Assert.Multiple(() =>
        {
            Assert.Throws<InvalidDataException>(
                () => MhcflurryWeightPack.LoadWeightPack(new MemoryStream(corruptedBody, writable: false)),
                "A flipped weight byte breaks the trailer digest and must abort the load (ASM-1, INV-7).");
            Assert.Throws<InvalidDataException>(
                () => MhcflurryWeightPack.LoadWeightPack(new MemoryStream(corruptedDigest, writable: false)),
                "A flipped digest byte must abort the load as well.");
            Assert.Throws<ArgumentNullException>(() => MhcflurryWeightPack.LoadWeightPack(null!),
                "A null stream is an argument error.");
        });
    }

    #endregion

    #region VerifyArchiveSha256(string, string) (S3)

    // S3 — the archive checksum helper against the FIPS 180-4 known answer: sha256("abc") =
    // ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad (also recorded by the oracle as
    // meta.sha256_abc). Hex comparison is case-insensitive; a mismatch returns false rather than throwing.
    // (U5 note: Seqeron.Genomics.Infrastructure already offers ChecksumVerifier.ComputeFileHex — reuse it.)
    [Test]
    public void VerifyArchiveSha256_KnownAnswerAndMismatch_ReturnTrueAndFalse()
    {
        string expected = Meta.GetProperty("sha256_abc").GetString()!;
        using var dir = MhcflurryPackTestData.EmptyTempDirectory();
        string file = Path.Combine(dir.Root, "abc.bin");
        File.WriteAllBytes(file, "abc"u8.ToArray());

        Assert.Multiple(() =>
        {
            Assert.That(expected, Is.EqualTo("ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"),
                "The oracle's known answer is the FIPS 180-4 sha256(\"abc\") vector.");
            Assert.That(MhcflurryWeightPack.VerifyArchiveSha256(file, expected), Is.True,
                "sha256(\"abc\") must verify against the published vector (S7).");
            Assert.That(MhcflurryWeightPack.VerifyArchiveSha256(file, expected.ToUpperInvariant()), Is.True,
                "Catalogue digests are hex strings; the comparison is case-insensitive (S3 point 3).");
            Assert.That(
                MhcflurryWeightPack.VerifyArchiveSha256(
                    file, "8ad0f8ca09945889a1772f482f01d0500b6a8e38142a1882d0280c6fbc1aac61"),
                Is.False,
                "The 2020 pan archive digest must not match a 3-byte file (mismatch returns false).");
            Assert.Throws<ArgumentNullException>(() => MhcflurryWeightPack.VerifyArchiveSha256(null!, expected),
                "A null path is an argument error.");
            Assert.Throws<ArgumentNullException>(() => MhcflurryWeightPack.VerifyArchiveSha256(file, null!),
                "A null expected digest is an argument error.");
        });
    }

    #endregion
}
