// MHC-NN-001 — MHCflurry 2.0 class I pan-allele binding-affinity neural network (MhcflurryAffinityPredictor)
// Evidence: docs/Evidence/ONCO-MHC-001-Evidence.md (MHCflurry sections + "MHC-NN-001 review 2026-12-23")
// TestSpec: tests/TestSpecs/MHC-NN-001.md
// Source: O'Donnell TJ, Rubinsteyn A, Laserson U (2020). MHCflurry 2.0. Cell Systems 11(1):42-48.e7.
//         doi:10.1016/j.cels.2020.06.010. MHCflurry source (Apache-2.0): github.com/openvax/mhcflurry 2.0.6
//         (amino_acid.py, encodable_sequences.py, class1_neural_network.py, regression_target.py,
//          ensemble_centrality.py, class1_affinity_predictor.py); models_class1_pan release 20200610.
// Oracles: tools/review/oracles/B26/mhc_nn_oracle.py (independent numpy float64 forward pass over the release's
//          weights; cross-checked against the real mhcflurry 2.5.45 Class1AffinityPredictor, torch backend:
//          49 cases x 10 networks, worst per-network relative difference 1.4e-6, ensemble 2.3e-7). The embedded
//          single-network member is PAN-CLASS1-1-3ed9fb2d2dcc9803 (feedforward [512,512]); each single-net case
//          below carries (numpy float64 IC50, mhcflurry model_pan_8 float32 IC50).
// Percent rank (audit round 1, A1-10): MHCflurry histogram_percent_rank_transform.py / percent_rank_transform.py
//          (cdf[numpy.searchsorted(bin_edges, x)], min 100, NaN -> NaN) and class1_affinity_predictor.py
//          (percentile_ranks, percent_rank_calibrated_allele, predict_to_dataframe), 2.0.6 / 2.1.5 / 2.5.45.
//          Oracle: tools/review/oracles/B26/mhc_percent_rank_oracle.py (numpy; `synthetic` prints the CSV text and every
//          probe below, `real` the numbers of the [Explicit] test; both cross-checked against mhcflurry 2.5.45).

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class MhcflurryAffinityPredictor_PredictIc50_Tests
{
    // The embedded single-network weight pack = the smallest models_class1_pan member
    // (feedforward [512,512]). Loading it exercises the full forward pass + to_ic50.
    private const string SingleNetResource =
        "Seqeron.Genomics.Tests.TestData.Mhcflurry.mhcflurry_single_net.bin";

    // Tiny synthetic "with-skip-connections" pack (3 hidden + output, deterministic NumPy weights).
    private const string SkipNetResource =
        "Seqeron.Genomics.Tests.TestData.Mhcflurry.mhcflurry_skip_net.bin";

    // C# (double arithmetic over float32 weights) vs the independent numpy float64 oracle over the same weights:
    // only the summation order differs, observed < 1e-12; 1e-9 leaves margin.
    private const double OracleRelTol = 1e-9;

    // C# vs the real mhcflurry (Keras/torch float32 arithmetic) per-network IC50: observed worst 5.7e-7 over the
    // 49 single-network cases (1.4e-6 over all ten members).
    private const double Float32RelTol = 5e-6;

    private static IReadOnlyList<MhcflurryAffinityPredictor.Network> LoadSingleNet() => LoadPack(SingleNetResource);

    private static IReadOnlyList<MhcflurryAffinityPredictor.Network> LoadPack(string resource)
    {
        var asm = typeof(MhcflurryAffinityPredictor_PredictIc50_Tests).Assembly;
        using Stream stream = asm.GetManifestResourceStream(resource)
            ?? throw new InvalidOperationException($"Embedded resource '{resource}' not found.");
        return MhcflurryAffinityPredictor.LoadWeightPack(stream);
    }

    private static void AssertRelClose(double actual, double expected, double relTol, string because)
    {
        double rel = Math.Abs(actual - expected) / Math.Abs(expected);
        Assert.That(rel, Is.LessThanOrEqualTo(relTol),
            $"{because} (expected {expected}, actual {actual}, rel {rel:G4}).");
    }

    #region EncodePeptide

    // M1 — left_pad_centered_right_pad layout: SIINFEKL (len 8) -> three copies in a 45-position layout.
    // Golden index layout from EncodableSequences.sequences_to_fixed_length_index_encoded_array
    // (alignment_method="left_pad_centered_right_pad", max_length=15): block0 left, block1 centered (pad
    // floor((15-8)/2)=3), block2 right; X index = 20. BLOSUM62 S-row[A]=1 confirms position 0 channel 0.
    [Test]
    public void EncodePeptide_Siinfekl_MatchesLeftPadCenteredRightPadLayout()
    {
        double[] flat = MhcflurryAffinityPredictor.EncodePeptide("SIINFEKL");

        // Expected per-position residue indices (ACDEFGHIKLMNPQRSTVWYX): S=15 I=7 N=11 F=4 E=3 K=8 L=9, X=20.
        int[] expectedIdx =
        [
            15, 7, 7, 11, 4, 3, 8, 9, 20, 20, 20, 20, 20, 20, 20,       // block 0: left-aligned + X pad
            20, 20, 20, 15, 7, 7, 11, 4, 3, 8, 9, 20, 20, 20, 20,        // block 1: centered (3 X, peptide, 4 X)
            20, 20, 20, 20, 20, 20, 20, 15, 7, 7, 11, 4, 3, 8, 9,        // block 2: right-aligned
        ];

        // BLOSUM62 row for S (index 15): A C D E F G H I K L M N P Q R S T V W Y X
        int[] sRow = [1, -1, 0, 0, -2, 0, -1, -2, 0, -2, -1, 1, -1, 0, -1, 4, 1, -2, -3, -2, 0];
        // X row (index 20): all zero except X column = 1.
        int[] xRow = [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1];

        Assert.Multiple(() =>
        {
            Assert.That(flat.Length, Is.EqualTo(MhcflurryAffinityPredictor.PeptideFlatLength),
                "Peptide encoding length must be 3*15*21 = 945.");
            // Position 0 is 'S' -> first 21 values are the BLOSUM62 S row.
            for (int c = 0; c < 21; c++)
            {
                Assert.That(flat[c], Is.EqualTo((double)sRow[c]),
                    $"Position 0 (S) channel {c} must equal BLOSUM62 S-row value {sRow[c]}.");
            }
            // Position 8 is an X pad in block 0 -> the X row.
            for (int c = 0; c < 21; c++)
            {
                Assert.That(flat[8 * 21 + c], Is.EqualTo((double)xRow[c]),
                    $"Pad position 8 channel {c} must equal BLOSUM62 X-row value {xRow[c]}.");
            }
            // Verify a sample of the full index layout via the diagonal-ish check: every position's max-scoring
            // channel must be the self-channel of the expected residue (BLOSUM62 diagonal is the row maximum).
            for (int p = 0; p < expectedIdx.Length; p++)
            {
                int best = 0;
                double bestVal = double.NegativeInfinity;
                for (int c = 0; c < 21; c++)
                {
                    double v = flat[p * 21 + c];
                    if (v > bestVal) { bestVal = v; best = c; }
                }
                Assert.That(best, Is.EqualTo(expectedIdx[p]),
                    $"Layout position {p} should encode residue index {expectedIdx[p]} (its BLOSUM62 self-score is maximal).");
            }
        });
    }

    // C1 — peptide length boundaries: length 5 (min) and 15 (max) encode; below/above throw.
    [Test]
    public void EncodePeptide_OutOfRangeLength_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.That(MhcflurryAffinityPredictor.EncodePeptide("AAAAA").Length,
                Is.EqualTo(MhcflurryAffinityPredictor.PeptideFlatLength), "Length 5 is the supported minimum.");
            Assert.That(MhcflurryAffinityPredictor.EncodePeptide("AAAAAAAAAAAAAAA").Length,
                Is.EqualTo(MhcflurryAffinityPredictor.PeptideFlatLength), "Length 15 is the supported maximum.");
            Assert.Throws<ArgumentOutOfRangeException>(() => MhcflurryAffinityPredictor.EncodePeptide("AAAA"),
                "Length 4 is below the minimum and must throw.");
            Assert.Throws<ArgumentOutOfRangeException>(() => MhcflurryAffinityPredictor.EncodePeptide("AAAAAAAAAAAAAAAA"),
                "Length 16 is above the maximum and must throw.");
            Assert.Throws<ArgumentNullException>(() => MhcflurryAffinityPredictor.EncodePeptide(null!),
                "Null peptide must throw.");
        });
    }

    // M1b — EncodePseudosequence: position-major BLOSUM62 vectors, length = residues*21. The HLA-A*02:01
    // pseudosequence begins with 'Y' (BLOSUM62 Y-row), and a residue-by-residue check confirms each
    // position's self-channel is the row maximum (BLOSUM62 diagonal dominance).
    [Test]
    public void EncodePseudosequence_HlaA0201_BlosumRowsPositionMajor()
    {
        const string ps = "YFAMYGEKVAHTHVDTLYGVRYDHYYTWAVLAYTWYA"; // HLA-A*02:01 (37 residues)
        double[] flat = MhcflurryAffinityPredictor.EncodePseudosequence(ps);

        // ACDEFGHIKLMNPQRSTVWYX. BLOSUM62 row for Y (index 19).
        int[] yRow = [-2, -2, -3, -2, 3, -3, 2, -1, -2, -1, -1, -2, -3, -1, -2, -2, -2, -1, 2, 7, 0];
        const string order = "ACDEFGHIKLMNPQRSTVWYX";

        Assert.Multiple(() =>
        {
            Assert.That(flat.Length, Is.EqualTo(ps.Length * MhcflurryAffinityPredictor.EncodingWidth),
                "Pseudosequence encoding is residues * 21, position-major.");
            Assert.That(flat.Length, Is.EqualTo(MhcflurryAffinityPredictor.AlleleFlatLength),
                "A 37-residue pseudosequence flattens to 37*21 = 777.");
            for (int c = 0; c < 21; c++)
            {
                Assert.That(flat[c], Is.EqualTo((double)yRow[c]),
                    $"Position 0 (Y) channel {c} must equal BLOSUM62 Y-row value {yRow[c]}.");
            }
            for (int p = 0; p < ps.Length; p++)
            {
                int best = 0;
                double bestVal = double.NegativeInfinity;
                for (int c = 0; c < 21; c++)
                {
                    double v = flat[p * 21 + c];
                    if (v > bestVal) { bestVal = v; best = c; }
                }
                Assert.That(order[best], Is.EqualTo(ps[p]),
                    $"Pseudosequence position {p} ('{ps[p]}') must encode to a max-scoring self-channel.");
            }
        });
    }

    // C1b — non-canonical residues (lowercase, B/J/Z/*) fall back to the X (unknown) vector, matching
    // MHCflurry's allow_unsupported_amino_acids=True path (amino_acid.AMINO_ACID_INDEX.get(a, X)). The X row
    // is all-zero except the X channel (=1).
    [Test]
    public void EncodePeptide_NonCanonicalResidues_FallBackToXVector()
    {
        int xIdx = MhcflurryAffinityPredictor.AminoAcidOrder.IndexOf(MhcflurryAffinityPredictor.UnknownAminoAcid);
        // Peptide of all unsupported chars (B,J,O,U,Z) -> every left-block position must be the X vector.
        double[] flat = MhcflurryAffinityPredictor.EncodePeptide("BJOUZ");
        Assert.Multiple(() =>
        {
            for (int p = 0; p < 5; p++)
            {
                for (int c = 0; c < 21; c++)
                {
                    double expected = c == xIdx ? 1.0 : 0.0;
                    Assert.That(flat[p * 21 + c], Is.EqualTo(expected),
                        $"Unsupported residue at position {p} channel {c} must encode as the X vector.");
                }
            }
            // Lowercase is folded to its canonical residue (case-insensitive), not X.
            double[] lower = MhcflurryAffinityPredictor.EncodePeptide("siinfekl");
            double[] upper = MhcflurryAffinityPredictor.EncodePeptide("SIINFEKL");
            Assert.That(lower, Is.EqualTo(upper), "Lowercase residues encode identically to uppercase.");
        });
    }

    #endregion

    #region Pseudosequence table

    // M2 — bundled allele pseudosequence table: HLA-A*02:01 -> the exact 37-residue MHCflurry pseudosequence.
    [Test]
    public void GetPseudosequence_HlaA0201_MatchesBundledMhcflurryTable()
    {
        string ps = MhcflurryAffinityPredictor.GetPseudosequence("HLA-A*02:01");
        Assert.Multiple(() =>
        {
            Assert.That(ps, Is.EqualTo("YFAMYGEKVAHTHVDTLYGVRYDHYYTWAVLAYTWYA"),
                "HLA-A*02:01 must map to the MHCflurry models_class1_pan 37-residue pseudosequence.");
            Assert.That(ps.Length, Is.EqualTo(MhcflurryAffinityPredictor.PseudosequenceLength),
                "All MHCflurry pseudosequences are 37 residues.");
            Assert.That(MhcflurryAffinityPredictor.GetPseudosequence("HLA-B*07:02"),
                Is.EqualTo("YYSEYRNIYAQTDESNLYGLSYDDYYTWAERAYEWYA"),
                "HLA-B*07:02 must map to its MHCflurry pseudosequence.");
        });
    }

    // C2 — unknown allele throws KeyNotFoundException; null throws ArgumentNullException.
    [Test]
    public void GetPseudosequence_UnknownOrNull_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<KeyNotFoundException>(() => MhcflurryAffinityPredictor.GetPseudosequence("HLA-Z*99:99"),
                "An allele absent from the table must throw KeyNotFoundException.");
            Assert.Throws<ArgumentNullException>(() => MhcflurryAffinityPredictor.GetPseudosequence(null!),
                "Null allele must throw ArgumentNullException.");
        });
    }

    // S1 — the bundled table contains the expected scale of human HLA alleles (sanity on resource loading).
    [Test]
    public void GetAllelePseudosequences_BundledTable_ContainsManyHlaAlleles()
    {
        var table = MhcflurryAffinityPredictor.GetAllelePseudosequences();
        int hlaCount = 0;
        foreach (var key in table.Keys)
        {
            if (key.StartsWith("HLA-", StringComparison.Ordinal)) { hlaCount++; }
        }
        Assert.That(hlaCount, Is.GreaterThan(5000),
            "The MHCflurry pseudosequence table bundles thousands of HLA alleles (11609 in release 20200610).");
    }

    #endregion

    #region ToIc50 transform

    // M3 — to_ic50: IC50 = 50000^(1 - x). x=0 -> 50000; x=1 -> 1; x=0.5 -> sqrt(50000).
    [Test]
    public void ToIc50_MatchesRegressionTargetTransform()
    {
        Assert.Multiple(() =>
        {
            Assert.That(MhcflurryAffinityPredictor.ToIc50(0.0), Is.EqualTo(50000.0).Within(1e-6),
                "Output 0 maps to the 50000 nM ceiling.");
            Assert.That(MhcflurryAffinityPredictor.ToIc50(1.0), Is.EqualTo(1.0).Within(1e-9),
                "Output 1 maps to 1 nM (50000^0).");
            Assert.That(MhcflurryAffinityPredictor.ToIc50(0.5), Is.EqualTo(Math.Sqrt(50000.0)).Within(1e-6),
                "Output 0.5 maps to sqrt(50000) nM.");
        });
    }

    // M3b — to_ic50 is strictly decreasing in x and is the exact inverse of MHCflurry's from_ic50
    // (x = 1 - ln(ic50)/ln(50000)). Round-tripping representative IC50s recovers the same nM value.
    [Test]
    public void ToIc50_InverseOfFromIc50AndMonotonic()
    {
        static double FromIc50(double ic50) => 1.0 - Math.Log(ic50) / Math.Log(50000.0);
        Assert.Multiple(() =>
        {
            foreach (double ic50 in new[] { 1.0, 5.0, 50.0, 500.0, 5000.0, 50000.0 })
            {
                double roundTrip = MhcflurryAffinityPredictor.ToIc50(FromIc50(ic50));
                AssertRelClose(roundTrip, ic50, 1e-9, $"to_ic50(from_ic50({ic50})) must round-trip");
            }
            // Strictly decreasing: a larger raw output is a stronger binder (lower IC50).
            Assert.That(MhcflurryAffinityPredictor.ToIc50(0.2),
                Is.GreaterThan(MhcflurryAffinityPredictor.ToIc50(0.8)),
                "to_ic50 must be strictly decreasing in the network output.");
        });
    }

    #endregion

    #region Single-network forward-pass parity (embedded weight pack)

    // M4 — full forward-pass parity of the embedded real member (PAN-CLASS1-1-3ed9fb2d2dcc9803, feedforward
    // [512,512]) over 49 (peptide, allele) pairs: lengths 5..15, 18 alleles. Arguments: peptide, allele, IC50 of the
    // independent numpy float64 forward pass over the member's weights_*.npz (mhc_nn_oracle.py fixtures), IC50 of the
    // real mhcflurry 2.5.45 model_pan_8 (float32). The first eleven rows are the original goldens
    // (SIINFEKL 11483.195201, GILGFVFTL 19.123150, ...), now locked at 1e-9 instead of 1e-3.
    [TestCase("SIINFEKL", "HLA-A*02:01", 11483.1952007, 11483.1938)]
    [TestCase("GILGFVFTL", "HLA-A*02:01", 19.1231498387, 19.1231565)]
    [TestCase("NLVPMVATV", "HLA-A*02:01", 17.5426403169, 17.5426492)]
    [TestCase("ELAGIGILTV", "HLA-A*02:01", 119.054960785, 119.054974)]
    [TestCase("AAAWYLWEV", "HLA-A*02:01", 16.5593028679, 16.5593004)]
    [TestCase("SIINFEKL", "HLA-B*07:02", 28830.7966463, 28830.7961)]
    [TestCase("SLYNTVATL", "HLA-A*02:01", 28.9720277406, 28.9720345)]
    [TestCase("CINGVCWTV", "HLA-A*02:01", 92.1059400911, 92.1059264)]
    [TestCase("GILGFVFTLAAA", "HLA-A*02:01", 25274.9100333, 25274.9136)]
    [TestCase("GILGFVFTLAAAA", "HLA-A*02:01", 32389.1258007, 32389.1263)]
    [TestCase("GILGFVFTLAAAAA", "HLA-A*02:01", 32972.1783464, 32972.1823)]
    [TestCase("GILGF", "HLA-A*02:01", 20913.7134406, 20913.7145)]
    [TestCase("GILGFV", "HLA-A*02:01", 2549.11077468, 2549.1099)]
    [TestCase("GILGFVF", "HLA-A*02:01", 21275.0339725, 21275.0369)]
    [TestCase("GILGFVFTLT", "HLA-A*02:01", 1659.25445866, 1659.25435)]
    [TestCase("GILGFVFTLTV", "HLA-A*02:01", 1452.84250049, 1452.8433)]
    [TestCase("GILGFVFTLTVP", "HLA-A*02:01", 33308.9894915, 33308.9926)]
    [TestCase("GILGFVFTLTVPS", "HLA-A*02:01", 33567.0037303, 33567.0048)]
    [TestCase("GILGFVFTLTVPSE", "HLA-A*02:01", 31919.500318, 31919.4997)]
    [TestCase("GILGFVFTLTVPSER", "HLA-A*02:01", 32155.9544836, 32155.9544)]
    [TestCase("RAKFKQLL", "HLA-B*08:01", 74.8531988547, 74.8531955)]
    [TestCase("FLRGRAYGL", "HLA-B*08:01", 25.5551493865, 25.5551493)]
    [TestCase("CTELKLSDY", "HLA-A*01:01", 77.8959585904, 77.8959423)]
    [TestCase("VTEHDTLLY", "HLA-A*01:01", 28.0547457241, 28.054746)]
    [TestCase("RLRAEAQVK", "HLA-A*03:01", 50.7187438851, 50.7187285)]
    [TestCase("IVTDFSVIK", "HLA-A*11:01", 44.0897447196, 44.0897551)]
    [TestCase("AVFDRKSDAK", "HLA-A*11:01", 43.0481828421, 43.048183)]
    [TestCase("TPRVTGGGAM", "HLA-B*07:02", 36.6407468317, 36.6407305)]
    [TestCase("RPHERNGFTVL", "HLA-B*07:02", 36.3594767332, 36.359485)]
    [TestCase("RPPIFIRRL", "HLA-B*07:02", 67.7960811465, 67.7961192)]
    [TestCase("HPVGEADYFEY", "HLA-B*35:01", 30.0337387145, 30.0337225)]
    [TestCase("EPLPQGQLTAY", "HLA-B*35:01", 39.502348383, 39.5023473)]
    [TestCase("KRWIILGLNK", "HLA-B*27:05", 57.9629627865, 57.9629298)]
    [TestCase("TSTLQEQIGW", "HLA-B*57:01", 62.7221251063, 62.722155)]
    [TestCase("KAFSPEVIPMF", "HLA-B*57:01", 55.6244231386, 55.6244222)]
    [TestCase("QASQEVKNW", "HLA-B*57:01", 57.082879123, 57.0828938)]
    [TestCase("YLQPRTFLL", "HLA-A*24:02", 250.412113763, 250.41205)]
    [TestCase("KTWGQYWQV", "HLA-A*02:01", 24.335893942, 24.3358884)]
    [TestCase("GLCTLVAML", "HLA-A*02:01", 37.5754862042, 37.5754877)]
    [TestCase("SLLMWITQC", "HLA-A*02:01", 202.747165802, 202.747164)]
    [TestCase("KLVALGINAV", "HLA-A*02:01", 27.5055980808, 27.5055945)]
    [TestCase("ACDEFGHIKLMNPQR", "HLA-C*07:02", 23406.9393173, 23406.9376)]
    [TestCase("STVWYACDEFGHIK", "HLA-C*04:01", 25833.7871578, 25833.7874)]
    [TestCase("MNPQRSTVWYACD", "HLA-C*06:02", 27659.6166806, 27659.6117)]
    [TestCase("HIKLMNPQRSTV", "HLA-A*68:02", 31103.6163768, 31103.6172)]
    [TestCase("WYACDEFGH", "HLA-B*58:01", 27101.4717949, 27101.4707)]
    [TestCase("LMNPQRSTV", "HLA-B*44:02", 30174.8775571, 30174.8757)]
    [TestCase("EFGHIKLM", "HLA-B*15:01", 31571.2592846, 31571.2569)]
    [TestCase("YFYFYFYFY", "HLA-B*40:01", 30509.0955521, 30509.0981)]
    public void PredictIc50_SingleNet_MatchesMhcflurryOracle(
        string peptide, string allele, double numpyFloat64Ic50, double mhcflurryFloat32Ic50)
    {
        var nets = LoadSingleNet();
        Assert.That(nets, Has.Count.EqualTo(1), "The embedded pack contains exactly one network.");

        double ic50 = MhcflurryAffinityPredictor.PredictIc50(nets, peptide, allele);

        Assert.Multiple(() =>
        {
            AssertRelClose(ic50, numpyFloat64Ic50, OracleRelTol,
                $"Single-network IC50 for {peptide}/{allele} must equal the float64 oracle over the same weights");
            AssertRelClose(ic50, mhcflurryFloat32Ic50, Float32RelTol,
                $"Single-network IC50 for {peptide}/{allele} must match the real mhcflurry model within float32 noise");
        });
    }

    // M5 — strong-binder vs non-binder ranking: a known HLA-A*02:01 strong binder (GILGFVFTL, flu M1) must
    // rank far below a non-binding self peptide (SIINFEKL on A*02:01, predicted in the µM range).
    [Test]
    public void PredictIc50_StrongBinderRanksFarBelowNonBinder()
    {
        var nets = LoadSingleNet();
        double strong = MhcflurryAffinityPredictor.PredictIc50(nets, "GILGFVFTL", "HLA-A*02:01");
        double nonBinder = MhcflurryAffinityPredictor.PredictIc50(nets, "SIINFEKL", "HLA-A*02:01");

        Assert.Multiple(() =>
        {
            Assert.That(strong, Is.LessThan(50.0),
                "GILGFVFTL/HLA-A*02:01 is a high-affinity binder (predicted IC50 < 50 nM).");
            Assert.That(nonBinder, Is.GreaterThan(5000.0),
                "SIINFEKL/HLA-A*02:01 is not an HLA-A2 binder (predicted IC50 in the µM range).");
            Assert.That(nonBinder / strong, Is.GreaterThan(100.0),
                "The non-binder's IC50 must be orders of magnitude above the strong binder's.");
        });
    }

    // M4b — instance Network.PredictIc50(peptide, pseudosequence) agrees with the static ensemble entry point
    // for a single network (same encode -> forward -> to_ic50 path, no allele-table lookup).
    [Test]
    public void Network_PredictIc50_AgreesWithStaticForSingleNetwork()
    {
        var nets = LoadSingleNet();
        const string ps = "YFAMYGEKVAHTHVDTLYGVRYDHYYTWAVLAYTWYA"; // HLA-A*02:01
        double instance = nets[0].PredictIc50("GILGFVFTL", ps);
        double viaPseudo = MhcflurryAffinityPredictor.PredictIc50WithPseudosequence(nets, "GILGFVFTL", ps);
        double viaAllele = MhcflurryAffinityPredictor.PredictIc50(nets, "GILGFVFTL", "HLA-A*02:01");

        Assert.Multiple(() =>
        {
            Assert.That(instance, Is.EqualTo(viaPseudo).Within(1e-9),
                "Instance PredictIc50 must equal the static WithPseudosequence single-net path.");
            Assert.That(viaAllele, Is.EqualTo(viaPseudo).Within(1e-9),
                "Looking up HLA-A*02:01 must give the same pseudosequence as supplying it directly.");
            Assert.That(nets[0].LayerCount, Is.EqualTo(3),
                "The bundled feedforward member has two hidden layers plus the output layer.");
        });
    }

    // M4c — with-skip-connections forward-pass parity. The bundled single_net is feedforward, so the densenet
    // skip wiring (layer i>=2 sees concat(out[i-2], out[i-1]); layer 1 sees concat(merged, out[0])) is exercised
    // by a tiny synthetic pack. Golden raw output computed by an independent NumPy reference (0.501112284692050).
    [Test]
    public void ForwardRaw_WithSkipConnections_MatchesNumpyReference()
    {
        var nets = LoadPack(SkipNetResource);
        Assert.That(nets, Has.Count.EqualTo(1));
        Assert.That(nets[0].LayerCount, Is.EqualTo(4), "Synthetic skip net has 3 hidden + 1 output layer.");

        double[] pep = MhcflurryAffinityPredictor.EncodePeptide("SIINFEKL");
        double[] allele = MhcflurryAffinityPredictor.EncodePseudosequence(
            "YFAMYGEKVAHTHVDTLYGVRYDHYYTWAVLAYTWYA");
        var merged = new double[pep.Length + allele.Length];
        Array.Copy(pep, 0, merged, 0, pep.Length);
        Array.Copy(allele, 0, merged, pep.Length, allele.Length);

        double raw = nets[0].ForwardRaw(merged);
        // float32 weights promoted to double; NumPy float64 reference value.
        Assert.That(raw, Is.EqualTo(0.501112284692050).Within(1e-6),
            "with-skip-connections forward pass must match the NumPy reference raw output.");
        double ic50 = MhcflurryAffinityPredictor.PredictIc50WithPseudosequence(
            nets, "SIINFEKL", "YFAMYGEKVAHTHVDTLYGVRYDHYYTWAVLAYTWYA");
        AssertRelClose(ic50, 220.9318909889, 1e-5, "Skip-net IC50 must match the NumPy reference");
    }

    // C4b — ForwardRaw rejects an input of the wrong width.
    [Test]
    public void ForwardRaw_WrongInputLength_Throws()
    {
        var nets = LoadSingleNet();
        Assert.Throws<ArgumentException>(() => nets[0].ForwardRaw(new double[10]),
            "An input not equal to NetworkInputLength must throw.");
    }

    #endregion

    #region Ensemble aggregation (geometric mean)

    // M6 — idempotence: feeding the same network N times reproduces that single network's IC50. NOTE: this holds
    // for ANY mean (arithmetic, geometric, median), so it does NOT prove the combiner; the geometric-mean claim is
    // proven with two distinct networks in PredictIc50_TwoDistinctNetworks_IsGeometricMeanNotArithmeticMean.
    [Test]
    public void PredictIc50_DuplicatedNetworkEnsemble_EqualsSingleNetwork()
    {
        var single = LoadSingleNet();
        var ensemble = new List<MhcflurryAffinityPredictor.Network> { single[0], single[0], single[0] };

        double one = MhcflurryAffinityPredictor.PredictIc50(single, "GILGFVFTL", "HLA-A*02:01");
        double many = MhcflurryAffinityPredictor.PredictIc50(ensemble, "GILGFVFTL", "HLA-A*02:01");

        Assert.That(many, Is.EqualTo(one).Within(1e-9),
            "The geometric mean of identical per-network IC50s equals that IC50.");
    }

    // C3 — empty ensemble throws.
    [Test]
    public void PredictIc50_EmptyEnsemble_Throws()
    {
        var empty = new List<MhcflurryAffinityPredictor.Network>();
        Assert.Throws<ArgumentException>(
            () => MhcflurryAffinityPredictor.PredictIc50(empty, "GILGFVFTL", "HLA-A*02:01"),
            "An empty ensemble cannot produce a prediction.");
    }

    #endregion

    #region Predict -> classify chain

    // M7 — predict -> ClassifyBindingAffinity end-to-end: a strong binder classifies as Strong and a non-binder
    // as NonBinder, using the existing unchanged classifier (strong < 50 nM, weak < 500 nM).
    [Test]
    public void PredictAndClassify_StrongAndNonBinder_ChainsThroughClassifier()
    {
        var nets = LoadSingleNet();

        var strong = MhcflurryAffinityPredictor.PredictAndClassify(nets, "GILGFVFTL", "HLA-A*02:01");
        var nonBinder = MhcflurryAffinityPredictor.PredictAndClassify(nets, "SIINFEKL", "HLA-A*02:01");

        Assert.Multiple(() =>
        {
            Assert.That(strong.Strength, Is.EqualTo(OncologyAnalyzer.BindingStrength.Strong),
                "GILGFVFTL/HLA-A*02:01 (IC50 < 50 nM) must classify as a strong binder.");
            Assert.That(strong.Ic50Nm, Is.LessThan(OncologyAnalyzer.StrongBinderIc50Nm),
                "The chained IC50 must fall under the strong-binder cutoff.");
            Assert.That(nonBinder.Strength, Is.EqualTo(OncologyAnalyzer.BindingStrength.NonBinder),
                "SIINFEKL/HLA-A*02:01 (IC50 in the µM range) must classify as a non-binder.");
        });
    }

    #endregion

    #region Weight-pack loader edge cases

    // C4 — a stream with a bad magic / truncated body is rejected.
    [Test]
    public void LoadWeightPack_InvalidStream_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<InvalidDataException>(
                () => MhcflurryAffinityPredictor.LoadWeightPack(new MemoryStream([0x00, 0x01, 0x02, 0x03])),
                "A stream without the MHCF magic must be rejected.");
            Assert.Throws<ArgumentNullException>(
                () => MhcflurryAffinityPredictor.LoadWeightPack(null!),
                "A null stream must throw.");
        });
    }

    #endregion

    #region MHC-NN-001 review 2026-12-23 — BLOSUM62, layouts, input contract, ensemble, loader, thresholds, concurrency

    // BLOSUM62_MATRIX of mhcflurry 2.0.6 amino_acid.py re-indexed to ACDEFGHIKLMNPQRSTVWYX
    // (tools/review/oracles/B26/mhc_nn_oracle.py blosum). X row/column: zero except X,X = 1.
    private static readonly int[][] MhcflurryBlosum62 =
    [
        /* A */ [4, 0, -2, -1, -2, 0, -2, -1, -1, -1, -1, -2, -1, -1, -1, 1, 0, 0, -3, -2, 0],
        /* C */ [0, 9, -3, -4, -2, -3, -3, -1, -3, -1, -1, -3, -3, -3, -3, -1, -1, -1, -2, -2, 0],
        /* D */ [-2, -3, 6, 2, -3, -1, -1, -3, -1, -4, -3, 1, -1, 0, -2, 0, -1, -3, -4, -3, 0],
        /* E */ [-1, -4, 2, 5, -3, -2, 0, -3, 1, -3, -2, 0, -1, 2, 0, 0, -1, -2, -3, -2, 0],
        /* F */ [-2, -2, -3, -3, 6, -3, -1, 0, -3, 0, 0, -3, -4, -3, -3, -2, -2, -1, 1, 3, 0],
        /* G */ [0, -3, -1, -2, -3, 6, -2, -4, -2, -4, -3, 0, -2, -2, -2, 0, -2, -3, -2, -3, 0],
        /* H */ [-2, -3, -1, 0, -1, -2, 8, -3, -1, -3, -2, 1, -2, 0, 0, -1, -2, -3, -2, 2, 0],
        /* I */ [-1, -1, -3, -3, 0, -4, -3, 4, -3, 2, 1, -3, -3, -3, -3, -2, -1, 3, -3, -1, 0],
        /* K */ [-1, -3, -1, 1, -3, -2, -1, -3, 5, -2, -1, 0, -1, 1, 2, 0, -1, -2, -3, -2, 0],
        /* L */ [-1, -1, -4, -3, 0, -4, -3, 2, -2, 4, 2, -3, -3, -2, -2, -2, -1, 1, -2, -1, 0],
        /* M */ [-1, -1, -3, -2, 0, -3, -2, 1, -1, 2, 5, -2, -2, 0, -1, -1, -1, 1, -1, -1, 0],
        /* N */ [-2, -3, 1, 0, -3, 0, 1, -3, 0, -3, -2, 6, -2, 0, 0, 1, 0, -3, -4, -2, 0],
        /* P */ [-1, -3, -1, -1, -4, -2, -2, -3, -1, -3, -2, -2, 7, -1, -2, -1, -1, -2, -4, -3, 0],
        /* Q */ [-1, -3, 0, 2, -3, -2, 0, -3, 1, -2, 0, 0, -1, 5, 1, 0, -1, -2, -2, -1, 0],
        /* R */ [-1, -3, -2, 0, -3, -2, 0, -3, 2, -2, -1, 0, -2, 1, 5, -1, -1, -3, -3, -2, 0],
        /* S */ [1, -1, 0, 0, -2, 0, -1, -2, 0, -2, -1, 1, -1, 0, -1, 4, 1, -2, -3, -2, 0],
        /* T */ [0, -1, -1, -1, -2, -2, -2, -1, -1, -1, -1, 0, -1, -1, -1, 1, 5, 0, -2, -2, 0],
        /* V */ [0, -1, -3, -2, -1, -3, -3, 3, -2, 1, 1, -3, -2, -2, -3, -2, 0, 4, -3, -1, 0],
        /* W */ [-3, -2, -4, -3, 1, -2, -2, -3, -3, -2, -1, -4, -4, -2, -3, -3, -2, -3, 11, 2, 0],
        /* Y */ [-2, -2, -3, -2, 3, -3, 2, -1, -2, -1, -1, -2, -3, -1, -2, -2, -2, -1, 2, 7, 0],
        /* X */ [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1],
    ];

    private const string ResidueOrder = MhcflurryAffinityPredictor.AminoAcidOrder;
    private const string HlaA0201Pseudo = "YFAMYGEKVAHTHVDTLYGVRYDHYYTWAVLAYTWYA";

    // The encoder emits, for residue ResidueOrder[i], exactly the BLOSUM62 row i: all 441 cells of the table.
    [Test]
    public void EncodePseudosequence_EveryResidue_EqualsMhcflurryBlosum62Row()
    {
        Assert.Multiple(() =>
        {
            for (int i = 0; i < ResidueOrder.Length; i++)
            {
                double[] row = MhcflurryAffinityPredictor.EncodePseudosequence(ResidueOrder[i].ToString());
                for (int j = 0; j < ResidueOrder.Length; j++)
                {
                    Assert.That(row[j], Is.EqualTo((double)MhcflurryBlosum62[i][j]),
                        $"BLOSUM62[{ResidueOrder[i]},{ResidueOrder[j]}] must equal the mhcflurry amino_acid.py value");
                }
            }
        });
    }

    // DUP_MAP A19-12: the standard 20x20 block is the canonical NCBI BLOSUM62 of ProteinAligner (identical cell by
    // cell, 400/400), while the X row/column is MHCflurry's own (zero except X,X = 1; the NCBI matrix has X scores
    // of -2..0 and X,X = -1), so only the standard block may be delegated. Also pins that the table is symmetric.
    [Test]
    public void Blosum62_StandardBlock_IsProteinAlignersMatrix_XRowIsMhcflurrys()
    {
        const string standard = "ACDEFGHIKLMNPQRSTVWY";
        Assert.Multiple(() =>
        {
            foreach (char a in standard)
            {
                double[] row = MhcflurryAffinityPredictor.EncodePseudosequence(a.ToString());
                foreach (char b in standard)
                {
                    Assert.That(row[ResidueOrder.IndexOf(b)], Is.EqualTo((double)ProteinAligner.Score(a, b)),
                        $"BLOSUM62[{a},{b}] must be the canonical ProteinAligner score");
                }
                Assert.That(row[ResidueOrder.IndexOf('X')], Is.EqualTo(0.0), $"BLOSUM62[{a},X] is 0 in MHCflurry");
            }
            Assert.That(standard.Count(a => ProteinAligner.Score(a, 'X') != 0), Is.GreaterThan(10),
                "the NCBI matrix has non-zero X scores for most residues, so the X row cannot be delegated to it");
            Assert.That(ProteinAligner.Score('X', 'X'), Is.EqualTo(-1), "NCBI X,X = -1 whereas MHCflurry X,X = +1");
            Assert.That(MhcflurryAffinityPredictor.EncodePseudosequence("X")[ResidueOrder.IndexOf('X')], Is.EqualTo(1.0));
            for (int i = 0; i < ResidueOrder.Length; i++)
            {
                for (int j = 0; j < ResidueOrder.Length; j++)
                {
                    Assert.That(MhcflurryBlosum62[i][j], Is.EqualTo(MhcflurryBlosum62[j][i]), "BLOSUM62 is symmetric");
                }
            }
        });
    }

    // left_pad_centered_right_pad for EVERY supported length (5..15, both centring parities). Expected 45-letter
    // index layouts from encodable_sequences.py (mhc_nn_oracle.py layout): result[:len] = seq, result[-len:] = seq,
    // result[15 + floor((15-len)/2) : ... + len] = seq, X elsewhere. The peptide is the first `len` letters of
    // ACDEFGHIKLMNPQR; each emitted 21-vector is decoded back to a residue by exact equality with a BLOSUM62 row.
    [TestCase("ACDEF", "ACDEFXXXXXXXXXXXXXXXACDEFXXXXXXXXXXXXXXXACDEF")]
    [TestCase("ACDEFG", "ACDEFGXXXXXXXXXXXXXACDEFGXXXXXXXXXXXXXXACDEFG")]
    [TestCase("ACDEFGH", "ACDEFGHXXXXXXXXXXXXACDEFGHXXXXXXXXXXXXACDEFGH")]
    [TestCase("ACDEFGHI", "ACDEFGHIXXXXXXXXXXACDEFGHIXXXXXXXXXXXACDEFGHI")]
    [TestCase("ACDEFGHIK", "ACDEFGHIKXXXXXXXXXACDEFGHIKXXXXXXXXXACDEFGHIK")]
    [TestCase("ACDEFGHIKL", "ACDEFGHIKLXXXXXXXACDEFGHIKLXXXXXXXXACDEFGHIKL")]
    [TestCase("ACDEFGHIKLM", "ACDEFGHIKLMXXXXXXACDEFGHIKLMXXXXXXACDEFGHIKLM")]
    [TestCase("ACDEFGHIKLMN", "ACDEFGHIKLMNXXXXACDEFGHIKLMNXXXXXACDEFGHIKLMN")]
    [TestCase("ACDEFGHIKLMNP", "ACDEFGHIKLMNPXXXACDEFGHIKLMNPXXXACDEFGHIKLMNP")]
    [TestCase("ACDEFGHIKLMNPQ", "ACDEFGHIKLMNPQXACDEFGHIKLMNPQXXACDEFGHIKLMNPQ")]
    [TestCase("ACDEFGHIKLMNPQR", "ACDEFGHIKLMNPQRACDEFGHIKLMNPQRACDEFGHIKLMNPQR")]
    public void EncodePeptide_EveryLength_MatchesLeftPadCenteredRightPadLayout(string peptide, string expectedLayout)
    {
        double[] flat = MhcflurryAffinityPredictor.EncodePeptide(peptide);
        var decoded = new System.Text.StringBuilder();
        for (int p = 0; p < 3 * MhcflurryAffinityPredictor.PeptideMaxLength; p++)
        {
            int match = -1;
            for (int r = 0; r < ResidueOrder.Length && match < 0; r++)
            {
                bool equal = true;
                for (int c = 0; c < ResidueOrder.Length && equal; c++)
                {
                    equal = flat[p * ResidueOrder.Length + c] == MhcflurryBlosum62[r][c];
                }
                if (equal)
                {
                    match = r;
                }
            }
            decoded.Append(match < 0 ? '?' : ResidueOrder[match]);
        }
        Assert.That(expectedLayout, Has.Length.EqualTo(45));
        Assert.That(decoded.ToString(), Is.EqualTo(expectedLayout),
            $"{peptide.Length}-mer layout (centre pad {(15 - peptide.Length) / 2})");
    }

    // ---- input contract of the prediction entry points (class1_affinity_predictor.predict_to_dataframe) ----

    [TestCase("AAAA", false)]
    [TestCase("AAAAA", true)]
    [TestCase("ACDEFGHIKLMNPQR", true)]
    [TestCase("ACDEFGHIKLMNPQRS", false)]
    [TestCase("siinfekl", true)]
    [TestCase("SIINFEKLX", false)]
    [TestCase("SIINFEK*", false)]
    [TestCase("SIINFEKB", false)]
    [TestCase("SIINFEKJ", false)]
    [TestCase("SIINFEKO", false)]
    [TestCase("SIINFEKU", false)]
    [TestCase("SIINFEKZ", false)]
    [TestCase("SIIN FEKL", false)]
    [TestCase("SIINFEK1", false)]
    [TestCase("SIINFEKÅ", false)]
    [TestCase("", false)]
    public void IsSupportedPeptide_MatchesMhcflurryPredictorFilter(string peptide, bool expected)
    {
        Assert.That(MhcflurryAffinityPredictor.IsSupportedPeptide(peptide), Is.EqualTo(expected));
    }

    [Test]
    public void IsSupportedPeptide_Null_IsFalse()
    {
        Assert.That(MhcflurryAffinityPredictor.IsSupportedPeptide(null), Is.False);
    }

    // The real mhcflurry 2.5.45 predictor (throw=True) raises ValueError "peptides have nonstandard amino acids"
    // for each of these (and NaN with throw=False); the port must not turn them into a number through the X fallback.
    [TestCase("SIINFEKLX")]
    [TestCase("SIINFEK*")]
    [TestCase("BIINFEKL")]
    [TestCase("SIIN FEKL")]
    [TestCase("SIINFEK1")]
    [TestCase("XXXXXXXXX")]
    public void PredictIc50_NonStandardResidue_IsRejectedLikeMhcflurry(string peptide)
    {
        var nets = LoadSingleNet();
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => MhcflurryAffinityPredictor.PredictIc50(nets, peptide, "HLA-A*02:01"));
            Assert.Throws<ArgumentException>(() => MhcflurryAffinityPredictor.PredictIc50WithPseudosequence(nets, peptide, HlaA0201Pseudo));
            Assert.Throws<ArgumentException>(() => nets[0].PredictIc50(peptide, HlaA0201Pseudo));
            Assert.Throws<ArgumentException>(() => MhcflurryAffinityPredictor.PredictAndClassify(nets, peptide, "HLA-A*02:01"));
            Assert.DoesNotThrow(() => MhcflurryAffinityPredictor.EncodePeptide(peptide),
                "the bare encoder stays the lenient allow_unsupported_amino_acids=True encoder");
        });
    }

    // The reference upper-cases only for the regex check and encodes lower case through AMINO_ACID_INDEX
    // (which holds both cases): 'siinfekl' and 'SIINFEKL' give the same IC50 (live: 11927.16048 both).
    [Test]
    public void PredictIc50_LowerCasePeptide_EqualsUpperCase()
    {
        var nets = LoadSingleNet();
        Assert.That(MhcflurryAffinityPredictor.PredictIc50(nets, "siinfekl", "HLA-A*02:01"),
            Is.EqualTo(MhcflurryAffinityPredictor.PredictIc50(nets, "SIINFEKL", "HLA-A*02:01")));
        Assert.That(MhcflurryAffinityPredictor.PredictIc50WithPseudosequence(nets, "SIINFEKL", HlaA0201Pseudo.ToLowerInvariant()),
            Is.EqualTo(MhcflurryAffinityPredictor.PredictIc50WithPseudosequence(nets, "SIINFEKL", HlaA0201Pseudo)));
    }

    [Test]
    public void PredictIc50_LengthOutsideWindow_IsOutOfRange_BeforeResidueCheck()
    {
        var nets = LoadSingleNet();
        Assert.Throws<ArgumentOutOfRangeException>(() => MhcflurryAffinityPredictor.PredictIc50(nets, "AAAA", "HLA-A*02:01"));
        Assert.Throws<ArgumentOutOfRangeException>(() => MhcflurryAffinityPredictor.PredictIc50(nets, "XXXXXXXXXXXXXXXX", "HLA-A*02:01"));
        Assert.Throws<ArgumentOutOfRangeException>(() => nets[0].PredictIc50("", HlaA0201Pseudo));
    }

    // A caller-supplied pseudosequence must be 37 residues of ACDEFGHIKLMNPQRSTVWYX (either case); the bundled
    // table has such rows only (verified below). X is legitimate (e.g. H-2-Kq begins with XX).
    [TestCase("")]
    [TestCase("YFAMYGEKVAHTHVDTLYGVRYDHYYTWAVLAYTWY")]    // 36
    [TestCase("YFAMYGEKVAHTHVDTLYGVRYDHYYTWAVLAYTWYAA")]  // 38
    [TestCase("YFAMYGEKVAHTHVDTLYGVRYDHYYTWAVLAYTWYZ")]   // 37, Z not in the alphabet
    [TestCase("YFAMYGEKVAHTHVDTLYGVRYDHYYTWAVLAYTWY*")]
    [TestCase("YFAMYGEKVAHTHVDTLYGVRYDHYYTWAVLAYTWY-")]
    public void PredictIc50WithPseudosequence_MalformedPseudosequence_Throws(string pseudosequence)
    {
        var nets = LoadSingleNet();
        Assert.Throws<ArgumentException>(
            () => MhcflurryAffinityPredictor.PredictIc50WithPseudosequence(nets, "GILGFVFTL", pseudosequence));
        Assert.Throws<ArgumentException>(() => nets[0].PredictIc50("GILGFVFTL", pseudosequence));
    }

    // ---- bundled pseudosequence table == the release's allele_sequences.csv ----

    // Oracle `table` over models_class1_pan.selected.20200610/models.combined/allele_sequences.csv: 14993 rows,
    // 11609 HLA-, all 37 residues of the 21-letter alphabet; sha256 of the sorted "allele,sequence\n" listing.
    [Test]
    public void GetAllelePseudosequences_BundledTable_IsTheRelease20200610File()
    {
        var table = MhcflurryAffinityPredictor.GetAllelePseudosequences();
        var listing = new System.Text.StringBuilder();
        foreach (string key in table.Keys.OrderBy(k => k, StringComparer.Ordinal))
        {
            listing.Append(key).Append(',').Append(table[key]).Append('\n');
        }
        string sha = Convert.ToHexString(System.Security.Cryptography.SHA256.HashData(
            System.Text.Encoding.ASCII.GetBytes(listing.ToString()))).ToLowerInvariant();

        Assert.Multiple(() =>
        {
            Assert.That(table.Count, Is.EqualTo(14993));
            Assert.That(table.Keys.Count(k => k.StartsWith("HLA-", StringComparison.Ordinal)), Is.EqualTo(11609));
            Assert.That(table.Values.All(v => v.Length == MhcflurryAffinityPredictor.PseudosequenceLength));
            Assert.That(table.Values.All(v => v.All(c => ResidueOrder.Contains(c))), "alphabet ACDEFGHIKLMNPQRSTVWYX");
            Assert.That(sha, Is.EqualTo("94b98db1ca20ffc91e73966cc8083a0792368c216514ee5f44732ea7b9cb3b32"));
            Assert.That(table["HLA-A*01:01"], Is.EqualTo("YFAMYQENMAHTDANTLYGIIYDRDYTWVARVYRGYA"));
            Assert.That(table["HLA-C*07:02"], Is.EqualTo("YDSGYREKYRQADVSNLYGLRSDDSYTLAALAYTWYA"));
            Assert.That(table["H-2-Kb"], Is.EqualTo("YVEYYREKAGNSFVDTLYGIVSEQYYTWAELAYTWYV"));
            Assert.That(table["H-2-Kq"], Is.EqualTo("XXSYYRNIADNSSVDTLYGIRYDEVYTWAARAYAWHV"), "X is a legitimate pseudosequence residue");
        });
    }

    // The cached table is one shared, genuinely read-only instance (a caller cast cannot mutate it).
    [Test]
    public void GetAllelePseudosequences_IsOneSharedReadOnlyInstance_AcrossThreads()
    {
        var seen = new IReadOnlyDictionary<string, string>[32];
        Parallel.For(0, seen.Length, new ParallelOptions { MaxDegreeOfParallelism = 8 },
            i => seen[i] = MhcflurryAffinityPredictor.GetAllelePseudosequences());
        Assert.Multiple(() =>
        {
            Assert.That(seen.All(t => ReferenceEquals(t, seen[0])), "every thread sees the same lazily built table");
            Assert.That(seen[0], Is.Not.InstanceOf<Dictionary<string, string>>(), "the mutable dictionary is not exposed");
            Assert.Throws<NotSupportedException>(() => ((IDictionary<string, string>)seen[0])["HLA-A*02:01"] = "X");
        });
    }

    // ---- ToIc50: anchors and the absence of clipping (regression_target.to_ic50 = max_ic50 ** (1.0 - x)) ----

    [TestCase(0.25, 3343.701524882110)]
    [TestCase(0.75, 14.953487812212)]
    [TestCase(2.0, 2e-5)]          // not clipped to [1, 50000]: 50000^-1
    [TestCase(-1.0, 2.5e9)]        // 50000^2
    public void ToIc50_ReferenceValues_AndNoClipping(double x, double expected)
    {
        AssertRelClose(MhcflurryAffinityPredictor.ToIc50(x), expected, 1e-12, $"to_ic50({x})");
    }

    // ---- ensemble: the geometric mean of DISTINCT networks ----

    // Real feedforward member + synthetic skip member: IC50s and combiners from mhc_nn_oracle.py fixtures. The
    // geometric mean exp(mean(ln ic50)) equals ToIc50(mean of the raw outputs) and is far from the arithmetic mean
    // (the former duplicated-network test could not tell them apart).
    [TestCase("SIINFEKL", "HLA-A*02:01", 11483.195200734, 220.931890989, 1592.797548432, 5852.063545861)]
    [TestCase("GILGFVFTL", "HLA-A*02:01", 19.123149839, 220.951030433, 65.002151210, 120.037090136)]
    [TestCase("NLVPMVATV", "HLA-A*02:01", 17.542640317, 220.829725388, 62.240954714, 119.186182852)]
    [TestCase("SIINFEKL", "HLA-B*07:02", 28830.796646260, 220.855459997, 2523.378460593, 14525.826053128)]
    public void PredictIc50_TwoDistinctNetworks_IsGeometricMeanNotArithmeticMean(
        string peptide, string allele, double single, double skip, double geometric, double arithmetic)
    {
        var real = LoadSingleNet()[0];
        var synthetic = LoadPack(SkipNetResource)[0];
        string pseudosequence = MhcflurryAffinityPredictor.GetPseudosequence(allele);

        double ensemble = MhcflurryAffinityPredictor.PredictIc50(new[] { real, synthetic }, peptide, allele);
        double swapped = MhcflurryAffinityPredictor.PredictIc50(new[] { synthetic, real }, peptide, allele);

        double[] input = MhcflurryAffinityPredictor.EncodePeptide(peptide)
            .Concat(MhcflurryAffinityPredictor.EncodePseudosequence(pseudosequence)).ToArray();
        double viaMeanOutput = MhcflurryAffinityPredictor.ToIc50((real.ForwardRaw(input) + synthetic.ForwardRaw(input)) / 2.0);

        Assert.Multiple(() =>
        {
            AssertRelClose(real.PredictIc50(peptide, pseudosequence), single, OracleRelTol, "real member");
            AssertRelClose(synthetic.PredictIc50(peptide, pseudosequence), skip, OracleRelTol, "synthetic skip member");
            AssertRelClose(ensemble, geometric, OracleRelTol, "ensemble = exp(mean(log(ic50)))");
            AssertRelClose(ensemble, Math.Sqrt(single * skip), OracleRelTol, "two-member geometric mean");
            AssertRelClose(ensemble, viaMeanOutput, 1e-12, "geometric mean of IC50 = to_ic50(mean raw output)");
            Assert.That(ensemble, Is.EqualTo(swapped).Within(ensemble * 1e-12), "member order does not matter");
            Assert.That(Math.Abs(ensemble - arithmetic) / arithmetic, Is.GreaterThan(0.4),
                "the arithmetic mean of the IC50s is a different (rejected) combiner");
        });
    }

    // ---- LoadWeightPack: robustness (truncation, corrupt headers, bounded allocation, short reads, endianness) ----

    private static byte[] ReadResourceBytes(string resource)
    {
        using Stream stream = typeof(MhcflurryAffinityPredictor_PredictIc50_Tests).Assembly.GetManifestResourceStream(resource)
            ?? throw new InvalidOperationException($"Embedded resource '{resource}' not found.");
        using var ms = new MemoryStream();
        stream.CopyTo(ms);
        return ms.ToArray();
    }

    // MHCF v1 writer: one network, constant kernel/bias per layer (little-endian via BinaryWriter).
    private static byte[] BuildPack(int topology, params (int In, int Out, float Kernel, float Bias)[] layers)
    {
        using var ms = new MemoryStream();
        using (var w = new BinaryWriter(ms, System.Text.Encoding.ASCII, leaveOpen: true))
        {
            w.Write("MHCF"u8);
            w.Write(1);
            w.Write(1);
            w.Write(topology);
            w.Write(layers.Length);
            foreach (var (inDim, outDim, kernel, bias) in layers)
            {
                w.Write(inDim);
                w.Write(outDim);
                for (long i = 0; i < (long)inDim * outDim; i++)
                {
                    w.Write(kernel);
                }
                for (int j = 0; j < outDim; j++)
                {
                    w.Write(bias);
                }
            }
        }
        return ms.ToArray();
    }

    // Header of a one-network, one-hidden-layer-plus-output pack whose first layer declares the given dimensions
    // and which then ends (no data), to probe what the loader allocates from header fields alone.
    private static byte[] HeaderOnlyPack(int firstIn, int firstOut)
    {
        using var ms = new MemoryStream();
        using (var w = new BinaryWriter(ms, System.Text.Encoding.ASCII, leaveOpen: true))
        {
            w.Write("MHCF"u8);
            w.Write(1);
            w.Write(1);
            w.Write(0);
            w.Write(2);
            w.Write(firstIn);
            w.Write(firstOut);
        }
        return ms.ToArray();
    }

    private static IReadOnlyList<MhcflurryAffinityPredictor.Network> Load(byte[] pack) =>
        MhcflurryAffinityPredictor.LoadWeightPack(new MemoryStream(pack));

    // A pack whose output ignores the input: hidden 1722->1 (zero kernel/bias) => tanh(0) = 0, output
    // 1->1 with zero kernel and the given bias => sigmoid(bias), IC50 = 50000^(1 - sigmoid(bias)).
    private static byte[] ConstantOutputPack(float outputBias) =>
        BuildPack(0, (MhcflurryAffinityPredictor.NetworkInputLength, 1, 0f, 0f), (1, 1, 0f, outputBias));

    [Test]
    public void LoadWeightPack_EveryTruncationOfARealPack_IsInvalidData()
    {
        byte[] full = ReadResourceBytes(SkipNetResource);
        var cuts = new List<int> { 0, 1, 3, 4, 7, 8, 11, 12, 15, 16, 19, 20, 23, 24, 27, 28, 31, 100, 5000, full.Length / 2, full.Length - 5, full.Length - 1 };
        Assert.Multiple(() =>
        {
            foreach (int cut in cuts)
            {
                Assert.Throws<InvalidDataException>(() => Load(full.AsSpan(0, cut).ToArray()), $"pack truncated at byte {cut}");
            }
            Assert.That(Load(full), Has.Count.EqualTo(1), "the untruncated pack loads");
        });
    }

    [Test]
    public void LoadWeightPack_TrailingBytesAfterLastNetwork_AreIgnored()
    {
        byte[] full = ReadResourceBytes(SkipNetResource);
        byte[] withTrailer = full.Concat(Enumerable.Repeat((byte)0xAB, 40)).ToArray();
        var plain = Load(full);
        var trailed = Load(withTrailer);
        Assert.That(MhcflurryAffinityPredictor.PredictIc50WithPseudosequence(trailed, "SIINFEKL", HlaA0201Pseudo),
            Is.EqualTo(MhcflurryAffinityPredictor.PredictIc50WithPseudosequence(plain, "SIINFEKL", HlaA0201Pseudo)),
            "bytes after the last network (e.g. the MHC-WEIGHTS-001 checksum trailer) are not interpreted");
    }

    [Test]
    public void LoadWeightPack_BigEndianHeader_IsRejected()
    {
        byte[] bigEndian = [(byte)'M', (byte)'H', (byte)'C', (byte)'F', 0, 0, 0, 1, 0, 0, 0, 1];
        var ex = Assert.Throws<InvalidDataException>(() => Load(bigEndian));
        Assert.That(ex!.Message, Does.Contain("version"), "big-endian 1 reads as version 16777216");
    }

    [TestCase(0)]
    [TestCase(2)]
    [TestCase(-1)]
    public void LoadWeightPack_UnknownVersion_IsRejected(int version)
    {
        byte[] full = ReadResourceBytes(SkipNetResource).ToArray();
        BitConverter.GetBytes(version).CopyTo(full, 4);
        Assert.Throws<InvalidDataException>(() => Load(full));
    }

    [TestCase(0)]
    [TestCase(-5)]
    public void LoadWeightPack_NonPositiveNetworkCount_IsRejected(int count)
    {
        byte[] full = ReadResourceBytes(SkipNetResource).ToArray();
        BitConverter.GetBytes(count).CopyTo(full, 8);
        Assert.Throws<InvalidDataException>(() => Load(full));
    }

    [Test]
    public void LoadWeightPack_BadTopologyAndLayerCount_AreRejected()
    {
        byte[] full = ReadResourceBytes(SkipNetResource).ToArray();
        byte[] badTopology = (byte[])full.Clone();
        BitConverter.GetBytes(2).CopyTo(badTopology, 12);
        byte[] oneLayer = (byte[])full.Clone();
        BitConverter.GetBytes(1).CopyTo(oneLayer, 16);
        Assert.Multiple(() =>
        {
            Assert.Throws<InvalidDataException>(() => Load(badTopology), "topology code 2");
            Assert.Throws<InvalidDataException>(() => Load(oneLayer), "a network needs a hidden layer plus the output layer");
        });
    }

    [TestCase(0, 8)]
    [TestCase(-1, 8)]
    [TestCase(1722, 0)]
    [TestCase(1722, -3)]
    [TestCase(1 << 21, 4)]
    [TestCase(1722, 1 << 21)]
    [TestCase(1 << 20, 1 << 20)]       // product 2^40 overflows int; must not surface as OverflowException
    [TestCase(1722, 1 << 20)]          // 1.8e9 kernel values > the 2^28 cap
    public void LoadWeightPack_AbsurdDimensions_AreRejectedWithoutAllocatingThem(int inDim, int outDim)
    {
        long before = GC.GetAllocatedBytesForCurrentThread();
        Assert.Throws<InvalidDataException>(() => Load(HeaderOnlyPack(inDim, outDim)));
        Assert.That(GC.GetAllocatedBytesForCurrentThread() - before, Is.LessThan(8_000_000),
            "a corrupt header must not drive a multi-megabyte allocation");
    }

    // A legal-looking but lying header (172 M kernel values claimed, stream ends right after it): rejected, and the
    // loader allocated only a bounded chunk, not the 688 MB the header asks for.
    [Test]
    public void LoadWeightPack_ClaimedKernelLargerThanStream_IsTruncated_WithBoundedAllocation()
    {
        long before = GC.GetAllocatedBytesForCurrentThread();
        Assert.Throws<InvalidDataException>(() => Load(HeaderOnlyPack(MhcflurryAffinityPredictor.NetworkInputLength, 100_000)));
        Assert.That(GC.GetAllocatedBytesForCurrentThread() - before, Is.LessThan(8_000_000));
    }

    [Test]
    public void LoadWeightPack_InconsistentLayerChain_IsRejected()
    {
        int n = MhcflurryAffinityPredictor.NetworkInputLength;
        Assert.Multiple(() =>
        {
            Assert.Throws<InvalidDataException>(() => Load(BuildPack(0, (n - 1, 2, 0f, 0f), (2, 1, 0f, 0f))), "first layer must take 1722 inputs");
            Assert.Throws<InvalidDataException>(() => Load(BuildPack(0, (n, 2, 0f, 0f), (3, 1, 0f, 0f))), "feedforward in[1] must equal out[0]");
            Assert.Throws<InvalidDataException>(() => Load(BuildPack(0, (n, 2, 0f, 0f), (2, 2, 0f, 0f))), "output layer must have one unit");
            Assert.Throws<InvalidDataException>(() => Load(BuildPack(1, (n, 2, 0f, 0f), (2, 3, 0f, 0f), (3, 1, 0f, 0f))),
                "skip in[1] must equal 1722 + out[0]");
            Assert.Throws<InvalidDataException>(() => Load(BuildPack(1, (n, 2, 0f, 0f), (n + 2, 3, 0f, 0f), (4, 2, 0f, 0f), (2, 1, 0f, 0f))),
                "skip in[2] must equal out[0] + out[1] = 5");
            Assert.Throws<InvalidDataException>(() => Load(BuildPack(1, (n, 2, 0f, 0f), (n + 2, 3, 0f, 0f), (5, 2, 0f, 0f), (3, 1, 0f, 0f))),
                "the skip output layer has no skip: in = out of the last hidden layer (2), not 3");
            // Valid chains of both topologies load.
            Assert.That(Load(BuildPack(1, (n, 2, 0f, 0f), (n + 2, 3, 0f, 0f), (5, 2, 0f, 0f), (2, 1, 0f, 0f)))[0].LayerCount, Is.EqualTo(4));
            Assert.That(Load(BuildPack(0, (n, 4, 0f, 0f), (4, 3, 0f, 0f), (3, 1, 0f, 0f)))[0].LayerCount, Is.EqualTo(3));
        });
    }

    [TestCase(float.NaN)]
    [TestCase(float.PositiveInfinity)]
    [TestCase(float.NegativeInfinity)]
    public void LoadWeightPack_NonFiniteWeightOrBias_IsRejected(float bad)
    {
        int n = MhcflurryAffinityPredictor.NetworkInputLength;
        Assert.Multiple(() =>
        {
            Assert.Throws<InvalidDataException>(() => Load(BuildPack(0, (n, 1, bad, 0f), (1, 1, 0f, 0f))), "kernel");
            Assert.Throws<InvalidDataException>(() => Load(BuildPack(0, (n, 1, 0f, 0f), (1, 1, 0f, bad))), "bias");
        });
    }

    // Stream.Read may legally return fewer bytes than asked (network, gzip, pipes); a loader that treats a short
    // read as end-of-pack rejects valid packs. One byte per Read and a gzip round trip must give the same network.
    private sealed class TrickleStream(Stream inner, int maxPerRead) : Stream
    {
        public override bool CanRead => true;
        public override bool CanSeek => false;
        public override bool CanWrite => false;
        public override long Length => throw new NotSupportedException();
        public override long Position { get => throw new NotSupportedException(); set => throw new NotSupportedException(); }
        public override void Flush() { }
        public override int Read(byte[] buffer, int offset, int count) => inner.Read(buffer, offset, Math.Min(count, maxPerRead));
        public override int Read(Span<byte> buffer) => inner.Read(buffer[..Math.Min(buffer.Length, maxPerRead)]);
        public override long Seek(long offset, SeekOrigin origin) => throw new NotSupportedException();
        public override void SetLength(long value) => throw new NotSupportedException();
        public override void Write(byte[] buffer, int offset, int count) => throw new NotSupportedException();
    }

    [Test]
    public void LoadWeightPack_ShortReadsAndGzipStream_LoadTheSameNetwork()
    {
        byte[] full = ReadResourceBytes(SkipNetResource);
        double expected = MhcflurryAffinityPredictor.PredictIc50WithPseudosequence(Load(full), "SIINFEKL", HlaA0201Pseudo);

        var oneByte = MhcflurryAffinityPredictor.LoadWeightPack(new TrickleStream(new MemoryStream(full), 1));
        var threeBytes = MhcflurryAffinityPredictor.LoadWeightPack(new TrickleStream(new MemoryStream(full), 3));

        var gz = new MemoryStream();
        using (var z = new System.IO.Compression.GZipStream(gz, System.IO.Compression.CompressionLevel.Fastest, leaveOpen: true))
        {
            z.Write(full);
        }
        gz.Position = 0;
        var fromGzip = MhcflurryAffinityPredictor.LoadWeightPack(new System.IO.Compression.GZipStream(gz, System.IO.Compression.CompressionMode.Decompress));

        Assert.Multiple(() =>
        {
            Assert.That(MhcflurryAffinityPredictor.PredictIc50WithPseudosequence(oneByte, "SIINFEKL", HlaA0201Pseudo), Is.EqualTo(expected));
            Assert.That(MhcflurryAffinityPredictor.PredictIc50WithPseudosequence(threeBytes, "SIINFEKL", HlaA0201Pseudo), Is.EqualTo(expected));
            Assert.That(MhcflurryAffinityPredictor.PredictIc50WithPseudosequence(fromGzip, "SIINFEKL", HlaA0201Pseudo), Is.EqualTo(expected));
        });
    }

    [Test]
    public void LoadWeightPack_LeavesTheStreamOpen()
    {
        using var stream = new MemoryStream(ReadResourceBytes(SkipNetResource));
        MhcflurryAffinityPredictor.LoadWeightPack(stream);
        Assert.That(stream.CanRead, Is.True, "the caller owns the stream");
        Assert.That(stream.Position, Is.EqualTo(stream.Length), "the whole pack was consumed");
    }

    // ---- numerical robustness and the threshold semantics of the predict -> classify chain ----

    // sigmoid/tanh saturate instead of overflowing: kernel +-1e30 on a saturated hidden unit gives exactly
    // sigmoid(+-1e30) = 1 / 0 => IC50 exactly 1 nM / 50000 nM; inputs of 1e308 sum to +Infinity and tanh(+Inf) = 1.
    [Test]
    public void Prediction_SaturatedActivations_StayFiniteAndInsideTheIc50Envelope()
    {
        int n = MhcflurryAffinityPredictor.NetworkInputLength;
        var strong = Load(BuildPack(0, (n, 1, 0f, 1000f), (1, 1, 1e30f, 0f)));
        var weak = Load(BuildPack(0, (n, 1, 0f, 1000f), (1, 1, -1e30f, 0f)));
        var huge = Load(BuildPack(0, (n, 1, 1f, 0f), (1, 1, 1f, 0f)));
        double[] saturating = Enumerable.Repeat(1e308, n).ToArray();
        Assert.Multiple(() =>
        {
            Assert.That(MhcflurryAffinityPredictor.PredictIc50(strong, "GILGFVFTL", "HLA-A*02:01"), Is.EqualTo(1.0));
            // exp(log(50000)) in the geometric-mean combiner: equal to 50000 up to one ulp-scale rounding.
            Assert.That(MhcflurryAffinityPredictor.PredictIc50(weak, "GILGFVFTL", "HLA-A*02:01"), Is.EqualTo(50000.0).Within(1e-8));
            double raw = huge[0].ForwardRaw(saturating);
            Assert.That(raw, Is.EqualTo(StatisticsHelper.Sigmoid(1.0)).Within(1e-15), "tanh(+Inf) = 1 feeds the output unit");
            Assert.That(double.IsFinite(MhcflurryAffinityPredictor.ToIc50(raw)));
        });
    }

    // Output bias b => IC50 = 50000^(1 - sigmoid(b)). The classification cutoffs 50 / 500 nM correspond to
    // b = logit(1 - ln(T)/ln(50000)) = 0.568590101027620 / -0.299723039792831 (oracle `transform`); biases a hair on
    // either side cross the cutoff and PredictAndClassify follows the strict-`<` tiers of ClassifyBindingAffinity.
    [TestCase(0.568590101027620 + 1e-3, OncologyAnalyzer.BindingStrength.Strong)]
    [TestCase(0.568590101027620 - 1e-3, OncologyAnalyzer.BindingStrength.Weak)]
    [TestCase(-0.299723039792831 + 1e-3, OncologyAnalyzer.BindingStrength.Weak)]
    [TestCase(-0.299723039792831 - 1e-3, OncologyAnalyzer.BindingStrength.NonBinder)]
    [TestCase(10.0, OncologyAnalyzer.BindingStrength.Strong)]
    [TestCase(-10.0, OncologyAnalyzer.BindingStrength.NonBinder)]
    public void PredictAndClassify_ConstantNetwork_FollowsTheStrictCutoffs(double bias, OncologyAnalyzer.BindingStrength expected)
    {
        var nets = Load(ConstantOutputPack((float)bias));
        double expectedIc50 = Math.Pow(50000.0, 1.0 - 1.0 / (1.0 + Math.Exp(-(double)(float)bias)));

        var (ic50, strength) = MhcflurryAffinityPredictor.PredictAndClassify(nets, "GILGFVFTL", "HLA-A*02:01");

        Assert.Multiple(() =>
        {
            AssertRelClose(ic50, expectedIc50, 1e-12, "IC50 = 50000^(1 - sigmoid(bias))");
            Assert.That(strength, Is.EqualTo(expected));
            Assert.That(strength, Is.EqualTo(OncologyAnalyzer.ClassifyBindingAffinity(ic50)), "the chain is exactly predict -> classify");
        });
    }

    // ---- thread safety: the networks and tables are immutable; concurrent calls equal the sequential result ----

    [Test]
    public void PredictIc50_ConcurrentCalls_EqualTheSequentialResults()
    {
        var nets = LoadSingleNet();
        string[] peptides = ["SIINFEKL", "GILGFVFTL", "NLVPMVATV", "ELAGIGILTV", "AAAWYLWEV", "SLYNTVATL", "CINGVCWTV", "GILGFVFTLTVPSER"];
        double[] expected = peptides.Select(p => MhcflurryAffinityPredictor.PredictIc50(nets, p, "HLA-A*02:01")).ToArray();

        var results = new double[peptides.Length * 8];
        Parallel.For(0, results.Length, new ParallelOptions { MaxDegreeOfParallelism = 8 },
            i => results[i] = MhcflurryAffinityPredictor.PredictIc50(nets, peptides[i % peptides.Length], "HLA-A*02:01"));

        for (int i = 0; i < results.Length; i++)
        {
            Assert.That(results[i], Is.EqualTo(expected[i % peptides.Length]), $"call {i}");
        }
    }

    // ---- the real 10-network ensemble (opt-in: the 80 MB pack is not in the repository) ----

    // Run with SEQERON_MHCFLURRY_WEIGHT_PACK=<path to a pack written by `mhc_nn_oracle.py pack` / MHC-WEIGHTS-001,
    // sha256 23268304...6d3, 80,029,068 bytes> and SEQERON_MHCFLURRY_PERCENT_RANKS=<path to the release's
    // percent_ranks.csv, 83,090,609 bytes, 6,417 allele columns>. The pack holds all ten
    // models_class1_pan.selected.20200610 members, four of them with-skip-connections ([256,512,512], [256,512],
    // [256,256,512], [256,512,512]) — the topology the embedded fixtures cannot cover with real weights. Review result
    // (49 cases x 10 networks, local run): C# vs numpy float64 worst relative difference 3.6e-15 (ensemble) / 4.9e-15
    // (per network); C# vs real mhcflurry 2.5.45 (torch float32) 2.3e-7 (ensemble) / 1.4e-6 (per network).
    // Expected values: mhcflurry Class1AffinityPredictor.predict_to_dataframe `prediction` and `prediction_percentile`
    // columns (`mhc_percent_rank_oracle.py real --mhcflurry`). The percentile is a step function of the IC50: every
    // case lies at least 1.0e-3 (relative) from a bin edge, 200 times the 5e-6 IC50 tolerance, so it must be reproduced
    // exactly (1e-9 absolute). The last case has no column of its own (HLA-A*24:02 uses HLA-A*24:01, the only allele
    // with that pseudosequence that has a column).
    [Explicit("Needs the 80 MB MHCflurry weight pack and the 83 MB percent_ranks.csv: set SEQERON_MHCFLURRY_WEIGHT_PACK and SEQERON_MHCFLURRY_PERCENT_RANKS to their paths.")]
    [TestCase("SIINFEKL", "HLA-A*02:01", 11927.158942, 6.296000000000002)]
    [TestCase("GILGFVFTL", "HLA-A*02:01", 19.955126, 0.09700000000000007)]
    [TestCase("NLVPMVATV", "HLA-A*02:01", 16.570970, 0.06075000000000004)]
    [TestCase("ELAGIGILTV", "HLA-A*02:01", 83.553840, 0.5357499999999995)]
    [TestCase("SIINFEKL", "HLA-B*07:02", 29061.957983, 23.987000000000002)]
    [TestCase("GILGF", "HLA-A*02:01", 22484.252412, 15.249750000000002)]
    [TestCase("GILGFVFTLTVPSER", "HLA-A*02:01", 32468.766330, 71.24887500000001)]
    [TestCase("FLRGRAYGL", "HLA-B*08:01", 37.905452, 0.004625)]
    [TestCase("YFYFYFYFY", "HLA-B*40:01", 30875.029344, 18.679374999999997)]
    [TestCase("SIINFEKL", "HLA-A*24:02", 22084.271712, 9.652375)]
    public void PredictIc50_RealTenNetworkEnsemble_MatchesMhcflurryPredictor(
        string peptide, string allele, double mhcflurryIc50, double mhcflurryPercentile)
    {
        string? path = Environment.GetEnvironmentVariable("SEQERON_MHCFLURRY_WEIGHT_PACK");
        Assert.That(path, Is.Not.Null.And.Not.Empty, "SEQERON_MHCFLURRY_WEIGHT_PACK is not set");
        string? percentPath = Environment.GetEnvironmentVariable("SEQERON_MHCFLURRY_PERCENT_RANKS");
        Assert.That(percentPath, Is.Not.Null.And.Not.Empty, "SEQERON_MHCFLURRY_PERCENT_RANKS is not set");
        using FileStream stream = File.OpenRead(path!);
        var nets = MhcflurryAffinityPredictor.LoadWeightPack(stream);
        Assert.That(nets, Has.Count.EqualTo(10));
        using FileStream percentStream = File.OpenRead(percentPath!);
        PercentRankTable percentRanks = MhcflurryAffinityPredictor.LoadPercentRankTable(percentStream);
        Assert.That(percentRanks.Alleles, Has.Count.EqualTo(6417));
        Assert.That(percentRanks.Edges, Has.Count.EqualTo(1000));

        var (ic50, percentRank) = MhcflurryAffinityPredictor.PredictIc50AndPercentRank(nets, percentRanks, peptide, allele);

        Assert.Multiple(() =>
        {
            AssertRelClose(ic50, mhcflurryIc50, 5e-6, $"10-network geometric-mean ensemble for {peptide}/{allele}");
            Assert.That(percentRank, Is.EqualTo(mhcflurryPercentile).Within(1e-9),
                $"prediction_percentile of the 10-network ensemble for {peptide}/{allele}");
        });
    }

    #endregion

    #region Percent rank (audit round 1, A1-10: MHCflurry prediction_percentile)

    // Synthetic percent_ranks.csv in the layout mhcflurry writes (`to_series().to_csv`: index [nan] + bin_edges + [nan],
    // empty first/last `bin` cell): 6 edges (1, 10, 100, 1000, 10000, 50000 nM), 5 bins, so each column has 5 + 3 = 8 values.
    // Column cdf = [0, 0, cumsum(hist * 100 / sum(hist)), 100] with the histograms
    //   HLA-A*02:01 [10, 20, 30, 25, 15]  -> 10, 30, 60, 85, 100 (exact)
    //   HLA-B*07:02 [0, 0, 1, 4, 1]       -> ends at 100.00000000000001 (stored above 100, as in the real file)
    //   HLA-C*07:02 [0, 0, 1, 10, 1]      -> ends at 99.99999999999999 (stored below 100, as HLA-B*07:02 of the real file)
    //   HLA-A*24:05 [2, 2, 2, 2, 2]       -> 20, 40, 60, 80, 100
    //   HLA-A*24:116 [5, 0, 0, 0, 5]      -> 50, 50, 50, 50, 100
    // (`mhc_percent_rank_oracle.py synthetic`). HLA-A*24:02 and the two A*24 columns share one pseudosequence in the bundled table.
    private static readonly string SyntheticPercentRanksCsv = string.Join("\n",
        "bin,HLA-A*02:01,HLA-B*07:02,HLA-C*07:02,HLA-A*24:05,HLA-A*24:116",
        ",0.0,0.0,0.0,0.0,0.0",
        "1.0,0.0,0.0,0.0,0.0,0.0",
        "10.0,10.0,0.0,0.0,20.0,50.0",
        "100.0,30.0,0.0,0.0,40.0,50.0",
        "1000.0,60.0,16.666666666666668,8.333333333333334,60.0,50.0",
        "10000.0,85.0,83.33333333333334,91.66666666666666,80.0,50.0",
        "50000.0,100.0,100.00000000000001,99.99999999999999,100.0,100.0",
        ",100.0,100.0,100.0,100.0,100.0",
        "");

    private static Stream SyntheticPercentRanksStream() =>
        new MemoryStream(System.Text.Encoding.UTF8.GetBytes(SyntheticPercentRanksCsv));

    private static PercentRankTable LoadSyntheticPercentRanks()
    {
        using Stream stream = SyntheticPercentRanksStream();
        return MhcflurryAffinityPredictor.LoadPercentRankTable(stream);
    }

    private static IReadOnlyList<MhcflurryAffinityPredictor.Network> LoadSingleAndSkipEnsemble() =>
        [LoadPack(SingleNetResource)[0], LoadPack(SkipNetResource)[0]];

    // numpy: searchsorted(edges, x) (left side) then cdf[index], min(., 100), NaN -> NaN — one row per allele, the probes
    // of the oracle in this order: below the first edge, exactly the first edge, just above it, between edges 1 and 2,
    // exactly the interior edge 10 (left insertion), just above it, inside bin 2, exactly edge 100, inside bin 4,
    // exactly edge 10000, exactly the last edge 50000, just above the last edge, far above it, zero, negative, +Inf, -Inf, NaN.
    private static readonly double[] PercentRankProbes =
        [0.5, 1.0, 1.0000001, 5.0, 10.0, 10.000001, 50.0, 100.0, 5000.0, 10000.0, 50000.0, 50000.000001, 1e9, 0.0, -5.0,
         double.PositiveInfinity, double.NegativeInfinity, double.NaN];

    private static readonly Dictionary<string, double[]> PercentRankExpected = new()
    {
        ["HLA-A*02:01"] = [0.0, 0.0, 0.0, 0.0, 0.0, 10.0, 10.0, 10.0, 60.0, 60.0, 85.0, 100.0, 100.0, 0.0, 0.0, 100.0, 0.0, double.NaN],
        ["HLA-B*07:02"] = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 16.666666666666668, 16.666666666666668, 83.33333333333334, 100.0, 100.0, 0.0, 0.0, 100.0, 0.0, double.NaN],
        ["HLA-C*07:02"] = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 8.333333333333334, 8.333333333333334, 91.66666666666666, 99.99999999999999, 99.99999999999999, 0.0, 0.0, 99.99999999999999, 0.0, double.NaN],
    };

    private static IEnumerable<TestCaseData> PercentRankProbeCases()
    {
        foreach ((string allele, double[] expected) in PercentRankExpected)
        {
            for (int i = 0; i < PercentRankProbes.Length; i++)
            {
                yield return new TestCaseData(allele, PercentRankProbes[i], expected[i])
                    .SetName($"PredictPercentRank_NumpyProbe_{allele}_{PercentRankProbes[i].ToString("R", System.Globalization.CultureInfo.InvariantCulture)}");
            }
        }
    }

    [Test]
    public void LoadPercentRankTable_SyntheticCsv_ExposesEdgesAndAlleles()
    {
        PercentRankTable table = LoadSyntheticPercentRanks();

        Assert.Multiple(() =>
        {
            Assert.That(table.Edges, Is.EqualTo(new[] { 1.0, 10.0, 100.0, 1000.0, 10000.0, 50000.0 }));
            Assert.That(table.Alleles, Is.EquivalentTo(new[] { "HLA-A*02:01", "HLA-B*07:02", "HLA-C*07:02", "HLA-A*24:05", "HLA-A*24:116" }));
        });
    }

    // numpy `searchsorted` pinned on a hand-derivable table: every position relative to the edges, the stored-above-100 and
    // stored-below-100 tails, non-positive and non-finite inputs. Expected = oracle (numpy transform; mhcflurry 2.5.45
    // Class1AffinityPredictor.percentile_ranks gives the same 94 values, worst difference 0).
    [TestCaseSource(nameof(PercentRankProbeCases))]
    public void PredictPercentRank_NumpySearchsortedProbes_MatchTheOracle(string allele, double ic50, double expected)
    {
        PercentRankTable table = LoadSyntheticPercentRanks();

        double actual = MhcflurryAffinityPredictor.PredictPercentRank(table, ic50, allele);

        if (double.IsNaN(expected))
        {
            Assert.That(actual, Is.NaN);
        }
        else
        {
            Assert.That(actual, Is.EqualTo(expected));
        }
    }

    // Hand derivation for HLA-A*02:01 (hist 10/20/30/25/15 over the bins [1,10) [10,100) [100,1000) [1000,10000) [10000,50000]):
    // numpy.searchsorted is a LEFT insertion, so an IC50 equal to an edge belongs to the interval below it and gets the cdf
    // entry of that interval: cdf = [0, 0, 10, 30, 60, 85, 100, 100] and index(10.0) = 1 -> 0, index(next double above 10) = 2 -> 10.
    [Test]
    public void PredictPercentRank_IcExactlyAnEdge_UsesLeftInsertion_NextDoubleMovesUp()
    {
        PercentRankTable table = LoadSyntheticPercentRanks();
        double[] edges = [1.0, 10.0, 100.0, 1000.0, 10000.0, 50000.0];
        double[] below = [0.0, 0.0, 10.0, 30.0, 60.0, 85.0];       // cdf[index(edge)] with index(edge_k) = k
        double[] above = [0.0, 10.0, 30.0, 60.0, 85.0, 100.0];     // cdf[index(next double above edge_k)] = cdf[k + 1]

        Assert.Multiple(() =>
        {
            for (int k = 0; k < edges.Length; k++)
            {
                Assert.That(MhcflurryAffinityPredictor.PredictPercentRank(table, edges[k], "HLA-A*02:01"), Is.EqualTo(below[k]), $"edge {edges[k]}");
                Assert.That(MhcflurryAffinityPredictor.PredictPercentRank(table, double.BitIncrement(edges[k]), "HLA-A*02:01"), Is.EqualTo(above[k]), $"edge {edges[k]} + 1 ulp");
            }
        });
    }

    // searchsorted can return at most len(edges): the last CDF value (cdf[-1] = 100) is a sentinel that is never read.
    // At exactly the last edge the answer is the cumulative value BEFORE the last bin (85 here), and only above the last
    // edge the full cumulative sum, which is whatever the file stores up to float noise: clipped to 100 when stored above
    // (100.00000000000001), kept when stored below (99.99999999999999; the real HLA-B*07:02 column ends at 99.99999999999996).
    [Test]
    public void PredictPercentRank_LastEdge_IsTheCdfBeforeTheLastBin_AndTheTailIsClippedOnlyFromAbove()
    {
        PercentRankTable table = LoadSyntheticPercentRanks();

        Assert.Multiple(() =>
        {
            Assert.That(MhcflurryAffinityPredictor.PredictPercentRank(table, 50000.0, "HLA-A*02:01"), Is.EqualTo(85.0));
            Assert.That(MhcflurryAffinityPredictor.PredictPercentRank(table, double.BitIncrement(50000.0), "HLA-A*02:01"), Is.EqualTo(100.0));
            Assert.That(MhcflurryAffinityPredictor.PredictPercentRank(table, double.PositiveInfinity, "HLA-B*07:02"), Is.EqualTo(100.0), "stored 100.00000000000001, clipped");
            Assert.That(MhcflurryAffinityPredictor.PredictPercentRank(table, double.PositiveInfinity, "HLA-C*07:02"), Is.EqualTo(99.99999999999999), "stored below 100, not forced to 100");
            Assert.That(MhcflurryAffinityPredictor.PredictPercentRank(table, double.PositiveInfinity, "HLA-C*07:02"), Is.LessThan(100.0));
        });
    }

    [Test]
    public void PredictPercentRank_NaNIsNaN_NonPositiveAndNegativeInfinityAreZero()
    {
        PercentRankTable table = LoadSyntheticPercentRanks();

        Assert.Multiple(() =>
        {
            foreach (string allele in new[] { "HLA-A*02:01", "HLA-B*07:02", "HLA-C*07:02", "HLA-A*24:05" })
            {
                Assert.That(MhcflurryAffinityPredictor.PredictPercentRank(table, double.NaN, allele), Is.NaN, allele);
                foreach (double ic50 in new[] { 0.0, -0.0, -1e-300, -5.0, double.MinValue, double.NegativeInfinity, double.Epsilon })
                {
                    Assert.That(MhcflurryAffinityPredictor.PredictPercentRank(table, ic50, allele), Is.EqualTo(0.0), $"{allele} {ic50}");
                }
            }
        });
    }

    // The step function never decreases: cumsum of non-negative bin masses is non-decreasing and min(., 100) is monotone.
    [Test]
    public void PredictPercentRank_IsNonDecreasingInIc50_AcrossTheWholeRange()
    {
        PercentRankTable table = LoadSyntheticPercentRanks();

        Assert.Multiple(() =>
        {
            foreach (string allele in new[] { "HLA-A*02:01", "HLA-B*07:02", "HLA-C*07:02", "HLA-A*24:116" })
            {
                double previous = double.NegativeInfinity;
                for (int i = 0; i <= 4000; i++)
                {
                    double ic50 = Math.Exp(Math.Log(0.01) + (Math.Log(1e6) - Math.Log(0.01)) * i / 4000.0);
                    double rank = MhcflurryAffinityPredictor.PredictPercentRank(table, ic50, allele);
                    Assert.That(rank, Is.GreaterThanOrEqualTo(previous).And.InRange(0.0, 100.0), $"{allele} at {ic50}");
                    previous = rank;
                }
            }
        });
    }

    // percent_rank_calibrated_allele: own column first; otherwise the first allele (sorted) with the identical pseudosequence
    // that has a column. HLA-A*24:02 has no column; A*24:05 and A*24:116 have one each (the sequences are identical in the
    // bundled table), so A*24:05 sorts first and is the donor: 80 at the last edge, A*24:116 would give 50.
    [Test]
    public void PredictPercentRank_AlleleWithoutColumn_UsesTheFirstEqualPseudosequenceDonor()
    {
        PercentRankTable table = LoadSyntheticPercentRanks();
        string sequence = MhcflurryAffinityPredictor.GetPseudosequence("HLA-A*24:02");
        Assert.That(MhcflurryAffinityPredictor.GetPseudosequence("HLA-A*24:05"), Is.EqualTo(sequence));
        Assert.That(MhcflurryAffinityPredictor.GetPseudosequence("HLA-A*24:116"), Is.EqualTo(sequence));

        Assert.Multiple(() =>
        {
            Assert.That(MhcflurryAffinityPredictor.PredictPercentRank(table, 50000.0, "HLA-A*24:02"), Is.EqualTo(80.0));
            Assert.That(MhcflurryAffinityPredictor.PredictPercentRank(table, 5000.0, "HLA-A*24:02"), Is.EqualTo(60.0));
            Assert.That(MhcflurryAffinityPredictor.PredictPercentRank(table, 50000.0, "HLA-A*24:05"), Is.EqualTo(80.0));
            Assert.That(MhcflurryAffinityPredictor.PredictPercentRank(table, 50000.0, "HLA-A*24:116"), Is.EqualTo(50.0), "an own column wins over a donor");
        });
    }

    // mhcflurry: no column and no equal-pseudosequence allele with one -> ValueError (throw=True) / NaN (throw=False).
    [TestCase("HLA-A*01:01")]      // has a pseudosequence in the table, but no allele sharing it has a column here
    [TestCase("Not-An-Allele")]    // not in the table at all
    public void PredictPercentRank_AlleleWithoutAnyTransform_ThrowsAndTryIsFalseWithNaN(string allele)
    {
        PercentRankTable table = LoadSyntheticPercentRanks();

        Assert.Multiple(() =>
        {
            Assert.Throws<KeyNotFoundException>(() => MhcflurryAffinityPredictor.PredictPercentRank(table, 50.0, allele));
            Assert.That(MhcflurryAffinityPredictor.TryPredictPercentRank(table, 50.0, allele, out double rank), Is.False);
            Assert.That(rank, Is.NaN);
            Assert.That(MhcflurryAffinityPredictor.TryPredictPercentRank(table, 50.0, "HLA-A*02:01", out double own), Is.True);
            Assert.That(own, Is.EqualTo(10.0));
        });
    }

    [Test]
    public void PercentRankApi_NullArguments_Throw()
    {
        PercentRankTable table = LoadSyntheticPercentRanks();
        var nets = LoadSingleNet();

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => MhcflurryAffinityPredictor.LoadPercentRankTable(null!));
            Assert.Throws<ArgumentNullException>(() => MhcflurryAffinityPredictor.PredictPercentRank(null!, 1.0, "HLA-A*02:01"));
            Assert.Throws<ArgumentNullException>(() => MhcflurryAffinityPredictor.PredictPercentRank(table, 1.0, null!));
            Assert.Throws<ArgumentNullException>(() => MhcflurryAffinityPredictor.TryPredictPercentRank(null!, 1.0, "HLA-A*02:01", out _));
            Assert.Throws<ArgumentNullException>(() => MhcflurryAffinityPredictor.TryPredictPercentRank(table, 1.0, null!, out _));
            Assert.Throws<ArgumentNullException>(() => MhcflurryAffinityPredictor.PredictIc50AndPercentRank(null!, table, "SIINFEKL", "HLA-A*02:01"));
            Assert.Throws<ArgumentNullException>(() => MhcflurryAffinityPredictor.PredictIc50AndPercentRank(nets, null!, "SIINFEKL", "HLA-A*02:01"));
            Assert.Throws<ArgumentNullException>(() => MhcflurryAffinityPredictor.PredictIc50AndPercentRank(nets, table, null!, "HLA-A*02:01"));
            Assert.Throws<ArgumentNullException>(() => MhcflurryAffinityPredictor.PredictIc50AndPercentRank(nets, table, "SIINFEKL", null!));
        });
    }

    // predict_to_dataframe: prediction = geometric-mean ensemble IC50, prediction_percentile = percentile_ranks(prediction),
    // i.e. the rank of the ENSEMBLE value (not of a member). Ensemble [single, skip] fixtures, the oracle `synthetic` block:
    //   SIINFEKL/A*02:01  single 11483.195200734 -> 85,  skip 220.931890989 -> 30,  geometric 1592.797548432 -> 60
    //   GILGFVFTL/A*02:01 single 19.123149839 -> 10,     skip 220.951030433 -> 30,  geometric 65.002151210 -> 10
    //   NLVPMVATV/A*02:01 single 17.542640317 -> 10,     skip 220.829725388 -> 30,  geometric 62.240954714 -> 10
    //   SIINFEKL/B*07:02  single 28830.796646260 -> 83.33333333333334, skip 220.855459997 -> 0, geometric 2523.378460593 -> 16.666666666666668
    // (a member's rank differs from the ensemble's in two of the four cases: the percentile is not the mean of member ranks).
    [TestCase("SIINFEKL", "HLA-A*02:01", 1592.797548432, 60.0)]
    [TestCase("GILGFVFTL", "HLA-A*02:01", 65.002151210, 10.0)]
    [TestCase("NLVPMVATV", "HLA-A*02:01", 62.240954714, 10.0)]
    [TestCase("SIINFEKL", "HLA-B*07:02", 2523.378460593, 16.666666666666668)]
    public void PredictIc50AndPercentRank_TwoDistinctNetworks_RanksTheGeometricMeanIc50(
        string peptide, string allele, double geometricMeanIc50, double expectedPercentRank)
    {
        var nets = LoadSingleAndSkipEnsemble();
        PercentRankTable table = LoadSyntheticPercentRanks();

        var (ic50, percentRank) = MhcflurryAffinityPredictor.PredictIc50AndPercentRank(nets, table, peptide, allele);

        Assert.Multiple(() =>
        {
            AssertRelClose(ic50, geometricMeanIc50, OracleRelTol, "geometric-mean ensemble IC50");
            Assert.That(percentRank, Is.EqualTo(expectedPercentRank));
            Assert.That(ic50, Is.EqualTo(MhcflurryAffinityPredictor.PredictIc50(nets, peptide, allele)), "same IC50 as PredictIc50");
            Assert.That(percentRank, Is.EqualTo(MhcflurryAffinityPredictor.PredictPercentRank(table, ic50, allele)), "rank of the ensemble value");
            Assert.DoesNotThrow(() => OncologyAnalyzer.ClassifyBindingRank(percentRank, OncologyAnalyzer.MhcClass.ClassI), "a rank is a percentile in [0, 100]");
        });
    }

    [Test]
    public void PredictIc50AndPercentRank_SingleNetworkAndDonorAllele_FollowThePredictIc50Contract()
    {
        PercentRankTable table = LoadSyntheticPercentRanks();
        var single = LoadSingleNet();

        var (ic50, percentRank) = MhcflurryAffinityPredictor.PredictIc50AndPercentRank(single, table, "siinfekl", "HLA-A*24:02");

        Assert.Multiple(() =>
        {
            Assert.That(ic50, Is.EqualTo(MhcflurryAffinityPredictor.PredictIc50(single, "SIINFEKL", "HLA-A*24:02")), "lower case accepted as in PredictIc50");
            Assert.That(percentRank, Is.EqualTo(MhcflurryAffinityPredictor.PredictPercentRank(table, ic50, "HLA-A*24:05")), "A*24:02 is ranked with its donor A*24:05");
            // SIINFEKL/A*24:02 is above 10000 nM for this member -> idx 5 -> A*24:05 cdf 80
            Assert.That(ic50, Is.GreaterThan(10000.0));
            Assert.That(percentRank, Is.EqualTo(80.0));

            Assert.Throws<ArgumentException>(() => MhcflurryAffinityPredictor.PredictIc50AndPercentRank(single, table, "SIINFEKX", "HLA-A*02:01"), "non-standard residue, as PredictIc50");
            Assert.Throws<ArgumentOutOfRangeException>(() => MhcflurryAffinityPredictor.PredictIc50AndPercentRank(single, table, "SIIN", "HLA-A*02:01"), "length 4");
            Assert.Throws<KeyNotFoundException>(() => MhcflurryAffinityPredictor.PredictIc50AndPercentRank(single, table, "SIINFEKL", "HLA-Z*99:99"), "allele not in the pseudosequence table");
            Assert.Throws<KeyNotFoundException>(() => MhcflurryAffinityPredictor.PredictIc50AndPercentRank(single, table, "SIINFEKL", "HLA-A*01:01"), "pseudosequence, but no transform (ValueError in mhcflurry)");
            Assert.Throws<ArgumentException>(() => MhcflurryAffinityPredictor.PredictIc50AndPercentRank([], table, "SIINFEKL", "HLA-A*02:01"), "empty ensemble");
        });
    }

    // ---- loader: the real file format, strict validation (every violation is an InvalidDataException) ----

    private static IEnumerable<TestCaseData> MalformedPercentRankFiles()
    {
        string[] lines = SyntheticPercentRanksCsv.Split('\n', StringSplitOptions.RemoveEmptyEntries);
        string Join(IEnumerable<string> l) => string.Join("\n", l) + "\n";
        string[] Replace(int index, string value) { var copy = (string[])lines.Clone(); copy[index] = value; return copy; }

        yield return new TestCaseData("").SetName("LoadPercentRankTable_Empty");
        yield return new TestCaseData("bin,HLA-A*02:01\n").SetName("LoadPercentRankTable_HeaderOnly");
        yield return new TestCaseData(Join(Replace(0, "allele,HLA-A*02:01,HLA-B*07:02,HLA-C*07:02,HLA-A*24:05,HLA-A*24:116"))).SetName("LoadPercentRankTable_WrongHeaderFirstCell");
        yield return new TestCaseData(Join(Replace(0, "bin,HLA-A*02:01,HLA-A*02:01,HLA-C*07:02,HLA-A*24:05,HLA-A*24:116"))).SetName("LoadPercentRankTable_DuplicateAllele");
        yield return new TestCaseData(Join(lines.Take(lines.Length - 1))).SetName("LoadPercentRankTable_TruncatedBeforeTheLastRow");
        yield return new TestCaseData(Join(lines.Take(lines.Length - 3))).SetName("LoadPercentRankTable_TruncatedAfterAnEdgeRow");
        yield return new TestCaseData(Join(lines.Where((_, i) => i != 1))).SetName("LoadPercentRankTable_FirstEmptyBinRowMissing");
        yield return new TestCaseData(Join(Replace(4, "100.0,30.0,0.0,0.0"))).SetName("LoadPercentRankTable_RowWithMissingFields");
        yield return new TestCaseData(Join(Replace(4, "100.0,30.0,0.0,0.0,40.0,50.0,7.0"))).SetName("LoadPercentRankTable_RowWithExtraField");
        yield return new TestCaseData(Join(Replace(3, "100.0,10.0,0.0,0.0,20.0,50.0").Select((l, i) => i == 4 ? "10.0,30.0,0.0,0.0,40.0,50.0" : l))).SetName("LoadPercentRankTable_EdgesNotIncreasing");
        yield return new TestCaseData(Join(Replace(3, "10.0,NaN,0.0,0.0,20.0,50.0"))).SetName("LoadPercentRankTable_NaNCdfValue");
        yield return new TestCaseData(Join(Replace(3, "10.0,10.0,Infinity,0.0,20.0,50.0"))).SetName("LoadPercentRankTable_InfiniteCdfValue");
        yield return new TestCaseData(Join(Replace(3, "10.0,10.0,0.0,abc,20.0,50.0"))).SetName("LoadPercentRankTable_NonNumericCdfValue");
        yield return new TestCaseData(Join(Replace(3, "Infinity,10.0,0.0,0.0,20.0,50.0"))).SetName("LoadPercentRankTable_InfiniteEdge");
        yield return new TestCaseData(Join(Replace(3, "\"10.0\",10.0,0.0,0.0,20.0,50.0"))).SetName("LoadPercentRankTable_QuotedField");
    }

    [TestCaseSource(nameof(MalformedPercentRankFiles))]
    public void LoadPercentRankTable_MalformedFile_IsInvalidData(string csv)
    {
        using var stream = new MemoryStream(System.Text.Encoding.UTF8.GetBytes(csv));

        Assert.Throws<InvalidDataException>(() => MhcflurryAffinityPredictor.LoadPercentRankTable(stream));
    }

    // A header that names 300,000 alleles but is followed by no rows is plain truncation (the loader allocates from the
    // bytes it has read, never from a count claimed by the file).
    [Test]
    public void LoadPercentRankTable_HugeHeaderWithoutRows_IsInvalidData()
    {
        string header = "bin," + string.Join(",", Enumerable.Range(0, 300_000).Select(i => "A" + i)) + "\n";
        using var stream = new MemoryStream(System.Text.Encoding.UTF8.GetBytes(header));

        Assert.Throws<InvalidDataException>(() => MhcflurryAffinityPredictor.LoadPercentRankTable(stream));
    }

    // Short reads (network / gzip streams), a UTF-8 BOM and Windows line ends load the same table; the stream stays open.
    [Test]
    public void LoadPercentRankTable_ShortReadsGzipBomAndCrLf_LoadTheSameTable_StreamLeftOpen()
    {
        byte[] plain = System.Text.Encoding.UTF8.GetBytes(SyntheticPercentRanksCsv);
        byte[] bom = [0xEF, 0xBB, 0xBF, .. plain];
        byte[] crlf = System.Text.Encoding.UTF8.GetBytes(SyntheticPercentRanksCsv.Replace("\n", "\r\n"));
        var gz = new MemoryStream();
        using (var zip = new System.IO.Compression.GZipStream(gz, System.IO.Compression.CompressionMode.Compress, leaveOpen: true))
        {
            zip.Write(plain);
        }
        gz.Position = 0;
        var reference = LoadSyntheticPercentRanks();

        var trickle = new TrickleStream(new MemoryStream(plain), 1);
        var fromTrickle = MhcflurryAffinityPredictor.LoadPercentRankTable(trickle);
        var fromGzip = MhcflurryAffinityPredictor.LoadPercentRankTable(new System.IO.Compression.GZipStream(gz, System.IO.Compression.CompressionMode.Decompress));
        var fromBom = MhcflurryAffinityPredictor.LoadPercentRankTable(new MemoryStream(bom));
        var fromCrLf = MhcflurryAffinityPredictor.LoadPercentRankTable(new MemoryStream(crlf));
        var open = new MemoryStream(plain);
        MhcflurryAffinityPredictor.LoadPercentRankTable(open);

        Assert.Multiple(() =>
        {
            foreach (PercentRankTable candidate in new[] { fromTrickle, fromGzip, fromBom, fromCrLf })
            {
                Assert.That(candidate.Edges, Is.EqualTo(reference.Edges));
                foreach ((string allele, double[] expected) in PercentRankExpected)
                {
                    for (int i = 0; i < PercentRankProbes.Length; i++)
                    {
                        double actual = MhcflurryAffinityPredictor.PredictPercentRank(candidate, PercentRankProbes[i], allele);
                        Assert.That(actual, double.IsNaN(expected[i]) ? Is.NaN : Is.EqualTo(expected[i]), $"{allele} {PercentRankProbes[i]}");
                    }
                }
            }
            Assert.That(open.CanRead, Is.True, "the caller's stream stays open");
        });
    }

    // Immutability and thread safety: the table is read-only after loading and concurrent calls (including the first,
    // racing resolution of a donor) give the sequential answers.
    [Test]
    public void PercentRankTable_IsReadOnly_AndConcurrentCallsEqualTheSequentialResults()
    {
        PercentRankTable table = LoadSyntheticPercentRanks();
        var edges = (IList<double>)table.Edges;
        Assert.That(edges.IsReadOnly, Is.True);
        Assert.Throws<NotSupportedException>(() => edges[0] = 99.0);
        Assert.Throws<NotSupportedException>(() => edges.Add(1e9));
        Assert.That(table.Edges[0], Is.EqualTo(1.0));

        string[] alleles = ["HLA-A*02:01", "HLA-B*07:02", "HLA-C*07:02", "HLA-A*24:02", "HLA-A*24:05", "HLA-A*24:116"];
        double[] sequential = alleles.SelectMany(a => PercentRankProbes.Select(x => MhcflurryAffinityPredictor.PredictPercentRank(table, x, a))).ToArray();
        PercentRankTable fresh = LoadSyntheticPercentRanks();            // donors not yet resolved
        var results = new double[sequential.Length * 4];
        Parallel.For(0, results.Length, new ParallelOptions { MaxDegreeOfParallelism = 8 }, i =>
        {
            int j = i % sequential.Length;
            results[i] = MhcflurryAffinityPredictor.PredictPercentRank(fresh, PercentRankProbes[j % PercentRankProbes.Length], alleles[j / PercentRankProbes.Length]);
        });

        for (int i = 0; i < results.Length; i++)
        {
            Assert.That(results[i], double.IsNaN(sequential[i % sequential.Length]) ? Is.NaN : Is.EqualTo(sequential[i % sequential.Length]), $"call {i}");
        }
    }

    #endregion
}
