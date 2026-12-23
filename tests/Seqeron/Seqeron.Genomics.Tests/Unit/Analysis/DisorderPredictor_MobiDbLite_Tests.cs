// DISORDER-REGION-001 — MobiDB-lite release rules (v3 vs 4.0), consensus members (IUPred 1.0, GlobPlot, DisEMBL) and the
// 5-of-8 consensus (audit A22.1 / A22.2).
// Evidence: docs/Evidence/DISORDER-REGION-001-Evidence.md (section MobiDB-lite consensus)
// TestSpec: tests/TestSpecs/DISORDER-REGION-001.md
// Sources: Necci M, Piovesan D, Tosatto SCE (2021) Bioinformatics 36:5533 (MobiDB-lite 3.0); Mehdiabadi et al. (2025)
//          Bioinformatics 41:btaf297 (MobiDB-lite 4.0); BioComputingUP/MobiDB-lite tag v3 and branch main (consensus.py,
//          iupred.py, globplot.py, disembl.py, tisean.py); IUPred 1.0 iupred_string.c, DisEMBL 1.4 disembl.c, TISEAN 2.1 sav_gol.c.
//
// Every locked value was produced by running the UNMODIFIED reference code (Python 3.13; the bundled iupred_string and sav_gol
// binaries; DisEMBL disembl.c compiled with gcc) on the inputs stored here:
//   * mdb_flavor_v3v4.tsv      : 400 sequences, sub-regions of v3 (get_region_features) and of main (get_region_features/_bin)
//   * iupred1_oracle.tsv       : iupred_string output on SYNTHETIC ss/histo/ss_casp/histo_casp tables (generated below)
//   * disembl_globplot_oracle.tsv: disembl.run / globplot.run (sav_gol) with SYNTHETIC DisEMBL weight headers (generated below)
//   * consensus_oracle.tsv     : consensus.py predict() post-processing with synthetic per-predictor scores (formula below)
// The real IUPred and DisEMBL parameter files are third-party property and are not stored; real-file parity is in the Evidence.

using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class DisorderPredictor_MobiDbLite_Tests
{
    private const string IupredAlphabet = "GAVLIFPSTCMWYNQDEKRH";

    private static IEnumerable<string[]> ReadRows(string resource)
    {
        using var stream = typeof(DisorderPredictor_MobiDbLite_Tests).Assembly
            .GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Disorder." + resource)!;
        using var reader = new StreamReader(stream);
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
            if (line.Length > 0 && line[0] != '#')
                yield return line.Split('\t');
    }

    private static readonly Lazy<Dictionary<string, string>> MemberSeqs =
        new(() => ReadRows("mdb_member_seqs.tsv").ToDictionary(r => r[0], r => r[1]));

    private static string FlavorName(DisorderPredictor.DisorderFlavor f) => f switch
    {
        DisorderPredictor.DisorderFlavor.Polyampholyte => "Polyampholyte",
        DisorderPredictor.DisorderFlavor.PositivePolyelectrolyte => "Positive Polyelectrolyte",
        DisorderPredictor.DisorderFlavor.NegativePolyelectrolyte => "Negative Polyelectrolyte",
        DisorderPredictor.DisorderFlavor.CysteineRich => "Cysteine-rich",
        DisorderPredictor.DisorderFlavor.ProlineRich => "Proline-rich",
        DisorderPredictor.DisorderFlavor.GlycineRich => "Glycine-rich",
        DisorderPredictor.DisorderFlavor.LowComplexity => "Low complexity",
        DisorderPredictor.DisorderFlavor.Polar => "Polar",
        _ => f.ToString()
    };

    private static string Encode(IEnumerable<DisorderPredictor.FlavorSubregion> subregions) =>
        string.Join(";", subregions.OrderBy(s => s.Start).Select(s => $"{s.Start}-{s.End}-{FlavorName(s.Flavor)}"));

    private static bool[] Mask(string bits) => bits.Select(c => c == '1').ToArray();

    // ---- A22.1 MobiDB-lite v3 vs 4.0 flavour rules ------------------------------------------------------------------------

    private static readonly Lazy<List<string[]>> FlavorRows = new(() => ReadRows("mdb_flavor_v3v4.tsv").ToList());

    [Test]
    public void Flavor_V3_MatchesReferenceV3_AllRows()
    {
        Assert.That(FlavorRows.Value, Has.Count.EqualTo(400));
        foreach (var r in FlavorRows.Value)
        {
            var span = r[2].Split('-');
            var got = DisorderPredictor.PredictFlavorSubregionsMobiDbLite(
                r[0], new[] { (int.Parse(span[0]), int.Parse(span[1])) }, Mask(r[1]), DisorderPredictor.MobiDbLiteRelease.V3);
            Assert.That(Encode(got), Is.EqualTo(r[3]), $"v3 {r[0]} region {r[2]}");
        }
    }

    [Test]
    public void Flavor_V4_MatchesReferenceMain_AllRows()
    {
        foreach (var r in FlavorRows.Value)
        {
            var span = r[2].Split('-');
            var got = DisorderPredictor.PredictFlavorSubregionsMobiDbLite(
                r[0], new[] { (int.Parse(span[0]), int.Parse(span[1])) }, Mask(r[1]), DisorderPredictor.MobiDbLiteRelease.V4);
            Assert.That(Encode(got), Is.EqualTo(r[4]), $"v4 {r[0]} region {r[2]}");
        }
    }

    [Test]
    public void Flavor_V3AndV4_DifferExactlyWhereReferenceDiffers()
    {
        var differing = FlavorRows.Value.Where(r => r[5] == "1").ToList();
        Assert.That(differing, Has.Count.EqualTo(20), "fixture contains 20 rows where the references disagree");
        foreach (var r in differing)
            Assert.That(r[3], Is.Not.EqualTo(r[4]));
        foreach (var r in FlavorRows.Value.Where(r => r[5] == "0"))
            Assert.That(r[3], Is.EqualTo(r[4]));
    }

    [Test]
    public void Flavor_DefaultReleaseIsV4()
    {
        var r = FlavorRows.Value.First(x => x[5] == "1");
        var span = r[2].Split('-');
        var regions = new[] { (int.Parse(span[0]), int.Parse(span[1])) };
        var byDefault = DisorderPredictor.PredictFlavorSubregionsMobiDbLite(r[0], regions, Mask(r[1]));
        Assert.That(Encode(byDefault), Is.EqualTo(r[4]));
    }

    // ---- A22.2 TISEAN sav_gol via GlobPlot / DisEMBL / IUPred 1.0 --------------------------------------------------------

    private static readonly Lazy<Dictionary<string, string[]>> MemberOracle =
        new(() => ReadRows("disembl_globplot_oracle.tsv").ToDictionary(r => r[0], r => r[1..]));

    private static double[]? ExpectedMember(string key)
    {
        var raw = MemberOracle.Value[key];
        return raw.Length == 1 && raw[0] == "NULL" ? null : raw.Select(s => double.Parse(s, CultureInfo.InvariantCulture)).ToArray();
    }

    [TestCaseSource(nameof(MemberSequenceNames))]
    public void GlobPlot_MatchesMobiDbLiteReference(string name)
    {
        var expected = ExpectedMember(name + ".glob");
        var actual = DisorderPredictor.PredictGlobPlot(MemberSeqs.Value[name]);
        if (expected is null) { Assert.That(actual, Is.Null); return; }
        Assert.That(actual, Is.Not.Null);
        Assert.That(actual!, Has.Length.EqualTo(expected.Length));
        for (int i = 0; i < expected.Length; i++)
            Assert.That(actual[i], Is.EqualTo(expected[i]).Within(5e-6), $"{name}[{i}]");
    }

    private static IEnumerable<string> MemberSequenceNames() =>
        new[] { "ASYN", "MIX", "NONSTD", "SHORT12", "ONE", "TWO", "THREE", "LONG300", "LOWER", "RAND_AA" };

    // DisEMBL weights: synthetic, ((i*7919 + a*104729) % 2003 - 1000)/700 with a = 1..20 over r19_1-5, b41_1-5, m9_1-5, m21_1-5.
    private static DisorderPredictor.DisEmblParameters SyntheticDisEmbl()
    {
        var texts = new StringBuilder();
        int a = 0;
        foreach (var (prefix, window, hidden) in new[] { ("r19_", 19, 30), ("b41_", 41, 5), ("m9_", 9, 30), ("m21_", 21, 30) })
            for (int k = 1; k <= 5; k++)
            {
                a++;
                int n = (21 * window + 1) * hidden + (hidden + 1) * 2;
                texts.Append($"float const {prefix}{k}[(na*{window}+1)*{hidden}+({hidden}+1)*2] = {{\n");
                for (int i = 0; i < n; i++)
                {
                    double v = (((i * 7919L + a * 104729L) % 2003) - 1000) / 700.0;
                    texts.Append(v.ToString("F5", CultureInfo.InvariantCulture));
                    texts.Append(i + 1 < n ? ", " : "\n");
                }
                texts.Append("};\n\n");
            }
        return DisorderPredictor.DisEmblParameters.Load(texts.ToString());
    }

    [TestCaseSource(nameof(MemberSequenceNames))]
    public void DisEmbl_HotLoopsAndRem465_MatchReference(string name)
    {
        var (hot, rem) = DisorderPredictor.PredictDisEmbl(MemberSeqs.Value[name], SyntheticDisEmbl());
        foreach (var (actual, key) in new[] { (hot, name + ".hl"), (rem, name + ".rem") })
        {
            var expected = ExpectedMember(key);
            if (expected is null) { Assert.That(actual, Is.Null, key); continue; }
            Assert.That(actual, Is.Not.Null, key);
            Assert.That(actual!, Has.Length.EqualTo(expected.Length), key);
            for (int i = 0; i < expected.Length; i++)
                Assert.That(actual[i], Is.EqualTo(expected[i]).Within(5e-6), $"{key}[{i}]");
        }
    }

    [Test]
    public void DisEmbl_MissingArray_Throws() =>
        Assert.Throws<FormatException>(() => DisorderPredictor.DisEmblParameters.Load("float const r19_1[(na*19+1)*30+(30+1)*2] = { 1, 2 };"));

    // IUPred 1.0 tables: synthetic, same generating formulas as the oracle run.
    private static string Iupred1Matrix(int mulI, int mulJ, int mod, int offset)
    {
        var sb = new StringBuilder();
        for (int i = 0; i < 20; i++)
            for (int j = 0; j < 20; j++)
                sb.Append($"{i,5} {IupredAlphabet[i]} {j,5} {IupredAlphabet[j]}    ")
                  .Append((((i * mulI + j * mulJ) % mod - offset) / 6.0).ToString("F8", CultureInfo.InvariantCulture)).Append(" \n");
        return sb.ToString();
    }

    private static string Iupred1Histogram(double min, double max, int bins, params string[] comments)
    {
        var sb = new StringBuilder();
        sb.Append(string.Create(CultureInfo.InvariantCulture, $"#  {min,9:F4} {max,9:F4} {bins,5}\n"));
        foreach (var c in comments) sb.Append(c).Append('\n');
        for (int r = 0; r < bins; r++)
        {
            double pos = min + r * (max - min) / bins;
            double p = 1 - r / (double)(bins - 1);
            sb.Append(string.Create(CultureInfo.InvariantCulture, $"{r,5} {pos,9:F4} {0.0179,10:F4} {0.0,10:F4} {p,10:F4} \n"));
        }
        return sb.ToString();
    }

    private static DisorderPredictor.Iupred1Parameters SyntheticIupred1(bool negateMatrices = false)
    {
        string Fix(string m) => negateMatrices ? Negate(m) : m;
        return DisorderPredictor.Iupred1Parameters.Load(
            new StringReader(Fix(Iupred1Matrix(7, 11, 29, 14))),
            new StringReader(Iupred1Histogram(-0.8, 0.8, 160, "#   -0.0017     0.3220", "#    0.6643     0.3450")),
            new StringReader(Fix(Iupred1Matrix(5, 13, 31, 12))),
            new StringReader(Iupred1Histogram(-0.95, 1.0, 130)));
    }

    private static string Negate(string matrix) =>
        string.Join("\n", matrix.Split('\n', StringSplitOptions.RemoveEmptyEntries).Select(l =>
        {
            var f = l.Split(' ', StringSplitOptions.RemoveEmptyEntries);
            double v = -double.Parse(f[4], CultureInfo.InvariantCulture);
            return $"{f[0],5} {f[1]} {f[2],5} {f[3]}    {v.ToString("F8", CultureInfo.InvariantCulture)} ";
        })) + "\n";

    private static readonly Lazy<Dictionary<string, double[]>> Iupred1Oracle = new(() =>
        ReadRows("iupred1_oracle.tsv").ToDictionary(
            r => r[0], r => r[1..].Select(s => double.Parse(s, CultureInfo.InvariantCulture)).ToArray()));

    [Test]
    public void Iupred1_LongAndShort_MatchIupredStringProgram([ValueSource(nameof(Iupred1Names))] string name, [Values(false, true)] bool shortMode)
    {
        var expected = Iupred1Oracle.Value[name + (shortMode ? ".short" : ".long")];
        var actual = DisorderPredictor.PredictIupred1(MemberSeqs.Value[name], SyntheticIupred1(), shortMode);
        Assert.That(actual, Has.Length.EqualTo(expected.Length));
        for (int i = 0; i < expected.Length; i++)
            Assert.That(actual[i], Is.EqualTo(expected[i]).Within(1e-9), $"{name}[{i}] short={shortMode}");
    }

    private static IEnumerable<string> Iupred1Names() =>
        new[] { "ASYN", "MIX", "NONSTD", "SHORT12", "ONE", "TWO", "THREE", "LONG300", "LOWER" };

    [Test]
    public void Iupred1_MatrixSignConvention_NegatedMatrixGivesSameScores()
    {
        // read_ref flips the sign of every entry when REF[9][9] < 0 (IUPred stores energies of either sign convention).
        var seq = MemberSeqs.Value["ASYN"];
        var p = SyntheticIupred1();
        var q = SyntheticIupred1(negateMatrices: true);
        // Synthetic ss[9][9] = +0.5; the negated table has -0.5 there, so the loader flips it back to the original matrix.
        var original = DisorderPredictor.PredictIupred1(seq, p);
        var negated = DisorderPredictor.PredictIupred1(seq, q);
        Assert.That(negated, Is.EqualTo(original));
    }

    [Test]
    public void Iupred1_Contracts()
    {
        Assert.Throws<ArgumentNullException>(() => DisorderPredictor.PredictIupred1("MKV", null!));
        Assert.That(DisorderPredictor.PredictIupred1("", SyntheticIupred1()), Is.Empty);
        Assert.Throws<FormatException>(() => DisorderPredictor.Iupred1Parameters.Load(
            new StringReader("0 G 0 G 1.0"), new StringReader("bad"), new StringReader("0 G 0 G 1.0"), new StringReader("bad")));
    }

    [Test]
    public void ComputeMemberScores_ReturnsOnlyWhatIsObtainable()
    {
        var seq = MemberSeqs.Value["ASYN"];
        var globOnly = DisorderPredictor.ComputeMobiDbLiteMemberScores(seq);
        Assert.That(globOnly.Keys, Is.EquivalentTo(new[] { DisorderPredictor.MobiDbLitePredictor.GlobPlot }));
        var all = DisorderPredictor.ComputeMobiDbLiteMemberScores(seq, SyntheticIupred1(), SyntheticDisEmbl());
        Assert.That(all.Keys, Is.EquivalentTo(new[]
        {
            DisorderPredictor.MobiDbLitePredictor.GlobPlot, DisorderPredictor.MobiDbLitePredictor.IupredLong,
            DisorderPredictor.MobiDbLitePredictor.IupredShort, DisorderPredictor.MobiDbLitePredictor.DisEmblHotLoops,
            DisorderPredictor.MobiDbLitePredictor.DisEmblRem465
        }));
    }

    // ---- A22.2 consensus --------------------------------------------------------------------------------------------------

    private static readonly string[] ConsensusOrder =
        { "disembl-hl", "disembl-rem465", "espritz-d", "espritz-n", "espritz-x", "globplot", "iupred-l", "iupred-s" };

    private static IEnumerable<string[]> ConsensusRows() => ReadRows("consensus_oracle.tsv");

    private static IEnumerable<string> ConsensusCaseNames() => ConsensusRows().Select(r => r[0]);

    // Synthetic per-predictor score: (((i/9)*(a+p) + (i/3)*(b+2p) + 17p) % 101)/100, minus 0.3 for GlobPlot (p = 5).
    private static Dictionary<DisorderPredictor.MobiDbLitePredictor, IReadOnlyList<double>?> SyntheticScores(
        int length, int a, int b, ISet<string> drop)
    {
        var scores = new Dictionary<DisorderPredictor.MobiDbLitePredictor, IReadOnlyList<double>?>();
        for (int p = 0; p < 8; p++)
        {
            if (drop.Contains(ConsensusOrder[p])) continue;
            var v = new double[length];
            for (int i = 0; i < length; i++)
                v[i] = (((i / 9) * (a + p) + (i / 3) * (b + 2 * p) + p * 17) % 101) / 100.0 - (p == 5 ? 0.3 : 0.0);
            scores[(DisorderPredictor.MobiDbLitePredictor)p] = v;
        }
        return scores;
    }

    [TestCaseSource(nameof(ConsensusCaseNames))]
    public void Consensus_MatchesMobiDbLiteReference(string name)
    {
        var r = ConsensusRows().First(x => x[0] == name);
        int length = int.Parse(r[1]), a = int.Parse(r[2]), b = int.Parse(r[3]);
        var drop = new HashSet<string>(r[4].Split(',', StringSplitOptions.RemoveEmptyEntries));
        bool round = r[5] == "1";
        double threshold = double.Parse(r[6], CultureInfo.InvariantCulture);

        var result = DisorderPredictor.PredictMobiDbLiteConsensus(
            r[7], SyntheticScores(length, a, b, drop), force: drop.Count > 0, threshold: threshold, roundScores: round,
            lowComplexityMask: Mask(r[8]));

        Assert.That(result.PredictorsUsed, Is.EqualTo(8 - drop.Count));
        Assert.That(result.States, Is.EqualTo(r[9]));
        string regions = string.Join(",", result.Regions.Select(x => $"{x.Start}-{x.End}"));
        Assert.That(regions, Is.EqualTo(r[10]));
        Assert.That(Encode(result.Subregions), Is.EqualTo(r[11]));
        var expectedAgreement = r[12].Split(',').Select(s => double.Parse(s, CultureInfo.InvariantCulture)).ToArray();
        Assert.That(result.Agreement, Has.Length.EqualTo(expectedAgreement.Length));
        for (int i = 0; i < expectedAgreement.Length; i++)
            Assert.That(result.Agreement[i], Is.EqualTo(expectedAgreement[i]).Within(1e-12), $"{name} agreement[{i}]");
    }

    [Test]
    public void Consensus_MissingPredictorWithoutForce_ThrowsNamingThePredictor()
    {
        var scores = SyntheticScores(100, 3, 5, new HashSet<string> { "espritz-x" });
        var ex = Assert.Throws<InvalidOperationException>(() => DisorderPredictor.PredictMobiDbLiteConsensus(new string('A', 100), scores));
        Assert.That(ex!.Message, Does.Contain("EspritzX"));
    }

    [Test]
    public void Consensus_WrongLengthScoresAreExcluded_NoneUsableThrows()
    {
        var scores = SyntheticScores(100, 3, 5, new HashSet<string>());
        scores[DisorderPredictor.MobiDbLitePredictor.GlobPlot] = new double[99];
        var forced = DisorderPredictor.PredictMobiDbLiteConsensus(new string('A', 100), scores, force: true);
        Assert.That(forced.PredictorsUsed, Is.EqualTo(7));
        Assert.Throws<InvalidOperationException>(() => DisorderPredictor.PredictMobiDbLiteConsensus(
            new string('A', 100), new Dictionary<DisorderPredictor.MobiDbLitePredictor, IReadOnlyList<double>?>(), force: true));
    }

    [Test]
    public void Consensus_Contracts()
    {
        var scores = SyntheticScores(10, 1, 1, new HashSet<string>());
        Assert.Throws<ArgumentException>(() => DisorderPredictor.PredictMobiDbLiteConsensus("", scores));
        Assert.Throws<ArgumentNullException>(() => DisorderPredictor.PredictMobiDbLiteConsensus("AAAA", null!));
        Assert.That(DisorderPredictor.MobiDbLiteStateThresholds, Has.Count.EqualTo(8));
        Assert.That(DisorderPredictor.MobiDbLiteStateThresholds[DisorderPredictor.MobiDbLitePredictor.EspritzD], Is.EqualTo(0.5072));
        Assert.That(DisorderPredictor.MobiDbLiteConsensusThreshold, Is.EqualTo(0.625));
    }
}
