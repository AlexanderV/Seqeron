// DISORDER-MORF-001 — IUPred2 short / glob / new-smoothing and IUPred3 (long, short, glob, redox)
// Evidence: docs/Evidence/DISORDER-MORF-001-Evidence.md (audit A21)
// TestSpec: tests/TestSpecs/DISORDER-MORF-001.md (section IUPred2A modes / IUPred3)
// Sources: Mészáros B, Erdős G, Dosztányi Z (2018) NAR 46:W329-W337 (IUPred2A) and Erdős G, Dosztányi Z (2021)
//          NAR 49:W297-W303 (IUPred3); reference code doszilab/iupred2a iupred2a_lib.py (iupred(), 'short'/'glob',
//          new_smoothing) and the IUPred3 iupred3_lib.py (savgol 'medium' / 'strong' smoothing, iupred_redox,
//          get_redox_regions).
//
// The real parameter tables are ELTE property (no redistribution), so, as in the ANCHOR2 tests, SYNTHETIC tables with exact
// generating formulas are used and the locked arrays (TestData/Disorder/iupred_synth_oracle.tsv) were produced by running the
// UNMODIFIED reference libraries on the same tables (Python 3.13, scipy 1.18.1, repr output):
//   long matrix A (standard)   ((i*7+j*13)%41-20)/9.0                      (as DisorderPredictor_Anchor2_Tests)
//   long matrix B (glob)       ((i*7+j*13)%41-20)/90.0 + (1.5 if i<10 else -1.5)   -> designed to give globular blocks
//   short matrix               ((i*5+j*3)%43-21)/7.0
//   long histogram             120 bins, position -0.6+r*0.01, probability (119-r)/119
//   short histogram            108 bins, position -0.95+r*0.05, probability (107-r)/107
// Real-table parity (TP53 / α-synuclein against the unmodified libraries) is recorded in the Evidence.

using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class DisorderPredictor_Iupred_Tests
{
    private const string AA = "ACDEFGHIKLMNPQRSTVWY";
    private const double Tol = 1e-12;

    private const string AlphaSynuclein =
        "MDVFMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLYVGSKTKEGVVHGVATVAEKTKEQVTNVGGAVVTGVTAVAQKTVEGAGSIAAATGFVKKDQLGKNEEGAPQEGILEDMPVDPDNEAYEMPSEEGYQDYEPEA";
    private const string Short25 = "MDVFMKGLSKAKEGVVAAAEKTKQG";
    // Blocks of "globular-type" (A-L, rows 0-9 of matrix B) and "other" residues: G50 D20 G40 D60 G30 D10 G35 (seeded random).
    private const string GlobBlocks =
        "LFGKAIEADCGIEHKCLEAEHFDHDCDLLIDDAAEEDDFGEKEDEHFAGHPPRNSRYYMYSNRSRVSPVVDAFAGHAKHGHLAIADLECEIGKGKFICLGFAHCEGKLGDSRWNRSRPNPRVPMNYWTMQYSRVTPMMVSQPYPTNPTSPMTRPVYPWVVSVRRVTPNTWDIGDCIFKKKGCGLAFGKFIFFGDLAIKFGRVRWSSRSTSDIGGKDKDEGIFCHDLLKHFLKFAEDLILDEDAIE";
    private const string RedoxSeq =
        "ECGDKGCRKCGESRRLRRNCKCDGQCCTCCGRECFMWVVFLLDCTACFDNQRCSQCCCGMFCCCLDHDCYEWHCKRKDCYDFTHCRCCFVSKMCCCLTGTFVQCRSTIRWMCMWSSMRCH";

    private static string F(double v) => v.ToString("R", CultureInfo.InvariantCulture);

    private static string Matrix(Func<int, int, double> f)
    {
        var sb = new StringBuilder();
        for (int i = 0; i < AA.Length; i++)
            for (int j = 0; j < AA.Length; j++)
                sb.Append(AA[i]).Append(' ').Append(AA[j]).Append(' ').Append(F(f(i, j))).Append('\n');
        return sb.ToString();
    }

    private static string LongMatrixA() => Matrix((i, j) => ((i * 7 + j * 13) % 41 - 20) / 9.0);
    private static string LongMatrixB() => Matrix((i, j) => ((i * 7 + j * 13) % 41 - 20) / 90.0 + (i < 10 ? 1.5 : -1.5));
    private static string ShortMatrix() => Matrix((i, j) => ((i * 5 + j * 3) % 43 - 21) / 7.0);
    private static string AnchorMatrix() => Matrix((i, j) => ((i * 11 + j * 5) % 37 - 18) / 1.0);

    private static string InterfaceText()
    {
        var sb = new StringBuilder();
        for (int k = 0; k < AA.Length; k++)
            sb.Append(k + 1).Append('\t').Append(AA[k]).Append('\t').Append(F((k + 3) / 250.0)).Append('\n');
        return sb.ToString();
    }

    private static string Histogram(int bins, double origin, double step, string comment)
    {
        var sb = new StringBuilder("# " + comment + "\n");
        for (int r = 0; r < bins; r++)
            sb.Append(r).Append(' ').Append(F(origin + r * step)).Append(" 0.0 0.0 ").Append(F((bins - 1 - r) / (double)(bins - 1))).Append('\n');
        return sb.ToString();
    }

    private static string LongHistogram() => Histogram(120, -0.6, 0.01, "synthetic long");
    private static string ShortHistogram() => Histogram(108, -0.95, 0.05, "synthetic short");

    private static DisorderPredictor.Iupred2aParameters Params(bool globMatrix = false, bool withShort = true) =>
        DisorderPredictor.Iupred2aParameters.Load(
            new StringReader(globMatrix ? LongMatrixB() : LongMatrixA()), new StringReader(LongHistogram()),
            new StringReader(AnchorMatrix()), new StringReader(InterfaceText()),
            withShort ? new StringReader(ShortMatrix()) : null, withShort ? new StringReader(ShortHistogram()) : null);

    // ---- oracle corpus ---------------------------------------------------------------------------------------------

    private static readonly Lazy<Dictionary<string, string[]>> Oracle = new(() =>
    {
        using var stream = typeof(DisorderPredictor_Iupred_Tests).Assembly
            .GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Disorder.iupred_synth_oracle.tsv")!;
        using var reader = new StreamReader(stream);
        var map = new Dictionary<string, string[]>();
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
        {
            var f = line.Split('\t');
            map[f[0]] = f[1..];
        }
        return map;
    });

    private static double[] Expected(string key) =>
        Oracle.Value[key].Select(s => double.Parse(s, CultureInfo.InvariantCulture)).ToArray();

    private static (int Start, int End)[] ExpectedRegions(string key) =>
        Oracle.Value[key].Select(s => s.Split(',')).Select(a => (int.Parse(a[0]), int.Parse(a[1]))).ToArray();

    private static void AssertProfile(double[] actual, string key)
    {
        var expected = Expected(key);
        Assert.That(actual, Has.Length.EqualTo(expected.Length), key);
        for (int i = 0; i < expected.Length; i++)
            Assert.That(actual[i], Is.EqualTo(expected[i]).Within(Tol), $"{key} at {i}");
    }

    // ---- IUPred2 short / glob / new smoothing ------------------------------------------------------------------------

    [Test]
    public void Iupred2Short_AlphaSynuclein_MatchesReference()
    {
        AssertProfile(DisorderPredictor.PredictIupred2Short(AlphaSynuclein, Params()), "i2.short.asyn");
    }

    [Test]
    public void Iupred2Short_SequenceShorterThanWindow_PaddedWithMinus126_MatchesReference()
    {
        // 25 residues < 2*25+1 neighbourhood and the +-10 smoothing window reaches beyond both termini (pad energy -1.26).
        AssertProfile(DisorderPredictor.PredictIupred2Short(Short25, Params()), "i2.short.short");
    }

    [Test]
    public void Iupred2Long_NewSmoothing_MatchesReference_AndDefaultUnchanged()
    {
        var p = Params();
        AssertProfile(DisorderPredictor.PredictIupred2Long(AlphaSynuclein, p, newSmoothing: true), "i2.long.ns.asyn");
        Assert.That(DisorderPredictor.PredictIupred2Long(AlphaSynuclein, p, newSmoothing: false),
            Is.EqualTo(DisorderPredictor.PredictIupred2Long(AlphaSynuclein, p)));
    }

    [Test]
    public void Iupred2Glob_DesignedBlocks_ScoresAndDomainsMatchReference()
    {
        var r = DisorderPredictor.PredictIupred2Glob(GlobBlocks, Params(globMatrix: true));
        AssertProfile(r.Scores, "i2.glob.glob");
        // Reference text output: "globular domain 1. 1-107" and "2. 174-245" (1-based) -> 0-based inclusive below.
        Assert.That(r.Domains.Select(d => (d.Start, d.End)), Is.EqualTo(ExpectedRegions("i2.glob.glob.domains")));
        Assert.That(r.Domains.Select(d => (d.Start, d.End)), Is.EqualTo(new[] { (0, 106), (173, 244) }));
    }

    [Test]
    public void Iupred2Glob_NoDomainWhenEnergyStaysBelowThreshold()
    {
        var r = DisorderPredictor.PredictIupred2Glob(AlphaSynuclein, Params());
        AssertProfile(r.Scores, "i2.glob.asyn");
        Assert.That(r.Domains, Is.Empty);
        Assert.That(Oracle.Value["i2.glob.asyn.domains"].Where(s => s.Length > 0), Is.Empty);
    }

    // ---- IUPred3 ---------------------------------------------------------------------------------------------------------

    [TestCase(DisorderPredictor.Iupred3Smoothing.Medium, "medium")]
    [TestCase(DisorderPredictor.Iupred3Smoothing.Strong, "strong")]
    [TestCase(DisorderPredictor.Iupred3Smoothing.None, "None")]
    public void Iupred3_LongAndShort_MatchReference(DisorderPredictor.Iupred3Smoothing smoothing, string key)
    {
        var p = Params();
        AssertProfile(DisorderPredictor.PredictIupred3(AlphaSynuclein, p, DisorderPredictor.Iupred3Mode.Long, smoothing), $"i3.long.{key}.asyn");
        AssertProfile(DisorderPredictor.PredictIupred3(AlphaSynuclein, p, DisorderPredictor.Iupred3Mode.Short, smoothing), $"i3.short.{key}.asyn");
    }

    [TestCase(DisorderPredictor.Iupred3Smoothing.Medium, "medium")]
    [TestCase(DisorderPredictor.Iupred3Smoothing.Strong, "strong")]
    [TestCase(DisorderPredictor.Iupred3Smoothing.None, "None")]
    public void Iupred3_Glob_ScoresMatchReference_DomainsIndependentOfSmoothing(DisorderPredictor.Iupred3Smoothing smoothing, string key)
    {
        var p = Params(globMatrix: true);
        var r = DisorderPredictor.PredictIupred3Glob(GlobBlocks, p, smoothing);
        AssertProfile(r.Scores, $"i3.glob.{key}.glob");
        Assert.That(r.Domains.Select(d => (d.Start, d.End)), Is.EqualTo(ExpectedRegions("i3.glob.domains")));
        AssertProfile(DisorderPredictor.PredictIupred3(GlobBlocks, p, DisorderPredictor.Iupred3Mode.Glob, smoothing), $"i3.glob.{key}.glob");
    }

    [Test]
    public void Iupred3_Defaults_AreLongWithSavitzkyGolay()
    {
        var p = Params();
        Assert.That(DisorderPredictor.PredictIupred3(AlphaSynuclein, p),
            Is.EqualTo(DisorderPredictor.PredictIupred3(AlphaSynuclein, p, DisorderPredictor.Iupred3Mode.Long, DisorderPredictor.Iupred3Smoothing.Medium)));
        AssertProfile(DisorderPredictor.PredictIupred3(AlphaSynuclein, p), "i3.long.medium.asyn");
    }

    [Test]
    public void Iupred3_Redox_ProfileAndRegionsMatchReference()
    {
        var p = Params();
        var redox = DisorderPredictor.PredictIupred3Redox(RedoxSeq, p);
        var native = DisorderPredictor.PredictIupred3(RedoxSeq, p);
        AssertProfile(redox, "i3.redox.profile");
        AssertProfile(native, "i3.redox.iupred");
        var regions = DisorderPredictor.FindIupred3RedoxRegions(redox, native);
        // Reference get_redox_regions -> {0: 26, 56: 87}.
        Assert.That(regions, Is.EqualTo(ExpectedRegions("i3.redox.regions")));
        Assert.That(regions, Is.EqualTo(new[] { (0, 26), (56, 87) }));
        Assert.That(DisorderPredictor.PredictIupred3RedoxRegions(RedoxSeq, p), Is.EqualTo(regions));
    }

    [Test]
    public void Iupred3_RedoxRegions_JoinRegionsCloserThanTenResidues()
    {
        // Hand-built profiles: two spans of 20 residues (3 opening positions each) 5 residues apart -> joined (get_redox_regions).
        var redox = new double[60];
        var native = new double[60];
        for (int i = 0; i < 60; i++) { redox[i] = 0.2; native[i] = 0.2; }
        void Span(int from, int to)
        {
            for (int i = from; i <= to; i++) { redox[i] = 0.4; native[i] = 0.2; }   // gain 0.2 > 0.15, redox >= 0.35
            for (int i = from; i < from + 3; i++) { redox[i] = 0.9; native[i] = 0.2; }   // openings: 0.9 > 0.5 > 0.2, gain 0.7 > 0.3
        }
        Span(2, 21);
        Span(27, 46);
        Assert.That(DisorderPredictor.FindIupred3RedoxRegions(redox, native), Is.EqualTo(new[] { (2, 46) }));
        // 12 residues apart (>= 10) -> kept separate.
        for (int i = 0; i < 60; i++) { redox[i] = 0.2; native[i] = 0.2; }
        Span(0, 19);
        Span(31, 50);
        Assert.That(DisorderPredictor.FindIupred3RedoxRegions(redox, native), Is.EqualTo(new[] { (0, 19), (31, 50) }));
    }

    // ---- contracts ---------------------------------------------------------------------------------------------------------

    [Test]
    public void ShortMode_WithoutShortTables_ThrowsInvalidOperation()
    {
        var p = Params(withShort: false);
        Assert.Multiple(() =>
        {
            Assert.That(p.HasShortTables, Is.False);
            Assert.Throws<InvalidOperationException>(() => DisorderPredictor.PredictIupred2Short(AlphaSynuclein, p));
            Assert.Throws<InvalidOperationException>(() => DisorderPredictor.PredictIupred3(AlphaSynuclein, p, DisorderPredictor.Iupred3Mode.Short));
            Assert.That(DisorderPredictor.PredictIupred3(AlphaSynuclein, p, DisorderPredictor.Iupred3Mode.Long), Has.Length.EqualTo(140));
        });
    }

    [Test]
    public void Iupred3_MediumSmoothing_NeedsAtLeast19Residues_LikeScipy()
    {
        var p = Params();
        Assert.Throws<ArgumentException>(() => DisorderPredictor.PredictIupred3(new string('A', 18), p));
        Assert.That(DisorderPredictor.PredictIupred3(new string('A', 19), p), Has.Length.EqualTo(19));
        Assert.That(DisorderPredictor.PredictIupred3(new string('A', 18), p, smoothing: DisorderPredictor.Iupred3Smoothing.Strong), Has.Length.EqualTo(18));
    }

    [Test]
    public void IupredModes_CaseInsensitive_EmptyAndInvalidArguments()
    {
        var p = Params();
        Assert.Multiple(() =>
        {
            Assert.That(DisorderPredictor.PredictIupred2Short(AlphaSynuclein.ToLowerInvariant(), p),
                Is.EqualTo(DisorderPredictor.PredictIupred2Short(AlphaSynuclein, p)));
            Assert.That(DisorderPredictor.PredictIupred3(AlphaSynuclein.ToLowerInvariant(), p),
                Is.EqualTo(DisorderPredictor.PredictIupred3(AlphaSynuclein, p)));
            Assert.That(DisorderPredictor.PredictIupred2Short("", p), Is.Empty);
            Assert.That(DisorderPredictor.PredictIupred3(null!, p), Is.Empty);
            Assert.That(DisorderPredictor.PredictIupred3Redox("", p), Is.Empty);
            Assert.That(DisorderPredictor.PredictIupred2Glob("", p).Domains, Is.Empty);
            Assert.That(DisorderPredictor.PredictIupred3Glob("", p).Scores, Is.Empty);
            Assert.Throws<ArgumentNullException>(() => DisorderPredictor.PredictIupred2Short("MK", null!));
            Assert.Throws<ArgumentNullException>(() => DisorderPredictor.PredictIupred2Glob("MK", null!));
            Assert.Throws<ArgumentNullException>(() => DisorderPredictor.PredictIupred3("MK", null!));
            Assert.Throws<ArgumentOutOfRangeException>(() => DisorderPredictor.PredictIupred3(AlphaSynuclein, p, (DisorderPredictor.Iupred3Mode)9));
            Assert.Throws<ArgumentOutOfRangeException>(() => DisorderPredictor.PredictIupred3(AlphaSynuclein, p, smoothing: (DisorderPredictor.Iupred3Smoothing)9));
            Assert.Throws<ArgumentException>(() => DisorderPredictor.FindIupred3RedoxRegions(new double[3], new double[4]));
            Assert.Throws<ArgumentNullException>(() => DisorderPredictor.FindIupred3RedoxRegions(null!, new double[1]));
        });
    }

    [Test]
    public void Load_ShortReadersMustBeSuppliedTogether()
    {
        Assert.Throws<ArgumentException>(() => DisorderPredictor.Iupred2aParameters.Load(
            new StringReader(LongMatrixA()), new StringReader(LongHistogram()),
            new StringReader(AnchorMatrix()), new StringReader(InterfaceText()),
            new StringReader(ShortMatrix()), null));
    }

    [Test]
    public void LoadFromDirectory_LoadsShortTablesWhenPresent()
    {
        string root = Path.Combine(Path.GetTempPath(), "seqeron-iupred-" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(root);
        try
        {
            File.WriteAllText(Path.Combine(root, "iupred2_long_energy_matrix"), LongMatrixA());
            File.WriteAllText(Path.Combine(root, "long_histogram"), LongHistogram());
            File.WriteAllText(Path.Combine(root, "anchor2_energy_matrix"), AnchorMatrix());
            File.WriteAllText(Path.Combine(root, "anchor2_interface_comp"), InterfaceText());
            Assert.That(DisorderPredictor.Iupred2aParameters.LoadFromDirectory(root).HasShortTables, Is.False);

            File.WriteAllText(Path.Combine(root, "iupred2_short_energy_matrix"), ShortMatrix());
            File.WriteAllText(Path.Combine(root, "short_histogram"), ShortHistogram());
            var p = DisorderPredictor.Iupred2aParameters.LoadFromDirectory(root);
            Assert.That(p.HasShortTables, Is.True);
            AssertProfile(DisorderPredictor.PredictIupred2Short(AlphaSynuclein, p), "i2.short.asyn");
        }
        finally
        {
            Directory.Delete(root, recursive: true);
        }
    }
}
