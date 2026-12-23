using System.Globalization;
using System.Text;
using NUnit.Framework;
using Seqeron.Genomics.Analysis;
using Seqeron.Genomics.Tests.Helpers;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// IUPred2 short/glob, IUPred3, MoRFchibi 2.0, the MobiDB-lite consensus members and the consensus tool. Expected values are
/// those of the unmodified reference code locked by the library tests (DisorderPredictor_Iupred_Tests,
/// DisorderPredictor_MobiDbLite_Tests, DisorderPredictor_MoRFchibi_Tests): IUPred2A/IUPred3 python libraries on synthetic tables,
/// MobiDB-lite consensus.py, the iupred_string / sav_gol programs and MC2 lib.py on synthetic parameters.
/// </summary>
[TestFixture]
public class DisorderMobiDbLiteMcpTests
{
    private const string AA = "ACDEFGHIKLMNPQRSTVWY";
    private const string AlphaSynuclein =
        "MDVFMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLYVGSKTKEGVVHGVATVAEKTKEQVTNVGGAVVTGVTAVAQKTVEGAGSIAAATGFVKKDQLGKNEEGAPQEGILEDMPVDPDNEAYEMPSEEGYQDYEPEA";
    private const string RedoxSeq =
        "ECGDKGCRKCGESRRLRRNCKCDGQCCTCCGRECFMWVVFLLDCTACFDNQRCSQCCCGMFCCCLDHDCYEWHCKRKDCYDFTHCRCCFVSKMCCCLTGTFVQCRSTIRWMCMWSSMRCH";

    private string _iupred2 = string.Empty;
    private string _mc2 = string.Empty;
    private string _iupred1 = string.Empty;

    private static string R(double v) => v.ToString("R", CultureInfo.InvariantCulture);

    private static string Matrix(Func<int, int, double> f)
    {
        var sb = new StringBuilder();
        for (int i = 0; i < AA.Length; i++)
            for (int j = 0; j < AA.Length; j++)
                sb.Append(AA[i]).Append(' ').Append(AA[j]).Append(' ').Append(R(f(i, j))).Append('\n');
        return sb.ToString();
    }

    private static string Histogram(int bins, double origin, double step) =>
        "#  synthetic\n" + string.Concat(Enumerable.Range(0, bins).Select(r => $"{r} {R(origin + r * step)} 0.0 0.0 {R((bins - 1 - r) / (double)(bins - 1))}\n"));

    [OneTimeSetUp]
    public void WriteTables()
    {
        string root = Path.Combine(Path.GetTempPath(), "seqeron-mcp-mdb-" + Guid.NewGuid().ToString("N"));
        _iupred2 = Path.Combine(root, "iupred2a");
        _mc2 = Path.Combine(root, "mc2");
        _iupred1 = Path.Combine(root, "iupred1");
        Directory.CreateDirectory(_iupred2);
        Directory.CreateDirectory(_iupred1);

        // IUPred2A tables: identical to DisorderPredictor_Iupred_Tests (matrix A, short matrix, histograms)
        var composition = string.Concat(Enumerable.Range(0, AA.Length).Select(k => $"{k + 1}\t{AA[k]}\t{R((k + 3) / 250.0)}\n"));
        File.WriteAllText(Path.Combine(_iupred2, "iupred2_long_energy_matrix"), Matrix((i, j) => ((i * 7 + j * 13) % 41 - 20) / 9.0));
        File.WriteAllText(Path.Combine(_iupred2, "iupred2_short_energy_matrix"), Matrix((i, j) => ((i * 5 + j * 3) % 43 - 21) / 7.0));
        File.WriteAllText(Path.Combine(_iupred2, "anchor2_energy_matrix"), Matrix((i, j) => ((i * 11 + j * 5) % 37 - 18) / 1.0));
        File.WriteAllText(Path.Combine(_iupred2, "anchor2_interface_comp"), composition);
        File.WriteAllText(Path.Combine(_iupred2, "long_histogram"), Histogram(120, -0.6, 0.01));
        File.WriteAllText(Path.Combine(_iupred2, "short_histogram"), Histogram(108, -0.95, 0.05));

        Mc2SyntheticFiles.WriteDirectory(_mc2);

        // IUPred 1.0 files (any consistent synthetic set: the tool is checked against the library on the same files)
        const string order = "GAVLIFPSTCMWYNQDEKRH";
        foreach (var (name, mul) in new[] { ("ss", 7), ("ss_casp", 5) })
        {
            var sb = new StringBuilder();
            for (int i = 0; i < 20; i++)
                for (int j = 0; j < 20; j++)
                    sb.Append($"{i,5} {order[i]} {j,5} {order[j]}    ").Append(((i * mul + j * 11) % 29 - 14) / 6.0 > 0 ? " " : "").Append((((i * mul + j * 11) % 29 - 14) / 6.0).ToString("F8", CultureInfo.InvariantCulture)).Append(" \n");
            File.WriteAllText(Path.Combine(_iupred1, name), sb.ToString());
        }
        foreach (var name in new[] { "histo", "histo_casp" })
        {
            var sb = new StringBuilder("#  -0.8000    0.8000   160\n");
            for (int r = 0; r < 160; r++)
                sb.Append($"{r,5} {-0.8 + r * 0.01,9:F4} {0.0179,10:F4} {0.0,10:F4} {1 - r / 159.0,10:F4} \n");
            File.WriteAllText(Path.Combine(_iupred1, name), sb.ToString());
        }
    }

    [OneTimeTearDown]
    public void DeleteTables() => Directory.Delete(Path.GetDirectoryName(_iupred2)!, recursive: true);

    [Test]
    public void PredictIupred2Short_MatchesReference()
    {
        var scores = AnalysisTools.PredictIupred2Short(AlphaSynuclein, _iupred2).Scores;
        Assert.That(scores, Has.Length.EqualTo(140));
        Assert.That(scores[0], Is.EqualTo(0.9626168224299065).Within(1e-12));
        Assert.That(scores[139], Is.EqualTo(0.9532710280373832).Within(1e-12));
    }

    [Test]
    public void PredictIupred2Long_NewSmoothing_DelegatesToLibrary()
    {
        var parameters = DisorderPredictor.Iupred2aParameters.LoadFromDirectory(_iupred2);
        Assert.That(AnalysisTools.PredictIupred2Long(AlphaSynuclein, _iupred2, newSmoothing: true).Scores,
            Is.EqualTo(DisorderPredictor.PredictIupred2Long(AlphaSynuclein, parameters, newSmoothing: true)));
        Assert.That(AnalysisTools.PredictIupred2Long(AlphaSynuclein, _iupred2, newSmoothing: true).Scores,
            Is.Not.EqualTo(AnalysisTools.PredictIupred2Long(AlphaSynuclein, _iupred2).Scores));
    }

    [Test]
    public void PredictIupred2Glob_AndIupred3Glob_ReturnScoresAndDomains()
    {
        var parameters = DisorderPredictor.Iupred2aParameters.LoadFromDirectory(_iupred2);
        var tool = AnalysisTools.PredictIupred2Glob(AlphaSynuclein, _iupred2);
        var library = DisorderPredictor.PredictIupred2Glob(AlphaSynuclein, parameters);
        Assert.That(tool.Scores, Is.EqualTo(library.Scores));
        Assert.That(tool.Domains.Select(d => (d.Start, d.End)), Is.EqualTo(library.Domains.Select(d => (d.Start, d.End))));

        var tool3 = AnalysisTools.PredictIupred3Glob(AlphaSynuclein, "Strong", _iupred2);
        var library3 = DisorderPredictor.PredictIupred3Glob(AlphaSynuclein, parameters, DisorderPredictor.Iupred3Smoothing.Strong);
        Assert.That(tool3.Scores, Is.EqualTo(library3.Scores));
        Assert.That(tool3.Domains, Has.Length.EqualTo(library3.Domains.Count));
    }

    [Test]
    public void PredictIupred3_ModesAndSmoothing_MatchReference()
    {
        Assert.That(AnalysisTools.PredictIupred3(AlphaSynuclein, parametersDirectory: _iupred2).Scores[0],
            Is.EqualTo(0.38542269414526675).Within(1e-12));                                   // Long / Medium (defaults)
        Assert.That(AnalysisTools.PredictIupred3(AlphaSynuclein, "short", "strong", _iupred2).Scores[0],
            Is.EqualTo(0.9065420560747665).Within(1e-12));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictIupred3(AlphaSynuclein, "Medium", "Medium", _iupred2));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictIupred3(AlphaSynuclein, "Long", "Weak", _iupred2));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictIupred3(AlphaSynuclein, "42", "Medium", _iupred2));
    }

    [Test]
    public void PredictIupred3Redox_MatchesReferenceRegions()
    {
        var result = AnalysisTools.PredictIupred3Redox(RedoxSeq, _iupred2);
        Assert.That(result.Regions.Select(r => (r.Start, r.End)), Is.EqualTo(new[] { (0, 26), (56, 87) }));
        Assert.That(result.RedoxScores, Has.Length.EqualTo(RedoxSeq.Length));
        Assert.That(result.RedoxScores[0], Is.EqualTo(0.6863598778392151).Within(1e-12));
    }

    [Test]
    public void PredictMoRFchibi_MatchesMc2Reference()
    {
        var row = Encoding.UTF8.GetString(Mc2SyntheticFiles.ResourceBytes("mc2_synth_oracle.tsv"))
            .Split('\n').First(l => l.StartsWith("S10\t", StringComparison.Ordinal)).Split('\t');
        var expected = row[2].Split(',').Select(s => double.Parse(s, CultureInfo.InvariantCulture)).ToArray();
        var scores = AnalysisTools.PredictMoRFchibi(row[1], _mc2).Scores;
        Assert.That(scores, Has.Length.EqualTo(expected.Length));
        for (int i = 0; i < expected.Length; i++)
            Assert.That(scores[i], Is.EqualTo(expected[i]).Within(2e-6));
    }

    [Test]
    public void PredictGlobPlot_MatchesReference()
    {
        var scores = AnalysisTools.PredictGlobPlot(AlphaSynuclein).Scores;
        Assert.That(scores, Has.Length.EqualTo(140));
        Assert.That(scores[0], Is.EqualTo(0.1138148984198645).Within(5e-6));
        Assert.That(scores[1], Is.EqualTo(-0.19308741711759753).Within(5e-6));
        Assert.That(AnalysisTools.PredictGlobPlot("M").Scores, Is.Empty);
    }

    [Test]
    public void PredictIupred1_AndConsensusMembers_DelegateToLibrary()
    {
        var parameters = DisorderPredictor.Iupred1Parameters.LoadFromDirectory(_iupred1);
        Assert.That(AnalysisTools.PredictIupred1(AlphaSynuclein, false, _iupred1).Scores,
            Is.EqualTo(DisorderPredictor.PredictIupred1(AlphaSynuclein, parameters, false)));
        Assert.That(AnalysisTools.PredictIupred1(AlphaSynuclein, true, _iupred1).Scores,
            Is.EqualTo(DisorderPredictor.PredictIupred1(AlphaSynuclein, parameters, true)));
    }

    [Test]
    public void MissingLicensedFiles_AreReportedAsArgumentErrors()
    {
        string[] variables = { "SEQERON_MC2_DATA", "SEQERON_IUPRED1_DATA", "SEQERON_DISEMBL_DATA" };
        var previous = variables.Select(Environment.GetEnvironmentVariable).ToArray();
        try
        {
            foreach (var v in variables) Environment.SetEnvironmentVariable(v, null);
            var mc2 = Assert.Throws<ArgumentException>(() => AnalysisTools.PredictMoRFchibi("MKV"));
            Assert.That(mc2!.Message, Does.Contain("SEQERON_MC2_DATA"));
            Assert.Throws<ArgumentException>(() => AnalysisTools.PredictIupred1("MKV"));
            Assert.Throws<ArgumentException>(() => AnalysisTools.PredictDisEmbl("MKV"));
            Assert.Throws<ArgumentException>(() => AnalysisTools.PredictIupred1("MKV", false, Path.Combine(_iupred1, "absent")));
            Assert.Throws<ArgumentException>(() => AnalysisTools.PredictDisEmbl("MKV", _iupred1));
            Assert.Throws<ArgumentException>(() => AnalysisTools.PredictMoRFchibi("MKV", Path.Combine(_mc2, "absent")));

            Environment.SetEnvironmentVariable("SEQERON_MC2_DATA", _mc2);
            Assert.That(AnalysisTools.PredictMoRFchibi("MKV").Scores, Has.Length.EqualTo(3));
        }
        finally
        {
            for (int i = 0; i < variables.Length; i++) Environment.SetEnvironmentVariable(variables[i], previous[i]);
        }
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictMoRFchibi("", _mc2));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictGlobPlot(""));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictIupred2Short("", _iupred2));

        // tables without the short files: the library reports the missing short tables
        string noShort = Path.Combine(Path.GetDirectoryName(_iupred2)!, "iupred2a-noshort");
        Directory.CreateDirectory(noShort);
        foreach (var f in new[] { "iupred2_long_energy_matrix", "long_histogram", "anchor2_energy_matrix", "anchor2_interface_comp" })
            File.Copy(Path.Combine(_iupred2, f), Path.Combine(noShort, f), overwrite: true);
        Assert.Throws<InvalidOperationException>(() => AnalysisTools.PredictIupred2Short(AlphaSynuclein, noShort));
    }

    // ---- consensus tool --------------------------------------------------------------------------------------------------

    // MobiDB-lite consensus.py post-processing on the synthetic scores of DisorderPredictor_MobiDbLite_Tests (case "short"):
    // sequence below, scores (((i/9)*(3+p) + (i/3)*(5+2p) + 17p) % 101)/100 (minus 0.3 for GlobPlot, p = 5).
    private const string ConsensusSeq = "WQMTKNRCRFKTFWPFGNAWFPWAYCSFITYHSYQAHRWIYVVPYHSCSFVQFFPWCRCI";
    private const string ConsensusStates = "000000111111111111111111111111111111111000000111111111111111";

    private static double[] Synthetic(int p, int length) =>
        Enumerable.Range(0, length).Select(i => (((i / 9) * (3 + p) + (i / 3) * (5 + 2 * p) + p * 17) % 101) / 100.0 - (p == 5 ? 0.3 : 0.0)).ToArray();

    [Test]
    public void PredictMobiDbLiteConsensus_MatchesReference()
    {
        int n = ConsensusSeq.Length;
        var result = AnalysisTools.PredictMobiDbLiteConsensus(
            ConsensusSeq, espritzD: Synthetic(2, n), espritzN: Synthetic(3, n), espritzX: Synthetic(4, n),
            disemblHotLoops: Synthetic(0, n), disemblRem465: Synthetic(1, n), globplot: Synthetic(5, n),
            iupredLong: Synthetic(6, n), iupredShort: Synthetic(7, n), lowComplexityMask: new bool[n]);
        Assert.That(result.PredictorsUsed, Is.EqualTo(8));
        Assert.That(result.States, Is.EqualTo(ConsensusStates));
        Assert.That(result.Regions.Select(r => (r.Start, r.End)), Is.EqualTo(new[] { (6, 38) }));
        Assert.That(result.Subregions, Is.Empty);
    }

    [Test]
    public void PredictMobiDbLiteConsensus_RequiresAllEightUnlessForced()
    {
        int n = ConsensusSeq.Length;
        var ex = Assert.Throws<InvalidOperationException>(() => AnalysisTools.PredictMobiDbLiteConsensus(
            ConsensusSeq, espritzD: Synthetic(2, n), espritzN: Synthetic(3, n)));
        Assert.That(ex!.Message, Does.Contain("EspritzX"));

        var forced = AnalysisTools.PredictMobiDbLiteConsensus(
            ConsensusSeq, espritzD: Synthetic(2, n), espritzN: Synthetic(3, n), espritzX: Synthetic(4, n), force: true,
            lowComplexityMask: new bool[n]);
        Assert.That(forced.PredictorsUsed, Is.EqualTo(4)); // + GlobPlot (computed), ESpritz x3
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictMobiDbLiteConsensus("", force: true));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictMobiDbLiteConsensus(ConsensusSeq, force: true, release: "V5"));
    }

    [Test]
    public void DisorderFlavorSubregions_ReleaseSelectsMobiDbLiteRules()
    {
        // mdb_flavor_v3v4.tsv row 2: v3 reports nothing, v4 (main) reports 0-9 Polyampholyte
        const string seq = "RVDIYKWVQD";
        var mask = "0000001100".Select(c => c == '1').ToArray();
        var regions = new[] { new DisorderSpanItem(0, 9) };
        Assert.That(AnalysisTools.DisorderFlavorSubregions(seq, regions, mask, release: "V3").Subregions, Is.Empty);
        var v4 = AnalysisTools.DisorderFlavorSubregions(seq, regions, mask).Subregions;
        Assert.That(v4, Has.Length.EqualTo(1));
        Assert.That((v4[0].Start, v4[0].End, v4[0].Flavor), Is.EqualTo((0, 9, "Polyampholyte")));
        Assert.Throws<ArgumentException>(() => AnalysisTools.DisorderFlavorSubregions(seq, regions, mask, release: "V9"));
    }
}
