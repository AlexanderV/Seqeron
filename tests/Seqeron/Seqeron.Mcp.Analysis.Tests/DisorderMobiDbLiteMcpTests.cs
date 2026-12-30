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
    private const string AlphaSynuclein =
        "MDVFMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLYVGSKTKEGVVHGVATVAEKTKEQVTNVGGAVVTGVTAVAQKTVEGAGSIAAATGFVKKDQLGKNEEGAPQEGILEDMPVDPDNEAYEMPSEEGYQDYEPEA";
    private const string RedoxSeq =
        "ECGDKGCRKCGESRRLRRNCKCDGQCCTCCGRECFMWVVFLLDCTACFDNQRCSQCCCGMFCCCLDHDCYEWHCKRKDCYDFTHCRCCFVSKMCCCLTGTFVQCRSTIRWMCMWSSMRCH";

    private string _iupred2 = string.Empty;
    private string _mc2 = string.Empty;
    private string _iupred1 = string.Empty;

    private SyntheticDisorderTables? _tables;

    [OneTimeSetUp]
    public void WriteTables()
    {
        _tables = new SyntheticDisorderTables();
        _iupred2 = _tables.Iupred2a;
        _mc2 = _tables.Mc2;
        _iupred1 = _tables.Iupred1;
    }

    [OneTimeTearDown]
    public void DeleteTables() => _tables?.Dispose();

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
    public void PredictDisorderMetapredict_MatchesTorchReference_ForEveryGeneration()
    {
        // metapredict_synth_oracle.tsv: unmodified metapredict architectures.py (torch) on the synthetic networks; the tool clips to [0,1]
        var rows = Encoding.UTF8.GetString(Mc2SyntheticFiles.ResourceBytes("metapredict_synth_oracle.tsv"))
            .Split('\n').Where(l => l.Length > 0 && l[0] != '#').Select(l => l.Split('\t')).ToArray();
        Assert.That(rows, Has.Length.EqualTo(18));
        foreach (var row in rows)
        {
            var expected = row[3].Split(',').Select(s => Math.Clamp(double.Parse(s, CultureInfo.InvariantCulture), 0, 1)).ToArray();
            var result = AnalysisTools.PredictDisorderMetapredict(row[2], row[1].ToLowerInvariant(), _tables!.Metapredict);
            Assert.That(result.Scores, Has.Length.EqualTo(expected.Length), row[1] + row[0]);
            for (int i = 0; i < expected.Length; i++)
                Assert.That(result.Scores[i], Is.EqualTo(expected[i]).Within(1e-6), $"{row[1]}:{row[0]}[{i}]");
            Assert.That(result.DefaultThreshold, Is.EqualTo(row[1] == "V1" ? 0.42 : 0.5));
        }
    }

    [Test]
    public void PredictDisorderMetapredict_RawAndErrors()
    {
        var raw = AnalysisTools.PredictDisorderMetapredict("GSAK", "V1", _tables!.Metapredict, normalized: false).Scores;
        Assert.That(raw[0], Is.EqualTo(-0.0944311619).Within(1e-6));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictDisorderMetapredict("", "V1", _tables.Metapredict));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictDisorderMetapredict("MKV", "V9", _tables.Metapredict));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictDisorderMetapredict("MKV", "V3", Path.Combine(_tables.Metapredict, "absent")));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictDisorderMetapredict("MKX", "V3", _tables.Metapredict));
        string? previous = Environment.GetEnvironmentVariable("SEQERON_METAPREDICT_DATA");
        try
        {
            Environment.SetEnvironmentVariable("SEQERON_METAPREDICT_DATA", null);
            var e = Assert.Throws<ArgumentException>(() => AnalysisTools.PredictDisorderMetapredict("MKV"));
            Assert.That(e!.Message, Does.Contain("SEQERON_METAPREDICT_DATA"));
            Environment.SetEnvironmentVariable("SEQERON_METAPREDICT_DATA", _tables.Metapredict);
            Assert.That(AnalysisTools.PredictDisorderMetapredict("MKV").Scores, Has.Length.EqualTo(3));
        }
        finally { Environment.SetEnvironmentVariable("SEQERON_METAPREDICT_DATA", previous); }
    }

    private static string[][] OracleRows(string resource) => Encoding.UTF8.GetString(Mc2SyntheticFiles.ResourceBytes(resource))
        .Split('\n').Where(l => l.Length > 0 && l[0] != '#').Select(l => l.Split('\t')).ToArray();

    private static double[] Csv(string csv) => csv.Split(',').Select(v => double.Parse(v, CultureInfo.InvariantCulture)).ToArray();

    private static string Spans(DisorderSpanItem[] items) => items.Length == 0 ? "." : string.Join(";", items.Select(i => $"{i.Start}-{i.End}"));

    [Test]
    public void PredictDisorderDomains_Scores_MatchMetapredictGetDomains()
    {
        // metapredict_synth_domains_scores_oracle.tsv: unmodified domain_definition.get_domains (pure Python and Cython identical)
        var rows = OracleRows("metapredict_synth_domains_scores_oracle.tsv");
        Assert.That(rows, Has.Length.EqualTo(160));
        foreach (var r in rows)
        {
            var result = AnalysisTools.PredictDisorderDomains(scores: Csv(r[7]), disorderThreshold: double.Parse(r[2], CultureInfo.InvariantCulture),
                minimumIdrSize: int.Parse(r[3]), minimumFoldedDomain: int.Parse(r[4]), gapClosure: int.Parse(r[5]), overrideFoldedDomainMinSize: r[6] == "1");
            Assert.That(Spans(result.Disordered), Is.EqualTo(r[9]), r[0] + " IDRs");
            Assert.That(Spans(result.Folded), Is.EqualTo(r[10]), r[0] + " folded");
            Assert.That(result.SmoothedScores, Has.Length.EqualTo(int.Parse(r[1])));
        }
    }

    [Test]
    public void PredictDisorderDomains_Sequence_MatchesPredictDisorderDomains()
    {
        // metapredict_synth_domains_oracle.tsv: predict() flow (float32 forward, clip, np.round 4) + get_domains on the synthetic networks
        foreach (var r in OracleRows("metapredict_synth_domains_oracle.tsv"))
        {
            var result = AnalysisTools.PredictDisorderDomains(sequence: r[3], version: r[1], networkPath: _tables!.Metapredict,
                disorderThreshold: double.Parse(r[2], CultureInfo.InvariantCulture));
            Assert.That(Spans(result.Disordered), Is.EqualTo(r[5]), $"{r[0]}:{r[1]}:{r[2]} IDRs");
            Assert.That(Spans(result.Folded), Is.EqualTo(r[6]), $"{r[0]}:{r[1]}:{r[2]} folded");
            Assert.That(result.Threshold, Is.EqualTo(double.Parse(r[2], CultureInfo.InvariantCulture)));
        }
        // default threshold = the network's own (V1 0.42)
        string seq = OracleRows("metapredict_synth_domains_oracle.tsv").First(r => r[1] == "V1")[3];
        Assert.That(AnalysisTools.PredictDisorderDomains(sequence: seq, version: "V1", networkPath: _tables!.Metapredict).Threshold, Is.EqualTo(0.42));
    }

    [Test]
    public void PredictDisorderDomains_Errors()
    {
        double[] ok = Enumerable.Repeat(0.6, 40).ToArray();
        Assert.Catch<ArgumentException>(() => AnalysisTools.PredictDisorderDomains());
        Assert.Catch<ArgumentException>(() => AnalysisTools.PredictDisorderDomains(sequence: "MKV", scores: ok, networkPath: _tables!.Metapredict));
        Assert.Catch<ArgumentException>(() => AnalysisTools.PredictDisorderDomains(scores: []));
        Assert.Catch<ArgumentException>(() => AnalysisTools.PredictDisorderDomains(scores: ok, disorderThreshold: double.NaN));
        Assert.Catch<ArgumentException>(() => AnalysisTools.PredictDisorderDomains(scores: ok, minimumIdrSize: -1));
        Assert.Catch<ArgumentException>(() => AnalysisTools.PredictDisorderDomains(sequence: "MKV", version: "V9", networkPath: _tables!.Metapredict));
        Assert.Catch<ArgumentException>(() => AnalysisTools.PredictDisorderDomains(sequence: "MKV", networkPath: Path.Combine(_tables!.Metapredict, "absent")));
        Assert.Catch<ArgumentException>(() => AnalysisTools.PredictDisorderDomains(sequence: "MKX", networkPath: _tables!.Metapredict));
        Assert.Catch<ArgumentException>(() => AnalysisTools.PredictDisorderDomains(sequence: "MKV", networkPath: _tables!.Metapredict, overrideFoldedDomainMinSize: true));
    }

    [Test]
    public void PredictPlddt_MatchesPredictPlddt_InEveryMode()
    {
        // metapredict_synth_plddt_oracle.tsv: unmodified predict_pLDDT on the synthetic pLDDT networks (70 rows: 2 generations x 5 sequences x 7 modes)
        var rows = OracleRows("metapredict_synth_plddt_oracle.tsv");
        Assert.That(rows, Has.Length.EqualTo(70));
        foreach (var r in rows)
        {
            var p = r[2] switch
            {
                "default" => AnalysisTools.PredictPlddt(r[3], r[1], _tables!.Metapredict, roundValues: true),
                "decimals" => AnalysisTools.PredictPlddt(r[3], r[1], _tables!.Metapredict, returnDecimals: true, roundValues: true),
                "disorder" => AnalysisTools.PredictPlddt(r[3], r[1], _tables!.Metapredict, asDisorderScore: true, roundValues: true),
                "disorder_custom" => AnalysisTools.PredictPlddt(r[3], r[1], _tables!.Metapredict, asDisorderScore: true, plddtBase: 0.2, plddtTop: 0.9, roundValues: true),
                "unnormalized" => AnalysisTools.PredictPlddt(r[3], r[1], _tables!.Metapredict, normalized: false, roundValues: true),
                "unrounded" => AnalysisTools.PredictPlddt(r[3], r[1], _tables!.Metapredict),
                _ => AnalysisTools.PredictPlddt(r[3], r[1], _tables!.Metapredict, normalized: false),
            };
            var expected = Csv(r[4]);
            Assert.That(p.Scores, Has.Length.EqualTo(expected.Length), r[0]);
            for (int i = 0; i < expected.Length; i++)
                Assert.That(p.Scores[i], Is.EqualTo(expected[i]).Within(2e-4), $"{r[1]}:{r[2]}:{r[0]}[{i}]");
            Assert.That(p.Scale, Is.EqualTo(r[2].StartsWith("disorder", StringComparison.Ordinal) ? "disorder score 0-1" : r[2] == "decimals" ? "pLDDT fraction 0-1" : "pLDDT 0-100"));
        }
    }

    [Test]
    public void PredictPlddt_Errors_AndServerVariable()
    {
        Assert.Catch<ArgumentException>(() => AnalysisTools.PredictPlddt("", "V2", _tables!.Metapredict));
        Assert.Catch<ArgumentException>(() => AnalysisTools.PredictPlddt("MKV", "V3", _tables!.Metapredict));
        Assert.Catch<ArgumentException>(() => AnalysisTools.PredictPlddt("MKV", "V2", Path.Combine(_tables!.Metapredict, "absent")));
        Assert.Catch<ArgumentException>(() => AnalysisTools.PredictPlddt("MKX", "V2", _tables!.Metapredict));
        Assert.Catch<ArgumentException>(() => AnalysisTools.PredictPlddt("MKV", "V2", _tables!.Metapredict, asDisorderScore: true, plddtBase: 0.9, plddtTop: 0.3));
        string? previous = Environment.GetEnvironmentVariable("SEQERON_METAPREDICT_DATA");
        try
        {
            Environment.SetEnvironmentVariable("SEQERON_METAPREDICT_DATA", _tables!.Metapredict);
            Assert.That(AnalysisTools.PredictPlddt("MKV").Scores, Has.Length.EqualTo(3));
        }
        finally { Environment.SetEnvironmentVariable("SEQERON_METAPREDICT_DATA", previous); }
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
    public void PredictMobiDbLiteConsensus_EspritzDirectory_ComputesTheThreeEspritzTracks()
    {
        // ESpritz layout of MobiDB-lite bin/ESpritz built from the synthetic networks; scores locked to the BRNN 3.01 driver.
        string src = Path.Combine(AppContext.BaseDirectory, "TestData", "Disorder", "espritz");
        string root = Path.Combine(Path.GetTempPath(), "seqeron-espritz-mcp-" + Guid.NewGuid().ToString("N"));
        try
        {
            Directory.CreateDirectory(Path.Combine(root, "model_definition"));
            File.Copy(Path.Combine(src, "synA.model"), Path.Combine(root, "a.model"));
            File.Copy(Path.Combine(src, "synB.model"), Path.Combine(root, "b.model"));
            File.Copy(Path.Combine(src, "atchley.txt"), Path.Combine(root, "atchley"));
            foreach (var f in new[] { "D", "N", "X" })
                File.WriteAllText(Path.Combine(root, "model_definition", "ensemble" + f), "2\n./a.model\n./b.model\n");

            string seq = string.Concat(Enumerable.Repeat("GSGSPPQQEEKKSSGGPPSSQQEEGSGSKKPPSSEEQQGGSPSP", 2));
            var oracle = File.ReadLines(Path.Combine(src, "espritz_driver_oracle.tsv"))
                .Where(l => l.StartsWith("synthetic\tdisorderedMix\t")).Select(l => l.Split('\t'))
                .OrderBy(r => int.Parse(r[2])).Select(r => double.Parse(r[4], System.Globalization.CultureInfo.InvariantCulture)).ToArray();
            Assert.That(oracle, Has.Length.EqualTo(seq.Length));
            var glob = DisorderPredictor.PredictGlobPlot(seq);

            var result = AnalysisTools.PredictMobiDbLiteConsensus(seq, espritzDirectory: root, force: true, lowComplexityMask: new bool[seq.Length]);
            Assert.That(result.PredictorsUsed, Is.EqualTo(4)); // GlobPlot + three ESpritz flavours
            for (int i = 0; i < seq.Length; i++)
            {
                double votes = (oracle[i] > 0.5072 ? 1 : 0) + (oracle[i] > 0.3089 ? 1 : 0) + (oracle[i] > 0.1434 ? 1 : 0) + (glob![i] > 0 ? 1 : 0);
                Assert.That(result.Agreement[i], Is.EqualTo(votes / 4.0).Within(1e-12), $"residue {i}");
            }

            // a supplied vector replaces the computed one: all-zero ESpritz-D/-N/-X leave only GlobPlot
            var zeros = new double[seq.Length];
            var overridden = AnalysisTools.PredictMobiDbLiteConsensus(seq, espritzD: zeros, espritzN: zeros, espritzX: zeros,
                espritzDirectory: root, force: true, lowComplexityMask: new bool[seq.Length]);
            Assert.That(overridden.PredictorsUsed, Is.EqualTo(4));
            Assert.That(overridden.Agreement.Max(), Is.LessThanOrEqualTo(0.25 + 1e-12));

            var ex = Assert.Throws<ArgumentException>(() => AnalysisTools.PredictMobiDbLiteConsensus(
                seq, espritzDirectory: Path.Combine(root, "missing"), force: true));
            Assert.That(ex!.ParamName, Is.EqualTo("espritzDirectory"));
        }
        finally
        {
            Directory.Delete(root, true);
        }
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

    // Audit R4-A4.3: a NaN / infinite agreement threshold is an error.
    [TestCase(double.NaN)]
    [TestCase(double.PositiveInfinity)]
    [TestCase(double.NegativeInfinity)]
    public void PredictMobiDbLiteConsensus_NonFiniteThreshold_Throws(double threshold)
    {
        int n = ConsensusSeq.Length;
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.PredictMobiDbLiteConsensus(
            ConsensusSeq, globplot: Synthetic(5, n), force: true, threshold: threshold, lowComplexityMask: new bool[n]));
    }
}
