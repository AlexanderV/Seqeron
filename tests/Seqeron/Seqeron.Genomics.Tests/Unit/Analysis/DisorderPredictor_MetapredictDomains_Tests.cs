// DISORDER-PRED-001 — metapredict predict_disorder_domains and predict_pLDDT (audit R4-A7)
// Evidence: docs/Evidence/DISORDER-PRED-001-Evidence.md (section metapredict); TestSpec: tests/TestSpecs/DISORDER-PRED-001.md
// Source: idptools/metapredict 3.1.1 (MIT) backend/domain_definition.py (get_domains; its Cython twin gives identical results), backend/predictor.py
// (predict, predict_pLDDT), backend/ppLDDT/networks.
//
// Locked values: tools/review/oracles/B15/metapredict/gen_domains_oracle.py (160 score-profile cases = 20 profiles x 8 parameter sets, each run through
// the unmodified pure-Python AND Cython get_domains; plus synthetic networks x the 5 records of the sdist data/test_data.fasta through the unmodified
// predict() flow) and gen_plddt_oracle.py (unmodified predict_pLDDT on SYNTHETIC seeded pLDDT networks, 7 output modes). The real networks are third-party
// weights; their parity (5 real proteins x V1-V3, domains; 5 sequences x 7 modes, pLDDT) was run locally and is recorded in the Evidence.

using System.Globalization;
using Seqeron.Genomics.Analysis;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class DisorderPredictor_MetapredictDomains_Tests
{
    private static byte[] Resource(string name)
    {
        var asm = typeof(DisorderPredictor_MetapredictDomains_Tests).Assembly;
        string resource = asm.GetManifestResourceNames().Single(n => n.EndsWith(name, StringComparison.Ordinal));
        using var s = asm.GetManifestResourceStream(resource)!;
        using var ms = new MemoryStream();
        s.CopyTo(ms);
        return ms.ToArray();
    }

    private static IEnumerable<string[]> Rows(string name)
    {
        using var s = new StreamReader(new MemoryStream(Resource(name)));
        for (string? line = s.ReadLine(); line != null; line = s.ReadLine())
            if (line.Length > 0 && line[0] != '#') yield return line.Split('\t');
    }

    private static double[] Doubles(string csv) => csv.Split(',').Select(v => double.Parse(v, CultureInfo.InvariantCulture)).ToArray();

    private static (int, int)[] Intervals(string text) =>
        text == "." ? [] : text.Split(';').Select(p => p.Split('-')).Select(p => (int.Parse(p[0]), int.Parse(p[1]))).ToArray();

    private static (int, int)[] Of(IEnumerable<DisorderPredictor.DomainInterval> d) => d.Select(x => (x.Start, x.End)).ToArray();

    // ---------------------------------------------------------------- domain decomposition of a score profile

    private static IEnumerable<string> ScoreCases() => Rows("metapredict_synth_domains_scores_oracle.tsv").Select(r => r[0]);

    [TestCaseSource(nameof(ScoreCases))]
    public void ScoreProfile_MatchesMetapredictGetDomains(string name)
    {
        var r = Rows("metapredict_synth_domains_scores_oracle.tsv").First(x => x[0] == name);
        var scores = Doubles(r[7]);
        var result = DisorderPredictor.PredictDisorderDomains(scores, double.Parse(r[2], CultureInfo.InvariantCulture), int.Parse(r[3]), int.Parse(r[4]),
            int.Parse(r[5]), r[6] == "1");
        var smoothed = Doubles(r[8]);
        Assert.That(result.SmoothedScores, Has.Length.EqualTo(smoothed.Length));
        for (int i = 0; i < smoothed.Length; i++)
            Assert.That(result.SmoothedScores[i], Is.EqualTo(smoothed[i]).Within(1e-12), $"{name} smoothed[{i}]");
        Assert.That(Of(result.Disordered), Is.EqualTo(Intervals(r[9])), name + " IDRs");
        Assert.That(Of(result.Folded), Is.EqualTo(Intervals(r[10])), name + " folded");
        Assert.That(result.Scores, Is.EqualTo(scores));
    }

    [Test]
    public void ScoreOracle_ExercisesEveryBranch()
    {
        var rows = Rows("metapredict_synth_domains_scores_oracle.tsv").ToArray();
        Assert.That(rows, Has.Length.EqualTo(160));
        Assert.That(rows.Count(r => r[9] == "."), Is.GreaterThan(5), "no-IDR outcomes");
        Assert.That(rows.Count(r => r[10] == "."), Is.GreaterThan(5), "no-folded outcomes");
        Assert.That(rows.Count(r => r[9].Contains(';')), Is.GreaterThan(20), "multi-IDR outcomes");
        Assert.That(rows.Count(r => int.Parse(r[1]) < 31), Is.GreaterThan(30), "short-input branch (n < 3 * gap + 1)");
        Assert.That(rows.Count(r => r[6] == "1"), Is.GreaterThan(15), "override_folded_domain_minsize");
    }

    [Test]
    public void DomainsAreComplementary_AndCoverTheSequence()
    {
        foreach (var r in Rows("metapredict_synth_domains_scores_oracle.tsv"))
        {
            var all = Intervals(r[9]).Concat(Intervals(r[10])).OrderBy(x => x.Item1).ToArray();
            int pos = 0;
            foreach (var (s, e) in all) { Assert.That(s, Is.EqualTo(pos), r[0]); pos = e; }
            Assert.That(pos, Is.EqualTo(int.Parse(r[1])), r[0]);
        }
    }

    [Test]
    public void ShortProfile_IsOneDomain_ByFractionOfDisorderedResidues()
    {
        // n < 3 * gapClosure + 1: mean of the binarised smoothed profile >= threshold -> single IDR, else single folded domain
        var idr = DisorderPredictor.PredictDisorderDomains(Enumerable.Repeat(0.9, 20).ToArray());
        Assert.That(Of(idr.Disordered), Is.EqualTo(new[] { (0, 20) }));
        Assert.That(idr.Folded, Is.Empty);
        var folded = DisorderPredictor.PredictDisorderDomains(Enumerable.Repeat(0.1, 20).ToArray());
        Assert.That(Of(folded.Folded), Is.EqualTo(new[] { (0, 20) }));
        Assert.That(folded.Disordered, Is.Empty);
    }

    [Test]
    public void SingleResidue_IsHandled()
    {
        var r = DisorderPredictor.PredictDisorderDomains([0.7]);
        Assert.That(Of(r.Disordered), Is.EqualTo(new[] { (0, 1) }));
        Assert.That(r.SmoothedScores, Is.EqualTo(new[] { 0.7 }));
    }

    [Test]
    public void Smoothed_IsClippedToUnitInterval()
    {
        // a step edge makes the cubic fit overshoot; the reference clips to [0, 1]
        var step = Enumerable.Repeat(0.0, 40).Concat(Enumerable.Repeat(1.0, 40)).ToArray();
        var s = DisorderPredictor.PredictDisorderDomains(step).SmoothedScores;
        Assert.That(s.Min(), Is.EqualTo(0.0));
        Assert.That(s.Max(), Is.EqualTo(1.0));
    }

    [Test]
    public void InvalidArguments_Throw()
    {
        double[] ok = Enumerable.Repeat(0.5, 40).ToArray();
        Assert.That(() => DisorderPredictor.PredictDisorderDomains(null!), NUnit.Framework.Throws.TypeOf<ArgumentNullException>());
        Assert.That(() => DisorderPredictor.PredictDisorderDomains([]), NUnit.Framework.Throws.InstanceOf<ArgumentException>());
        Assert.That(() => DisorderPredictor.PredictDisorderDomains([0.5, double.NaN]), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => DisorderPredictor.PredictDisorderDomains([0.5, double.PositiveInfinity]), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
        foreach (double t in new[] { double.NaN, -0.1, 1.1, double.PositiveInfinity })
            Assert.That(() => DisorderPredictor.PredictDisorderDomains(ok, t), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(), t.ToString(CultureInfo.InvariantCulture));
        Assert.That(() => DisorderPredictor.PredictDisorderDomains(ok, 0.5, -1), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => DisorderPredictor.PredictDisorderDomains(ok, 0.5, 12, -1), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => DisorderPredictor.PredictDisorderDomains(ok, 0.5, 12, 50, -1), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
    }

    // ---------------------------------------------------------------- network flow: predict() rounding + get_domains

    private static DisorderPredictor.MetapredictNetwork Disorder(string version) => DisorderPredictor.MetapredictNetwork.Load(
        new MemoryStream(Resource($"metapredict_synth_{version.ToLowerInvariant()}." + (version == "V3" ? "ckpt" : "pt"))), Enum.Parse<DisorderPredictor.MetapredictVersion>(version));

    private static readonly Dictionary<string, DisorderPredictor.MetapredictNetwork> Nets = new[] { "V1", "V2", "V3" }.ToDictionary(v => v, Disorder);

    private static IEnumerable<string> NetworkCases() => Rows("metapredict_synth_domains_oracle.tsv").Select(r => $"{r[0]}:{r[1]}:{r[2]}");

    [TestCaseSource(nameof(NetworkCases))]
    public void Network_DomainsMatchPredictDisorderDomains(string key)
    {
        var r = Rows("metapredict_synth_domains_oracle.tsv").First(x => $"{x[0]}:{x[1]}:{x[2]}" == key);
        double threshold = double.Parse(r[2], CultureInfo.InvariantCulture);
        var result = DisorderPredictor.PredictMetapredictDomains(r[3], Nets[r[1]], threshold);
        var rounded = Doubles(r[4]);
        Assert.That(result.Scores, Has.Length.EqualTo(rounded.Length));
        for (int i = 0; i < rounded.Length; i++)
            Assert.That(result.Scores[i], Is.EqualTo(rounded[i]).Within(1.01e-4), $"{key} score[{i}]");   // 4-decimal grid: a float32 tie may flip one step
        Assert.That(Of(result.Disordered), Is.EqualTo(Intervals(r[5])), key + " IDRs");
        Assert.That(Of(result.Folded), Is.EqualTo(Intervals(r[6])), key + " folded");
    }

    [Test]
    public void Network_ScoresAreMostlyExactOnTheFourDecimalGrid()
    {
        int exact = 0, total = 0;
        foreach (var r in Rows("metapredict_synth_domains_oracle.tsv").Where(x => x[2] != "0.25"))
        {
            var expected = Doubles(r[4]);
            var actual = DisorderPredictor.PredictMetapredictDomains(r[3], Nets[r[1]], double.Parse(r[2], CultureInfo.InvariantCulture)).Scores;
            for (int i = 0; i < expected.Length; i++, total++)
                if (Math.Abs(actual[i] - expected[i]) < 1e-9) exact++;
        }
        Assert.That((double)exact / total, Is.GreaterThan(0.999));
    }

    [Test]
    public void Network_OracleExercisesIdrsAndFolded()
    {
        var rows = Rows("metapredict_synth_domains_oracle.tsv").ToArray();
        Assert.That(rows.Select(r => r[0]).Distinct().Count(), Is.EqualTo(5), "records of the FASTA (all five of the sdist data/test_data.fasta)");
        Assert.That(rows.Count(r => r[5] != "." && r[6] != "."), Is.GreaterThan(3), "mixed IDR + folded");
    }

    [Test]
    public void Network_DefaultThresholdIsTheNetworksOwn()
    {
        string seq = Rows("metapredict_synth_domains_oracle.tsv").First(r => r[1] == "V1").ElementAt(3);
        var byDefault = DisorderPredictor.PredictMetapredictDomains(seq, Nets["V1"]);
        var explicitly = DisorderPredictor.PredictMetapredictDomains(seq, Nets["V1"], 0.42);
        Assert.That(Of(byDefault.Disordered), Is.EqualTo(Of(explicitly.Disordered)));
        Assert.That(Of(byDefault.Folded), Is.EqualTo(Of(explicitly.Folded)));
    }

    [Test]
    public void Network_RejectsPlddtNetwork_AndBadSequence()
    {
        var plddt = DisorderPredictor.MetapredictNetwork.Load(new MemoryStream(Resource("metapredict_synth_plddt_v1.pt")), DisorderPredictor.PlddtVersion.V1);
        Assert.That(() => DisorderPredictor.PredictMetapredictDomains("MKVLA", plddt), NUnit.Framework.Throws.TypeOf<ArgumentException>());
        Assert.That(() => DisorderPredictor.PredictMetapredictDomains("MKXLA", Nets["V2"]), NUnit.Framework.Throws.TypeOf<ArgumentException>());
        Assert.That(() => DisorderPredictor.PredictMetapredictDomains("", Nets["V2"]), NUnit.Framework.Throws.TypeOf<ArgumentException>());
    }

    // ---------------------------------------------------------------- pLDDT regressors

    private static DisorderPredictor.MetapredictNetwork Plddt(string v) => DisorderPredictor.MetapredictNetwork.Load(
        new MemoryStream(Resource(v == "V1" ? "metapredict_synth_plddt_v1.pt" : "metapredict_synth_plddt_v2.ckpt")),
        Enum.Parse<DisorderPredictor.PlddtVersion>(v));

    private static readonly Dictionary<string, DisorderPredictor.MetapredictNetwork> PlddtNets = new[] { "V1", "V2" }.ToDictionary(v => v, Plddt);

    private static IEnumerable<string> PlddtCases() => Rows("metapredict_synth_plddt_oracle.tsv").Select(r => $"{r[1]}:{r[2]}:{r[0]}");

    private static double[] Run(string[] row)
    {
        var net = PlddtNets[row[1]];
        string seq = row[3];
        return row[2] switch
        {
            "default" => DisorderPredictor.PredictPlddt(seq, net, roundValues: true),
            "decimals" => DisorderPredictor.PredictPlddt(seq, net, returnDecimals: true, roundValues: true),
            "disorder" => DisorderPredictor.PredictPlddt(seq, net, asDisorderScore: true, roundValues: true),
            "disorder_custom" => DisorderPredictor.PredictPlddt(seq, net, asDisorderScore: true, plddtBase: 0.2, plddtTop: 0.9, roundValues: true),
            "unnormalized" => DisorderPredictor.PredictPlddt(seq, net, normalized: false, roundValues: true),
            "unrounded" => DisorderPredictor.PredictPlddt(seq, net),
            "unnormalized_unrounded" => DisorderPredictor.PredictPlddt(seq, net, normalized: false),
            _ => throw new InvalidOperationException(row[2]),
        };
    }

    [TestCaseSource(nameof(PlddtCases))]
    public void Plddt_MatchesPredictPlddt(string key)
    {
        var row = Rows("metapredict_synth_plddt_oracle.tsv").First(r => $"{r[1]}:{r[2]}:{r[0]}" == key);
        var expected = Doubles(row[4]);
        var actual = Run(row);
        Assert.That(actual, Has.Length.EqualTo(expected.Length));
        bool rounded = !row[2].Contains("unrounded");
        bool scale100 = row[2] is "default" or "unnormalized" or "unrounded" or "unnormalized_unrounded";
        double tol = rounded ? (scale100 ? 3e-4 : 1.1e-4) : (scale100 ? 2e-4 : 2e-6);   // float32 error x multiplier 100 on the pLDDT scale; a value within that error of a rounding tie flips one 4-decimal step (1e-4)
        for (int i = 0; i < expected.Length; i++)
            Assert.That(actual[i], Is.EqualTo(expected[i]).Within(tol + 1e-6 * Math.Abs(expected[i])), $"{key}[{i}]");   // unclipped values reach 600: float32 relative error 1e-6
    }

    [Test]
    public void PlddtOracle_ExercisesBothClipsAndBothGenerations()
    {
        var rows = Rows("metapredict_synth_plddt_oracle.tsv").ToArray();
        Assert.That(rows, Has.Length.EqualTo(70));
        var un = rows.Where(r => r[2] == "unnormalized_unrounded").SelectMany(r => Doubles(r[4])).ToArray();
        Assert.That(un.Min(), Is.LessThan(0));
        Assert.That(un.Max(), Is.GreaterThan(100));
        var d = rows.Where(r => r[2] == "disorder").SelectMany(r => Doubles(r[4])).ToArray();
        Assert.That(d.Min(), Is.EqualTo(0));
        Assert.That(d.Max(), Is.EqualTo(1));
    }

    [Test]
    public void Plddt_GenerationMultipliers()
    {
        // V1 raw is on the 0-100 scale, V2 raw is 0-1; return_decimals divides V1 by 100 and keeps V2
        var v1 = PlddtNets["V1"]; var v2 = PlddtNets["V2"];
        const string s = "MKVLAAGIVGLLASC";
        var v1Pl = DisorderPredictor.PredictPlddt(s, v1, normalized: false);
        var v1Dec = DisorderPredictor.PredictPlddt(s, v1, returnDecimals: true, normalized: false);
        var v2Pl = DisorderPredictor.PredictPlddt(s, v2, normalized: false);
        var v2Dec = DisorderPredictor.PredictPlddt(s, v2, returnDecimals: true, normalized: false);
        for (int i = 0; i < s.Length; i++)
        {
            Assert.That(v1Dec[i] * 100, Is.EqualTo(v1Pl[i]).Within(1e-9));
            Assert.That(v2Dec[i] * 100, Is.EqualTo(v2Pl[i]).Within(1e-9));
        }
    }

    [Test]
    public void Plddt_DisorderScoreIsInverseOfRescaledPlddt()
    {
        var net = PlddtNets["V2"];
        const string s = "MKVLAAGIVGLLASC";
        var raw = DisorderPredictor.PredictPlddt(s, net, returnDecimals: true, normalized: false);
        var dis = DisorderPredictor.PredictPlddt(s, net, asDisorderScore: true, normalized: false);
        for (int i = 0; i < s.Length; i++) Assert.That(dis[i], Is.EqualTo(1 - (raw[i] - 0.35) / 0.6).Within(1e-12));
    }

    [Test]
    public void Plddt_Rounding_IsFourDecimalsInSingle()
    {
        var net = PlddtNets["V2"];
        var rounded = DisorderPredictor.PredictPlddt("MKVLAAGIVGLLASC", net, roundValues: true);
        foreach (double v in rounded)
        {
            Assert.That((double)(float)v, Is.EqualTo(v), "a float32 value");
            Assert.That(MathF.Round((float)v * 10000f, MidpointRounding.ToEven) / 10000f, Is.EqualTo((float)v), "on the 4-decimal float32 grid");
        }
    }

    [Test]
    public void Plddt_Validation()
    {
        var net = PlddtNets["V2"];
        Assert.That(() => DisorderPredictor.PredictPlddt("", net), NUnit.Framework.Throws.InstanceOf<ArgumentException>());
        Assert.That(() => DisorderPredictor.PredictPlddt("MKX", net), NUnit.Framework.Throws.TypeOf<ArgumentException>().With.Message.Contains("Invalid amino acid"));
        Assert.That(() => DisorderPredictor.PredictPlddt("MKV", null!), NUnit.Framework.Throws.TypeOf<ArgumentNullException>());
        Assert.That(() => DisorderPredictor.PredictPlddt("MKV", Nets["V2"]), NUnit.Framework.Throws.TypeOf<ArgumentException>());           // a disorder network
        Assert.That(() => DisorderPredictor.PredictPlddt("MKV", net, asDisorderScore: true, plddtBase: 0.9, plddtTop: 0.3), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => DisorderPredictor.PredictPlddt("MKV", net, plddtBase: double.NaN), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
        Assert.That(() => DisorderPredictor.PredictMetapredict("MKV", net), NUnit.Framework.Throws.TypeOf<ArgumentException>());              // and the reverse
        Assert.That(() => _ = net.DefaultThreshold, NUnit.Framework.Throws.TypeOf<InvalidOperationException>());
    }

    [Test]
    public void PlddtNetworks_ReadTheirArchitectureFromTheFile_AndRejectTheWrongKind()
    {
        Assert.That((PlddtNets["V1"].HiddenSize, PlddtNets["V1"].LayerCount, PlddtNets["V1"].PlddtGeneration), Is.EqualTo((6, 2, (DisorderPredictor.PlddtVersion?)DisorderPredictor.PlddtVersion.V1)));
        Assert.That((PlddtNets["V2"].HiddenSize, PlddtNets["V2"].LayerCount, PlddtNets["V2"].PlddtGeneration), Is.EqualTo((9, 1, (DisorderPredictor.PlddtVersion?)DisorderPredictor.PlddtVersion.V2)));
        Assert.That(Nets["V2"].PlddtGeneration, Is.Null);
        Assert.That(() => DisorderPredictor.MetapredictNetwork.Load(new MemoryStream(Resource("metapredict_synth_plddt_v2.ckpt")), DisorderPredictor.PlddtVersion.V1), NUnit.Framework.Throws.TypeOf<FormatException>());
        Assert.That(() => DisorderPredictor.MetapredictNetwork.Load(new MemoryStream(Resource("metapredict_synth_plddt_v1.pt")), DisorderPredictor.PlddtVersion.V2), NUnit.Framework.Throws.TypeOf<FormatException>());
    }

    [Test]
    public void PlddtDefaultFileNames_MatchMetapredictNetworkParameters()
    {
        Assert.That(DisorderPredictor.MetapredictNetwork.DefaultFileName(DisorderPredictor.PlddtVersion.V1), Is.EqualTo("alpha_fold_networkV7_hs100_nL2_200e_all_prot.pt"));
        Assert.That(DisorderPredictor.MetapredictNetwork.DefaultFileName(DisorderPredictor.PlddtVersion.V2), Is.EqualTo("epoch019_val_loss1477.45.ckpt"));
    }

    [Test]
    public void PlddtLoadFromPath_ResolvesTheInstallLayout()
    {
        string dir = Path.Combine(Path.GetTempPath(), "pl_" + Guid.NewGuid().ToString("N"));
        string nets = Path.Combine(dir, "metapredict", "backend", "ppLDDT", "networks");
        Directory.CreateDirectory(nets);
        try
        {
            File.WriteAllBytes(Path.Combine(nets, DisorderPredictor.MetapredictNetwork.DefaultFileName(DisorderPredictor.PlddtVersion.V2)), Resource("metapredict_synth_plddt_v2.ckpt"));
            Assert.That(DisorderPredictor.MetapredictNetwork.LoadFromPath(dir, DisorderPredictor.PlddtVersion.V2).HiddenSize, Is.EqualTo(9));
            Assert.That(() => DisorderPredictor.MetapredictNetwork.LoadFromPath(dir, DisorderPredictor.PlddtVersion.V1), NUnit.Framework.Throws.TypeOf<FileNotFoundException>());
        }
        finally { Directory.Delete(dir, true); }
    }
}
