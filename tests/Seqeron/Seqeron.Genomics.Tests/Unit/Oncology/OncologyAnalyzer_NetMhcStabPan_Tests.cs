// NEO-STABILITY-001 - NetMHCstabpan adapter: command line, output parser, injected-runner adapter, architecture guard
// Evidence: docs/Evidence/NEO-STABILITY-001-Evidence.md
// TestSpec: tests/TestSpecs/NEO-STABILITY-001.md
// Source: openvax/mhctools 4.38.1 parse_netmhcstabpan and NetMHCstabpan wrapper (Apache-2.0), pVACtools netmhc_stab.py (BSD-3-Clause-Clear),
//         Rasmussen M et al. (2016) J Immunol 197:1517. https://doi.org/10.4049/jimmunol.1600582
// Research-grade, alpha, not for clinical or diagnostic use. The netMHCstabpan executable and licence are the caller's (DTU academic licence);
//         tests use stdout fixtures only (oracle TestData/NetMHCstabpan/netmhcstabpan_output_parse.jsonl.gz = reference-parser records).

using System.Reflection;
using System.Text.Json;
using Seqeron.Genomics.Oncology;
using Seqeron.Genomics.Tests.Helpers;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_NetMhcStabPan_Tests
{
    private const string ParseCorpus = "netmhcstabpan_output_parse.jsonl";

    private static JsonElement Case(string name) =>
        OracleData.ReadRows(ParseCorpus).Single(r => r.GetProperty("case").GetString() == name);

    private static string Stdout(string caseName) => Case(caseName).GetProperty("stdout").GetString()!;

    // Builds a tool-style stdout (format of the mhctools docstring) for the given rows (allele, peptide, prediction, thalf, rank).
    private static string Tool(string distanceLine, params (string allele, string peptide, string pred, string thalf, string rank)[] rows)
    {
        var sb = new System.Text.StringBuilder();
        sb.Append("# NetMHCstabpan version 1.0\n\n# Input is in PEPTIDE format\n\n");
        if (distanceLine.Length > 0) sb.Append(distanceLine).Append("\n\n");
        sb.Append("# Rank Threshold for Strong binding peptides   0.500\n# Rank Threshold for Weak binding peptides   2.000\n");
        sb.Append(new string('-', 100)).Append('\n');
        sb.Append(" pos      HLA         peptide         Identity       Prediction     Thalf(h) %Rank_Stab BindLevel\n");
        sb.Append(new string('-', 100)).Append('\n');
        foreach (var r in rows)
            sb.Append($"    0  {r.allele}   {r.peptide}         PEPLIST      {r.pred}       {r.thalf}      {r.rank}\n");
        sb.Append(new string('-', 100)).Append('\n');
        return sb.ToString();
    }

    #region Parser (M8-M12, S8, S9)

    // M8 - peptide mode, full output (mhctools docstring): Thalf 0.27, rank 19.00, level None, distance 0.000 to HLA-A02:01.
    [Test]
    public void Parse_PeptideModeFull_ReturnsDocumentedRecord()
    {
        var r = OncologyAnalyzer.ParseNetMhcStabPanOutput(Stdout("peptide_mode_full"));
        Assert.That(r, Has.Count.EqualTo(1));
        var p = r[0];
        Assert.That(p.Allele, Is.EqualTo("HLA-A*02:01"));
        Assert.That(p.Peptide, Is.EqualTo("AAAAAAAAAA"));
        Assert.That(p.Offset, Is.EqualTo(0), "0-based pos, 0 in peptide mode (mhctools)");
        Assert.That(p.Identity, Is.EqualTo("PEPLIST"));
        Assert.That(p.StabilityScore, Is.EqualTo(0.075).Within(1e-12), "printed Prediction kept as printed");
        Assert.That(p.HalfLifeHours, Is.EqualTo(0.27).Within(1e-12));
        Assert.That(p.PercentRank, Is.EqualTo(19.00).Within(1e-12));
        Assert.That(p.RankLevel, Is.EqualTo(OncologyAnalyzer.StabilityRankLevel.None), "19 % > 2 %");
        Assert.That(p.NearestTrainingAllele, Is.EqualTo("HLA-A02:01"));
        Assert.That(p.DistanceToTrainingData, Is.EqualTo(0.000).Within(1e-12));
    }

    // M9 - FASTA mode, offsets 0,1,2 (S4.2); no distance line in the fixture -> null.
    [Test]
    public void Parse_FastaModeThreeRows_KeepsZeroBasedOffsets()
    {
        var r = OncologyAnalyzer.ParseNetMhcStabPanOutput(Stdout("fasta_mode_three_rows"));
        Assert.That(r.Select(x => x.Offset), Is.EqualTo(new[] { 0, 1, 2 }), "tool reports 0-based positions (mhctools)");
        Assert.That(r.Select(x => x.HalfLifeHours), Is.EqualTo(new[] { 0.47, 0.44, 0.39 }));
        Assert.That(r.Select(x => x.PercentRank), Is.EqualTo(new[] { 10.0, 11.0, 12.0 }));
        Assert.That(r.Select(x => x.Identity), Is.All.EqualTo("p1"));
        Assert.That(r.Select(x => x.Peptide), Is.EqualTo(new[] { "SIINFEKLL", "IINFEKLLA", "INFEKLLAA" }), "INV-6 row order");
        Assert.That(r.Select(x => x.DistanceToTrainingData), Is.All.Null, "no Distance line in this output");
        Assert.That(r.Select(x => x.NearestTrainingAllele), Is.All.Null);
    }

    // M10 - zero half-life is a real reading (S4.4, S1.2), never NaN or dropped.
    [Test]
    public void Parse_ZeroHalfLife_IsKept()
    {
        var r = OncologyAnalyzer.ParseNetMhcStabPanOutput(Stdout("zero_half_life"));
        Assert.That(r, Has.Count.EqualTo(1), "0.00 is not missing");
        Assert.That(r[0].HalfLifeHours, Is.EqualTo(0.0));
        Assert.That(double.IsNaN(r[0].HalfLifeHours), Is.False);
        Assert.That(r[0].StabilityScore, Is.EqualTo(0.0));
        Assert.That(r[0].PercentRank, Is.EqualTo(99.0).Within(1e-12));
    }

    // M11 - unknown allele error text (S4.2, S6.4).
    [Test]
    public void Parse_ErrorOutput_Throws()
    {
        var ex = Assert.Throws<InvalidOperationException>(() => OncologyAnalyzer.ParseNetMhcStabPanOutput(Stdout("error_unknown_allele")));
        Assert.That(ex!.Message, Does.Contain("hla_pseudo"), "the tool's own error text is surfaced");
        Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.ParseNetMhcStabPanOutput(null!));
    }

    // M12 / INV-7 - field-by-field equal to the stored records of the reference parser (mhctools 4.38.1).
    [Test]
    public void Parse_EqualsReferenceParser_OnAllFixtures()
    {
        var cases = OracleData.ReadRows(ParseCorpus);
        Assert.That(cases, Has.Count.EqualTo(4), "D4a holds four fixtures");
        foreach (var c in cases)
        {
            string name = c.GetProperty("case").GetString()!;
            string stdout = c.GetProperty("stdout").GetString()!;
            if (c.GetProperty("error").GetBoolean())
            {
                Assert.Throws<InvalidOperationException>(() => OncologyAnalyzer.ParseNetMhcStabPanOutput(stdout), $"{name}: reference parser raised");
                continue;
            }
            var expected = c.GetProperty("records").EnumerateArray().ToList();
            var actual = OncologyAnalyzer.ParseNetMhcStabPanOutput(stdout);
            Assert.That(actual, Has.Count.EqualTo(expected.Count), name);
            for (int i = 0; i < expected.Count; i++)
            {
                var e = expected[i];
                Assert.That(actual[i].Allele, Is.EqualTo(e.GetProperty("allele").GetString()), $"{name}[{i}] allele (mhctools)");
                Assert.That(actual[i].Peptide, Is.EqualTo(e.GetProperty("peptide").GetString()), $"{name}[{i}] peptide");
                Assert.That(actual[i].Identity, Is.EqualTo(e.GetProperty("identity").GetString()), $"{name}[{i}] identity");
                Assert.That(actual[i].Offset, Is.EqualTo(e.GetProperty("offset").GetInt32()), $"{name}[{i}] offset");
                Assert.That(actual[i].HalfLifeHours, Is.EqualTo(e.GetProperty("thalfHours").GetDouble()).Within(1e-12), $"{name}[{i}] Thalf(h)");
                Assert.That(actual[i].PercentRank, Is.EqualTo(e.GetProperty("percentRank").GetDouble()).Within(1e-12), $"{name}[{i}] %Rank");
            }
        }
    }

    // S8 - CRLF, blank lines, '#' comments, trailing BindLevel token, two allele blocks with their own Distance lines (A2).
    [Test]
    public void Parse_Tolerance_CrlfCommentsBindLevelAndTwoAlleleBlocks()
    {
        string text =
            "# NetMHCstabpan version 1.0\r\n\r\n\r\n" +
            "HLA-A02:01 : Distance to traning data  0.000 (using nearest neighbor HLA-A02:01)\r\n" +
            "HLA-B07:02 : Distance to traning data  0.123 (using nearest neighbor HLA-B07:03)\r\n" +
            "# a comment line\r\n" +
            "# Rank Threshold for Strong binding peptides   0.500\r\n# Rank Threshold for Weak binding peptides   2.000\r\n" +
            "----------------------------------------\r\n pos HLA peptide Identity Prediction Thalf(h) %Rank_Stab BindLevel\r\n----------------------------------------\r\n" +
            "    0  HLA-A*02:01   SIINFEKLL   P1   0.226   0.47   0.30 <= SB\r\n\r\n" +
            "    0  HLA-B*07:02   ALDKNLHQL   P2   0.400   0.74   1.50 <= WB\r\n" +
            "----------------------------------------\r\n";
        var r = OncologyAnalyzer.ParseNetMhcStabPanOutput(text);
        Assert.That(r, Has.Count.EqualTo(2), "marker tokens after the rank are ignored (A2)");
        Assert.That(r[0].PercentRank, Is.EqualTo(0.30).Within(1e-12));
        Assert.That(r[0].RankLevel, Is.EqualTo(OncologyAnalyzer.StabilityRankLevel.Strong), "level derived from %Rank, not from the marker");
        Assert.That(r[1].RankLevel, Is.EqualTo(OncologyAnalyzer.StabilityRankLevel.Weak));
        Assert.That(r[0].DistanceToTrainingData, Is.EqualTo(0.000).Within(1e-12), "own allele block's distance");
        Assert.That(r[0].NearestTrainingAllele, Is.EqualTo("HLA-A02:01"));
        Assert.That(r[1].DistanceToTrainingData, Is.EqualTo(0.123).Within(1e-12));
        Assert.That(r[1].NearestTrainingAllele, Is.EqualTo("HLA-B07:03"), "nearest-neighbour substitution surfaced (pVACtools 'substituted')");
    }

    // S9 - the header thresholds drive the level (default 0.5 / 2.0 when absent).
    [Test]
    public void Parse_HeaderThresholds_DriveRankLevel()
    {
        string row = "    0  HLA-A*02:01   SIINFEKLL   P1   0.226   0.47   2.50\n";
        string custom = "# Rank Threshold for Strong binding peptides   1.000\n# Rank Threshold for Weak binding peptides   3.000\n" +
                        "----------\n pos HLA peptide Identity Prediction Thalf(h) %Rank_Stab BindLevel\n----------\n" + row + "----------\n";
        string noHeader = "----------\n pos HLA peptide Identity Prediction Thalf(h) %Rank_Stab BindLevel\n----------\n" + row + "----------\n";

        Assert.That(OncologyAnalyzer.ParseNetMhcStabPanOutput(custom)[0].RankLevel, Is.EqualTo(OncologyAnalyzer.StabilityRankLevel.Weak), "2.5 <= 3.0 from the header");
        Assert.That(OncologyAnalyzer.ParseNetMhcStabPanOutput(noHeader)[0].RankLevel, Is.EqualTo(OncologyAnalyzer.StabilityRankLevel.None), "defaults 0.5 / 2.0 apply: 2.5 > 2");
    }

    #endregion

    #region Command line (M13)

    // M13 - flags -p -a -l -f (mhctools NetMHCstabpan wrapper), allele spelling without '*' (pVACtools, A7).
    [Test]
    public void BuildArguments_AndAlleleName()
    {
        Assert.That(OncologyAnalyzer.BuildNetMhcStabPanArguments("HLA-A*02:01", 9, "/tmp/p.txt"),
            Is.EqualTo(new[] { "-p", "-a", "HLA-A02:01", "-l", "9", "-f", "/tmp/p.txt" }), "[prog, -p, -a allele, -l len, -f file] (S4.3)");
        Assert.That(OncologyAnalyzer.ToNetMhcStabPanAlleleName("HLA-A*02:01"), Is.EqualTo("HLA-A02:01"), "allele.replace('*','') (pVACtools)");
        Assert.That(OncologyAnalyzer.ToNetMhcStabPanAlleleName("HLA-A02:01"), Is.EqualTo("HLA-A02:01"), "idempotent");
        Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.ToNetMhcStabPanAlleleName(null!));
        Assert.Throws<ArgumentException>(() => OncologyAnalyzer.BuildNetMhcStabPanArguments("", 9, "/tmp/p.txt"));
        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.BuildNetMhcStabPanArguments("HLA-A*02:01", 7, "/tmp/p.txt"), "8-14-mers only (S2.2)");
        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.BuildNetMhcStabPanArguments("HLA-A*02:01", 15, "/tmp/p.txt"));
        Assert.Throws<ArgumentException>(() => OncologyAnalyzer.BuildNetMhcStabPanArguments("HLA-A*02:01", 9, ""));
    }

    #endregion

    #region Adapter (M14, M15, S5, S6, S7)

    private static string FakeOutput(OncologyAnalyzer.NetMhcStabPanRequest request, string distanceLine = "")
    {
        // One row per requested peptide, Thalf derived from the peptide length only to make rows distinguishable.
        var rows = request.Peptides.Select(p => ("HLA-A*02:01", p, "0.226", (p.Length / 10.0).ToString("0.00", System.Globalization.CultureInfo.InvariantCulture), "10.00")).ToArray();
        return Tool(distanceLine, rows);
    }

    // M14 - mixed lengths: one runner call per distinct length in order of first appearance (9 then 8); results in input order.
    [Test]
    public void Predict_MixedLengths_GroupsPerLength_AndKeepsInputOrder()
    {
        var calls = new List<(int len, string[] peptides, IReadOnlyList<string> args)>();
        Func<OncologyAnalyzer.NetMhcStabPanRequest, string> runner = req =>
        {
            calls.Add((req.PeptideLength, req.Peptides.ToArray(), req.ArgumentsForInputFile("/tmp/in.txt")));
            return FakeOutput(req);
        };

        var result = OncologyAnalyzer.PredictStabilityWithNetMhcStabPan(new[] { "SIINFEKLL", "ALDKNLHQL", "SIINFEKL" }, "HLA-A*02:01", runner);

        Assert.That(calls, Has.Count.EqualTo(2), "INV-9: one run per distinct length (tool takes one -l)");
        Assert.That(calls[0].len, Is.EqualTo(9));
        Assert.That(calls[0].peptides, Is.EqualTo(new[] { "SIINFEKLL", "ALDKNLHQL" }));
        Assert.That(calls[1].len, Is.EqualTo(8));
        Assert.That(calls[1].peptides, Is.EqualTo(new[] { "SIINFEKL" }));
        Assert.That(calls[0].args, Is.EqualTo(new[] { "-p", "-a", "HLA-A02:01", "-l", "9", "-f", "/tmp/in.txt" }), "request carries the command-line builder");
        Assert.That(result.Select(r => r.Peptide), Is.EqualTo(new[] { "SIINFEKLL", "ALDKNLHQL", "SIINFEKL" }), "INV-8 input order");
        Assert.That(result.Select(r => r.HalfLifeHours), Is.EqualTo(new[] { 0.9, 0.9, 0.8 }), "values are exactly what the (fake) stdout gave");
    }

    // M15 - nonzero distance and nearest allele surfaced on every row of the run.
    [Test]
    public void Predict_SurfacesDistanceToTrainingData()
    {
        string stdout = Tool("HLA-A02:01 : Distance to traning data  0.123 (using nearest neighbor HLA-A02:03)",
            ("HLA-A*02:01", "SIINFEKLL", "0.226", "0.47", "10.00"));
        var r = OncologyAnalyzer.PredictStabilityWithNetMhcStabPan(new[] { "SIINFEKLL" }, "HLA-A*02:01", _ => stdout);
        Assert.That(r, Has.Count.EqualTo(1));
        Assert.That(r[0].DistanceToTrainingData, Is.EqualTo(0.123).Within(1e-12), "pVACtools: d != 0 means substituted allele");
        Assert.That(r[0].NearestTrainingAllele, Is.EqualTo("HLA-A02:03"));
    }

    // S5 - input validation (lower case accepted and upper-cased; residues restricted to ACDEFGHIKLMNPQRSTVWYX).
    [Test]
    public void Predict_InputValidation()
    {
        Func<OncologyAnalyzer.NetMhcStabPanRequest, string> ok = req => Tool("", ("HLA-A*02:01", req.Peptides[0], "0.226", "0.47", "10.00"));
        Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.PredictStabilityWithNetMhcStabPan(null!, "HLA-A*02:01", ok));
        Assert.Throws<ArgumentException>(() => OncologyAnalyzer.PredictStabilityWithNetMhcStabPan(Array.Empty<string>(), "HLA-A*02:01", ok), "empty list");
        Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.PredictStabilityWithNetMhcStabPan(new string[] { null! }, "HLA-A*02:01", ok), "null peptide");
        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.PredictStabilityWithNetMhcStabPan(new[] { "SIINFEK" }, "HLA-A*02:01", ok), "7-mer (S2.2)");
        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.PredictStabilityWithNetMhcStabPan(new[] { "SIINFEKLLAAAAAA" }, "HLA-A*02:01", ok), "15-mer");
        Assert.Throws<ArgumentException>(() => OncologyAnalyzer.PredictStabilityWithNetMhcStabPan(new[] { "SIINFEKLB" }, "HLA-A*02:01", ok), "B is not in the tool alphabet (S2.4)");
        Assert.Throws<ArgumentException>(() => OncologyAnalyzer.PredictStabilityWithNetMhcStabPan(new[] { "SIINFEK*L" }, "HLA-A*02:01", ok), "stop symbol");
        Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.PredictStabilityWithNetMhcStabPan(new[] { "SIINFEKLL" }, null!, ok), "null allele");
        Assert.Throws<ArgumentException>(() => OncologyAnalyzer.PredictStabilityWithNetMhcStabPan(new[] { "SIINFEKLL" }, " ", ok), "blank allele");
        Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.PredictStabilityWithNetMhcStabPan(new[] { "SIINFEKLL" }, "HLA-A*02:01", null!), "null runner");

        string? sent = null;
        var r = OncologyAnalyzer.PredictStabilityWithNetMhcStabPan(new[] { "siinfekxl" }, "HLA-A*02:01", req => { sent = req.Peptides[0]; return Tool("", ("HLA-A*02:01", "SIINFEKXL", "0.226", "0.47", "10.00")); });
        Assert.That(sent, Is.EqualTo("SIINFEKXL"), "lower case upper-cased; X (unknown) allowed (S2.4)");
        Assert.That(r[0].Peptide, Is.EqualTo("SIINFEKXL"));
    }

    // S6 - a peptide absent from the stdout, or stdout without rows, is an error naming the peptide.
    [Test]
    public void Predict_MissingRows_Throw()
    {
        string onlyOne = Tool("", ("HLA-A*02:01", "SIINFEKLL", "0.226", "0.47", "10.00"));
        var ex = Assert.Throws<InvalidOperationException>(() =>
            OncologyAnalyzer.PredictStabilityWithNetMhcStabPan(new[] { "SIINFEKLL", "ALDKNLHQL" }, "HLA-A*02:01", _ => onlyOne));
        Assert.That(ex!.Message, Does.Contain("ALDKNLHQL"), "the missing peptide is named");

        var none = Assert.Throws<InvalidOperationException>(() =>
            OncologyAnalyzer.PredictStabilityWithNetMhcStabPan(new[] { "SIINFEKLL" }, "HLA-A*02:01", _ => "# NetMHCstabpan version 1.0\n"));
        Assert.That(none!.Message, Does.Contain("SIINFEKLL"));
    }

    // S7 / A10 - the same peptide twice gives two results, in order, both with the tool's value.
    [Test]
    public void Predict_DuplicatePeptides_ReturnTwoResultsInOrder()
    {
        string stdout = Tool("", ("HLA-A*02:01", "SIINFEKLL", "0.226", "0.47", "10.00"), ("HLA-A*02:01", "ALDKNLHQL", "0.400", "0.74", "5.00"),
                                 ("HLA-A*02:01", "SIINFEKLL", "0.226", "0.47", "10.00"));
        var r = OncologyAnalyzer.PredictStabilityWithNetMhcStabPan(new[] { "SIINFEKLL", "ALDKNLHQL", "SIINFEKLL" }, "HLA-A*02:01", _ => stdout);
        Assert.That(r.Select(x => x.Peptide), Is.EqualTo(new[] { "SIINFEKLL", "ALDKNLHQL", "SIINFEKLL" }));
        Assert.That(r.Select(x => x.HalfLifeHours), Is.EqualTo(new[] { 0.47, 0.74, 0.47 }));

        // A tool output holding a single row for a duplicated input still serves both results (A10).
        string single = Tool("", ("HLA-A*02:01", "SIINFEKLL", "0.226", "0.47", "10.00"));
        var d = OncologyAnalyzer.PredictStabilityWithNetMhcStabPan(new[] { "SIINFEKLL", "SIINFEKLL" }, "HLA-A*02:01", _ => single);
        Assert.That(d, Has.Count.EqualTo(2));
        Assert.That(d.Select(x => x.HalfLifeHours), Is.All.EqualTo(0.47));
    }

    // INV-10 - Thalf(h) is never written into an affinity field: the record has no IC50 member at all (S4 pitfall).
    [Test]
    public void PredictionRecord_HasNoAffinityField()
    {
        var names = typeof(OncologyAnalyzer.PmhcStabilityPrediction).GetProperties().Select(p => p.Name).ToList();
        Assert.That(names, Has.None.Matches<string>(n => n.Contains("Ic50", StringComparison.OrdinalIgnoreCase) || n.Contains("Affinity", StringComparison.OrdinalIgnoreCase)),
            "INV-10: half-life lives in HalfLifeHours only");
        Assert.That(names, Does.Contain("HalfLifeHours"));
    }

    #endregion

    #region Architecture guard (M18, INV-11)

    // M18 - the library neither starts the tool nor embeds NetMHCstab(pan) weights/thresholds (academic licence, S5).
    [Test]
    public void Library_EmbedsNoNetMhcStabPanModel_AndStartsNoProcess()
    {
        Assembly oncology = typeof(OncologyAnalyzer).Assembly;
        var resources = oncology.GetManifestResourceNames();
        Assert.That(resources, Has.None.Matches<string>(n =>
                n.Contains("netmhcstab", StringComparison.OrdinalIgnoreCase) || n.EndsWith(".thr", StringComparison.OrdinalIgnoreCase)
                || n.Contains("hla_pseudo", StringComparison.OrdinalIgnoreCase)),
            "INV-11: no embedded NetMHCstabpan network, pseudo-sequence or threshold files (DTU licence forbids redistribution)");

        string? file = LocateSource("OncologyAnalyzer.PmhcStability.cs");
        if (file is null)
            Assert.Inconclusive("The source tree is not next to the test binaries; the process-start check needs OncologyAnalyzer.PmhcStability.cs.");
        string text = File.ReadAllText(file!);
        Assert.That(text, Does.Not.Contain("System.Diagnostics.Process"), "INV-11: the unit has no process code (the caller's runner executes the tool)");
        Assert.That(text, Does.Not.Contain("ProcessStartInfo"));
    }

    private static string? LocateSource(string fileName)
    {
        for (var dir = new DirectoryInfo(AppContext.BaseDirectory); dir != null; dir = dir.Parent)
        {
            string candidate = Path.Combine(dir.FullName, "src", "Seqeron", "Algorithms", "Seqeron.Genomics.Oncology", fileName);
            if (File.Exists(candidate)) return candidate;
        }
        return null;
    }

    #endregion

    #region Hand-off tests (C3, C4) - need the caller-installed licensed executable / the unlicensed full table

    // C3 - real-tool reference values (mhctools test suite, tolerance 0.01 h). Reported Inconclusive, never silently skipped, when absent.
    [Test, Category("RequiresExternalTool")]
    public void HandOff_RealTool_KnownValues()
    {
        string? exe = Environment.GetEnvironmentVariable("SEQERON_NETMHCSTABPAN_EXE");
        if (string.IsNullOrWhiteSpace(exe) || !File.Exists(exe))
            Assert.Inconclusive("netMHCstabpan is not installed (set SEQERON_NETMHCSTABPAN_EXE); it needs the caller's DTU academic licence. " +
                                "Expected HLA-A*02:01 ALDKNLHQL 4.6393, ALHEEVVCV 10.6011, ALPPTVYEV 11.8201, AVLGSFSYV 4.6722, EMASVLFKA 1.8404 h (+/-0.01).");
        Assert.Inconclusive("Executable present but no process runner is bundled (NEO-EXTERNAL-001 owns it); run the adapter with your own runner.");
    }

    // C4 - the full Stability.txt is not committed (no licence); the caller supplies it.
    [Test, Category("RequiresExternalTool")]
    public void HandOff_FullTrainingTable_CountsEqualStoredStatistics()
    {
        string? path = Environment.GetEnvironmentVariable("SEQERON_STABILITY_TXT");
        if (string.IsNullOrWhiteSpace(path) || !File.Exists(path))
            Assert.Inconclusive("Stability.txt is not committed (no licence statement); fetch it from the DTU supplementary page and set SEQERON_STABILITY_TXT.");
        var rows = OncologyAnalyzer.ParseStabilityTrainingTable(File.ReadLines(path!));
        JsonElement stats = OracleData.ReadRows("stability_dataset_stats.jsonl")[0];
        Assert.That(rows, Has.Count.EqualTo(stats.GetProperty("rows").GetInt32()));
        Assert.That(rows.Select(r => r.Allele).Distinct().Count(), Is.EqualTo(stats.GetProperty("alleles").GetInt32()));
        Assert.That(rows.Select(r => r.Peptide).Distinct().Count(), Is.EqualTo(stats.GetProperty("uniquePeptides").GetInt32()));
        Assert.That(rows.Count(r => r.HalfLifeHours == 0.0), Is.EqualTo(stats.GetProperty("zeroHalfLife").GetInt32()));
    }

    #endregion
}
