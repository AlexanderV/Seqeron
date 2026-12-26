// EPIGEN-CPG-001 (B15 audit R2-A8) — CpG-island variants
// Evidence: docs/Evidence/EPIGEN-CPG-001-Evidence.md (§ "CpG-island variants")
// Oracles:
//   - Saxonov, Berg & Brutlag 2006 (PNAS 103:1412) Table 1 (observed/normalized CpG fractions) and the
//     TaJoCGI `winAnalyze` formula (independent Python evaluation);
//   - EMBOSS 6.6.0 `newcpgreport` (the apt package, executed) — TestData/CpGIslands/emboss_newcpgreport_6.6.0.tsv;
//   - UCSC kent `cpg_lh.c` (cpgIslandExt) — TestData/CpGIslands/ucsc_cpg_lh.tsv + ucsc_cpg_lh_stats.tsv
//     (output of the original program built with gcc from the kent sources; tools/review/oracles/B15/cpg_lh_oracle.sh).

using System.Globalization;
using Seqeron.Genomics.Annotation;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
public class EpigeneticsAnalyzer_CpGIslandVariants_Tests
{
    private const string ResourcePrefix = "Seqeron.Genomics.Tests.TestData.CpGIslands.";

    private static IEnumerable<string[]> ReadRows(string file)
    {
        using Stream stream = typeof(EpigeneticsAnalyzer_CpGIslandVariants_Tests).Assembly
            .GetManifestResourceStream(ResourcePrefix + file)
            ?? throw new InvalidOperationException($"Embedded resource '{file}' not found.");
        using var reader = new StreamReader(stream);
        string? line;
        while ((line = reader.ReadLine()) != null)
            if (line.Length > 0 && line[0] != '#')
                yield return line.Split('\t');
    }

    private static readonly Lazy<Dictionary<string, string>> Sequences =
        new(() => ReadRows("sequences.tsv").ToDictionary(r => r[0], r => r[1]));

    private static List<(int, int)> ParseRanges(string text) =>
        text == "-"
            ? new()
            : text.Split(';').Select(p => p.Split("..")).Select(a => (int.Parse(a[0]), int.Parse(a[1]))).ToList();

    // ---------------------------------------------------------------- Saxonov expected value

    // Table 1 of Saxonov et al. 2006: (GC content, observed CpG fraction) -> normalized CpG fraction.
    // The inputs are realised as a 10 000-bp sequence with C = G = GC/2·N and CpG = observed·N.
    [TestCase(0.38, 0.009, 0.25)]   // whole genome
    [TestCase(0.53, 0.042, 0.60)]   // 1 kb upstream
    [TestCase(0.45, 0.013, 0.26)]   // 1 kb downstream
    [TestCase(0.50, 0.028, 0.45)]   // exons
    [TestCase(0.41, 0.010, 0.24)]   // introns
    public void Saxonov_ReproducesTable1NormalizedCpG(double gc, double observed, double published)
    {
        const int n = 10000;
        int c = (int)Math.Round(gc * n / 2), cpg = (int)Math.Round(observed * n);
        // CG x cpg, then the remaining C's and G's separated by A so that no further CG arises.
        string seq = string.Concat(Enumerable.Repeat("CG", cpg)) + "A" + new string('C', c - cpg) + "A" +
                     new string('G', c - cpg);
        seq += new string('T', n - seq.Length);

        double oe = EpigeneticsAnalyzer.CalculateCpGObservedExpected(seq, CpGExpectedModel.Saxonov);

        Assert.That(oe, Is.EqualTo(4.0 * cpg * n / Math.Pow(2.0 * c, 2)).Within(1e-12));
        Assert.That(oe, Is.EqualTo(published).Within(0.006), "paper rounds to two decimals");
    }

    // Independent evaluation of the TaJoCGI winAnalyze formula (cpg/n) / (gc/2)^2 in Python (scratch):
    // s0[0..500) 1.0964053567233143, s1[100..1100) 1.5375834313736911, s5[0..400) 1.045144433154304,
    // s7[50..350) 1.488095238095238 (Gardiner-Garden & Frommer: 1.0964053567233143, 1.5440763615946098,
    // 1.0457516339869282, 1.4957264957264957).
    [TestCase("s0", 0, 500, 1.0964053567233143, 1.0964053567233143)]
    [TestCase("s1", 100, 1000, 1.5375834313736911, 1.5440763615946098)]
    [TestCase("s5", 0, 400, 1.045144433154304, 1.0457516339869282)]
    [TestCase("s7", 50, 300, 1.488095238095238, 1.4957264957264957)]
    public void ExpectedModels_MatchIndependentPythonEvaluation(string id, int start, int length, double saxonov, double gardiner)
    {
        string window = Sequences.Value[id].Substring(start, length);

        Assert.That(EpigeneticsAnalyzer.CalculateCpGObservedExpected(window, CpGExpectedModel.Saxonov),
            Is.EqualTo(saxonov).Within(1e-12));
        Assert.That(EpigeneticsAnalyzer.CalculateCpGObservedExpected(window, CpGExpectedModel.GardinerGardenFrommer),
            Is.EqualTo(gardiner).Within(1e-12));
        Assert.That(EpigeneticsAnalyzer.CalculateCpGObservedExpected(window),
            Is.EqualTo(gardiner).Within(1e-12), "the one-argument overload stays Gardiner-Garden & Frommer");
    }

    [Test]
    public void Saxonov_NeverExceedsGardinerGardenFrommer_EqualWhenCEqualsG()
    {
        // (C+G)^2 >= 4·C·G (AM-GM): Saxonov <= G-G&F, with equality iff C = G.
        var rng = new Random(15);
        for (int t = 0; t < 200; t++)
        {
            string s = new(Enumerable.Range(0, rng.Next(2, 400)).Select(_ => "ACGTN"[rng.Next(5)]).ToArray());
            double saxonov = EpigeneticsAnalyzer.CalculateCpGObservedExpected(s, CpGExpectedModel.Saxonov);
            double ggf = EpigeneticsAnalyzer.CalculateCpGObservedExpected(s, CpGExpectedModel.GardinerGardenFrommer);
            Assert.That(saxonov, Is.LessThanOrEqualTo(ggf + 1e-12), s);
            if (s.Count(ch => ch == 'C') == s.Count(ch => ch == 'G'))
                Assert.That(saxonov, Is.EqualTo(ggf).Within(1e-12), s);
        }
    }

    [TestCase(null)]
    [TestCase("")]
    [TestCase("C")]
    [TestCase("AAAA")]
    [TestCase("CCCC")]
    public void Saxonov_DegenerateInput_IsZero(string? s) =>
        Assert.That(EpigeneticsAnalyzer.CalculateCpGObservedExpected(s!, CpGExpectedModel.Saxonov), Is.Zero);

    // ---------------------------------------------------------------- criteria presets

    [Test]
    public void Presets_HoldTheSourcedThresholds()
    {
        var gg = CpGIslandCriteria.GardinerGardenFrommer1987;
        Assert.That((gg.MinLength, gg.MinGc, gg.MinCpGRatio, gg.JoinGap, gg.WindowLength, gg.MinWindowCpGCount, gg.ExpectedModel),
            Is.EqualTo((200, 0.5, 0.6, 100, (int?)null, 0, CpGExpectedModel.GardinerGardenFrommer)));

        var tj = CpGIslandCriteria.TakaiJones2002;
        Assert.That((tj.MinLength, tj.MinGc, tj.MinCpGRatio, tj.ExpectedModel),
            Is.EqualTo((500, 0.55, 0.65, CpGExpectedModel.GardinerGardenFrommer)));
        Assert.That(CpGIslandCriteria.TakaiJones2002Saxonov.ExpectedModel, Is.EqualTo(CpGExpectedModel.Saxonov));
    }

    [Test]
    public void CriteriaOverload_EqualsExplicitArguments_OnOracleSequences()
    {
        foreach (var id in new[] { "s0", "s1", "s2", "s3", "s4", "s5" })
        {
            string seq = Sequences.Value[id];
            Assert.That(EpigeneticsAnalyzer.FindCpGIslands(seq, CpGIslandCriteria.TakaiJones2002).ToList(),
                Is.EqualTo(EpigeneticsAnalyzer.FindCpGIslands(seq, 500, 0.55, 0.65).ToList()), id);
            Assert.That(EpigeneticsAnalyzer.FindCpGIslands(seq, CpGIslandCriteria.GardinerGardenFrommer1987).ToList(),
                Is.EqualTo(EpigeneticsAnalyzer.FindCpGIslands(seq).ToList()), id);
        }
    }

    [Test]
    public void SaxonovModel_RejectsCImbalancedCandidateThatGardinerGardenFrommerAccepts()
    {
        // 100 x "CCCG": C = 300, G = 100, CpG = 100, N = 400, GC = 1.
        //   G-G&F  = 100·400 / (300·100)      = 1.3333
        //   Saxonov = 4·100·400 / (400)^2      = 1.0
        string seq = string.Concat(Enumerable.Repeat("CCCG", 100));

        var ggf = EpigeneticsAnalyzer.FindCpGIslands(seq, 200, 0.5, 1.2).ToList();
        var sax = EpigeneticsAnalyzer.FindCpGIslands(seq, 200, 0.5, 1.2, expectedModel: CpGExpectedModel.Saxonov).ToList();

        Assert.That(ggf, Has.Count.EqualTo(1));
        Assert.That(ggf[0].Start, Is.Zero);
        Assert.That(ggf[0].End, Is.EqualTo(400));
        Assert.That(ggf[0].CpGRatio, Is.EqualTo(4.0 / 3.0).Within(1e-12));
        Assert.That(sax, Is.Empty);

        var saxLow = EpigeneticsAnalyzer.FindCpGIslands(seq, 200, 0.5, 0.9, expectedModel: CpGExpectedModel.Saxonov).ToList();
        Assert.That(saxLow, Has.Count.EqualTo(1));
        Assert.That(saxLow[0].CpGRatio, Is.EqualTo(1.0).Within(1e-12), "reported ratio uses the selected model");
    }

    [Test]
    public void SaxonovModel_SearchMatchesBruteForceWindowTest()
    {
        // With joinGap 0 and minLength = window, a pure "one window" search must flag exactly the sequences whose
        // single window passes the Saxonov criterion (brute force on the TaJoCGI formula).
        foreach (var id in new[] { "s0", "s1", "s2", "s3" })
        {
            string w = Sequences.Value[id].Substring(0, 300);
            double gc = (double)(w.Count(c => c == 'C') + w.Count(c => c == 'G')) / w.Length;
            double oe = (double)Count(w, "CG") / w.Length / Math.Pow(gc / 2, 2);
            bool expected = gc >= 0.5 && oe >= 0.9;

            var got = EpigeneticsAnalyzer.FindCpGIslands(w, 300, 0.5, 0.9, 0, windowLength: 300, expectedModel: CpGExpectedModel.Saxonov).ToList();

            Assert.That(got.Count == 1, Is.EqualTo(expected), id);
        }

        static int Count(string s, string sub)
        {
            int n = 0;
            for (int i = 0; i + 1 < s.Length; i++) if (s[i] == sub[0] && s[i + 1] == sub[1]) n++;
            return n;
        }
    }

    // ---------------------------------------------------------------- EMBOSS newcpgreport

    public static IEnumerable<TestCaseData> EmbossCases() =>
        ReadRows("emboss_newcpgreport_6.6.0.tsv").Select(r =>
            new TestCaseData(r[0], int.Parse(r[2]), int.Parse(r[3]), int.Parse(r[4]),
                double.Parse(r[5], CultureInfo.InvariantCulture), double.Parse(r[6], CultureInfo.InvariantCulture), r[7])
                .SetName($"FindCpGIslandsEmboss_{r[0]}_{r[1]}"));

    [TestCaseSource(nameof(EmbossCases))]
    public void FindCpGIslandsEmboss_MatchesNewcpgreport6_6_0(
        string id, int window, int shift, int minLength, double minObsExp, double minPercent, string expected)
    {
        var islands = EpigeneticsAnalyzer.FindCpGIslandsEmboss(Sequences.Value[id], window, shift, minLength, minObsExp, minPercent);

        // EMBOSS prints 1-based inclusive "a..b"; the library returns the 0-based half-open equivalent.
        Assert.That(islands.Select(i => (i.Start + 1, i.End)).ToList(), Is.EqualTo(ParseRanges(expected)));
    }

    [Test]
    public void FindCpGIslandsEmboss_TrailingIslandEndsOneBaseBeforeTheSequenceEnd_AsEmbossReports()
    {
        // 300 bp of CG repeats, window 10: newcpgreport reports "FT   CpG island       1..299" (size=301).
        string seq = string.Concat(Enumerable.Repeat("CG", 150));

        var islands = EpigeneticsAnalyzer.FindCpGIslandsEmboss(seq, window: 10, minLength: 100);

        Assert.That(islands, Has.Count.EqualTo(1));
        Assert.That((islands[0].Start, islands[0].End), Is.EqualTo((0, 299)));
        Assert.That(islands[0].GcContent, Is.EqualTo(1.0));
    }

    [Test]
    public void FindCpGIslandsEmboss_DefaultsAreEmbossDefaults_CaseInsensitive()
    {
        string seq = Sequences.Value["s1"];

        Assert.That(EpigeneticsAnalyzer.FindCpGIslandsEmboss(seq).Select(i => (i.Start, i.End)).ToList(),
            Is.EqualTo(new List<(int, int)> { (47, 700), (854, 1555), (2005, 2747) }), "newcpgreport: 48..700, 855..1555, 2006..2747");
        Assert.That(EpigeneticsAnalyzer.FindCpGIslandsEmboss(seq.ToLowerInvariant()),
            Is.EqualTo(EpigeneticsAnalyzer.FindCpGIslandsEmboss(seq)));
    }

    [Test]
    public void FindCpGIslandsEmboss_ReturnedStatisticsAreTheLibraryFormulas()
    {
        string seq = Sequences.Value["s0"];
        foreach (var (start, end, gc, oe) in EpigeneticsAnalyzer.FindCpGIslandsEmboss(seq))
        {
            string part = seq.Substring(start, end - start);
            Assert.That(gc, Is.EqualTo((double)part.Count(c => c is 'C' or 'G' or 'c' or 'g') / part.Count(c => "ACGTacgt".Contains(c))).Within(1e-12));
            Assert.That(oe, Is.EqualTo(EpigeneticsAnalyzer.CalculateCpGObservedExpected(part)).Within(1e-12));
        }
    }

    [TestCase(null)]
    [TestCase("")]
    [TestCase("ACGT")]
    public void FindCpGIslandsEmboss_NoIslandInputs_ReturnEmpty(string? s) =>
        Assert.That(EpigeneticsAnalyzer.FindCpGIslandsEmboss(s!), Is.Empty);

    [Test]
    public void FindCpGIslandsEmboss_InvalidWindowOrShift_Throws()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.FindCpGIslandsEmboss("CGCG", window: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.FindCpGIslandsEmboss("CGCG", shift: 0));
    }

    // ---------------------------------------------------------------- UCSC cpgIslandExt (cpg_lh)

    public static IEnumerable<TestCaseData> UcscCases() =>
        ReadRows("ucsc_cpg_lh.tsv").Select(r => new TestCaseData(r[0], r[1]).SetName($"FindCpGIslandsUcsc_{r[0]}"));

    [TestCaseSource(nameof(UcscCases))]
    public void FindCpGIslandsUcsc_MatchesCpgLhBinary(string id, string expected)
    {
        var islands = EpigeneticsAnalyzer.FindCpGIslandsUcsc(Sequences.Value[id]);

        Assert.That(islands.Select(i => (i.Start, i.End)).ToList(), Is.EqualTo(ParseRanges(expected)));
    }

    [Test]
    public void FindCpGIslandsUcsc_GcAndObsExp_MatchCpgLhBinaryColumns()
    {
        // cpg_lh prints GC percent with %.1f and the Gardiner-Garden & Frommer obs/exp with %.2f.
        var rows = ReadRows("ucsc_cpg_lh_stats.tsv").ToList();
        Assert.That(rows, Has.Count.EqualTo(29));
        foreach (var r in rows)
        {
            var island = EpigeneticsAnalyzer.FindCpGIslandsUcsc(Sequences.Value[r[0]])
                .Single(i => i.Start == int.Parse(r[1], CultureInfo.InvariantCulture));
            Assert.That(island.End, Is.EqualTo(int.Parse(r[2], CultureInfo.InvariantCulture)), r[0]);
            Assert.That(island.GcContent * 100.0, Is.EqualTo(double.Parse(r[5], CultureInfo.InvariantCulture)).Within(0.05 + 1e-9), r[0]);
            Assert.That(island.CpGRatio, Is.EqualTo(double.Parse(r[7], CultureInfo.InvariantCulture)).Within(0.005 + 1e-6), r[0]);
        }
    }

    [Test]
    public void FindCpGIslandsUcsc_CgRepeat_HandComputedScoreWalk()
    {
        // 150 x CG: the score rises by 17 at every C (G: -1 then +17 at the next C ...); no return to 0, so the span
        // [imn+1, imx+2) = [0, 300) (last CG starts at 298) is evaluated at the end: length 300 > 200, GC 1.0,
        // O/E = 150·300 / (150·150) = 2.0.
        string seq = string.Concat(Enumerable.Repeat("CG", 150));

        var islands = EpigeneticsAnalyzer.FindCpGIslandsUcsc(seq);

        Assert.That(islands, Has.Count.EqualTo(1));
        Assert.That((islands[0].Start, islands[0].End), Is.EqualTo((0, 300)));
        Assert.That(islands[0].GcContent, Is.EqualTo(1.0));
        Assert.That(islands[0].CpGRatio, Is.EqualTo(2.0).Within(1e-12));
    }

    [Test]
    public void FindCpGIslandsUcsc_ThresholdsAreStrict_And_CaseInsensitive()
    {
        // CG x 100 = 200 bp: the length must exceed 200 (cpg_lh: "> 200 bp") -> rejected; CG x 101 accepted.
        Assert.That(EpigeneticsAnalyzer.FindCpGIslandsUcsc(string.Concat(Enumerable.Repeat("CG", 100))), Is.Empty);
        var islands = EpigeneticsAnalyzer.FindCpGIslandsUcsc(string.Concat(Enumerable.Repeat("cg", 101)));
        Assert.That(islands, Has.Count.EqualTo(1));
        Assert.That((islands[0].Start, islands[0].End), Is.EqualTo((0, 202)));
    }

    [TestCase(null)]
    [TestCase("")]
    [TestCase("ACGT")]
    public void FindCpGIslandsUcsc_NoIslandInputs_ReturnEmpty(string? s) =>
        Assert.That(EpigeneticsAnalyzer.FindCpGIslandsUcsc(s!), Is.Empty);

    [Test]
    public void FindCpGIslandsUcsc_InvalidScores_Throw()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.FindCpGIslandsUcsc("CGCG", cpgScore: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.FindCpGIslandsUcsc("CGCG", penalty: 0));
    }
}
