// EPIGEN-CHROM-001 — ChromHMM model, posterior decoding, Poisson binarization, Roadmap single-locus state
// Evidence: docs/Evidence/EPIGEN-CHROM-001-Evidence.md (F26-F28 in docs/Validation/review-2026-09/B15.md)
// Oracle: ChromHMM.jar v1.28 (Ernst & Kellis, unmodified, github.com/jernst98/ChromHMM): MakeSegmentation -printstatebyline
//         -printposterior with the verbatim Roadmap model_15_coreMarks.txt / model_18_core_K27ac.txt, and BinarizeSignal.
//         TestData/Epigenetics/chromhmm_decode_oracle.tsv, chromhmm_binarize_oracle.tsv.

using System.Globalization;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

using ChromatinState = EpigeneticsAnalyzer.ChromatinState;
using ChromHmmModel = EpigeneticsAnalyzer.ChromHmmModel;

[TestFixture]
public class EpigeneticsAnalyzer_ChromHmm_Tests
{
    private static List<string[]> LoadRows(string resource)
    {
        using var stream = typeof(EpigeneticsAnalyzer_ChromHmm_Tests).Assembly
            .GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Epigenetics." + resource)!;
        using var reader = new StreamReader(stream);
        var rows = new List<string[]>();
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
            if (!line.StartsWith('#'))
                rows.Add(line.Split('\t'));
        return rows;
    }

    private static ChromHmmModel Model(string tag) => tag == "15" ? ChromHmmModel.Roadmap15CoreMarks : ChromHmmModel.Roadmap18CoreK27ac;

    private static List<IReadOnlyList<int>> Bins(string tag)
    {
        string field = LoadRows("chromhmm_decode_oracle.tsv").Single(r => r[0] == "bins" && r[1] == tag)[2];
        return field.Split(',').Select(b => (IReadOnlyList<int>)b.Select(c => c - '0').ToArray()).ToList();
    }

    #region Embedded Roadmap models

    // Roadmap labelmap_15_coreMarks.tab / labelmap_18_core_K27ac.tab; header of the verbatim model files "15 5 E ..." / "18 6 E ...".
    [Test]
    public void RoadmapModels_HaveRoadmapShapeAndMnemonics()
    {
        var m15 = ChromHmmModel.Roadmap15CoreMarks;
        var m18 = ChromHmmModel.Roadmap18CoreK27ac;
        Assert.That(m15.StateCount, Is.EqualTo(15));
        Assert.That(m15.MarkNames, Is.EqualTo(new[] { "H3K27me3", "H3K36me3", "H3K4me1", "H3K4me3", "H3K9me3" }));
        Assert.That(m15.StateNames[0], Is.EqualTo("TssA"));
        Assert.That(m15.StateNames[14], Is.EqualTo("Quies"));
        Assert.That(m18.StateCount, Is.EqualTo(18));
        Assert.That(m18.MarkNames, Is.EqualTo(new[] { "H3K27ac", "H3K27me3", "H3K36me3", "H3K4me1", "H3K4me3", "H3K9me3" }));
        Assert.That(m18.StateNames[11], Is.EqualTo("ZNF/Rpts"));
        Assert.That(m18.StateNames[17], Is.EqualTo("Quies"));
    }

    // Values read from the published files: emissions_15_coreMarks.txt row 1_TssA (H3K4me3 0.9287046167201596) and
    // emissions_18_core_K27ac.txt row 1_TssA (H3K27ac 0.9539056595448477); model_15 transitionprobs 1 1 = 0.8012613146505628.
    [Test]
    public void RoadmapModels_EmissionAndTransitionValuesMatchPublishedFiles()
    {
        var m15 = ChromHmmModel.Roadmap15CoreMarks;
        int k4me3 = m15.MarkNames.ToList().IndexOf("H3K4me3");
        Assert.That(m15.GetEmissionProbability(0, k4me3), Is.EqualTo(0.9287046167201596).Within(1e-15));
        Assert.That(m15.GetTransitionProbability(0, 0), Is.EqualTo(0.8012613146505628).Within(1e-15));
        var m18 = ChromHmmModel.Roadmap18CoreK27ac;
        Assert.That(m18.GetEmissionProbability(0, m18.MarkNames.ToList().IndexOf("H3K27ac")), Is.EqualTo(0.9539056595448477).Within(1e-15));
    }

    [Test]
    public void RoadmapModels_TransitionRowsSumToOne_StationaryIsFixedPoint()
    {
        foreach (var m in new[] { ChromHmmModel.Roadmap15CoreMarks, ChromHmmModel.Roadmap18CoreK27ac })
        {
            var pi = m.StationaryDistribution();
            Assert.That(pi.Sum(), Is.EqualTo(1.0).Within(1e-12));
            for (int i = 0; i < m.StateCount; i++)
            {
                double row = Enumerable.Range(0, m.StateCount).Sum(j => m.GetTransitionProbability(i, j));
                Assert.That(row, Is.EqualTo(1.0).Within(1e-9));
            }

            for (int j = 0; j < m.StateCount; j++)
            {
                double next = Enumerable.Range(0, m.StateCount).Sum(i => pi[i] * m.GetTransitionProbability(i, j));
                Assert.That(next, Is.EqualTo(pi[j]).Within(1e-12));
            }
        }
    }

    // numpy.linalg.eig of T^T for the 18-state model: Quies 0.5886 (4 d.p.), TxWk 0.1098, ReprPCWk 0.1000.
    [Test]
    public void Roadmap18_StationaryDistribution_MatchesEigenvector()
    {
        var m = ChromHmmModel.Roadmap18CoreK27ac;
        var pi = m.StationaryDistribution();
        Assert.That(pi[17], Is.EqualTo(0.5886).Within(5e-5));
        Assert.That(pi[5], Is.EqualTo(0.1098).Within(5e-5));
        Assert.That(pi[16], Is.EqualTo(0.1000).Within(5e-5));
    }

    [Test]
    public void Parse_RejectsMalformedModels()
    {
        Assert.Throws<FormatException>(() => ChromHmmModel.Parse(new StringReader("not a model")));
        Assert.Throws<FormatException>(() => ChromHmmModel.Parse(new StringReader("1 1 E 0 1\nprobinit\t1\t1.0\n")));
        Assert.Throws<FormatException>(() => ChromHmmModel.Parse(new StringReader("1 1 E 0 1\nprobinit\t1\t1.0\n")));   // incomplete
        Assert.Throws<ArgumentNullException>(() => ChromHmmModel.Parse(null!));
    }

    [Test]
    public void Parse_MinimalModel_DecodesStates()
    {
        // 2 states, 1 mark: state 1 emits the mark with 0.9, state 2 with 0.1; sticky transitions.
        const string model = """
            2 1 E 0 1
            probinit	1	0.5
            probinit	2	0.5
            transitionprobs	1	1	0.9
            transitionprobs	1	2	0.1
            transitionprobs	2	1	0.1
            transitionprobs	2	2	0.9
            emissionprobs	1	0	M	0	0.1
            emissionprobs	1	0	M	1	0.9
            emissionprobs	2	0	M	0	0.9
            emissionprobs	2	0	M	1	0.1
            """;
        var m = ChromHmmModel.Parse(new StringReader(model));
        Assert.That(m.StateNames, Is.EqualTo(new[] { "E1", "E2" }));
        var bins = new IReadOnlyList<int>[] { new[] { 1 }, new[] { 1 }, new[] { 0 }, new[] { 0 }, new[] { 0 } };
        Assert.That(m.DecodeStates(bins), Is.EqualTo(new[] { 0, 0, 1, 1, 1 }));
        Assert.That(m.DecodeStates([]), Is.Empty);
    }

    #endregion

    #region Posterior decoding / segmentation vs ChromHMM.jar

    [TestCase("15")]
    [TestCase("18")]
    public void DecodeStates_MatchesChromHmmStateByLine(string tag)
    {
        int[] expected = LoadRows("chromhmm_decode_oracle.tsv").Single(r => r[0] == "states" && r[1] == tag)[2]
            .Split(',').Select(s => int.Parse(s, CultureInfo.InvariantCulture) - 1).ToArray();
        int[] actual = Model(tag).DecodeStates(Bins(tag));
        Assert.That(actual, Is.EqualTo(expected));
        Assert.That(actual.Distinct().Count(), Is.GreaterThanOrEqualTo(10), "fixture must exercise many states");
    }

    // ChromHMM prints posteriors to 4 decimals (|rounding| <= 5e-5).
    [TestCase("15")]
    [TestCase("18")]
    public void Posterior_MatchesChromHmmPrintPosterior(string tag)
    {
        var post = Model(tag).Posterior(Bins(tag));
        var rows = LoadRows("chromhmm_decode_oracle.tsv").Where(r => r[0] == "post" && r[1] == tag).ToList();
        Assert.That(post.Length, Is.EqualTo(rows.Count));
        foreach (var r in rows)
        {
            int t = int.Parse(r[2], CultureInfo.InvariantCulture);
            double[] expected = r[3].Split(' ').Select(v => double.Parse(v, CultureInfo.InvariantCulture)).ToArray();
            Assert.That(post[t].Sum(), Is.EqualTo(1.0).Within(1e-12));
            for (int s = 0; s < expected.Length; s++)
                Assert.That(post[t][s], Is.EqualTo(expected[s]).Within(5.1e-5), $"bin {t} state {s + 1}");
        }
    }

    [TestCase("15")]
    [TestCase("18")]
    public void SegmentChromatinStates_MatchesChromHmmSegmentsBed(string tag)
    {
        var expected = LoadRows("chromhmm_decode_oracle.tsv").Where(r => r[0] == "seg" && r[1] == tag)
            .Select(r => (Start: int.Parse(r[2], CultureInfo.InvariantCulture), End: int.Parse(r[3], CultureInfo.InvariantCulture),
                State: int.Parse(r[4], CultureInfo.InvariantCulture) - 1)).ToList();
        var segments = EpigeneticsAnalyzer.SegmentChromatinStates(Model(tag), Bins(tag), 200);
        Assert.That(segments.Select(s => (s.Start, s.End, State: s.StateIndex)).ToList(), Is.EqualTo(expected));
        Assert.That(segments[0].StateName, Is.EqualTo(Model(tag).StateNames[segments[0].StateIndex]));
    }

    [Test]
    public void Decoding_RejectsMalformedBins()
    {
        var m = ChromHmmModel.Roadmap18CoreK27ac;
        Assert.Throws<ArgumentException>(() => m.DecodeStates([new[] { 0, 1 }]));
        Assert.Throws<ArgumentOutOfRangeException>(() => m.DecodeStates([new[] { 0, 0, 0, 0, 0, 3 }]));
        Assert.Throws<ArgumentException>(() => m.LocusPosterior([0, 1]));
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.SegmentChromatinStates(m, [], 0));
    }

    #endregion

    #region Single-locus Roadmap call

    // Hand-evaluated from emissions_18_core_K27ac.txt with the model's stationary prior (numpy, independent of the C# code):
    // K4me3 alone -> TssFlnk, K4me3+K27ac -> TssA, K4me1+K27ac -> EnhA1, K4me1 alone -> EnhWk, K36me3 -> Tx,
    // K27me3 -> ReprPC, K4me3+K27me3 -> TssBiv, K4me1+K27me3 -> EnhBiv, K36me3+K9me3 -> ZNF/Rpts, none -> Quies.
    [TestCase(1, 0, 0, 0, 0, 0, "TssFlnk", ChromatinState.ActivePromoter)]
    [TestCase(1, 0, 1, 0, 0, 0, "TssA", ChromatinState.ActivePromoter)]
    [TestCase(0, 1, 1, 0, 0, 0, "EnhA1", ChromatinState.ActiveEnhancer)]
    [TestCase(0, 1, 0, 0, 0, 0, "EnhWk", ChromatinState.WeakEnhancer)]
    [TestCase(0, 0, 0, 1, 0, 0, "Tx", ChromatinState.Transcribed)]
    [TestCase(0, 0, 0, 0, 1, 0, "ReprPC", ChromatinState.Repressed)]
    [TestCase(1, 0, 0, 0, 1, 0, "TssBiv", ChromatinState.BivalentPromoter)]
    [TestCase(0, 1, 0, 0, 1, 0, "EnhBiv", ChromatinState.BivalentEnhancer)]
    [TestCase(0, 0, 0, 1, 0, 1, "ZNF/Rpts", ChromatinState.ZnfRepeats)]
    [TestCase(0, 0, 0, 0, 0, 0, "Quies", ChromatinState.LowSignal)]
    public void PredictRoadmapChromatinState_MatchesModelArgmax(
        int k4me3, int k4me1, int k27ac, int k36me3, int k27me3, int k9me3, string mnemonic, ChromatinState collapsed)
    {
        var call = EpigeneticsAnalyzer.PredictRoadmapChromatinState(k4me3, k4me1, k27ac, k36me3, k27me3, k9me3, presenceThreshold: 0.5);
        Assert.That(call.Mnemonic, Is.EqualTo(mnemonic));
        Assert.That(call.State, Is.EqualTo(collapsed));
        Assert.That(call.Posterior, Is.InRange(0.0, 1.0));
        Assert.That(ChromHmmModel.Roadmap18CoreK27ac.StateNames[call.StateIndex], Is.EqualTo(mnemonic));
    }

    // Context-free posterior == emission likelihood x prior, normalised: recompute independently from the public model.
    [Test]
    public void LocusPosterior_EqualsNormalisedPriorTimesEmissions_ForAllPriors()
    {
        var m = ChromHmmModel.Roadmap18CoreK27ac;
        int[] obs = [1, 0, 1, 1, 0, 0];
        foreach (var prior in Enum.GetValues<EpigeneticsAnalyzer.ChromHmmPrior>())
        {
            var pi = m.StationaryDistribution();
            double[] raw = Enumerable.Range(0, m.StateCount).Select(s =>
            {
                double pr = prior switch
                {
                    EpigeneticsAnalyzer.ChromHmmPrior.Stationary => pi[s],
                    EpigeneticsAnalyzer.ChromHmmPrior.Initial => m.GetInitialProbability(s),
                    _ => 1.0 / m.StateCount
                };
                double lik = 1;
                for (int k = 0; k < obs.Length; k++)
                    lik *= obs[k] == 1 ? m.GetEmissionProbability(s, k) : 1 - m.GetEmissionProbability(s, k);
                return pr * lik;
            }).ToArray();
            double total = raw.Sum();
            double[] post = m.LocusPosterior(obs, prior);
            for (int s = 0; s < raw.Length; s++)
                Assert.That(post[s], Is.EqualTo(raw[s] / total).Within(1e-9 * Math.Max(1, raw[s] / total)));
        }
    }

    // The missing code (2) contributes probability 1, i.e. the mark is summed out: unnormalised posterior with H3K27ac missing =
    // unnormalised(H3K27ac=0) + unnormalised(H3K27ac=1), recomputed here from the public model parameters.
    [Test]
    public void LocusPosterior_MissingMark_IsMarginalised()
    {
        var m = ChromHmmModel.Roadmap18CoreK27ac;
        var pi = m.StationaryDistribution();
        int[] rest = [0, 0, 1, 0, 0];   // marks 1..5 (H3K27me3 absent ... ) fixed, mark 0 (H3K27ac) varies
        double[] raw = new double[m.StateCount];
        for (int s = 0; s < raw.Length; s++)
        {
            double lik = 1;
            for (int k = 1; k < 6; k++)
                lik *= rest[k - 1] == 1 ? m.GetEmissionProbability(s, k) : 1 - m.GetEmissionProbability(s, k);
            raw[s] = pi[s] * lik;    // sum over H3K27ac in {0,1} of its emission = 1
        }

        double total = raw.Sum();
        double[] post = m.LocusPosterior([2, .. rest]);
        for (int s = 0; s < raw.Length; s++)
            Assert.That(post[s], Is.EqualTo(raw[s] / total).Within(1e-9));
    }

    // Conformance of the nine-class mark-signature table (PredictChromatinState) with the published 18-state model: over all 64
    // binary patterns of the six marks the collapsed model argmax (stationary prior, numpy-evaluated independently) agrees with the
    // table on 39 patterns and differs on 25 (e.g. any H3K9me3 co-occurring with H3K36me3/H3K4me3 -> ZNF/Rpts; H3K27ac alone ->
    // EnhA2; H3K4me1 + H3K36me3 -> genic enhancer). The table is therefore a summary of the Roadmap mnemonic signatures, not the model.
    [Test]
    public void SignatureTable_AgreesWithRoadmap18Model_On39Of64Patterns()
    {
        int agree = 0;
        for (int mask = 0; mask < 64; mask++)
        {
            double V(int bit) => (mask >> bit & 1) == 1 ? 0.9 : 0.0;
            var model = EpigeneticsAnalyzer.PredictRoadmapChromatinState(V(0), V(1), V(2), V(3), V(4), V(5)).State;
            var table = EpigeneticsAnalyzer.PredictChromatinState(V(0), V(1), V(2), V(3), V(4), V(5), method: EpigeneticsAnalyzer.ChromatinStateMethod.SignatureTable);
            if (model == table) agree++;
        }

        Assert.That(agree, Is.EqualTo(39));
    }

    // H3K9me3 alone is a near tie in the model (posterior ZNF/Rpts 0.441224 vs Het 0.415614, numpy), which the single-locus table
    // resolves as Heterochromatin (Nicetto 2019); the model call is ZNF/Rpts.
    [Test]
    public void K9me3Alone_ModelPosteriorIsNearTieBetweenZnfRptsAndHet()
    {
        var m = ChromHmmModel.Roadmap18CoreK27ac;
        double[] post = m.LocusPosterior([0, 0, 0, 0, 0, 1]);
        Assert.That(post[11], Is.EqualTo(0.4412236947197131).Within(1e-9));    // ZNF/Rpts
        Assert.That(post[12], Is.EqualTo(0.41561409366115937).Within(1e-9));   // Het
        Assert.That(EpigeneticsAnalyzer.PredictChromatinState(0, 0, 0, 0, 0, 0.9, method: EpigeneticsAnalyzer.ChromatinStateMethod.SignatureTable), Is.EqualTo(ChromatinState.Heterochromatin));
        Assert.That(EpigeneticsAnalyzer.PredictChromatinState(0, 0, 0, 0, 0, 0.9), Is.EqualTo(ChromatinState.ZnfRepeats), "default = Roadmap18 model");
    }

    [Test]
    public void CollapseRoadmap18Mnemonic_CoversEveryModelState_AndRejectsOthers()
    {
        foreach (string name in ChromHmmModel.Roadmap18CoreK27ac.StateNames)
            Assert.DoesNotThrow(() => EpigeneticsAnalyzer.CollapseRoadmap18Mnemonic(name), name);
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CollapseRoadmap18Mnemonic("TxFlnk"));   // a 15-state-only mnemonic
    }

    #endregion

    #region Binarization vs BinarizeSignal

    private static int[] ParseInts(string s) => s.Split(',').Select(v => int.Parse(v, CultureInfo.InvariantCulture)).ToArray();

    private static (int[] Counts, int[]? Control, string Expected, string Args) Case(string name, string mark)
    {
        var r = LoadRows("chromhmm_binarize_oracle.tsv").Single(x => x[0] == name && x[2] == mark);
        return (ParseInts(r[3]), r[4] == "-" ? null : ParseInts(r[4]), r[5], r[1]);
    }

    private static string Run(string name, string mark)
    {
        var (counts, control, _, _) = Case(name, mark);
        int[] b = name switch
        {
            "a" => EpigeneticsAnalyzer.BinarizeReadCounts(counts),
            "b" => EpigeneticsAnalyzer.BinarizeReadCounts(counts, control, flankWidthControl: 3, pseudocountControl: 2),
            "c" => EpigeneticsAnalyzer.BinarizeReadCounts(counts, null, 0.001, strictThreshold: true, foldThreshold: 3, signalThreshold: 6),
            "d" => EpigeneticsAnalyzer.BinarizeReadCounts(counts, control, 0.01, foldThreshold: 2.5, signalThreshold: 3),
            "d1" => EpigeneticsAnalyzer.BinarizeReadCounts(counts, control, 0.01),
            "d2" => EpigeneticsAnalyzer.BinarizeReadCounts(counts, control, 0.01, foldThreshold: 2.5),
            "d3" => EpigeneticsAnalyzer.BinarizeReadCounts(counts, control, 0.01, signalThreshold: 3),
            "e" => EpigeneticsAnalyzer.BinarizeReadCounts(counts, null, 0.05),
            "lo" => EpigeneticsAnalyzer.BinarizeReadCounts(counts),
            _ => throw new ArgumentException(name)
        };
        return string.Concat(b);
    }

    [Test]
    public void BinarizeReadCounts_MatchesChromHmmBinarizeSignal_AllCasesAndMarks()
    {
        var rows = LoadRows("chromhmm_binarize_oracle.tsv");
        Assert.That(rows.Count, Is.EqualTo(34));
        foreach (var r in rows)
            Assert.That(Run(r[0], r[2]), Is.EqualTo(r[5]), $"case {r[0]} ({r[1]}) mark {r[2]}");
    }

    // Ties the three behaviours the oracle established: missing -1 -> 2, all-zero mark -> never present,
    // a mark with a Poisson mean far below the tail probability still needs >= 1 read.
    [Test]
    public void BinarizeReadCounts_MissingZeroAndTinyLambda()
    {
        Assert.That(string.Concat(EpigeneticsAnalyzer.BinarizeReadCounts([0, 0, 0, 0])), Is.EqualTo("0000"));
        Assert.That(EpigeneticsAnalyzer.BinarizeReadCounts([-1, 0, 20, 0]), Is.EqualTo(new[] { 2, 0, 1, 0 }));
        var lo = Case("lo", "MA");
        int[] b = EpigeneticsAnalyzer.BinarizeReadCounts(lo.Counts);
        Assert.That(b.Sum(), Is.EqualTo(1));
        Assert.That(b[500], Is.EqualTo(1));
    }

    // scipy.stats.poisson.sf(k-1, 2.0): k=9 -> 2.374e-4 (>= 1e-4), k=10 -> 4.650e-5 (< 1e-4); so for a global mean of 2.0 reads
    // per bin the threshold t = max{k : P(X >= k) >= 1e-4} = 9 and a bin is present iff it holds >= 9 reads (= ChromHMM.jar).
    [Test]
    public void BinarizeReadCounts_ThresholdIsLargestCountWithTailAtLeastP()
    {
        var counts = new int[100];
        counts[0] = 8; counts[1] = 9; counts[2] = 183;   // total 200 reads -> lambda 2.0
        var b = EpigeneticsAnalyzer.BinarizeReadCounts(counts);
        Assert.That(b[0], Is.EqualTo(0));
        Assert.That(b[1], Is.EqualTo(1));
        Assert.That(b[2], Is.EqualTo(1));
        // strict (P(X >= count) < p): 9 reads has tail 2.374e-4 >= 1e-4 -> absent; 10 reads (4.65e-5) -> present.
        counts[1] = 9; counts[2] = 10; counts[3] = 174;
        var strict = EpigeneticsAnalyzer.BinarizeReadCounts(counts, strictThreshold: true);
        Assert.That(strict[1], Is.EqualTo(0));
        Assert.That(strict[2], Is.EqualTo(1));
    }

    [Test]
    public void BinarizeReadCounts_RejectsInvalidInput()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.BinarizeReadCounts([1, 2], null, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.BinarizeReadCounts([1, 2], null, 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.BinarizeReadCounts([-2, 2]));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.BinarizeReadCounts([1, 2], [1]));
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.BinarizeReadCounts([1, 2], [1, 2], flankWidthControl: -1));
        Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.BinarizeReadCounts(null!));
    }

    #endregion

    // numpy decode of the 15-state Roadmap model, stationary prior: no mark -> state 15 (Quies) 0.7264289318774744.
    [Test]
    public void DecodeLocus_IsArgMaxOfLocusPosterior()
    {
        var model = EpigeneticsAnalyzer.ChromHmmModel.Roadmap15CoreMarks;
        int[] observation = [0, 0, 0, 0, 0];

        var (state, posterior) = model.DecodeLocus(observation);

        double[] all = model.LocusPosterior(observation);
        Assert.Multiple(() =>
        {
            Assert.That(state, Is.EqualTo(14));
            Assert.That(posterior, Is.EqualTo(0.7264289318774744).Within(1e-9));
            Assert.That(posterior, Is.EqualTo(all.Max()));
        });
    }
}
