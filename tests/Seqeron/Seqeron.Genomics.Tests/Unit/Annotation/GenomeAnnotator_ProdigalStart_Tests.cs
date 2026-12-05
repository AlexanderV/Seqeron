using System.Globalization;
using Seqeron.Genomics.Annotation;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

/// <summary>
/// ANNOT-GENE-001 (B11 A2): genome-trained Prodigal RBS / start model (Hyatt et al. 2010, BMC Bioinformatics 11:119).
/// Oracle: the Prodigal V2.6.3 binary run on E. coli K-12 MG1655 (U00096.2) nt 1..150000 — its binary training file
/// (<c>-t</c>: rbs_wt[28], type_wt[3]) and its <c>-f gff</c> gene set (see docs/Evidence/ANNOT-GENE-001-Evidence.md).
/// </summary>
[TestFixture]
[Category("Annotation")]
[Category("GenePrediction")]
public class GenomeAnnotator_ProdigalStart_Tests
{
    private static readonly Lazy<string> Genome = new(() => Resource("ecoli_U00096.2_1-150000.txt").Trim());
    private static readonly Lazy<RbsModel> Model = new(() => GenomeAnnotator.TrainRbsModel(Genome.Value));

    private static readonly Lazy<string> BGenome = new(() => Resource("bfragilis_CP069563.1_1-150000.txt").Trim());
    private static readonly Lazy<RbsModel> BModel = new(() => GenomeAnnotator.TrainRbsModel(BGenome.Value));
    private static readonly Lazy<string> SalmonellaGenome = new(() => Resource("salmonella_AL513382.1_1-150000.txt").Trim());

    private static string Resource(string file)
    {
        string name = "Seqeron.Genomics.Tests.TestData.Prodigal." + file;
        using var stream = typeof(GenomeAnnotator_ProdigalStart_Tests).Assembly.GetManifestResourceStream(name)
            ?? throw new InvalidOperationException($"Embedded oracle '{name}' not found.");
        using var reader = new StreamReader(stream);
        return reader.ReadToEnd();
    }

    private static IEnumerable<string[]> OracleRows(string file) =>
        Resource(file).Split('\n').Where(l => l.Length > 0 && l[0] != '#').Select(l => l.TrimEnd('\r').Split('\t'));

    private static List<(int begin, int end, char strand)> OracleGenes() =>
        OracleRows("prodigal_slice_genes.tsv").Select(f => (int.Parse(f[0]), int.Parse(f[1]), f[2][0])).ToList();

    private static (int stop, char strand) StopKey(int begin, int end, char strand) => (strand == '+' ? end : begin, strand);

    #region Training = Prodigal training file

    [Test]
    public void TrainRbsModel_Weights_EqualProdigalTrainingFile()
    {
        var rows = OracleRows("prodigal_slice_model.tsv").ToList();
        var rbs = rows.Where(r => r[0] == "rbs").Select(r => double.Parse(r[2], CultureInfo.InvariantCulture)).ToArray();
        var type = rows.Where(r => r[0] == "type").Select(r => double.Parse(r[2], CultureInfo.InvariantCulture)).ToArray();

        Assert.That(Model.Value.BinWeights, Has.Count.EqualTo(28));
        for (int i = 0; i < 28; i++)
            Assert.That(Model.Value.BinWeights[i], Is.EqualTo(rbs[i]).Within(1e-9), $"rbs_wt[{i}]");
        for (int i = 0; i < 3; i++)
            Assert.That(Model.Value.StartTypeWeights[i], Is.EqualTo(type[i]).Within(1e-9), $"type_wt[{i}]");
        Assert.That(Model.Value.UsesShineDalgarno, Is.True);
    }

    [Test]
    public void TrainRbsModel_BinFrequencies_AreDistributions()
    {
        Assert.That(Model.Value.BinFrequencyInGenes.Sum(), Is.EqualTo(1.0).Within(1e-9));
        Assert.That(Model.Value.BinFrequencyBackground.Sum(), Is.EqualTo(1.0).Within(1e-9));
        Assert.That(Model.Value.TypeFrequencyInGenes.Sum(), Is.EqualTo(1.0).Within(1e-9));
        // Strong SD (AGGAGG, 5-10 nt spacer = bin 27) is enriched in real starts over the background.
        Assert.That(Model.Value.BinWeights[27], Is.GreaterThan(3.0));
    }

    [Test]
    public void TrainRbsModel_ShortSequence_Throws() =>
        Assert.Throws<ArgumentException>(() => GenomeAnnotator.TrainRbsModel(new string('A', 19999)));

    // R3-1: case normalisation is the canonical ASCII-only SequenceCase: a non-ASCII character whose Unicode case
    // mapping lands on an ASCII letter (U+0131, U+017F, U+212A Kelvin sign, U+0130) is an unknown base exactly
    // like '?', and ASCII case / U are still folded.
    [TestCase('ı')]
    [TestCase('ſ')]
    [TestCase('K')]
    [TestCase('İ')]
    public void CaseFolding_NonAsciiFoldingCharacter_IsAnUnknownBase(char c)
    {
        Assert.That(ProdigalEngine.Encode("AG" + c + "T").F, Is.EqualTo(ProdigalEngine.Encode("AG?T").F));
        Assert.That(Model.Value.MotifWeight("AGG" + c + "G", 0), Is.EqualTo(Model.Value.MotifWeight("AGG?G", 0)));
        Assert.That(ProdigalEngine.Encode("agtu").F, Is.EqualTo(ProdigalEngine.Encode("AGTT").F));
        Assert.That(Model.Value.MotifWeight("aggagg", 0), Is.EqualTo(Model.Value.MotifWeight("AGGAGG", 0)));
    }

    #endregion

    #region Non-Shine-Dalgarno genome (Prodigal train_starts_nonsd) = Prodigal V2.6.3 on Bacteroides fragilis

    private static List<(int begin, int end, char strand)> BacteroidesOracleGenes() =>
        OracleRows("bfragilis_slice_genes.tsv").Select(f => (int.Parse(f[0]), int.Parse(f[1]), f[2][0])).ToList();

    [Test]
    public void TrainRbsModel_NonSdGenome_WeightsEqualProdigalTrainingFile()
    {
        var rows = OracleRows("bfragilis_slice_model.tsv").ToList();
        double V(string s) => double.Parse(s, CultureInfo.InvariantCulture);
        var model = BModel.Value;

        Assert.That(model.UsesShineDalgarno, Is.False, "uses_sd of the Prodigal training file is 0");
        foreach (var r in rows.Where(r => r[0] == "rbs"))
            Assert.That(model.BinWeights[int.Parse(r[1])], Is.EqualTo(V(r[2])).Within(1e-9), $"rbs_wt[{r[1]}]");
        foreach (var r in rows.Where(r => r[0] == "type"))
            Assert.That(model.StartTypeWeights[int.Parse(r[1])], Is.EqualTo(V(r[2])).Within(1e-9), $"type_wt[{r[1]}]");
        Assert.That(model.NoMotifWeight, Is.EqualTo(V(rows.Single(r => r[0] == "nomot")[1])).Within(1e-9), "no_mot");

        // every motif weight of the file; all motifs not listed are -4 in Prodigal's file
        var listed = rows.Where(r => r[0] == "mot").ToDictionary(r => (r[1], int.Parse(r[2])), r => V(r[3]));
        Assert.That(listed, Has.Count.EqualTo(26));
        int compared = 0;
        for (int len = 3; len <= 6; len++)
            for (int spacer = 0; spacer < 4; spacer++)
                for (int ndx = 0; ndx < 1 << (2 * len); ndx++)
                {
                    // Prodigal's motif index: base k in bits 2k..2k+1 with A=0, G=1, C=2, T=3
                    string motif = string.Concat(Enumerable.Range(0, len).Select(k => "AGCT"[(ndx >> (2 * k)) & 3]));
                    double expected = listed.TryGetValue((motif, spacer), out double w) ? w : -4.0;
                    Assert.That(model.MotifWeight(motif, spacer), Is.EqualTo(expected).Within(1e-9), $"mot_wt {motif}/{spacer}");
                    compared++;
                }
        Assert.That(compared, Is.EqualTo(4 * (64 + 256 + 1024 + 4096)));
    }

    [Test]
    public void PredictGenes_NonSdGenome_DynamicProgramming_GeneSetIdenticalToProdigal()
    {
        var expected = BacteroidesOracleGenes();
        var genes = GenomeAnnotator.PredictGenes(BGenome.Value, 30, "g", StartSelection.ProdigalDynamicProgramming)
            .Select(g => (begin: g.Start + 1, end: g.End, strand: g.Strand)).ToList();

        Assert.That(expected, Has.Count.EqualTo(129));
        Assert.That(genes, Is.EqualTo(expected), "no model given: trained on the genome, non-SD branch (no NotSupportedException)");
        Assert.That(GenomeAnnotator.PredictGenes(BGenome.Value, 30, "g", StartSelection.ProdigalDynamicProgramming, BModel.Value)
            .Select(g => (begin: g.Start + 1, end: g.End, strand: g.Strand)), Is.EqualTo(expected));
    }

    [Test]
    public void PredictGenes_NonSdGenome_ProdigalScore_StartsAgreeWithProdigal_BetterThanLongestOrf()
    {
        var oracle = BacteroidesOracleGenes().ToDictionary(g => StopKey(g.begin, g.end, g.strand));
        int Agree(StartSelection mode, out int shared)
        {
            var mine = GenomeAnnotator.PredictGenes(BGenome.Value, 30, "g", mode, BModel.Value)
                .Select(g => (begin: g.Start + 1, end: g.End, strand: g.Strand))
                .ToDictionary(g => StopKey(g.begin, g.end, g.strand));
            var common = oracle.Keys.Where(mine.ContainsKey).ToList();
            shared = common.Count;
            return common.Count(k => mine[k] == oracle[k]);
        }

        int scoreAgree = Agree(StartSelection.ProdigalScore, out int shared);
        int longestAgree = Agree(StartSelection.LongestOrf, out _);
        Assert.That(shared, Is.EqualTo(126));
        Assert.That(scoreAgree, Is.EqualTo(123), "Prodigal-score start selection: 123 of 126 stop-shared genes");
        Assert.That(longestAgree, Is.EqualTo(99), "longest-ORF rule: 99 of 126");
    }

    [Test]
    public void TrainRbsModel_FromGenes_NonSdGenome_TrainsMotifModel()
    {
        var genes = GenomeAnnotator.PredictGenes(BGenome.Value, 30, "g", StartSelection.ProdigalDynamicProgramming).ToList();
        var model = GenomeAnnotator.TrainRbsModel(BGenome.Value, genes);

        Assert.That(model.UsesShineDalgarno, Is.False);
        Assert.That(model.NoMotifWeight, Is.InRange(-4.0, 4.0));
        Assert.That(model.StartTypeWeights, Has.All.InRange(-4.0, 4.0));
        Assert.That(model.StartTypeWeights[0], Is.GreaterThan(0.0), "ATG enriched among the real starts");
        // the AAAAA-like upstream motif family is the one Prodigal's own trainer weights highest as well
        Assert.That(model.MotifWeight("AAAAA", 0), Is.GreaterThan(0.0));
    }

    [Test]
    public void RbsModel_ShineDalgarnoGenome_HasNoMotifModel()
    {
        Assert.That(Model.Value.UsesShineDalgarno, Is.True);
        Assert.That(Model.Value.NoMotifWeight, Is.EqualTo(0.0));
        Assert.That(Model.Value.MotifWeight("AGGAG", 0), Is.EqualTo(0.0));
    }

    [TestCase("AG", 0)]
    [TestCase("AGGAGGA", 0)]
    [TestCase("AGGAG", -1)]
    [TestCase("AGGAG", 4)]
    public void RbsModel_MotifWeight_RejectsInvalidArguments(string motif, int spacer) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => _ = Model.Value.MotifWeight(motif, spacer));

    [Test]
    public void RbsModel_MotifWeight_NullMotif_Throws() =>
        Assert.Throws<ArgumentNullException>(() => _ = Model.Value.MotifWeight(null!, 0));

    #endregion

    #region Shine-Dalgarno usage decision (Prodigal determine_sd_usage)

    // rbs_wt[0] >= 0 -> no SD; else no SD when none of bins 13/15/16 reaches 1 and (rbs_wt[0] >= -0.5 or none of bins 22/24/27 reaches 2).
    private static double[] Bins(double b0, double b13 = 0, double b15 = 0, double b16 = 0, double b22 = 0, double b24 = 0, double b27 = 0)
    {
        var w = new double[28];
        w[0] = b0; w[13] = b13; w[15] = b15; w[16] = b16; w[22] = b22; w[24] = b24; w[27] = b27;
        return w;
    }

    private static IEnumerable<TestCaseData> SdDecisionTable()
    {
        yield return new TestCaseData(Bins(0.0, b27: 3), false).SetName("bin0 = 0 -> no SD even with a strong bin");
        yield return new TestCaseData(Bins(0.2, b16: 3), false).SetName("bin0 > 0 -> no SD");
        yield return new TestCaseData(Bins(-0.1, b27: 3), false).SetName("bin0 >= -0.5 and no bin 13/15/16 >= 1 -> no SD even with bin 27 = 3");
        yield return new TestCaseData(Bins(-0.6, b27: 3), true).SetName("bin0 < -0.5 and strong bin 27 -> SD");
        yield return new TestCaseData(Bins(-2.0), false).SetName("nothing enriched -> no SD");
        yield return new TestCaseData(Bins(-1.0, b13: 1.0), true).SetName("bin 13 = 1.0 reaches the threshold -> SD");
        yield return new TestCaseData(Bins(-1.0, b13: 0.99), false).SetName("bin 13 just below 1 and no bin >= 2 -> no SD");
        yield return new TestCaseData(Bins(-1.0, b15: 1.0), true).SetName("bin 15 = 1.0 -> SD");
        yield return new TestCaseData(Bins(-1.0, b16: 1.0), true).SetName("bin 16 = 1.0 -> SD");
        yield return new TestCaseData(Bins(-0.4, b22: 3), false).SetName("bin0 >= -0.5 and only bin 22 enriched -> no SD");
        yield return new TestCaseData(Bins(-0.6, b22: 2.0), true).SetName("bin0 < -0.5 and bin 22 = 2.0 -> SD");
        yield return new TestCaseData(Bins(-0.6, b24: 1.99), false).SetName("bin0 < -0.5 and bin 24 just below 2 -> no SD");
        yield return new TestCaseData(Bins(-0.6, b27: 2.0), true).SetName("bin0 < -0.5 and bin 27 = 2.0 -> SD");
    }

    [TestCaseSource(nameof(SdDecisionTable))]
    public void DetermineSdUsage_Table(double[] bins, bool expected) =>
        Assert.That(ProdigalEngine.DetermineSdUsage(bins), Is.EqualTo(expected));

    [Test]
    public void TrainRbsModel_SdDecision_EcoliSalmonellaBacteroidesSlices()
    {
        // Prodigal V2.6.3 `-t` uses_sd of the same 150 kb slices: E. coli 1, S. enterica 1, B. fragilis 0
        // (full genomes: E. coli K-12 1, S. enterica Typhi CT18 1, B. fragilis chromosome 0 — see the Evidence file).
        var table = new (string name, RbsModel model, bool uses)[]
        {
            ("E. coli K-12 MG1655 1..150000", Model.Value, true),
            ("S. enterica Typhi CT18 1..150000", GenomeAnnotator.TrainRbsModel(SalmonellaGenome.Value), true),
            ("B. fragilis chromosome 1..150000", BModel.Value, false),
        };
        foreach (var (name, model, uses) in table)
        {
            Assert.That(model.UsesShineDalgarno, Is.EqualTo(uses), name);
            Assert.That(ProdigalEngine.DetermineSdUsage(model.BinWeights), Is.EqualTo(uses), name + " (rule applied to the trained bins)");
        }
        Assert.That(GenomeAnnotator.TrainRbsModel(SalmonellaGenome.Value).BinWeights[22], Is.EqualTo(3.1423535589295093).Within(1e-9), "S. enterica rbs_wt[22] (Prodigal -t)");
    }

    #endregion

    #region PredictGenes(..., model) explicit-model overload and the 20 000 nt guard

    [Test]
    public void PredictGenes_ExplicitFullModel_ShortGenome_NeedsNoTraining()
    {
        string window = Genome.Value[..5000];
        foreach (var mode in new[] { StartSelection.ProdigalScore, StartSelection.ProdigalDynamicProgramming })
        {
            var genes = GenomeAnnotator.PredictGenes(window, 30, "g", mode, Model.Value).ToList();
            Assert.That(genes, Is.Not.Empty, mode.ToString());
            Assert.That(genes.All(g => g.Start >= 0 && g.End <= 5000 && g.Strand is '+' or '-'), Is.True, mode.ToString());
        }
    }

    [Test]
    public void PredictGenes_ShortGenomeWithoutModel_Throws_ForBothProdigalModes()
    {
        string window = Genome.Value[..19999];
        foreach (var mode in new[] { StartSelection.ProdigalScore, StartSelection.ProdigalDynamicProgramming })
            Assert.Throws<ArgumentException>(() => GenomeAnnotator.PredictGenes(window, 30, "g", mode).ToList(), mode.ToString());
    }

    [Test]
    public void PredictGenes_GeneSetModel_ShortGenome_StillNeedsGenomeToTrainCodingModel()
    {
        // A model from TrainRbsModel(genome, genes) carries no dicodon coding model: the 20 000 nt guard applies.
        var genes = GenomeAnnotator.PredictGenes(Genome.Value, 30, "g", StartSelection.ProdigalDynamicProgramming, Model.Value).ToList();
        var geneSetModel = GenomeAnnotator.TrainRbsModel(Genome.Value, genes);
        string window = Genome.Value[..19999];

        Assert.Throws<ArgumentException>(() =>
            GenomeAnnotator.PredictGenes(window, 30, "g", StartSelection.ProdigalDynamicProgramming, geneSetModel).ToList());
    }

    [Test]
    public void PredictGenes_Exactly20000Nt_TrainsAndPredicts()
    {
        string window = Genome.Value[..20000];
        Assert.DoesNotThrow(() => GenomeAnnotator.TrainRbsModel(window));
        Assert.That(GenomeAnnotator.PredictGenes(window, 30, "g", StartSelection.ProdigalDynamicProgramming).ToList(), Is.Not.Empty);
        Assert.That(GenomeAnnotator.PredictGenes(window, 30, "g", StartSelection.ProdigalScore).ToList(), Is.Not.Empty);
    }

    [Test]
    public void PredictGenes_ExplicitModelTrainedOnSameGenome_EqualsImplicitTraining()
    {
        var implicitGenes = GenomeAnnotator.PredictGenes(Genome.Value, 30, "g", StartSelection.ProdigalDynamicProgramming).ToList();
        var explicitGenes = GenomeAnnotator.PredictGenes(Genome.Value, 30, "g", StartSelection.ProdigalDynamicProgramming, Model.Value).ToList();
        Assert.That(explicitGenes.Select(g => (g.Start, g.End, g.Strand)), Is.EqualTo(implicitGenes.Select(g => (g.Start, g.End, g.Strand))));
    }

    [Test]
    public void PredictGenes_ExplicitModelOfAnotherGenome_UsesThatModelsWeights()
    {
        // E. coli (SD) model applied to the non-SD Bacteroides slice: still runs, and differs from the genome's own non-SD model.
        var foreign = GenomeAnnotator.PredictGenes(BGenome.Value, 30, "g", StartSelection.ProdigalDynamicProgramming, Model.Value)
            .Select(g => (g.Start, g.End, g.Strand)).ToList();
        var own = GenomeAnnotator.PredictGenes(BGenome.Value, 30, "g", StartSelection.ProdigalDynamicProgramming, BModel.Value)
            .Select(g => (g.Start, g.End, g.Strand)).ToList();
        Assert.That(foreign, Is.Not.Empty);
        Assert.That(foreign, Is.Not.EqualTo(own));
    }

    #endregion

    #region Prodigal gene model (dynamic programming) = Prodigal gff

    [Test]
    public void PredictGenes_ProdigalDynamicProgramming_GeneSetIdenticalToProdigal()
    {
        var expected = OracleGenes();
        var genes = GenomeAnnotator.PredictGenes(Genome.Value, 30, "g", StartSelection.ProdigalDynamicProgramming, Model.Value)
            .Select(g => (begin: g.Start + 1, end: g.End, strand: g.Strand)).ToList();

        Assert.That(expected, Has.Count.EqualTo(129));
        Assert.That(genes, Is.EqualTo(expected));
    }

    #endregion

    #region Start selection among nested starts

    [Test]
    public void PredictGenes_ProdigalScore_StartsAgreeWithProdigal_BetterThanLongestOrf()
    {
        var oracle = OracleGenes().ToDictionary(g => StopKey(g.begin, g.end, g.strand));

        int Agree(StartSelection mode, out int shared)
        {
            var mine = GenomeAnnotator.PredictGenes(Genome.Value, 30, "g", mode, Model.Value)
                .Select(g => (begin: g.Start + 1, end: g.End, strand: g.Strand))
                .ToDictionary(g => StopKey(g.begin, g.end, g.strand));
            var common = oracle.Keys.Where(mine.ContainsKey).ToList();
            shared = common.Count;
            return common.Count(k => mine[k] == oracle[k]);
        }

        int scoreAgree = Agree(StartSelection.ProdigalScore, out int shared);
        int longestAgree = Agree(StartSelection.LongestOrf, out _);

        Assert.That(shared, Is.GreaterThanOrEqualTo(125));
        Assert.That(scoreAgree, Is.EqualTo(126), "Prodigal-score start selection: 126 of 128 stop-shared genes");
        Assert.That(longestAgree, Is.EqualTo(81), "longest-ORF rule: 81 of 128");
    }

    [Test]
    public void PredictGenes_DefaultStartSelection_IsLongestOrf()
    {
        string seq = "AAAA" + "ATG" + "GCT" + "ATG" + string.Concat(Enumerable.Repeat("GCT", 40)) + "TAA" + "CCCC";
        var def = GenomeAnnotator.PredictGenes(seq, 30).ToList();
        var explicitLongest = GenomeAnnotator.PredictGenes(seq, 30, "gene", StartSelection.LongestOrf).ToList();

        Assert.That(def, Has.Count.EqualTo(1));
        Assert.That(def[0].Start, Is.EqualTo(4));
        Assert.That((explicitLongest[0].Start, explicitLongest[0].End), Is.EqualTo((def[0].Start, def[0].End)));
    }

    [Test]
    public void PredictGenes_ProdigalScore_ShortGenome_Throws() =>
        Assert.Throws<ArgumentException>(() => GenomeAnnotator.PredictGenes(
            "ATG" + string.Concat(Enumerable.Repeat("GCT", 40)) + "TAA", 30, "g", StartSelection.ProdigalScore).ToList());

    #endregion

    #region RBS bins (formula-derived, cross-checked with an independent Python port)

    private static string Spaced(string motif, int spacer) => new string('C', 25) + motif + new string('C', spacer) + "ATG";

    [TestCase("AGGAGG", 7, 27, 0)]      // 6-mer score 14, spacer class 0 (5-10 nt)
    [TestCase("AGGAGG", 4, 26, 0)]      // 6-mer, rdis < 5 -> class 1
    [TestCase("AGGAGG", 11, 25, 0)]     // 6-mer, rdis 11-12 -> class 2
    [TestCase("AGGAGG", 13, 10, 0)]     // rdis >= 13 -> class 3
    [TestCase("GGAGG", 7, 24, 0)]       // 5-mer score 12, class 0
    [TestCase("TGGAGT", 7, 16, 0)]      // GGAG: 4-mer score 9, class 0 (Prodigal bins 11/12/16)
    [TestCase("AGTAGG", 7, 13, 19)]     // exact AGG (bin 13) vs 6-mer with one internal mismatch (bin 19)
    [TestCase("TGGAT", 5, 13, 0)]       // GGA: 3-mer score 6, class 0
    public void ClassifyRbsStart_Bins_MatchFormulaTable(string motif, int spacer, int exactBin, int mismatchBin)
    {
        string seq = Spaced(motif, spacer);
        var c = GenomeAnnotator.ClassifyRbsStart(seq, seq.Length - 3);

        Assert.That(c.ExactBin, Is.EqualTo(exactBin));
        Assert.That(c.MismatchBin, Is.EqualTo(mismatchBin));
        Assert.That(c.Bin, Is.EqualTo(Math.Max(exactBin, mismatchBin)), "all-zero weights: higher bin wins the tie");
    }

    [Test]
    public void ClassifyRbsStart_NoMotif_Bin0() =>
        Assert.That(GenomeAnnotator.ClassifyRbsStart(new string('C', 40) + "ATG", 40).Bin, Is.EqualTo(0));

    [Test]
    public void ClassifyRbsStart_ReverseStrand_MirrorsForward()
    {
        string fwd = Spaced("AGGAGG", 7);
        string rev = DnaSequence.GetReverseComplementString(fwd);
        var f = GenomeAnnotator.ClassifyRbsStart(fwd, fwd.Length - 3, '+');
        // Reverse strand: the start codon's first base (on that strand) is the highest forward coordinate of its CAT.
        var r = GenomeAnnotator.ClassifyRbsStart(rev, 2, '-');

        Assert.That(r, Is.EqualTo(f));
    }

    [Test]
    public void ClassifyRbsStart_UsesModelWeights()
    {
        var c = GenomeAnnotator.ClassifyRbsStart(Spaced("AGGAGG", 7), 25 + 6 + 7, '+', Model.Value);

        Assert.That(c.Bin, Is.EqualTo(27));
        Assert.That(c.Weight, Is.EqualTo(Model.Value.BinWeights[27]));
    }

    #endregion

    #region FindRibosomeBindingSites score modes

    [Test]
    public void FindRibosomeBindingSites_LogOdds_ScoreIsBinWeight()
    {
        string seq = Spaced("AGGAGG", 7) + string.Concat(Enumerable.Repeat("GCT", 40)) + "TAA";
        var legacy = GenomeAnnotator.FindRibosomeBindingSites(seq).ToList();
        var logOdds = GenomeAnnotator.FindRibosomeBindingSites(seq, scoreMode: RbsScoreMode.LogOdds, model: Model.Value).ToList();

        Assert.That(legacy.Single().score, Is.EqualTo(1.0), "legacy default: motif length / 6");
        Assert.That(logOdds.Single().score, Is.EqualTo(Model.Value.BinWeights[27]));
        Assert.That(logOdds.Single().position, Is.EqualTo(legacy.Single().position));
    }

    [Test]
    public void FindRibosomeBindingSites_LogOdds_SpacerChangesScore()
    {
        string tail = string.Concat(Enumerable.Repeat("GCT", 40)) + "TAA";
        double At(int spacer) => GenomeAnnotator.FindRibosomeBindingSites(Spaced("AGGAGG", spacer) + tail,
            scoreMode: RbsScoreMode.LogOdds, model: Model.Value).Single().score;

        Assert.That(At(7), Is.EqualTo(Model.Value.BinWeights[27]));
        Assert.That(At(11), Is.EqualTo(Model.Value.BinWeights[25]));
        Assert.That(At(13), Is.EqualTo(Model.Value.BinWeights[10]));
        Assert.That(At(7), Is.Not.EqualTo(At(13)));
    }

    [Test]
    public void FindRibosomeBindingSitesBothStrands_LogOdds_ReverseHitsScored()
    {
        string fwd = Spaced("AGGAGG", 7) + string.Concat(Enumerable.Repeat("GCT", 40)) + "TAA";
        string rev = DnaSequence.GetReverseComplementString(fwd);
        var hits = GenomeAnnotator.FindRibosomeBindingSitesBothStrands(rev, scoreMode: RbsScoreMode.LogOdds, model: Model.Value).ToList();

        Assert.That(hits.Single().strand, Is.EqualTo('-'));
        Assert.That(hits.Single().score, Is.EqualTo(Model.Value.BinWeights[27]));
    }

    #endregion

    #region Training from a supplied gene set

    [Test]
    public void TrainRbsModel_FromGenes_ProducesEnrichedSdBins()
    {
        var genes = OracleGenes().Select((g, i) => new GenomeAnnotator.GeneAnnotation(
            $"g{i}", g.begin - 1, g.end, g.strand, "CDS", "", new Dictionary<string, string>())).ToList();
        var model = GenomeAnnotator.TrainRbsModel(Genome.Value, genes);

        Assert.That(model.BinWeights, Has.Count.EqualTo(28));
        Assert.That(model.BinWeights[27], Is.GreaterThan(2.0), "AGGAGG at 5-10 nt is enriched among the supplied starts");
        Assert.That(model.BinWeights[0], Is.LessThan(0.0), "no motif is depleted among the supplied starts");
        Assert.That(model.StartTypeWeights[0], Is.GreaterThan(model.StartTypeWeights[2]), "ATG favoured over TTG");
    }

    // Prodigal has no gene-set mode: its -t file comes from the iterative trainer, so the model trained on the real starts of its own
    // gene set (-f gff) is compared with the -t numbers as a relation (same weights up to the iteration/coverage-map difference),
    // not as an equality. Bounds are the observed differences of the oracle fixtures rounded up (E. coli SD 150 kb, B. fragilis non-SD 150 kb).
    private static List<GenomeAnnotator.GeneAnnotation> AsGenes(IEnumerable<(int begin, int end, char strand)> genes) =>
        genes.Select((g, i) => new GenomeAnnotator.GeneAnnotation($"g{i}", g.begin - 1, g.end, g.strand, "CDS", "", new Dictionary<string, string>())).ToList();

    private static double Parse(string x) => double.Parse(x, CultureInfo.InvariantCulture);

    [Test]
    public void TrainRbsModel_FromProdigalGeneSet_SdBinWeightsAndTypeWeightsApproximateTheTrainingFile()
    {
        var model = GenomeAnnotator.TrainRbsModel(Genome.Value, AsGenes(OracleGenes()));
        var rows = OracleRows("prodigal_slice_model.tsv").ToList();

        var rbs = rows.Where(r => r[0] == "rbs").Select(r => (bin: int.Parse(r[1]), w: Parse(r[2]))).ToList();
        Assert.That(rbs, Has.Count.EqualTo(28));
        Assert.That(rbs.Max(r => Math.Abs(model.BinWeights[r.bin] - r.w)), Is.LessThan(0.7), "max |rbs_wt| difference (observed 0.636)");
        Assert.That(rbs.Count(r => Math.Abs(r.w) > 0.5 && Math.Sign(model.BinWeights[r.bin]) != Math.Sign(r.w)), Is.Zero, "no sign flip on a bin with |rbs_wt| > 0.5");
        Assert.That(rows.Where(r => r[0] == "type").Max(r => Math.Abs(model.StartTypeWeights[int.Parse(r[1])] - Parse(r[2]))), Is.LessThan(0.4), "type_wt (observed 0.349)");
        Assert.That(model.UsesShineDalgarno, Is.True);
        Assert.That(model.NoMotifWeight, Is.EqualTo(0.0));
        Assert.That(model.MotifWeight("AGGAG", 0), Is.EqualTo(0.0), "SD genome: no motif model");
    }

    [Test]
    public void TrainRbsModel_FromProdigalGeneSet_NonSd_MotifWeightsAndNoMotifWeightApproximateTheTrainingFile()
    {
        var model = GenomeAnnotator.TrainRbsModel(BGenome.Value, AsGenes(BacteroidesOracleGenes()));
        var rows = OracleRows("bfragilis_slice_model.tsv").ToList();
        Assert.That(model.UsesShineDalgarno, Is.False);

        Assert.That(model.NoMotifWeight, Is.EqualTo(Parse(rows.Single(r => r[0] == "nomot")[1])).Within(0.02), "no_mot (observed 0.014)");
        Assert.That(rows.Where(r => r[0] == "type").Max(r => Math.Abs(model.StartTypeWeights[int.Parse(r[1])] - Parse(r[2]))), Is.LessThan(0.2), "type_wt (observed 0.181)");

        // The 26 motifs of the file with a weight; of the ten strongest (>= 2) nine are reproduced within 0.3 (observed 0.26 at most);
        // TAAAAA/3 (2.40 in the file) falls to the -4 floor in the gene-set model (too few real starts with that spacer class).
        var listed = rows.Where(r => r[0] == "mot").Select(r => (motif: r[1], spacer: int.Parse(r[2]), w: Parse(r[3]))).ToList();
        Assert.That(listed, Has.Count.EqualTo(26));
        var strong = listed.Where(m => m.w >= 2.0).ToList();
        Assert.That(strong, Has.Count.EqualTo(10));
        Assert.That(strong.Where(m => Math.Abs(model.MotifWeight(m.motif, m.spacer) - m.w) > 0.3).Select(m => $"{m.motif}/{m.spacer}"), Is.EqualTo(new[] { "TAAAAA/3" }));
        Assert.That(model.MotifWeight("TAAAAA", 3), Is.EqualTo(-4.0));
        // weights clamp to [-4, 4]; all motifs absent from the file are -4 in Prodigal's file and stay <= the weakest listed one
        Assert.That(listed.Select(m => model.MotifWeight(m.motif, m.spacer)), Has.All.InRange(-4.0, 4.0));
        Assert.That(model.MotifWeight("GGGGGG", 3), Is.EqualTo(-4.0));
    }

    #endregion
}
