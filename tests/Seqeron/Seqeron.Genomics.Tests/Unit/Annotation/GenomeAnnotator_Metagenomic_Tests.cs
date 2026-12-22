// ANNOT-GENE-001 - Prodigal metagenomic procedure (-p meta) with clean-room models (B11 F67)
// Evidence: docs/Evidence/ANNOT-GENE-001-Evidence.md (F67), Data/prodigal_meta_models.LICENSE.md
// TestSpec: tests/TestSpecs/ANNOT-GENE-001.md
// Source: Hyatt D et al. (2010) BMC Bioinformatics 11:119; Prodigal 2.6.3 main.c (metagenomic loop, GC window) and node.c (score_nodes,
// is_meta branches) read as specification. Expected numbers of the formula tests come from an independent Python transcription of those
// C branches (meta_oracle.py); the end-to-end tests are locked to the Prodigal single-genome oracle already used by the F44 tests
// (E. coli K-12 slice, 4314 genes = Prodigal V2.6.3) and to invariants of the procedure.

using System.Globalization;
using Seqeron.Genomics.Annotation;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
[Category("Annotation")]
[Category("GenePrediction")]
public class GenomeAnnotator_Metagenomic_Tests
{
    private static readonly Lazy<string> Genome = new(() => Resource("ecoli_U00096.2_1-150000.txt").Trim());
    private static readonly Lazy<RbsModel> Model = new(() => GenomeAnnotator.TrainRbsModel(Genome.Value));
    private static readonly Lazy<string> BGenome = new(() => Resource("bfragilis_CP069563.1_1-150000.txt").Trim());
    private static readonly Lazy<RbsModel> BModel = new(() => GenomeAnnotator.TrainRbsModel(BGenome.Value));

    private static string Resource(string file)
    {
        string name = "Seqeron.Genomics.Tests.TestData.Prodigal." + file;
        using var stream = typeof(GenomeAnnotator_Metagenomic_Tests).Assembly.GetManifestResourceStream(name)
            ?? throw new InvalidOperationException($"Embedded oracle '{name}' not found.");
        using var reader = new StreamReader(stream);
        return reader.ReadToEnd();
    }

    #region score_nodes metagenomic branches (Python transcription of node.c)

    // slen, edgeGene, cscore, ndx, stopVal -> expected cscore
    [TestCase(1000, 0, 3.0, 100, 400, -2.5555555555555554, TestName = "Coding_Below5_Penalised")]
    [TestCase(1000, 0, 12.0, 100, 400, 6.444444444444445, TestName = "Coding_Forward_ndxMinusStopNegative_PenalisedEvenAbove5")]
    [TestCase(1000, 0, 12.0, 700, 400, 12.0, TestName = "Coding_Reverse_Long_NotPenalised")]
    [TestCase(1000, 0, 12.0, 500, 400, 6.444444444444445, TestName = "Coding_Reverse_Short_Penalised")]
    [TestCase(2999, 0, -4.0, 30, 800, -4.002777777777778, TestName = "Coding_Slen2999_TinyPenalty")]
    [TestCase(3000, 0, -4.0, 30, 800, -4.0, TestName = "Coding_Slen3000_NoPenalty")]
    [TestCase(500, 1, 2.0, 0, 300, 2.0, TestName = "Coding_EdgeGene_NoPenalty")]
    [TestCase(1500, 0, 6.0, 900, 700, 6.0, TestName = "Coding_Reverse_Above5_NoPenalty")]
    [TestCase(2000, 0, 5.0, 100, 205, 2.2222222222222223, TestName = "Coding_Forward_Exactly5")]
    [TestCase(1200, 0, 5.0, 950, 700, 5.0, TestName = "Coding_Reverse_Exactly5_NoPenalty")]
    public void MetaCodingScore_MatchesNodeCTranscription(int slen, int edgeGene, double cscore, int ndx, int stopVal, double expected) =>
        Assert.That(ProdigalEngine.MetaCodingScore(slen, edgeGene, cscore, ndx, stopVal), Is.EqualTo(expected).Within(1e-12));

    // slen, edge, edgeGene, cscore, ndx, stopVal, stWt, sscore, uscore -> expected (sscore, uscore)
    [TestCase(1000, 0, 1, -2.0, 100, 400, 4.35, 3.0, 1.0, -3.31, 1.0, TestName = "Start_EdgeGeneRealStart_ShortFragment")]
    [TestCase(1600, 0, 1, -2.0, 100, 400, 4.35, 3.0, 1.0, -1.35, 1.0, TestName = "Start_EdgeGeneRealStart_Slen1600")]
    [TestCase(1500, 0, 1, -2.0, 100, 400, 4.35, 3.0, 1.0, -1.31, 1.0, TestName = "Start_EdgeGeneRealStart_Slen1500Boundary")]
    [TestCase(1000, 1, 1, -2.0, 0, 400, 4.35, 3.0, 1.5, 0.0, 0.0, TestName = "Start_EdgeStart_LongerThanMin_Zeroed")]
    [TestCase(1000, 1, 1, -2.0, 0, 100, 4.35, 3.0, 1.5, 3.0, 1.5, TestName = "Start_EdgeStart_ShorterThanMin_Kept")]
    [TestCase(1000, 1, 2, -2.0, 0, 158, 4.35, 3.0, 1.5, 3.0, 1.5, TestName = "Start_EdgeStart_JustBelow5SqrtSlen")]
    [TestCase(3000, 1, 1, -2.0, 0, 400, 4.35, 3.0, 1.5, 2.5, 1.5, TestName = "Start_Slen3000_NotMetaBranch")]
    [TestCase(1000, 0, 0, -2.0, 100, 400, 4.35, 3.0, 1.5, 2.5, 1.5, TestName = "Start_Internal_NegativeCoding_Minus05")]
    [TestCase(1000, 0, 0, 3.0, 700, 400, 4.35, -1.0, 1.5, -1.0, 1.5, TestName = "Start_LowCoding_Reverse_Long_Unchanged")]
    [TestCase(1000, 0, 0, 3.0, 100, 400, 4.35, -1.0, 1.5, -5.35, 1.5, TestName = "Start_LowCoding_Forward_NegativeStart_MinusStWt")]
    [TestCase(1000, 0, 0, 3.0, 100, 400, 4.35, 2.0, 1.5, 2.0, 1.5, TestName = "Start_LowCoding_PositiveStart_Unchanged")]
    [TestCase(1000, 0, 0, 5.0, 100, 400, 4.35, -1.0, 1.5, -1.0, 1.5, TestName = "Start_Coding5_Unchanged")]
    [TestCase(1000, 0, 0, 0.0, 300, 400, 4.35, -1.0, 1.5, -5.35, 1.5, TestName = "Start_ZeroCoding_MinusStWt")]
    public void MetaStartScore_MatchesNodeCTranscription(int slen, int edge, int edgeGene, double cscore, int ndx, int stopVal, double stWt,
        double sscore, double uscore, double expectedS, double expectedU)
    {
        var (s, u) = ProdigalEngine.MetaStartScore(slen, edge, edgeGene, cscore, ndx, stopVal, stWt, sscore, uscore);
        Assert.That(s, Is.EqualTo(expectedS).Within(1e-12));
        Assert.That(u, Is.EqualTo(expectedU).Within(1e-12));
    }

    // main.c: low = 0.88495 gc - 0.0102337 (<= 0.65), high = 0.86596 gc + 0.1131991 (>= 0.35)
    [TestCase(0.0, -0.0102337, 0.35)]
    [TestCase(0.1, 0.0782613, 0.35)]
    [TestCase(0.3, 0.2552513, 0.3729871)]
    [TestCase(0.5, 0.4322413, 0.5461791)]
    [TestCase(0.7, 0.6092313, 0.7193711)]
    [TestCase(0.9, 0.65, 0.8925631)]
    [TestCase(1.0, 0.65, 0.9791591)]
    public void MetaGcWindow_MatchesMainC(double gc, double low, double high)
    {
        var w = ProdigalEngine.MetaGcWindow(gc);
        Assert.That(w.Low, Is.EqualTo(low).Within(1e-12));
        Assert.That(w.High, Is.EqualTo(high).Within(1e-12));
    }

    #endregion

    #region Model text round trip

    [Test]
    public void ModelText_RoundTrip_PreservesEveryField()
    {
        var m = Model.Value;
        var back = RbsModel.ParseModels(m.ToModelText("acc", "E. coli slice"));
        Assert.That(back, Has.Count.EqualTo(1));
        var b = back[0];
        Assert.That(b.Name, Is.EqualTo("acc"));
        Assert.That(b.Description, Is.EqualTo("E. coli slice"));
        Assert.That(b.TranslationTable, Is.EqualTo(m.TranslationTable));
        Assert.That(b.TrainingGcContent, Is.EqualTo(m.TrainingGcContent));
        Assert.That(b.UsesShineDalgarno, Is.EqualTo(m.UsesShineDalgarno));
        Assert.That(b.NoMotifWeight, Is.EqualTo(m.NoMotifWeight));
        Assert.That(b.BinWeights, Is.EqualTo(m.BinWeights));
        Assert.That(b.StartTypeWeights, Is.EqualTo(m.StartTypeWeights));
        Assert.That(b.BinFrequencyInGenes, Is.EqualTo(m.BinFrequencyInGenes));
        Assert.That(b.BinFrequencyBackground, Is.EqualTo(m.BinFrequencyBackground));
        Assert.That(b.TypeFrequencyInGenes, Is.EqualTo(m.TypeFrequencyInGenes));
        Assert.That(b.GeneDc, Is.EqualTo(m.GeneDc));
        Assert.That(b.Bias, Is.EqualTo(m.Bias));
        Assert.That(b.MotWt, Is.EqualTo(m.MotWt));
        for (int i = 0; i < 32; i++) for (int j = 0; j < 4; j++) Assert.That(b.UpsComp[i, j], Is.EqualTo(m.UpsComp[i, j]));

        // the parsed model predicts exactly like the trained one
        var g1 = GenomeAnnotator.PredictGenes(Genome.Value.Substring(0, 60000), 30, "g", StartSelection.ProdigalDynamicProgramming, m).ToList();
        var g2 = GenomeAnnotator.PredictGenes(Genome.Value.Substring(0, 60000), 30, "g", StartSelection.ProdigalDynamicProgramming, b).ToList();
        Assert.That(g2.Select(g => (g.Start, g.End, g.Strand)), Is.EqualTo(g1.Select(g => (g.Start, g.End, g.Strand))));
    }

    [Test]
    public void ModelText_NonSdModel_RoundTripsMotifWeights()
    {
        var m = BModel.Value;
        Assert.That(m.UsesShineDalgarno, Is.False);
        var b = RbsModel.ParseModels(m.ToModelText("bf", "B. fragilis slice"))[0];
        Assert.That(b.MotWt, Is.EqualTo(m.MotWt));
        Assert.That(b.NoMotifWeight, Is.EqualTo(m.NoMotifWeight));
        Assert.That(b.UsesShineDalgarno, Is.False);
    }

    [Test]
    public void ModelText_MultipleBlocks_AndMalformedInput()
    {
        var lines = Model.Value.ToModelText("a", "x").Concat(new[] { "# comment", "" }).Concat(BModel.Value.ToModelText("b", "y")).ToList();
        var both = RbsModel.ParseModels(lines);
        Assert.That(both.Select(m => m.Name), Is.EqualTo(new[] { "a", "b" }));

        Assert.Throws<ArgumentNullException>(() => RbsModel.ParseModels(null!));
        Assert.Throws<FormatException>(() => RbsModel.ParseModels(Array.Empty<string>()));
        Assert.Throws<FormatException>(() => RbsModel.ParseModels(new[] { "gc\t0.5" }));                                       // row before @model
        Assert.Throws<FormatException>(() => RbsModel.ParseModels(new[] { "@model\ta\tx", "gc\t0.5", "gc\t0.5" }));            // repeated field
        Assert.Throws<FormatException>(() => RbsModel.ParseModels(new[] { "@model\ta\tx", "gc\t0.5" }));                       // missing fields
        var bad = Model.Value.ToModelText("a", "x").Select(l => l.StartsWith("bias\t") ? "bias\t1\t2" : l);
        Assert.Throws<FormatException>(() => RbsModel.ParseModels(bad));                                                      // wrong value count
        var badTable = Model.Value.ToModelText("a", "x").Select(l => l == "table\t11" ? "table\t7" : l);
        Assert.Throws<ArgumentException>(() => RbsModel.ParseModels(badTable));                                                // unsupported translation table
    }

    #endregion

    #region Procedure

    [Test]
    public void Metagenomic_LongSequence_SingleModel_EqualsDynamicProgrammingWithThatModel()
    {
        // slen >= 3000: no short-fragment rule; one model inside the window -> the metagenomic result is the single-genome DP of F44
        // (4314/4314 genes identical to Prodigal V2.6.3 on this slice), up to the partial flags and the model attribute.
        var m = Model.Value;
        string seq = Genome.Value;
        var meta = GenomeAnnotator.PredictGenesMetagenomic(seq, "g", new[] { m });
        var single = GenomeAnnotator.PredictGenes(seq, 30, "g", StartSelection.ProdigalDynamicProgramming, m).ToList();
        Assert.That(meta.ModelIndex, Is.EqualTo(0));
        Assert.That(meta.Genes.Select(g => (g.Start, g.End, g.Strand)), Is.EqualTo(single.Select(g => (g.Start, g.End, g.Strand))));
        Assert.That(meta.Genes.Count, Is.GreaterThan(100));
    }

    [Test]
    public void Metagenomic_GcWindow_ExcludesModelsOutsideIt()
    {
        // The E. coli model (GC 0.51) is outside the window of a 25 % GC sequence ([0.21, 0.34]) -> no model, no genes.
        string lowGc = string.Concat(Enumerable.Repeat("ATTATAATGCAAGTTAAATATTTATGAAATTATTCATAAATTAGGAACTCAAAAATTTTATAA", 100));
        var gc = lowGc.Count(c => c is 'G' or 'C') / (double)lowGc.Length;
        Assert.That(gc, Is.LessThan(0.30));
        var r = GenomeAnnotator.PredictGenesMetagenomic(lowGc, "g", new[] { Model.Value });
        Assert.That(r.Model, Is.Null);
        Assert.That(r.ModelIndex, Is.EqualTo(-1));
        Assert.That(r.Genes, Is.Empty);
    }

    [Test]
    public void Metagenomic_BestPathScoreWins_AndFirstModelWinsTies()
    {
        string seq = Genome.Value.Substring(0, 30000);
        var good = Model.Value;                                  // trained on this genome
        var poor = BModel.Value;                                 // other genome; GC 0.43 is inside the window of a 0.5 sequence
        var a = GenomeAnnotator.PredictGenesMetagenomic(seq, "g", new[] { poor, good });
        var b = GenomeAnnotator.PredictGenesMetagenomic(seq, "g", new[] { good, poor });
        Assert.That(a.Model, Is.SameAs(good).And.SameAs(b.Model));
        Assert.That(a.PathScore, Is.EqualTo(b.PathScore));
        var tie = GenomeAnnotator.PredictGenesMetagenomic(seq, "g", new[] { good, good });
        Assert.That(tie.ModelIndex, Is.EqualTo(0), "ties keep the first model (strictly greater to replace)");
    }

    [Test]
    public void Metagenomic_ShortContig_ReportsPartialEdgeGenes_AndUsesFragmentRules()
    {
        // 1.2 kb window of the E. coli slice: genes run off the ends -> partial flags; the result is deterministic.
        string contig = Genome.Value.Substring(10000, 1200);
        var a = GenomeAnnotator.PredictGenesMetagenomic(contig, "g", new[] { Model.Value });
        var b = GenomeAnnotator.PredictGenesMetagenomic(contig, "g", new[] { Model.Value });
        Assert.That(a.Genes.Select(g => (g.Start, g.End, g.Strand)), Is.EqualTo(b.Genes.Select(g => (g.Start, g.End, g.Strand))));
        Assert.That(a.Genes, Is.Not.Empty);
        foreach (var g in a.Genes)
        {
            Assert.That(g.Attributes["partial"], Does.Match("^[01]{2}$"));
            Assert.That(g.End - g.Start, Is.GreaterThanOrEqualTo(60).And.LessThanOrEqualTo(contig.Length));
            Assert.That((g.End - g.Start) % 3, Is.EqualTo(0));
        }
    }

    [Test]
    public void Metagenomic_StartSelectionEnum_DelegatesAndMultiRecordIsPerRecord()
    {
        string c1 = Genome.Value.Substring(20000, 4000), c2 = Genome.Value.Substring(60000, 3500);
        var models = GenomeAnnotator.BuiltInMetagenomicModels;
        var viaEnum = GenomeAnnotator.PredictGenes(c1, 100, "g", StartSelection.Metagenomic).ToList();
        var direct = GenomeAnnotator.PredictGenesMetagenomic(c1, "g").Genes;
        Assert.That(viaEnum.Select(g => (g.Start, g.End, g.Strand)), Is.EqualTo(direct.Select(g => (g.Start, g.End, g.Strand))));
        var rec = GenomeAnnotator.PredictGenes(new[] { c1, c2 }, 100, "g", StartSelection.Metagenomic).ToList();
        Assert.That(rec.Where(r => r.RecordIndex == 0).Select(r => (r.Gene.Start, r.Gene.End, r.Gene.Strand)),
            Is.EqualTo(direct.Select(g => (g.Start, g.End, g.Strand))));
        var d2 = GenomeAnnotator.PredictGenesMetagenomic(c2, "g").Genes;
        Assert.That(rec.Where(r => r.RecordIndex == 1).Select(r => (r.Gene.Start, r.Gene.End, r.Gene.Strand)),
            Is.EqualTo(d2.Select(g => (g.Start, g.End, g.Strand))));
        Assert.That(models, Is.Not.Empty);
    }

    [Test]
    public void Metagenomic_ArgumentContract()
    {
        Assert.Throws<ArgumentNullException>(() => GenomeAnnotator.PredictGenesMetagenomic((string)null!));
        Assert.Throws<ArgumentException>(() => GenomeAnnotator.PredictGenesMetagenomic(""));
        Assert.Throws<ArgumentException>(() => GenomeAnnotator.PredictGenesMetagenomic("ACGT", "g", Array.Empty<RbsModel>()));
        Assert.Throws<ArgumentNullException>(() => GenomeAnnotator.PredictGenesMetagenomic((IEnumerable<string>)null!));
        Assert.Throws<ArgumentException>(() => GenomeAnnotator.PredictGenesMetagenomic(Array.Empty<string>()));
        var geneSetModel = GenomeAnnotator.TrainRbsModel(Genome.Value, GenomeAnnotator.PredictGenes(Genome.Value).ToList());
        Assert.Throws<InvalidOperationException>(() => geneSetModel.ToModelText("x", "y"));
        Assert.Throws<ArgumentException>(() => GenomeAnnotator.PredictGenesMetagenomic(Genome.Value.Substring(0, 5000), "g", new[] { geneSetModel }));
    }

    #endregion

    #region Built-in models

    [Test]
    public void BuiltInMetagenomicModels_AreOrderedByTableThenGc_AndComplete()
    {
        var models = GenomeAnnotator.BuiltInMetagenomicModels;
        Assert.That(models.Count, Is.InRange(30, 60));
        Assert.That(models.Select(m => m.Name).Distinct().Count(), Is.EqualTo(models.Count));
        Assert.That(models.All(m => m.GeneDc != null && m.Description != null && m.TrainingGcContent is > 0.2 and < 0.8), Is.True);
        var keys = models.Select(m => (-m.TranslationTable, m.TrainingGcContent)).ToList();
        Assert.That(keys, Is.Ordered);
        Assert.That(models.Select(m => m.TranslationTable).Distinct().OrderBy(t => t), Is.EqualTo(new[] { 4, 11 }));
        // GC coverage: every sequence GC from 0.25 to 0.72 has at least one table-11 model inside Prodigal's window
        for (double gc = 0.25; gc <= 0.72; gc += 0.01)
        {
            var (low, high) = ProdigalEngine.MetaGcWindow(gc);
            Assert.That(models.Any(m => m.TranslationTable == 11 && m.TrainingGcContent >= low && m.TrainingGcContent <= high), Is.True, $"gc {gc:F2}");
        }
    }

    [Test]
    public void BuiltInMetagenomicModels_FindGenesOfAForeignGenomeContig()
    {
        // E. coli-like contig: the built-in models (E. coli K-12 is one of the training genomes) find the genes without training on the input.
        string contig = Genome.Value.Substring(30000, 5000);
        var r = GenomeAnnotator.PredictGenesMetagenomic(contig);
        Assert.That(r.Model, Is.Not.Null);
        Assert.That(r.Genes.Count, Is.GreaterThanOrEqualTo(3));
        Assert.That(r.GcContent, Is.EqualTo(contig.Count(c => c is 'G' or 'C') / (double)contig.Length).Within(1e-12));
    }

    #endregion
}
