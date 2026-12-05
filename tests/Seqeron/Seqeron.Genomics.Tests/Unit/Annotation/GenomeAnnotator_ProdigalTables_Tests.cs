using System.Globalization;
using Seqeron.Genomics.Annotation;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

/// <summary>
/// ANNOT-GENE-001 (B11 R2-8): Prodigal translation tables other than 11 (<c>-g</c>) and multi-record input (training on the
/// spacer-joined concatenation, per-record gene calls). Oracle: the Prodigal V2.6.3 binary — binary training file (<c>-t</c>)
/// and <c>-f gff</c> gene set — on E. coli K-12 MG1655 / B. fragilis / S. enterica slices (docs/Evidence/ANNOT-GENE-001-Evidence.md).
/// </summary>
[TestFixture]
[Category("Annotation")]
[Category("GenePrediction")]
public class GenomeAnnotator_ProdigalTables_Tests
{
    private static string Resource(string file)
    {
        string name = "Seqeron.Genomics.Tests.TestData.Prodigal." + file;
        using var stream = typeof(GenomeAnnotator_ProdigalTables_Tests).Assembly.GetManifestResourceStream(name)
            ?? throw new InvalidOperationException($"Embedded oracle '{name}' not found.");
        using var reader = new StreamReader(stream);
        return reader.ReadToEnd();
    }

    private static IEnumerable<string[]> Rows(string file) =>
        Resource(file).Split('\n').Where(l => l.Length > 0 && l[0] != '#').Select(l => l.TrimEnd('\r').Split('\t'));

    private static readonly Lazy<string> Eco = new(() => Resource("ecoli_U00096.2_1-150000.txt").Trim());
    private static readonly Lazy<string> Bfr = new(() => Resource("bfragilis_CP069563.1_1-150000.txt").Trim());
    private static readonly Lazy<string> Sal = new(() => Resource("salmonella_AL513382.1_1-150000.txt").Trim());

    private static readonly Dictionary<string, RbsModel> Models = new();

    private static RbsModel Train(string key, IReadOnlyList<string> records, int table)
    {
        lock (Models)
        {
            if (!Models.TryGetValue(key, out var m))
                Models[key] = m = records.Count == 1 ? GenomeAnnotator.TrainRbsModel(records[0], table) : GenomeAnnotator.TrainRbsModel(records, table);
            return m;
        }
    }

    private static double Num(string s) => double.Parse(s, CultureInfo.InvariantCulture);

    private static List<(int rec, int begin, int end, char strand)> OracleGenes(string file) =>
        Rows(file).Select(f => (int.Parse(f[0]), int.Parse(f[1]), int.Parse(f[2]), f[3][0])).ToList();

    public static IEnumerable<TestCaseData> OracleCases()
    {
        yield return new TestCaseData("ecoli_t4", 4, new[] { "eco" }).SetName("Table4_Ecoli");
        yield return new TestCaseData("ecoli_t25", 25, new[] { "eco" }).SetName("Table25_Ecoli");
        yield return new TestCaseData("ecoli_t2", 2, new[] { "eco" }).SetName("Table2_Ecoli_AgaAggStops_NoTtg");
        yield return new TestCaseData("ecoli_t6", 6, new[] { "eco" }).SetName("Table6_Ecoli_AtgOnly_TaaTagSense");
        yield return new TestCaseData("ecoli_t24", 24, new[] { "eco" }).SetName("Table24_Ecoli_ProdigalStopsAtTga");
        yield return new TestCaseData("bfragilis_t4", 4, new[] { "bfr" }).SetName("Table4_Bfragilis_NonSd");
        yield return new TestCaseData("multi_ecoli_salmonella_t11", 11, new[] { "eco", "sal30" }).SetName("TwoRecords_EcoliSalmonella_Table11");
        yield return new TestCaseData("multi_bfragilis_ecoli_t4", 4, new[] { "bfr", "eco30" }).SetName("TwoRecords_BfragilisEcoli_Table4_NonSd");
    }

    private static List<string> Records(string[] recordKeys) => recordKeys.Select(k => k switch
    {
        "eco" => Eco.Value,
        "bfr" => Bfr.Value,
        "sal30" => Sal.Value[..30000],
        "eco30" => Eco.Value[..30000],
        _ => throw new ArgumentOutOfRangeException(nameof(k), k, null),
    }).ToList();

    [TestCaseSource(nameof(OracleCases))]
    public void TrainRbsModel_EqualsProdigalTrainingFile(string key, int table, string[] recordKeys)
    {
        var rows = Rows($"tables_{key}_model.tsv").ToList();
        var m = Train(key, Records(recordKeys), table);

        Assert.That(m.TranslationTable, Is.EqualTo(table));
        Assert.That(m.UsesShineDalgarno, Is.EqualTo(rows.Single(r => r[0] == "uses_sd")[2] == "1"));
        for (int i = 0; i < 28; i++)
            Assert.That(m.BinWeights[i], Is.EqualTo(Num(rows.Single(r => r[0] == "rbs" && r[1] == i.ToString())[2])).Within(1e-9), $"rbs_wt[{i}]");
        for (int i = 0; i < 3; i++)
            Assert.That(m.StartTypeWeights[i], Is.EqualTo(Num(rows.Single(r => r[0] == "type" && r[1] == i.ToString())[2])).Within(1e-9), $"type_wt[{i}]");
        Assert.That(m.NoMotifWeight, Is.EqualTo(Num(rows.Single(r => r[0] == "nomot")[2])).Within(1e-9));
    }

    [TestCaseSource(nameof(OracleCases))]
    public void PredictGenesDp_EqualsProdigalGeneSet(string key, int table, string[] recordKeys)
    {
        var records = Records(recordKeys);
        var model = Train(key, records, table);
        var oracle = OracleGenes($"tables_{key}_genes.tsv");

        var mine = GenomeAnnotator.PredictGenes(records, 30, "g", StartSelection.ProdigalDynamicProgramming, model, table)
            .Select(g => (g.RecordIndex, g.Gene.Start + 1, g.Gene.End, g.Gene.Strand)).ToList();

        Assert.That(mine, Is.EquivalentTo(oracle.Select(o => (o.rec, o.begin, o.end, o.strand))));
        // Training inside the call (no model) is the same procedure.
        var implicitModel = GenomeAnnotator.PredictGenes(records, 30, "g", StartSelection.ProdigalDynamicProgramming, null, table)
            .Select(g => (g.RecordIndex, g.Gene.Start + 1, g.Gene.End, g.Gene.Strand)).ToList();
        Assert.That(implicitModel, Is.EqualTo(mine));
    }

    [Test]
    public void Table11_ExplicitDefault_IsUnchanged()
    {
        var a = GenomeAnnotator.TrainRbsModel(Eco.Value);
        var b = GenomeAnnotator.TrainRbsModel(Eco.Value, 11);
        Assert.That(b.TranslationTable, Is.EqualTo(11));
        Assert.That(b.BinWeights, Is.EqualTo(a.BinWeights));
        Assert.That(b.StartTypeWeights, Is.EqualTo(a.StartTypeWeights));
    }

    // Prodigal sequence.c is_stop / is_start, transcribed as the specification of the per-table codon sets.
    private static readonly int[] ValidTables = Enumerable.Range(1, 25).Where(t => t is not (7 or 8 or (>= 17 and <= 20))).ToArray();

    private static HashSet<string> SpecStops(int t)
    {
        var s = new HashSet<string>();
        if (!(t is 6 or 15 or 16 or 22)) s.Add("TAG");
        if (!((t >= 2 && t <= 5) || t is 9 or 10 or 13 or 14 or 21 or 25)) s.Add("TGA");
        if (!(t is 6 or 14)) s.Add("TAA");
        if (t == 2) { s.Add("AGA"); s.Add("AGG"); }
        if (t == 22) s.Add("TCA");
        if (t == 23) s.Add("TTA");
        return s;
    }

    private static List<string> SpecStarts(int t)
    {
        var s = new List<string> { "ATG" };
        if (t is 6 or 10 or 14 or 15 or 16 or 22) return s;
        if (!(t is 1 or 3 or 12 or 22)) s.Add("GTG");
        if (!(t < 4 || t == 9 || (t >= 21 && t < 25))) s.Add("TTG");
        return s;
    }

    [Test]
    public void CodonRules_AllTables_MatchProdigalIsStopIsStart()
    {
        foreach (int t in ValidTables)
        {
            var rules = ProdigalEngine.CodonRules.For(t);
            var expectedStops = SpecStops(t);
            foreach (string codon in new[] { "TAA", "TAG", "TGA", "AGA", "AGG", "TCA", "TTA", "ATG", "GTG", "TTG", "CTG", "AAA" })
                Assert.That(rules.IsStopCodon(codon), Is.EqualTo(expectedStops.Contains(codon)), $"table {t} stop {codon}");
            Assert.That(rules.StartCodons, Is.EqualTo(SpecStarts(t)), $"table {t} starts");
        }
    }

    [Test]
    public void CodonRules_StopsAreTheGeneticCodeStops_ExceptTable24()
    {
        foreach (int t in ValidTables)
        {
            var rules = ProdigalEngine.CodonRules.For(t);
            var ncbi = GeneticCode.GetByTableNumber(t).StopCodons.Select(c => c.Replace('U', 'T')).ToHashSet();
            if (t == 24)
            {
                Assert.That(rules.StopsDifferFromNcbi, Is.True);
                Assert.That(SpecStops(t).Except(ncbi), Is.EquivalentTo(new[] { "TGA" }), "Prodigal also stops at TGA in table 24");
            }
            else
            {
                Assert.That(rules.StopsDifferFromNcbi, Is.False);
                Assert.That(SpecStops(t).SetEquals(ncbi), Is.True, $"table {t}");
            }
        }
    }

    [TestCase(0)]
    [TestCase(7)]
    [TestCase(8)]
    [TestCase(17)]
    [TestCase(20)]
    [TestCase(26)]
    [TestCase(-1)]
    public void UnsupportedTable_Throws(int table)
    {
        Assert.Throws<ArgumentException>(() => GenomeAnnotator.TrainRbsModel(Eco.Value, table));
        Assert.Throws<ArgumentException>(() => GenomeAnnotator.PredictGenes("ATGAAATAA", 1, "g", StartSelection.LongestOrf, null, table).ToList());
        Assert.Throws<ArgumentException>(() => GenomeAnnotator.FindRibosomeBindingSites("ATGAAATAA", translationTable: table).ToList());
    }

    [Test]
    public void LongestOrf_Table4_ReadsTgaAsTryptophan()
    {
        const string seq = "ATGAAATGAAAATAA";
        var t11 = GenomeAnnotator.PredictGenes(seq, 1, "g").Single();
        Assert.That(t11.Attributes["translation"], Is.EqualTo("MK*"));
        var t4 = GenomeAnnotator.PredictGenes(seq, 1, "g", StartSelection.LongestOrf, null, 4).Single();
        Assert.That(t4.Attributes["translation"], Is.EqualTo("MKWK*"));
        Assert.That((t4.Start, t4.End), Is.EqualTo((0, 15)));
    }

    [Test]
    public void LongestOrf_Table6_StartIsAtgOnly()
    {
        // GTG start is a Prodigal start in table 11, not in table 6 (ATG only).
        const string seq = "GTGAAAAAATAA";
        Assert.That(GenomeAnnotator.PredictGenes(seq, 1, "g").Count(), Is.EqualTo(1));
        Assert.That(GenomeAnnotator.PredictGenes(seq, 1, "g", StartSelection.LongestOrf, null, 6), Is.Empty);
    }

    [Test]
    public void Table24_OrfScan_StopsAtTga_AndReadsAgaAggAsSerLys()
    {
        // Prodigal -g 24 (sequence.c is_stop) stops at TAA/TAG/TGA although NCBI table 24 reads TGA as Trp; AGA = Ser, AGG = Lys (NCBI table 24).
        var g = GenomeAnnotator.PredictGenes("ATGAGAAGGTGAAAATAA", 1, "g", StartSelection.LongestOrf, null, 24).Single();
        Assert.That(g.Attributes["translation"], Is.EqualTo("MSK*"));
        Assert.That((g.Start, g.End), Is.EqualTo((0, 12)));
        // the same bases under table 4 (TGA = Trp, AGA/AGG = Arg) form one longer ORF, and table 11 reads AGA/AGG as Arg
        Assert.That(GenomeAnnotator.PredictGenes("ATGAGAAGGTGAAAATAA", 1, "g", StartSelection.LongestOrf, null, 4).Single().Attributes["translation"], Is.EqualTo("MRRWK*"));
        Assert.That(GenomeAnnotator.PredictGenes("ATGAGAAGGTGAAAATAA", 1, "g").Single().Attributes["translation"], Is.EqualTo("MRR*"));
        // reverse strand and the stop-to-stop mode
        string rc = DnaSequence.GetReverseComplementString("ATGAGAAGGTGAAAATAA");
        var r = GenomeAnnotator.FindOrfs(rc, 1, true, true, 24).Single(o => o.IsReverseComplement);
        Assert.That(r.ProteinSequence, Is.EqualTo("MSK*"));
        Assert.That(GenomeAnnotator.FindOrfs("TGAAGAAGGTAA", 1, false, false, 24).Where(o => !o.IsReverseComplement && o.Frame == 1).Select(o => o.ProteinSequence), Is.EqualTo(new[] { "SK*" }));
    }

    [Test]
    public void Table24_OrfScan_StopSetIsTheProdigalStopSet_NotTheNcbiOne()
    {
        var rules = ProdigalEngine.CodonRules.For(24);
        Assert.That(rules.ScanCode.StopCodons.Select(c => c.Replace('U', 'T')), Is.EquivalentTo(SpecStops(24)));
        Assert.That(rules.Code.StopCodons.Select(c => c.Replace('U', 'T')), Is.EquivalentTo(new[] { "TAA", "TAG" }));
        foreach (int t in ValidTables.Where(t => t != 24))
            Assert.That(ProdigalEngine.CodonRules.For(t).ScanCode, Is.SameAs(GeneticCode.GetByTableNumber(t)), $"table {t}");
        var orfs = GenomeAnnotator.FindOrfs(Eco.Value, 30, true, true, 24).ToList();
        Assert.That(orfs, Is.Not.Empty);
        Assert.That(orfs.Where(o => !o.ProteinSequence.EndsWith('*')), Is.Empty);
        Assert.That(orfs.Where(o => o.ProteinSequence.TrimEnd('*').Contains('*')), Is.Empty, "no in-frame stop inside an ORF");
        Assert.That(orfs.Select(o => o.Sequence[^3..]), Is.All.Matches<string>(c => c is "TAA" or "TAG" or "TGA"));
    }

    [Test]
    public void Table24_ProdigalScore_E_coli_StartsAgreeWithProdigalGffGeneSet()
    {
        var m = Train("ecoli_t24", new[] { Eco.Value }, 24);
        var oracle = OracleGenes("tables_ecoli_t24_genes.tsv");
        var oracleByStop = oracle.ToDictionary(o => (o.strand == '+' ? o.end : o.begin, o.strand));
        var genes = GenomeAnnotator.PredictGenes(Eco.Value, 30, "g", StartSelection.ProdigalScore, m, 24).ToList();
        var shared = genes.Where(g => oracleByStop.ContainsKey((g.Strand == '+' ? g.End : g.Start + 1, g.Strand))).ToList();
        int same = shared.Count(g => oracleByStop[(g.Strand == '+' ? g.End : g.Start + 1, g.Strand)] is var o && o.begin == g.Start + 1 && o.end == g.End);
        // The one gene without a start codon (record-edge partial gene, 3..98) is not an ORF of the start-to-stop scan.
        Assert.That(oracle.Where(o => !oracleByStop.ContainsKey((o.strand == '+' ? o.end : o.begin, o.strand)) || o.begin == 3).Count(), Is.EqualTo(1));
        Assert.That(shared.Count, Is.EqualTo(oracle.Count - 1), "every other prodigal -g 24 gene has its stop in the ORF scan with the same stop");
        Assert.That(same / (double)shared.Count, Is.EqualTo(123 / 126.0), $"start agreement with prodigal -g 24 (123 of 126 stop-shared genes, as for B. fragilis in F54): {same}/{shared.Count}");
        // the DP of the same table is exactly the oracle
        var dp = GenomeAnnotator.PredictGenes(Eco.Value, 30, "g", StartSelection.ProdigalDynamicProgramming, m, 24)
            .Select(g => (0, g.Start + 1, g.End, g.Strand)).ToList();
        Assert.That(dp, Is.EquivalentTo(oracle.Select(o => (o.rec, o.begin, o.end, o.strand))));
        // RBS finder accepts the table (training and scan)
        Assert.That(GenomeAnnotator.FindRibosomeBindingSites(Eco.Value, scoreMode: RbsScoreMode.LogOdds, model: m, translationTable: 24).Any(), Is.True);
    }

    [Test]
    public void ProdigalScore_Table4_ChoosesStartsOfTheTable4Model()
    {
        var m = Train("ecoli_t4", new[] { Eco.Value }, 4);
        var genes = GenomeAnnotator.PredictGenes(Eco.Value, 30, "g", StartSelection.ProdigalScore, m, 4).ToList();
        var dp = OracleGenes("tables_ecoli_t4_genes.tsv");
        var dpStops = dp.Select(o => (o.strand == '+' ? o.end : o.begin, o.strand)).ToHashSet();
        var shared = genes.Where(g => dpStops.Contains((g.Strand == '+' ? g.End : g.Start + 1, g.Strand))).ToList();
        Assert.That(shared.Count, Is.GreaterThan(100));
        int same = shared.Count(g => dp.Contains((0, g.Start + 1, g.End, g.Strand)));
        Assert.That(same / (double)shared.Count, Is.GreaterThan(0.9), "start agreement with prodigal -g 4");
    }

    [Test]
    public void Model_TrainedWithAnotherTable_IsRejected()
    {
        var m4 = Train("ecoli_t4", new[] { Eco.Value }, 4);
        Assert.Throws<ArgumentException>(() => GenomeAnnotator.PredictGenes(Eco.Value, 30, "g", StartSelection.ProdigalDynamicProgramming, m4).ToList());
        Assert.Throws<ArgumentException>(() => GenomeAnnotator.FindRibosomeBindingSites(Eco.Value, scoreMode: RbsScoreMode.LogOdds, model: m4).ToList());
        Assert.Throws<ArgumentException>(() => GenomeAnnotator.PredictGenes(new[] { Eco.Value }, 30, "g", StartSelection.ProdigalScore, m4, 11).ToList());
    }

    [Test]
    public void FindRibosomeBindingSites_Table4_UsesTheTableAndItsModel()
    {
        var m4 = Train("ecoli_t4", new[] { Eco.Value }, 4);
        var viaModel = GenomeAnnotator.FindRibosomeBindingSites(Eco.Value, scoreMode: RbsScoreMode.LogOdds, model: m4, translationTable: 4).ToList();
        var selfTrained = GenomeAnnotator.FindRibosomeBindingSites(Eco.Value, scoreMode: RbsScoreMode.LogOdds, translationTable: 4).ToList();
        Assert.That(viaModel, Is.Not.Empty);
        Assert.That(selfTrained, Is.EqualTo(viaModel));
        Assert.That(viaModel.Select(h => h.score), Is.All.Matches<double>(s => m4.BinWeights.Contains(s)));
    }

    // B11 R3-3: reverse-strand RBS scan with a log-odds model equals the forward scan of the reverse complement under the same model.
    [TestCase(11)]
    [TestCase(4)]
    [TestCase(24)]
    public void FindRibosomeBindingSitesBothStrands_LogOdds_ReverseHitsEqualForwardHitsOfTheReverseComplement(int table)
    {
        string slice = Eco.Value[..60000];
        var model = Train(table == 11 ? "ecoli_t11" : $"ecoli_t{table}", new[] { Eco.Value }, table);
        string rc = DnaSequence.GetReverseComplementString(slice);
        int len = slice.Length;

        var both = GenomeAnnotator.FindRibosomeBindingSitesBothStrands(slice, scoreMode: RbsScoreMode.LogOdds, model: model, translationTable: table).ToList();
        var bothRc = GenomeAnnotator.FindRibosomeBindingSitesBothStrands(rc, scoreMode: RbsScoreMode.LogOdds, model: model, translationTable: table).ToList();
        Assert.That(both.Count(h => h.strand == '+'), Is.GreaterThan(30));
        Assert.That(both.Count(h => h.strand == '-'), Is.GreaterThan(30));

        // forward hits of the slice == reverse hits of RC(slice) mapped back (position p -> len - p - motifLength), weight from model.BinWeights
        var fwd = both.Where(h => h.strand == '+').Select(h => (h.position, h.sequence, h.score)).OrderBy(h => h.position).ThenBy(h => h.sequence).ToList();
        var revOfRc = bothRc.Where(h => h.strand == '-').Select(h => (len - h.position - h.sequence.Length, h.sequence, h.score)).OrderBy(h => h.Item1).ThenBy(h => h.sequence).ToList();
        Assert.That(revOfRc, Is.EqualTo(fwd));
        // and the other way round
        var rev = both.Where(h => h.strand == '-').Select(h => (h.position, h.sequence, h.score)).OrderBy(h => h.position).ThenBy(h => h.sequence).ToList();
        var fwdOfRc = bothRc.Where(h => h.strand == '+').Select(h => (len - h.position - h.sequence.Length, h.sequence, h.score)).OrderBy(h => h.Item1).ThenBy(h => h.sequence).ToList();
        Assert.That(fwdOfRc, Is.EqualTo(rev));
        Assert.That(both.Select(h => h.score), Is.All.Matches<double>(sc => model.BinWeights.Contains(sc)));
    }

    #region Multi-record input

    [Test]
    public void ConcatenateRecords_JoinsAndTerminatesWithTheProdigalSpacer()
    {
        Assert.That(ProdigalEngine.RecordSpacer, Is.EqualTo("TTAATTAATTAA"));
        Assert.That(ProdigalEngine.ConcatenateRecords(new[] { "ACGT" }), Is.EqualTo("ACGT"));
        Assert.That(ProdigalEngine.ConcatenateRecords(new[] { "AC", "GT", "CC" }),
            Is.EqualTo("AC" + "TTAATTAATTAA" + "GT" + "TTAATTAATTAA" + "CC" + "TTAATTAATTAA"));
    }

    [Test]
    public void SingleRecordList_EqualsSingleSequenceApi()
    {
        var m = Train("ecoli_t4", new[] { Eco.Value }, 4);
        var one = GenomeAnnotator.PredictGenes(new[] { Eco.Value }, 30, "g", StartSelection.ProdigalDynamicProgramming, m, 4).ToList();
        var plain = GenomeAnnotator.PredictGenes(Eco.Value, 30, "g", StartSelection.ProdigalDynamicProgramming, m, 4).ToList();
        Assert.That(one.Select(g => g.RecordIndex), Is.All.EqualTo(0));
        Assert.That(one.Select(g => (g.Gene.GeneId, g.Gene.Start, g.Gene.End, g.Gene.Strand)), Is.EqualTo(plain.Select(g => (g.GeneId, g.Start, g.End, g.Strand))));
        Assert.That(GenomeAnnotator.TrainRbsModel(new[] { Eco.Value }, 4).BinWeights, Is.EqualTo(m.BinWeights));
    }

    [Test]
    public void MultiRecord_GenesAreRecordLocal_AndEqualPerRecordPredictionsWithTheSharedModel()
    {
        var records = Records(new[] { "eco", "sal30" });
        var model = Train("multi_ecoli_salmonella_t11", records, 11);
        var all = GenomeAnnotator.PredictGenes(records, 30, "g", StartSelection.ProdigalDynamicProgramming, model).ToList();

        for (int i = 0; i < records.Count; i++)
        {
            var own = GenomeAnnotator.PredictGenes(records[i], 30, "g", StartSelection.ProdigalDynamicProgramming, model).ToList();
            var fromAll = all.Where(g => g.RecordIndex == i).Select(g => g.Gene).ToList();
            Assert.That(fromAll, Is.Not.Empty);
            Assert.That(fromAll.Select(g => (g.GeneId, g.Start, g.End, g.Strand)), Is.EqualTo(own.Select(g => (g.GeneId, g.Start, g.End, g.Strand))));
            Assert.That(fromAll.Max(g => g.End), Is.LessThanOrEqualTo(records[i].Length));
        }
        Assert.That(all.Select(g => g.RecordIndex), Is.Ordered);
        Assert.That(all.Count(g => g.RecordIndex == 1 && g.Gene.GeneId == "g_0001"), Is.EqualTo(1), "ids restart per record");
    }

    [Test]
    public void MultiRecord_ModelIsTrainedOnTheConcatenation_NotOnTheFirstRecord()
    {
        var records = Records(new[] { "eco", "sal30" });
        var multi = Train("multi_ecoli_salmonella_t11", records, 11);
        var first = GenomeAnnotator.TrainRbsModel(records[0]);
        Assert.That(multi.BinWeights, Is.Not.EqualTo(first.BinWeights));
        Assert.That(multi.BinWeights, Is.EqualTo(GenomeAnnotator.TrainRbsModel(ProdigalEngine.ConcatenateRecords(records)).BinWeights));
    }

    [Test]
    public void MultiRecord_ShortRecordsInShortTotal_NeedAModel()
    {
        var shorts = new[] { new string('A', 5000), new string('C', 5000) };
        Assert.Throws<ArgumentException>(() => GenomeAnnotator.TrainRbsModel(shorts));
        Assert.Throws<ArgumentException>(() => GenomeAnnotator.PredictGenes(shorts, 30, "g", StartSelection.ProdigalDynamicProgramming).ToList());
    }

    [Test]
    public void MultiRecord_LongestOrfMode_NeedsNoTrainingAndCoversEveryRecord()
    {
        var genes = GenomeAnnotator.PredictGenes(new[] { "ATGAAATAA", "ATGCCCGGGTGA" }, 1, "g").ToList();
        Assert.That(genes.Select(g => (g.RecordIndex, g.Gene.Start, g.Gene.End)), Is.EqualTo(new[] { (0, 0, 9), (1, 0, 12) }));
    }

    [Test]
    public void MultiRecord_ArgumentContract()
    {
        Assert.Throws<ArgumentNullException>(() => GenomeAnnotator.PredictGenes((IEnumerable<string>)null!, 1, "g").ToList());
        Assert.Throws<ArgumentException>(() => GenomeAnnotator.PredictGenes(Array.Empty<string>(), 1, "g").ToList());
        Assert.Throws<ArgumentException>(() => GenomeAnnotator.PredictGenes(new[] { "ATG", "" }, 1, "g").ToList());
        Assert.Throws<ArgumentNullException>(() => GenomeAnnotator.TrainRbsModel((IEnumerable<string>)null!));
    }

    #endregion
}
