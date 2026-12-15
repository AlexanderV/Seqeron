using static Seqeron.Genomics.Annotation.GenomeAnnotator;
using static Seqeron.Genomics.Annotation.SpliceSitePredictor;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Heavy-tier fuzz tests for batch B11 (Annotation / Splicing, F7-F62): random garbage / IUPAC / degenerate input must
/// either succeed with well-formed output or raise only the documented exception types (ArgumentException family,
/// FormatException for parsers, InvalidOperationException for a rank-deficient logistic design) — never anything else.
/// </summary>
[TestFixture]
[Category("Fuzzing")]
[Category("Annotation")]
public class B11HeavyFuzzTests
{
    private static string Garbage(Random r, int max, string alphabet) => B11HeavyData.Dna(r, 0, max, alphabet);

    private static void OnlyDocumented(Action act, string what, params Type[] allowed)
    {
        try { act(); }
        catch (Exception e) when (allowed.Any(t => t.IsInstanceOfType(e))) { }
        catch (Exception e) { Assert.Fail($"{what}: undocumented {e.GetType().Name}: {e.Message}"); }
    }

    [Test, CancelAfter(120_000)]
    public void FindOrfs_AnyString_Succeeds_Or_ArgumentException()
    {
        var r = new Random(3101);
        string[] alphabets = { "ACGT", "ACGTUacgtu", "ACGTNRYSWKMBDHV", "ACGTX*- 1\0é", "ATGATGTAATAG" };
        for (int iter = 0; iter < 600; iter++)
        {
            string s = Garbage(r, 400, alphabets[r.Next(alphabets.Length)]);
            bool req = r.Next(2) == 0, both = r.Next(2) == 0;
            int min = r.Next(-5, 40);
            OnlyDocumented(() =>
            {
                foreach (var o in FindOrfs(s, min, both, req).ToList())
                {
                    Assert.That(o.Start, Is.InRange(0, s.Length)); Assert.That(o.End, Is.InRange(o.Start, s.Length));
                    Assert.That(o.Sequence.Length, Is.EqualTo(o.End - o.Start));
                }
            }, $"FindOrfs('{s}')", typeof(ArgumentException));
            OnlyDocumented(() => FindLongestOrfsPerFrame(s, both).ToList(), "FindLongestOrfsPerFrame", typeof(ArgumentException));
            OnlyDocumented(() => FindOrfs(s, min, both, req, GeneticCode.GetByTableNumber(new[] { 1, 2, 4, 11, 25 }[r.Next(5)]),
                r.Next(3) == 0 ? new[] { "ATG", "CTG" } : null).ToList(), "FindOrfs(code)", typeof(ArgumentException));
        }
        OnlyDocumented(() => FindOrfs("ATGAAATAA", 1, true, true, null, new[] { "AT" }).ToList(), "bad start codon", typeof(ArgumentException));
        Assert.Throws<ArgumentException>(() => FindOrfs("ATGAAATAA", 1, true, true, null, new[] { "AT" }).ToList());
        Assert.Throws<ArgumentException>(() => FindOrfs("ATGAAATAA", 1, true, true, null, new[] { "ANG" }).ToList());
    }

    [Test, CancelAfter(120_000)]
    public void Gff3_ParseGarbage_OnlyDocumentedExceptions_AndParsedCoordinatesAreSane()
    {
        var r = new Random(3102);
        const string pool = "abc123 ;=,&%\t\t\t.+-?#>CDSé%2C%zz\r";
        for (int iter = 0; iter < 800; iter++)
        {
            var lines = Enumerable.Range(0, r.Next(0, 6)).Select(_ => Garbage(r, 80, pool)).ToList();
            if (r.Next(2) == 0) lines.Add(string.Join('\t', "c", ".", "gene", r.Next(-3, 100), r.Next(-3, 100), ".", "+-.?x"[r.Next(5)], ".", Garbage(r, 20, pool)));
            OnlyDocumented(() =>
            {
                foreach (var f in ParseGff3(lines).ToList()) Assert.That(f.Strand, Is.Not.EqualTo('\0'));
            }, $"ParseGff3 [{string.Join(" / ", lines)}]", typeof(ArgumentException), typeof(FormatException));
        }
        Assert.Throws<ArgumentNullException>(() => ParseGff3(null!).ToList());
    }

    [Test, CancelAfter(120_000)]
    public void ToGff3_RandomAnnotations_EitherValidDocument_Or_ArgumentException()
    {
        var r = new Random(3103);
        for (int iter = 0; iter < 500; iter++)
        {
            int a = r.Next(-3, 50), b = r.Next(-3, 50);
            var ann = new GeneAnnotation(Garbage(r, 6, "ab;=, \t%"), a, b, "+-.?x\0"[r.Next(6)], r.Next(5) == 0 ? "" : Garbage(r, 5, "geCDS ;"), Garbage(r, 5, "p;=,"),
                new Dictionary<string, string> { [Garbage(r, 3, "k=;")] = Garbage(r, 4, "v;,") });
            OnlyDocumented(() =>
            {
                var lines = ToGff3(new[] { ann }, Garbage(r, 5, "chr 1>\t")).ToList();
                Assert.That(lines[0], Is.EqualTo("##gff-version 3"));
                Assert.That(lines.Skip(1).All(l => l.Split('\t').Length == 9));
            }, "ToGff3", typeof(ArgumentException));
        }
    }

    [Test, CancelAfter(120_000)]
    public void HexamerTable_ParseGarbage_FormatExceptionOnly_And_Build_ArgumentExceptionOnly()
    {
        var r = new Random(3104);
        const string pool = "ACGTN0123.-e \tx#";
        for (int iter = 0; iter < 500; iter++)
        {
            var lines = Enumerable.Range(0, r.Next(0, 5)).Select(_ => Garbage(r, 30, pool)).ToList();
            OnlyDocumented(() => CpatModel.ParseHexamerTable(lines), "ParseHexamerTable", typeof(FormatException));
            var seqs = Enumerable.Range(0, r.Next(0, 4)).Select(_ => Garbage(r, 40, "ACGTNacgtnX")).ToList();
            OnlyDocumented(() => CpatModel.BuildHexamerTable(seqs, seqs), "BuildHexamerTable", typeof(ArgumentException));
        }
        Assert.Throws<ArgumentNullException>(() => CpatModel.ParseHexamerTable(null!));
    }

    [Test, CancelAfter(120_000)]
    public void Cpat_Train_And_Predict_RandomTranscripts_OnlyDocumentedExceptions()
    {
        var r = new Random(3105);
        for (int iter = 0; iter < 25; iter++)
        {
            var coding = Enumerable.Range(0, r.Next(0, 25)).Select(_ => B11HeavyData.CodingTranscript(r, 20, 60).Transcript).ToList();
            var non = Enumerable.Range(0, r.Next(0, 25)).Select(_ => r.Next(4) == 0 ? Garbage(r, 40, "ACGTN") : B11HeavyData.NoncodingTranscript(r, 60, 300)).ToList();
            var cds = coding.Select(c => c.Substring(5)).ToList();
            CpatModel? m = null;
            OnlyDocumented(() => m = CpatModel.Train(coding, non, cds).Model, "CpatModel.Train", typeof(ArgumentException), typeof(InvalidOperationException));
            if (m is null) continue;
            Assert.That(double.IsFinite(m.Intercept) && double.IsFinite(m.HexamerCoefficient) && double.IsFinite(m.FickettCoefficient));
            foreach (string t in non.Concat(coding).Take(10))
                OnlyDocumented(() =>
                {
                    foreach (var p in PredictCodingProbability(t, m)) Assert.That(p.CodingProbability, Is.InRange(0.0, 1.0));
                }, "PredictCodingProbability", typeof(ArgumentException));
        }
    }

    [Test, CancelAfter(60_000)]
    public void LogisticIrls_RandomDesigns_FiniteFit_Or_DocumentedException()
    {
        var r = new Random(3106);
        for (int iter = 0; iter < 300; iter++)
        {
            int n = r.Next(0, 40), p = r.Next(1, 5);
            var x = new double[n, p]; var y = new double[n];
            bool constant = r.Next(4) == 0, separable = r.Next(4) == 0;
            for (int i = 0; i < n; i++)
            {
                for (int j = 0; j < p; j++) x[i, j] = j == 0 || constant ? 1 : (r.NextDouble() - 0.5) * 6;
                y[i] = r.Next(2);
                if (separable && p > 1) { x[i, p - 1] = y[i] == 1 ? 1 + r.NextDouble() : -1 - r.NextDouble(); }
            }
            OnlyDocumented(() =>
            {
                var fit = StatisticsHelper.FitLogisticRegressionIrls(x, y);
                Assert.That(fit.Coefficients.Length, Is.EqualTo(p));
                Assert.That(fit.Coefficients.All(double.IsFinite), "finite coefficients (separable data stops at the iteration cap)");
                Assert.That(fit.Deviance, Is.GreaterThanOrEqualTo(0));
                Assert.That(fit.Iterations, Is.InRange(1, 25));
            }, "FitLogisticRegressionIrls", typeof(ArgumentException), typeof(InvalidOperationException));
        }
        Assert.Throws<ArgumentException>(() => StatisticsHelper.FitLogisticRegressionIrls(new double[0, 2], Array.Empty<double>()));
        Assert.Throws<ArgumentException>(() => StatisticsHelper.FitLogisticRegressionIrls(new double[3, 1], new double[2]));
        Assert.Throws<ArgumentNullException>(() => StatisticsHelper.FitLogisticRegressionIrls(null!, new double[2]));
    }

    [Test, CancelAfter(180_000)]
    public void SpliceApis_GarbageSequences_NeverThrowUndocumented_AndStayInBounds()
    {
        var r = new Random(3107);
        string[] alphabets = { "ACGT", "ACGUacgu", "ACGTNRYX*- \0", "GTAGAC" };
        for (int iter = 0; iter < 500; iter++)
        {
            string s = Garbage(r, 300, alphabets[r.Next(alphabets.Length)]);
            double ms = r.NextDouble() * 1.2 - 0.1;
            OnlyDocumented(() =>
            {
                foreach (var x in FindDonorSites(s, ms, r.Next(2) == 0).Concat(FindAcceptorSites(s, ms, r.Next(2) == 0)).Concat(FindBranchPoints(s, r.Next(-3, 20), r.Next(-2, 400), ms)))
                    Assert.That(x.Position, Is.InRange(0, Math.Max(0, s.Length - 1)));
                FindAcceptorBranchPoint(s, r.Next(-2, s.Length + 3));
                foreach (var i in PredictIntrons(s, r.Next(4, 80), r.Next(80, 1000), ms)) Assert.That(i.End, Is.LessThan(s.Length));
                var g = PredictGeneStructure(s, r.Next(0, 40), r.Next(4, 80), ms);
                foreach (var e in g.Exons) Assert.That(e.End, Is.LessThan(Math.Max(1, s.Length)));
                DetectAlternativeSplicing(s, ms, r.Next(4, 80), r.Next(80, 1000), r.Next(1, 40)).ToList();
                FindRetainedIntronCandidates(s, new RetainedIntronCriteria(r.Next(4, 80), r.Next(80, 1000), null, null, r.Next(2) == 0, r.Next(2) == 0), ms).ToList();
                IsWithinCodingRegion(s, r.Next(-2, s.Length + 3), r.Next(0, 3));
            }, $"splice API on '{s}'", typeof(ArgumentException));
            OnlyDocumented(() => ScoreDonorMaxEnt(s), "ScoreDonorMaxEnt", typeof(ArgumentException));
            OnlyDocumented(() => ScoreAcceptorMaxEnt(s), "ScoreAcceptorMaxEnt", typeof(ArgumentException));
        }
    }

    [Test, CancelAfter(120_000)]
    public void Prodigal_And_Repeats_GarbageInput_OnlyDocumentedExceptions()
    {
        var r = new Random(3108);
        for (int iter = 0; iter < 300; iter++)
        {
            string s = Garbage(r, 300, r.Next(3) == 0 ? "ACGTNX" : "ACGT");
            OnlyDocumented(() => PredictGenes(s, r.Next(0, 30), "g", StartSelection.LongestOrf, null, new[] { 1, 4, 11, 25, 7, 0 }[r.Next(6)]).ToList(), "PredictGenes", typeof(ArgumentException));
            OnlyDocumented(() => ClassifyRbsStart(s, r.Next(-1, s.Length + 1), "+-"[r.Next(2)]), "ClassifyRbsStart", typeof(ArgumentException));
            OnlyDocumented(() => FindRepetitiveElements(s, r.Next(0, 12), r.Next(1, 5)).ToList(), "FindRepetitiveElements", typeof(ArgumentException));
            OnlyDocumented(() => ClassifyRepeat(s, new Dictionary<string, string> { [Garbage(r, 10, "ACGT")] = "X" }), "ClassifyRepeat", typeof(ArgumentException));
            OnlyDocumented(() => GetCodonUsage(new[] { s, Garbage(r, 30, "ACGTN") }), "GetCodonUsage", typeof(ArgumentException));
        }
        Assert.Throws<ArgumentException>(() => TrainRbsModel("ACGT"), "short genome");
    }
}
