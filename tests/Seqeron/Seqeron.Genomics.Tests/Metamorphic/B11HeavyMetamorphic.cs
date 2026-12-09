using static Seqeron.Genomics.Annotation.GenomeAnnotator;
using static Seqeron.Genomics.Annotation.SpliceSitePredictor;

namespace Seqeron.Genomics.Tests.Metamorphic;

/// <summary>
/// Heavy-tier metamorphic relations for batch B11 (Annotation / Splicing, F7-F62). Each relation follows from the definition
/// (strand symmetry of an ORF caller, independence of records separated by a stop-in-all-frames spacer, case / T=U
/// normalisation, additive pooled counts, row-order and duplication behaviour of the logistic ML fit), with no hard-coded oracle.
/// </summary>
[TestFixture]
[Category("Metamorphic")]
[Category("Annotation")]
public class B11HeavyMetamorphic
{
    private const string Spacer = "TTAATTAATTAA"; // Prodigal record spacer: a stop codon in each of the three frames

    [Test, CancelAfter(120_000)]
    public void PredictGenes_ReverseComplement_MirrorsGeneSet()
    {
        var r = new Random(2101);
        int seen = 0;
        for (int iter = 0; iter < 40; iter++)
        {
            string s = B11HeavyData.Dna(r, 150, 900);
            int L = s.Length;
            var a = PredictGenes(s, 10).Select(g => (Start: L - g.End, End: L - g.Start, Strand: g.Strand == '+' ? '-' : '+')).OrderBy(x => x).ToList();
            var b = PredictGenes(B11HeavyData.Rc(s), 10).Select(g => (g.Start, g.End, g.Strand)).OrderBy(x => x).ToList();
            Assert.That(b, Is.EqualTo(a), $"iter {iter}");
            seen += a.Count;
        }
        Assert.That(seen, Is.GreaterThan(20));
    }

    [Test, CancelAfter(120_000)]
    public void FindOrfs_SpacerSeparatedRecords_AreIndependent()
    {
        var r = new Random(2102);
        int seen = 0;
        for (int iter = 0; iter < 40; iter++)
        {
            string a = B11HeavyData.Dna(r, 80, 500) + "G";        // ends with G: no reverse-strand start straddles the spacer
            string b = "C" + B11HeavyData.Dna(r, 80, 500);        // starts with C: no forward start straddles the spacer
            int shift = a.Length + Spacer.Length;
            static List<(int, int, bool, string)> K(IEnumerable<OpenReadingFrame> o, int sh = 0) =>
                o.Select(x => (x.Start + sh, x.End + sh, x.IsReverseComplement, x.ProteinSequence)).ToList();
            var expected = K(FindOrfs(a, 4)).Concat(K(FindOrfs(b, 4), shift)).OrderBy(x => x).ToList();
            // ORFs that run into the spacer (a stop in every frame) are new by construction; every ORF wholly inside a record is unchanged.
            var joined = K(FindOrfs(a + Spacer + b, 4)).Where(x => x.Item2 <= a.Length || x.Item1 >= shift).OrderBy(x => x).ToList();
            Assert.That(joined, Is.EqualTo(expected), $"iter {iter} aLen={a.Length} shift={shift}");
            seen += expected.Count;
        }
        Assert.That(seen, Is.GreaterThan(40));
    }

    [Test, CancelAfter(120_000)]
    public void SpliceFinders_AreCaseAndTUInvariant_AndMinScoreIsMonotone()
    {
        var r = new Random(2103);
        static List<(int, int, IntronType, double)> I(IEnumerable<Intron> x) => x.Select(i => (i.Start, i.End, i.Type, i.Score)).ToList();
        static List<(int, SpliceSiteType, double)> S(IEnumerable<SpliceSite> x) => x.Select(i => (i.Position, i.Type, i.Score)).ToList();
        for (int iter = 0; iter < 30; iter++)
        {
            string s = B11HeavyData.SplicedGene(r, 2);
            string v = B11HeavyData.MixCase(r, B11HeavyData.ToRna(s));
            Assert.That(I(PredictIntrons(v, 30, 5000, 0.3)), Is.EqualTo(I(PredictIntrons(s, 30, 5000, 0.3))));
            Assert.That(S(FindDonorSites(v, 0.2, true)), Is.EqualTo(S(FindDonorSites(s, 0.2, true))));
            Assert.That(S(FindAcceptorSites(v, 0.2, true)), Is.EqualTo(S(FindAcceptorSites(s, 0.2, true))));
            Assert.That(S(FindBranchPoints(v, 0, -1, 0.2)), Is.EqualTo(S(FindBranchPoints(s, 0, -1, 0.2))));
            var g1 = PredictGeneStructure(s, 20, 30, 0.3); var g2 = PredictGeneStructure(v, 20, 30, 0.3);
            Assert.That(g2.Exons.Select(e => (e.Start, e.End, e.Type, e.Phase)), Is.EqualTo(g1.Exons.Select(e => (e.Start, e.End, e.Type, e.Phase))));
            Assert.That(I(g2.Introns), Is.EqualTo(I(g1.Introns)));
            Assert.That(g2.OverallScore, Is.EqualTo(g1.OverallScore));
            Assert.That(DetectAlternativeSplicing(v, 0.3, 30, 5000, 20).ToList(), Is.EqualTo(DetectAlternativeSplicing(s, 0.3, 30, 5000, 20).ToList()));
            Assert.That(I(FindRetainedIntronCandidates(v, new RetainedIntronCriteria(30, 5000, null, null, false, false), 0.3)),
                Is.EqualTo(I(FindRetainedIntronCandidates(s, new RetainedIntronCriteria(30, 5000, null, null, false, false), 0.3))));

            var lo = I(PredictIntrons(s, 30, 5000, 0.3)); var hi = I(PredictIntrons(s, 30, 5000, 0.6));
            Assert.That(lo.Select(x => (x.Item1, x.Item2)), Is.SupersetOf(hi.Select(x => (x.Item1, x.Item2))), "higher minScore -> subset");
            Assert.That(hi.All(x => x.Item4 >= 0.6));
        }
    }

    [Test, CancelAfter(120_000)]
    public void PredictIntrons_PrependedFlank_ShiftsEveryIntronCoordinate()
    {
        var r = new Random(2104);
        for (int iter = 0; iter < 30; iter++)
        {
            string s = B11HeavyData.SplicedGene(r, 2);
            int k = r.Next(1, 50);
            var a = PredictIntrons(s, 30, 5000, 0.3).Select(i => (i.Start + k, i.End + k)).ToList();
            var b = PredictIntrons(B11HeavyData.Dna(r, k, k) + s, 30, 5000, 0.3).Select(i => (i.Start, i.End)).ToList();
            Assert.That(b, Is.SupersetOf(a), "intron pairs are position-relative (site types may only gain placements to the left)");
        }
    }

    [Test, CancelAfter(120_000)]
    public void Rscu_DuplicatingEverySequence_LeavesRscuUnchanged()
    {
        var r = new Random(2105);
        for (int iter = 0; iter < 30; iter++)
        {
            var seqs = Enumerable.Range(0, 3).Select(_ => string.Concat(Enumerable.Range(0, r.Next(5, 50)).Select(__ => B11HeavyData.Dna(r, 3, 3)))).ToList();
            var once = GetCodonUsage(seqs); var twice = GetCodonUsage(seqs.Concat(seqs).ToList());
            foreach (var (k, v) in once) Assert.That(twice[k], Is.EqualTo(v).Within(1e-12));
        }
    }

    [Test, CancelAfter(120_000)]
    public void Cpat_PredictCodingProbability_CaseAndTUInvariant_FickettToo()
    {
        var r = new Random(2106);
        var tx = new List<string>(); var cds = new List<string>();
        for (int i = 0; i < 30; i++) { var (t, c) = B11HeavyData.CodingTranscript(r); tx.Add(t); cds.Add(c); }
        var nc = Enumerable.Range(0, 30).Select(_ => B11HeavyData.NoncodingTranscript(r)).ToList();
        var model = CpatModel.Train(tx, nc, cds).Model;
        foreach (string t in tx.Take(8).Concat(nc.Take(8)))
        {
            var a = PredictCodingProbability(t, model).Select(p => p.CodingProbability).ToList();
            var b = PredictCodingProbability(t.ToLowerInvariant(), model).Select(p => p.CodingProbability).ToList();
            Assert.That(b, Is.EqualTo(a));
            Assert.That(CalculateFickettScore(B11HeavyData.ToRna(t).Replace('U', 'T').ToLowerInvariant(), FickettTableSet.Cpat), Is.EqualTo(CalculateFickettScore(t, FickettTableSet.Cpat)));
        }
    }

    [Test, CancelAfter(60_000)]
    public void LogisticIrls_DuplicatedDataset_KeepsCoefficients_AndDoublesDeviance()
    {
        var r = new Random(2107);
        for (int iter = 0; iter < 15; iter++)
        {
            int n = r.Next(60, 120), p = 3;
            var x = new double[n, p]; var y = new double[n];
            for (int i = 0; i < n; i++)
            {
                x[i, 0] = 1; x[i, 1] = (r.NextDouble() - 0.5) * 4; x[i, 2] = (r.NextDouble() - 0.5) * 4;
                y[i] = r.NextDouble() < 1 / (1 + Math.Exp(-(0.2 + 0.8 * x[i, 1] - 0.5 * x[i, 2]))) ? 1 : 0;
            }
            var x2 = new double[2 * n, p]; var y2 = new double[2 * n];
            for (int i = 0; i < 2 * n; i++) { y2[i] = y[i % n]; for (int j = 0; j < p; j++) x2[i, j] = x[i % n, j]; }
            var a = StatisticsHelper.FitLogisticRegressionIrls(x, y, 100, 1e-12);
            var b = StatisticsHelper.FitLogisticRegressionIrls(x2, y2, 100, 1e-12);
            for (int j = 0; j < p; j++) Assert.That(b.Coefficients[j], Is.EqualTo(a.Coefficients[j]).Within(1e-6));
            Assert.That(b.Deviance, Is.EqualTo(2 * a.Deviance).Within(1e-5));
        }
    }

    [Test, CancelAfter(60_000)]
    public void ToGff3_AnnotationOrder_IsLineOrder_AndIdPrefixChangesOnlyId()
    {
        var r = new Random(2108);
        for (int iter = 0; iter < 30; iter++)
        {
            var anns = Enumerable.Range(0, r.Next(2, 8)).Select(i => new GeneAnnotation($"g{i}", i * 50, i * 50 + 40, "+-"[r.Next(2)],
                new[] { "gene", "exon", "mRNA" }[r.Next(3)], "p" + i, new Dictionary<string, string> { ["k"] = "v" })).ToList();
            var lines = ToGff3(anns, "c").Skip(1).ToList();
            var rev = ToGff3(Enumerable.Reverse(anns).ToList(), "c").Skip(1).ToList();
            Assert.That(rev, Is.EqualTo(Enumerable.Reverse(lines).ToList()), "non-CDS rows are independent of each other");
            var renamed = ToGff3(anns.Select(a => a with { GeneId = "X" + a.GeneId }).ToList(), "c").Skip(1).ToList();
            for (int i = 0; i < lines.Count; i++)
            {
                var f1 = lines[i].Split('\t'); var f2 = renamed[i].Split('\t');
                Assert.That(f2.Take(8), Is.EqualTo(f1.Take(8)), "only column 9 depends on the id");
                Assert.That(f2[8], Is.EqualTo(f1[8].Replace("ID=g", "ID=Xg")));
            }
        }
    }
}
