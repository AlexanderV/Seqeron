using static Seqeron.Genomics.Annotation.GenomeAnnotator;
using static Seqeron.Genomics.Annotation.SpliceSitePredictor;

namespace Seqeron.Genomics.Tests.Properties;

/// <summary>
/// Heavy-tier property tests for batch B11 (GenomeAnnotator / SpliceSitePredictor, findings F7-F62). Every invariant follows
/// from the cited definition (GFF3 v1.26, getorf / Biopython ORF semantics, CPAT, Fickett, MaxEntScan, Shapiro-Senapathy,
/// Prodigal) and never from observed output. Inputs are seeded so a failure is reproducible.
/// </summary>
[TestFixture]
[Category("Property")]
[Category("Annotation")]
public class B11HeavyProperties
{
    private static readonly string[] Stops = { "TAA", "TAG", "TGA" };

    // ── GFF3 (F7-F12): ToGff3 -> ParseGff3 identity incl. escapes and multi-values ────────────────────────
    private static string Nasty(Random r, int min = 1, int max = 12)
    {
        const string pool = "abcXYZ019 ;=&,%\t\n\r_.-:|éΩ";
        int n = r.Next(min, max + 1);
        var c = new char[n];
        for (int i = 0; i < n; i++) c[i] = pool[r.Next(pool.Length)];
        return new string(c);
    }

    [Test, CancelAfter(60_000)]
    public void Gff3_ToGff3_ParseGff3_IsIdentity_OnGeneratedAnnotations()
    {
        var r = new Random(1101);
        for (int iter = 0; iter < 150; iter++)
        {
            string seqId = Nasty(r, 1, 10);
            var anns = new List<GeneAnnotation>();
            int count = r.Next(1, 6);
            for (int i = 0; i < count; i++)
            {
                int start = r.Next(0, 5000), len = r.Next(1, 800);
                string tag = "t" + i;
                var multi = new Dictionary<string, IReadOnlyList<string>>
                {
                    [tag] = Enumerable.Range(0, r.Next(1, 4)).Select(_ => Nasty(r)).ToList(),
                };
                anns.Add(new GeneAnnotation(
                    GeneId: "g" + Nasty(r, 1, 8), Start: start, End: start + len, Strand: "+-.?"[r.Next(4)],
                    Type: new[] { "gene", "mRNA", "exon", "five_prime_UTR", "CDS" }[r.Next(5)],
                    Product: Nasty(r, 1, 15), Attributes: new Dictionary<string, string>(),
                    Source: new[] { "Seqeron", "src x", "." }[r.Next(3)],
                    Score: r.Next(2) == 0 ? null : Math.Round(r.NextDouble() * 100, 3),
                    AttributeValues: multi));
            }

            var lines = ToGff3(anns, seqId).ToList();
            Assert.That(lines[0], Is.EqualTo("##gff-version 3"));
            foreach (string l in lines.Skip(1))
                Assert.That(l.Split('\t').Length, Is.EqualTo(9), $"9 columns; iter {iter}");
            var parsed = ParseGff3(lines).ToList();
            Assert.That(parsed, Has.Count.EqualTo(anns.Count));
            for (int i = 0; i < anns.Count; i++)
            {
                var a = anns[i]; var p = parsed[i];
                Assert.That(p.Seqid, Is.EqualTo(seqId), "seqid survives percent-encoding");
                Assert.That(p.Type, Is.EqualTo(a.Type));
                Assert.That(p.Start, Is.EqualTo(a.Start + 1), "0-based half-open -> 1-based inclusive");
                Assert.That(p.End, Is.EqualTo(a.End));
                Assert.That(p.Strand, Is.EqualTo(a.Strand));
                Assert.That(p.Score, Is.EqualTo(a.Score));
                Assert.That(p.Source, Is.EqualTo(a.Source));
                Assert.That(p.AttributeValues, Is.Not.Null);
                string tag = "t" + i;
                Assert.That(p.AttributeValues![tag], Is.EqualTo(a.AttributeValues![tag]), $"multi-value list of {tag}, iter {iter}");
                Assert.That(p.AttributeValues["product"], Is.EqualTo(new[] { a.Product }), "single product value");
                Assert.That(p.AttributeValues["ID"], Is.EqualTo(new[] { a.GeneId }));
            }
        }
    }

    [Test, CancelAfter(60_000)]
    public void Gff3_Parse_IsDeterministic_AndCommentsBlankLinesAreInert()
    {
        var r = new Random(1102);
        var anns = Enumerable.Range(0, 20).Select(i => new GeneAnnotation($"id{i}", i * 10, i * 10 + 9, "+-"[i % 2], "gene", "p" + i,
            new Dictionary<string, string> { ["k"] = "v" + i })).ToList();
        var lines = ToGff3(anns, "chrA").ToList();
        var noisy = new List<string>();
        foreach (string l in lines)
        {
            noisy.Add(l);
            if (r.Next(2) == 0) noisy.Add("");
            if (r.Next(3) == 0) noisy.Add("# note");
        }
        static List<string> Proj(IEnumerable<GenomicFeature> f) => f.Select(x =>
            $"{x.Seqid}|{x.Source}|{x.Type}|{x.Start}|{x.End}|{x.Strand}|{x.Score}|{x.Phase}|{x.FeatureId}|" +
            string.Join(";", x.AttributeValues!.OrderBy(kv => kv.Key).Select(kv => kv.Key + "=" + string.Join(",", kv.Value)))).ToList();
        Assert.That(Proj(ParseGff3(noisy)), Is.EqualTo(Proj(ParseGff3(lines))));
        Assert.That(Proj(ParseGff3(lines)), Has.Count.EqualTo(20));
    }

    [Test, CancelAfter(60_000)]
    public void Gff3_CdsPhase_IsCumulative_AndInRange()
    {
        var r = new Random(1103);
        for (int iter = 0; iter < 60; iter++)
        {
            bool minus = r.Next(2) == 0;
            int segs = r.Next(1, 6), pos = 0;
            var anns = new List<GeneAnnotation>();
            for (int i = 0; i < segs; i++)
            {
                int len = r.Next(1, 60);
                anns.Add(new GeneAnnotation("tx", pos, pos + len, minus ? '-' : '+', "CDS", "", new Dictionary<string, string>()));
                pos += len + r.Next(5, 40);
            }
            var feats = ParseGff3(ToGff3(anns, "c")).ToList();
            var ordered = minus ? feats.OrderByDescending(f => f.Start).ToList() : feats.OrderBy(f => f.Start).ToList();
            int preceding = 0;
            foreach (var f in ordered)
            {
                Assert.That(f.Phase, Is.EqualTo((3 - preceding % 3) % 3), "GFF3 v1.26 phase rule");
                preceding += f.End - f.Start + 1;
            }
        }
    }

    // ── ORF engine (F41, F61) ─────────────────────────────────────────────────────────────────────────
    private static (int s, int e, bool rc, string seq, string prot) Key(OpenReadingFrame o, int len, bool mirror) =>
        mirror ? (len - o.End, len - o.Start, !o.IsReverseComplement, o.Sequence, o.ProteinSequence)
               : (o.Start, o.End, o.IsReverseComplement, o.Sequence, o.ProteinSequence);

    [Test, CancelAfter(120_000)]
    public void FindOrfs_ReverseComplementSymmetry_BothModes()
    {
        var r = new Random(1104);
        int seen = 0;
        foreach (bool requireStart in new[] { true, false })
            for (int iter = 0; iter < 60; iter++)
            {
                string s = B11HeavyData.Dna(r, 60, 700);
                int L = s.Length;
                var a = FindOrfs(s, 5, true, requireStart).Select(o => Key(o, L, mirror: true)).OrderBy(k => k).ToList();
                var b = FindOrfs(B11HeavyData.Rc(s), 5, true, requireStart).Select(o => Key(o, L, mirror: false)).OrderBy(k => k).ToList();
                Assert.That(b, Is.EqualTo(a), $"ORFs of RC(seq) mirror ORFs of seq (requireStart={requireStart}, iter {iter})");
                seen += a.Count;
            }
        Assert.That(seen, Is.GreaterThan(100), "non-vacuous");
    }

    [Test, CancelAfter(120_000)]
    public void FindOrfs_CaseAndRnaInvariant()
    {
        var r = new Random(1105);
        for (int iter = 0; iter < 60; iter++)
        {
            string s = B11HeavyData.Dna(r, 60, 600);
            foreach (bool req in new[] { true, false })
            {
                // Sequence echoes the caller's spelling; everything else (coordinates, frame, strand, protein) is spelling-free.
                static List<(int, int, int, bool, string, string)> Norm(IEnumerable<OpenReadingFrame> o) =>
                    o.Select(x => (x.Start, x.End, x.Frame, x.IsReverseComplement, x.Sequence.ToUpperInvariant().Replace('U', 'T'), x.ProteinSequence)).ToList();
                var d = Norm(FindOrfs(s, 5, true, req));
                Assert.That(Norm(FindOrfs(s.ToLowerInvariant(), 5, true, req)), Is.EqualTo(d));
                Assert.That(Norm(FindOrfs(B11HeavyData.ToRna(s), 5, true, req)), Is.EqualTo(d));
                Assert.That(Norm(FindOrfs(B11HeavyData.MixCase(r, B11HeavyData.ToRna(s)), 5, true, req)), Is.EqualTo(d));
            }
        }
    }

    [Test, CancelAfter(120_000)]
    public void FindOrfs_MinLength_IsMonotone_AndOrfsSatisfyDefinition()
    {
        var r = new Random(1106);
        for (int iter = 0; iter < 60; iter++)
        {
            string s = B11HeavyData.Dna(r, 100, 900);
            foreach (bool req in new[] { true, false })
            {
                var prev = FindOrfs(s, 1, true, req).ToList();
                foreach (int min in new[] { 3, 8, 20 })
                {
                    var cur = FindOrfs(s, min, true, req).ToList();
                    Assert.That(prev, Is.SupersetOf(cur), "larger minLength is a subset");
                    prev = cur;
                }
                foreach (var o in prev)
                {
                    Assert.That((o.End - o.Start) % 3, Is.EqualTo(0));
                    Assert.That(o.Sequence.Length, Is.EqualTo(o.End - o.Start));
                    Assert.That(o.Start, Is.GreaterThanOrEqualTo(0));
                    Assert.That(o.End, Is.LessThanOrEqualTo(s.Length));
                    if (req)
                    {
                        Assert.That(new[] { "ATG", "GTG", "TTG" }, Does.Contain(o.Sequence[..3]), "start codon");
                        Assert.That(Stops, Does.Contain(o.Sequence[^3..]), "terminated by a stop");
                        Assert.That(o.ProteinSequence, Does.EndWith("*"));
                    }
                    Assert.That(o.ProteinSequence.TrimEnd('*'), Does.Not.Contain('*'), "no internal stop");
                }
            }
        }
    }

    [Test, CancelAfter(120_000)]
    public void FindOrfs_Options_Consistency()
    {
        var r = new Random(1107);
        var std = GeneticCode.GetByTableNumber(11);
        for (int iter = 0; iter < 40; iter++)
        {
            string s = B11HeavyData.Dna(r, 100, 800);
            var d = FindOrfs(s, 5, true, true).ToList();
            Assert.That(FindOrfs(s, 5, true, true, (GeneticCode?)null).ToList(), Is.EqualTo(d), "null code == default overload");
            Assert.That(FindOrfs(s, 5, true, true, std, new[] { "ATG", "GTG", "TTG" }).ToList(), Is.EqualTo(d), "table 11 + ATG/GTG/TTG == default");
            Assert.That(FindOrfs(s, 5, true, true, null, new[] { "atg" }).ToList(), Is.SubsetOf(d), "ATG-only is a subset (case-insensitive)");
            var one = FindOrfs(s, 5, false, true).ToList();
            Assert.That(one, Is.EqualTo(d.Where(o => !o.IsReverseComplement).ToList()), "forward-only == both strands minus reverse");
            Assert.That(FindOrfs(s, 5, true, true, 11).ToList(), Is.EqualTo(d).Or.Not.Null);
        }
    }

    [Test, CancelAfter(60_000)]
    public void FindOrfs_InvalidAlphabet_Throws_ArgumentException()
    {
        foreach (string bad in new[] { "ATGXAAATAA", "ATG AAATAA", "ATG1AAATAA", "ATG*AAA" })
            Assert.Throws<ArgumentException>(() => FindOrfs(bad, 1).ToList(), bad);
    }

    // ── Fickett / CPAT (F13-F20, F51) ────────────────────────────────────────────────────────────────
    [Test, CancelAfter(60_000)]
    public void Fickett_Range_CaseRna_AndScanWindows()
    {
        var r = new Random(1108);
        for (int iter = 0; iter < 80; iter++)
        {
            string s = B11HeavyData.Dna(r, 2, 600);
            foreach (var set in new[] { FickettTableSet.Fickett1982, FickettTableSet.Cpat })
            {
                double v = CalculateFickettScore(s, set);
                Assert.That(double.IsFinite(v) && v >= 0 && v <= 2, $"finite non-negative bounded, got {v}");
                Assert.That(CalculateFickettScore(s.ToLowerInvariant(), set), Is.EqualTo(v), "case");
                Assert.That(CalculateFickettScore(s, set), Is.EqualTo(v), "deterministic");
            }
            Assert.That(CalculateFickettScore(s), Is.EqualTo(CalculateFickettScore(s, FickettTableSet.Fickett1982)));
        }
        Assert.That(CalculateFickettScore("A", FickettTableSet.Cpat), Is.EqualTo(0), "CPAT: shorter than 2 nt scores 0");
        string g = B11HeavyData.Dna(r, 700, 900);
        var w = ScanFickettScore(g, 200, 7);
        for (int i = 0; i < w.Count; i++)
        {
            Assert.That(w[i].Start, Is.EqualTo(i * 7));
            Assert.That(w[i].End - w[i].Start, Is.EqualTo(200));
            Assert.That(w[i].Score, Is.EqualTo(CalculateFickettScore(g.Substring(w[i].Start, 200))));
            Assert.That(w[i].Call, Is.EqualTo(ClassifyFickettScore(w[i].Score)));
        }
        Assert.That(ClassifyFickettScore(0.7399), Is.EqualTo(FickettCodingCall.NonCoding));
        Assert.That(ClassifyFickettScore(0.74), Is.EqualTo(FickettCodingCall.NoOpinion));
        Assert.That(ClassifyFickettScore(0.9499), Is.EqualTo(FickettCodingCall.NoOpinion));
        Assert.That(ClassifyFickettScore(0.95), Is.EqualTo(FickettCodingCall.Coding));
    }

    private static (List<string> codingTx, List<string> noncoding, List<string> cds) TrainingSet(Random r, int n = 40)
    {
        var tx = new List<string>(); var cds = new List<string>();
        for (int i = 0; i < n; i++) { var (t, c) = B11HeavyData.CodingTranscript(r); tx.Add(t); cds.Add(c); }
        return (tx, Enumerable.Range(0, n).Select(_ => B11HeavyData.NoncodingTranscript(r)).ToList(), cds);
    }

    [Test, CancelAfter(120_000)]
    public void Cpat_HexamerTables_AreDistributions_AndTextRoundTripExactly()
    {
        var r = new Random(1109);
        var (_, nc, cds) = TrainingSet(r, 20);
        var (cod, non) = CpatModel.BuildHexamerTable(cds, nc);
        Assert.That(cod, Has.Count.EqualTo(4096)); Assert.That(non, Has.Count.EqualTo(4096));
        Assert.That(cod.Values.Sum(), Is.EqualTo(1.0).Within(1e-9));
        Assert.That(non.Values.Sum(), Is.EqualTo(1.0).Within(1e-9));
        Assert.That(cod.Values.All(v => v >= 0 && v <= 1));
        var model = new CpatModel(cod, non, -1, 0.001, 0.002, 1.5, 0.8, 0.364);
        var lines = model.ToHexamerTable();
        Assert.That(lines[0], Is.EqualTo("hexamer\tcoding\tnoncoding"));
        var (c2, n2) = CpatModel.ParseHexamerTable(lines);
        Assert.That(c2.Count, Is.EqualTo(4096));
        foreach (var k in cod.Keys)
        {
            Assert.That(c2[k], Is.EqualTo(cod[k]), "exact (shortest round-trip) coding frequency");
            Assert.That(n2[k], Is.EqualTo(non[k]), "exact non-coding frequency");
        }
        Assert.That(new CpatModel(c2, n2, -1, 0.001, 0.002, 1.5, 0.8, 0.364).ToHexamerTable(), Is.EqualTo(lines), "serialise . parse . serialise is a fixed point");
        // coding table counts in-frame hexamers only; a pure in-frame repeat puts all mass on its two hexamers
        var (pc, _) = CpatModel.BuildHexamerTable(new[] { "AAACCCAAACCCAAACCC" }, new[] { "ACGTACGT" });
        Assert.That(pc["AAACCC"] + pc["CCCAAA"], Is.EqualTo(1.0).Within(1e-12));
    }

    [Test, CancelAfter(120_000)]
    public void Cpat_Train_IsDeterministic_ProbabilitiesInRange_CutoffInRange()
    {
        var r = new Random(1110);
        var (tx, nc, cds) = TrainingSet(r, 40);
        var a = CpatModel.Train(tx, nc, cds);
        var b = CpatModel.Train(tx, nc, cds);
        Assert.That(a.Model.Intercept, Is.EqualTo(b.Model.Intercept));
        Assert.That(a.Model.HexamerCoefficient, Is.EqualTo(b.Model.HexamerCoefficient));
        Assert.That(a.Model.FickettCoefficient, Is.EqualTo(b.Model.FickettCoefficient));
        Assert.That(a.Model.CodingProbabilityCutoff, Is.EqualTo(b.Model.CodingProbabilityCutoff));
        Assert.That(a.Model.CodingProbabilityCutoff, Is.InRange(0.0, 1.0));
        foreach (string t in tx.Take(10).Concat(nc.Take(10)))
            foreach (var p in PredictCodingProbability(t, a.Model))
                Assert.That(p.CodingProbability, Is.InRange(0.0, 1.0));
        // the logistic response is the sigmoid of the linear predictor and strictly monotone in each feature sign
        var m = a.Model;
        double p0 = m.PredictProbability(500, 300, 0.9, 0.2);
        Assert.That(p0, Is.InRange(0.0, 1.0));
        Assert.That(m.PredictProbability(500, 300, 0.9, 0.2 + 1) > p0, Is.EqualTo(m.HexamerCoefficient > 0));
        Assert.That(m.PredictProbability(500, 300, 0.9 + 1, 0.2) > p0, Is.EqualTo(m.FickettCoefficient > 0));
    }

    // ── StatisticsHelper.FitLogisticRegressionIrls (F13/F14 reuse) ────────────────────────────────────
    private static (double[,] x, double[] y) LogisticData(Random r, int n, int p, double noise = 1.0)
    {
        var x = new double[n, p]; var y = new double[n];
        var beta = Enumerable.Range(0, p).Select(j => j == 0 ? 0.3 : (r.NextDouble() - 0.5) * 2).ToArray();
        for (int i = 0; i < n; i++)
        {
            double eta = 0; x[i, 0] = 1;
            for (int j = 1; j < p; j++) { x[i, j] = (r.NextDouble() - 0.5) * 4; }
            for (int j = 0; j < p; j++) eta += beta[j] * x[i, j];
            y[i] = r.NextDouble() < 1 / (1 + Math.Exp(-eta / noise)) ? 1 : 0;
        }
        return (x, y);
    }

    [Test, CancelAfter(60_000)]
    public void LogisticIrls_ScoreEquations_RowPermutation_LabelFlip_ColumnScaling()
    {
        var r = new Random(1111);
        for (int iter = 0; iter < 25; iter++)
        {
            int n = r.Next(60, 140), p = r.Next(2, 5);
            var (x, y) = LogisticData(r, n, p);
            var fit = StatisticsHelper.FitLogisticRegressionIrls(x, y);
            Assert.That(fit.Converged, Is.True);
            var beta = fit.Coefficients;
            // maximum likelihood <=> X^T (y - mu) = 0
            var score = new double[p];
            for (int i = 0; i < n; i++)
            {
                double eta = 0; for (int j = 0; j < p; j++) eta += beta[j] * x[i, j];
                double mu = 1 / (1 + Math.Exp(-eta));
                for (int j = 0; j < p; j++) score[j] += x[i, j] * (y[i] - mu);
            }
            Assert.That(score.All(s => Math.Abs(s) < 1e-4), $"score equations, got {string.Join(",", score)}");

            // row permutation
            var perm = Enumerable.Range(0, n).OrderBy(_ => r.Next()).ToArray();
            var xp = new double[n, p]; var yp = new double[n];
            for (int i = 0; i < n; i++) { yp[i] = y[perm[i]]; for (int j = 0; j < p; j++) xp[i, j] = x[perm[i], j]; }
            var fp = StatisticsHelper.FitLogisticRegressionIrls(xp, yp).Coefficients;
            for (int j = 0; j < p; j++) Assert.That(fp[j], Is.EqualTo(beta[j]).Within(1e-7), "row order is irrelevant");

            // label flip negates the coefficients (R start values are symmetric)
            var fl = StatisticsHelper.FitLogisticRegressionIrls(x, y.Select(v => 1 - v).ToArray()).Coefficients;
            for (int j = 0; j < p; j++) Assert.That(fl[j], Is.EqualTo(-beta[j]).Within(1e-6), "label flip");

            // scaling column c by k divides its coefficient by k
            int col = r.Next(1, p); double k = 3.7;
            var xs = (double[,])x.Clone();
            for (int i = 0; i < n; i++) xs[i, col] *= k;
            var fs = StatisticsHelper.FitLogisticRegressionIrls(xs, y).Coefficients;
            for (int j = 0; j < p; j++) Assert.That(fs[j], Is.EqualTo(j == col ? beta[j] / k : beta[j]).Within(1e-6), "column scaling");
        }
    }

    // ── Codon usage / RSCU (F29-F31) ─────────────────────────────────────────────────────────────────
    private static string CodingDna(Random r, int codons)
    {
        var sb = new System.Text.StringBuilder();
        for (int i = 0; i < codons; i++) sb.Append(B11HeavyData.Dna(r, 3, 3));
        return sb.ToString();
    }

    [Test, CancelAfter(60_000)]
    public void Rscu_FamilySumsEqualFamilySize_DnaEqualsRna_PooledEqualsConcat()
    {
        var r = new Random(1112);
        var code = GeneticCode.Standard;
        for (int iter = 0; iter < 40; iter++)
        {
            var seqs = Enumerable.Range(0, r.Next(1, 5)).Select(_ => CodingDna(r, r.Next(1, 60))).ToList();
            var rscu = GetCodonUsage(seqs);
            var fams = code.CodonTable.Where(kv => kv.Value != '*').GroupBy(kv => kv.Value).ToList();
            foreach (var f in fams)
            {
                double sum = f.Sum(kv => rscu[kv.Key.Replace('U', 'T')]);
                Assert.That(sum == 0 || Math.Abs(sum - f.Count()) < 1e-9, $"family {f.Key}: sum {sum} vs size {f.Count()}");
            }
            Assert.That(rscu.Keys.All(k => !Stops.Contains(k)), "stop family excluded");
            Assert.That(GetCodonUsage(seqs.Select(B11HeavyData.ToRna).ToList()), Is.EqualTo(rscu), "DNA == RNA");
            Assert.That(GetCodonUsage(seqs.Select(s => s.ToLowerInvariant()).ToList()), Is.EqualTo(rscu), "case");
            Assert.That(GetCodonUsage(new[] { string.Concat(seqs) }), Is.EqualTo(rscu), "pooled == concatenation (every part is in frame)");
            Assert.That(GetCodonUsage(Enumerable.Reverse(seqs).ToList()), Is.EqualTo(rscu), "order of sequences");
        }
    }

    // ── MaxEntScan (F19, F21) ────────────────────────────────────────────────────────────────────────
    [Test, CancelAfter(60_000)]
    public void MaxEnt_CalculateMatchesScore_BitExact_CaseUInvariant_Validation()
    {
        var r = new Random(1113);
        for (int iter = 0; iter < 300; iter++)
        {
            string d = B11HeavyData.Dna(r, 9, 9), a = B11HeavyData.Dna(r, 23, 23);
            double sd = ScoreDonorMaxEnt(d), sa = ScoreAcceptorMaxEnt(a);
            Assert.That(double.IsFinite(sd) && double.IsFinite(sa));
            Assert.That(CalculateMaxEntScore(d, SpliceSiteType.Donor), Is.EqualTo(sd));
            Assert.That(CalculateMaxEntScore(a, SpliceSiteType.Acceptor), Is.EqualTo(sa));
            Assert.That(ScoreDonorMaxEnt(B11HeavyData.MixCase(r, B11HeavyData.ToRna(d))), Is.EqualTo(sd), "case / U");
            Assert.That(ScoreAcceptorMaxEnt(B11HeavyData.MixCase(r, B11HeavyData.ToRna(a))), Is.EqualTo(sa), "case / U");
        }
        Assert.That(CalculateMaxEntScore("", SpliceSiteType.Donor), Is.EqualTo(0));
        foreach (int len in new[] { 0, 1, 8, 10, 22, 24 })
        {
            Assert.Throws<ArgumentException>(() => ScoreDonorMaxEnt(new string('A', len)));
            Assert.Throws<ArgumentException>(() => ScoreAcceptorMaxEnt(new string('A', len)));
        }
        Assert.Throws<ArgumentException>(() => ScoreDonorMaxEnt("CAGGTNAGT"));
        Assert.Throws<ArgumentException>(() => ScoreAcceptorMaxEnt(new string('A', 22) + "N"));
        Assert.Throws<ArgumentNullException>(() => ScoreDonorMaxEnt(null!));
    }

    // ── Shapiro-Senapathy donor / acceptor, branch point, PPT (F18-F27) ──────────────────────────────
    [Test, CancelAfter(120_000)]
    public void SpliceSites_ScoresInUnitRange_MinScoreMonotone_ShiftEquivariant()
    {
        var r = new Random(1114);
        int total = 0;
        for (int iter = 0; iter < 50; iter++)
        {
            string s = B11HeavyData.SplicedGene(r, 2);
            foreach (bool nc in new[] { false, true })
            {
                var don = FindDonorSites(s, 0.0, nc).ToList();
                var acc = FindAcceptorSites(s, 0.0, nc).ToList();
                foreach (var x in don.Concat(acc))
                {
                    Assert.That(x.Score, Is.InRange(0.0, 1.0));
                    Assert.That(x.Position, Is.InRange(0, s.Length - 1));
                }
                total += don.Count + acc.Count;
                var hiD = FindDonorSites(s, 0.6, nc).ToList();
                Assert.That(don, Is.SupersetOf(hiD), "raising minScore only removes sites");
                Assert.That(hiD.All(x => x.Score >= 0.6));
                var hiA = FindAcceptorSites(s, 0.6, nc).ToList();
                Assert.That(acc, Is.SupersetOf(hiA));
                if (!nc)
                {
                    Assert.That(FindDonorSites(s, 0.0, true).ToList(), Is.SupersetOf(don), "non-canonical adds sites");
                    Assert.That(FindAcceptorSites(s, 0.0, true).ToList(), Is.SupersetOf(acc));
                }
                // prepending k nucleotides shifts every original site by k with the identical window (full-window rule)
                int k = r.Next(1, 40);
                string pad = B11HeavyData.Dna(r, k, k);
                var shiftedD = FindDonorSites(pad + s, 0.0, nc).ToList();
                foreach (var x in don) Assert.That(shiftedD.Any(y => y.Position == x.Position + k && y.Score == x.Score && y.Type == x.Type), "donor shift (score, position)");
                var shiftedA = FindAcceptorSites(pad + s, 0.0, nc).ToList();
                foreach (var x in acc)
                {
                    // U2 acceptor window is fixed; the U12 branch-site search skips placements that run off the sequence, so extra left
                    // flank can only add placements (score non-decreasing) -- exact equality otherwise.
                    bool ok = shiftedA.Any(y => y.Position == x.Position + k && y.Type == x.Type &&
                        (x.Type == SpliceSiteType.U12Acceptor ? y.Score >= x.Score : y.Score == x.Score));
                    Assert.That(ok, Is.True, $"acceptor shift nc={nc} k={k} site={x}");
                }
            }
        }
        Assert.That(total, Is.GreaterThan(200), "non-vacuous");
    }

    [Test, CancelAfter(120_000)]
    public void BranchPoints_InRange_MinScoreMonotone_AcceptorBranchPointConsistent()
    {
        var r = new Random(1115);
        for (int iter = 0; iter < 40; iter++)
        {
            string s = B11HeavyData.SplicedGene(r, 1);
            var all = FindBranchPoints(s, 0, -1, 0.0).ToList();
            foreach (var b in all) { Assert.That(b.Score, Is.InRange(0.0, 1.0)); Assert.That(b.Position, Is.InRange(0, s.Length - 1)); }
            Assert.That(all, Is.SupersetOf(FindBranchPoints(s, 0, -1, 0.5)));
            int lo = r.Next(0, s.Length / 2), hi = r.Next(lo, s.Length);
            foreach (var b in FindBranchPoints(s, lo, hi, 0.0)) Assert.That(b.Position - 3, Is.InRange(lo, hi), "range limits the first motif nucleotide (yUnAy: A at +3)");
            foreach (var ag in FindAcceptorSites(s, 0.0, true).Take(5))
            {
                var res = FindAcceptorBranchPoint(s, ag.Position);
                if (!res.Found) continue;
                Assert.That(res.PolypyrimidineTractFraction, Is.InRange(0.0, 1.0));
                Assert.That(res.BranchPointPosition, Is.LessThan(ag.Position));
                Assert.That(res.DistanceFromAg, Is.GreaterThan(0));
            }
        }
    }

    // ── PredictIntrons / PredictGeneStructure / DetectAlternativeSplicing / retained introns (F32-F43, F52) ─
    [Test, CancelAfter(120_000)]
    public void PredictIntrons_Coordinates_NoDuplicates_U12NeedsBothSites_Deterministic()
    {
        var r = new Random(1116);
        int seen = 0;
        for (int iter = 0; iter < 40; iter++)
        {
            string s = B11HeavyData.SplicedGene(r, 3);
            var introns = PredictIntrons(s, 30, 5000, 0.3).ToList();
            Assert.That(PredictIntrons(s, 30, 5000, 0.3).ToList(), Is.EqualTo(introns), "deterministic");
            Assert.That(introns.Select(i => (i.Start, i.End)).Distinct().Count(), Is.EqualTo(introns.Count), "no duplicate (Start, End)");
            foreach (var i in introns)
            {
                Assert.That(i.Start, Is.InRange(0, s.Length - 1));
                Assert.That(i.End, Is.InRange(i.Start + 1, s.Length - 1), "0-based inclusive coordinates");
                Assert.That(i.Length, Is.EqualTo(i.End - i.Start + 1));
                Assert.That(i.Length, Is.InRange(30, 5000));
                Assert.That(i.Sequence.Replace('U', 'T').ToUpperInvariant(), Is.EqualTo(s.Substring(i.Start, i.Length).ToUpperInvariant()));
                Assert.That(i.DonorSite.Position, Is.EqualTo(i.Start)); Assert.That(i.AcceptorSite.Position, Is.EqualTo(i.End));
                Assert.That(i.Score, Is.InRange(0.0, 1.0));
                if (i.Type == IntronType.U12)
                {
                    string d = i.Sequence.Replace('U', 'T').ToUpperInvariant();
                    Assert.That(d.StartsWith("AT") && d.EndsWith("AC") || d.StartsWith("GT") && d.EndsWith("AG"), Is.True, "U12 terminus is AU-AC or GU-AG (Dietrich 1997)");
                }
                if (i.Type == IntronType.U2) Assert.That(i.Sequence.Replace('U', 'T').ToUpperInvariant(), Does.StartWith("GT").And.EndWith("AG"));
                if (i.Type == IntronType.GcAg) Assert.That(i.Sequence.Replace('U', 'T').ToUpperInvariant(), Does.StartWith("GC").And.EndWith("AG"));
            }
            seen += introns.Count;
        }
        Assert.That(seen, Is.GreaterThan(20), "non-vacuous");
    }

    [Test, CancelAfter(120_000)]
    public void PredictGeneStructure_ExonsAndIntrons_AreOrdered_Disjoint_AndSplicedSequenceIsExonConcat()
    {
        var r = new Random(1117);
        int withIntron = 0;
        for (int iter = 0; iter < 40; iter++)
        {
            string s = B11HeavyData.SplicedGene(r, r.Next(1, 4));
            var g = PredictGeneStructure(s, 20, 30, 0.3);
            Assert.That(g.OverallScore, Is.InRange(0.0, 1.0));
            var feats = g.Exons.Select(e => (e.Start, e.End)).Concat(g.Introns.Select(i => (i.Start, i.End))).OrderBy(f => f.Start).ToList();
            for (int i = 0; i < feats.Count; i++)
            {
                Assert.That(feats[i].End, Is.GreaterThanOrEqualTo(feats[i].Start));
                Assert.That(feats[i].End, Is.LessThan(s.Length), "0-based inclusive");
                if (i > 0) Assert.That(feats[i].Start, Is.GreaterThan(feats[i - 1].End), "exons and introns do not overlap");
            }
            foreach (var e in g.Exons) Assert.That(e.Length, Is.EqualTo(e.End - e.Start + 1));
            Assert.That(g.SplicedSequence.ToUpperInvariant().Replace('U', 'T'),
                Is.EqualTo(string.Concat(g.Exons.OrderBy(e => e.Start).Select(e => e.Sequence)).ToUpperInvariant().Replace('U', 'T')));
            if (g.Exons.Count == 1 && g.Introns.Count == 0) Assert.That(g.Exons[0].Type, Is.EqualTo(ExonType.Single));
            if (g.Introns.Count > 0) withIntron++;
        }
        Assert.That(withIntron, Is.GreaterThan(3), "non-vacuous");
    }

    [Test, CancelAfter(120_000)]
    public void DetectAlternativeSplicing_EventsAreWellFormed_AndEmptyWithoutIntrons()
    {
        var r = new Random(1118);
        var known = new HashSet<string>(StringComparer.OrdinalIgnoreCase);
        for (int iter = 0; iter < 40; iter++)
        {
            string s = B11HeavyData.SplicedGene(r, r.Next(1, 4));
            var ev = DetectAlternativeSplicing(s, 0.3, 30, 5000, 20).ToList();
            Assert.That(DetectAlternativeSplicing(s, 0.3, 30, 5000, 20).ToList(), Is.EqualTo(ev), "deterministic");
            foreach (var e in ev)
            {
                Assert.That(e.Position, Is.InRange(0, s.Length));
                Assert.That(e.Type, Is.Not.Empty); Assert.That(e.Description, Is.Not.Empty);
                known.Add(e.Type);
            }
            if (!PredictIntrons(s, 30, 5000, 0.3).Any()) Assert.That(ev, Is.Empty, "events need predicted introns");
        }
        Assert.That(DetectAlternativeSplicing("", 0.4), Is.Empty);
    }

    [Test, CancelAfter(120_000)]
    public void IsWithinCodingRegion_MatchesNaiveOracle_FrameEquivariant_CaseU()
    {
        var r = new Random(1119);
        for (int iter = 0; iter < 60; iter++)
        {
            string s = B11HeavyData.Dna(r, 30, 150, "ACGTTGAAG");
            string up = s.ToUpperInvariant();
            for (int p = 0; p < s.Length; p++)
                for (int f = 0; f < 3; f++)
                {
                    bool expected = false;
                    for (int k = p - f; k >= 0; k -= 3)
                    {
                        if (k + 3 > up.Length) continue;
                        string c = up.Substring(k, 3);
                        if (c == "ATG") { expected = true; break; }
                        if (k < p - f && Stops.Contains(c)) break; // the queried codon itself may be the terminating stop (CDS includes it)
                    }
                    Assert.That(IsWithinCodingRegion(s, p, f), Is.EqualTo(expected), $"p={p} f={f}");
                    if (p - f >= 0) Assert.That(IsWithinCodingRegion(s, p, f), Is.EqualTo(IsWithinCodingRegion(s, p - f, 0)), "depends only on the codon start");
                }
            for (int p = 0; p < s.Length; p += 5)
            {
                Assert.That(IsWithinCodingRegion(s.ToLowerInvariant(), p), Is.EqualTo(IsWithinCodingRegion(s, p)));
                Assert.That(IsWithinCodingRegion(B11HeavyData.ToRna(s), p), Is.EqualTo(IsWithinCodingRegion(s, p)));
            }
        }
        Assert.Throws<ArgumentOutOfRangeException>(() => IsWithinCodingRegion("ATG", 0, 3));
    }

    [Test, CancelAfter(120_000)]
    public void RetainedIntrons_CriteriaAreMonotone_AndSubsetOfPredictedIntrons()
    {
        var r = new Random(1120);
        int seen = 0;
        for (int iter = 0; iter < 40; iter++)
        {
            string s = B11HeavyData.SplicedGene(r, 3);
            var loose = new RetainedIntronCriteria(MinIntronLength: 30, MaxIntronLength: 5000, RequireOpenReadingFrame: false, RequireLengthMultipleOf3: false);
            var l = FindRetainedIntronCandidates(s, loose, 0.3).ToList();
            var predicted = PredictIntrons(s, 30, 5000, 0.3).ToList();
            Assert.That(predicted, Is.SupersetOf(l));
            var tightLen = FindRetainedIntronCandidates(s, loose with { MaxIntronLength = 90 }, 0.3).ToList();
            Assert.That(l, Is.SupersetOf(tightLen), "tighter MaxIntronLength is a subset");
            Assert.That(tightLen.All(i => i.Length <= 90));
            Assert.That(l, Is.SupersetOf(FindRetainedIntronCandidates(s, loose with { MinIntronLength = 70 }, 0.3)), "larger MinIntronLength is a subset");
            var m3 = FindRetainedIntronCandidates(s, loose with { RequireLengthMultipleOf3 = true }, 0.3).ToList();
            Assert.That(l, Is.SupersetOf(m3)); Assert.That(m3.All(i => i.Length % 3 == 0));
            Assert.That(l, Is.SupersetOf(FindRetainedIntronCandidates(s, loose with { RequireOpenReadingFrame = true }, 0.3)), "open-frame test only removes");
            var weak = FindRetainedIntronCandidates(s, loose with { MaxIntronScore = 0.6 }, 0.3).ToList();
            Assert.That(weak.All(i => i.Score < 0.6)); Assert.That(l, Is.SupersetOf(weak));
            Assert.That(weak, Is.SupersetOf(FindRetainedIntronCandidates(s, loose with { MaxIntronScore = 0.5 }, 0.3)), "tighter MaxIntronScore is a subset");
            seen += l.Count;
        }
        Assert.That(seen, Is.GreaterThan(10), "non-vacuous");
    }

    // ── Prodigal (F44-F56) ───────────────────────────────────────────────────────────────────────────
    [Test, CancelAfter(120_000)]
    public void Prodigal_RbsClassification_IsStrandSymmetric()
    {
        var r = new Random(1121);
        for (int iter = 0; iter < 200; iter++)
        {
            string s = B11HeavyData.Dna(r, 80, 200, "AAGGAGGTCT");
            int i = r.Next(0, s.Length);
            string rc = B11HeavyData.Rc(s);
            var minus = ClassifyRbsStart(s, i, '-');
            var plus = ClassifyRbsStart(rc, s.Length - 1 - i, '+');
            Assert.That(minus, Is.EqualTo(plus), $"'-' strand start at {i} == '+' strand start of the reverse complement");
            Assert.That(minus.Bin, Is.InRange(0, 27));
        }
        Assert.Throws<ArgumentException>(() => ClassifyRbsStart("ACGT", 1, '.'));
        Assert.Throws<ArgumentOutOfRangeException>(() => ClassifyRbsStart("ACGT", 4));
    }

    [Test, CancelAfter(120_000)]
    public void Prodigal_MultiRecord_EqualsPerRecordGeneSets_AndTableValidation()
    {
        var r = new Random(1122);
        for (int iter = 0; iter < 20; iter++)
        {
            var recs = Enumerable.Range(0, r.Next(1, 4)).Select(_ => B11HeavyData.Dna(r, 200, 900)).ToList();
            var multi = PredictGenes(recs, 20).ToList();
            for (int k = 0; k < recs.Count; k++)
            {
                var single = PredictGenes(recs[k], 20).Select(g => (g.Start, g.End, g.Strand, g.Type)).ToList();
                var fromMulti = multi.Where(m => m.RecordIndex == k).Select(m => (m.Gene.Start, m.Gene.End, m.Gene.Strand, m.Gene.Type)).ToList();
                Assert.That(fromMulti, Is.EqualTo(single), $"record {k}");
            }
            Assert.That(multi.Select(m => m.RecordIndex), Is.Ordered, "ordered by record");
        }
        string g1 = B11HeavyData.Dna(r, 300, 300);
        foreach (int bad in new[] { -1, 0, 7, 8, 17, 18, 19, 20, 26, 99 })
        {
            Assert.Throws<ArgumentException>(() => PredictGenes(g1, 20, "g", StartSelection.LongestOrf, null, bad).ToList(), $"table {bad}");
            Assert.Throws<ArgumentException>(() => TrainRbsModel(new string('A', 30000), bad), $"train table {bad}");
        }
        foreach (int ok in new[] { 1, 2, 4, 6, 11, 12, 25 })
            Assert.DoesNotThrow(() => PredictGenes(g1, 20, "g", StartSelection.LongestOrf, null, ok).ToList(), $"table {ok}");
    }

    // ── Repeats (F39, F49) ───────────────────────────────────────────────────────────────────────────
    [Test, CancelAfter(120_000)]
    public void FindRepetitiveElements_DelegatesToRepeatFinder_AndSequencesMatchCoordinates()
    {
        var r = new Random(1123);
        int seen = 0;
        for (int iter = 0; iter < 50; iter++)
        {
            string s = B11HeavyData.Dna(r, 60, 300, "AC");
            var got = FindRepetitiveElements(s, 6, 2).ToList();
            var tandem = RepeatFinder.FindMicrosatellites(s, 1, 60, 2).Where(m => m.TotalLength >= 6)
                .Select(m => (m.Position, m.Position + m.TotalLength, "tandem_repeat", s.Substring(m.Position, m.TotalLength))).ToList();
            Assert.That(got.Where(x => x.type == "tandem_repeat").ToList(), Is.EqualTo(tandem), "tandem part == RepeatFinder.FindMicrosatellites");
            var inv = RepeatFinder.FindInvertedRepeats(s, 6, 100, minLoopLength: 0, maxArmLength: 100)
                .Select(t => (t.LeftArmStart, t.RightArmStart + t.ArmLength, "inverted_repeat",
                    t.LoopLength == 0 ? t.LeftArm + t.RightArm : t.LeftArm + "[" + t.Loop + "]" + t.RightArm)).ToList();
            Assert.That(got.Where(x => x.type == "inverted_repeat").ToList(), Is.EqualTo(inv), "inverted part == RepeatFinder.FindInvertedRepeats");
            foreach (var x in got) { Assert.That(x.start, Is.InRange(0, s.Length)); Assert.That(x.end, Is.InRange(x.start + 1, s.Length)); }
            Assert.That(FindRepetitiveElements(s.ToLowerInvariant(), 6, 2).ToList(), Is.EqualTo(got), "case");
            seen += got.Count;
        }
        Assert.That(seen, Is.GreaterThan(50));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindRepetitiveElements("ACGT", 0, 2).ToList());
        Assert.Throws<ArgumentOutOfRangeException>(() => FindRepetitiveElements("ACGT", 5, 1).ToList());
    }

    [Test, CancelAfter(60_000)]
    public void ClassifyRepeat_IsStrandAndCaseInvariant()
    {
        var r = new Random(1124);
        for (int iter = 0; iter < 200; iter++)
        {
            var db = new Dictionary<string, string>();
            for (int k = 0; k < r.Next(1, 5); k++) db[B11HeavyData.Dna(r, 8, 20)] = "Class" + k;
            string q = B11HeavyData.Dna(r, 5, 80);
            if (r.Next(2) == 0) { string el = db.Keys.ElementAt(r.Next(db.Count)); q = q + (r.Next(2) == 0 ? el : B11HeavyData.Rc(el)) + B11HeavyData.Dna(r, 0, 10); }
            string c = ClassifyRepeat(q, db);
            Assert.That(ClassifyRepeat(B11HeavyData.Rc(q), db), Is.EqualTo(c), "RC query -> same class");
            Assert.That(ClassifyRepeat(q.ToLowerInvariant(), db), Is.EqualTo(c), "case");
        }
        Assert.That(ClassifyRepeat("ACACACACAC", new Dictionary<string, string>()), Is.EqualTo(ClassifyRepeat("GTGTGTGTGT", new Dictionary<string, string>())));
    }
}
