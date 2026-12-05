using System.Reflection;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-COMPLETE-001 (R3-WP12, F470-F477): tblastn composition-based statistics (<c>-comp_based_stats 1/2/3</c>).
/// Stage tests lock the numerical routines against independent oracles (numpy/scipy matrix oracle <c>cbs_matrix_oracle.py</c>,
/// BLAST+ segmasker 2.12.0), the end-to-end tests the real tblastn 2.12.0 HSP lists of 110 composition-biased and 160 unbiased /
/// near-identical cases under every mode (coordinates, scores, E-values).
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_ProteinComposition_Tests
{
    private static IEnumerable<JsonElement> Lines(string resource)
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(asm.GetManifestResourceNames().Single(n => n.EndsWith(resource, StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            using var doc = JsonDocument.Parse(line);
            yield return doc.RootElement.Clone();
        }
    }

    private sealed record Hsp(string Id, int QStart, int QEnd, int SStart, int SEnd, int Score, double EValue);

    private static Hsp[] Hsps(JsonElement list) => [.. list.EnumerateArray().Select(h => new Hsp(h.GetProperty("sseqid").GetString()!,
        h.GetProperty("qstart").GetInt32(), h.GetProperty("qend").GetInt32(), h.GetProperty("sstart").GetInt32(), h.GetProperty("send").GetInt32(),
        h.GetProperty("score").GetInt32(), h.GetProperty("evalue").GetDouble()))];

    private static int ScoreOf(MarkerHit h)
    {
        var p = BlastStatistics.GetBlosum62GappedParameters(ProteinAligner.DefaultGapOpen, ProteinAligner.DefaultGapExtend);
        return (int)Math.Round((h.BitScore * Math.Log(2) + Math.Log(p.K)) / p.Lambda);
    }

    private static bool Same(Hsp o, MarkerHit h) =>
        o.Id == h.SequenceId && Math.Min(o.SStart, o.SEnd) == h.Start + 1 && Math.Max(o.SStart, o.SEnd) == h.End + 1
        && o.QStart == h.MarkerStart + 1 && o.QEnd == h.MarkerEnd + 1;

    // ---------------- S1-S3: composition, rule, adjusted matrix vs the independent numpy/scipy oracle ----------------

    [Test]
    public void AdjustedMatrix_Equals_IndependentNumpyScipyOracle_On48Pairs()
    {
        int pairs = 0, adjusted = 0, scaled = 0;
        foreach (var r in Lines("cbs_matrix_oracle.jsonl"))
        {
            var mode = (BlastCompositionAdjustment.Mode)r.GetProperty("mode").GetInt32();
            var res = BlastCompositionAdjustment.ComputeAdjustedMatrix(r.GetProperty("query").GetString()!, r.GetProperty("subject").GetString()!, mode);
            Assert.That(res, Is.Not.Null);
            int rule = r.GetProperty("rule").GetInt32();
            Assert.That((int)res!.Value.Rule, Is.EqualTo(rule), $"pair {pairs}: rule");
            if (rule == 0)
            {
                scaled++;
                Assert.That(res.Value.LambdaRatio, Is.EqualTo(r.GetProperty("ratio").GetDouble()).Within(1e-8), $"pair {pairs}: lambda ratio");
            }
            else adjusted++;
            int i = 0;
            foreach (var row in r.GetProperty("matrix").EnumerateArray())
            {
                int j = 0;
                foreach (var v in row.EnumerateArray())
                {
                    Assert.That(res.Value.Matrix[i, j], Is.EqualTo(v.GetInt32()), $"pair {pairs}: matrix[{i},{j}]");
                    j++;
                }
                i++;
            }
            pairs++;
        }
        Assert.That(pairs, Is.EqualTo(48));
        Assert.That(adjusted, Is.GreaterThanOrEqualTo(20));
        Assert.That(scaled, Is.GreaterThanOrEqualTo(20));
    }

    [Test]
    public void TargetFrequencies_HaveTheRequestedMarginals_AndRelativeEntropy()
    {
        // Blast_OptimizeTargetFrequencies: x has the (pseudocount-adjusted) marginals and sum x ln(x / (r c)) = 0.44
        var ws = new BlastCompositionAdjustment.Workspace();
        var rng = new Random(7);
        for (int iter = 0; iter < 10; iter++)
        {
            var row = new double[20]; var col = new double[20];
            for (int i = 0; i < 20; i++) { row[i] = rng.NextDouble() + 0.2; col[i] = rng.NextDouble() + 0.2; }
            double rs = row.Sum(), cs = col.Sum();
            for (int i = 0; i < 20; i++) { row[i] /= rs; col[i] /= cs; }
            var x = new double[20, 20];
            int status = BlastCompositionAdjustment.OptimizeTargetFrequencies(x, 20, out int its, ws.MatB, row, col, true, 0.44, 1e-8, 2000);
            Assert.That(status, Is.EqualTo(0));
            Assert.That(its, Is.LessThan(2000));
            double re = 0;
            for (int i = 0; i < 20; i++)
            {
                double r = 0, c = 0;
                for (int j = 0; j < 20; j++) { r += x[i, j]; c += x[j, i]; re += x[i, j] * Math.Log(x[i, j] / (row[i] * col[j])); }
                Assert.That(r, Is.EqualTo(row[i]).Within(1e-7));
                Assert.That(c, Is.EqualTo(col[i]).Within(1e-7));
            }
            Assert.That(re, Is.EqualTo(0.44).Within(1e-7));
        }
    }

    [Test]
    public void ReadComposition_CountsStandardResidues_AndFoldsSelenocysteineIntoCysteine()
    {
        var c = BlastCompositionAdjustment.ReadComposition(BlastCompositionAdjustment.Encode("AACUXB*"));
        Assert.That(c.NumTrueAminoAcids, Is.EqualTo(4));
        Assert.That(c.Prob[BlastCompositionAdjustment.FromLabel('A')], Is.EqualTo(0.5));
        Assert.That(c.Prob[BlastCompositionAdjustment.FromLabel('C')], Is.EqualTo(0.5));
        Assert.That(c.Prob[BlastCompositionAdjustment.Selenocysteine], Is.EqualTo(0.0));
        Assert.That(c.Prob.Sum(), Is.EqualTo(1.0).Within(1e-15));
    }

    [Test]
    public void CompositionRange_ShrinksTowardsTheAlignment_WhenAStopIsFarAway()
    {
        // Blast_GetCompositionRange: a stop codon more than 20 residues away from the alignment limits the window to alignment +- 20
        var subject = new byte[200];
        Array.Fill(subject, (byte)1);
        subject[10] = BlastCompositionAdjustment.StopChar;
        subject[190] = BlastCompositionAdjustment.StopChar;
        var (left, right) = BlastCompositionAdjustment.GetCompositionRange(subject, 200, 80, 120);
        Assert.That(left, Is.EqualTo(31), "stop at index 10: the window starts 20 residues after it");
        Assert.That(right, Is.EqualTo(170), "stop at index 190: the window ends 20 residues before it");
        var (l2, r2) = BlastCompositionAdjustment.GetCompositionRange(new byte[50], 50, 10, 20);
        Assert.That((l2, r2), Is.EqualTo((0, 50)));
    }

    [Test]
    public void Rule_Conditional_DependsOnDistanceLengthRatioAndAngle_AndPairHighFrequency()
    {
        var bg = BlastCompositionData.Blosum62Background;
        var similar = (double[])bg.Clone();
        Assert.That(BlastCompositionAdjustment.ChooseMatrixAdjustRule(300, 300, similar, bg, BlastCompositionAdjustment.Mode.Conditional),
            Is.EqualTo(BlastCompositionAdjustment.Rule.UserSpecifiedRelEntropy));
        Assert.That(BlastCompositionAdjustment.ChooseMatrixAdjustRule(300, 300, similar, bg, BlastCompositionAdjustment.Mode.ScaleMatrix),
            Is.EqualTo(BlastCompositionAdjustment.Rule.ScaleOldMatrix));
        Assert.That(BlastCompositionAdjustment.ChooseMatrixAdjustRule(300, 300, similar, bg, BlastCompositionAdjustment.Mode.Unconditional),
            Is.EqualTo(BlastCompositionAdjustment.Rule.UserSpecifiedRelEntropy));
        Assert.That(BlastCompositionAdjustment.ChooseMatrixAdjustRule(300, 300, similar, bg, BlastCompositionAdjustment.Mode.None),
            Is.EqualTo(BlastCompositionAdjustment.Rule.DontAdjust));
    }

    // ---------------- SEG vs segmasker ----------------

    [Test]
    public void Seg_Window10_Locut18_Hicut21_Equals_BlastSegmasker_On150Proteins()
    {
        int n = 0, masked = 0;
        foreach (var r in Lines("seg_oracle.jsonl"))
        {
            string seq = r.GetProperty("seq").GetString()!;
            var expected = new bool[seq.Length];
            foreach (var iv in r.GetProperty("masked").EnumerateArray())
                for (int i = iv[0].GetInt32(); i <= iv[1].GetInt32(); i++) expected[i] = true;
            var actual = new bool[seq.Length];
            foreach (var (b, e) in BlastSeg.FindSegments(BlastCompositionAdjustment.Encode(seq)))
                for (int i = b; i <= e; i++) actual[i] = true;
            Assert.That(actual, Is.EqualTo(expected), $"sequence {n}");
            if (expected.Any(x => x)) masked++;
            n++;
        }
        Assert.That(n, Is.EqualTo(150));
        Assert.That(masked, Is.GreaterThanOrEqualTo(140));
    }

    [Test]
    public void Seg_MasksARunWithX_AndLeavesAComplexSequenceAlone()
    {
        var run = BlastCompositionAdjustment.Encode("MKVLAGDESTRNQPIFHWYC" + new string('A', 25) + "MKVLAGDESTRNQPIFHWYC");
        Assert.That(BlastSeg.MaskSequence(run, 0, run.Length), Is.True);
        Assert.That(run[30], Is.EqualTo((byte)BlastCompositionAdjustment.XChar));
        Assert.That(run[0], Is.Not.EqualTo((byte)BlastCompositionAdjustment.XChar));
        var complex = BlastCompositionAdjustment.Encode("MKVLAGDESTRNQPIFHWYCMKVLAGDESTRNQPIFHWYC");
        Assert.That(BlastSeg.MaskSequence(complex, 0, complex.Length), Is.False);
        Assert.That(BlastSeg.FindSegments(BlastCompositionAdjustment.Encode("MKV")), Is.Empty);
    }

    // ---------------- S4: end to end against real tblastn 2.12.0 ----------------

    private static (int Identical, int Total, int ScoreEqual, int EValueOk, int Hsps) Run(string resource, string key, CompositionBasedStatistics mode, double evalue = 10)
    {
        int identical = 0, total = 0, scoreEqual = 0, eOk = 0, hsps = 0;
        foreach (var r in Lines(resource))
        {
            string marker = r.GetProperty("marker").GetString()!;
            var contigs = r.GetProperty("contigs").EnumerateArray().Select(c => (c[0].GetString()!, c[1].GetString()!)).ToArray();
            var expected = Hsps(r.GetProperty(key));
            var hits = FindProteinMarkerHits(marker, contigs, maxEValue: evalue, extension: ProteinExtension.BlastXDrop, compositionBasedStatistics: mode);
            total++;
            if (expected.Length != hits.Count || !expected.All(o => hits.Any(h => Same(o, h)))) continue;
            identical++;
            foreach (var o in expected)
            {
                var h = hits.First(x => Same(o, x));
                hsps++;
                if (ScoreOf(h) == o.Score) scoreEqual++;
                if (Math.Abs(h.EValue - o.EValue) <= 0.05 * o.EValue || (o.EValue == 0 && h.EValue < 1e-150)) eOk++;
            }
        }
        return (identical, total, scoreEqual, eOk, hsps);
    }

    [TestCase("tblastn_cbs_oracle.jsonl", 1, 110)]
    [TestCase("tblastn_cbs_oracle.jsonl", 2, 110)]
    [TestCase("tblastn_cbs_oracle.jsonl", 3, 110)]
    [TestCase("tblastn_cbs_oracle_unbiased.jsonl", 1, 160)]
    [TestCase("tblastn_cbs_oracle_unbiased.jsonl", 2, 160)]
    [TestCase("tblastn_cbs_oracle_unbiased.jsonl", 3, 160)]
    public void EveryMode_ReproducesTheTblastnHspLists_Scores_AndEValues(string corpus, int mode, int cases)
    {
        var (identical, total, scoreEqual, eOk, hsps) = Run(corpus, "cbs" + mode, (CompositionBasedStatistics)mode);
        Assert.That(total, Is.EqualTo(cases));
        Assert.That(identical, Is.EqualTo(cases), "identical full HSP lists");
        Assert.That(scoreEqual, Is.EqualTo(hsps), "scores");
        Assert.That(eOk, Is.EqualTo(hsps), "E-values within 5 % (tblastn prints 0 below 1e-180)");
    }

    [Test]
    public void ModeNone_StillReproducesTheModeZeroLists_OnTheBiasedCorpus()
    {
        var (identical, total, _, _, _) = Run("tblastn_cbs_oracle.jsonl", "cbs0", CompositionBasedStatistics.None);
        Assert.That(identical, Is.EqualTo(110), "R4-WP13: case 41 closed");
        Assert.That(total, Is.EqualTo(110));
    }

    [Test]
    public void CompositionBasedStatistics_ChangesTheHspList_OnABiasedCase()
    {
        var r = Lines("tblastn_cbs_oracle.jsonl").First();
        string marker = r.GetProperty("marker").GetString()!;
        var contigs = r.GetProperty("contigs").EnumerateArray().Select(c => (c[0].GetString()!, c[1].GetString()!)).ToArray();
        var plain = FindProteinMarkerHits(marker, contigs, maxEValue: 10, compositionBasedStatistics: CompositionBasedStatistics.None);
        var cbs = FindProteinMarkerHits(marker, contigs, maxEValue: 10, compositionBasedStatistics: CompositionBasedStatistics.Mode2);
        Assert.That(plain.Count, Is.GreaterThan(cbs.Count));
        Assert.That(cbs.Count, Is.EqualTo(Hsps(r.GetProperty("cbs2")).Length));
    }

    [Test]
    public void DefaultMode_IsTheTblastnDefault2_WithBlastXDrop_AndNoneWithTheExhaustiveEngine()
    {
        // R3-WP12 default flip (F476): tblastn runs -comp_based_stats 2 by default; >= 95 % rule: 110/110 biased + 160/160 unbiased lists identical at -evalue 10
        foreach (var r in Lines("tblastn_cbs_oracle.jsonl").Take(12))
        {
            string marker = r.GetProperty("marker").GetString()!;
            var contigs = r.GetProperty("contigs").EnumerateArray().Select(c => (c[0].GetString()!, c[1].GetString()!)).ToArray();
            var byDefault = FindProteinMarkerHits(marker, contigs, maxEValue: 10);
            Assert.That(byDefault, Is.EqualTo(FindProteinMarkerHits(marker, contigs, maxEValue: 10, compositionBasedStatistics: CompositionBasedStatistics.Mode2)));
            Assert.That(FindProteinMarkerHits(marker, contigs, maxEValue: 10, extension: ProteinExtension.Exhaustive),
                Is.EqualTo(FindProteinMarkerHits(marker, contigs, maxEValue: 10, extension: ProteinExtension.Exhaustive, compositionBasedStatistics: CompositionBasedStatistics.None)));
            Assert.That(AssessProteinCompleteness(contigs, [("g", marker)], maxEValue: 10),
                Is.EqualTo(AssessProteinCompleteness(contigs, [("g", marker)], maxEValue: 10, compositionBasedStatistics: CompositionBasedStatistics.Mode2)));
        }
        Assert.Throws<ArgumentOutOfRangeException>(() => FindProteinMarkerHits("MKVLAGDESTRNQPIFHWYC", [("c", new string('A', 90))], compositionBasedStatistics: (CompositionBasedStatistics)9));
    }

    [Test]
    public void LowComplexityPlantedCopy_IsLostUnderTheDefaultMode2_LikeInTblastn()
    {
        // real tblastn 2.12.0, 6 back-translations of this A/S-only 51-mer planted exactly in 60 + 153 + 60 nt: -comp_based_stats 0 reports the
        // full-length HSP (raw 228, E 1.09e-32 at -evalue 1e-3), the default -comp_based_stats 2 reports nothing (SEG masks the subject window)
        const string marker = "AATATSAAAGAAGGASSGTTTASTAGSSSSAASSSSSAATGTASAAATTGS";
        var codon = new Dictionary<char, string> { ['A'] = "GCT", ['T'] = "ACT", ['S'] = "TCT", ['G'] = "GGT" };
        string contig = "ACGTACGTTGCATGCAACGTACGTTGCATGCAACGTACGTTGCATGCAACGTACGTTGCA" + string.Concat(marker.Select(a => codon[a])) + "TGCATGCAACGTACGTTGCATGCAACGTACGTTGCATGCAACGTACGTTGCA";
        var plain = FindProteinMarkerHits(marker, [("c", contig)], maxEValue: 1e-3, compositionBasedStatistics: CompositionBasedStatistics.None);
        var cbs = FindProteinMarkerHits(marker, [("c", contig)], maxEValue: 1e-3);
        Assert.That(plain.Any(h => h.MarkerStart == 0 && h.MarkerEnd == 50 && h.Identity == 1.0), Is.True, "mode 0 reports the full-length exact copy");
        Assert.That(cbs.Any(h => h.MarkerEnd - h.MarkerStart >= 40), Is.False, "mode 2 loses it");
    }

    [Test]
    public void CompositionBasedStatistics_RequiresTheBlastPipeline()
    {
        Assert.Throws<ArgumentException>(() => FindProteinMarkerHits("MKVLAGDESTRNQPIFHWYC", [("c", new string('A', 300))],
            extension: ProteinExtension.Exhaustive, compositionBasedStatistics: CompositionBasedStatistics.Mode2));
    }

    [Test]
    public void AssessProteinCompleteness_AcceptsTheOption_AndForwardsIt()
    {
        var r = Lines("tblastn_cbs_oracle.jsonl").First();
        string marker = r.GetProperty("marker").GetString()!;
        var contigs = r.GetProperty("contigs").EnumerateArray().Select(c => (c[0].GetString()!, c[1].GetString()!)).ToArray();
        var result = AssessProteinCompleteness(contigs, [("g", marker)], maxEValue: 10, compositionBasedStatistics: CompositionBasedStatistics.Mode2);
        Assert.That(result.TotalGenes, Is.EqualTo(1));
        Assert.That(result.Complete + result.Fragmented + result.Missing, Is.EqualTo(1));
    }

    [Test]
    public void PreliminaryStage_UsesFiveTimesTheEValue_UnderModes2And3()
    {
        // BlastHitSavingParametersUpdate: cbs_stretch = 5 for comp_based_stats > 1: the cut-off score (and so the ungapped trigger) is lower
        var plain = BlastProteinExtension.ComputeParameters(200, 1000, 100000, 1e-3, false);
        var stretched = BlastProteinExtension.ComputeParameters(200, 1000, 100000, 1e-3, false, null, 5.0);
        Assert.That(stretched.GappedCutoff, Is.LessThan(plain.GappedCutoff));
        Assert.That(stretched.GappedXDrop, Is.EqualTo(plain.GappedXDrop));
    }
}
