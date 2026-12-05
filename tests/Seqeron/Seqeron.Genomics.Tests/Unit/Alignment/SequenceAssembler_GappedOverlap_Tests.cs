// ASSEMBLY-OLC-001 / ASSEMBLY-MERGE-001 / ASSEMBLY-SCAFFOLD-001 — gapped overlaps (R1-WP18: A1-2, A4-1, A5-4b).
// Evidence: docs/Evidence/ASSEMBLY-OLC-001-Evidence.md, ASSEMBLY-MERGE-001-Evidence.md, ASSEMBLY-SCAFFOLD-001-Evidence.md
// Oracles (tools/review/oracles/B10/gapped_overlap_oracle.py): line-by-line ports of EMBOSS embAlignPathCalc +
// embAlignWalkNWMatrix + merger_Merge and of ABySS alignOverlap/MergeContigs (expected values below were produced
// by them; EMBOSS results also equal Biopython PairwiseAligner ends-free scores).
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_GappedOverlap_Tests
{
    // ------------------------------------------------------------------ OverlapAlignment (EMBOSS / ABySS)

    [TestCase("TTGACCGATTACAGGTCCAATG", "GATTACAGGTTCCAATGAAAC", 10, 2, 70.0, "GATTACAGG-TCCAATG", "GATTACAGGTTCCAATG", 6, 0)]
    [TestCase("TTGACCGATTACAGGTCCAATG", "GATTACAGGTTCCAATGAAAC", 50, 5, 44.0, "GATTACAGGTCCAATG", "GATTACAGGTTCCAAT", 6, 0)]
    [TestCase("CGTAGCTAGGATCCAGTTCAA", "GTAGCTAGGGATCCAGTTCAAGGT", 10, 2, 90.0, "GTAGCTA-GGATCCAGTTCAA", "GTAGCTAGGGATCCAGTTCAA", 1, 0)]
    [TestCase("GATTACAGGTCAAG", "TTGACCGATTACAG", 50, 5, 40.0, "GATTACAG", "GATTACAG", 0, 6)] // B precedes A
    [TestCase("GGGAAACGTACGTTAGCCA", "CGTACGTTAGC", 50, 5, 55.0, "CGTACGTTAGC", "CGTACGTTAGC", 6, 0)] // containment
    public void AllEndsFree_Edna_MatchesEmbossPortAndBiopython(
        string a, string b, double open, double ext, double score, string alnA, string alnB, int startA, int startB)
    {
        var r = OverlapAlignment.Align(a, b, OverlapAlignment.OverlapMode.AllEndsFree,
            OverlapAlignment.Scoring.EdnaFull(-open, -ext))!;
        Assert.Multiple(() =>
        {
            Assert.That(r.Score, Is.EqualTo(score));
            Assert.That(r.AlignedA, Is.EqualTo(alnA));
            Assert.That(r.AlignedB, Is.EqualTo(alnB));
            Assert.That(r.StartA, Is.EqualTo(startA));
            Assert.That(r.StartB, Is.EqualTo(startB));
        });
    }

    // ABySS alignOverlap port + Biopython (query_left/target_right gap 0, others -inf) score.
    [TestCase("GGATCCATTGACCGATTACAGG", "CCGATTTACAGGTCAAGTTGA", 43.0, "CCGA-TTACAGG", "CCGATTTACAGG", 11, 12, 11)]
    [TestCase("ACGTTGCATGCCAGTAAGGCT", "CCAGTAGGCTTTGACCA", 38.0, "CCAGTAAGGCT", "CCAGT-AGGCT", 10, 10, 10)]
    public void SuffixPrefix_Abyss_MatchesAbyssPortAndBiopython(
        string a, string b, double score, string alnA, string alnB, int matches, int endB, int startA)
    {
        var r = OverlapAlignment.Align(a, b)!;
        Assert.Multiple(() =>
        {
            Assert.That(r.Score, Is.EqualTo(score));
            Assert.That(r.AlignedA, Is.EqualTo(alnA));
            Assert.That(r.AlignedB, Is.EqualTo(alnB));
            Assert.That(r.Matches, Is.EqualTo(matches));
            Assert.That(r.EndB, Is.EqualTo(endB));
            Assert.That(r.StartA, Is.EqualTo(startA));
            Assert.That(r.EndA, Is.EqualTo(a.Length));
            Assert.That(r.StartB, Is.EqualTo(0));
        });
    }

    [Test]
    public void Align_RandomPairs_AlignmentIsConsistentWithItsScore_BothModes()
    {
        var rng = new Random(20261205);
        var sc = OverlapAlignment.Scoring.Abyss;
        for (int t = 0; t < 2000; t++)
        {
            string a = new(Enumerable.Range(0, rng.Next(1, 40)).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
            string b = rng.Next(2) == 0
                ? Mutate(rng, a[rng.Next(a.Length)..], 0.1)
                : new string(Enumerable.Range(0, rng.Next(1, 40)).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
            if (b.Length == 0) b = "A";
            foreach (var mode in new[] { OverlapAlignment.OverlapMode.SuffixPrefix, OverlapAlignment.OverlapMode.AllEndsFree })
            {
                var r = OverlapAlignment.Align(a, b, mode, sc);
                if (r is null) continue;
                Assert.That(r.AlignedA.Replace("-", ""), Is.EqualTo(a[r.StartA..r.EndA]));
                Assert.That(r.AlignedB.Replace("-", ""), Is.EqualTo(b[r.StartB..r.EndB]));
                // Recompute the affine score column by column (gap of n columns = open + (n-1)*extend).
                double score = 0;
                char prevGap = ' ';
                for (int c = 0; c < r.Columns; c++)
                {
                    char x = r.AlignedA[c], y = r.AlignedB[c];
                    Assert.That(x == '-' && y == '-', Is.False);
                    if (x == '-' || y == '-')
                    {
                        char kind = x == '-' ? 'B' : 'A';
                        score += prevGap == kind ? sc.GapExtend : sc.GapOpen;
                        prevGap = kind;
                    }
                    else { score += sc.Substitution(x, y); prevGap = ' '; }
                }

                Assert.That(score, Is.EqualTo(r.Score).Within(1e-9), $"{a} / {b} / {mode}");
                if (mode == OverlapAlignment.OverlapMode.SuffixPrefix)
                {
                    Assert.That(r.EndA, Is.EqualTo(a.Length));
                    Assert.That(r.StartB, Is.EqualTo(0));
                }
            }
        }
    }

    [Test]
    public void SuffixPrefix_TerminalGapMove_AbyssScore94_VersusBiopythonStrict85()
    {
        // ABySS alignOverlap port: 94 (ends with A's last base against a gap); Biopython with A's right end not
        // free (= requireTerminalPair): 85.
        const string a = "ATCAGGTCGCATCTCACTCTCCCTCTAGGGGAT", b = "GGTCGCATCTCATCTCCTCTAGGGGA";
        var abyss = OverlapAlignment.Align(a, b)!;
        Assert.That(abyss.Score, Is.EqualTo(94.0));
        Assert.That(abyss.AlignedA, Is.EqualTo("GGTCGCATCTCACTCTCCCTCTAGGGGAT"));
        Assert.That(abyss.AlignedB, Is.EqualTo("GGTCGCATCTCA-TCT-CCTCTAGGGGA-"));
        var strict = OverlapAlignment.Align(a, b, OverlapAlignment.OverlapMode.SuffixPrefix, null, requireTerminalPair: true)!;
        Assert.That(strict.Score, Is.EqualTo(85.0));
        Assert.That(strict.AlignedB[^1], Is.Not.EqualTo('-'));
    }

    [Test]
    public void Align_EmptyInput_ReturnsNull()
    {
        Assert.That(OverlapAlignment.Align("", "ACGT"), Is.Null);
        Assert.That(OverlapAlignment.Align("ACGT", ""), Is.Null);
    }

    [Test]
    public void Align_Null_Throws()
    {
        Assert.Throws<ArgumentNullException>(() => OverlapAlignment.Align(null!, "A"));
        Assert.Throws<ArgumentNullException>(() => OverlapAlignment.Align("A", null!));
    }

    [TestCase('A', 'a', true)]
    [TestCase('A', 'N', true)]
    [TestCase('R', 'A', true)]   // {A,G} contains {A}
    [TestCase('R', 'Y', false)]  // {A,G} vs {C,T}
    [TestCase('A', 'C', false)]
    public void AreCompatible_FollowsAbyssIsMatch(char x, char y, bool expected)
        => Assert.That(OverlapAlignment.AreCompatible(x, y), Is.EqualTo(expected));

    // ------------------------------------------------------------------ FindOverlapGapped / FindAllOverlapsGapped

    private const string G = "ATGGCGTGCAAGTTCCGATCCGGATTACAGGCTTAACGGTCATTCAGGACCTAAGCTTGCA";

    [Test]
    public void FindOverlapGapped_JoinsReadsAcrossADeletion_WhereHammingFails()
    {
        string r1 = G[..40];
        string r2 = G[20..].Remove(10, 1); // one base deleted inside the 20-base overlap
        Assert.That(SequenceAssembler.FindOverlap(r1, r2, 15, 0.9), Is.Null);
        var o = SequenceAssembler.FindOverlapGapped(r1, r2, 15, 0.9);
        Assert.That(o, Is.Not.Null);
        Assert.Multiple(() =>
        {
            Assert.That(o!.Value.Position1, Is.EqualTo(20));
            Assert.That(o.Value.Length1, Is.EqualTo(20));
            Assert.That(o.Value.Length2, Is.EqualTo(19));
            Assert.That(o.Value.Columns, Is.EqualTo(20));
            Assert.That(o.Value.Matches, Is.EqualTo(19));
            Assert.That(o.Value.Identity, Is.EqualTo(0.95).Within(1e-12));
            Assert.That(o.Value.AlignedRead2, Does.Contain("-"));
        });
    }

    [Test]
    public void FindOverlapGapped_ThresholdsApply()
    {
        string r1 = G[..40];
        string r2 = G[20..].Remove(10, 1);
        Assert.That(SequenceAssembler.FindOverlapGapped(r1, r2, 20, 0.9), Is.Null, "19 matches < minOverlap 20");
        Assert.That(SequenceAssembler.FindOverlapGapped(r1, r2, 15, 0.99), Is.Null, "identity 19/20 < 0.99");
    }

    [Test]
    public void FindOverlapGapped_InvalidArguments_Throw()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.FindOverlapGapped("ACGT", "ACGT", 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.FindOverlapGapped("ACGT", "ACGT", 1, 1.5));
        Assert.Throws<ArgumentNullException>(() => SequenceAssembler.FindOverlapGapped(null!, "ACGT"));
    }

    [Test]
    public void FindAllOverlapsGapped_EqualsPairwiseScan_InOrder()
    {
        var reads = new List<string> { G[..40], G[20..].Remove(10, 1), G[35..], "TTTTTTTTTTTTTTTTTTTTTT" };
        var all = SequenceAssembler.FindAllOverlapsGapped(reads, 12, 0.9);
        var expected = new List<SequenceAssembler.GappedOverlap>();
        for (int i = 0; i < reads.Count; i++)
            for (int j = 0; j < reads.Count; j++)
            {
                if (i == j) continue;
                var o = SequenceAssembler.FindOverlapGapped(reads[i], reads[j], 12, 0.9);
                if (o.HasValue) expected.Add(o.Value with { ReadIndex1 = i, ReadIndex2 = j });
            }

        Assert.That(all, Is.EqualTo(expected));
        Assert.That(all.Count, Is.GreaterThanOrEqualTo(2));
    }

    [Test]
    public void FindAllOverlapsGapped_Cancellation_Throws()
    {
        using var cts = new CancellationTokenSource();
        cts.Cancel();
        Assert.Throws<OperationCanceledException>(() =>
            SequenceAssembler.FindAllOverlapsGapped(new[] { "ACGT", "CGTA" }, 2, 0.5, null, cts.Token));
    }

    // ------------------------------------------------------------------ MergeSequences (EMBOSS merger)

    [TestCase("TTGACCGATTACAGGTCCAATG", "GATTACAGGTTCCAATGAAAC", 10, 2, "TTGACCGATTACAGGTTCCAATGAAAC")]
    [TestCase("TTGACCGATTACAGGTCCAATG", "GATTACAGGTTCCAATGAAAC", 50, 5, "TTGACCGATTACAGGTTCCAATGAAAC")]
    [TestCase("CGTAGCTAGGATCCAGTTCAA", "GTAGCTAGGGATCCAGTTCAAGGT", 10, 2, "CGTAGCTAGGATCCAGTTCAAGGT")]
    [TestCase("GATTACAGGTCAAG", "TTGACCGATTACAG", 50, 5, "TTGACCGATTACAGGTCAAG")]
    [TestCase("GGGAAACGTACGTTAGCCA", "CGTACGTTAGC", 50, 5, "GGGAAACGTACGTTAGCCA")]
    [TestCase("AAAACCCCGGGG", "CCCCGTGGTTTT", 50, 5, "AAAACCCCGTGGTTTT")]      // Evidence MERGE case 1 (EMBOSS port)
    [TestCase("GCATGCNTAGCATGC", "TAGCATGCAAAT", 50, 5, "GCATGCNTAGCATGCAAAT")]  // N kept where the other has no base
    public void MergeSequences_MatchesEmbossMergerPort(string a, string b, double open, double ext, string expected)
        => Assert.That(SequenceAssembler.MergeSequences(a, b, open, ext), Is.EqualTo(expected));

    [Test]
    public void MergeSequences_EqualsMergeContigs_OnAnUngappedOverlap()
    {
        // Ungapped overlap found by alignment -> identical to the caller-supplied-overlap merge with conflict resolution.
        string a = "AAAACCCCGGGG", b = "CCCCGTGGTTTT";
        Assert.That(SequenceAssembler.MergeSequences(a, b),
            Is.EqualTo(SequenceAssembler.MergeContigs(a, b, 8, resolveOverlapConflicts: true)));
    }

    [Test]
    public void MergeSequences_EmptyInput_ReturnsTheOther()
    {
        Assert.That(SequenceAssembler.MergeSequences("", "ACGT"), Is.EqualTo("ACGT"));
        Assert.That(SequenceAssembler.MergeSequences("ACGT", ""), Is.EqualTo("ACGT"));
    }

    [Test]
    public void MergeSequences_InvalidArguments_Throw()
    {
        Assert.Throws<ArgumentNullException>(() => SequenceAssembler.MergeSequences(null!, "A"));
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.MergeSequences("A", "A", -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.MergeSequences("A", "A", 5, double.NaN));
    }

    // ------------------------------------------------------------------ Scaffold: gapped overlap fallback (ABySS)

    [TestCase(
        "TATCACACCCAACCTTCAAATGCCGTGCCCTAACGCCCTAATCCTGCGCTAGGGGTTGCAGCGACCAGATGGCATCGTTAAGAACCGCCTATGG",
        "AGCGACCAGATGGCATCGTTAAGAACCGCCGATGGTAATCTAGTTGCAATGTCACAACCGC", -36,
        "TATCACACCCAACCTTCAAATGCCGTGCCCTAACGCCCTAATCCTGCGCTAGGGGTTGCAGCGACCAGATGGCATCGTTAAGAACCGCCKATGGTAATCTAGTTGCAATGTCACAACCGC")]
    [TestCase(
        "TTCCCGGGGACACTTTGCTAATCGTAAGTGGGCGTCCCGACAGTGTGGTTCCTACCATGGAAGCTTCAGGATCTCAATTTGT",
        "CAGTGTGGTTCCTACCATGGAAGCTTCAGGATCTCAATTTGTTAGCCATGATGTCTCATATTTCGTCGATACGCCTTCGGGT", -41,
        "TTCCCGGGGACACTTTGCTAATCGTAAGTGGGCGTCCCGACMaGTGTGGTTCCTACCATGGAAGCTTCAGGATCTCAATTTGtTTAGCCATGATGTCTCATATTTCGTCGATACGCCTTCGGGT")]
    public void Scaffold_NegativeGapWithInexactOverlap_UsesGappedAlignmentConsensus(string c1, string c2, int gap, string expected)
    {
        var s = SequenceAssembler.Scaffold(new[] { c1, c2 }, new[] { (0, 1, gap) });
        Assert.That(s, Is.EqualTo(new[] { expected }));
    }

    [Test]
    public void Scaffold_NegativeGapWithInexactOverlap_FallsBackToUnknownGap_WhenAlignmentDisabledOrWeak()
    {
        string c1 = "TTCCCGGGGACACTTTGCTAATCGTAAGTGGGCGTCCCGACAGTGTGGTTCCTACCATGGAAGCTTCAGGATCTCAATTTGT";
        string c2 = "CAGTGTGGTTCCTACCATGGAAGCTTCAGGATCTCAATTTGTTAGCCATGATGTCTCATATTTCGTCGATACGCCTTCGGGT";
        var off = SequenceAssembler.Scaffold(new[] { c1, c2 }, new[] { (0, 1, -41) }, alignOverlaps: false);
        Assert.That(off[0], Is.EqualTo(c1 + new string('N', 100) + c2));
        var strict = SequenceAssembler.Scaffold(new[] { c1, c2 }, new[] { (0, 1, -41) }, minAlignedIdentity: 1.0);
        Assert.That(strict[0], Is.EqualTo(c1 + new string('N', 100) + c2));
        var tooFew = SequenceAssembler.Scaffold(new[] { c1, c2 }, new[] { (0, 1, -41) }, minAlignedOverlap: 41);
        Assert.That(tooFew[0], Is.EqualTo(c1 + new string('N', 100) + c2));
    }

    // ------------------------------------------------------------------ Gapped OLC

    [Test]
    public void AssembleOLC_Gapped_JoinsReadsWithIndels_DefaultStaysUngapped()
    {
        string r1 = G[..40], r2 = G[20..].Remove(10, 1), r3 = G[40..];
        var param = new SequenceAssembler.AssemblyParameters(MinOverlap: 12, MinIdentity: 0.9, MinContigLength: 1);
        var plain = SequenceAssembler.AssembleOLC(new[] { r1, r2 }, param);
        Assert.That(plain.Contigs.Count, Is.EqualTo(2), "Hamming overlaps cannot cross the deletion");
        var gapped = SequenceAssembler.AssembleOLC(new[] { r1, r2, r3 }, param, false, allowIndels: true);
        Assert.That(gapped.Contigs, Is.EqualTo(new[] { G }));
        Assert.That(gapped.AssembledReads, Is.EqualTo(3));
    }

    [Test]
    public void AssembleOLC_Gapped_IndelsOutvotedByCoverage()
    {
        string g = "ATGGCGTGCAAGTTCCGATCCGGATTACAGGCTTAACGGTCATTCAGGACCTAAGCTTGCAGGATCCTATGCAAGGTTCCAGT";
        // r2 has a 1-base insertion and r4 a 1-base deletion where three reads agree.
        string r1 = g[..50], r2 = g[25..75].Insert(25, "T"), r3 = g[30..], r4 = g[10..60].Remove(20, 1);
        var param = new SequenceAssembler.AssemblyParameters(MinOverlap: 12, MinIdentity: 0.9, MinContigLength: 1);
        var res = SequenceAssembler.AssembleOLC(new[] { r1, r2, r3, r4 }, param, false, allowIndels: true);
        Assert.That(res.Contigs.Count, Is.EqualTo(1));
        Assert.That(EditDistance(res.Contigs[0], g), Is.LessThanOrEqualTo(2), res.Contigs[0]);
    }

    [Test]
    public void AssembleOLC_Gapped_OppositeStrandReadWithDeletion()
    {
        string r1 = G[..40];
        string r2 = G[20..].Remove(10, 1);
        string rc2 = ReverseComplement(r2);
        var param = new SequenceAssembler.AssemblyParameters(MinOverlap: 12, MinIdentity: 0.9, MinContigLength: 1);
        var res = SequenceAssembler.AssembleOLC(new[] { r1, rc2 }, param, true, allowIndels: true);
        Assert.That(res.Contigs.Count, Is.EqualTo(1));
        Assert.That(EditDistance(res.Contigs[0], G) <= 1 || EditDistance(ReverseComplement(res.Contigs[0]), G) <= 1);
    }

    [Test]
    public void AssembleOLC_Gapped_RandomTilingsWithIndels_ReconstructGenomeWithinEditDistance()
    {
        var rng = new Random(20261204);
        int ok = 0, trials = 40;
        for (int t = 0; t < trials; t++)
        {
            string genome = new(Enumerable.Range(0, 240).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
            var reads = new List<string>();
            for (int p = 0; p + 80 <= genome.Length; p += 20)
                reads.Add(Mutate(rng, genome.Substring(p, 80), 0.01));
            reads.Add(Mutate(rng, genome[^80..], 0.01));
            var param = new SequenceAssembler.AssemblyParameters(MinOverlap: 25, MinIdentity: 0.9, MinContigLength: 1);
            var res = SequenceAssembler.AssembleOLC(reads, param, false, allowIndels: true);
            var best = res.Contigs.OrderByDescending(c => c.Length).First();
            if (res.Contigs.Count == 1 && EditDistance(best, genome) <= 6) ok++;
        }

        Assert.That(ok, Is.GreaterThanOrEqualTo(trials * 9 / 10), $"{ok}/{trials} reconstructed");
    }

    private static string Mutate(Random rng, string s, double rate)
    {
        var sb = new System.Text.StringBuilder();
        foreach (char c in s)
        {
            double r = rng.NextDouble();
            if (r < rate / 2) continue;                       // deletion
            sb.Append(c);
            if (r > 1 - rate / 2) sb.Append("ACGT"[rng.Next(4)]); // insertion
        }

        return sb.ToString();
    }

    private static string ReverseComplement(string s)
        => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => c }).ToArray());

    private static int EditDistance(string a, string b)
    {
        var prev = Enumerable.Range(0, b.Length + 1).ToArray();
        for (int i = 1; i <= a.Length; i++)
        {
            var cur = new int[b.Length + 1];
            cur[0] = i;
            for (int j = 1; j <= b.Length; j++)
                cur[j] = Math.Min(Math.Min(prev[j] + 1, cur[j - 1] + 1), prev[j - 1] + (char.ToUpperInvariant(a[i - 1]) == b[j - 1] ? 0 : 1));
            prev = cur;
        }

        return prev[b.Length];
    }
}
