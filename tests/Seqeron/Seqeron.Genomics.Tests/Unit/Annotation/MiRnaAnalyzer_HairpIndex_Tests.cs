using static Seqeron.Genomics.Annotation.MiRnaAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

/// <summary>
/// MIRNA-CLEAVAGE-001 / F62 — HairpIndex (Roden et al. 2017, Genome Res 27:374, Supplemental Material MATLAB pipeline) and the
/// Auyeung et al. 2013 apical UGU/GUG window (Fig. S7F). Hand-derived hairpins (the rules applied by hand to a dot-bracket),
/// the authors' Supplemental Table S1 as oracle, and the Auyeung Supplemental Table S2 rows (facts only, docs/THIRD_PARTY_DATA.md).
/// </summary>
[TestFixture]
public class MiRnaAnalyzer_HairpIndex_Tests
{
    // ───────────────────────── hand-derived hairpins ─────────────────────────

    private static string ReverseComplement(string rna) =>
        new(rna.Reverse().Select(c => c switch { 'A' => 'U', 'U' => 'A', 'G' => 'C', _ => 'G' }).ToArray());

    /// <summary>
    /// 10 nt 5' tail (ends in U) | 20-nt 5' arm (starts G, ends U) | loop GUGAAA | reverse-complement 3' arm | 20 nt 3' tail with C at 61 and 64 (1-based).
    /// 1-based: tail 1..10, arm 11..30, loop 31..36, arm 37..56, tail 57..76.
    /// </summary>
    private static (string Seq, string Fold) PerfectStem()
    {
        string arm5 = "GCAUCGGCAUGCCGAUCGAU";
        string seq = "AAAAAAAAAU" + arm5 + "GUGAAA" + ReverseComplement(arm5) + "AAAACAACAAAAAAAAAAAA";
        string fold = new string('.', 10) + new string('(', 20) + "......" + new string(')', 20) + new string('.', 20);
        return (seq, fold);
    }

    // H1 — a 20-bp stem with ssRNA flanks: the apical pair is 30/37 (1-based), the stem base is the first pair 11/56;
    // stem arms 20/20; UGUG and UGU start at the 5' base of the apical pair (U at 30, G 31, U 32, G 33); basal UG = U at 10 (unpaired)
    // + G at 11 (paired); CNNC: first C of CNNC at 61 (C at 61 and 64), distance 61 - 56 = 5 from the 3' stem base.
    [Test]
    public void AnalyzeHairpIndex_PerfectStem_AllFeatures()
    {
        var (seq, fold) = PerfectStem();
        var hairpins = AnalyzeHairpIndex(seq, fold);
        Assert.That(hairpins, Has.Count.EqualTo(1));
        var h = hairpins[0];
        Assert.Multiple(() =>
        {
            Assert.That((h.ApicalLoopStart, h.ApicalLoopEnd), Is.EqualTo((29, 36)), "apical pair 30/37 (1-based)");
            Assert.That(h.LoopSize, Is.EqualTo(6));
            Assert.That((h.Stem5Length, h.Stem3Length, h.StemLength), Is.EqualTo((20, 20, 20)));
            Assert.That((h.BasalJunction5, h.BasalJunction3), Is.EqualTo((10, 55)), "stem base pair 11/56");
            Assert.That(h.HasApicalUgug, Is.True);
            Assert.That(h.HasApicalUgu, Is.True);
            Assert.That(h.BasalUgStart, Is.EqualTo(9));
            Assert.That(h.HasBasalUg, Is.True);
            Assert.That(h.CnncDistances, Is.EqualTo(new[] { 5 }));
        });
    }

    // H2 — the apical motif must start AT the apical pair: shifting the loop motif one nt (UGU at loop+1) does not count.
    [Test]
    public void AnalyzeHairpIndex_ApicalMotifOnlyAtApicalPair()
    {
        var (seq, fold) = PerfectStem();
        // loop GUGAAA -> AUGUAA: 5' arm ends in U, so U-A-U-G is no UGU(G); the UGU now starts one base later.
        string shifted = seq[..30] + "AUGUAA" + seq[36..];
        var h = AnalyzeHairpIndex(shifted, fold).Single();
        Assert.Multiple(() =>
        {
            Assert.That(h.HasApicalUgu, Is.False);
            Assert.That(h.HasApicalUgug, Is.False);
        });
        // UGU without the trailing G: loop GUAAAA
        var h2 = AnalyzeHairpIndex(seq[..30] + "GUAAAA" + seq[36..], fold).Single();
        Assert.Multiple(() =>
        {
            Assert.That(h2.HasApicalUgu, Is.True);
            Assert.That(h2.HasApicalUgug, Is.False);
        });
    }

    // H3 — basal UG needs the U UNPAIRED and the G PAIRED (the stem base); U->A, or the G made unpaired by shifting the stem, kills it.
    [Test]
    public void AnalyzeHairpIndex_BasalUg_RequiresUnpairedUAndPairedG()
    {
        var (seq, fold) = PerfectStem();
        Assert.That(AnalyzeHairpIndex(seq[..9] + "A" + seq[10..], fold).Single().HasBasalUg, Is.False, "U -> A");
        Assert.That(AnalyzeHairpIndex(seq[..10] + "A" + seq[11..], fold).Single().HasBasalUg, Is.False, "G -> A at the stem base");
        // U paired as well (stem starts one base earlier, 21-bp stem): the base 5' of the stem base is now outside, tail ends in A.
        string fold21 = new string('.', 9) + new string('(', 21) + "......" + new string(')', 21) + new string('.', 19);
        var h = AnalyzeHairpIndex(seq, fold21).Single();
        Assert.That(h.BasalJunction5, Is.EqualTo(9));
        Assert.That(h.HasBasalUg, Is.False, "the U is now the paired stem base, the base 5' of it is A");
    }

    // H4 — CNNC window 3..12 nt after the 3' stem base; the stem base is 56 (1-based) so the window is 59..68; C at 58 or 69 are outside.
    [TestCase(58, false)]
    [TestCase(59, true)]
    [TestCase(68, true)]
    [TestCase(69, false)]
    public void AnalyzeHairpIndex_CnncWindow_ThreeToTwelveBases(int firstC1Based, bool expected)
    {
        var (seq, fold) = PerfectStem();
        var chars = (seq[..56] + new string('A', 20)).ToCharArray();
        chars[firstC1Based - 1] = 'C';
        chars[firstC1Based + 2] = 'C';
        var h = AnalyzeHairpIndex(new string(chars), fold).Single();
        Assert.That(h.CnncDistances.Contains(firstC1Based - 56), Is.EqualTo(expected));
        if (expected)
            Assert.That(h.CnncDistances, Is.EqualTo(new[] { firstC1Based - 56 }));
        else
            Assert.That(h.CnncDistances, Is.Empty);
    }

    // H5 — stem shorter than MinStemLength is dropped (14 pairs < 15) and kept when the parameter is lowered.
    [Test]
    public void AnalyzeHairpIndex_MinStemLength_DropsShortHairpins()
    {
        string seq = "AAAAAAAAAA" + "GCAUCGGCAUGCCG" + "GUGAAA" + ReverseComplement("GCAUCGGCAUGCCG") + "AAAAAAAAAA";
        string fold = new string('.', 10) + new string('(', 14) + "......" + new string(')', 14) + new string('.', 10);
        Assert.That(AnalyzeHairpIndex(seq, fold), Is.Empty);
        var h = AnalyzeHairpIndex(seq, fold, new HairpIndexParameters(MinStemLength: 14)).Single();
        Assert.That(h.StemLength, Is.EqualTo(14));
    }

    // H6 — a 6-nt bulge on the 5' side, 34 pairs below the apical pair (>= dtt = 30), is an "extended unpaired region":
    // the stem ends at the pair above it. 10 nt tail | 8 lower pairs | 6-nt bulge | 34 upper pairs | 8-nt loop | ... (1-based:
    // upper arm 25..58, apical pair 58/67, last upper pair 25/100, bulge 19..24, lower pairs 11..18 / 101..108).
    // Rule applied by hand: msp pair j=34 -> lsz=6, rsz=0, combined=6 >= lrg_bub(5) and |58-25|+1 = 34 >= dtt(30) -> check 1 ->
    // ssr(24), ssl(19) and the lower pair 18/101 become ssRNA -> the stem walk stops at 25 / 100.
    [Test]
    public void AnalyzeHairpIndex_LargeBulgeFarFromLoop_EndsStemAboveIt()
    {
        string upper5 = "GCAUCGAUCGGCAUCGGAUCGCUAGCGAUCCGAUGC"[..34];
        string lower5 = "CGAUCGGC"; // 8 pairs
        string seq = "AAAAAAAAAA" + lower5 + "AAAAAA" + upper5 + "GAAAAAAC" + ReverseComplement(upper5) + ReverseComplement(lower5) + "AAAAAAAAAAAA";
        string fold = new string('.', 10) + new string('(', 8) + new string('.', 6) + new string('(', 34) + new string('.', 8) +
                      new string(')', 34) + new string(')', 8) + new string('.', 12);
        Assert.That(seq.Length, Is.EqualTo(fold.Length));
        var h = AnalyzeHairpIndex(seq, fold).Single();
        Assert.Multiple(() =>
        {
            Assert.That((h.ApicalLoopStart, h.ApicalLoopEnd), Is.EqualTo((57, 66)));
            Assert.That((h.Stem5Length, h.Stem3Length), Is.EqualTo((34, 34)));
            Assert.That((h.BasalJunction5, h.BasalJunction3), Is.EqualTo((24, 99)), "pair 25/100 (1-based)");
        });
    }

    // H7 — the same bulge but close to the loop (< dtt pairs from the apical pair, combined 6 < super_bub 12): ignored, the stem goes through.
    [Test]
    public void AnalyzeHairpIndex_LargeBulgeNearLoop_IsIgnored()
    {
        string upper5 = "GCAUCGAUCGGCAUCGGAUC"; // 20 pairs above the bulge
        string lower5 = "CGAUCGGCAUCGAUC";       // 15 pairs below
        string seq = "AAAAAAAAAA" + lower5 + "AAAAAA" + upper5 + "GAAAAAAC" + ReverseComplement(upper5) + ReverseComplement(lower5) + "AAAAAAAAAAAA";
        string fold = new string('.', 10) + new string('(', 15) + new string('.', 6) + new string('(', 20) + new string('.', 8) +
                      new string(')', 20) + new string(')', 15) + new string('.', 12);
        var h = AnalyzeHairpIndex(seq, fold).Single();
        Assert.Multiple(() =>
        {
            Assert.That(h.BasalJunction5, Is.EqualTo(10), "stem base = first pair (11, 1-based)");
            Assert.That(h.Stem3Length, Is.EqualTo(35));
            Assert.That(h.Stem5Length, Is.EqualTo(41), "5' side counts the bulge nucleotides (paired and unpaired)");
            Assert.That(h.StemLength, Is.EqualTo(35), "shorter arm");
        });
    }

    // H8 — validation and degenerate inputs.
    [Test]
    public void AnalyzeHairpIndex_Validation()
    {
        var (seq, fold) = PerfectStem();
        Assert.Throws<ArgumentNullException>(() => AnalyzeHairpIndex(null!));
        Assert.Throws<ArgumentException>(() => AnalyzeHairpIndex(seq, fold[..^1]), "length mismatch");
        Assert.Throws<ArgumentException>(() => AnalyzeHairpIndex(seq, fold.Remove(10, 1).Insert(10, ")")), "unbalanced");
        var pk = fold.ToCharArray();
        pk[10] = '[';
        pk[55] = ']';
        Assert.Throws<ArgumentException>(() => AnalyzeHairpIndex(seq, new string(pk)), "balanced but not only ().");
        Assert.Throws<ArgumentException>(() => AnalyzeHairpIndex(seq, fold, new HairpIndexParameters(LargeBubble: 0)));
        Assert.Throws<ArgumentException>(() => AnalyzeHairpIndex(seq, fold, new HairpIndexParameters(CactusBreak: -1)));
        Assert.That(AnalyzeHairpIndex(""), Is.Empty);
        Assert.That(AnalyzeHairpIndex("GGGAAAC"), Is.Empty, "fewer than 8 nt");
        Assert.That(AnalyzeHairpIndex("GGGAAACCC"), Is.Empty, "a 3-bp hairpin is shorter than the minimum stem");
        Assert.That(AnalyzeHairpIndex(new string('A', 50), new string('.', 50)), Is.Empty, "no pair");
    }

    // H9 — T/U and case do not matter; the canonical MFE fold is the default structure.
    [Test]
    public void AnalyzeHairpIndex_DnaAndLowercase_SameAsRna_DefaultFoldEqualsExplicitMfe()
    {
        var (seq, fold) = PerfectStem();
        var rna = Keys(AnalyzeHairpIndex(seq, fold));
        Assert.That(Keys(AnalyzeHairpIndex(seq.Replace('U', 'T').ToLowerInvariant(), fold)), Is.EqualTo(rna));
        string mfe = Seqeron.Genomics.Analysis.RnaSecondaryStructure.CalculateMfeStructure(seq).DotBracket;
        Assert.That(Keys(AnalyzeHairpIndex(seq)), Is.EqualTo(Keys(AnalyzeHairpIndex(seq, mfe))));
    }

    private static string[] Keys(IReadOnlyList<HairpIndexHairpin> hairpins) =>
        hairpins.Select(h => $"{h.ApicalLoopStart},{h.ApicalLoopEnd},{h.Stem5Length},{h.Stem3Length},{h.BasalJunction5},{h.BasalJunction3}," +
                             $"{h.HasApicalUgug},{h.HasApicalUgu},{h.BasalUgStart},{string.Join('/', h.CnncDistances)}").ToArray();

    // ───────────────────────── Roden 2017 Supplemental Table S1 oracle ─────────────────────────

    public sealed record Expected(int Loop5, int Loop3, int StemL, int StemR, bool Ugug, bool Ugu, int BasalUg1, int[] Cnnc);

    private static IEnumerable<TestCaseData> OracleRows() =>
        MiRnaHairpIndexReferenceData.Rows.Select(r =>
        {
            var f = r.Split('|');
            var loops = f[3].Length == 0 ? [] : f[3].Split(';').Select(l =>
            {
                var c = l.Split(',');
                return new Expected(int.Parse(c[0]), int.Parse(c[1]), int.Parse(c[2]), int.Parse(c[3]), c[4] == "G", c[5] == "U", int.Parse(c[6]),
                    c[7].Length == 0 ? [] : c[7].Split('/').Select(int.Parse).ToArray());
            }).ToArray();
            return new TestCaseData(f[0], f[1], f[2], loops).SetName("TableS1_" + f[0].Replace(' ', '_'));
        });

    [TestCaseSource(nameof(OracleRows))]
    public void AnalyzeHairpIndex_ReproducesSupplementalTableS1(string name, string seq, string fold, Expected[] expected)
    {
        var got = AnalyzeHairpIndex(seq, fold);
        Assert.That(got, Has.Count.EqualTo(expected.Length), name + " hairpin count (loopNum)");
        for (int k = 0; k < expected.Length; k++)
        {
            var e = expected[k];
            var g = got[k];
            Assert.Multiple(() =>
            {
                Assert.That((g.ApicalLoopStart + 1, g.ApicalLoopEnd + 1), Is.EqualTo((e.Loop5, e.Loop3)), name + " loopIndexes");
                Assert.That((g.Stem5Length, g.Stem3Length), Is.EqualTo((e.StemL, e.StemR)), name + " stemLengths");
                Assert.That(g.HasApicalUgug, Is.EqualTo(e.Ugug), name + " UGUG");
                Assert.That(g.HasApicalUgu, Is.EqualTo(e.Ugu), name + " UGU");
                Assert.That(g.HasBasalUg ? g.BasalUgStart + 1 : 0, Is.EqualTo(e.BasalUg1), name + " basalUG");
                Assert.That(g.CnncDistances, Is.EqualTo(e.Cnnc), name + " CNNCdist");
            });
        }
    }

    [Test]
    public void OracleRows_CoverEachFeatureClass()
    {
        var all = OracleRows().SelectMany(tc => (Expected[])tc.Arguments[3]!).ToList();
        Assert.Multiple(() =>
        {
            Assert.That(all.Count(e => e.Ugug), Is.GreaterThanOrEqualTo(3));
            Assert.That(all.Count(e => e.Ugu && !e.Ugug), Is.GreaterThanOrEqualTo(3));
            Assert.That(all.Count(e => e.BasalUg1 > 0), Is.GreaterThanOrEqualTo(4));
            Assert.That(all.Count(e => e.Cnnc.Length >= 2), Is.GreaterThanOrEqualTo(3));
            Assert.That(OracleRows().Select(tc => ((Expected[])tc.Arguments[3]!).Length).Distinct().Order(), Is.EqualTo(new[] { 0, 1, 2, 3 }));
        });
    }

    // ───────────────────────── Auyeung 2013 Fig. S7F window ─────────────────────────

    [Test]
    public void ApicalWindowConstants_AreP22ToP24()
    {
        Assert.That((ApicalUguGugWindowFirstPosition, ApicalUguGugWindowLastPosition), Is.EqualTo((22, 24)));
    }

    // U1 — the window is measured from the 5p cut: P1 = cut. A UGU or GUG starting at P22, P23 or P24 counts, at P21 or P25 not.
    [TestCase(20, false)]
    [TestCase(21, false)]
    [TestCase(22, true)]
    [TestCase(23, true)]
    [TestCase(24, true)]
    [TestCase(25, false)]
    public void FindApicalUguGugMotifs_StartPositionWindow(int startP, bool expected)
    {
        foreach (string motif in new[] { "UGU", "GUG" })
        {
            var chars = new string('A', 40).ToCharArray();
            for (int k = 0; k < 3; k++) chars[startP - 1 + k] = motif[k];
            string seq = "CCCCC" + new string(chars); // cut = index 5
            var found = FindApicalUguGugMotifs(seq, 5);
            Assert.That(found.Count == 1, Is.EqualTo(expected), motif + " at P" + startP);
            if (expected)
                Assert.That(found[0], Is.EqualTo(5 + startP - 1));
        }
    }

    // U2 — other trinucleotides do not count; UGUG at P24 (mir-30a) yields UGU at P24 only (GUG would start at P25).
    [Test]
    public void FindApicalUguGugMotifs_OtherTrinucleotidesAndUgug()
    {
        string noMotif = "AAAAA" + new string('A', 21) + "UGA" + "GAU" + new string('A', 10);
        Assert.That(FindApicalUguGugMotifs(noMotif, 5), Is.Empty);
        string mir30a = "UGUAAACAUCCUCGACUGGAAGCUGUGAAGCCACAGAUGGGCUUUCAGUCGGAUGUUUGCAGC";
        Assert.That(mir30a.IndexOf("UGUG", StringComparison.Ordinal) + 1, Is.EqualTo(24), "Auyeung 2013: mir-30a UGUG at P24-P27");
        Assert.That(FindApicalUguGugMotifs(mir30a, 0), Is.EqualTo(new[] { 23 }));
        // UGUGUG: UGU at P22, GUG at P23, UGU at P24 -> three starts
        string run = new string('A', 21) + "UGUGUG" + new string('A', 6);
        Assert.That(FindApicalUguGugMotifs(run, 0), Is.EqualTo(new[] { 21, 22, 23 }));
    }

    [Test]
    public void FindApicalUguGugMotifs_DnaLowercaseAndEdges()
    {
        string seq = new string('A', 21) + "tgt" + new string('A', 5);
        Assert.That(FindApicalUguGugMotifs(seq, 0), Is.EqualTo(new[] { 21 }), "DNA lower case");
        Assert.That(FindApicalUguGugMotifs(new string('A', 22), 0), Is.Empty, "window beyond the sequence end");
        Assert.That(FindApicalUguGugMotifs(new string('A', 21) + "UGU", 0), Is.EqualTo(new[] { 21 }), "motif ends exactly at the end");
        Assert.That(FindApicalUguGugMotifs(new string('A', 21) + "UG", 0), Is.Empty, "motif cut by the end");
        Assert.Throws<ArgumentNullException>(() => FindApicalUguGugMotifs(null!, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindApicalUguGugMotifs("ACGU", -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindApicalUguGugMotifs("ACGU", 4));
    }

    // U3 — Auyeung Supplemental Table S2 (human representative pre-miRNAs; pre-miRNA = starts at the 5p Drosha cut): UGU/GUG starting at
    // P22..P24. Rows: name|pre-miRNA|window starts (P). Facts only, docs/THIRD_PARTY_DATA.md.
    private static readonly string[] TableS2Rows =
    [
        "hsa-mir-101-1|CAGUUAUCACAGUGCUGAUGCUGUCUAUUCUAAAGGUACAGUACUGUGAUAACUGAA|22",
        "hsa-mir-103a-1|UCGGCUUCUUUACAGUGCUGCCUUGUUGCAUAUGGAUCAAGCAGCAUUGUACAGGGCUAUGAAG|24",
        "hsa-mir-1224|GUGAGGACUCGGGAGGUGGAGGGUGGUGCCGCCGGGGCCGGGCGCUGUUUCAGCUCGCUUCUCCCCCCACCUCCUCUCUCCUCAGGU|23",
        "hsa-mir-30a|UGUAAACAUCCUCGACUGGAAGCUGUGAAGCCACAGAUGGGCUUUCAGUCGGAUGUUUGCAGC|24",
        "hsa-mir-10b|UACCCUGUAGAACCGAAUUUGUGUGGUAUCCGUAUAGUCACAGAUUCGAUUCUAGGGGAAUA|22,23",
        "hsa-mir-122|UGGAGUGUGACAAUGGUGUUUGUGUCUAAACUAUCAAACGCCAUUAUCACACUAAAUA|22,23",
        "hsa-let-7g|UGAGGUAGUAGUUUGUACAGUUUGAGGGUCUAUGAUACCACCCGGUACAGGAGAUAACUGUACAGGCCACUGCCUUGC|",
        "hsa-mir-100|AACCCGUAGAUCCGAACUUGUGGUAUUAGUCCGCACAAGCUUGUAUCUAUAGGUAUG|",
        "hsa-mir-1-1|ACAUACUUCUUUAUAUGCCCAUAUGGACCUGCUAAGCUAUGGAAUGUAAAGAAGUAUGUAU|",
        "hsa-mir-1185-2|AGAGGAUACCCUUUGUAUGUUCACUUGAUUAAUGGCGAAUAUACAGGGGGAGACUCUCA|",
        "hsa-mir-1193|GGGAUGGUAGACCGGUGACGUGCACUUCAUUUACGAUGUAGGUCACCCGUUUGACUAUCCACCA|",
    ];

    private static IEnumerable<TestCaseData> TableS2() => TableS2Rows.Select(r =>
    {
        var f = r.Split('|');
        return new TestCaseData(f[0], f[1], f[2].Length == 0 ? [] : f[2].Split(',').Select(int.Parse).ToArray()).SetName("TableS2_" + f[0]);
    });

    [TestCaseSource(nameof(TableS2))]
    public void FindApicalUguGugMotifs_AuyeungTableS2Rows(string name, string pre, int[] expectedP)
    {
        var found = FindApicalUguGugMotifs(pre, 0);
        Assert.That(found.Select(i => i + 1), Is.EqualTo(expectedP), name);
    }

    // U4 — integrated in the cleavage result: a perfect 30-bp stem folded explicitly; the basal 11-bp ruler puts the cut at the 12th pair
    // (index 11) so P22 = index 32, i.e. the loop base 3 (loop = idx 30..33, 3' arm starts at 34): loop CCUG + first 3' base U -> UGU at index 32.
    [Test]
    public void PredictDroshaDicerCleavage_ReportsApicalUguGugWindow()
    {
        string arm5 = "GCAUCGGCAUGCCGAUCGAUCGGCAUCGGA"; // ends in A, pairs with the first U of the 3' arm
        string seq = arm5 + "CCUG" + ReverseComplement(arm5) + "AAAAAAAAAAAAAAAAAAAA";
        string fold = new string('(', 30) + "...." + new string(')', 30) + new string('.', 20);
        var cut = PredictDroshaDicerCleavage(seq, 0, fold)!.Value;
        Assert.Multiple(() =>
        {
            Assert.That(cut.DroshaCut5Prime, Is.EqualTo(11));
            Assert.That(seq.Substring(32, 3), Is.EqualTo("UGU"));
            Assert.That(cut.ApicalUguGugStarts, Is.EqualTo(new[] { 32 }), "UGU starts at P22");
            Assert.That(cut.HasApicalUguGugMotif, Is.True);
        });
        // no motif in the window
        string seq2 = arm5 + "CCAC" + ReverseComplement(arm5) + "AAAAAAAAAAAAAAAAAAAA";
        var cut2 = PredictDroshaDicerCleavage(seq2, 0, fold)!.Value;
        Assert.Multiple(() =>
        {
            Assert.That(cut2.ApicalUguGugStarts, Is.Empty);
            Assert.That(cut2.HasApicalUguGugMotif, Is.False);
        });
    }
}
