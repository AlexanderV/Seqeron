namespace Seqeron.Genomics.Tests.Unit.Analysis;

/// <summary>
/// MOTIF-REGULATORY-001 (review 2026-09, B05 F37): Bucher (1990) promoter weight matrices on the native
/// scale with the optimised cut-offs. Expected values: EPD promoter-element pages
/// (epd.expasy.org/epd/promoter_elements/tata_old.php, init.php, ccaat.php, gc.php; opened 2026-12-22) and
/// EPD SSA FindM (epd.expasy.org/ssa/findm.php, "all matches", Real PWM ×100, absolute cut-off) run on the
/// same sequences on 2026-12-22. FindM reports the 1-based forward coordinate of the site's position 0.
/// </summary>
[TestFixture]
[Category("MOTIF-REGULATORY-001")]
public class MotifFinder_BucherNative_Tests
{
    private const string Promoter =
        "GGGGCTATAAAAGGGGGTGGGGGCGCGTTCGTCCTCACTCTCTTCCGCATCGCTGTCTGCGAGGGCCAGCCAATCAGCGCCCCGCCCATTGGCTGGGCGGAGCC";

    // EPD page weight rows A, C, G, T, transcribed verbatim (two decimals).
    private static IEnumerable<TestCaseData> PageCases()
    {
        yield return new TestCaseData("TATA Box", -3, -8.16, 389, new[]
        {
            "-1.02 -3.05 0.00 -4.61 0.00 0.00 0.00 0.00 -0.01 -0.94 -0.54 -0.48 -0.48 -0.74 -0.62",
            "-0.28 -2.06 -5.22 -3.49 -5.17 -4.63 -4.12 -3.74 -1.13 -0.05 0.00 -0.05 -0.11 -0.28 -0.40",
            "0.00 -2.74 -4.28 -4.61 -3.77 -4.73 -2.65 -1.50 0.00 0.00 -0.09 0.00 0.00 0.00 0.00",
            "-1.68 0.00 -2.28 0.00 -2.34 -0.52 -3.65 -0.37 -1.40 -0.97 -1.40 -0.82 -0.66 -0.54 -0.61",
        }, new BucherPreferredRegion(-36, -20, false)).SetName("Page_TataBox_Table3");
        yield return new TestCaseData("Cap Signal", -2, -3.75, 303, new[]
        {
            "-1.14 -5.26 0.00 -1.51 -0.65 -0.55 -0.91 -0.82",
            "-1.16 0.00 -5.21 -0.41 -0.45 0.00 -0.29 -0.18",
            "-0.75 -5.26 -5.21 0.00 -4.56 -0.86 -0.38 -0.65",
            "0.00 -5.26 -2.74 -0.29 0.00 -0.36 0.00 0.00",
        }, new BucherPreferredRegion(1, 5, false)).SetName("Page_CapSignal_Table4");
        yield return new TestCaseData("CCAAT Box", -7, -4.54, 175, new[]
        {
            "-0.02 -0.49 -1.19 0.00 -0.61 -4.39 -4.40 0.00 0.00 -2.12 -1.32 0.00",
            "-0.01 0.00 -0.57 -3.46 -2.45 0.00 0.00 -4.37 -2.45 -4.27 0.00 -2.64",
            "-1.46 -0.24 -1.26 -0.40 0.00 -4.03 -4.40 -4.37 -1.69 -2.26 -0.47 -0.81",
            "0.00 -0.01 0.00 -3.16 -1.44 -3.99 -4.00 -4.37 -1.33 0.00 -2.84 -3.57",
        }, new BucherPreferredRegion(-212, -57, true)).SetName("Page_CcaatBox_Table5");
        yield return new TestCaseData("GC Box", -6, -4.90, 274, new[]
        {
            "0.00 0.00 -0.52 -0.39 -4.07 -3.42 -1.05 -1.09 -3.57 -0.03 -1.35 -3.98 -1.56 -0.72",
            "-0.95 -1.12 -2.26 -3.25 -3.80 -4.23 0.00 -3.67 -3.05 -3.52 -1.90 0.00 -0.42 -1.45",
            "-1.16 -0.38 0.00 0.00 0.00 0.00 -4.58 0.00 0.00 0.00 0.00 -1.83 -1.09 -0.27",
            "-0.10 -1.00 -0.15 -3.75 -3.93 -4.02 -0.98 -3.34 -0.69 -1.14 -0.83 -0.56 0.00 0.00",
        }, new BucherPreferredRegion(-164, 1, false)).SetName("Page_GcBox_Table6");
    }

    [TestCaseSource(nameof(PageCases))]
    [Description("Weights, cut-off, first position, column totals and preferred region = EPD promoter-element page")]
    public void NativeMatrix_EqualsEpdPage(string name, int firstPosition, double cutOff, int sites, string[] rows, BucherPreferredRegion region)
    {
        var m = MotifFinder.BucherNativeMatrices.All.Single(x => x.Name == name);
        var w = m.GetWeights();
        var c = m.GetCounts();
        Assert.Multiple(() =>
        {
            Assert.That(m.FirstPosition, Is.EqualTo(firstPosition));
            Assert.That(m.ReferenceColumn, Is.EqualTo(-firstPosition));
            Assert.That(m.CutOff, Is.EqualTo(cutOff));
            Assert.That(m.PreferredRegion, Is.EqualTo(region));
            for (int b = 0; b < 4; b++)
            {
                double[] expected = rows[b].Split(' ').Select(s => double.Parse(s, System.Globalization.CultureInfo.InvariantCulture)).ToArray();
                Assert.That(Enumerable.Range(0, m.Length).Select(j => w[b, j]), Is.EqualTo(expected), $"W row {"ACGT"[b]}");
            }
            for (int j = 0; j < m.Length; j++)
            {
                Assert.That(c[0, j] + c[1, j] + c[2, j] + c[3, j], Is.EqualTo(sites), $"column {j} total");
                double max = Math.Max(Math.Max(w[0, j], w[1, j]), Math.Max(w[2, j], w[3, j]));
                Assert.That(max, Is.EqualTo(0.0), $"column {j} maximum");
            }
        });
    }

    [Test]
    [Description("Counts = EPD pages: equal to JASPAR POL002/003/004/012 except TATA G at position 3 (EPD 20 = TRANSFAC M00252; JASPAR 10, column total 379)")]
    public void NativeCounts_EqualJasparExceptTataG3()
    {
        var pairs = MotifFinder.BucherNativeMatrices.All.Zip(MotifFinder.BucherPromoterMatrices.All);
        foreach (var (native, jaspar) in pairs)
        {
            Assert.That(native.MatrixId, Is.EqualTo(jaspar.MatrixId));
            var n = native.GetCounts();
            var j = jaspar.GetCounts();
            for (int b = 0; b < 4; b++)
                for (int k = 0; k < native.Length; k++)
                {
                    double expected = native.Name == "TATA Box" && b == 2 && k == 6 ? 10 : n[b, k];
                    Assert.That(j[b, k], Is.EqualTo(expected), $"{native.Name} [{b},{k}]");
                }
        }
        Assert.That(MotifFinder.BucherNativeMatrices.TataBox.GetCounts()[2, 6], Is.EqualTo(20));
    }

    [Test]
    [Description("Relative cut-off % = 100·(cut-off − min)/(0 − min): EPD SSA reports −8.16 as 79.04 %; pwmlib CO 79/81.4/87.2/88 %")]
    public void CutOffPercent_IsRelativeScore()
    {
        var expectedPercent = new[] { 79.0, 81.4, 87.2, 88.0 };
        var expectedRelative = new[] { 79.04, 81.52, 87.18, 88.00 };
        var all = MotifFinder.BucherNativeMatrices.All;
        for (int i = 0; i < all.Count; i++)
        {
            var w = all[i].GetWeights();
            double min = 0;
            for (int j = 0; j < all[i].Length; j++)
                min += Math.Min(Math.Min(w[0, j], w[1, j]), Math.Min(w[2, j], w[3, j]));
            Assert.That(all[i].CutOffPercent, Is.EqualTo(expectedPercent[i]));
            Assert.That(Math.Round(100 * (all[i].CutOff - min) / -min, 2), Is.EqualTo(expectedRelative[i]), all[i].Name);
        }
    }

    [Test]
    [Description("EPD SSA FindM (all matches, both strands for CCAAT/GC) on the adenovirus-like promoter: 10 sites, identical positions and scores")]
    public void FindPromoterElementsByNativeCutoff_EqualsFindM()
    {
        var hits = MotifFinder.FindPromoterElementsByNativeCutoff(new DnaSequence(Promoter)).ToList();
        // FindM: TATA 8+ −0.91; Initiator 37 −0.59, 49 −2.64, 68 −3.34, 76 −1.78, 88 −2.87; CCAAT 72+ −2.03,
        // 90− −1.86; GC 18+ −3.88, 84− −2.69 (1-based coordinate of position 0).
        var expected = new (string Name, int Pos, char Strand, string Site, double Score, int FindM)[]
        {
            ("TATA Box", 4, '+', "CTATAAAAGGGGGTG", -0.91, 8),
            ("Cap Signal", 34, '+', "TCACTCTC", -0.59, 37),
            ("Cap Signal", 46, '+', "GCATCGCT", -2.64, 49),
            ("Cap Signal", 65, '+', "CCAGCCAA", -3.34, 68),
            ("Cap Signal", 73, '+', "TCAGCGCC", -1.78, 76),
            ("Cap Signal", 85, '+', "CCATTGGC", -2.87, 88),
            ("CCAAT Box", 64, '+', "GCCAGCCAATCA", -2.03, 72),
            ("CCAAT Box", 85, '-', "CCCAGCCAATGG", -1.86, 90),
            ("GC Box", 11, '+', "AGGGGGTGGGGGCG", -3.88, 18),
            ("GC Box", 76, '-', "AATGGGCGGGGCGC", -2.69, 84),
        };
        Assert.That(hits.Select(h => (h.Name, h.Position, h.Strand, h.Sequence, h.Score)),
            Is.EqualTo(expected.Select(e => (e.Name, e.Pos, e.Strand, e.Site, e.Score))));
        foreach (var (h, e) in hits.Zip(expected))
        {
            var m = MotifFinder.BucherNativeMatrices.All.Single(x => x.Name == h.Name);
            int reference = h.Strand == '+' ? h.Position + m.ReferenceColumn : h.Position + m.Length - 1 - m.ReferenceColumn;
            Assert.That(reference + 1, Is.EqualTo(e.FindM), $"{h.Name} FindM coordinate");
            Assert.That(h.Threshold, Is.EqualTo(m.CutOff));
            Assert.That(m.Score(h.Sequence), Is.EqualTo(h.Score));
        }
    }

    [Test]
    [Description("Single strand: CCAAT/GC minus-strand hits dropped, forward hits unchanged")]
    public void FindPromoterElementsByNativeCutoff_SingleStrand()
    {
        var both = MotifFinder.FindPromoterElementsByNativeCutoff(new DnaSequence(Promoter)).ToList();
        var single = MotifFinder.FindPromoterElementsByNativeCutoff(new DnaSequence(Promoter), bothStrands: false).ToList();
        Assert.That(single, Is.EqualTo(both.Where(h => h.Strand == '+').ToList()));
        Assert.That(single, Has.Count.EqualTo(8));
    }

    [TestCase("GTACATGGGGCGGGG", -8.16, true)]
    [TestCase("GTATAATCGGCCCGT", -8.16, true)]
    [TestCase("GAATAACAAACCGGG", -8.17, false)]
    [TestCase("TCTGTTTG", -3.75, true)]
    [TestCase("TCTGTACC", -3.76, false)]
    [TestCase("TATATCCATTGG", -4.54, true)]
    [TestCase("TTTGCCCAGTCA", -4.55, false)]
    [TestCase("AGGGCGCGGGGCTA", -4.90, true)]
    [TestCase("AAGGCGCGTGGCCT", -4.91, false)]
    [Description("Score exactly at the cut-off is a hit (≥, exact hundredths); 0.01 below is not")]
    public void NativeCutoff_BoundaryIsInclusive(string window, double score, bool hit)
    {
        var m = MotifFinder.BucherNativeMatrices.All.Single(x => x.Length == window.Length);
        Assert.That(m.Score(window), Is.EqualTo(score));
        var hits = MotifFinder.FindPromoterElementsByNativeCutoff(new DnaSequence(window), bothStrands: false)
            .Where(h => h.Name == m.Name).ToList();
        Assert.That(hits, Has.Count.EqualTo(hit ? 1 : 0));
    }

    [Test]
    [Description("EPD coordinates: TSS = +1, the base before it −1 (no 0)")]
    public void EpdRelativePosition_SkipsZero()
    {
        Assert.That(MotifFinder.EpdRelativePosition(100, 100), Is.EqualTo(1));
        Assert.That(MotifFinder.EpdRelativePosition(104, 100), Is.EqualTo(5));
        Assert.That(MotifFinder.EpdRelativePosition(99, 100), Is.EqualTo(-1));
        Assert.That(MotifFinder.EpdRelativePosition(64, 100), Is.EqualTo(-36));
    }

    [Test]
    [Description("Preferred region: TATA position 0 in [−36, −20], cap position 0 in [+1, +5], CCAAT whole motif in [−212, −57], GC position 0 in [−164, +1]")]
    public void FindPromoterElementsByNativeCutoff_PreferredRegion()
    {
        var seq = new DnaSequence(Promoter);
        // TATA position 0 at index 7. TSS 43 → −36 (in); TSS 44 → −37 (out); TSS 27 → −20 (in); TSS 26 → −19 (out).
        int Tata(int tss) => MotifFinder.FindPromoterElementsByNativeCutoff(seq, tss).Count(h => h.Name == "TATA Box");
        Assert.That((Tata(43), Tata(44), Tata(27), Tata(26)), Is.EqualTo((1, 0, 1, 0)));

        // Cap position 0 at index 36 (hit at 34): TSS 36 → +1, TSS 32 → +5 keep it; TSS 37 → −1, TSS 31 → +6 drop it.
        bool Cap34(int tss) => MotifFinder.FindPromoterElementsByNativeCutoff(seq, tss).Any(h => h.Name == "Cap Signal" && h.Position == 34);
        Assert.That((Cap34(36), Cap34(32), Cap34(37), Cap34(31)), Is.EqualTo((true, true, false, false)));

        // CCAAT minus hit at 85..96: TSS 153 → window −68…−57 (in); TSS 152 → −67…−56 (out); TSS 297 → −212…−201 (in); 298 → −213 (out).
        bool Ccaat85(int tss) => MotifFinder.FindPromoterElementsByNativeCutoff(seq, tss).Any(h => h.Name == "CCAAT Box" && h.Position == 85);
        Assert.That((Ccaat85(153), Ccaat85(152), Ccaat85(297), Ccaat85(298)), Is.EqualTo((true, false, true, false)));

        // GC minus hit at 76: minus-strand position 0 is forward index 76 + 13 − 6 = 83. TSS 83 → +1 (in), 82 → +2 (out).
        bool Gc76(int tss) => MotifFinder.FindPromoterElementsByNativeCutoff(seq, tss).Any(h => h.Name == "GC Box" && h.Position == 76);
        Assert.That((Gc76(83), Gc76(82), Gc76(247), Gc76(248)), Is.EqualTo((true, false, true, false)));

        // Without a TSS every hit is kept; with one the result is the filtered subset in the same order.
        var all = MotifFinder.FindPromoterElementsByNativeCutoff(seq).ToList();
        var filtered = MotifFinder.FindPromoterElementsByNativeCutoff(seq, 43).ToList();
        Assert.That(filtered, Is.SubsetOf(all));
    }

    [Test]
    [Description("Windows with N are skipped (NaN score); existing FPR overload unchanged; null argument throws")]
    public void FindPromoterElementsByNativeCutoff_EdgeCases()
    {
        Assert.That(MotifFinder.BucherNativeMatrices.CapSignal.Score("TCANTCTC"), Is.NaN);
        Assert.That(MotifFinder.BucherNativeMatrices.CapSignal.Score("tcactctc"), Is.EqualTo(-0.59));
        Assert.That(MotifFinder.FindPromoterElementsByNativeCutoff(new DnaSequence("ACGT")), Is.Empty);
        Assert.Throws<ArgumentNullException>(() => MotifFinder.FindPromoterElementsByNativeCutoff(null!).ToList());
        Assert.Throws<ArgumentNullException>(() => MotifFinder.FindPromoterElementsByNativeCutoff(null!, 0).ToList());
        Assert.Throws<ArgumentException>(() => MotifFinder.BucherNativeMatrices.TataBox.Score("TATA"));
    }
}
