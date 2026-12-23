// POP-SELECT-001 — Selection Signature Detection (integrated Haplotype Score, iHS)
// Evidence: docs/Evidence/POP-SELECT-001-Evidence.md
// TestSpec: tests/TestSpecs/POP-SELECT-001.md
// Source: Voight BF, Kudaravalli S, Wen X, Pritchard JK (2006). PLoS Biology 4(3):e72.
//         Sabeti PC et al. (2002). Nature 419:832-837.
//         Szpiech ZA, Hernandez RD (2014). selscan. Mol Biol Evol 31(10):2824.

namespace Seqeron.Genomics.Tests.Unit.Population;

[TestFixture]
public class PopulationGeneticsAnalyzer_SelectionSignature_Tests
{
    private const double Tol = 1e-10;

    // The hand-derived panels below are tiny: the derived EHH never decays before the last marker, so they
    // are integrated up to the edge (scikit-allel include_edges=True / selscan --trunc). The default
    // (Voight: no value when EHH has not decayed before a chromosome end) is tested separately.
    private static readonly PopulationGeneticsAnalyzer.IhsOptions Edges = new() { IncludeEdges = true };

    #region CalculateEhh

    // M1 — selscan Eq. 3: EHH_c = Σ C(n_h,2)/C(n_c,2).
    // {11,11,11,10}: (C(3,2)+C(1,2))/C(4,2) = (3+0)/6 = 0.5.
    // {00,00,01,01}: (C(2,2)+C(2,2))/C(4,2) = (1+1)/6 = 0.333333...
    [Test]
    public void CalculateEhh_WorkedValues_MatchSelscanFormula()
    {
        double ehhDerived = PopulationGeneticsAnalyzer.CalculateEhh(new[] { "11", "11", "11", "10" });
        double ehhAncestral = PopulationGeneticsAnalyzer.CalculateEhh(new[] { "00", "00", "01", "01" });

        Assert.Multiple(() =>
        {
            Assert.That(ehhDerived, Is.EqualTo(0.5).Within(Tol),
                "EHH for 3x'11'+1x'10' must be (C(3,2)+C(1,2))/C(4,2) = 0.5 (selscan Eq. 3).");
            Assert.That(ehhAncestral, Is.EqualTo(1.0 / 3.0).Within(Tol),
                "EHH for 2x'00'+2x'01' must be (1+1)/6 = 0.3333... (selscan Eq. 3).");
        });
    }

    // M2 — boundary values of the combinatorial formula.
    [Test]
    public void CalculateEhh_SingleAndDistinct_ReturnExtremes()
    {
        double single = PopulationGeneticsAnalyzer.CalculateEhh(new[] { "AAA" });
        double allDistinct = PopulationGeneticsAnalyzer.CalculateEhh(new[] { "AB", "CD", "EF" });

        Assert.Multiple(() =>
        {
            Assert.That(single, Is.EqualTo(1.0).Within(Tol),
                "A single chromosome is trivially homozygous: EHH = 1.");
            Assert.That(allDistinct, Is.EqualTo(0.0).Within(Tol),
                "All-distinct haplotypes share no pairs: EHH = 0.");
        });
    }

    // M15 — null input.
    [Test]
    public void CalculateEhh_Null_Throws()
    {
        Assert.That(() => PopulationGeneticsAnalyzer.CalculateEhh(null!),
            NUnit.Framework.Throws.TypeOf<ArgumentNullException>(), "Null haplotype list must throw.");
    }

    // M16 — empty sample.
    [Test]
    public void CalculateEhh_Empty_ReturnsZero()
    {
        Assert.That(PopulationGeneticsAnalyzer.CalculateEhh(Array.Empty<string>()),
            Is.EqualTo(0.0).Within(Tol), "Empty sample has no pairs: EHH = 0.");
    }

    #endregion

    #region CalculateIHS

    // M3 — constructed panel: 3 identical derived haplotypes (slow decay), 3 distinct ancestral
    // (instant decay). positions 0,10,20,30,40; core index 2.
    // Derived EHH = 1 at every flank marker -> iHH_D = (1+1)/2*10 + (1+1)/2*10 (right) + same (left) = 40.
    // Ancestral EHH = 0 at first flank -> iHH_A = (1+0)/2*10 (right, then EHH<0.05 stop) + same (left) = 10.
    // unstandardized iHS = ln(iHH_A/iHH_D) = ln(10/40) = ln(0.25) = -1.3862943611198906 (Voight 2006).
    [Test]
    public void CalculateIHS_ConstructedPanel_MatchesDerivedValues()
    {
        var haplotypes = new[] { "AA1GG", "AA1GG", "AA1GG", "TC0TC", "GA0AG", "CT0CA" };
        var positions = new[] { 0, 10, 20, 30, 40 };

        var result = PopulationGeneticsAnalyzer.CalculateIHS(haplotypes, positions, coreIndex: 2, Edges);

        Assert.Multiple(() =>
        {
            Assert.That(result.IhhAncestral, Is.EqualTo(10.0).Within(Tol),
                "iHH_A = two trapezoids ½(1+0)*10 (both directions, truncated at EHH<0.05) = 10.");
            Assert.That(result.IhhDerived, Is.EqualTo(40.0).Within(Tol),
                "iHH_D = four trapezoids ½(1+1)*10 (identical derived haplotypes) = 40.");
            Assert.That(result.UnstandardizedIHS, Is.EqualTo(Math.Log(0.25)).Within(Tol),
                "unstandardized iHS = ln(iHH_A/iHH_D) = ln(10/40) = -1.3862943611 (Voight 2006).");
            Assert.That(result.DerivedAlleleFrequency, Is.EqualTo(0.5).Within(Tol),
                "3 derived of 6 chromosomes -> derived allele frequency 0.5.");
        });
    }

    // M4 — balanced decay: both alleles have identical flanks, equal decay -> iHH_A/iHH_D = 1 -> iHS = 0.
    [Test]
    public void CalculateIHS_BalancedDecay_ReturnsZero()
    {
        // Core idx 1; flanks identical within each allele and symmetric across alleles.
        var haplotypes = new[] { "G1G", "G1G", "G0G", "G0G" };
        var positions = new[] { 0, 5, 10 };

        var result = PopulationGeneticsAnalyzer.CalculateIHS(haplotypes, positions, coreIndex: 1, Edges);

        Assert.That(result.UnstandardizedIHS, Is.EqualTo(0.0).Within(Tol),
            "Balanced EHH decay gives iHH_A/iHH_D = 1 and ln(1) = 0 (Voight 2006).");
    }

    // M5 — sign convention: long derived haplotype -> negative iHS (Voight 2006: negative ⇒ derived sweep).
    [Test]
    public void CalculateIHS_LongDerivedHaplotype_ReturnsNegative()
    {
        var haplotypes = new[] { "AA1GG", "AA1GG", "AA1GG", "TC0TC", "GA0AG", "CT0CA" };
        var positions = new[] { 0, 10, 20, 30, 40 };

        var result = PopulationGeneticsAnalyzer.CalculateIHS(haplotypes, positions, coreIndex: 2, Edges);

        // Voight (2006): negative iHS ⇒ long derived haplotype. Exact value is known for this
        // panel (iHH_A=10, iHH_D=40 ⇒ ln(10/40)), so lock it instead of a one-sided bound.
        Assert.That(result.UnstandardizedIHS, Is.EqualTo(Math.Log(10.0 / 40.0)).Within(Tol),
            "A long derived haplotype yields iHH_D=40, iHH_A=10 ⇒ ln(iHH_A/iHH_D)=ln(0.25)<0 (Voight 2006).");
    }

    // S1 — Voight (2006) sign convention, exercised through CalculateIHS end-to-end:
    // UnstandardizedIHS must equal ln(IhhAncestral / IhhDerived) — ancestral numerator, derived
    // denominator (selscan note: Voight = reciprocal of selscan's ln(iHH_1/iHH_0)).
    // The rehh reference SNP F1205400 (IHH_A=284429.9, IHH_D=2057107.4 ⇒ -1.97857) anchors the
    // arithmetic direction the implementation must reproduce.
    [Test]
    public void CalculateIHS_VoightSignConvention_AncestralOverDerived()
    {
        // Asymmetric panel: derived flanks more conserved than ancestral (derived sweep).
        var haplotypes = new[] { "AA1GG", "AA1GG", "AT1GC", "TC0TC", "GA0AG", "CT0CA" };
        var positions = new[] { 0, 10, 20, 30, 40 };

        var result = PopulationGeneticsAnalyzer.CalculateIHS(haplotypes, positions, coreIndex: 2, Edges);

        // rehh reference arithmetic (documents the expected direction/sign for the genome SNP).
        Assert.That(Math.Log(284429.9 / 2057107.4), Is.EqualTo(-1.9785692742315621).Within(1e-9),
            "rehh F1205400: ln(IHH_A/IHH_D) = -1.97857 (Gautier et al.) — ancestral over derived.");

        // The implementation must realise exactly the Voight ratio ln(iHH_A/iHH_D), not its reciprocal.
        Assert.That(result.UnstandardizedIHS,
            Is.EqualTo(Math.Log(result.IhhAncestral / result.IhhDerived)).Within(Tol),
            "CalculateIHS must return ln(iHH_A/iHH_D) (Voight 2006 sign), not selscan's reciprocal.");
        // And the reciprocal must be the wrong sign (guards against a silent swap in the code).
        Assert.That(result.UnstandardizedIHS,
            Is.Not.EqualTo(Math.Log(result.IhhDerived / result.IhhAncestral)).Within(Tol),
            "Derived/ancestral (selscan) would be the opposite sign; the code must not use it here.");
    }

    // M10 — null haplotypes.
    [Test]
    public void CalculateIHS_NullHaplotypes_Throws()
    {
        Assert.That(() => PopulationGeneticsAnalyzer.CalculateIHS(null!, new[] { 0, 1 }, 0),
            NUnit.Framework.Throws.TypeOf<ArgumentNullException>(), "Null haplotypes must throw.");
    }

    // M11 — monomorphic core (only derived present) is not a valid iHS site.
    [Test]
    public void CalculateIHS_MonomorphicCore_Throws()
    {
        var haplotypes = new[] { "A1A", "A1A", "A1A" };
        var positions = new[] { 0, 5, 10 };

        Assert.That(() => PopulationGeneticsAnalyzer.CalculateIHS(haplotypes, positions, 1),
            NUnit.Framework.Throws.TypeOf<ArgumentException>(),
            "iHS requires a polymorphic focal SNP (both alleles present) (Voight 2006).");
    }

    // M12 — inconsistent haplotype length vs positions.
    [Test]
    public void CalculateIHS_InconsistentLength_Throws()
    {
        var haplotypes = new[] { "A1A", "A0" };
        var positions = new[] { 0, 5, 10 };

        Assert.That(() => PopulationGeneticsAnalyzer.CalculateIHS(haplotypes, positions, 1),
            NUnit.Framework.Throws.TypeOf<ArgumentException>(),
            "Each haplotype must have one allele per position.");
    }

    // M13 — invalid (non 0/1) core allele.
    [Test]
    public void CalculateIHS_InvalidAllele_Throws()
    {
        var haplotypes = new[] { "AGA", "A0A" };
        var positions = new[] { 0, 5, 10 };

        Assert.That(() => PopulationGeneticsAnalyzer.CalculateIHS(haplotypes, positions, 1),
            NUnit.Framework.Throws.TypeOf<ArgumentException>(),
            "Core alleles must be polarized '0'/'1' (Voight 2006).");
    }

    // M14 — coreIndex out of range.
    [Test]
    public void CalculateIHS_CoreIndexOutOfRange_Throws()
    {
        var haplotypes = new[] { "A1A", "A0A" };
        var positions = new[] { 0, 5, 10 };

        Assert.That(() => PopulationGeneticsAnalyzer.CalculateIHS(haplotypes, positions, 3),
            NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(), "coreIndex >= positions.Count must throw.");
    }

    // C1 — INV-04 property: ln(iHH_A/iHH_D) = -ln(iHH_D/iHH_A) (Voight vs selscan sign symmetry).
    [Test]
    public void CalculateIHS_SignSymmetry_Property()
    {
        var haplotypes = new[] { "AA1GG", "AT1GG", "AA1GC", "TC0TC", "GA0AG", "CT0CA" };
        var positions = new[] { 0, 10, 20, 30, 40 };

        var result = PopulationGeneticsAnalyzer.CalculateIHS(haplotypes, positions, coreIndex: 2, Edges);
        double selscanSign = Math.Log(result.IhhDerived / result.IhhAncestral);

        Assert.That(result.UnstandardizedIHS, Is.EqualTo(-selscanSign).Within(Tol),
            "ln(iHH_A/iHH_D) must equal -ln(iHH_D/iHH_A) (selscan sign note, INV-04).");
    }

    #endregion

    #region StandardizeIHS

    // M6 — within one frequency bin, standardized = (x-mean)/sd. For {-1,0,1}: mean 0, sample sd 1.
    [Test]
    public void StandardizeIHS_SingleBin_CentersToZeroUnitSd()
    {
        var scores = new (double, double)[] { (-1.0, 0.5), (0.0, 0.5), (1.0, 0.5) };

        var standardized = PopulationGeneticsAnalyzer.StandardizeIHS(scores, binCount: 20);

        Assert.Multiple(() =>
        {
            Assert.That(standardized[0], Is.EqualTo(-1.0).Within(Tol),
                "(-1 - 0)/1 = -1 (Voight standardization, sample sd of {-1,0,1} = 1).");
            Assert.That(standardized[1], Is.EqualTo(0.0).Within(Tol), "(0 - 0)/1 = 0.");
            Assert.That(standardized[2], Is.EqualTo(1.0).Within(Tol), "(1 - 0)/1 = 1.");
        });
    }

    // M7 — a singleton bin has no SD: rehh ihh2ihs gives NA (sd of one value), scikit-allel NaN (0/0).
    [Test]
    public void StandardizeIHS_SingletonBin_ReturnsNaN()
    {
        var scores = new (double, double)[] { (3.7, 0.9) };

        var standardized = PopulationGeneticsAnalyzer.StandardizeIHS(scores);

        Assert.That(standardized[0], Is.NaN, "A single SNP in a bin has an undefined SD: NaN (rehh NA).");
    }

    // S2 — two frequency bins are standardized independently.
    [Test]
    public void StandardizeIHS_TwoBins_StandardizedIndependently()
    {
        // Bin 0 (p in [0,0.1)): values {-2,2} -> mean 0, sd = sqrt(8) -> ±sqrt(2).
        // Bin 9 (p in [0.45,0.5)): values {10,20} -> mean 15, sd = sqrt(50) -> ∓... centered at 0.
        var scores = new (double, double)[] { (-2.0, 0.05), (2.0, 0.05), (10.0, 0.48), (20.0, 0.48) };

        var standardized = PopulationGeneticsAnalyzer.StandardizeIHS(scores, binCount: 10);

        Assert.Multiple(() =>
        {
            Assert.That(standardized[0] + standardized[1], Is.EqualTo(0.0).Within(Tol),
                "Bin 0 standardized values are symmetric about 0 (per-bin mean removed).");
            Assert.That(standardized[2] + standardized[3], Is.EqualTo(0.0).Within(Tol),
                "Bin 9 standardized values are symmetric about 0 independently of bin 0.");
            Assert.That(standardized[2], Is.EqualTo(standardized[0]).Within(Tol),
                "Each bin standardized to unit sd: the lower value maps to the same z in both bins.");
        });
    }

    // M18 — null scores and bad bin count.
    [Test]
    public void StandardizeIHS_NullOrBadBin_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.That(() => PopulationGeneticsAnalyzer.StandardizeIHS(null!),
                NUnit.Framework.Throws.TypeOf<ArgumentNullException>(), "Null scores must throw.");
            Assert.That(() => PopulationGeneticsAnalyzer.StandardizeIHS(
                    new (double, double)[] { (1.0, 0.5) }, binCount: 0),
                NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(), "binCount < 1 must throw.");
        });
    }

    #endregion

    #region ScanForSelection

    // M8 — proportion of |iHS|>2 per window (Voight criterion). 2 of 4 extreme -> 0.5.
    [Test]
    public void ScanForSelection_HalfExtreme_ReturnsProportionHalf()
    {
        var scores = new[] { 2.5, 0.3, -3.0, 1.0 };

        var windows = PopulationGeneticsAnalyzer.ScanForSelection(scores, windowSize: 4).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(windows, Has.Count.EqualTo(1), "4 scores in one window of size 4.");
            Assert.That(windows[0].ExtremeCount, Is.EqualTo(2),
                "|2.5|>2 and |-3.0|>2 are extreme; |0.3| and |1.0| are not.");
            Assert.That(windows[0].ProportionExtreme, Is.EqualTo(0.5).Within(Tol),
                "Proportion of |iHS|>2 = 2/4 = 0.5 (Voight 2006).");
        });
    }

    // M9 — windowing of 5 scores with windowSize 2 -> windows of size 2,2,1.
    [Test]
    public void ScanForSelection_FiveScoresWindowTwo_ReturnsThreeWindows()
    {
        var scores = new[] { 3.0, 0.0, 0.0, 0.0, 5.0 };

        var windows = PopulationGeneticsAnalyzer.ScanForSelection(scores, windowSize: 2).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(windows.Select(w => w.SnpCount), Is.EqualTo(new[] { 2, 2, 1 }),
                "5 SNPs split into windows of 2,2,1.");
            Assert.That(windows[0].ExtremeCount, Is.EqualTo(1), "Window 0: only 3.0 is extreme.");
            Assert.That(windows[2].ProportionExtreme, Is.EqualTo(1.0).Within(Tol),
                "Window 2 holds only 5.0 (extreme): proportion 1/1 = 1.");
        });
    }

    // M17 — null scores and bad window size.
    [Test]
    public void ScanForSelection_NullOrBadWindow_Throws()
    {
        IReadOnlyList<double> nullScores = null!;
        IReadOnlyList<double> oneScore = new[] { 1.0 };
        Assert.Multiple(() =>
        {
            Assert.That(() => PopulationGeneticsAnalyzer.ScanForSelection(nullScores).ToList(),
                NUnit.Framework.Throws.TypeOf<ArgumentNullException>(), "Null scores must throw.");
            Assert.That(() => PopulationGeneticsAnalyzer.ScanForSelection(oneScore, 0).ToList(),
                NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(), "windowSize < 1 must throw.");
        });
    }

    #endregion

    #region Reference cross-checks (scikit-allel 1.3.13 ihs / ehh_decay, rehh 3.2.3 ihh2ihs)

    // Reference values: scikit-allel 1.3.13 `allel.ihs(h, pos, min_ehh=0.05, min_maf=0.05, ...)`, whose
    // log(ihh1/ihh0) is negated here to the Voight sign ln(iHH_A/iHH_D). 20 phased chromosomes x 16 markers,
    // simulated from three founder haplotypes with 8% mutation; one 31 kb gap between markers 8 and 9
    // (scaled by 20/31 under Voight's rule). Reproduce: `-allel.ihs(h, pos, include_edges=True, ...)`
    // with gap_scale=20000/max_gap=200000 (scaled case) or gap_scale=0/max_gap=0 (unscaled case).
    private static readonly string[] RefHaplotypes =
    {
        "1011111011111100",
        "0100011000111001",
        "0100111010011001",
        "0000011010011000",
        "1100111010011001",
        "1011111111011001",
        "0100111010011101",
        "1011111011101100",
        "1011111011101100",
        "0100111010111001",
        "0101111111011001",
        "0100111010011001",
        "1111111111010001",
        "1111111111011001",
        "0100111010011001",
        "1111111011011001",
        "1011111011100100",
        "1011111011100011",
        "0100111010010001",
        "0100111010011001"
    };

    private static IEnumerable<int> PolymorphicRefMarkers =>
        Enumerable.Range(0, RefPositions.Length).Where(m => RefHaplotypes.Select(h => h[m]).Distinct().Count() > 1);

    private static readonly int[] RefPositions = { 2549, 2786, 3682, 5711, 5924, 6510, 8268, 8803, 9056, 40467, 41767, 42954, 43394, 45030, 47029, 48421 };

    private static void AssertScores(PopulationGeneticsAnalyzer.IhsOptions options, double[] expected)
    {
        for (int core = 0; core < RefPositions.Length; core++)
        {
            // A monomorphic marker is rejected (documented contract); scikit-allel reports NaN for it.
            if (RefHaplotypes.Select(h => h[core]).Distinct().Count() < 2)
            {
                Assert.That(expected[core], Is.NaN);
                Assert.That(() => PopulationGeneticsAnalyzer.CalculateIHS(RefHaplotypes, RefPositions, core, options),
                    NUnit.Framework.Throws.TypeOf<ArgumentException>(), $"marker {core} is monomorphic");
                continue;
            }

            double actual = PopulationGeneticsAnalyzer.CalculateIHS(RefHaplotypes, RefPositions, core, options).UnstandardizedIHS;
            if (double.IsNaN(expected[core]))
                Assert.That(actual, Is.NaN, $"marker {core}: scikit-allel reports NaN (MAF filter or EHH not decayed)");
            else
                Assert.That(actual, Is.EqualTo(expected[core]).Within(1e-12), $"marker {core}");
        }
    }

    [Test]
    public void CalculateIHS_MatchesScikitAllel_IncludeEdges_GapScaled()
    {
        double[] expected = { 0.618176741940004, 0.22505636597477804, -0.013430733309954323, 0.21802652721802349, -0.9778481778375717, double.NaN, double.NaN, -0.47875089720983843, double.NaN, 0.048509099023343744, 0.11946751027779041, 0.8483983230286684, -0.3527167312854242, 0.3465445978101843, double.NaN, -0.2882850359237641 };
        AssertScores(new() { IncludeEdges = true }, expected);
    }

    [Test]
    public void CalculateIHS_MatchesScikitAllel_IncludeEdges_NoGapRules()
    {
        double[] expected = { 0.6255292858004652, 0.23083275486576962, -0.005504790537117353, 0.23562563405247378, -1.2849958008879718, double.NaN, double.NaN, -0.46547232335688216, double.NaN, 0.0030215226355264782, 0.08268455966481847, 0.9194766060736679, -0.3530094613079264, 0.40365163498462747, double.NaN, -0.3137919533682737 };
        AssertScores(new() { IncludeEdges = true, GapScale = null, MaxGap = null }, expected);
    }

    // Default (Voight): no iHS when EHH does not decay below 0.05 before a chromosome end; the founders
    // keep EHH high, so scikit-allel (include_edges=False) returns NaN for all 16 markers.
    [Test]
    public void CalculateIHS_DefaultOptions_EhhNotDecayedBeforeEdge_IsNaN()
    {
        foreach (int core in PolymorphicRefMarkers)
            Assert.That(PopulationGeneticsAnalyzer.CalculateIHS(RefHaplotypes, RefPositions, core).UnstandardizedIHS, Is.NaN,
                $"marker {core}: EHH reaches the chromosome end above the cutoff ⇒ no iHS (Voight 2006 M&M)");
    }

    // scikit-allel max_gap=25000: the 31 kb gap is met by every integration that reaches it ⇒ NaN everywhere.
    [Test]
    public void CalculateIHS_GapBeyondMaxGap_IsNaN()
    {
        var options = new PopulationGeneticsAnalyzer.IhsOptions { IncludeEdges = true, MaxGap = 25000 };
        foreach (int core in PolymorphicRefMarkers)
            Assert.That(PopulationGeneticsAnalyzer.CalculateIHS(RefHaplotypes, RefPositions, core, options).UnstandardizedIHS, Is.NaN);
    }

    // EHH exactly at the cutoff stops the integration (Voight "drops below" is read as in scikit-allel
    // `ehh_cur <= min_ehh`, selscan `while ehh > cutoff`, rehh `y <= threshold`).
    // 16 ancestral carriers whose 4-bit class codes give EHH = 1, 56/120, 26/120, 14/120, 6/120 = 0.05 exactly
    // (pair counts 56, 26, 14, 6 of 120) over the 4 splitting markers; scikit-allel: iHH_A = 132.5, iHH_D = 600, iHS(Voight) = -1.5103470097898695.
    [Test]
    public void CalculateIHS_EhhExactlyAtCutoff_StopsThere_MatchesScikitAllel()
    {
        int[] codes = { 0, 0, 0, 1, 1, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11 };
        var haplotypes = new List<string>();
        foreach (int c in codes)
            haplotypes.Add("0" + string.Concat(Enumerable.Range(0, 4).Select(i => (char)('0' + ((c >> i) & 1)))) + "01");
        for (int i = 0; i < 8; i++)
            haplotypes.Add("1000001");
        var positions = Enumerable.Range(0, 7).Select(i => 1000 + 100 * i).ToArray();

        var result = PopulationGeneticsAnalyzer.CalculateIHS(haplotypes, positions, 0, new() { IncludeEdges = true });

        Assert.Multiple(() =>
        {
            Assert.That(result.IhhAncestral, Is.EqualTo(132.5).Within(1e-9));
            Assert.That(result.IhhDerived, Is.EqualTo(600.0).Within(1e-9));
            Assert.That(result.UnstandardizedIHS, Is.EqualTo(-1.5103470097898695).Within(1e-12));
        });
    }

    // scikit-allel: an allele carried by one chromosome has no pair ⇒ NaN; MAF <= min_maf ⇒ NaN.
    [Test]
    public void CalculateIHS_SingletonAllele_IsNaN()
    {
        var haplotypes = new[] { "A1A", "A0A", "A0A", "A0A", "A0A", "A0A" };

        var result = PopulationGeneticsAnalyzer.CalculateIHS(haplotypes, new[] { 0, 10, 20 }, 1,
            new() { IncludeEdges = true, MinMaf = 0 });

        Assert.Multiple(() =>
        {
            Assert.That(result.IhhDerived, Is.NaN, "one derived chromosome: no pair, EHH undefined");
            Assert.That(result.UnstandardizedIHS, Is.NaN);
            Assert.That(result.DerivedAlleleFrequency, Is.EqualTo(1.0 / 6).Within(Tol));
        });
    }

    [Test]
    public void CalculateIHS_LowMinorAlleleFrequency_IsNaN()
    {
        // MAF = 1/21 < 0.05 (Voight: iHS only for MAF > 5%).
        var haplotypes = new[] { "A1A" }.Concat(Enumerable.Repeat("A0A", 20)).ToArray();

        var result = PopulationGeneticsAnalyzer.CalculateIHS(haplotypes, new[] { 0, 10, 20 }, 1, new() { IncludeEdges = true });

        Assert.That(result.UnstandardizedIHS, Is.NaN);
    }

    // One chromosome per allele: no pair, no EHH (scikit-allel: NaN); a lone marker has no flank either.
    [Test]
    public void CalculateIHS_SingleMarker_IsNaN()
    {
        var result = PopulationGeneticsAnalyzer.CalculateIHS(new[] { "1", "0" }, new[] { 5 }, 0,
            new() { IncludeEdges = true, MinMaf = 0 });

        Assert.Multiple(() =>
        {
            Assert.That(result.IhhAncestral, Is.NaN, "one ancestral chromosome: no pair");
            Assert.That(result.UnstandardizedIHS, Is.NaN);
        });
    }

    [Test]
    public void CalculateIHS_PositionsNotIncreasing_Throws()
    {
        Assert.That(() => PopulationGeneticsAnalyzer.CalculateIHS(new[] { "010", "000", "110" }, new[] { 0, 10, 10 }, 1),
            NUnit.Framework.Throws.TypeOf<ArgumentException>(), "duplicate positions (rehh also rejects them)");
    }

    // iHH is integrated over the genetic map when given (scikit-allel map_pos): doubling the map scales iHH, not iHS.
    [Test]
    public void CalculateIHS_MapPositions_ScaleIhhNotIhs()
    {
        var haplotypes = new[] { "AA1GG", "AA1GG", "AA1GG", "TC0TC", "GA0AG", "CT0CA" };
        var positions = new[] { 0, 10, 20, 30, 40 };
        var map = positions.Select(p => p * 0.5).ToArray();

        var result = PopulationGeneticsAnalyzer.CalculateIHS(haplotypes, positions, 2, Edges, map);

        Assert.Multiple(() =>
        {
            Assert.That(result.IhhDerived, Is.EqualTo(20.0).Within(Tol));
            Assert.That(result.IhhAncestral, Is.EqualTo(5.0).Within(Tol));
            Assert.That(result.UnstandardizedIHS, Is.EqualTo(Math.Log(0.25)).Within(Tol));
        });
    }

    // scikit-allel ehh_decay on 6 variants x 8 haplotypes: EHH at successive variants from the first.
    [Test]
    public void CalculateEhh_MatchesScikitAlleleEhhDecay()
    {
        string[] haplotypes = { "101111", "010001", "010011", "000001", "110011", "101111", "010011", "101111" };
        double[] expected = { 0.42857142857142855, 0.21428571428571427, 0.21428571428571427,
                              0.21428571428571427, 0.14285714285714285, 0.14285714285714285 };

        for (int length = 1; length <= expected.Length; length++)
        {
            var window = haplotypes.Select(h => h[..length]).ToList();
            Assert.That(PopulationGeneticsAnalyzer.CalculateEhh(window), Is.EqualTo(expected[length - 1]).Within(1e-15),
                $"EHH over the first {length} variants");
        }
    }

    // rehh 3.2.3 ihh2ihs(scan, freqbin = 0.05, min_maf = 0.05): 36 SNPs in the bins [0.05,0.10), [0.30,0.35),
    // [0.80,0.85); input is log(IHH_A/IHH_D) with the derived allele frequency, output the standardized IHS
    // (sample SD, N-1). Reproduce with set.seed(11), see Evidence.
    [Test]
    public void StandardizeIHS_MatchesRehhIhh2Ihs()
    {
        var data = new (double, double)[]
        {
            (-0.60107813549593614, 0.068),
            (-0.95866647647226566, 0.06),
            (-0.42070933798298094, 0.075),
            (-0.36372300221349335, 0.06),
            (-1.5443761809494658, 0.062),
            (0.23391961346193743, 0.089),
            (0.73775132343845906, 0.063),
            (-1.8660297207247687, 0.069),
            (-0.053124906277088255, 0.086),
            (0.94759586633691006, 0.064),
            (-0.60782145426925693, 0.065),
            (-2.1416737438450753, 0.073),
            (-0.25066403686172833, 0.087),
            (0.10967997563110375, 0.086),
            (1.0291906907859083, 0.329),
            (-1.8655149954213557, 0.323),
            (-1.0587286823847084, 0.319),
            (0.48648391402199931, 0.313),
            (0.46164339965750506, 0.306),
            (1.0538232184772431, 0.319),
            (-1.384677912271445, 0.308),
            (-0.40346371516721852, 0.327),
            (-0.75818972209174174, 0.315),
            (-0.34605085557174514, 0.314),
            (1.5674362734108183, 0.302),
            (-1.0194608619978642, 0.319),
            (0.76385941687702397, 0.816),
            (-0.52748730473209782, 0.801),
            (-1.2648871387987037, 0.805),
            (1.4301248602650425, 0.816),
            (-1.2302012783623444, 0.82),
            (0.65847032650165593, 0.813),
            (1.6701765252519301, 0.816),
            (-0.58915045645342345, 0.808),
            (0.027867556418678805, 0.833),
            (1.6045927297631701, 0.826),
        };
        double[] expected =
        {
            -0.128788005203058997, -0.522843511200119626, 0.069974956631744634,
            0.132772807689339051, -1.168284392563837759, 0.791363528746930389,
            1.346576427663298103, -1.522740435582009999, 0.475045963245172564,
            1.577821096622023189, -0.136219013395510929, -1.826494872063840980,
            0.257361623078437518, 0.654453826331432897, 1.115053982523642073,
            -1.540112922748957169, -0.800088702598092172, 0.617256545016719005,
            0.594471599395193340, 1.137648152504679766, -1.099065421412049659,
            -0.199047338209850933, -0.524419537018616100, -0.146385430140469286,
            1.608759392612266304, -0.764070319924465058, 0.450376251098025093,
            -0.691067839252721416, -1.342868528204888889, 1.039300000416506720,
            -1.312209085817116705, 0.357220979641180048, 1.251485891155987629,
            -0.745572984111882886, -0.200179905206460840, 1.193515220281371469
        };

        var actual = PopulationGeneticsAnalyzer.StandardizeIHS(data, binCount: 20);

        for (int i = 0; i < expected.Length; i++)
            Assert.That(actual[i], Is.EqualTo(expected[i]).Within(1e-12), $"SNP {i}");
    }

    [Test]
    public void StandardizeIHS_NaNScoresAreExcludedFromBinStatistics()
    {
        var scores = new (double, double)[] { (-1.0, 0.5), (double.NaN, 0.5), (0.0, 0.5), (1.0, 0.5) };

        var standardized = PopulationGeneticsAnalyzer.StandardizeIHS(scores);

        Assert.Multiple(() =>
        {
            Assert.That(standardized[0], Is.EqualTo(-1.0).Within(Tol));
            Assert.That(standardized[1], Is.NaN);
            Assert.That(standardized[2], Is.EqualTo(0.0).Within(Tol));
            Assert.That(standardized[3], Is.EqualTo(1.0).Within(Tol));
        });
    }

    [Test]
    public void StandardizeIHS_NoSpreadInBin_IsNaN()
    {
        var standardized = PopulationGeneticsAnalyzer.StandardizeIHS(new (double, double)[] { (2.0, 0.5), (2.0, 0.5) });

        Assert.That(standardized, Is.All.NaN, "SD = 0: 0/0 is undefined (rehh/scikit-allel NaN), not 0");
    }

    [Test]
    public void StandardizeIHS_FrequencyOutsideUnitInterval_Throws()
    {
        Assert.That(() => PopulationGeneticsAnalyzer.StandardizeIHS(new (double, double)[] { (1.0, 1.5) }),
            NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
    }

    // Voight: windows hold SNPs "with iHS"; NaN scores are skipped before the windows are cut.
    [Test]
    public void ScanForSelection_NaNScoresSkipped_ThresholdConfigurable()
    {
        var scores = new[] { 3.0, double.NaN, 0.5, double.NaN, 2.5, 1.0 };

        var windows = PopulationGeneticsAnalyzer.ScanForSelection(scores, windowSize: 2).ToList();
        var strict = PopulationGeneticsAnalyzer.ScanForSelection(scores, windowSize: 4, extremeThreshold: 2.7).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(windows.Select(w => (w.SnpCount, w.ExtremeCount)), Is.EqualTo(new[] { (2, 1), (2, 1) }));
            Assert.That(strict.Single().ExtremeCount, Is.EqualTo(1), "only 3.0 exceeds 2.7");
            Assert.That(strict.Single().SnpCount, Is.EqualTo(4), "four scored SNPs");
        });
    }

    #endregion
}
