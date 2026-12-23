// MRNA-IVT-001 - IVT premature-termination signals and 3'-end self-complementarity (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/MRNA-IVT-001-Evidence.md
// TestSpec: tests/TestSpecs/MRNA-IVT-001.md
// Oracle:   tools/review/oracles/B32/mrna_ivt_template_oracle.py (ViennaRNA 2.8.0 on RefSeq NC_001604.1 Tphi window)
// Source: Macdonald LE, Zhou Y, McAllister WT (1993) J Mol Biol 232:1030. https://doi.org/10.1006/jmbi.1993.1458
//         Macdonald LE, Durbin RK, Dunn JJ, McAllister WT (1994) J Mol Biol 238. https://doi.org/10.1006/jmbi.1994.1277
//         Cazenave C, Uhlenbeck OC (1994) PNAS 91:6972. https://doi.org/10.1073/pnas.91.15.6972
//         Gholamalipour Y et al. (2018) NAR 46:9253. https://doi.org/10.1093/nar/gky896
//
// Stem-loop thresholds (MinStemPairs, MaxStemEnergy, MaxGapToUTract) and the minimum U run are ASSUMPTIONS A1-A3 of the
// TestSpec: they are exercised ONLY by the tests labelled "ASSUMPTION" below; no MUST test depends on them.

using System.Text.Json;
using Rows = Seqeron.Genomics.Tests.Unit.MolTools.MrnaIvtTemplate_OracleRows;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

[TestFixture]
public class MrnaIvtTemplate_FindTerminationSignals_Tests
{
    private static string Control(string name) => Rows.Named("termination_control", name).GetProperty("sequence").GetString()!;

    private static string TphiWindow() => Rows.OfKind("tphi_refseq").Single().GetProperty("window50").GetString()!;

    #region FindTerminationSignals(string, IvtTerminationOptions?)

    // M5 - the natural T7 terminator Tphi (stem + six U + terminal G) is flagged; ViennaRNA MFE -22.8, tolerance 3 kcal/mol (two Turner implementations).
    [Test]
    public void FindTerminationSignals_TphiWindow_FlagsStemLoopUTract()
    {
        JsonElement row = Rows.OfKind("tphi_refseq").Single();
        string win = row.GetProperty("window50").GetString()!;
        double mfe = row.GetProperty("mfe").GetDouble();

        var signals = MrnaIvtTemplate.FindTerminationSignals(win);

        var stemLoop = signals.Where(s => s.Kind == IvtTerminationKind.StemLoopUTract).ToList();
        Assert.That(stemLoop, Has.Count.EqualTo(1), "Macdonald 1994: stem-loop followed by a U tract terminates");
        IvtTerminationSignal s0 = stemLoop[0];
        Assert.That(s0.End, Is.InRange(49, 50), "signal ends with the U run [43,49) (or the terminal G, index 49)");
        Assert.That(s0.Start, Is.LessThanOrEqualTo(43));
        Assert.That(s0.StemFreeEnergy, Is.Not.Null);
        Assert.That(s0.StemFreeEnergy!.Value, Is.EqualTo(mfe).Within(3.0),
            "ViennaRNA 2.8.0 MFE -22.8 kcal/mol; C# Turner energy compared with a stated 3 kcal/mol tolerance");
    }

    // M6 - a stem-loop lacking the 3' U tract does not terminate (Macdonald 1993/1994). Oracle MFE -22.1 / -21.7.
    [TestCase("tphi_without_u_tract")]
    [TestCase("tphi_hairpin_only")]
    public void FindTerminationSignals_HairpinWithoutUTract_NotFlagged(string control)
    {
        var signals = MrnaIvtTemplate.FindTerminationSignals(Control(control));

        Assert.That(signals.Where(s => s.Kind == IvtTerminationKind.StemLoopUTract), Is.Empty,
            "Macdonald 1993: 'stem-loop structures that lack a 3' U-tract fail to terminate'");
    }

    // M7 / INV-6 - A- and C-homopolymers (and G) are not termination signals (Macdonald 1993: not A- or C-rich).
    [TestCase("polyA40")]
    [TestCase("polyC12")]
    [TestCase("polyG8")]
    public void FindTerminationSignals_NonUHomopolymers_NoSignal(string control)
    {
        Assert.That(MrnaIvtTemplate.FindTerminationSignals(Control(control)), Is.Empty);
    }

    // M7 - an mRNA poly(A) tail of 120 never terminates.
    [Test]
    public void FindTerminationSignals_PolyA120Tail_NoSignal()
    {
        Assert.That(MrnaIvtTemplate.FindTerminationSignals(new string('A', 120)), Is.Empty);
    }

    // M8 - eight U (oracle polyU8): U-rich runs terminate inefficiently but are flagged; covers [0,8).
    [Test]
    public void FindTerminationSignals_PolyU8_OneUracilRun()
    {
        var signals = MrnaIvtTemplate.FindTerminationSignals(Control("polyU8"));

        Assert.That(signals, Has.Count.EqualTo(1));
        Assert.That(signals[0].Kind, Is.EqualTo(IvtTerminationKind.UracilRun));
        Assert.That(signals[0].Start, Is.EqualTo(0));
        Assert.That(signals[0].End, Is.EqualTo(8), "End is exclusive");
    }

    // M9 - the PTH-type motif UUUUCUUG terminates without a stem-loop (Macdonald 1994): [10,18) in the oracle sequence.
    [Test]
    public void FindTerminationSignals_PthMotif_InterruptedUTract()
    {
        var signals = MrnaIvtTemplate.FindTerminationSignals(Control("pth_motif_UUUUCUUG"));

        var interrupted = signals.Where(s => s.Kind == IvtTerminationKind.InterruptedUTract).ToList();
        Assert.That(interrupted, Has.Count.EqualTo(1));
        Assert.That(interrupted[0].Start, Is.EqualTo(10));
        Assert.That(interrupted[0].End, Is.EqualTo(18));
        Assert.That(signals.Any(s => s.Kind == IvtTerminationKind.StemLoopUTract), Is.False,
            "the oracle fold of the control has MFE -1.3 only: no stable stem-loop");
    }

    // C1 - an A-run in the template strand is a U-run in the RNA: the RNA carries the advisory UracilRun.
    [Test]
    public void FindTerminationSignals_SixUracilsInTranscript_FlaggedAsUracilRun()
    {
        var signals = MrnaIvtTemplate.FindTerminationSignals("GCATGCATGCTTTTTTACGTACGTAC");

        Assert.That(signals.Any(s => s.Kind == IvtTerminationKind.UracilRun && s.Start == 10 && s.End == 16), Is.True,
            "Macdonald 1993: six U is the shortest characterised U tract (assumption A1 for the minimum)");
    }

    // C2 / INV-7 - deterministic.
    [Test]
    public void FindTerminationSignals_RepeatedCall_IsIdentical()
    {
        var first = MrnaIvtTemplate.FindTerminationSignals(TphiWindow());
        var second = MrnaIvtTemplate.FindTerminationSignals(TphiWindow());

        Assert.That(second, Is.EqualTo(first));
    }

    // S8 - case-insensitive.
    [Test]
    public void FindTerminationSignals_LowerCase_EqualsUpperCase()
    {
        Assert.That(MrnaIvtTemplate.FindTerminationSignals(TphiWindow().ToLowerInvariant()),
            Is.EqualTo(MrnaIvtTemplate.FindTerminationSignals(TphiWindow())));
    }

    // M16 - contract.
    [Test]
    public void FindTerminationSignals_Null_ThrowsArgumentNull() =>
        Assert.Throws<ArgumentNullException>(() => MrnaIvtTemplate.FindTerminationSignals(null!));

    [Test]
    public void FindTerminationSignals_NonAcgt_ThrowsArgument() =>
        Assert.Throws<ArgumentException>(() => MrnaIvtTemplate.FindTerminationSignals("ACGTNACGT"));

    [Test]
    public void FindTerminationSignals_UracilInDnaInput_ThrowsArgument() =>
        Assert.Throws<ArgumentException>(() => MrnaIvtTemplate.FindTerminationSignals("GGGUUUUUUG"));

    #endregion

    #region ASSUMPTION tests (A1-A3: thresholds are exposed parameters, not published values)

    // ASSUMPTION A1 - minimum U run is a parameter (default 6, the length of both characterised terminators).
    [Test]
    public void Assumption_A1_MinUracilRun_IsConfigurable()
    {
        string eight = Control("polyU8");

        Assert.That(MrnaIvtTemplate.FindTerminationSignals(eight, new IvtTerminationOptions(MinUracilRun: 9)),
            Is.Empty, "A1: a run of 8 is below a configured minimum of 9");
        Assert.That(MrnaIvtTemplate.FindTerminationSignals("GCATGCATGCTTTTTACGTACGTAC"),
            Is.Empty, "A1: five U (below the default minimum of 6) is not flagged");
    }

    // ASSUMPTION A2 - the stem stability thresholds are parameters; an impossible one suppresses the Tphi call.
    [Test]
    public void Assumption_A2_StemThresholds_AreConfigurable()
    {
        string win = TphiWindow();

        Assert.That(MrnaIvtTemplate.FindTerminationSignals(win, new IvtTerminationOptions(MaxStemEnergy: -100.0))
            .Where(s => s.Kind == IvtTerminationKind.StemLoopUTract), Is.Empty,
            "A2: no stem reaches -100 kcal/mol");
        Assert.That(MrnaIvtTemplate.FindTerminationSignals(win, new IvtTerminationOptions(MinStemPairs: 40))
            .Where(s => s.Kind == IvtTerminationKind.StemLoopUTract), Is.Empty,
            "A2: the Tphi stem has 15 bp, below a configured minimum of 40");
    }

    // ASSUMPTION A3 - maximum gap between stem and U tract is a parameter: a 30-nt A spacer exceeds a configured gap of 10.
    [Test]
    public void Assumption_A3_MaxGapToUTract_IsConfigurable()
    {
        string spaced = Control("tphi_hairpin_only") + new string('A', 30) + "TTTTTTG";

        var signals = MrnaIvtTemplate.FindTerminationSignals(spaced, new IvtTerminationOptions(MaxGapToUTract: 10));

        Assert.That(signals.Where(s => s.Kind == IvtTerminationKind.StemLoopUTract), Is.Empty,
            "A3: the U tract lies 30 nt downstream of the stem, beyond the configured maximum gap");
    }

    #endregion

    #region ThreePrimeSelfComplementarityStem(string, int)

    // S6 / ASSUMPTION A4 - Gholamalipour 2018: 2-3 bp stems at the 3' end suffice for RNA-templated extension.
    [Test]
    public void Assumption_A4_ThreePrimeStem_ThreeBpWithFourNtLoop_Reported()
    {
        string transcript = new string('A', 20) + "GCCTTTTGGC";

        int stem = MrnaIvtTemplate.ThreePrimeSelfComplementarityStem(transcript);

        Assert.That(stem, Is.GreaterThanOrEqualTo(3), "GCC ... GGC closes a 3-bp stem around a 4-nt loop");
    }

    [Test]
    public void ThreePrimeSelfComplementarityStem_NonComplementaryTail_ReportsZero()
    {
        Assert.That(MrnaIvtTemplate.ThreePrimeSelfComplementarityStem(new string('A', 60)), Is.EqualTo(0));
    }

    [Test]
    public void ThreePrimeSelfComplementarityStem_NullOrNonPositiveWindow_Throws()
    {
        Assert.Throws<ArgumentNullException>(() => MrnaIvtTemplate.ThreePrimeSelfComplementarityStem(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => MrnaIvtTemplate.ThreePrimeSelfComplementarityStem("GCCTTTTGGC", 0));
    }

    #endregion
}
