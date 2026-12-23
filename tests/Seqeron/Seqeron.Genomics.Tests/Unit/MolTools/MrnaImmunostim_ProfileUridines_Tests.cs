// MRNA-IMMUNOSTIM-001 - uridine content vs nucleoside modification (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/MRNA-IMMUNOSTIM-001-Evidence.md
// TestSpec: tests/TestSpecs/MRNA-IMMUNOSTIM-001.md
// Oracle:   tools/review/oracles/B32/mrna_immunostim_oracle.py (TestData/MrnaImmunostim/mrna_immunostim_oracle.jsonl.gz; ViennaRNA 2.8.0, Python regex)
// Source: Kariko K et al. (2005) Immunity 23:165. https://doi.org/10.1016/j.immuni.2005.06.008
//         Kariko K et al. (2008) Mol Ther 16:1833. https://doi.org/10.1038/mt.2008.200
//         Baiersdorfer M et al. (2019) Mol Ther Nucleic Acids 15:26. https://doi.org/10.1016/j.omtn.2019.02.018

using Throws = NUnit.Framework.Throws;
using Rows = Seqeron.Genomics.Tests.Unit.MolTools.MrnaImmunostim_OracleRows;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

[TestFixture]
public class MrnaImmunostim_ProfileUridines_Tests
{
    #region Counts

    // M6 - oracle rows: BNT162b2 transcript U 794 (0.1895, UGUGU x7, UGU x63, GUCCUUCAA x0, RNA40 x0), poly-U-30, poly-A-100.
    [TestCase("bnt162b2-transcript", 794)]
    [TestCase("poly-U-30", 30)]
    [TestCase("poly-A-100", 0)]
    public void UridineCounts_EqualOracle(string id, int uridines)
    {
        string rna = Rows.Rna(id);
        UridineProfile p = MrnaImmunostim.ProfileUridines(rna);

        Assert.That(p.Length, Is.EqualTo(rna.Length), $"{id}: length");
        Assert.That(p.Uridines, Is.EqualTo(uridines), $"{id}: U count (oracle, Python)");
        Assert.That(p.Uridines, Is.EqualTo(Rows.Int(Rows.Row("motif", id), "u")), $"{id}: oracle row u");
        Assert.That(p.UridineFraction, Is.EqualTo(Rows.Row("motif", id).GetProperty("uFraction").GetDouble()).Within(1e-12), $"{id}: U fraction (oracle)");
        Assert.That(p.UnmodifiedUridines, Is.EqualTo(uridines).Within(1e-9), $"{id}: f = 0 leaves all U unmodified (INV-4)");
        Assert.That(p.Tlr78SsRnaChannelActive, Is.EqualTo(uridines > 0), $"{id}: channel active iff Uridines > 0 and f < 1 (INV-5, D8)");
    }

    // M6 - motif counts on the BNT162b2 transcript (oracle, Python regex).
    [Test]
    public void Bnt162b2Transcript_MotifCounts()
    {
        var hits = MrnaImmunostim.FindStimulatoryMotifs(Rows.Rna("bnt162b2-transcript"));

        Assert.That(hits.Count(h => h.Motif == "UGUGU"), Is.EqualTo(7), "oracle: UGUGU x7");
        Assert.That(hits.Count(h => h.Motif == "UGU"), Is.EqualTo(63), "oracle: UGU x63");
        Assert.That(hits.Count(h => h.Motif == "GUCCUUCAA"), Is.EqualTo(0), "oracle: 9-mer x0");
        Assert.That(hits.Count(h => h.Motif == MrnaImmunostim.Rna40), Is.EqualTo(0), "oracle: RNA40 x0");
    }

    // M1 / D3 - RNA40 fractions: G+U 0.65, U 0.35.
    [Test]
    public void Rna40_Fractions()
    {
        UridineProfile p = MrnaImmunostim.ProfileUridines(MrnaImmunostim.Rna40);

        Assert.That(p.GuFraction, Is.EqualTo(0.65).Within(1e-12), "D3 / oracle rna40GuFraction");
        Assert.That(p.UridineFraction, Is.EqualTo(0.35).Within(1e-12), "D3");
    }

    #endregion

    #region Modification

    // M7 - f = 0, 0.25, 1 on the BNT transcript: unmodified U 794, 595.5, 0; channel active, active, inactive.
    [TestCase(0.0, 794.0, true)]
    [TestCase(0.25, 595.5, true)]
    [TestCase(1.0, 0.0, false)]
    public void ModifiedFraction_ScalesUnmodifiedUridines(double f, double unmodified, bool active)
    {
        UridineProfile p = MrnaImmunostim.ProfileUridines(Rows.Rna("bnt162b2-transcript"), f);

        Assert.That(p.Uridines, Is.EqualTo(794), "the U count does not depend on f");
        Assert.That(p.UnmodifiedUridines, Is.EqualTo(unmodified).Within(1e-9), $"D8: 794 x (1 - {f}) (Ev-Kariko2005, 2008; INV-4)");
        Assert.That(p.Tlr78SsRnaChannelActive, Is.EqualTo(active), $"f = {f}: A8 / INV-5");
    }

    // S6 / A8 (ASSUMPTION) - a partial fraction below 1 keeps the channel active.
    [Test]
    [Category("Assumption")]
    public void Assumption_A8_PartialModification_KeepsChannelActive()
    {
        Assert.That(MrnaImmunostim.ProfileUridines(Rows.Rna("bnt162b2-transcript"), 0.99).Tlr78SsRnaChannelActive, Is.True,
            "ASSUMPTION A8: only f = 1 suppresses the TLR7/8 channel");
    }

    // C1 / INV-4 - UnmodifiedUridines is non-increasing in f.
    [Test]
    public void UnmodifiedUridines_NonIncreasingInF()
    {
        double previous = double.MaxValue;
        for (int i = 0; i <= 10; i++)
        {
            double u = MrnaImmunostim.ProfileUridines(Rows.Rna("poly-U-30"), i / 10.0).UnmodifiedUridines;
            Assert.That(u, Is.LessThanOrEqualTo(previous), $"f = {i / 10.0}: INV-4");
            Assert.That(u, Is.EqualTo(30 * (1 - i / 10.0)).Within(1e-9), $"f = {i / 10.0}: U x (1 - f)");
            previous = u;
        }
    }

    #endregion

    #region Contract

    // M15 / INV-14 - null, bad characters, bad fractions, empty.
    [Test]
    public void InputContract()
    {
        Assert.That(() => MrnaImmunostim.ProfileUridines(null!), Throws.InstanceOf<ArgumentNullException>(), "null");
        Assert.That(() => MrnaImmunostim.ProfileUridines("UUXU"), Throws.InstanceOf<ArgumentException>(), "character X");
        Assert.That(() => MrnaImmunostim.ProfileUridines("UU", -0.1), Throws.InstanceOf<ArgumentOutOfRangeException>(), "f < 0");
        Assert.That(() => MrnaImmunostim.ProfileUridines("UU", 1.1), Throws.InstanceOf<ArgumentOutOfRangeException>(), "f > 1");
        Assert.That(() => MrnaImmunostim.ProfileUridines("UU", double.NaN), Throws.InstanceOf<ArgumentOutOfRangeException>(), "f NaN");
        UridineProfile empty = MrnaImmunostim.ProfileUridines("");
        Assert.That((empty.Length, empty.Uridines, empty.UnmodifiedUridines, empty.Tlr78SsRnaChannelActive), Is.EqualTo((0, 0, 0.0, false)), "INV-14: empty = all-zero profile");
    }

    // INV-2 - DNA alphabet / case.
    [Test]
    public void AlphabetAndCase_Invariant()
    {
        UridineProfile rna = MrnaImmunostim.ProfileUridines(Rows.Rna("rna40-ref"), 0.25);

        Assert.That(MrnaImmunostim.ProfileUridines(Rows.Rna("rna40-ref").Replace('U', 't').ToLowerInvariant(), 0.25), Is.EqualTo(rna), "INV-2");
    }

    #endregion
}
