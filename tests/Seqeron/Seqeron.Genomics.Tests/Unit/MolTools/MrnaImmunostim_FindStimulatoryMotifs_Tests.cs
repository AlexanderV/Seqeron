// MRNA-IMMUNOSTIM-001 - TLR7/8 ssRNA stimulatory motifs (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/MRNA-IMMUNOSTIM-001-Evidence.md
// TestSpec: tests/TestSpecs/MRNA-IMMUNOSTIM-001.md
// Oracle:   tools/review/oracles/B32/mrna_immunostim_oracle.py (TestData/MrnaImmunostim/mrna_immunostim_oracle.jsonl.gz; ViennaRNA 2.8.0, Python regex)
// Source: Heil F et al. (2004) Science 303:1526. https://doi.org/10.1126/science.1093620
//         Diebold SS et al. (2004) Science 303:1529. https://doi.org/10.1126/science.1093616
//         Hornung V et al. (2005) Nat Med 11:263. https://doi.org/10.1038/nm1191
//         Judge AD et al. (2005) Nat Biotechnol 23:457 (secondary quotation only, Evidence A1)

using Throws = NUnit.Framework.Throws;
using Rows = Seqeron.Genomics.Tests.Unit.MolTools.MrnaImmunostim_OracleRows;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

[TestFixture]
public class MrnaImmunostim_FindStimulatoryMotifs_Tests
{
    private static string[] AllIds =>
    [
        "bnt162b2-transcript", "t7-tphi-50nt", "hairpin-stem40-loopGAAA", "poly-A-100", "poly-U-30", "three-prime-hairpin-GCCC-AAAA-GGGC",
        "panhandle-blunt", "panhandle-3p-overhang2", "rna40-ref", "hornung9-in-context", "ugugu-overlap", "cpg-krieg"
    ];

    private static void AssertHitsEqualOracle(string id, string input)
    {
        var actual = MrnaImmunostim.FindStimulatoryMotifs(input).Select(h => (h.Start, h.Motif)).ToList();

        Assert.That(actual, Is.EqualTo(Rows.ExpectedHits(id)), $"{id}: exact overlapping hits, Start asc / Length desc (INV-1, INV-3; oracle regex)");
    }

    #region Constants

    // M1 - the sequences printed in the Evidence (Heil 2004 RNA40, Hornung 2005 9-mer, Judge 2005 UGUGU / UGU).
    [Test]
    public void Constants_EqualPublishedSequences()
    {
        Assert.That(MrnaImmunostim.Rna40, Is.EqualTo("GCCCGUCUGUUGUGUGACUC"), "Ev-Heil#2: RNA40 (20 nt)");
        Assert.That(MrnaImmunostim.Rna40, Has.Length.EqualTo(20));
        Assert.That(MrnaImmunostim.HornungMotif, Is.EqualTo("GUCCUUCAA"), "Ev-Hornung#2: 9-mer");
        Assert.That(MrnaImmunostim.JudgeMotifLong, Is.EqualTo("UGUGU"), "Ev-Judge (A1): 5 nt");
        Assert.That(MrnaImmunostim.JudgeMotifShort, Is.EqualTo("UGU"), "Ev-Judge (A1): 3 nt");
        Assert.That(MrnaImmunostim.Rna40.Count(c => c is 'G' or 'U') / 20.0, Is.EqualTo(0.65).Within(1e-12), "D3: G+U fraction 0.65");
        Assert.That(MrnaImmunostim.Rna40.Count(c => c == 'U') / 20.0, Is.EqualTo(0.35).Within(1e-12), "D3: U fraction 0.35");
    }

    #endregion

    #region FindStimulatoryMotifs

    // M2 - UGUGUGU: UGUGU at 0 and 2; UGU at 0, 2, 4 (overlapping occurrences all reported).
    [Test]
    public void OverlappingMotifs_AllOccurrencesReported()
    {
        var hits = MrnaImmunostim.FindStimulatoryMotifs("UGUGUGU");

        Assert.That(hits.Where(h => h.Motif == "UGUGU").Select(h => h.Start), Is.EqualTo(new[] { 0, 2 }), "D1: UGUGU at 0 and 2");
        Assert.That(hits.Where(h => h.Motif == "UGU").Select(h => h.Start), Is.EqualTo(new[] { 0, 2, 4 }), "D1: UGU at 0, 2, 4");
        Assert.That(hits, Has.Count.EqualTo(5));
        AssertHitsEqualOracle("ugugu-overlap", "UGUGUGU");
    }

    // M3 - Hornung 9-mer inside poly(A): one hit at 10, length 9, nothing else.
    [Test]
    public void HornungMotif_InContext_SingleHit()
    {
        var hits = MrnaImmunostim.FindStimulatoryMotifs(new string('A', 10) + "GUCCUUCAA" + new string('A', 10));

        Assert.That(hits, Has.Count.EqualTo(1), "D2: one hit, no other motif");
        Assert.That((hits[0].Motif, hits[0].Start, hits[0].Length), Is.EqualTo(("GUCCUUCAA", 10, 9)), "D2 / Ev-Hornung#2");
        Assert.That(hits[0].Source, Is.Not.Empty, "every hit names its source");
    }

    // M4 - RNA40: RNA40 at 0; UGU at 7, 10, 12; UGUGU at 10.
    [Test]
    public void Rna40_Reference()
    {
        var hits = MrnaImmunostim.FindStimulatoryMotifs(MrnaImmunostim.Rna40);

        Assert.That(hits.Where(h => h.Motif == MrnaImmunostim.Rna40).Select(h => h.Start), Is.EqualTo(new[] { 0 }), "D3: RNA40 at 0");
        Assert.That(hits.Where(h => h.Motif == "UGU").Select(h => h.Start), Is.EqualTo(new[] { 7, 10, 12 }), "D3: UGU at 7, 10, 12");
        Assert.That(hits.Where(h => h.Motif == "UGUGU").Select(h => h.Start), Is.EqualTo(new[] { 10 }), "D3: UGUGU at 10");
        AssertHitsEqualOracle("rna40-ref", MrnaImmunostim.Rna40);
    }

    // INV-1 / INV-3 - every oracle row: exact hit list, in range, substring equals the motif, ordering.
    [TestCaseSource(nameof(AllIds))]
    public void OracleRows_HitsEqualRegexReference(string id)
    {
        string rna = Rows.Rna(id);
        AssertHitsEqualOracle(id, rna);
        foreach (var h in MrnaImmunostim.FindStimulatoryMotifs(rna))
        {
            Assert.That(h.Start + h.Length, Is.LessThanOrEqualTo(rna.Length), $"{id}: hit in range (INV-1)");
            Assert.That(rna.Substring(h.Start, h.Length), Is.EqualTo(h.Motif), $"{id}: substring equals the motif (INV-1)");
        }
    }

    // M5 / INV-2 - DNA alphabet and lower case give identical hits.
    [TestCase("ugugu-overlap")]
    [TestCase("hornung9-in-context")]
    [TestCase("rna40-ref")]
    public void AlphabetAndCase_Invariant(string id)
    {
        string rna = Rows.Rna(id);
        var expected = MrnaImmunostim.FindStimulatoryMotifs(rna);

        Assert.That(MrnaImmunostim.FindStimulatoryMotifs(rna.Replace('U', 'T')), Is.EqualTo(expected), $"{id}: DNA coding strand (INV-2)");
        Assert.That(MrnaImmunostim.FindStimulatoryMotifs(rna.ToLowerInvariant()), Is.EqualTo(expected), $"{id}: lower case (INV-2)");
        Assert.That(MrnaImmunostim.FindStimulatoryMotifs(rna.Replace('U', 't').ToLowerInvariant()), Is.EqualTo(expected), $"{id}: lower-case DNA (INV-2)");
    }

    // S5 - GU content is not the Hornung criterion: poly-U (GU fraction 1.0) has no motif hit; the 9-mer in poly(A) (GU fraction 4/29) has one.
    [Test]
    public void GuContent_IsNotTheCriterion()
    {
        Assert.That(MrnaImmunostim.FindStimulatoryMotifs(new string('U', 30)), Is.Empty, "Ev-Hornung#3: GU content alone is not a motif");
        Assert.That(MrnaImmunostim.FindStimulatoryMotifs(Rows.Rna("hornung9-in-context")), Has.Count.EqualTo(1), "the 9-mer is the criterion");
    }

    // M15 / INV-14 - input contract.
    [Test]
    public void InputContract()
    {
        Assert.That(() => MrnaImmunostim.FindStimulatoryMotifs(null!), Throws.InstanceOf<ArgumentNullException>(), "null");
        Assert.That(() => MrnaImmunostim.FindStimulatoryMotifs("UGUXUGU"), Throws.InstanceOf<ArgumentException>(), "character X");
        Assert.That(() => MrnaImmunostim.FindStimulatoryMotifs("UG1GU"), Throws.InstanceOf<ArgumentException>(), "digit");
        Assert.That(MrnaImmunostim.FindStimulatoryMotifs(""), Is.Empty, "empty is valid: zero hits");
    }

    // S7 - determinism.
    [Test]
    public void RepeatedCalls_AreIdentical()
    {
        string rna = Rows.Rna("bnt162b2-transcript");

        var first = MrnaImmunostim.FindStimulatoryMotifs(rna);
        var second = MrnaImmunostim.FindStimulatoryMotifs(rna);

        Assert.That(second, Is.EqualTo(first), "INV-14");
    }

    #endregion
}
