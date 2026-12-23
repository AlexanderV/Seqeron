// MRNA-UTR-001 - Kozak context scoring (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/MRNA-UTR-001-Evidence.md
// TestSpec: tests/TestSpecs/MRNA-UTR-001.md
// Oracle:   tools/review/oracles/B32/mrna_utr_oracle.py (TestData/MrnaUtr/mrna_utr_oracle.jsonl.gz)
// Source: Kozak M (1987) NAR 15:8125. https://doi.org/10.1093/nar/15.20.8125
//         Kozak M (1997) EMBO J 16:2482. https://doi.org/10.1093/emboj/16.9.2482
//         Noderer WL et al. (2014) Mol Syst Biol 10:748. https://doi.org/10.15252/msb.20145136

using System.Text.Json;
using Throws = NUnit.Framework.Throws;
using Rows = Seqeron.Genomics.Tests.Unit.MolTools.MrnaUtrDesign_OracleRows;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

[TestFixture]
public class MrnaUtrDesign_Kozak_Tests
{
    private static char? Ch(JsonElement row, string name) =>
        row.GetProperty(name).ValueKind == JsonValueKind.Null ? null : row.GetProperty(name).GetString()![0];

    #region ScoreKozak(utr, cds) on real starts

    // M9 - BNT162b2 / mRNA-1273: A at -3, U at +4 -> Adequate, 6/6; HBA1, HBA2, HBB: A, G -> Strong, 6/6.
    [TestCaseSource(nameof(LeaderIds))]
    public void RealStarts_ClassAndCounts_EqualOracle(string id)
    {
        JsonElement row = Rows.ById("utr5_scan", id);
        JsonElement k = row.GetProperty("kozak");
        KozakContext r = MrnaUtrDesign.ScoreKozak(Rows.ToRna(Rows.ElementSeq(id)), Rows.ToRna(Rows.Str(row, "cds_head")));

        Assert.That(r.AugIndex, Is.EqualTo(Rows.ElementSeq(id).Length), $"{id}: AUG is the first codon after the 5'UTR");
        Assert.That(r.MinusThree, Is.EqualTo(Ch(k, "minus3")), $"{id}: -3 (E3 pt 1, oracle)");
        Assert.That(r.PlusFour, Is.EqualTo(Ch(k, "plus4")), $"{id}: +4 (E3 pt 1, oracle)");
        Assert.That(r.Strength, Is.EqualTo(Rows.Strength(Rows.Str(k, "cls"))), $"{id}: -3R/+4G rule-of-thumb class (E4 pt 2, A1)");
        Assert.That(r.ConsensusMatches, Is.EqualTo(k.GetProperty("kozak_consensus_matches").GetInt32()), $"{id}: GCCRCC+G matches (E1, oracle)");
        Assert.That(r.NodererMotifMatches, Is.EqualTo(k.GetProperty("noderer_matches").GetInt32()), $"{id}: RYMRMV+GC matches (E4, oracle)");
    }

    private static string[] LeaderIds => Rows.FivePrimeIds;

    // M9 - the published classes stated in the TestSpec, independent of the row reader.
    [Test]
    public void RealStarts_PublishedClasses()
    {
        foreach (string id in new[] { "BNT162b2_5UTR", "mRNA-1273_5UTR" })
        {
            JsonElement row = Rows.ById("utr5_scan", id);
            KozakContext r = MrnaUtrDesign.ScoreKozak(Rows.ToRna(Rows.ElementSeq(id)), Rows.ToRna(Rows.Str(row, "cds_head")));
            Assert.That((r.MinusThree, r.PlusFour, r.Strength), Is.EqualTo(('A', 'U', KozakStrength.Adequate)), $"{id}: A at -3, U at +4 (E3, E4 pt 2)");
        }
        foreach (string id in new[] { "HBA1_5UTR", "HBA2_5UTR", "HBB_5UTR" })
        {
            JsonElement row = Rows.ById("utr5_scan", id);
            KozakContext r = MrnaUtrDesign.ScoreKozak(Rows.ToRna(Rows.ElementSeq(id)), Rows.ToRna(Rows.Str(row, "cds_head")));
            Assert.That((r.MinusThree, r.PlusFour, r.Strength), Is.EqualTo(('A', 'G', KozakStrength.Strong)), $"{id}: A at -3, G at +4 (E3, E4 pt 2)");
        }
    }

    #endregion

    #region ScoreKozak(sequence, augIndex) - cases D3

    // M10 - the eight kozak_case rows (including truncated contexts).
    [Test]
    public void KozakCases_EqualOracle()
    {
        foreach (JsonElement row in Rows.OfKind("kozak_case"))
        {
            string seq = Rows.Str(row, "seq");
            KozakContext r = MrnaUtrDesign.ScoreKozak(seq, row.GetProperty("aug").GetInt32());

            Assert.That(r.AugIndex, Is.EqualTo(row.GetProperty("aug").GetInt32()), $"{seq}: AUG index");
            Assert.That(r.Strength, Is.EqualTo(Rows.Strength(Rows.Str(row, "cls"))), $"{seq}: class (E4 pt 2, D3)");
            Assert.That(r.ConsensusMatches, Is.EqualTo(row.GetProperty("kozak_consensus_matches").GetInt32()), $"{seq}: consensus matches (E1, D3)");
            Assert.That(r.NodererMotifMatches, Is.EqualTo(row.GetProperty("noderer_matches").GetInt32()), $"{seq}: Noderer matches (E4, D3)");
            Assert.That(r.MinusThree, Is.EqualTo(Ch(row, "minus3")), $"{seq}: -3 (D3)");
            Assert.That(r.PlusFour, Is.EqualTo(Ch(row, "plus4")), $"{seq}: +4 (D3)");
        }
    }

    // M10 / INV-6 - the perfect GCCACC-AUG-G context is Strong with 7 and 7 matches.
    [Test]
    public void PerfectKozak_IsStrong_7And7()
    {
        KozakContext r = MrnaUtrDesign.ScoreKozak("GCCACCAUGG", 6);

        Assert.That(r.Strength, Is.EqualTo(KozakStrength.Strong), "E1 pt 1: GCCACCAUGG is the vertebrate consensus");
        Assert.That(r.ConsensusMatches, Is.EqualTo(7), "INV-6: GCCRCC + G = 7");
        Assert.That(r.NodererMotifMatches, Is.EqualTo(7), "INV-6 / D3: 7 (position +5 does not exist)");
    }

    // M11 - Context strings: -6..-1, AUG, +4, +5; '-' for positions that do not exist (A2).
    [Test]
    public void Context_StringsAreExact()
    {
        Assert.That(MrnaUtrDesign.ScoreKozak("GCCACCAUGG", 6).Context, Is.EqualTo("GCCACCAUGG-"), "D3/A2: +5 does not exist");
        Assert.That(MrnaUtrDesign.ScoreKozak("CCAUGG", 2).Context, Is.EqualTo("----CCAUGG-"), "D3/A2: ----CC + AUG + G-");
    }

    // M11 - the junction context of the real BNT162b2 start spans UTR and CDS: ...CCACC AUG U UC.
    [Test]
    public void Context_SpansUtrCdsJunction()
    {
        KozakContext r = MrnaUtrDesign.ScoreKozak(Rows.ToRna(Rows.ElementSeq("BNT162b2_5UTR")),
            Rows.ToRna(Rows.Str(Rows.ById("utr5_scan", "BNT162b2_5UTR"), "cds_head")));

        Assert.That(r.Context, Is.EqualTo("GCCACCAUGUU"), "oracle: 5'UTR ends GCCACC, CDS starts AUGUUC (-6..-1, AUG, +4, +5)");
    }

    // S1 / INV-7 - alphabet and case.
    [Test]
    public void DnaLowerCase_GivesIdenticalResults()
    {
        KozakContext rna = MrnaUtrDesign.ScoreKozak("GCCACCAUGG", 6);
        KozakContext dna = MrnaUtrDesign.ScoreKozak("gccaccatgg", 6);

        Assert.That(dna, Is.EqualTo(rna), "INV-7: T/U and case give identical results");
    }

    // INV-5 - Strong iff -3 in {A,G} and +4 == G; Adequate iff exactly one holds; else Weak.
    [Test]
    public void Strength_FollowsRuleOfThumb_AllSixteenCombinations()
    {
        foreach (char m3 in "ACGU")
            foreach (char p4 in "ACGU")
            {
                // -3 is the third base before the A of AUG (Kozak 1987 numbering): m3 + two bases + AUG (the test had m3 at -1).
                string seq = m3 + "CC" + "AUG" + p4;
                KozakContext r = MrnaUtrDesign.ScoreKozak(seq, 3);
                int holds = ((m3 == 'A' || m3 == 'G') ? 1 : 0) + (p4 == 'G' ? 1 : 0);
                KozakStrength expected = holds == 2 ? KozakStrength.Strong : holds == 1 ? KozakStrength.Adequate : KozakStrength.Weak;

                Assert.That(r.Strength, Is.EqualTo(expected), $"-3 {m3}, +4 {p4}: INV-5 (E4 pt 2: -3R and +4G)");
                Assert.That(r.ConsensusMatches, Is.InRange(0, 7), "INV-6");
                Assert.That(r.NodererMotifMatches, Is.InRange(0, 8), "INV-6");
            }
    }

    // C2 - Strong implies at least 2 consensus matches (-3 and +4 are both counted in GCCRCC+G).
    // The TestSpec text says >= 3; that does not follow from the definition ("UUUAUUAUGG" is Strong with 2), so the derivable bound is asserted.
    [Test]
    public void StrongRows_HaveAtLeastTwoConsensusMatches()
    {
        foreach (JsonElement row in Rows.OfKind("kozak_case").Where(r => Rows.Str(r, "cls") == "strong"))
            Assert.That(row.GetProperty("kozak_consensus_matches").GetInt32(), Is.GreaterThanOrEqualTo(2),
                $"{Rows.Str(row, "seq")}: -3 and +4 both match GCCRCC+G (INV-5/6)");
        Assert.That(MrnaUtrDesign.ScoreKozak("UUUAUUAUGG", 6).ConsensusMatches, Is.EqualTo(2), "hand count: -3 A and +4 G only");
    }

    #endregion

    #region Input validation (M17)

    // M17 - AUG must be at augIndex; invalid characters and bad indices throw.
    [Test]
    public void InvalidInput_Throws()
    {
        Assert.That(() => MrnaUtrDesign.ScoreKozak((string)null!, 0), Throws.InstanceOf<ArgumentNullException>(), "null sequence");
        Assert.That(() => MrnaUtrDesign.ScoreKozak("", 0), Throws.InstanceOf<ArgumentException>(), "empty sequence");
        Assert.That(() => MrnaUtrDesign.ScoreKozak("GCCACCAUGG", 5), Throws.InstanceOf<ArgumentException>(), "E1: no AUG at index 5");
        Assert.That(() => MrnaUtrDesign.ScoreKozak("GCCACCAUGG", -1), Throws.InstanceOf<ArgumentOutOfRangeException>(), "negative index");
        Assert.That(() => MrnaUtrDesign.ScoreKozak("GCCACCAUGG", 20), Throws.InstanceOf<ArgumentOutOfRangeException>(), "index beyond the sequence");
        Assert.That(() => MrnaUtrDesign.ScoreKozak("GCCXCCAUGG", 6), Throws.InstanceOf<ArgumentException>(), "character outside ACGTU");
        Assert.That(() => MrnaUtrDesign.ScoreKozak("GCC", (string)null!), Throws.InstanceOf<ArgumentNullException>(), "null CDS");
        Assert.That(() => MrnaUtrDesign.ScoreKozak("GCC", "GCCGCC"), Throws.InstanceOf<ArgumentException>(), "CDS must start with AUG");
        Assert.That(() => MrnaUtrDesign.ScoreKozak("GCC", "AU"), Throws.InstanceOf<ArgumentException>(), "CDS shorter than 3");
    }

    // M17 - an empty 5'UTR is valid: the context is all '-' before the AUG.
    [Test]
    public void EmptyFivePrimeUtr_IsValid()
    {
        KozakContext r = MrnaUtrDesign.ScoreKozak("", "AUGGCU");

        Assert.That(r.AugIndex, Is.EqualTo(0));
        Assert.That(r.MinusThree, Is.Null, "A2: position before the 5' end does not exist");
        Assert.That(r.PlusFour, Is.EqualTo('G'), "+4 is the G of GCU");
        Assert.That(r.Context, Is.EqualTo("------AUGGC"), "A2: '-' for non-existent positions");
    }

    #endregion
}
