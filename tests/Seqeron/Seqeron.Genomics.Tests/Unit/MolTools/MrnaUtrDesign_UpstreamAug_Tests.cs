// MRNA-UTR-001 - upstream AUG / uORF scan (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/MRNA-UTR-001-Evidence.md
// TestSpec: tests/TestSpecs/MRNA-UTR-001.md
// Oracle:   tools/review/oracles/B32/mrna_utr_oracle.py (TestData/MrnaUtr/mrna_utr_oracle.jsonl.gz)
// Source: Kozak M (1987) NAR 15:8125. https://doi.org/10.1093/nar/15.20.8125
//         Johnstone TG et al. (2016) EMBO J 35:706. https://doi.org/10.15252/embj.201592759
//         Calvo SE et al. (2009) PNAS 106:7507. https://doi.org/10.1073/pnas.0810916106

using System.Text.Json;
using Throws = NUnit.Framework.Throws;
using Rows = Seqeron.Genomics.Tests.Unit.MolTools.MrnaUtrDesign_OracleRows;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

[TestFixture]
public class MrnaUtrDesign_UpstreamAug_Tests
{
    private static IReadOnlyList<UpstreamAug> Scan(string id, out JsonElement row)
    {
        row = Rows.ById("synthetic_scan", id);
        return MrnaUtrDesign.FindUpstreamAugs(Rows.Str(row, "utr5"), Rows.Str(row, "cds"));
    }

    #region FindUpstreamAugs

    // M7 - no upstream AUG in any library leader with its native CDS head (E12 pt 4, E14 pt 3).
    [TestCaseSource(nameof(LeaderIds))]
    public void LibraryLeaders_HaveNoUpstreamAug(string id)
    {
        JsonElement row = Rows.ById("utr5_scan", id);
        string utr = Rows.ToRna(Rows.ElementSeq(id));
        string cds = Rows.ToRna(Rows.Str(row, "cds_head"));

        Assert.That(row.GetProperty("upstream_aug").GetArrayLength(), Is.EqualTo(0), "oracle utr5_scan: none");
        Assert.That(MrnaUtrDesign.FindUpstreamAugs(utr, cds), Is.Empty, $"{id}: no upstream AUG (E12 pt 4, E14 pt 3)");
    }

    private static string[] LeaderIds => Rows.FivePrimeIds;

    // M8 - the five hand-computed synthetic cases S1-S5 (Evidence D2).
    [Test]
    public void Synthetic_S1_NoAug_IsEmpty()
    {
        Assert.That(Scan("S1_no_aug", out _), Is.Empty, "D2 S1: GCCGCCACC has no AUG");
    }

    [Test]
    public void Synthetic_S2_ClosedInFrameStop_IsUpstreamOrf()
    {
        var r = Scan("S2_inframe_uorf_closed", out _);

        Assert.That(r, Has.Count.EqualTo(1), "D2 S2: one AUG");
        Assert.That(r[0].Start, Is.EqualTo(2), "D2 S2: AUG at 2");
        Assert.That(r[0].Frame, Is.EqualTo(2), "D2 S2: (13-2) mod 3 = 2");
        Assert.That(r[0].StopEnd, Is.EqualTo(11), "D2 S2: AUG GCC UAA ends at 11 <= 13");
        Assert.That(r[0].Kind, Is.EqualTo(UpstreamAugKind.UpstreamOrf), "E5 pt 2: closed before the CDS AUG = uORF");
    }

    [Test]
    public void Synthetic_S3_InFrameNoStop_IsInFrameExtension()
    {
        var r = Scan("S3_oorf_overlap", out _);

        Assert.That(r, Has.Count.EqualTo(1), "D2 S3: one AUG");
        Assert.That((r[0].Start, r[0].Frame), Is.EqualTo((1, 0)), "D2 S3: AUG at 1, (10-1) mod 3 = 0");
        Assert.That(r[0].StopEnd, Is.Null, "D2 S3: AUG CCC ACC AUG GCU GAA, no stop");
        Assert.That(r[0].Kind, Is.EqualTo(UpstreamAugKind.InFrameExtension), "A3: in frame, no stop before the CDS");
    }

    [Test]
    public void Synthetic_S4_OutOfFrameOpen_IsOverlappingOrf()
    {
        var r = Scan("S4_outofframe_oorf", out _);

        Assert.That(r, Has.Count.EqualTo(1), "D2 S4: one AUG");
        Assert.That((r[0].Start, r[0].Frame), Is.EqualTo((2, 2)), "D2 S4: AUG at 2, frame 2");
        Assert.That(r[0].StopEnd, Is.Null, "D2 S4: AUG CCA CCA UGG CUG AAU AA, no in-frame stop");
        Assert.That(r[0].Kind, Is.EqualTo(UpstreamAugKind.OverlappingOrf), "E5 pt 2/E6 pt 1: out-of-frame start");
    }

    [Test]
    public void Synthetic_S5_TwoAugs_OverlappingAndClosed()
    {
        var r = Scan("S5_two_uaug", out _);

        Assert.That(r, Has.Count.EqualTo(2), "D2 S5: two AUGs");
        Assert.That((r[0].Start, r[0].Frame, r[0].StopEnd, r[0].Kind), Is.EqualTo((0, 2, (int?)null, UpstreamAugKind.OverlappingOrf)),
            "D2 S5: AUG at 0, frame 2, AUG AAA UGU AAG CCA UGG CUG AA no stop");
        Assert.That((r[1].Start, r[1].Frame, r[1].StopEnd, r[1].Kind), Is.EqualTo((5, 0, (int?)11, UpstreamAugKind.UpstreamOrf)),
            "D2 S5: AUG at 5, frame 0, AUG UAA ends at 11 <= 14");
    }

    // M8 - the Kozak context of every reported AUG equals the oracle string.
    [TestCase("S2_inframe_uorf_closed")]
    [TestCase("S3_oorf_overlap")]
    [TestCase("S4_outofframe_oorf")]
    [TestCase("S5_two_uaug")]
    public void Synthetic_Contexts_EqualOracle(string id)
    {
        var r = Scan(id, out JsonElement row);
        JsonElement[] exp = row.GetProperty("upstream_aug").EnumerateArray().ToArray();

        Assert.That(r, Has.Count.EqualTo(exp.Length), $"{id}: count (oracle)");
        for (int i = 0; i < exp.Length; i++)
        {
            Assert.That(r[i].Start, Is.EqualTo(exp[i].GetProperty("start").GetInt32()), $"{id}[{i}]: start (oracle)");
            Assert.That(r[i].Frame, Is.EqualTo(exp[i].GetProperty("frame").GetInt32()), $"{id}[{i}]: frame (oracle)");
            Assert.That(r[i].Kind, Is.EqualTo(Rows.Kind(Rows.Str(exp[i], "kind"))), $"{id}[{i}]: kind (oracle)");
            Assert.That(r[i].Context.Context, Is.EqualTo(Rows.Str(exp[i], "context")), $"{id}[{i}]: Kozak context string (oracle, A2)");
        }
    }

    // S2 / INV-3 - overlapping AUGs are all counted, in increasing Start.
    [Test]
    public void OverlappingAugTriplets_AreAllReported()
    {
        var r = MrnaUtrDesign.FindUpstreamAugs("AUGAUG", "AUGGCUGAA");

        Assert.That(r.Select(a => a.Start), Is.EqualTo(new[] { 0, 3 }), "E1 pt 4/INV-3: AUG at 0 and 3");
    }

    // INV-3 - the count equals the number of AUG occurrences (overlapping counted), increasing Start.
    [TestCase("AUGAUGAUG")]
    [TestCase("GAUGGAUGCAUGA")]
    [TestCase("CCCC")]
    [TestCase("")]
    public void Count_EqualsAugOccurrences(string utr)
    {
        var r = MrnaUtrDesign.FindUpstreamAugs(utr, "AUGGCUGAA");
        int expected = Enumerable.Range(0, Math.Max(0, utr.Length - 2)).Count(i => string.CompareOrdinal(utr, i, "AUG", 0, 3) == 0);

        Assert.That(r, Has.Count.EqualTo(expected), "INV-3 (E1 pt 4)");
        Assert.That(r.Select(a => a.Start), Is.Ordered.Ascending, "INV-3: increasing Start");
        Assert.That(r.All(a => a.Frame == (utr.Length - a.Start) % 3), Is.True, "INV-4: Frame = (len - Start) mod 3");
    }

    // S3 - a CDS with an immediate stop: the in-frame scan ends at the CDS stop.
    [Test]
    public void CdsWithImmediateStop_StopEndAfterCdsStop()
    {
        var r = MrnaUtrDesign.FindUpstreamAugs("AAUGCCCACC", "AUGUAA");

        Assert.That(r, Has.Count.EqualTo(1));
        Assert.That(r[0].Frame, Is.EqualTo(0), "AUG at 1, (10-1) mod 3 = 0");
        Assert.That(r[0].StopEnd, Is.EqualTo(16), "codons AUG CCC ACC AUG UAA: stop ends at 10 + 6 = 16 in UTR+CDS coordinates");
        Assert.That(r[0].Kind, Is.EqualTo(UpstreamAugKind.InFrameExtension), "INV-4: stop after the UTR end and Frame 0");
    }

    // S1 - alphabet and case do not matter (INV-7).
    [Test]
    public void DnaLowerCase_GivesIdenticalResults()
    {
        var rna = Scan("S5_two_uaug", out JsonElement row);
        var dna = MrnaUtrDesign.FindUpstreamAugs(Rows.Str(row, "utr5").Replace('U', 't').ToLowerInvariant(),
                                                 Rows.Str(row, "cds").Replace('U', 't').ToLowerInvariant());

        Assert.That(dna, Is.EqualTo(rna), "INV-7: T/U and case give identical results");
    }

    // C1 - prepending 3k non-AUG non-stop nucleotides keeps frames and kinds and shifts starts by 3k (INV-4).
    [TestCase("S2_inframe_uorf_closed", 3)]
    [TestCase("S3_oorf_overlap", 3)]
    [TestCase("S4_outofframe_oorf", 6)]
    [TestCase("S5_two_uaug", 3)]
    public void PrefixByMultipleOfThree_ShiftsStartsOnly(string id, int shift)
    {
        var baseline = Scan(id, out JsonElement row);
        var shifted = MrnaUtrDesign.FindUpstreamAugs(new string('C', shift) + Rows.Str(row, "utr5"), Rows.Str(row, "cds"));

        Assert.That(shifted, Has.Count.EqualTo(baseline.Count));
        for (int i = 0; i < baseline.Count; i++)
        {
            Assert.That(shifted[i].Start, Is.EqualTo(baseline[i].Start + shift), "INV-4: start shifted by 3k");
            Assert.That(shifted[i].Frame, Is.EqualTo(baseline[i].Frame), "INV-4: frame unchanged");
            Assert.That(shifted[i].Kind, Is.EqualTo(baseline[i].Kind), "INV-4: kind unchanged");
            Assert.That(shifted[i].StopEnd, Is.EqualTo(baseline[i].StopEnd is int e ? e + shift : null), "INV-4: stop end shifted");
        }
    }

    #endregion

    #region Input validation (M17)

    // M17 - empty 5'UTR is valid (no upstream AUG); invalid input throws.
    [Test]
    public void EmptyFivePrimeUtr_IsValid_AndEmpty()
    {
        Assert.That(MrnaUtrDesign.FindUpstreamAugs("", "AUGGCUGAA"), Is.Empty, "TestSpec M17: empty 5'UTR is valid");
    }

    [Test]
    public void InvalidInput_Throws()
    {
        Assert.That(() => MrnaUtrDesign.FindUpstreamAugs(null!, "AUGGCU"), Throws.InstanceOf<ArgumentNullException>(), "null 5'UTR");
        Assert.That(() => MrnaUtrDesign.FindUpstreamAugs("GCC", null!), Throws.InstanceOf<ArgumentNullException>(), "null CDS");
        Assert.That(() => MrnaUtrDesign.FindUpstreamAugs("GCC", ""), Throws.InstanceOf<ArgumentException>(), "empty CDS");
        Assert.That(() => MrnaUtrDesign.FindUpstreamAugs("GCC", "AU"), Throws.InstanceOf<ArgumentException>(), "CDS shorter than 3");
        Assert.That(() => MrnaUtrDesign.FindUpstreamAugs("GCC", "GCCGCC"), Throws.InstanceOf<ArgumentException>(), "E1: CDS must start with AUG");
        Assert.That(() => MrnaUtrDesign.FindUpstreamAugs("GCX", "AUGGCU"), Throws.InstanceOf<ArgumentException>(), "character outside ACGTU in the 5'UTR");
        Assert.That(() => MrnaUtrDesign.FindUpstreamAugs("GCC", "AUGGXU"), Throws.InstanceOf<ArgumentException>(), "character outside ACGTU in the CDS");
    }

    #endregion
}
