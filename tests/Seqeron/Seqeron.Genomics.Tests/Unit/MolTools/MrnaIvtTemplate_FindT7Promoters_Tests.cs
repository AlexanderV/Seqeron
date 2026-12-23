// MRNA-IVT-001 - IVT template design: T7 promoter placement (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/MRNA-IVT-001-Evidence.md
// TestSpec: tests/TestSpecs/MRNA-IVT-001.md
// Oracle:   tools/review/oracles/B32/mrna_ivt_template_oracle.py (RefSeq NC_001604.1, Biopython 1.89, ViennaRNA 2.8.0)
// Source: RefSeq NC_001604.1 phage T7 genome (Dunn & Studier 1983 J Mol Biol 166:477). https://www.ncbi.nlm.nih.gov/nuccore/NC_001604.1
//         Milligan JF et al. (1987) NAR 15:8783. https://doi.org/10.1093/nar/15.21.8783

using System.Text.Json;
using Rows = Seqeron.Genomics.Tests.Unit.MolTools.MrnaIvtTemplate_OracleRows;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

[TestFixture]
public class MrnaIvtTemplate_FindT7Promoters_Tests
{
    #region constants

    // M1 / INV-1 - core and consensus equal the values computed from the 17 RefSeq promoter windows.
    [Test]
    public void Constants_EqualOracleConsensus_AndPlusOneIsG()
    {
        JsonElement meta = Rows.Meta;

        Assert.That(meta.GetProperty("consensus_m17_p6").GetString(), Is.EqualTo(MrnaIvtTemplate.T7PromoterConsensus),
            "RefSeq NC_001604.1: column-wise majority of the 17 annotated promoters, -17..+6");
        Assert.That(meta.GetProperty("core_18mer").GetString(), Is.EqualTo(MrnaIvtTemplate.T7PromoterCore),
            "RefSeq NC_001604.1: -17..+1 core");
        Assert.That(MrnaIvtTemplate.T7PromoterCore, Has.Length.EqualTo(18));
        Assert.That(MrnaIvtTemplate.T7PromoterConsensus[..18], Is.EqualTo(MrnaIvtTemplate.T7PromoterCore));
        Assert.That(MrnaIvtTemplate.T7PromoterPlusOneOffset, Is.EqualTo(17));
        Assert.That(MrnaIvtTemplate.T7PromoterCore[MrnaIvtTemplate.T7PromoterPlusOneOffset], Is.EqualTo('G'),
            "+1 is the first RNA nucleotide and is G in the consensus (RefSeq record)");
    }

    #endregion

    #region FindT7Promoters(string, int)

    // M2 / INV-2 - every oracle template starts with the consensus promoter: +1 at index 17, a G.
    [Test]
    public void FindT7Promoters_OracleTemplates_OneForwardHitAtStartZero()
    {
        foreach (JsonElement t in Rows.Templates)
        {
            string name = t.GetProperty("name").GetString()!;
            string seq = Rows.Seq(t);

            var hits = MrnaIvtTemplate.FindT7Promoters(seq);

            Assert.That(hits, Has.Count.EqualTo(1), $"{name}: exactly one promoter");
            T7PromoterHit h = hits[0];
            Assert.That(h.Start, Is.EqualTo(t.GetProperty("promoter_start0").GetInt32()), name);
            Assert.That(h.TranscriptionStart, Is.EqualTo(t.GetProperty("plus1_index0").GetInt32()),
                $"{name}: TranscriptionStart = Start + 17 (RefSeq: +1 is the first RNA nucleotide)");
            Assert.That(h.IsForwardStrand, Is.True, name);
            Assert.That(h.Mismatches, Is.EqualTo(0), name);
            Assert.That(h.Matched, Is.EqualTo(MrnaIvtTemplate.T7PromoterCore), name);
            Assert.That(seq[h.TranscriptionStart], Is.EqualTo('G'), $"{name}: base at +1");
        }
    }

    // M3 - the 17 RefSeq promoter windows (-17..+6): 7 exact, 12 within 1, 14 within 2 mismatches of the core (oracle script output).
    [TestCase(0, 7)]
    [TestCase(1, 12)]
    [TestCase(2, 14)]
    public void FindT7Promoters_RefSeqWindows_CountsByMismatch(int maxMismatches, int expectedWindows)
    {
        var windows = Rows.OfKind("t7_promoter_refseq").ToList();
        Assert.That(windows, Has.Count.EqualTo(17), "oracle meta n_promoters = 17");

        var matching = windows
            .Where(w => MrnaIvtTemplate.FindT7Promoters(w.GetProperty("window_m17_p6").GetString()!, maxMismatches)
                .Any(h => h.IsForwardStrand && h.Start == 0))
            .Select(w => w.GetProperty("name").GetString())
            .ToList();

        Assert.That(matching, Has.Count.EqualTo(expectedWindows),
            $"RefSeq windows within {maxMismatches} mismatches of TAATACGACTCACTATAG at the annotated position");
        if (maxMismatches == 0)
            Assert.That(matching, Is.EquivalentTo(new[] { "phi1.1B", "phi6.5", "phi9", "phi10", "phi13", "phi17", "phiOR" }));
    }

    // M4 - reverse strand: the reverse complement of a template carries the promoter on the other strand;
    //      the transcript runs towards lower indices; +1 is the complement at index L-18.
    [Test]
    public void FindT7Promoters_ReverseComplementTemplate_FindsReverseStrandHit()
    {
        string seq = Rows.Seq(Rows.Template("T1"));
        string rc = Rows.ReverseComplement(seq);

        var hits = MrnaIvtTemplate.FindT7Promoters(rc);

        Assert.That(hits, Has.Count.EqualTo(1));
        T7PromoterHit h = hits[0];
        Assert.That(h.IsForwardStrand, Is.False, "double-strand symmetry: the promoter reads on the reverse strand");
        Assert.That(h.Mismatches, Is.EqualTo(0));
        Assert.That(h.TranscriptionStart, Is.EqualTo(rc.Length - 1 - MrnaIvtTemplate.T7PromoterPlusOneOffset),
            "forward index of the complement of +1 (original index 17 mirrored)");
        Assert.That(rc[h.TranscriptionStart], Is.EqualTo('C'), "complement of the +1 G");
        Assert.That(h.Start, Is.EqualTo(rc.Length - 18), "first base of the reverse-complement core on the forward strand");
    }

    // S5 - phi1.5 differs from the core by one mismatch (A at -2 instead of T).
    [Test]
    public void FindT7Promoters_Phi15Window_NeedsOneMismatch()
    {
        string w = Rows.Named("t7_promoter_refseq", "phi1.5").GetProperty("window_m17_p6").GetString()!;

        Assert.That(MrnaIvtTemplate.FindT7Promoters(w, 0), Is.Empty, "RefSeq phi1.5 is not an exact core");
        var hits = MrnaIvtTemplate.FindT7Promoters(w, 1);
        Assert.That(hits, Has.Count.EqualTo(1));
        Assert.That(hits[0].Mismatches, Is.EqualTo(1));
        Assert.That(hits[0].Start, Is.EqualTo(0));
    }

    // S4 - template without a promoter.
    [Test]
    public void FindT7Promoters_PromoterLessTemplate_ReturnsEmpty()
    {
        Assert.That(MrnaIvtTemplate.FindT7Promoters(new string('A', 60) + new string('C', 60)), Is.Empty);
    }

    // S8 - case-insensitive.
    [Test]
    public void FindT7Promoters_LowerCase_EqualsUpperCase()
    {
        string seq = Rows.Seq(Rows.Template("T1"));

        Assert.That(MrnaIvtTemplate.FindT7Promoters(seq.ToLowerInvariant()),
            Is.EqualTo(MrnaIvtTemplate.FindT7Promoters(seq)));
    }

    // C2 / INV-7 - deterministic.
    [Test]
    public void FindT7Promoters_RepeatedCall_IsIdentical()
    {
        string seq = Rows.Seq(Rows.Template("T3"));

        var first = MrnaIvtTemplate.FindT7Promoters(seq, 2);
        var second = MrnaIvtTemplate.FindT7Promoters(seq, 2);

        Assert.That(second, Is.EqualTo(first));
    }

    // C3 - 20 kb random template (fixed seed) completes.
    [Test]
    public void FindT7Promoters_LargeRandomTemplate_Completes()
    {
        var rng = new Random(20261223);
        string seq = new string(Enumerable.Range(0, 20000).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

        Assert.DoesNotThrow(() => MrnaIvtTemplate.FindT7Promoters(seq, 2));
    }

    #endregion

    #region FindT7PromoterCores (AG-initiated templates; +1 variable)
    // Sources: RefSeq NC_001604.1 (oracle rows t7_promoter_refseq: +1 is G in 15 and A in 2 of the 17 promoters, phiOL and phi2.5; Kuzmine 2003:
    // "15 begin with guanine"); TriLink CleanCap AG insert (promoter TAATACGACTCACTATA, +1 = A, +2 = G; MRNA-TAIL-CAP-001 Evidence S1);
    // BNT162b2 sequence records OR134577.1 / PP544446.1 (TAATACGACTCACTATA + AG + AATAAACTAGTATTCTTCTGGTCCCCACAGACTCAGAGAGAACCCGCCACC + ATG;
    // MRNA-TAIL-CAP-001 Evidence S12); Imburgio 2000 (polymerase requires a purine at +1).

    private const string Bnt162b2Start = "TAATACGACTCACTATAAGAATAAACTAGTATTCTTCTGGTCCCCACAGACTCAGAGAGAACCCGCCACCATG";
    private const string CleanCapAgStart = "TAATACGACTCACTATAAGGCCACC";

    [Test]
    public void Constants_UpstreamIsTheFirst17OfTheCore()
    {
        Assert.That(MrnaIvtTemplate.T7PromoterCore[..17], Is.EqualTo(MrnaIvtTemplate.T7PromoterUpstream));
        Assert.That(MrnaIvtTemplate.T7PromoterUpstream, Has.Length.EqualTo(MrnaIvtTemplate.T7PromoterPlusOneOffset));
    }

    [TestCase(Bnt162b2Start)]
    [TestCase(CleanCapAgStart)]
    public void FindT7PromoterCores_AgInitiatedTemplate_FoundWithZeroMismatches_PlusOneIsA(string insert)
    {
        string template = "GGATCCGCATGC" + insert;

        var hits = MrnaIvtTemplate.FindT7PromoterCores(template);

        Assert.That(hits, Has.Count.EqualTo(1));
        T7PromoterHit h = hits[0];
        Assert.That(h.Start, Is.EqualTo(12));
        Assert.That(h.TranscriptionStart, Is.EqualTo(12 + 17), "+1 is the base after TAATACGACTCACTATA");
        Assert.That(template[h.TranscriptionStart], Is.EqualTo('A'));
        Assert.That(template.Substring(h.TranscriptionStart, 2), Is.EqualTo("AG"), "+1 +2 = AG (TriLink)");
        Assert.That(h.PlusOneBase, Is.EqualTo('A'));
        Assert.That(h.IsForwardStrand, Is.True);
        Assert.That(h.Mismatches, Is.EqualTo(0));
        Assert.That(h.Matched, Is.EqualTo("TAATACGACTCACTATAA"));
    }

    // The defect: the 18-nt core search needs one mismatch for an AG-initiated template (kept for backward compatibility).
    [Test]
    public void FindT7Promoters_AgInitiatedTemplate_StillNeedsOneMismatch_BackwardCompatible()
    {
        Assert.That(MrnaIvtTemplate.FindT7Promoters(Bnt162b2Start, 0), Is.Empty);
        var hits = MrnaIvtTemplate.FindT7Promoters(Bnt162b2Start, 1);
        Assert.That(hits, Has.Count.EqualTo(1));
        Assert.That(hits[0].Mismatches, Is.EqualTo(1));
        Assert.That(hits[0].PlusOneBase, Is.EqualTo('A'));
    }

    [Test]
    public void FindT7PromoterCores_StandardGgTemplate_FoundWithPlusOneG()
    {
        foreach (JsonElement t in Rows.Templates)
        {
            string seq = Rows.Seq(t);
            var hits = MrnaIvtTemplate.FindT7PromoterCores(seq);
            Assert.That(hits, Is.EqualTo(MrnaIvtTemplate.FindT7Promoters(seq)), t.GetProperty("name").GetString());
            Assert.That(hits.Single().PlusOneBase, Is.EqualTo('G'));
        }
    }

    // Strand symmetry: the reverse complement carries the same promoter on the other strand; +1 is the complement at index p.
    [TestCase(Bnt162b2Start)]
    [TestCase(CleanCapAgStart)]
    public void FindT7PromoterCores_ReverseComplement_FindsReverseStrandHitWithSamePlusOne(string insert)
    {
        string rc = Rows.ReverseComplement("GGATCCGCATGC" + insert);

        var hits = MrnaIvtTemplate.FindT7PromoterCores(rc);

        Assert.That(hits, Has.Count.EqualTo(1));
        T7PromoterHit h = hits[0];
        Assert.That(h.IsForwardStrand, Is.False);
        Assert.That(h.Mismatches, Is.EqualTo(0));
        Assert.That(h.PlusOneBase, Is.EqualTo('A'));
        Assert.That(rc[h.TranscriptionStart], Is.EqualTo('T'), "complement of the +1 A");
        Assert.That(h.TranscriptionStart, Is.EqualTo(rc.Length - 1 - 12 - 17));
        Assert.That(h.Matched, Is.EqualTo("TAATACGACTCACTATAA"));
    }

    // RefSeq: all 17 windows -17..+6; exact upstream part in 7 (the same 7 as the 18-nt core, all +1 = G); +1 is A exactly in phiOL and phi2.5.
    [Test]
    public void FindT7PromoterCores_RefSeqWindows_PlusOneBaseAndCounts()
    {
        var windows = Rows.OfKind("t7_promoter_refseq").ToList();
        int plusOneA = 0;
        foreach (JsonElement w in windows)
        {
            string window = w.GetProperty("window_m17_p6").GetString()!;
            var hit = MrnaIvtTemplate.FindT7PromoterCores(window, 17).Single(h => h.IsForwardStrand && h.Start == 0);
            Assert.That(hit.PlusOneBase, Is.EqualTo(window[17]), w.GetProperty("name").GetString());
            Assert.That(hit.Mismatches, Is.EqualTo(Enumerable.Range(0, 17).Count(i => window[i] != MrnaIvtTemplate.T7PromoterUpstream[i])));
            if (hit.PlusOneBase == 'A') plusOneA++;
        }
        Assert.That(plusOneA, Is.EqualTo(2), "RefSeq: 15 of 17 promoters begin with G (Kuzmine 2003); phiOL and phi2.5 with A");
        Assert.That(windows.Count(w => MrnaIvtTemplate.FindT7PromoterCores(w.GetProperty("window_m17_p6").GetString()!, 0).Any(h => h.IsForwardStrand)), Is.EqualTo(7));
    }

    // A pyrimidine at +1 is not a start (the polymerase needs a purine; Imburgio 2000).
    [TestCase("C")]
    [TestCase("T")]
    public void FindT7PromoterCores_PyrimidineAtPlusOne_NotReported(string plusOne)
    {
        Assert.That(MrnaIvtTemplate.FindT7PromoterCores("TAATACGACTCACTATA" + plusOne + "GGAGA"), Is.Empty);
    }

    [Test]
    public void FindT7PromoterCores_CoreAtTheEndWithoutPlusOne_NotReported()
    {
        Assert.That(MrnaIvtTemplate.FindT7PromoterCores("GGGTAATACGACTCACTATA"), Is.Empty);
    }

    [Test]
    public void FindT7PromoterCores_Contract()
    {
        Assert.Throws<ArgumentNullException>(() => MrnaIvtTemplate.FindT7PromoterCores(null!));
        Assert.Throws<ArgumentException>(() => MrnaIvtTemplate.FindT7PromoterCores(""));
        Assert.Throws<ArgumentException>(() => MrnaIvtTemplate.FindT7PromoterCores("UAAUACGACUCACUAUAAG"));
        Assert.Throws<ArgumentOutOfRangeException>(() => MrnaIvtTemplate.FindT7PromoterCores(Bnt162b2Start, -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => MrnaIvtTemplate.FindT7PromoterCores(Bnt162b2Start, 18));
    }

    #endregion

    #region Input contract (M16)

    // M16 - contract as the neighbouring MolTools classes.
    [Test]
    public void FindT7Promoters_Null_ThrowsArgumentNull() =>
        Assert.Throws<ArgumentNullException>(() => MrnaIvtTemplate.FindT7Promoters(null!));

    [Test]
    public void FindT7Promoters_Empty_ThrowsArgument() =>
        Assert.Throws<ArgumentException>(() => MrnaIvtTemplate.FindT7Promoters(string.Empty));

    [Test]
    public void FindT7Promoters_NonAcgt_ThrowsArgument() =>
        Assert.Throws<ArgumentException>(() => MrnaIvtTemplate.FindT7Promoters("TAATACGACTCACTATAGNGAGA"));

    // S8 - U is RNA, not DNA: rejected.
    [Test]
    public void FindT7Promoters_UracilInDna_ThrowsArgument() =>
        Assert.Throws<ArgumentException>(() => MrnaIvtTemplate.FindT7Promoters("UAAUACGACUCACUAUAGGGAGA"));

    [Test]
    public void FindT7Promoters_NegativeMismatches_ThrowsArgumentOutOfRange() =>
        Assert.Throws<ArgumentOutOfRangeException>(() =>
            MrnaIvtTemplate.FindT7Promoters(MrnaIvtTemplate.T7PromoterConsensus, -1));

    #endregion
}
