// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.Motifs, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
// GENOMIC-MOTIFS-001 (B09 WP112r2c, R15-12r2c, F470) — the library search of FindPatternHits / FindProteinPatternHits / FindTranslatedPatternHits is the engine of embpat.c that the programs use.
// Each case below is a place where the earlier second matcher differed from the program; the expected values are the output of the installed EMBOSS 6.6.0 fuzznuc / fuzztran on the same input
// (recorded by hand: fuzznuc -pattern ... -auto -stdout -rformat excel). Evidence: docs/Evidence/ALIGN-MULTI-001-Evidence.md (F470), docs/Validation/review-2026-09/B09.md.

namespace Seqeron.Genomics.Tests.Unit.Analysis;

using Seqeron.Genomics.Emboss.Motifs;

[TestFixture]
public class PatternHits_EngineRoute_Tests
{
    private static string[] Fmt(IEnumerable<PatternHit> hits) => hits.Select(h => $"{(h.IsReverseStrand ? '-' : '+')}{h.Position}:{h.Length}:{h.Mismatches}").ToArray();

    [Test]
    public void MismatchesNotBelowTheRealPatternLength_AreRefusedAsTheProgramRefusesThem()
    {
        // fuzznuc -pattern [AC]G -pmismatch 2 on ACGTACGT: "embPatCompileII: Mismatches (2) must be less than the real pattern length (2)", rc 1 (the earlier matcher returned hits)
        var ex = Assert.Throws<ArgumentException>(() => EmbossMotifPrograms.FindPatternHits("ACGTACGT", "[AC]G", 2));
        Assert.That(ex!.Message, Does.Contain("embPatCompileII: Mismatches (2) must be less than the real pattern length (2)"));
        Assert.That(ex.ParamName, Is.EqualTo("maxMismatches"));
        Assert.DoesNotThrow(() => EmbossMotifPrograms.FindPatternHits("ACGTACGT", "[AC]G", 1));
    }

    [Test]
    public void SymbolsOfTheSequence_AreIupacCodesWhatEverTheOption()
    {
        // fuzznuc on ARGRYN: R -> starts 1..4; N -> 1..6; on ACNTAAAT ACNT -> 1..4 (the earlier literal reading found nothing)
        foreach (bool option in new[] { false, true })
        {
            Assert.That(Fmt(EmbossMotifPrograms.FindPatternHits("ARGRYN", "R", 0, false, default, option)), Is.EqualTo(new[] { "+0:1:0", "+1:1:0", "+2:1:0", "+3:1:0" }));
            Assert.That(EmbossMotifPrograms.FindPatternHits("ARGRYN", "N", 0, false, default, option), Has.Count.EqualTo(6));
            Assert.That(Fmt(EmbossMotifPrograms.FindPatternHits("ACNTAAAT", "ACNT", 0, false, default, option)), Is.EqualTo(new[] { "+0:4:0" }));
        }
    }

    [Test]
    public void ProgramOrder_OfAnAllOptionalRange_ListsTheEmptyHitOfEveryStart()
    {
        // fuzznuc -pattern A(0,2) on ACGTACGT lists a hit of length 0 at every start (Start = End + 1), as the string overload does
        var hits = EmbossMotifPrograms.FindPatternHits("ACGTACGT", "A(0,2)");
        Assert.That(hits.Count(h => h.Length == 0), Is.EqualTo(8));
        Assert.That(hits.Where(h => h.Length == 1).Select(h => h.Position), Is.EqualTo(new[] { 0, 4 }));
        var dna = EmbossMotifPrograms.FindPatternHits(new Seqeron.Genomics.Core.DnaSequence("ACGTACGT"), FuzznucPattern.Parse("A(0,2)"));
        Assert.That(Fmt(dna), Is.EqualTo(Fmt(hits)));
    }

    [Test]
    public void TranslatedHits_WithMismatches_EqualFuzztran()
    {
        // fuzztran -sequence ATGCGT -pattern <G-D -pmismatch 2 -frame 2: frame 2 translates to C, hit 1..2, start 2 end 7 (the earlier matcher found nothing)
        var a = EmbossMotifPrograms.FindTranslatedPatternHits("ATGCGT", "<G-D", "2", 0, default, 2);
        Assert.That(a.Select(h => (h.Frame, h.ProteinStart, h.ProteinEnd, h.Translation, h.Mismatches)), Is.EqualTo(new[] { (2, 1, 2, "C", 2) }));
        // fuzztran ... -pattern <I-L -pmismatch 2 -frame R: three hits (frames -1 -2 -3), translations TH, A, R
        var b = EmbossMotifPrograms.FindTranslatedPatternHits("ATGCGT", "<I-L", "R", 0, default, 2);
        Assert.That(b.Select(h => h.Translation).OrderBy(x => x, StringComparer.Ordinal), Is.EqualTo(new[] { "A", "R", "TH" }));
    }
}
