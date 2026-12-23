// NEO-PROTEIN-001 — Mutant protein builder: FormatHgvsProtein (pure HGVS p. formatter) (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/NEO-PROTEIN-001-Evidence.md
// TestSpec: tests/TestSpecs/NEO-PROTEIN-001.md
// Source: HGVS Nomenclature, protein recommendations: substitution (p.Trp24Cys, nonsense p.Trp24Ter / p.Trp24*, silent p.Cys188=), extension
//         (p.Ter110GlnextTer17, p.*110Glnext*17, p.Ter327ArgextTer?), delins (p.Arg76_Cys77delinsSerTrp), summary (one-letter forms),
//         predicted consequences in parentheses p.(Trp24Cys), three-letter code (Ter, never Xaa for a stop).
//         https://hgvs-nomenclature.org/stable/recommendations/protein/substitution/  (and /extension/, /delins/, /frameshift/, /summary/)
//         Ensembl VEP TranscriptVariationAllele.pm L1912 (retained stop ref.start."="), L1915-1926 (extTer<k> / extTer?), _stop_loss_extra_AA.
//         https://github.com/Ensembl/ensembl-variation
// Oracle: corpus rows of neo_protein_variants (hgvs_p, hgvs_p1) are the expected strings of the data-driven test.
//
// Argument convention used by these tests (the TestSpec fixes the signature, not the argument semantics; see the U4 report):
//   wt        wild-type protein, one-letter residues, no terminal stop.
//   mutant    mutant protein, one-letter residues, no terminal stop; for a stop-loss whose read-through ends at an in-frame stop the
//             mutant carries that terminal '*' (VEP: first_stop_index known), for an open read-through (no stop) it has none -> extTer?.
//   position  1-based residue number of the first changed residue; for a stop codon change (stop retained / stop lost) it is wt.Length + 1.
// Classification: mutant == wt -> "=" ; equal length -> substitution (one changed residue) or delins (consecutive changed residues);
//   mutant is a proper prefix of wt -> nonsense at position; mutant longer than wt with wt as prefix and position = wt.Length + 1 -> extension.

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class MutantProteinBuilder_FormatHgvsProtein_Tests
{
    // A protein of 'A' residues of the given length with explicit residues at 1-based positions.
    private static string Protein(int length, params (int Pos, char Aa)[] residues)
    {
        var chars = new string('A', length).ToCharArray();
        foreach (var (pos, aa) in residues)
            chars[pos - 1] = aa;
        return new string(chars);
    }

    private static string With(string protein, int pos, char aa) => protein.Remove(pos - 1, 1).Insert(pos - 1, aa.ToString());

    private static IEnumerable<string> FormattableCuratedIds() =>
        NeoProteinOracleData.Curated
            .Where(r => r.ExpectedStatus is MutantProteinStatus.Ok or MutantProteinStatus.Synonymous or MutantProteinStatus.Nonsense
                                          or MutantProteinStatus.StopRetained or MutantProteinStatus.StopLost)
            .Select(r => r.Id);

    #region FormatHgvsProtein(string, string, int, bool, bool)

    // S8 - substitution, three-letter and one-letter (HGVS p.Trp24Cys; BRAF V600E of Evidence D2 #1).
    [TestCase("V", 'E', 600, "p.Val600Glu", "p.V600E")]
    [TestCase("W", 'C', 24, "p.Trp24Cys", "p.W24C")]
    public void FormatHgvsProtein_Substitution_ThreeAndOneLetter(string wtResidue, char mutantResidue, int position, string threeLetter, string oneLetter)
    {
        string wt = Protein(700, (position, wtResidue[0]));
        string mutant = With(wt, position, mutantResidue);

        Assert.That(MutantProteinBuilder.FormatHgvsProtein(wt, mutant, position), Is.EqualTo(threeLetter), "S1 pt 1: substitution, three-letter code by default");
        Assert.That(MutantProteinBuilder.FormatHgvsProtein(wt, mutant, position, oneLetter: true), Is.EqualTo(oneLetter), "S1 summary page: one-letter form");
    }

    // S8 - nonsense is a substitution to Ter / *, never fs: mutant = WT[..p-1] (INV-4).
    [Test]
    public void FormatHgvsProtein_Nonsense_TerSubstitution()
    {
        string wt = Protein(100, (24, 'W'));
        string mutant = wt.Substring(0, 23);

        Assert.That(MutantProteinBuilder.FormatHgvsProtein(wt, mutant, 24), Is.EqualTo("p.Trp24Ter"), "S1 pt 2: LRG_199p1:p.Trp24Ter");
        Assert.That(MutantProteinBuilder.FormatHgvsProtein(wt, mutant, 24, oneLetter: true), Is.EqualTo("p.W24*"), "S1 pt 2: p.W24* (summary page)");
    }

    // S8 - silent change: p.Cys188= (residue, position, "=").
    [Test]
    public void FormatHgvsProtein_Silent_Equals()
    {
        string wt = Protein(300, (188, 'C'));

        Assert.That(MutantProteinBuilder.FormatHgvsProtein(wt, wt, 188), Is.EqualTo("p.Cys188="), "S1 pt 3: NP_003997.1:p.Cys188=");
        Assert.That(MutantProteinBuilder.FormatHgvsProtein(wt, wt, 188, oneLetter: true), Is.EqualTo("p.C188="), "one-letter silent change");
    }

    // S8 / A7 - retained stop codon: p.Ter767= (VEP L1912: ref . start . "="); position = protein length + 1.
    [Test]
    public void FormatHgvsProtein_RetainedStop_TerEquals()
    {
        string wt = Protein(766);

        Assert.That(MutantProteinBuilder.FormatHgvsProtein(wt, wt, 767), Is.EqualTo("p.Ter767="), "A7: VEP names a retained stop p.Ter767=");
        Assert.That(MutantProteinBuilder.FormatHgvsProtein(wt, wt, 767, oneLetter: true), Is.EqualTo("p.*767="), "one-letter retained stop");
    }

    // S8 - two consecutive changed residues are one delins (HGVS example p.Arg76_Cys77delinsSerTrp), not p.[Arg76Ser;Cys77Trp].
    [Test]
    public void FormatHgvsProtein_TwoConsecutiveChanges_Delins()
    {
        string wt = Protein(150, (76, 'R'), (77, 'C'));
        string mutant = With(With(wt, 76, 'S'), 77, 'W');

        Assert.That(MutantProteinBuilder.FormatHgvsProtein(wt, mutant, 76), Is.EqualTo("p.Arg76_Cys77delinsSerTrp"), "S1 pt 9: delins of consecutive residues");
        Assert.That(MutantProteinBuilder.FormatHgvsProtein(wt, mutant, 76, oneLetter: true), Is.EqualTo("p.R76_C77delinsSW"), "one-letter delins");
    }

    // S8 / pitfall 3 - a synonymous neighbour does not enter the name: only residue 13 changed (Gly13Ser), residue 12 is Gly in both.
    [Test]
    public void FormatHgvsProtein_SynonymousNeighbour_IsPlainSubstitution()
    {
        string wt = Protein(188, (12, 'G'), (13, 'G'));
        string mutant = With(wt, 13, 'S');

        Assert.That(MutantProteinBuilder.FormatHgvsProtein(wt, mutant, 13), Is.EqualTo("p.Gly13Ser"), "S1 pt 9 / pitfall 3: p.Gly13Ser, not p.Gly12_Gly13delins...");
    }

    // S8 - stop-loss extension with a known count: p.Ter110GlnextTer17 (HGVS example; 17 residues added), p.*110Glnext*17.
    [Test]
    public void FormatHgvsProtein_StopLossWithKnownTail_ExtTerK()
    {
        string wt = Protein(109);
        string tail = "Q" + new string('L', 16);
        string mutant = wt + tail + "*";

        Assert.That(MutantProteinBuilder.FormatHgvsProtein(wt, mutant, 110), Is.EqualTo("p.Ter110GlnextTer17"), "S1 pt 6: NP_003997.2:p.Ter110GlnextTer17 (k = 17 residues added, A1)");
        Assert.That(MutantProteinBuilder.FormatHgvsProtein(wt, mutant, 110, oneLetter: true), Is.EqualTo("p.*110Qext*17"), "S1 pt 6: p.*110Glnext*17 in one-letter form");
    }

    // S8 - Hb Constant Spring: HBA2 p.Ter143GlnextTer31 (31 residues added, S10, Evidence D2 #13).
    [Test]
    public void FormatHgvsProtein_HbConstantSpring_ExtTer31()
    {
        string wt = NeoProteinOracleData.Transcripts["HBA2"].Protein;
        string mutant = wt + "QAGASVAVPPARWASQRALLPSLHRPFLVFE" + "*";

        Assert.That(MutantProteinBuilder.FormatHgvsProtein(wt, mutant, 143), Is.EqualTo("p.Ter143GlnextTer31"), "Evidence D2 #13 / S10: extended by 31 amino acid residues");
    }

    // S8 - stop-loss whose read-through has no in-frame stop: extTer? (p.Ter327ArgextTer?, p.*327Argext*?).
    [Test]
    public void FormatHgvsProtein_StopLossWithoutNewStop_ExtTerUnknown()
    {
        string wt = Protein(326);
        string mutant = wt + "RLLLLL";

        Assert.That(MutantProteinBuilder.FormatHgvsProtein(wt, mutant, 327), Is.EqualTo("p.Ter327ArgextTer?"), "S1 pt 6: extTer? indicates that no new termination codon is encountered");
        Assert.That(MutantProteinBuilder.FormatHgvsProtein(wt, mutant, 327, oneLetter: true), Is.EqualTo("p.*327Rext*?"), "S1 pt 6: p.*327Argext*? in one-letter form");
    }

    // S8 - predicted consequences are put in parentheses (HGVS demands it for predictions): p.(Trp24Cys).
    [Test]
    public void FormatHgvsProtein_Predicted_WrapsInParentheses()
    {
        string wt = Protein(100, (24, 'W'));
        string substitution = With(wt, 24, 'C');

        Assert.That(MutantProteinBuilder.FormatHgvsProtein(wt, substitution, 24, predicted: true), Is.EqualTo("p.(Trp24Cys)"), "S1 pt 1: p.(Trp24Cys)");
        Assert.That(MutantProteinBuilder.FormatHgvsProtein(wt, substitution, 24, oneLetter: true, predicted: true), Is.EqualTo("p.(W24C)"), "predicted one-letter form");
        Assert.That(MutantProteinBuilder.FormatHgvsProtein(wt, wt.Substring(0, 23), 24, predicted: true), Is.EqualTo("p.(Trp24Ter)"), "predicted nonsense");
        Assert.That(MutantProteinBuilder.FormatHgvsProtein(wt, wt, 24, predicted: true), Is.EqualTo("p.(Trp24=)"), "A3/A4: parenthesised codon-level silent change (no p.(=))");
    }

    // S8 - predicted extension keeps the parentheses around the whole description.
    [Test]
    public void FormatHgvsProtein_PredictedExtension_WrapsWholeDescription()
    {
        string wt = Protein(109);
        string mutant = wt + "Q" + new string('L', 16) + "*";

        Assert.That(MutantProteinBuilder.FormatHgvsProtein(wt, mutant, 110, predicted: true), Is.EqualTo("p.(Ter110GlnextTer17)"), "S1 pt 10: predicted consequence in parentheses");
    }

    // S8 - the default form is the unparenthesised three-letter form (A4); a stop is Ter, never Xaa or X (S1 pt 5).
    [Test]
    public void FormatHgvsProtein_Defaults_UnparenthesisedThreeLetterNeverXaa()
    {
        string wt = Protein(100, (24, 'W'));
        string[] names =
        {
            MutantProteinBuilder.FormatHgvsProtein(wt, wt.Substring(0, 23), 24),
            MutantProteinBuilder.FormatHgvsProtein(wt, wt, 101),
            MutantProteinBuilder.FormatHgvsProtein(wt, wt + "QL*", 101),
        };

        foreach (string name in names)
        {
            Assert.That(name, Does.StartWith("p.").And.Not.StartWith("p.("), $"{name}: A4 default is unparenthesised");
            Assert.That(name, Does.Not.Contain("Xaa").And.Not.Contain("*"), $"{name}: S1 pt 5 - Ter is the three-letter symbol of the stop");
            Assert.That(name, Does.Contain("Ter"), $"{name}: stop written as Ter");
        }
    }

    // S8 / M18 - data-driven: for every curated corpus row the formatter reproduces the oracle's three-letter and one-letter names
    // from the wild-type protein, the oracle mutant protein and the first changed position.
    [TestCaseSource(nameof(FormattableCuratedIds))]
    public void FormatHgvsProtein_CuratedRow_EqualsCorpusNames(string id)
    {
        var row = NeoProteinOracleData.Row(id);
        string wt = NeoProteinOracleData.Transcripts[row.Gene].Protein;
        string mutant = row.MutantProtein!;
        if (row.ExpectedStatus == MutantProteinStatus.StopLost && row.ExtensionLength is not null)
            mutant += "*";

        Assert.That(MutantProteinBuilder.FormatHgvsProtein(wt, mutant, row.ProteinPosition!.Value), Is.EqualTo(row.HgvsP), $"{id}: three-letter name of the oracle row (varcode + spec naming)");
        Assert.That(MutantProteinBuilder.FormatHgvsProtein(wt, mutant, row.ProteinPosition.Value, oneLetter: true), Is.EqualTo(row.HgvsP1), $"{id}: one-letter name of the oracle row");
    }

    // M17 - null arguments throw ArgumentNullException.
    [Test]
    public void FormatHgvsProtein_NullArguments_Throw()
    {
        Assert.Throws<ArgumentNullException>(() => MutantProteinBuilder.FormatHgvsProtein(null!, "MK", 1), "M17: null wild type");
        Assert.Throws<ArgumentNullException>(() => MutantProteinBuilder.FormatHgvsProtein("MK", null!, 1), "M17: null mutant");
    }

    // M17 - positions outside [1, wt.Length + 1] are rejected.
    [TestCase(0)]
    [TestCase(-3)]
    [TestCase(13)]
    public void FormatHgvsProtein_PositionOutOfRange_Throws(int position)
    {
        Assert.Catch<ArgumentException>(() => MutantProteinBuilder.FormatHgvsProtein("MKVLAGWTYHE", "MKVLAGWTYHA", position),
            $"position {position} is outside 1..12 (residues 1..11, stop codon 12)");
    }

    // S11 - determinism.
    [Test]
    public void FormatHgvsProtein_RepeatedCalls_AreEqual()
    {
        string wt = Protein(700, (600, 'V'));
        string mutant = With(wt, 600, 'E');

        string first = MutantProteinBuilder.FormatHgvsProtein(wt, mutant, 600);
        string second = MutantProteinBuilder.FormatHgvsProtein(wt, mutant, 600);

        Assert.That(second, Is.EqualTo(first), "S11: deterministic");
    }

    #endregion
}
