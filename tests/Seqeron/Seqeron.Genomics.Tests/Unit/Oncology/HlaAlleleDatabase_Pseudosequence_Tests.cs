// HLA-DB-001 — MHC pseudosequence derivation hook (37 mature A*02:01 positions, alignment-based)
// Evidence: docs/Evidence/HLA-DB-001-Evidence.md (section "Pseudosequence finding", MHCF-1, MHCF-2)
// TestSpec: tests/TestSpecs/HLA-DB-001.md (M47-M51, C4; INV-11; ASSUMPTION A3)
// Source: MHCflurry (openvax/mhcflurry, Apache-2.0) `pseudosequences.py` docstring "the exact 39 mature Class I positions" and
//         `make_allele_sequences.py` (positions are alignment columns, gaps are `X`) — https://github.com/openvax/mhcflurry (MHCF-1, MHCF-2);
//         Nielsen M et al. (2007) PLoS ONE 2(8):e796, the 34-residue NetMHCpan pseudosequence — https://doi.org/10.1371/journal.pone.0000796;
//         the 37 positions = the 34 docstring positions + 91, 102, 199 (PSEUDO, tools/review/oracles/B29/hla_db_oracle.py: 11 141 of 11 594
//         real class I alleles reproduce the bundled 37-aa table exactly).
// Fixtures: SYNTHETIC hla_prot_pseudo.fasta (reference HLA99101: 24-aa synthetic signal peptide + 246 random residues, seed 777; edits
//         HLA99102..HLA99106) — expected results by construction and cross-checked by an independent BLOSUM62 global alignment, open -10 /
//         extend -1, free end gaps, Biopython 1.89 (TestSpec Appendix A, "Pseudosequence fixture").
// Research-grade, alpha, not for clinical or diagnostic use.

using static Seqeron.Genomics.Tests.Unit.Oncology.HlaAlleleDatabaseTestData;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class HlaAlleleDatabase_Pseudosequence_Tests
{
    private static Dictionary<string, string> PseudoProteins() =>
        FixtureFasta(PseudoFastaFile).ToDictionary(r => r.AlleleId, r => r.Sequence);

    #region PseudosequencePositions37

    // M47 - exactly the 37 mature positions, ascending; minus 91, 102, 199 they are the 34 positions of the MHCflurry docstring.
    [Test]
    public void PseudosequencePositions37_AreTheDocumentedPositions()
    {
        // MHCF-1 docstring: the 39 positions; the 34-aa NetMHCpan set omits 16, 19, 21, 47 and 91.
        int[] docstring39 =
        [
            7, 9, 16, 19, 21, 24, 45, 47, 59, 62, 63, 66, 67, 69, 70, 73, 74, 76, 77, 80, 81, 84,
            91, 95, 97, 99, 114, 116, 118, 143, 147, 150, 152, 156, 158, 159, 163, 167, 171,
        ];
        int[] docstring34 = docstring39.Where(p => p is not (16 or 19 or 21 or 47 or 91)).ToArray();

        IReadOnlyList<int> positions = HlaAlleleDatabase.PseudosequencePositions37;

        Assert.Multiple(() =>
        {
            Assert.That(positions, Is.EqualTo(Positions37), "the 37 numbers of Evidence key point 10 (PSEUDO)");
            Assert.That(positions, Is.Ordered.Ascending, "positions ascend (PSEUDO)");
            Assert.That(docstring39, Has.Length.EqualTo(39), "precondition: the docstring lists 39 positions (MHCF-1)");
            Assert.That(docstring34, Has.Length.EqualTo(34), "39 minus 16, 19, 21, 47, 91 = 34 (MHCF-1, NIE-1)");
            Assert.That(positions.Where(p => p is not (91 or 102 or 199)).ToArray(), Is.EqualTo(docstring34),
                "37 minus the disambiguation positions 91, 102, 199 = the 34 docstring positions (PSEUDO, MHCF-1)");
        });
    }

    #endregion

    #region DerivePseudosequence(protein, referenceProtein, referenceSignalLength, positions)

    // M48 - the reference maps to itself (INV-11) and point substitutions at positions change exactly those residues; the substitution at mature 30 is not a position.
    [Test]
    public void DerivePseudosequence_ReferenceItself_Is37ResiduesWithoutX()
    {
        Dictionary<string, string> proteins = PseudoProteins();
        string reference = proteins["HLA99101"];

        string result = HlaAlleleDatabase.DerivePseudosequence(reference, reference);

        Assert.Multiple(() =>
        {
            Assert.That(reference, Has.Length.EqualTo(270), "precondition: 24-aa signal + 246 residues (Appendix A)");
            Assert.That(result, Is.EqualTo(ReferencePseudosequence), "residues at mature positions 7, 9, 24, ... 199 (Appendix A)");
            Assert.That(result, Has.Length.EqualTo(37), "INV-11: one character per position");
            Assert.That(result, Does.Not.Contain("X"), "INV-11: the reference has no gap");
        });
    }

    [Test]
    public void DerivePseudosequence_PointSubstitutions_ChangeOnlyThePositionResidues()
    {
        Dictionary<string, string> proteins = PseudoProteins();

        string result = HlaAlleleDatabase.DerivePseudosequence(proteins["HLA99102"], proteins["HLA99101"]);

        Assert.That(result, Is.EqualTo("WCLWDVMEGVWSWKASPPNCCLWFDKVHGSQKDTDYW"),
            "substitutions at mature 7, 45, 102, 171, 199 (to W, W, W, Y, W) appear; the one at mature 30 is not a position (Appendix A, Biopython BLOSUM62 cross-check)");
    }

    // M49 - indels shift the mapping: a deletion before and an insertion before later positions leave the result unchanged (positions are followed).
    [TestCase("HLA99103", TestName = "DerivePseudosequence_DeletionOfResidue36_PositionsFollowed")]
    [TestCase("HLA99106", TestName = "DerivePseudosequence_InsertionAfterMature100_PositionsFollowed")]
    public void DerivePseudosequence_Indels_ResultEqualsReference(string alleleId)
    {
        Dictionary<string, string> proteins = PseudoProteins();

        string result = HlaAlleleDatabase.DerivePseudosequence(proteins[alleleId], proteins["HLA99101"]);

        Assert.That(result, Is.EqualTo(ReferencePseudosequence),
            $"{alleleId}: positions are alignment columns, not string indexes (PSEUDO, MHCF-2); Appendix A: result identical to the reference");
    }

    // M50 - the deleted residue of a position and an uncovered tail both give `X`.
    [Test]
    public void DerivePseudosequence_DeletedPositionResidue_IsX()
    {
        Dictionary<string, string> proteins = PseudoProteins();

        string result = HlaAlleleDatabase.DerivePseudosequence(proteins["HLA99104"], proteins["HLA99101"]);

        Assert.That(result, Is.EqualTo("MCLEXVMEGVWSWKASPPNCCLQFDKVHGSQKDTDWT"),
            "residue of position 59 deleted -> the 5th character is X (Appendix A, PSEUDO: gaps are X as in the MHCflurry table)");
    }

    [Test]
    public void DerivePseudosequence_TruncatedProtein_UncoveredPositionsAreX()
    {
        Dictionary<string, string> proteins = PseudoProteins();

        string result = HlaAlleleDatabase.DerivePseudosequence(proteins["HLA99105"], proteins["HLA99101"]);

        Assert.Multiple(() =>
        {
            Assert.That(proteins["HLA99105"], Has.Length.EqualTo(174), "precondition: ends at mature 150 (24 + 150)");
            Assert.That(result, Is.EqualTo("MCLEDVMEGVWSWKASPPNCCLQFDKVHGXXXXXXXX"),
                "29 residues up to position 150, then the 8 positions 152..199 are X (Appendix A)");
        });
    }

    // INV-11 - the output length is always the number of positions, over every fixture protein.
    [Test]
    public void DerivePseudosequence_AllFixtureProteins_LengthEqualsPositionCount()
    {
        Dictionary<string, string> proteins = PseudoProteins();

        Assert.Multiple(() =>
        {
            foreach (KeyValuePair<string, string> p in proteins)
                Assert.That(HlaAlleleDatabase.DerivePseudosequence(p.Value, proteins["HLA99101"]), Has.Length.EqualTo(37), $"{p.Key}: INV-11");
        });
    }

    // M51 - a custom positions list: [7, 9] on the reference is the first two residues of the reference result.
    [Test]
    public void DerivePseudosequence_CustomPositions_LengthIsNumberOfPositions()
    {
        Dictionary<string, string> proteins = PseudoProteins();

        string result = HlaAlleleDatabase.DerivePseudosequence(proteins["HLA99101"], proteins["HLA99101"], positions: [7, 9]);

        Assert.That(result, Is.EqualTo("MC"), "positions 7 and 9 of the reference are M and C (Appendix A); length = number of positions (INV-11)");
    }

    // M51 - argument contract: null / empty protein, a reference too short for position 199 + signal peptide.
    [Test]
    public void DerivePseudosequence_BadArguments_Throw()
    {
        Dictionary<string, string> proteins = PseudoProteins();
        string reference = proteins["HLA99101"];
        string tooShortReference = reference.Substring(0, 200);

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => HlaAlleleDatabase.DerivePseudosequence(null!, reference), "null protein");
            Assert.Throws<ArgumentNullException>(() => HlaAlleleDatabase.DerivePseudosequence(reference, null!), "null reference");
            Assert.Throws<ArgumentException>(() => HlaAlleleDatabase.DerivePseudosequence(string.Empty, reference), "empty protein");
            Assert.Throws<ArgumentException>(() => HlaAlleleDatabase.DerivePseudosequence(reference, tooShortReference),
                "the reference must reach mature position 199 (24 + 199 = 223 residues); this one has 200 (ASSUMPTION A3)");
        });
    }

    // C4 - a short non-A-like protein (prefix of the reference to mature 100, one substitution at position 45): same contract, X for uncovered positions.
    [Test]
    public void DerivePseudosequence_ShortDivergentProtein_SameContract()
    {
        Dictionary<string, string> proteins = PseudoProteins();
        string reference = proteins["HLA99101"];
        char[] query = reference.Substring(0, 24 + 100).ToCharArray();
        query[24 + 45 - 1] = 'W';

        string result = HlaAlleleDatabase.DerivePseudosequence(new string(query), reference);

        Assert.That(result, Is.EqualTo("MCLWDVMEGVWSWKASPPNCCL" + new string('X', 15)),
            "the 22 positions up to 99 are covered (position 45 -> W), the 15 positions 102..199 are uncovered -> X (Evidence C2, Appendix A)");
    }

    #endregion
}
