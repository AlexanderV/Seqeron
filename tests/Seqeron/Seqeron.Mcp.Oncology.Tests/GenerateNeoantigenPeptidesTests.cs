// MCP-ONCO-001 - MCP tool `generate_neoantigen_peptides` (delegates to OncologyAnalyzer.GenerateNeoantigenPeptides(string, char, int, int, int); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S113 / D113 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-NEO-001 - docs/Evidence/ONCO-NEO-001-Evidence.md, tests/TestSpecs/ONCO-NEO-001.md
// Source: Li et al. (2020), Nat Commun 11:1934 (neoantigen window enumeration), Wells et al. (2020), Cell 183(3):818-834 (mutant / wild-type agretope pairing) and Hundal et al. (2020), pVACtools, Cancer Immunol Res 8(3):409-420; NetMHCpan-4.1 supports peptide lengths 8-14; https://doi.org/10.1038/s41467-020-15679-x
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class GenerateNeoantigenPeptidesTests
{
    #region generate_neoantigen_peptides

    // S113 - schema: the protein is required, the mutated residue is a single amino-acid letter, the
    // position is 1-based within the protein and minLength <= maxLength within the MHC class I range.
    [Test]
    public void GenerateNeoantigenPeptides_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.GenerateNeoantigenPeptides(Protein, "C", 5));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.GenerateNeoantigenPeptides(null!, "C", 5));
            Assert.Throws<ArgumentException>(() => OncologyTools.GenerateNeoantigenPeptides(Protein, "CX", 5),
                "the mutated residue is a single amino acid");
            Assert.Throws<ArgumentException>(() => OncologyTools.GenerateNeoantigenPeptides(Protein, "C", 0),
                "the mutation position is 1-based");
            Assert.Throws<ArgumentException>(() => OncologyTools.GenerateNeoantigenPeptides(Protein, "C", 99),
                "the mutation position must lie within the protein");
            Assert.Throws<ArgumentException>(() => OncologyTools.GenerateNeoantigenPeptides(
                Protein, "C", 5, minLength: 14, maxLength: 8));
        });
    }

    // D113 - ONCO-NEO-001 M2/M3: the wild-type protein MKTAYIAKQRSTVWLNDEFGH (length 21) with the missense Y5C
    // yields 35 peptides over the default NetMHCpan-4.1 range k = 8..14 (5 per length, because position 5 is
    // closer than k-1 to the N terminus), and the first 8-mer is mutant MKTACIAK paired with wild-type MKTAYIAK,
    // differing only at offset 4.
    [Test]
    public void GenerateNeoantigenPeptides_Binding_InvokesSuccessfully()
    {
        var peptides = OncologyTools.GenerateNeoantigenPeptides(Protein, "C", 5).Peptides;

        Assert.That(peptides, Has.Count.EqualTo(35),
            "ONCO-NEO-001 M2: 5 windows per length over k = 8..14 (Li et al. 2020; NetMHCpan-4.1)");
        var first = peptides.First(p => p.Length == 8);
        Assert.Multiple(() =>
        {
            Assert.That(first.MutantPeptide, Is.EqualTo("MKTACIAK"),
                "ONCO-NEO-001 M3: the first 8-mer mutant agretope (Wells et al. 2020)");
            Assert.That(first.WildTypePeptide, Is.EqualTo("MKTAYIAK"),
                "ONCO-NEO-001 M3: the paired wild-type peptide");
            Assert.That(first.MutationOffset, Is.EqualTo(4),
                "ONCO-NEO-001 M3: the mutated residue sits at offset 4 of the first 8-mer");
        });
    }

    // D113 - ONCO-NEO-001 M4: every generated peptide spans the mutated residue, and only that residue differs
    // between the mutant and the wild-type peptide.
    [Test]
    public void GenerateNeoantigenPeptides_Binding_EveryPeptideSpansTheMutation()
    {
        var peptides = OncologyTools.GenerateNeoantigenPeptides(Protein, "C", 5).Peptides;

        Assert.Multiple(() =>
        {
            foreach (var peptide in peptides)
            {
                Assert.That(peptide.StartPosition + peptide.MutationOffset, Is.EqualTo(5),
                    "ONCO-NEO-001 M4: every window spans protein position 5 (Li et al. 2020)");
                Assert.That(peptide.MutantPeptide[peptide.MutationOffset], Is.EqualTo('C'),
                    "ONCO-NEO-001 M4: the mutant residue is C");
                Assert.That(peptide.WildTypePeptide[peptide.MutationOffset], Is.EqualTo('Y'),
                    "ONCO-NEO-001 M4: the wild-type residue is Y");
            }
        });
    }

    // ONCO-NEO-001 Evidence "Test Datasets": the wild-type protein of the M2/M3 dataset.
    private const string Protein = "MKTAYIAKQRSTVWLNDEFGH";

    #endregion
}
