// MCP-ONCO-001 - MCP tool `predict_fusion_protein` (delegates to OncologyAnalyzer.PredictFusionProtein(FusionBreakpoint, (string, string)); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md (inventory row 175)
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S162 / D162 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-FUSION-003 - docs/Evidence/ONCO-FUSION-003-Evidence.md, tests/TestSpecs/ONCO-FUSION-003.md M8, M9, M10, S1
// Source: Murphy C & Elemento O (2016), AGFusion (model.py) - the chimeric CDS is the 5' coding prefix
//   concatenated with the 3' coding suffix, translated and truncated at the first stop
//   (protein[0:find("*")]); https://doi.org/10.1101/222109
// Source: Uhrig S et al. (2021), Genome Research 31(3):448-460 (Arriba) and its output specification -
//   `reading_frame` states whether the 3' gene is fused in-frame or out-of-frame, and `stop-codon` marks a
//   premature stop; https://doi.org/10.1101/gr.257246.119
// Source: NCBI genetic code Table 1 for the codon translations (ATG = M, AAA = K, GAT = D, GGT = G,
//   TAA = stop); https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi
//
// NOTE (U5): the argument-domain assertions use Assert.Catch<ArgumentException>, not Assert.Throws. The
// backing unit raises ArgumentOutOfRangeException - an ArgumentException - wherever a value is out of its
// documented range, and the tool delegates without re-wrapping it (no logic of its own); NUnit's
// Assert.Throws demands the exact type, Assert.Catch accepts the documented type or a derived one.
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class PredictFusionProteinTests
{
    #region predict_fusion_protein

    // S162 - schema: the breakpoint and both coding sequences are required, the 3' start phase is a codon
    // offset of 0, 1 or 2, the number of 5' coding bases is non-negative and may not exceed the supplied 5'
    // coding sequence, the breakpoint sites must be documented enum names, and the sequences must be DNA.
    [Test]
    public void PredictFusionProtein_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.PredictFusionProtein(Breakpoint(6, 0), "ATGAAA", "GATGGT"));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => OncologyTools.PredictFusionProtein(null!, "ATGAAA", "GATGGT"));
            Assert.Throws<ArgumentNullException>(() => OncologyTools.PredictFusionProtein(Breakpoint(6, 0), null!, "GATGGT"));
            Assert.Catch<ArgumentException>(() => OncologyTools.PredictFusionProtein(Breakpoint(6, 3), "ATGAAA", "GATGGT"),
                "ONCO-FUSION-003: a coding-start phase is a codon offset 0, 1 or 2");
            Assert.Catch<ArgumentException>(() => OncologyTools.PredictFusionProtein(Breakpoint(99, 0), "ATGAAA", "GATGGT"),
                "the 5' coding base count may not exceed the supplied 5' coding sequence");
            Assert.Catch<ArgumentException>(() => OncologyTools.PredictFusionProtein(Breakpoint(6, 0), "ATGXAA", "GATGGT"),
                "the coding sequences are DNA");
            Assert.Catch<ArgumentException>(() => OncologyTools.PredictFusionProtein(
                new FusionBreakpointItem("EML4", "ALK", "Promoter", "Cds", 6, 0), "ATGAAA", "GATGGT"),
                "the breakpoint sites must be documented enum names");
        });
    }

    // D162 - ONCO-FUSION-003 M8 (AGFusion model.py; NCBI Table 1): the chimeric CDS ATGAAA|GATGGT translates
    // to MKDG, the 3' partner is read in its native frame ((6 - 0) mod 3 == 0, Arriba reading_frame
    // "in-frame") and there is no premature stop.
    [Test]
    public void PredictFusionProtein_Binding_InvokesSuccessfully()
    {
        var prediction = OncologyTools.PredictFusionProtein(Breakpoint(6, 0), "ATGAAA", "GATGGT");

        Assert.Multiple(() =>
        {
            Assert.That(prediction.Peptide, Is.EqualTo("MKDG"),
                "ONCO-FUSION-003 M8: ATG = M, AAA = K, GAT = D, GGT = G (NCBI Table 1; AGFusion translate)");
            Assert.That(prediction.Effect, Is.EqualTo("InFrame"),
                "ONCO-FUSION-003 M8: (6 - 0) mod 3 == 0 (Arriba reading_frame)");
            Assert.That(prediction.HasPrematureStop, Is.False,
                "ONCO-FUSION-003 M8: no stop codon before the end of the ORF (Arriba stop-codon)");
        });
    }

    // D162 / ONCO-FUSION-003 M9, S1: a stop codon in the 3' partner truncates the peptide at the first stop,
    // as AGFusion's protein[0:find("*")] does, and sets the Arriba stop-codon flag.
    [Test]
    public void PredictFusionProtein_Binding_TruncatesAtTheFirstStop()
    {
        var prediction = OncologyTools.PredictFusionProtein(Breakpoint(6, 0), "ATGAAA", "GATTAAGGT");

        Assert.Multiple(() =>
        {
            Assert.That(prediction.Peptide, Is.EqualTo("MKD"),
                "ONCO-FUSION-003 M9: TAA is a stop codon, so AGFusion truncates there (NCBI Table 1)");
            Assert.That(prediction.HasPrematureStop, Is.True,
                "ONCO-FUSION-003 S1: a stop before the ORF end sets Arriba's stop-codon signal");
        });
    }

    // D162 / ONCO-FUSION-003 M10: a junction off the codon boundary leaves the 3' gene frameshifted relative
    // to its native frame, which is out-of-frame under the Arriba reading_frame model even though the
    // 9-base chimeric CDS still translates cleanly.
    [Test]
    public void PredictFusionProtein_Binding_MidCodonJunctionIsOutOfFrame()
    {
        var prediction = OncologyTools.PredictFusionProtein(Breakpoint(4, 0), "ATGA", "AAGGT");

        Assert.Multiple(() =>
        {
            Assert.That(prediction.ChimericCds, Is.EqualTo("ATGAAAGGT"),
                "ONCO-FUSION-003 M10: 5' prefix [0:4] joined to the 3' suffix (AGFusion concatenation)");
            Assert.That(prediction.Effect, Is.EqualTo("OutOfFrame"),
                "ONCO-FUSION-003 M10: (4 - 0) mod 3 == 1, so the 3' partner is read frameshifted " +
                "(Arriba reading_frame)");
            Assert.That(prediction.Peptide, Is.EqualTo("MKG"),
                "ONCO-FUSION-003 M10: ATG = M, AAA = K, GGT = G (NCBI Table 1)");
        });
    }

    // The ONCO-FUSION-003 EML4-ALK breakpoint, both partners broken inside the coding sequence.
    private static FusionBreakpointItem Breakpoint(int fivePrimeCodingBases, int threePrimeStartPhase) =>
        new("EML4", "ALK", "Cds", "Cds", fivePrimeCodingBases, threePrimeStartPhase);

    #endregion
}
