// MCP-ONCO-001 - MCP tool `classify_sbs_context` (delegates to OncologyAnalyzer.ClassifySbsContext(char, char, char, char); no logic of its own).
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// TestSpec: tests/TestSpecs/MCP-ONCO-001.md section 4.4 rows S048 / D048 (M17 schema+binding, M18 delegation)
// Backing unit: ONCO-SIG-001 - docs/Evidence/ONCO-SIG-001-Evidence.md, tests/TestSpecs/ONCO-SIG-001.md
// Source: COSMIC SBS96 classification (Sanger) and Bergstrom et al. (2019), SigProfilerMatrixGenerator, BMC Genomics 20:685 - the 96 channels are 5'[pyrimidine reference > alternate]3'; a purine reference is reported on the pyrimidine strand, i.e. both bases complemented and the flanks reverse-complemented; https://cancer.sanger.ac.uk/signatures/sbs/sbs96/
//
// Research-grade, alpha, not for clinical or diagnostic use.
using NUnit.Framework;
using Seqeron.Mcp.Oncology.Tools;

namespace Seqeron.Mcp.Oncology.Tests;

[TestFixture]
public sealed class ClassifySbsContextTests
{
    #region classify_sbs_context

    // S048 - schema: every base is a single A/C/G/T character and the reference may not equal the
    // alternate (a substitution changes the base).
    [Test]
    public void ClassifySbsContext_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => OncologyTools.ClassifySbsContext("A", "C", "A", "A"));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => OncologyTools.ClassifySbsContext("A", "N", "A", "A"),
                "N is not one of the four bases of the SBS96 classification");
            Assert.Throws<ArgumentException>(() => OncologyTools.ClassifySbsContext("A", "C", "C", "A"),
                "reference == alternate is not a substitution");
            Assert.Throws<ArgumentException>(() => OncologyTools.ClassifySbsContext("AC", "C", "A", "A"),
                "each flank is exactly one base");
        });
    }

    // D048 - ONCO-SIG-001 M1/M4: A,C>A,A is already on the pyrimidine strand -> A[C>A]A; T,G>T,A has a
    // purine reference, so it is reported on the pyrimidine strand with reverse-complemented flanks:
    // complement(G)=C, complement(T)=A, 5' becomes complement(3'A)=T and 3' becomes complement(5'T)=A,
    // i.e. T[C>A]A.
    [Test]
    public void ClassifySbsContext_Binding_InvokesSuccessfully()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyTools.ClassifySbsContext("A", "C", "A", "A").Channel, Is.EqualTo("A[C>A]A"),
                "ONCO-SIG-001 M1: COSMIC SBS96 channel of a pyrimidine-reference substitution");
            Assert.That(OncologyTools.ClassifySbsContext("T", "G", "T", "A").Channel, Is.EqualTo("T[C>A]A"),
                "ONCO-SIG-001 M4: a purine reference is reported on the pyrimidine strand (SigProfiler)");
        });
    }

    #endregion
}
