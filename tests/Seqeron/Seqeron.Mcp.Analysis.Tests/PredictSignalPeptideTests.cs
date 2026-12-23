using NUnit.Framework;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// Tests for the <c>predict_signal_peptide</c> MCP tool.
/// Expected values from ProteinMotifFinder's own unit test
/// (ProteinMotifFinder_PredictSignalPeptide_Tests, ACH2_DROME vs EMBOSS sigcleave:
/// cleavage 42, score 13.7390400704164, window "LLVLLLLCETVQANP"), NOT the wrapper output.
/// </summary>
[TestFixture]
public class PredictSignalPeptideTests
{
    private const string Ach2Drome =
        "MAPGCCTTRPRPIALLAHIWRHCKPLCLLLVLLLLCETVQANPDAKRLYDDLLSNYNRLI" +
        "RPVSNNTDTVLVKLGLRLSQLIDLNLKDQILTTNVWLEHEWQDHKFKWDPSEYGGVTELY" +
        "VPSEHIWLPDIVLYNNADGEYVVTTMTKAILHYTGKVVWTPPAIFKSSCEIDVRYFPFDQ" +
        "QTCFMKFGSWTYDGDQIDLKHISQKNDKDNKVEIGIDLREYYPSVEWDILGVPAERHEKY" +
        "YPCCAEPYPDIFFNITLRRKTLFYTVNLIIPCVGISYLSVLVFYLPADSGEKIALCISIL" +
        "LSQTMFFLLISEIIPSTSLALPLLGKYLLFTMLLVGLSVVITIIILNIHYRKPSTHKMRP" +
        "WIRSFFIKRLPKLLLMRVPKDLLRDLAANKINYGLKFSKTKFGQALMDEMQMNSGGSSPD" +
        "SLRRMQGRVGAGGCNGMHVTTATNRFSGLVGALGGGLSTLSGYNGLPSVLSGLDDSLSDV" +
        "AARKKYPFELEKAIHNVMFIQHHMQRQDEFNAEDQDWGFVAMVMDRLFLWLFMIASLVGT" +
        "FVILGEAPSLYDDTKAIDVQLSDVAKQIYNLTEKKN";

    [Test]
    public void PredictSignalPeptide_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnalysisTools.PredictSignalPeptide(Ach2Drome));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictSignalPeptide(""));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PredictSignalPeptide(null!));
    }

    [Test]
    public void PredictSignalPeptide_Binding_InvokesSuccessfully()
    {
        var sp = AnalysisTools.PredictSignalPeptide(Ach2Drome);
        Assert.Multiple(() =>
        {
            Assert.That(sp.Found, Is.True);
            Assert.That(sp.CleavagePosition, Is.EqualTo(42));
            Assert.That(sp.Score, Is.EqualTo(13.7390400704164).Within(1e-3));
            Assert.That(sp.WindowSequence, Is.EqualTo("LLVLLLLCETVQANP"));
            Assert.That(sp.IsLikelySignalPeptide, Is.True);
        });
    }

    // sigcleave: 12.135 at mature start 39 is the best site within the first 40 positions (von Heijne 1986 range).
    [Test]
    public void PredictSignalPeptide_ForwardsThresholdAndSearchLength()
    {
        var sp = AnalysisTools.PredictSignalPeptide(Ach2Drome, minWeight: 13.0, searchLength: 40);
        Assert.Multiple(() =>
        {
            Assert.That(sp.CleavagePosition, Is.EqualTo(39));
            Assert.That(sp.Score, Is.EqualTo(12.135281025149874).Within(1e-9));
            Assert.That(sp.IsLikelySignalPeptide, Is.False);
            Assert.That(() => AnalysisTools.PredictSignalPeptide(Ach2Drome, searchLength: 0),
                Throws.InstanceOf<ArgumentOutOfRangeException>());
        });
    }
}
