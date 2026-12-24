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
    internal const string Ach2Drome =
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

    // Zero count at -1 replaced by 1/N (von Heijne 1986) keeps site 23 best, 1e-10 (sigcleave) moves it to 29; values from
    // ProteinMotifFinder_PredictSignalPeptide_Tests M14 (tools/review/oracles/B14/signal_peptide_sigcleave_oracle.py).
    [Test]
    public void PredictSignalPeptide_ForwardsOriginalZeroCounts()
    {
        var sigcleave = AnalysisTools.PredictSignalPeptide(Rnas7, searchLength: 40);
        var original = AnalysisTools.PredictSignalPeptide(Rnas7, searchLength: 40, originalZeroCounts: true);
        Assert.Multiple(() =>
        {
            Assert.That(sigcleave.CleavagePosition, Is.EqualTo(29));
            Assert.That(sigcleave.Score, Is.EqualTo(6.0788413665411).Within(1e-9));
            Assert.That(original.CleavagePosition, Is.EqualTo(23));
            Assert.That(original.Score, Is.EqualTo(6.349596225633819).Within(1e-9));
        });
    }

    // sigcleave: 5.635 for residues 1->3, a window cut at the N-terminus, scored only on request; nothing by default.
    [Test]
    public void PredictSignalPeptide_ForwardsTruncatedWindows()
    {
        const string protein = "LLLAADEKRSTNQGHPDEKR";
        var sp = AnalysisTools.PredictSignalPeptide(protein, truncatedWindows: true);
        Assert.Multiple(() =>
        {
            Assert.That(sp.CleavagePosition, Is.EqualTo(4));
            Assert.That(sp.Score, Is.EqualTo(5.635).Within(5.1e-4));
            Assert.That((sp.SignalSequence, sp.WindowSequence, sp.IsLikelySignalPeptide), Is.EqualTo(("LLL", "LLLAA", true)));
            Assert.That(AnalysisTools.PredictSignalPeptide(protein).CleavagePosition, Is.GreaterThanOrEqualTo(14));
        });
    }

    internal const string Rnas7 =
        "MAPARAGFCPLLLLLLLGLWVAEIPVSAKPKGMTSSQWFKIQHMQPSPQACNSAMKNINKHTKRCKDLNTFLHEPFSSVAATCQTPKIACKNGDKNCHQSHGAVSL" +
        "TMCKLTSGKHPNCRYKEKRQNKSYVVACKPPQKKDSQQFHLVPVHLDRVL";

    // OmpA: sigcleave -prokaryote scores 17.007 at mature start 22 (ProteinMotifFinder_PredictSignalPeptide_Tests M15);
    // the default eukaryotic matrix gives another score, so the flag must reach the library.
    [Test]
    public void PredictSignalPeptide_ForwardsProkaryote()
    {
        const string ompA = "MKKTAIAIAVALAGFATVAQAAPKDNTWYTGAKLGWSQYHDTGFINNNGPTHENQLGAGA";

        var prokaryotic = AnalysisTools.PredictSignalPeptide(ompA, prokaryote: true, minWeight: 7.5, searchLength: 40);
        var eukaryotic = AnalysisTools.PredictSignalPeptide(ompA, minWeight: 7.5, searchLength: 40);

        Assert.Multiple(() =>
        {
            Assert.That(prokaryotic.CleavagePosition, Is.EqualTo(22));
            Assert.That(prokaryotic.Score, Is.EqualTo(17.006909194440748).Within(1e-9));
            Assert.That(eukaryotic.Score, Is.Not.EqualTo(prokaryotic.Score).Within(0.5));
        });
    }

    [Test]
    public void PredictSignalPeptide_NaNMinWeight_IsRejected() =>
        Assert.That(() => AnalysisTools.PredictSignalPeptide(Ach2Drome, minWeight: double.NaN),
            Throws.InstanceOf<ArgumentOutOfRangeException>());
}
