using System;
using System.IO;
using Seqeron.Genomics.Analysis;
using Seqeron.Genomics.Metagenomics;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

/// <summary>
/// PROTMOTIF-HMM-001: <see cref="Plan7ProfileHmm.AlignSequence"/>. Every expected value is the row HMMER 3.4 <c>hmmalign</c>
/// (Debian 3.4+dfsg-2, <c>--outformat Pfam</c>) prints for the sequence: match columns (#=GC RF), inserted residues and #=GR PP.
/// Differential run: tools/review/oracles/B14/hmmalign_oracle.py.
/// </summary>
[TestFixture]
[Category("ProteinMotif")]
public class Plan7ProfileHmm_AlignSequence_Tests
{
    private static Plan7ProfileHmm Load(string profile) => Plan7ProfileHmm.Parse(ResourceText(profile));

    private static string ResourceText(string profile)
    {
        var assembly = profile.Contains("Ribosomal", StringComparison.Ordinal)
            ? typeof(MetagenomicsAnalyzer).Assembly
            : typeof(Plan7ProfileHmm).Assembly;
        string name = Array.Find(assembly.GetManifestResourceNames(), r => r.EndsWith(profile + ".hmm", StringComparison.Ordinal))!;
        using var reader = new StreamReader(assembly.GetManifestResourceStream(name)!);
        return reader.ReadToEnd();
    }

    /// <summary>Internal 5-residue insertion, the model C-terminus deleted and unaligned flanks.</summary>
    [Test]
    public void AlignSequence_Pdz_InternalInsertionAndDeletedCTail_MatchesHmmalign()
    {
        var alignment = Load("PF00595_PDZ").AlignSequence(
            "NNYRFWSWFEVSLEKTGRRDLGFSLKGGSDCIDKWIFVSPGFLIEVVPGGIAWAGGLKAHDPILERLVTFEAVQWAPGSKFKYLLHIYYIHGVHPSYDQC");

        Assert.That(alignment, Is.EqualTo(new Plan7ProfileHmm.ProfileAlignment(
            10, 65, 1, 51,
            "MMMMMMMMMMMMMMMMMMMMMMMIIIIIMMMMMMMMMMMMMMMMMMMMMMMMMMMM",
            "EVSLEKTGRRDLGFSLKGGSDCIdkwifVSPGFLIEVVPGGIAWAGGLKAHDPILE",
            "6899*******************999999999999*******************96",
            "EVSLEKTGRRDLGFSLKGGSDCIVSPGFLIEVVPGGIAWAGGLKAHDPILE------------------------------")));
    }

    /// <summary>A truncated copy, a linker and a full copy: one pass through the model, the complete copy (no domain definition).</summary>
    [Test]
    public void AlignSequence_Pdz_TwoCopies_TakesOnePass_MatchesHmmalign()
    {
        var alignment = Load("PF00595_PDZ").AlignSequence(
            "CVPYEKEGSGGLHFQLGTGNRKSDKCIFVSYVLPGGVAFAGGLKAHHPIWMHFFSNCDKGERSKHQPTSMYRMDCKYCKWNLWAFEKSCEEEGRGGSGFSLIGGSDKSDKGPRASEVLPGGAAEAGGLKAGDRILSRNGQDVENVSHFEAVQALKGSKGKVTLTIL");

        Assert.That(alignment, Is.EqualTo(new Plan7ProfileHmm.ProfileAlignment(
            91, 166, 6, 81,
            "MMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMM",
            "EEGRGGSGFSLIGGSDKSDKGPRASEVLPGGAAEAGGLKAGDRILSRNGQDVENVSHFEAVQALKGSKGKVTLTIL",
            "4599**********************************************************************96",
            "-----EEGRGGSGFSLIGGSDKSDKGPRASEVLPGGAAEAGGLKAGDRILSRNGQDVENVSHFEAVQALKGSKGKVTLTIL")));
    }

    /// <summary>Two full copies: hmmalign aligns the first one only.</summary>
    [Test]
    public void AlignSequence_S19_TwoCopies_MatchesHmmalign()
    {
        var alignment = Load("PF00203_Ribosomal_S19").AlignSequence(
            "RSLKKGPFVDECLLKKVRKAKEEKKKKVIKTHSRSSHILPEMVGLTIAVYNGKKFVPVEITEEMVGHKLGEFSPTRKFVKHAEHWNNRSLKKGPFVDEKLLKKVRKAKEEKKKKVIHTHSRSSTDLPEMVGLTIAVYNGKKFVPVEITEENVGKKLGEFSPTRKFVYH");

        Assert.That(alignment, Is.EqualTo(new Plan7ProfileHmm.ProfileAlignment(
            1, 81, 1, 81,
            "MMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMM",
            "RSLKKGPFVDECLLKKVRKAKEEKKKKVIKTHSRSSHILPEMVGLTIAVYNGKKFVPVEITEEMVGHKLGEFSPTRKFVKH",
            "89******************************************************************************9",
            "RSLKKGPFVDECLLKKVRKAKEEKKKKVIKTHSRSSHILPEMVGLTIAVYNGKKFVPVEITEEMVGHKLGEFSPTRKFVKH")));
    }

    /// <summary>Three copies overflow p7_Decoding, so hmmalign (and AlignSequence) use the generic log-space routines.</summary>
    [Test]
    public void AlignSequence_S19_ThreeCopies_GenericFallback_MatchesHmmalign()
    {
        var alignment = Load("PF00203_Ribosomal_S19").AlignSequence(
            "RSLKKKPFVDEKLLKYVRKAKEEKKKKVIKTHSRSSIILPEMVMITIAVYNGKKFVPVEITEEMVGHKLGEFSPTRKFVKHRSLKKGPFVDEKLLKKVRKAKEEKKKKVIKTHSRSSTILPEMVGLTIAVYNGKKFVPVEITEEMVGHKLGEFSPTRKFVKHNANPRSLKKGPFVDEKLLKKQRKAKEEKKKKVIKTHSRSSTILPEMVGLTIAVYNGKKFVPVEITEEMVGHKLGEFSPTREFVKH");

        Assert.That(alignment, Is.EqualTo(new Plan7ProfileHmm.ProfileAlignment(
            82, 162, 1, 81,
            "MMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMM",
            "RSLKKGPFVDEKLLKKVRKAKEEKKKKVIKTHSRSSTILPEMVGLTIAVYNGKKFVPVEITEEMVGHKLGEFSPTRKFVKH",
            "799999999999999999999999999999999999999999999999999999999999999999999999999999998",
            "RSLKKGPFVDEKLLKKVRKAKEEKKKKVIKTHSRSSTILPEMVGLTIAVYNGKKFVPVEITEEMVGHKLGEFSPTRKFVKH")));
    }

    /// <summary>A nonresidue '*' inside the domain stays in the alignment as an inserted residue.</summary>
    [Test]
    public void AlignSequence_S19_StopSymbolInside_MatchesHmmalign()
    {
        var alignment = Load("PF00203_Ribosomal_S19").AlignSequence(
            "MKVRSLKKGPFVDEKLLKKIRKPKEEKIKKVIKTHSRTYTILP*EMVGLTIAVYGGKKFVPVEITEEMHGSKLGEFSFTRKKVKH");

        Assert.That(alignment, Is.EqualTo(new Plan7ProfileHmm.ProfileAlignment(
            4, 85, 1, 81,
            "MMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMIMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMM",
            "RSLKKGPFVDEKLLKKIRKPKEEKIKKVIKTHSRTYTILP*EMVGLTIAVYGGKKFVPVEITEEMHGSKLGEFSFTRKKVKH",
            "89*******************************************************************************9",
            "RSLKKGPFVDEKLLKKIRKPKEEKIKKVIKTHSRTYTILPEMVGLTIAVYGGKKFVPVEITEEMHGSKLGEFSFTRKKVKH")));
    }

    [Test]
    public void AlignSequence_DigitisationIsCaseInsensitive()
    {
        var pdz = Load("PF00595_PDZ");
        const string sequence = "NNYRFWSWFEVSLEKTGRRDLGFSLKGGSDCIDKWIFVSPGFLIEVVPGGIAWAGGLKAHDPILERLVTFEAVQWAPGSKFKYLLHIYYIHGVHPSYDQC";

        Assert.That(pdz.AlignSequence(sequence.ToLowerInvariant()), Is.EqualTo(pdz.AlignSequence(sequence)));
    }

    // hmmalign has no row for these: an empty sequence gets an empty trace; a sequence of stop symbols only has Forward = 0 and aborts p7_Forward.
    [TestCase("")]
    [TestCase("*")]
    [TestCase("******")]
    public void AlignSequence_NoEmittingPath_ReturnsNull(string sequence)
        => Assert.That(Load("PF00595_PDZ").AlignSequence(sequence), Is.Null);

    [Test]
    public void AlignSequence_Null_Throws()
        => Assert.Throws<ArgumentNullException>(() => Load("PF00595_PDZ").AlignSequence(null!));
}
