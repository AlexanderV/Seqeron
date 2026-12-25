using NUnit.Framework;
using Seqeron.Mcp.Metagenomics.Tools;

namespace Seqeron.Mcp.Metagenomics.Tests;

// Wraps MetagenomicsAnalyzer.EstimateBinQualityFromMarkerCounts / AssessBinFromGenes. Proteins: UniProt
// P0A7W7 (uS8, PF00410) and P09372 (GrpE, PF01025), as in MetagenomicsAnalyzer_MarkerGeneQuality_Tests.
[TestFixture]
public class EstimateBinQualityTests
{
    private const string EcoliRpsH_uS8 =
        "MSMQDPIADMLTRIRNGQAANKAAVTMPSSKLKVAIANVLKEEGFIEDFKVEGDTKPELE" +
        "LTLKYFQGKAVVESIQRVSRPGLRIYKRKDELPKVMAGLGIAVVSTSKGVMTDRAARQAG" +
        "LGGEIICYVA";

    private const string EcoliGrpE =
        "MSSKEQKTPEGQAPEEIIMDQHEEIEAVEPEASAEQVDPRDEKVANLEAQLAEAQTRERD" +
        "GILRVKAEMENLRRRTELDIEKAHKFALEKFINELLPVIDSLDRALEVADKANPDMSAMV" +
        "EGIELTLKSMLDVVRKFGVEVIAETNVPLDPNVHQAIAMVESDDVAPGNVLGIMQKGYTL" +
        "NGRTIRAAMVTVAKAKA";

    [Test]
    public void EstimateBinQuality_Schema_ValidatesCorrectly()
    {
        var counts = new MarkerCountItem[] { new("PF00380", 1) };
        var genes = new ProteinInput[] { new("c_1", EcoliGrpE) };
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.EstimateBinQuality());
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.EstimateBinQuality(genes, counts));
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.EstimateBinQuality(markerCounts: counts, markerSet: "x"));
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.EstimateBinQuality(genes, individualMarkers: true));
        Assert.Throws<FormatException>(() => MetagenomicsTools.EstimateBinQuality(genes, hmmProfiles: new[] { "not a profile" }));
    }

    [Test]
    public void EstimateBinQuality_Binding_MarkerCounts()
    {
        var r = MetagenomicsTools.EstimateBinQuality(markerCounts: new MarkerCountItem[] { new("PF00380", 1), new("PF00410", 2) });

        Assert.Multiple(() =>
        {
            // 6 singleton sets, 2 present, one extra copy.
            Assert.That(r.Completeness, Is.EqualTo(100.0 * 2 / 6).Within(1e-10));
            Assert.That(r.Contamination, Is.EqualTo(100.0 / 6).Within(1e-10));
            Assert.That(r.StrainHeterogeneity, Is.Null);
            Assert.That(r.MarkerSetCount, Is.EqualTo(6));
        });
    }

    [Test]
    public void EstimateBinQuality_Binding_Genes()
    {
        var r = MetagenomicsTools.EstimateBinQuality(new ProteinInput[]
        {
            new("c_1", EcoliRpsH_uS8), new("c_5", EcoliRpsH_uS8), new("c_9", EcoliGrpE)
        });

        Assert.Multiple(() =>
        {
            Assert.That(r.Completeness, Is.EqualTo(100.0 * 2 / 6).Within(1e-10));
            Assert.That(r.Contamination, Is.EqualTo(100.0 / 6).Within(1e-10));
            Assert.That(r.StrainHeterogeneity, Is.EqualTo(100.0), "two identical copies of one marker");
            Assert.That(r.Markers.Single(m => m.MarkerId == "PF00410").GeneIds, Is.EqualTo(new[] { "c_1", "c_5" }));
        });
    }

    [Test]
    public void EstimateBinQuality_CheckMLineageFile_UsesTheSelectedSet()
    {
        const string file = "# [Lineage Marker File]\n"
            + "b1\t2\tUID1\tk__Bacteria (1)\t10\t[{'A', 'B'}, {'C'}]\tUID2\troot\t20\t[{'A'}, set(), {'TIGR00398'}]\n";
        const string selected = "UID1\tUID2\n";
        var counts = new[] { new MarkerCountItem("A", 2), new MarkerCountItem("C", 1) };

        // UID2 is selected for UID1: one set {A}; the empty and the excluded sets are dropped.
        var result = MetagenomicsTools.EstimateBinQuality(
            markerCounts: counts, checkmMarkerFile: file, checkmBinId: "b1", checkmSelectedMarkerSets: selected);

        Assert.Multiple(() =>
        {
            Assert.That(result.Completeness, Is.EqualTo(100.0));
            Assert.That(result.Contamination, Is.EqualTo(100.0));
            Assert.Throws<ArgumentException>(() => MetagenomicsTools.EstimateBinQuality(
                markerCounts: counts, checkmMarkerFile: file, checkmBinId: "b1"));
            Assert.Throws<ArgumentException>(() => MetagenomicsTools.EstimateBinQuality(
                markerCounts: counts, checkmMarkerFile: file, checkmBinId: "b2", checkmSelectedMarkerSets: selected));
            Assert.Throws<ArgumentException>(() => MetagenomicsTools.EstimateBinQuality(
                markerCounts: counts, checkmBinId: "b1"));
        });
    }
}
