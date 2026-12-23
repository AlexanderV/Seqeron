using NUnit.Framework;
using Seqeron.Mcp.MolTools.Tools;

namespace Seqeron.Mcp.MolTools.Tests;

// MRNA-LINKER-001 MCP wrappers (research-grade, alpha, not for clinical or diagnostic use).
[TestFixture]
public class MrnaLinkerToolsTests
{
    private static readonly string[] Epitopes = { "KLLEEVLLL", "ALADGVQKV", "SVASTTTGV" };

    [Test]
    public void MrnaLinkerCatalogue_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => MolToolsTools.mrna_linker_catalogue());
        Assert.DoesNotThrow(() => MolToolsTools.mrna_linker_catalogue("rigid"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_linker_catalogue("Bogus"));
    }

    [Test]
    public void MrnaLinkerCatalogue_Binding_ReturnsSourcedEntriesAndPvacvectorList()
    {
        var all = MolToolsTools.mrna_linker_catalogue();
        Assert.That(all.Linkers, Has.Count.EqualTo(21), "Evidence Dataset D: 21 sourced entries");
        Assert.That(all.PvacvectorDefaultSpacers[0], Is.EqualTo("None"));
        Assert.That(all.PvacvectorDefaultSpacers, Has.Count.EqualTo(13));

        var rigid = MolToolsTools.mrna_linker_catalogue("Rigid");
        Assert.That(rigid.Linkers.Select(l => l.Sequence), Is.EqualTo(new[] { "EAAAK" }));
        Assert.That(rigid.Linkers[0].LinkerClass, Is.EqualTo("Rigid"));
        Assert.That(rigid.Linkers[0].Source, Is.Not.Empty);
    }

    [Test]
    public void MrnaLinkerBuild_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_linker_build("", 2));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_linker_build("helical", 2));
        Assert.Throws<ArgumentOutOfRangeException>(() => MolToolsTools.mrna_linker_build("flexible", 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => MolToolsTools.mrna_linker_build("rigid", 1));
    }

    [Test]
    public void MrnaLinkerBuild_Binding_InvokesSuccessfully()
    {
        Assert.That(MolToolsTools.mrna_linker_build("flexible", 2).Sequence, Is.EqualTo("GGGGSGGGGS"), "Chen 2013 (GGGGS)n");
        Assert.That(MolToolsTools.mrna_linker_build("Rigid", 2).Sequence, Is.EqualTo("AEAAAKEAAAKA"), "Arai 2001 A(EAAAK)nA");
    }

    [Test]
    public void MrnaLinkerJoin_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_linker_join(null!, new[] { "HH" }));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_linker_join(Epitopes));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_linker_join(Epitopes, new[] { "HH", "HH" }, "AAY"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_linker_join(Epitopes, new[] { "HH" }));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_linker_join(new[] { "KLX" }, uniform_linker: "AAY"));
    }

    [Test]
    public void MrnaLinkerJoin_Binding_MatchesSchubertFig2()
    {
        var r = MolToolsTools.mrna_linker_join(Epitopes, new[] { "HDH", "HH" });
        Assert.That(r.Sequence, Is.EqualTo("KLLEEVLLLHDHALADGVQKVHHSVASTTTGV"), "Schubert 2016 Fig. 2");
        Assert.That(r.EpitopeSpans.Select(s => (s.Start, s.End)), Is.EqualTo(new[] { (0, 9), (12, 21), (23, 32) }));
        Assert.That(r.LinkerSpans.Select(s => (s.Start, s.End)), Is.EqualTo(new[] { (9, 12), (21, 23) }));

        var none = MolToolsTools.mrna_linker_join(Epitopes, uniform_linker: "None");
        Assert.That(none.Sequence, Is.EqualTo("KLLEEVLLLALADGVQKVSVASTTTGV"));
    }

    [Test]
    public void MrnaLinkerJunctionKmers_Schema_ValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_linker_junction_kmers("KLLEEVLLL", null!, "ALADGVQKV", 9));
        Assert.Throws<ArgumentOutOfRangeException>(() => MolToolsTools.mrna_linker_junction_kmers("KLLEEVLLL", "HDH", "ALADGVQKV", 0));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_linker_junction_kmers("", "HDH", "ALADGVQKV", 9));
    }

    [Test]
    public void MrnaLinkerJunctionKmers_Binding_MatchesOracleK9()
    {
        var r = MolToolsTools.mrna_linker_junction_kmers("KLLEEVLLL", "HDH", "ALADGVQKV", 9);
        Assert.That(r.Kmers, Has.Count.EqualTo(11), "oracle junction_kmer_counts[9]");
        Assert.That(r.Kmers[0].Start, Is.EqualTo(1));
        Assert.That(r.Kmers[0].Peptide, Is.EqualTo("LLEEVLLLH"));
        Assert.That(r.Kmers[10].Peptide, Is.EqualTo("HALADGVQK"));
    }

    // U8 break test: Enum.TryParse accepts "Rigid, DesignedSpacer" (flags-style 1|4 = 5 = Candidate) and numeric strings;
    // only the six documented class names are valid (Evidence Dataset D classes).
    [TestCase("Flexible,Rigid")]
    [TestCase("Rigid, DesignedSpacer")]
    [TestCase("1")]
    [TestCase("5")]
    public void MrnaLinkerCatalogue_CompositeOrNumericClass_Rejected(string cls)
    {
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_linker_catalogue(cls));
    }
}
