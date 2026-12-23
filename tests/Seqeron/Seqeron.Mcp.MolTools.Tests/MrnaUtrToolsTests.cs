using NUnit.Framework;
using Seqeron.Mcp.MolTools.Models;
using Seqeron.Mcp.MolTools.Tools;

namespace Seqeron.Mcp.MolTools.Tests;

// MRNA-UTR-001 MCP wrappers (research-grade, alpha, not for clinical or diagnostic use).
// Expected values: oracle rows of tools/review/oracles/B32/mrna_utr_oracle.py (WHO INN 11889, miRBase mature.fa, ViennaRNA 2.8.0).
[TestFixture]
public class MrnaUtrToolsTests
{
    private const string Mir122 = "UGGAGUGUGACAAUGGUGUUUG";

    [Test]
    public void MrnaUtrLibrary_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => MolToolsTools.mrna_utr_library());
        Assert.DoesNotThrow(() => MolToolsTools.mrna_utr_library("bnt162b2_5utr"));
        Assert.DoesNotThrow(() => MolToolsTools.mrna_utr_library(part: "threeprime"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_utr_library("nope"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_utr_library(part: "middle"));
    }

    [Test]
    public void MrnaUtrLibrary_Binding_ReturnsOracleElements()
    {
        Assert.That(MolToolsTools.mrna_utr_library().Elements, Has.Count.EqualTo(10), "5 five-prime + 5 three-prime");
        var u3 = MolToolsTools.mrna_utr_library("BNT162b2_3UTR").Elements.Single();
        Assert.That(u3.Sequence, Has.Length.EqualTo(295), "WHO INN 11889: 3'UTR 295 nt");
        Assert.That(u3.Part, Is.EqualTo("ThreePrime"));
        Assert.That(u3.Segments.Select(s => (s.Start, s.End, s.Identities)), Is.EqualTo(new[] { (6, 142, 134), (142, 281, 139) }), "AES 134/136, mtRNR1 139/139");
        Assert.That(MolToolsTools.mrna_utr_library(part: "FivePrime").Elements, Has.Count.EqualTo(5));
    }

    [Test]
    public void MrnaUtrAnalyzeFivePrime_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => MolToolsTools.mrna_utr_analyze_five_prime("GCCACC", "ATGGCT"));
        Assert.DoesNotThrow(() => MolToolsTools.mrna_utr_analyze_five_prime("", "AUGGCU"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_utr_analyze_five_prime(null!, "AUGGCU"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_utr_analyze_five_prime("GCC", ""));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_utr_analyze_five_prime("GCC", "GCCGCC"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_utr_analyze_five_prime("GCX", "AUGGCU"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_utr_analyze_five_prime("GCC", "AUGGCU", -1));
    }

    [Test]
    public void MrnaUtrAnalyzeFivePrime_Binding_MatchesOracle()
    {
        // Oracle utr5_scan / structure rows: BNT162b2 leader + AUGUUC: A at -3, U at +4, Adequate, 6/6; MFE -9.2 / -17.4 (ViennaRNA 2.8.0).
        var lib = MolToolsTools.mrna_utr_library("BNT162b2_5UTR").Elements.Single();
        var r = MolToolsTools.mrna_utr_analyze_five_prime(lib.Sequence, "ATGTTCGTGTTCCTGGTGCTGCTGCCTCTGGTGTCCAGCCAGTGTGTGAACCTGACCACC");
        Assert.That((r.Kozak.MinusThree, r.Kozak.PlusFour, r.Kozak.Strength), Is.EqualTo(("A", "U", "Adequate")));
        Assert.That((r.Kozak.ConsensusMatches, r.Kozak.NodererMotifMatches), Is.EqualTo((6, 6)));
        Assert.That(r.Kozak.Context, Is.EqualTo("GCCACCAUGUU"));
        Assert.That(r.UpstreamAugs, Is.Empty);
        Assert.That(r.Structure.MfeUtr, Is.EqualTo(-9.2).Within(3.0), "two Turner implementations: 3 kcal/mol (TestSpec M15)");
        Assert.That(r.Structure.Risk, Is.EqualTo("Low"));

        // Oracle synthetic_scan S2: closed in-frame-stop uORF at 2, frame 2, stop ends at 11.
        var s2 = MolToolsTools.mrna_utr_analyze_five_prime("AAAUGGCCUAACC", "AUGGCUGAA");
        Assert.That(s2.UpstreamAugs, Has.Count.EqualTo(1));
        Assert.That((s2.UpstreamAugs[0].Start, s2.UpstreamAugs[0].Frame, s2.UpstreamAugs[0].StopEnd, s2.UpstreamAugs[0].Kind),
            Is.EqualTo((2, 2, (int?)11, "UpstreamOrf")));
        Assert.That(MolToolsTools.mrna_utr_analyze_five_prime(lib.Sequence, "AUGGCUGAA", 5).Structure.CdsHeadLength, Is.EqualTo(5));
    }

    [Test]
    public void MrnaUtrScreenMirnaSites_Schema_ValidatesCorrectly()
    {
        var m = new[] { new MiRnaInput("hsa-miR-122-5p", Mir122) };
        Assert.DoesNotThrow(() => MolToolsTools.mrna_utr_screen_mirna_sites("GCGCGC", m));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_utr_screen_mirna_sites("", m));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_utr_screen_mirna_sites("GCGC", null!));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_utr_screen_mirna_sites("GCGC", Array.Empty<MiRnaInput>()));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_utr_screen_mirna_sites("GCGC", new[] { new MiRnaInput("x", "") }));
    }

    [Test]
    public void MrnaUtrScreenMirnaSites_Binding_FindsDesignedSite()
    {
        // Oracle mirna_design: GCGCGC + rc(miR-122-5p) + CGCGCG has one 8mer (nt 1 = U).
        string utr = "GCGCGC" + MolToolsTools.mrna_utr_design_mirna_sites("hsa-miR-122-5p", Mir122, 1).Sequence + "CGCGCG";
        var r = MolToolsTools.mrna_utr_screen_mirna_sites(utr, new[] { new MiRnaInput("hsa-miR-122-5p", Mir122) });
        Assert.That(r.Screens.Single().MiRnaName, Is.EqualTo("hsa-miR-122-5p"));
        Assert.That(r.Screens.Single().Sites.Count(s => s.Type == "Seed8mer"), Is.EqualTo(1));
    }

    [Test]
    public void MrnaUtrDesignMirnaSites_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => MolToolsTools.mrna_utr_design_mirna_sites("m", Mir122, 2, "AAAA"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_utr_design_mirna_sites("m", "", 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => MolToolsTools.mrna_utr_design_mirna_sites("m", Mir122, 0));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_utr_design_mirna_sites("m", Mir122, 1, "AXA"));
    }

    [Test]
    public void MrnaUtrDesignMirnaSites_Binding_ReverseComplementTimesCopies()
    {
        // rc(UGGAGUGUGACAAUGGUGUUUG) = CAAACACCAUUGUCACACUCCA (hand complement of the miRBase sequence).
        const string rc = "CAAACACCAUUGUCACACUCCA";
        Assert.That(MolToolsTools.mrna_utr_design_mirna_sites("hsa-miR-122-5p", Mir122, 1).Sequence, Is.EqualTo(rc));
        var three = MolToolsTools.mrna_utr_design_mirna_sites("hsa-miR-122-5p", Mir122, 3, "AAAA");
        Assert.That(three.Sequence, Is.EqualTo(rc + "AAAA" + rc + "AAAA" + rc));
        Assert.That(three.Length, Is.EqualTo(3 * 22 + 2 * 4));
    }
}
