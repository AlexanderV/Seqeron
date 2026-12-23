using NUnit.Framework;
using Seqeron.Mcp.MolTools.Tools;

namespace Seqeron.Mcp.MolTools.Tests;

// MRNA-MODNUC-001 MCP wrappers (research-grade, alpha, not for clinical or diagnostic use).
// Expected values: Hudson, Bloomingdale & Znosko 2013 (RNA 19:1474) Table 1 / Table 3 and the unit's oracle rows.
[TestFixture]
public class MrnaModifiedNucleosidesToolsTests
{
    private const string Hairpin = "GCAUACGGAAACGUAUGC";
    private const string HairpinDb = "(((((((....)))))))";

    [Test]
    public void MrnaModifiedSubstitute_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => MolToolsTools.mrna_modified_substitute(Hairpin));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_modified_substitute(""));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_modified_substitute(null!));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_modified_substitute(Hairpin, "bogus"));
        Assert.Throws<ArgumentOutOfRangeException>(() => MolToolsTools.mrna_modified_substitute(Hairpin, "psi", 1.5));
    }

    [Test]
    public void MrnaModifiedSubstitute_Binding_FullAndPartial()
    {
        var full = MolToolsTools.mrna_modified_substitute(Hairpin);
        Assert.That(full.Positions, Is.EqualTo(new[] { 3, 13, 15 }));
        Assert.That(full.ParentBase, Is.EqualTo('U'));
        Assert.That(full.ModifiedText, Is.EqualTo("GCAPACGGAAACGPAPGC"));

        var m5c = MolToolsTools.mrna_modified_substitute(Hairpin, "m5c");
        Assert.That(m5c.Positions, Is.EqualTo(new[] { 1, 5, 11, 17 }));
        Assert.That(m5c.ModifiedText, Is.EqualTo("G?AUA?GGAAA?GUAUG?"));

        var half = MolToolsTools.mrna_modified_substitute("AUAUAUAUAUAUAUAU", "m1psi", 0.5, 7);
        Assert.That(half.Count, Is.EqualTo(4));
        Assert.That(MolToolsTools.mrna_modified_substitute("AUAUAUAUAUAUAUAU", "5mou").ModifiedText, Is.Null);
    }

    [Test]
    public void MrnaModifiedFreeEnergy_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => MolToolsTools.mrna_modified_free_energy(Hairpin, new[] { 3 }, HairpinDb));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_modified_free_energy("", null));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_modified_free_energy(Hairpin, new[] { 0 }, HairpinDb));
        Assert.Throws<ArgumentOutOfRangeException>(() => MolToolsTools.mrna_modified_free_energy(Hairpin, new[] { 99 }, HairpinDb));
        Assert.Throws<NotSupportedException>(() => MolToolsTools.mrna_modified_free_energy(Hairpin, new[] { 3 }, HairpinDb, "m1psi"));
    }

    [Test]
    public void MrnaModifiedFreeEnergy_Binding_MatchesOracleRows()
    {
        // Oracle structure rows (Hudson 2013 Table 3): site 3 -> -2.47; all U (3, 13, 15) -> -1.14.
        var one = MolToolsTools.mrna_modified_free_energy(Hairpin, new[] { 3 }, HairpinDb);
        Assert.That(one.Delta, Is.EqualTo(-2.47).Within(1e-9));
        Assert.That(one.Modified, Is.EqualTo(one.Unmodified + one.Delta).Within(1e-12));
        Assert.That(one.ReplacedStacks, Is.EqualTo(2));

        var all = MolToolsTools.mrna_modified_free_energy(Hairpin, null, HairpinDb);
        Assert.That(all.Delta, Is.EqualTo(-1.14).Within(1e-9));
        Assert.That(MolToolsTools.mrna_modified_free_energy(Hairpin).DotBracket, Is.Not.Empty);
    }

    // U8 - malformed input is refused by the library contract the tool delegates to (no logic of its own in the tool)
    [Test]
    public void MrnaModifiedFreeEnergy_MalformedInput_Throws()
    {
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_modified_free_energy(Hairpin, new[] { 3 }, "((("));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_modified_free_energy(Hairpin, new[] { 3 }, "(((((((....))))))]"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_modified_free_energy(Hairpin, new[] { 3, 3 }, HairpinDb));
        Assert.Throws<ArgumentOutOfRangeException>(() => MolToolsTools.mrna_modified_free_energy(Hairpin, new[] { -1 }, HairpinDb));
    }

    // U8 - lower-case DNA is read as RNA (A6) also on the MFE path (dot_bracket omitted)
    [Test]
    public void MrnaModifiedFreeEnergy_LowerCaseDnaWithoutStructure_SameAsRna()
    {
        var rna = MolToolsTools.mrna_modified_free_energy("GCAUACGGAAACGUAUGC", new[] { 3 });
        var dna = MolToolsTools.mrna_modified_free_energy("gcatacggaaacgtatgc", new[] { 3 });

        Assert.That(dna.DotBracket, Is.EqualTo(rna.DotBracket));
        Assert.That(dna.Delta, Is.EqualTo(rna.Delta).Within(1e-12));
        Assert.That(dna.Unmodified, Is.EqualTo(rna.Unmodified).Within(1e-12));
    }

    [Test]
    public void MrnaModifiedDuplexFreeEnergy_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => MolToolsTools.mrna_modified_duplex_free_energy("CGAUACG", new[] { 3 }));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_modified_duplex_free_energy("", null));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_modified_duplex_free_energy("CGAUACG", new[] { 0 }));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_modified_duplex_free_energy("CGAXACG", null));
    }

    [Test]
    public void MrnaModifiedDuplexFreeEnergy_Binding_MatchesHudsonTable1()
    {
        // Table 1 predicted dG37: CGAPACG -10.12, GCGCAP -9.71; unmodified CGAUACG = -7.65 (hand sum, Xia WC values).
        Assert.That(MolToolsTools.mrna_modified_duplex_free_energy("CGAUACG", new[] { 3 }).DeltaG37, Is.EqualTo(-10.12).Within(0.011));
        Assert.That(MolToolsTools.mrna_modified_duplex_free_energy("GCGCAU", new[] { 5 }).DeltaG37, Is.EqualTo(-9.71).Within(0.011));
        Assert.That(MolToolsTools.mrna_modified_duplex_free_energy("cgatacg").DeltaG37, Is.EqualTo(-7.65).Within(1e-9));
    }
}
