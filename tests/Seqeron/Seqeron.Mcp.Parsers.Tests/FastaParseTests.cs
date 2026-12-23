using NUnit.Framework;
using Seqeron.Mcp.Parsers.Tools;

namespace Seqeron.Mcp.Parsers.Tests;

[TestFixture]
public class FastaParseTests
{
    [Test]
    public void FastaParse_Schema_ValidatesCorrectly()
    {
        var validFasta = ">seq1 test\nATGCATGC\n>seq2\nGGGCCC";
        Assert.DoesNotThrow(() => ParsersTools.FastaParse(validFasta));
        Assert.Throws<ArgumentException>(() => ParsersTools.FastaParse(""));
        Assert.Throws<ArgumentException>(() => ParsersTools.FastaParse(null!));
    }

    [Test]
    public void FastaParse_Binding_InvokesSuccessfully()
    {
        var fasta = ">seq1 Human gene\nATGCATGCATGC\n>seq2 Mouse gene\nGGGCCCAAATTT";
        var result = ParsersTools.FastaParse(fasta);

        Assert.That(result.Count, Is.EqualTo(2));
        Assert.That(result.Entries[0].Id, Is.EqualTo("seq1"));
        Assert.That(result.Entries[0].Description, Is.EqualTo("Human gene"));
        Assert.That(result.Entries[0].Sequence, Is.EqualTo("ATGCATGCATGC"));
        Assert.That(result.Entries[0].Length, Is.EqualTo(12));
        Assert.That(result.Entries[1].Id, Is.EqualTo("seq2"));
    }

    [Test]
    public void FastaParse_HeaderOnlyRecord_ReturnsEmptySequence()
    {
        // Biopython SeqIO "fasta": ">a\n>b\nAC" -> [("a",""), ("b","AC")]
        var result = ParsersTools.FastaParse(">a\n>b\nAC\n");

        Assert.That(result.Entries.Select(e => (e.Id, e.Sequence, e.Length)),
            Is.EqualTo(new[] { ("a", "", 0), ("b", "AC", 2) }));
    }

    [Test]
    public void FastaParse_Options_SchemaValidatesCorrectly()
    {
        Assert.Throws<ArgumentException>(() => ParsersTools.FastaParse(">a\nAC\n", "xml"));
        Assert.Throws<ArgumentException>(() => ParsersTools.FastaParse(">a\nACGU\n"));          // default stays DNA
        Assert.Throws<ArgumentException>(() => ParsersTools.FastaParse(">a\nACGT\n", "rna"));
    }

    [TestCase("rna", "acgu", "ACGU")]
    [TestCase("nucleotide", "acgurn-", "ACGURN-")]
    [TestCase("protein", "mkvl*", "MKVL*")]
    [TestCase("any", "a1?c", "A1?C")]
    public void FastaParse_Options_Alphabet(string alphabet, string input, string expected)
    {
        var entry = ParsersTools.FastaParse($">a\n{input}\n", alphabet).Entries.Single();

        Assert.That((entry.Sequence, entry.Length), Is.EqualTo((expected, expected.Length)));
    }

    [Test]
    public void FastaParse_Options_PreserveCaseAndLegacyTitle()
    {
        Assert.That(ParsersTools.FastaParse(">a\nacGT\n", preserveCase: true).Entries.Single().Sequence, Is.EqualTo("acGT"));

        // fasta36 agetlib: a first ';' line titles the first record; default treats it as a comment.
        Assert.That(ParsersTools.FastaParse(";title one\nACGT\n").Count, Is.Zero);
        var entry = ParsersTools.FastaParse(";title one\nACGT\n", legacySemicolonTitle: true).Entries.Single();
        Assert.That((entry.Id, entry.Description, entry.Sequence), Is.EqualTo(("title", "one", "ACGT")));
    }
}
