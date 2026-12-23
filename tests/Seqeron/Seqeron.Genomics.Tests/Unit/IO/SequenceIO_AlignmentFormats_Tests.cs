using NUnit.Framework;
using Seqeron.Genomics.IO;

namespace Seqeron.Genomics.Tests;

/// <summary>
/// SequenceIO Clustal / PHYLIP (B20 F67-F69). Expected values: Biopython 1.89 <c>Bio.AlignIO</c>
/// ("clustal", "phylip", "phylip-sequential", "phylip-relaxed") and the PHYLIP sequence / main documentation.
/// </summary>
[TestFixture]
public class SequenceIO_AlignmentFormats_Tests
{
    private static (string Name, string Sequence)[] Clustal(string text) =>
        SequenceIO.ParseClustal(new StringReader(text)).ToArray();

    private static (string Name, string Sequence)[] Phylip(
        string text, SequenceIO.PhylipFormat format = SequenceIO.PhylipFormat.Interleaved) =>
        SequenceIO.ParsePhylip(new StringReader(text), format).ToArray();

    private static string Lf(string text) => text.Replace("\r\n", "\n");

    #region Clustal

    [Test]
    public void ParseClustal_DotsStarsAndColonsInNamesAndResidues_AreKept()
    {
        const string text = "CLUSTAL 2.1 multiple sequence alignment\n\n" +
                            "NM_000.3   MK*.V-:A 7\nb          MKLLV--A\n           ** .    \n\n" +
                            "NM_000.3   .**\nb          A-C\n           .  \n";

        Assert.That(Clustal(text), Is.EqualTo(new[] { ("NM_000.3", "MK*.V-:A.**"), ("b", "MKLLV--AA-C") }));
    }

    [TestCase("a ACGT\n")]                                            // no header
    [TestCase("CLUSTAL\n\na ACGT\nb ACG\n")]                          // unequal rows
    [TestCase("CLUSTAL\n\na ACGT\nb ACGT\n\nb ACGT\na ACGT\n")]       // order
    [TestCase("CLUSTAL\n\na ACGT\nb ACGT\n\na ACGT\n")]               // incomplete block
    [TestCase("CLUSTAL\n\na ACGT 3\n")]                               // wrong residue count
    [TestCase("CLUSTAL\n\na ACGT 4 x\n")]
    public void ParseClustal_Malformed_Throws(string text) =>
        Assert.Throws<FormatException>(() => Clustal(text));

    [Test]
    public void ParseClustal_ConcatenatedAlignments_AreReturnedInOrder()
    {
        const string text = "CLUSTAL W\n\na ACGT\nb ACGA\n\nCLUSTAL O(1.2.4)\n\nc GG\n";

        Assert.That(Clustal(text), Is.EqualTo(new[] { ("a", "ACGT"), ("b", "ACGA"), ("c", "GG") }));
        Assert.That(Clustal(""), Is.Empty);
    }

    #endregion

    #region PHYLIP parsing

    // The two examples of the PHYLIP sequence documentation (5 sequences, 42 sites).
    private const string DocInterleaved =
        "  5    42\nTurkey    AAGCTNGGGC ATTTCAGGGT\nSalmo gairAAGCCTTGGC AGTGCAGGGT\nH. SapiensACCGGTTGGC CGTTCAGGGT\n" +
        "Chimp     AAACCCTTGC CGTTACGCTT\nGorilla   AAACCCTTGC CGGTACGCTT\n\nGAGCCCGGGC AATACAGGGT AT\n" +
        "GAGCCGTGGC CGGGCACGGT AT\nACAGGTTGGC CGTTCAGGGT AA\nAAACCGAGGC CGGGACACTC AT\nAAACCATTGC CGGTACGCTT AA\n";

    private const string DocSequential =
        "  5    42\nTurkey    AAGCTNGGGC ATTTCAGGGT\nGAGCCCGGGC AATACAGGGT AT\nSalmo gairAAGCCTTGGC AGTGCAGGGT\n" +
        "GAGCCGTGGC CGGGCACGGT AT\nH. SapiensACCGGTTGGC CGTTCAGGGT\nACAGGTTGGC CGTTCAGGGT AA\n" +
        "Chimp     AAACCCTTGC CGTTACGCTT\nAAACCGAGGC CGGGACACTC AT\nGorilla   AAACCCTTGC CGGTACGCTT\n" +
        "AAACCATTGC CGGTACGCTT AA\n";

    private static readonly (string, string)[] DocRecords =
    {
        ("Turkey", "AAGCTNGGGCATTTCAGGGTGAGCCCGGGCAATACAGGGTAT"),
        ("Salmo gair", "AAGCCTTGGCAGTGCAGGGTGAGCCGTGGCCGGGCACGGTAT"),
        ("H. Sapiens", "ACCGGTTGGCCGTTCAGGGTACAGGTTGGCCGTTCAGGGTAA"),
        ("Chimp", "AAACCCTTGCCGTTACGCTTAAACCGAGGCCGGGACACTCAT"),
        ("Gorilla", "AAACCCTTGCCGGTACGCTTAAACCATTGCCGGTACGCTTAA")
    };

    [Test]
    public void ParsePhylip_DocumentationExamples_InterleavedAndSequential()
    {
        Assert.That(Phylip(DocInterleaved), Is.EqualTo(DocRecords));
        Assert.That(Phylip(DocInterleaved.Replace("\n\n", "\n")), Is.EqualTo(DocRecords), "block separator is optional");
        Assert.That(Phylip(DocSequential, SequenceIO.PhylipFormat.Sequential), Is.EqualTo(DocRecords));
        Assert.Throws<FormatException>(() => Phylip(DocSequential), "not silently misread as interleaved");
    }

    [Test]
    public void ParsePhylip_DigitsBlanksTabAndNameOnlyLine_FollowDocumentation()
    {
        Assert.That(Phylip("1 6\nab\t10 ACG TGA\n"), Is.EqualTo(new[] { ("ab", "ACGTGA") }));
        // A name alone on its line, then the data (sequential example of the main documentation; letters
        // here because digits are ignored in molecular sequences).
        Assert.That(Phylip("1 10\nArchaeopt \n\nAACCGGTTAC\n", SequenceIO.PhylipFormat.Sequential),
            Is.EqualTo(new[] { ("Archaeopt", "AACCGGTTAC") }));
    }

    [Test]
    public void ParsePhylip_Relaxed_SplitsAtFirstWhitespace()
    {
        const string text = " 2 8\na_very_long_sequence_name ACGT\nb   AC-T\n\nACGT\nGGGG\n";

        Assert.That(Phylip(text, SequenceIO.PhylipFormat.Relaxed),
            Is.EqualTo(new[] { ("a_very_long_sequence_name", "ACGTACGT"), ("b", "AC-TGGGG") }));
    }

    [TestCase("two 4\na         ACGT\n")]
    [TestCase("1\na         ACGT\n")]
    [TestCase("0 4\n")]
    [TestCase("2 4\na         ACGT\n")]                     // ntax
    [TestCase("1 5\na         ACGT\n")]                     // nchar short
    [TestCase("1 3\na         ACGT\n")]                     // nchar long
    [TestCase("1 4\nSeq1 ACGT\n")]                          // strict names are ten characters
    [TestCase("1 4\na         AC.T\n")]                     // '.' no longer allowed (PHYLIP, Biopython)
    [TestCase("2 8\na         ACGT\nb         ACGT\nACGT\n")] // truncated block
    [TestCase("1 4\na         ACGT\njunk\n")]
    public void ParsePhylip_Malformed_Throws(string text) =>
        Assert.Throws<FormatException>(() => Phylip(text));

    #endregion

    #region PHYLIP writing

    private static readonly (string, string)[] TwoRecords =
    {
        ("NM_000.3", string.Concat(Enumerable.Repeat("ACGTACGTAC", 5)) + "GGGGG"),
        ("sp|P1:2(x)", new string('T', 50) + "CC-CC")
    };

    [Test]
    public void ToPhylip_Interleaved_EqualsBiopython()
    {
        const string expected =
            " 2 55\nNM_000.3   ACGTACGTAC ACGTACGTAC ACGTACGTAC ACGTACGTAC ACGTACGTAC\n" +
            "sp|P1|2x   TTTTTTTTTT TTTTTTTTTT TTTTTTTTTT TTTTTTTTTT TTTTTTTTTT\n\n" +
            "           GGGGG\n           CC-CC\n";

        Assert.That(Lf(SequenceIO.ToPhylip(TwoRecords, interleaved: true)), Is.EqualTo(expected));
        // A multiple of ten ends with Biopython's empty chunk.
        Assert.That(Lf(SequenceIO.ToPhylip(new[] { ("s", "ACGTACGTACGTACGTACGT") }, SequenceIO.PhylipFormat.Interleaved)),
            Is.EqualTo(" 1 20\ns          ACGTACGTAC GTACGTACGT \n"));
    }

    [Test]
    public void ToPhylip_Relaxed_EqualsBiopython_AndRoundTrips()
    {
        var text = SequenceIO.ToPhylip(TwoRecords, SequenceIO.PhylipFormat.Relaxed);

        Assert.That(Lf(text), Is.EqualTo(
            " 2 55\nNM_000.3    ACGTACGTAC ACGTACGTAC ACGTACGTAC ACGTACGTAC ACGTACGTAC\n" +
            "sp|P1|2x    TTTTTTTTTT TTTTTTTTTT TTTTTTTTTT TTTTTTTTTT TTTTTTTTTT\n\n" +
            "            GGGGG\n            CC-CC\n"));
        Assert.That(Phylip(text, SequenceIO.PhylipFormat.Relaxed).Select(r => r.Sequence),
            Is.EqualTo(TwoRecords.Select(r => r.Item2)));
    }

    [Test]
    public void ToPhylip_InvalidAlignment_Throws()
    {
        // Biopython: "Sequences must all be the same length".
        Assert.Throws<ArgumentException>(() => SequenceIO.ToPhylip(new[] { ("a", "ACGT"), ("b", "ACG") }));
        Assert.Throws<ArgumentException>(() => SequenceIO.ToPhylip(new[] { ("a", "ACGTA"), ("b", "ACGT") }, true));
        // Biopython: "Repeated name 'abcdefghij' ..., possibly due to truncation".
        Assert.Throws<ArgumentException>(
            () => SequenceIO.ToPhylip(new[] { ("abcdefghij1", "ACGT"), ("abcdefghij2", "ACGT") }));
        Assert.Throws<ArgumentException>(() => SequenceIO.ToPhylip(new[] { ("a", "AC.T") }));
        Assert.Throws<ArgumentException>(() => SequenceIO.ToPhylip(new[] { ("a", "") }));
        Assert.Throws<ArgumentException>(
            () => SequenceIO.ToPhylip(new[] { ("a b", "ACGT") }, SequenceIO.PhylipFormat.Relaxed));
    }

    #endregion
}
