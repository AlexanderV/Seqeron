// IO-FAIDX-001 — Indexed FASTA/FASTQ: .fai text write / read (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/IO-FAIDX-001-Evidence.md
// TestSpec: tests/TestSpecs/IO-FAIDX-001.md
// Sources:
//   - htslib faidx.5: https://raw.githubusercontent.com/samtools/htslib/1.19/faidx.5
//   - htslib faidx.c (fai_save, fai_read): https://raw.githubusercontent.com/samtools/htslib/1.19/faidx.c
//   - Oracle: tools/review/oracles/B27/iofaidx_oracle.py (samtools 1.19.2 / htslib 1.19)
namespace Seqeron.Genomics.Tests.Unit.IO;

[TestFixture]
public class IndexedFasta_Fai_Tests
{
    private static List<IndexedFastaOracle.OracleCase> IndexedCases()
    {
        var cases = IndexedFastaOracle.Cases().Where(c => c.Status == "ok").ToList();
        Assert.That(cases.Select(c => c.Kind), Does.Contain("fasta").And.Contain("fastq"), "oracle corpus precondition");
        return cases;
    }

    #region WriteFai(IEnumerable<FaiEntry>) / WriteFai(TextWriter, IEnumerable<FaiEntry>)

    // M11 (and M10: six columns for FASTQ) - TAB separated, LF terminated, byte equal to samtools (faidx.c fai_save).
    [Test]
    public void WriteFai_BuiltIndex_EqualsSamtoolsText()
    {
        Assert.Multiple(() =>
        {
            foreach (var oracle in IndexedCases())
            {
                Assert.That(IndexedFasta.WriteFai(IndexedFasta.BuildIndex(oracle.Content)), Is.EqualTo(oracle.Fai),
                    $"samtools .fai of oracle case {oracle.Id}");
            }
        });
    }

    // M11 - the writer overload produces the same bytes whatever the writer's NewLine is (.fai lines end in LF).
    [Test]
    public void WriteFai_TextWriter_WritesLfTerminatedLines()
    {
        var oracle = IndexedFastaOracle.Case("faidx5_example_lf");
        using var writer = new StringWriter { NewLine = "\r\n" };

        IndexedFasta.WriteFai(writer, IndexedFasta.BuildIndex(oracle.Content));

        Assert.That(writer.ToString(), Is.EqualTo("one\t66\t5\t30\t31\ntwo\t28\t98\t14\t15\n"),
            "htslib faidx.5 EXAMPLE; faidx.c fai_save writes '\\n'");
    }

    #endregion

    #region ReadFai(string) / ReadFai(TextReader)

    // M12 / INV-5 - samtools text -> entries -> same text; entries equal BuildIndex (faidx.c fai_save / fai_load).
    [Test]
    public void ReadFai_SamtoolsText_RoundTripsAndEqualsBuiltIndex()
    {
        Assert.Multiple(() =>
        {
            foreach (var oracle in IndexedCases())
            {
                var entries = IndexedFasta.ReadFai(oracle.Fai);

                Assert.That(entries, Is.EqualTo(IndexedFasta.BuildIndex(oracle.Content)), $"INV-5 {oracle.Id}");
                Assert.That(IndexedFasta.WriteFai(entries), Is.EqualTo(oracle.Fai), $"round trip {oracle.Id}");
            }
        });
    }

    // M12 - the reader overload parses the published example.
    [Test]
    public void ReadFai_TextReader_ParsesPublishedExample()
    {
        using var reader = new StringReader("one\t66\t5\t30\t31\ntwo\t28\t98\t14\t15\n");

        var entries = IndexedFasta.ReadFai(reader);

        Assert.That(entries, Is.EqualTo(new[]
            {
                new FaiEntry("one", 66, 5, 30, 31, null),
                new FaiEntry("two", 28, 98, 14, 15, null),
            }), "htslib faidx.5 EXAMPLE");
    }

    // S1 - malformed index lines are refused (faidx.c fai_read: fewer numbers than the format needs, non-numeric).
    [TestCase("a\t4\t3\t4\n", TestName = "ReadFai_FourColumns_ThrowsFormatException")]
    [TestCase("a\tfour\t3\t4\t5\n", TestName = "ReadFai_NonNumericColumn_ThrowsFormatException")]
    [TestCase("r1\t10\t6\t10\t11\t19\nr2\t3\t34\t3\t4\n", TestName = "ReadFai_FastaLineInFastqIndex_ThrowsFormatException")]
    public void ReadFai_MalformedLine_ThrowsFormatException(string fai)
    {
        Assert.That(() => IndexedFasta.ReadFai(fai), NUnit.Framework.Throws.TypeOf<FormatException>(),
            "faidx.c fai_read: \"Could not understand FASTA/FASTQ index\"");
    }

    // S2 - numbers are whitespace-separated (sscanf); samtools 1.19 accepts a doubled TAB.
    [Test]
    public void ReadFai_DoubledTab_IsAccepted()
    {
        var entries = IndexedFasta.ReadFai("a\t\t4\t3\t4\t5\n");

        Assert.That(entries, Is.EqualTo(new[] { new FaiEntry("a", 4, 3, 4, 5, null) }), "faidx.c fai_read sscanf");
    }

    // S11 - the format is that of the first line; in a FASTA index fai_read scans four numbers only (faidx.c sscanf), so a
    // six-column line is accepted and its sixth column ignored. samtools faidx 1.19.2 fetches "b" with this index.
    [Test]
    public void ReadFai_SixColumnLineInFastaIndex_IgnoresSixthColumn()
    {
        var entries = IndexedFasta.ReadFai("a\t4\t3\t4\t5\nb\t2\t11\t2\t3\t999\n");
        var fasta = new IndexedFasta(new MemoryStream(">a\nACGT\n>b\nAC\n"u8.ToArray()), entries);

        Assert.Multiple(() =>
        {
            Assert.That(entries, Is.EqualTo(new[]
                {
                    new FaiEntry("a", 4, 3, 4, 5, null),
                    new FaiEntry("b", 2, 11, 2, 3, null),
                }), "faidx.c fai_read, FAI_FASTA");
            Assert.That(fasta.Fetch("b"), Is.EqualTo("AC"), "samtools 1.19.2 faidx b");
        });
    }

    // S1 - a blank line is not an index line: sscanf reads no number (faidx.c fai_read).
    [Test]
    public void ReadFai_BlankLine_ThrowsFormatException()
    {
        Assert.That(() => IndexedFasta.ReadFai("a\t4\t3\t4\t5\n\n"), NUnit.Framework.Throws.TypeOf<FormatException>(), "faidx.c fai_read");
    }

    // M22 - null arguments (ASSUMPTION A1).
    [Test]
    public void ReadFaiAndWriteFai_Null_ThrowArgumentNullException()
    {
        Assert.Multiple(() =>
        {
            Assert.That(() => IndexedFasta.ReadFai((string)null!), NUnit.Framework.Throws.ArgumentNullException, "ASSUMPTION A1");
            Assert.That(() => IndexedFasta.ReadFai((TextReader)null!), NUnit.Framework.Throws.ArgumentNullException, "ASSUMPTION A1");
            Assert.That(() => IndexedFasta.WriteFai((IEnumerable<FaiEntry>)null!), NUnit.Framework.Throws.ArgumentNullException, "ASSUMPTION A1");
            Assert.That(() => IndexedFasta.WriteFai(null!, Array.Empty<FaiEntry>()), NUnit.Framework.Throws.ArgumentNullException, "ASSUMPTION A1");
            Assert.That(() => IndexedFasta.WriteFai(TextWriter.Null, null!), NUnit.Framework.Throws.ArgumentNullException, "ASSUMPTION A1");
        });
    }

    #endregion
}
