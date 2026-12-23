// IO-FAIDX-001 — Indexed FASTA/FASTQ: .fai index construction (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/IO-FAIDX-001-Evidence.md
// TestSpec: tests/TestSpecs/IO-FAIDX-001.md
// Sources:
//   - htslib faidx.5 "Fasta index file": https://raw.githubusercontent.com/samtools/htslib/1.19/faidx.5
//   - htslib faidx.c (fai_build_core): https://raw.githubusercontent.com/samtools/htslib/1.19/faidx.c
//   - samtools-faidx(1): https://raw.githubusercontent.com/samtools/samtools/1.19/doc/samtools-faidx.1
//   - Oracle: tools/review/oracles/B27/iofaidx_oracle.py (samtools 1.19.2 / htslib 1.19, pysam 0.24.1)
using System.Text;

namespace Seqeron.Genomics.Tests.Unit.IO;

[TestFixture]
public class IndexedFasta_BuildIndex_Tests
{
    private static FaiEntry Entry(string name, long length, long offset, int lineBases, int lineWidth) =>
        new(name, length, offset, lineBases, lineWidth, null);

    private static string Content(string id) => IndexedFastaOracle.Case(id).Content;

    #region BuildIndex(string) — published example and hand computations

    // M1 - htslib faidx.5 EXAMPLE, LF line ends.
    [Test]
    public void BuildIndex_Faidx5ExampleLf_MatchesPublishedIndex()
    {
        var index = IndexedFasta.BuildIndex(Content("faidx5_example_lf"));

        Assert.That(index, Is.EqualTo(new[] { Entry("one", 66, 5, 30, 31), Entry("two", 28, 98, 14, 15) }),
            "htslib faidx.5 EXAMPLE (LF)");
    }

    // M2 - htslib faidx.5 EXAMPLE, CRLF line ends: LINEWIDTH counts the CR.
    [Test]
    public void BuildIndex_Faidx5ExampleCrlf_MatchesPublishedIndex()
    {
        var index = IndexedFasta.BuildIndex(Content("faidx5_example_crlf"));

        Assert.That(index, Is.EqualTo(new[] { Entry("one", 66, 6, 30, 32), Entry("two", 28, 103, 14, 16) }),
            "htslib faidx.5 EXAMPLE (CRLF)");
    }

    // M3 - uneven last line; description dropped from NAME. Hand computation in the Evidence file.
    [Test]
    public void BuildIndex_UnevenLastLineAndDescription_MatchesHandComputation()
    {
        var index = IndexedFasta.BuildIndex(Content("basic_uneven_last"));

        Assert.That(index, Is.EqualTo(new[] { Entry("chr1", 23, 19, 10, 11), Entry("chr2", 15, 51, 10, 11) }),
            "Evidence hand computation; faidx.5 NAME rule; oracle basic_uneven_last");
    }

    // M4 - last line exactly full, no final newline, one 80-base line (faidx.c point 6).
    [TestCase("last_line_full", "s", 20, 3, 10, 11)]
    [TestCase("no_final_newline", "e", 14, 3, 10, 11)]
    [TestCase("single_line", "one", 80, 5, 80, 81)]
    public void BuildIndex_LastLineShapes_MatchOracle(string id, string name, long length, long offset, int lineBases, int lineWidth)
    {
        var index = IndexedFasta.BuildIndex(Content(id));

        Assert.That(index, Is.EqualTo(new[] { Entry(name, length, offset, lineBases, lineWidth) }),
            $"samtools faidx oracle {id}");
    }

    // M5 - 200-character name with tab/space description.
    [Test]
    public void BuildIndex_LongNameWithDescription_NameIsFirstWord()
    {
        var index = IndexedFasta.BuildIndex(Content("long_name"));

        Assert.That(index, Is.EqualTo(new[] { Entry(new string('x', 200), 10, 237, 8, 9), Entry("short", 2, 278, 2, 3) }),
            "faidx.5 NAME rule; oracle long_name");
    }

    // M6 - blank lines between records and at EOF are ignored (faidx.c point 5).
    [Test]
    public void BuildIndex_BlankLinesBetweenRecords_AreIgnored()
    {
        var index = IndexedFasta.BuildIndex(Content("blank_lines_between"));

        Assert.That(index, Is.EqualTo(new[] { Entry("a", 6, 3, 4, 5), Entry("b", 2, 15, 2, 3) }),
            "faidx.c fai_build_core OUT_READ; oracle blank_lines_between");
    }

    #endregion

    #region BuildIndex(string) — refused and omitted records

    // M7 - inputs samtools refuses (faidx.c points 4, 5, 7, 8).
    [TestCase("err_width_longer")]
    [TestCase("err_width_short_in_middle")]
    [TestCase("err_blank_line_inside")]
    [TestCase("err_no_header")]
    [TestCase("err_empty_file")]
    [TestCase("err_header_only")]
    [TestCase("empty_sequence_last")]
    public void BuildIndex_InputRefusedBySamtools_ThrowsFormatException(string id)
    {
        var oracle = IndexedFastaOracle.Case(id);
        Assert.That(oracle.Status, Is.EqualTo("error"), "oracle precondition: samtools refuses this input");

        Assert.That(() => IndexedFasta.BuildIndex(oracle.Content), NUnit.Framework.Throws.TypeOf<FormatException>(),
            $"samtools faidx refuses {id}");
    }

    // M8 - an empty record in the middle is silently absent (faidx.c point 7; ASSUMPTION A3).
    [Test]
    public void BuildIndex_EmptyRecordInTheMiddle_IsOmitted()
    {
        var index = IndexedFasta.BuildIndex(Content("empty_sequence_mid"));

        Assert.That(index, Is.EqualTo(new[] { Entry("a", 4, 3, 4, 5), Entry("b", 4, 18, 4, 5) }),
            "oracle empty_sequence_mid: no line for 'empty'");
    }

    // M9 - duplicate names: the first record is kept (samtools-faidx.1; faidx.c point 9).
    [Test]
    public void BuildIndex_DuplicateNames_KeepsFirstRecordOnly()
    {
        var index = IndexedFasta.BuildIndex(Content("duplicate_names"));

        Assert.That(index, Is.EqualTo(new[] { Entry("d", 4, 3, 4, 5) }), "samtools-faidx.1; oracle duplicate_names");
    }

    // S8 - '>' and '@' records cannot be mixed (faidx.c point 8; samtools 1.19: "Found '@' in a FASTA file").
    [Test]
    public void BuildIndex_MixedFastaAndFastqRecords_ThrowsFormatException()
    {
        Assert.That(() => IndexedFasta.BuildIndex(">a\nAC\n\n@b\nAC\n+\nII\n"), NUnit.Framework.Throws.TypeOf<FormatException>(),
            "faidx.c fai_build_core: '@' in a FASTA file");
    }

    #endregion

    #region BuildIndex — FASTQ, bytes, streams, nulls

    // M10 - FASTQ: six columns with QUALOFFSET (faidx.5).
    [Test]
    public void BuildIndex_Fastq_RecordsQualityOffset()
    {
        var index = IndexedFasta.BuildIndex(Content("fastq_basic"));

        Assert.That(index, Is.EqualTo(new[]
            {
                new FaiEntry("r1", 10, 6, 10, 11, 19),
                new FaiEntry("r2", 3, 34, 3, 4, 40),
            }), "faidx.5 QUALOFFSET; samtools fqidx oracle fastq_basic");
    }

    // C2 - only graphic bytes are bases; LINEWIDTH counts every byte (faidx.c point 3).
    // Lines "AC GT\n" = 6 bytes, 4 bases; 4 + 4 + 1 = 9 bases; OFFSET = 3 (">a\n"). samtools 1.19 gives "a 9 3 4 6".
    [Test]
    public void BuildIndex_SpacesInsideSequenceLines_AreNotBases()
    {
        var index = IndexedFasta.BuildIndex(">a\nAC GT\nAC GT\nA\n");

        Assert.That(index, Is.EqualTo(new[] { Entry("a", 9, 3, 4, 6) }), "faidx.c isgraph count; hand computation");
    }

    // C3 - line width may differ between records (faidx.5). ">a\nACGT\nAC\n" = 11 bytes, so b starts at 11 + 3 = 14.
    [Test]
    public void BuildIndex_WidthDiffersBetweenRecords_EachKeepsItsOwn()
    {
        var index = IndexedFasta.BuildIndex(">a\nACGT\nAC\n>b\nACGTACG\nACG\n");

        Assert.That(index, Is.EqualTo(new[] { Entry("a", 6, 3, 4, 5), Entry("b", 10, 14, 7, 8) }),
            "faidx.5: width may vary between reference sequences");
    }

    // M1 (stream overload) - same index from the file bytes.
    [Test]
    public void BuildIndex_Stream_EqualsStringOverload()
    {
        using var stream = new MemoryStream(Encoding.ASCII.GetBytes(Content("faidx5_example_crlf")));

        var index = IndexedFasta.BuildIndex(stream);

        Assert.That(index, Is.EqualTo(new[] { Entry("one", 66, 6, 30, 32), Entry("two", 28, 103, 14, 16) }),
            "htslib faidx.5 EXAMPLE (CRLF): offsets are byte offsets");
    }

    // S10 - OFFSET is a byte offset (faidx.5): the string overload counts UTF-8 bytes, not characters. U+00E9 is two bytes,
    // so ">\u00e9 x\n" is 6 bytes (5 characters) and b starts at 6 + 5 + 3 = 14. faidx.c fai_build_core (isspace only
    // splits the name); samtools 1.19.2 writes "\u00e9 4 6 4 5" and "b 2 14 2 3" for these bytes.
    [Test]
    public void BuildIndex_NonAsciiHeader_OffsetsCountUtf8Bytes()
    {
        const string content = ">\u00e9 x\nACGT\n>b\nAC\n";
        var expected = new[] { Entry("\u00e9", 4, 6, 4, 5), Entry("b", 2, 14, 2, 3) };
        using var stream = new MemoryStream(Encoding.UTF8.GetBytes(content));

        var index = IndexedFasta.BuildIndex(content);

        Assert.Multiple(() =>
        {
            Assert.That(index, Is.EqualTo(expected), "faidx.5: OFFSET in bytes");
            Assert.That(IndexedFasta.BuildIndex(stream), Is.EqualTo(expected), "same bytes from a stream");
            Assert.That(new IndexedFasta(stream, index).Fetch("b"), Is.EqualTo("AC"), "byte offset reaches the record");
        });
    }

    // M22 - null arguments (ASSUMPTION A1).
    [Test]
    public void BuildIndex_Null_ThrowsArgumentNullException()
    {
        Assert.Multiple(() =>
        {
            Assert.That(() => IndexedFasta.BuildIndex((string)null!), NUnit.Framework.Throws.ArgumentNullException, "ASSUMPTION A1");
            Assert.That(() => IndexedFasta.BuildIndex((Stream)null!), NUnit.Framework.Throws.ArgumentNullException, "ASSUMPTION A1");
        });
    }

    #endregion

    #region Invariants over every indexable oracle case

    // INV-6 (terminator length), INV-7 (Length = graphic bytes), INV-8 (offsets increase), INV-10 (deterministic).
    [Test]
    public void BuildIndex_OracleCases_SatisfyIndexInvariants()
    {
        var cases = IndexedFastaOracle.Cases().Where(c => c.Status == "ok" && c.Kind == "fasta").ToList();
        Assert.That(cases, Is.Not.Empty, "oracle corpus must contain indexable FASTA cases");

        Assert.Multiple(() =>
        {
            foreach (var oracle in cases)
            {
                var index = IndexedFasta.BuildIndex(oracle.Content);
                int terminator = oracle.Content.Contains('\r') ? 2 : 1;
                var records = IndexedFastaOracle.Unwrap(oracle.Content);

                Assert.That(index, Is.EqualTo(IndexedFasta.BuildIndex(oracle.Content)), $"INV-10 {oracle.Id}");
                Assert.That(index.Select(e => e.Offset), Is.Ordered.Ascending.And.Unique, $"INV-8 {oracle.Id}");
                foreach (var entry in index)
                {
                    // A last line without a newline (no_final_newline) is never the first line here, so INV-6 holds.
                    Assert.That(entry.LineWidth - entry.LineBases, Is.EqualTo(terminator), $"INV-6 {oracle.Id} {entry.Name}");
                    Assert.That(entry.Length, Is.EqualTo(records[entry.Name].Length), $"INV-7 {oracle.Id} {entry.Name}");
                }
            }
        });
    }

    #endregion
}
