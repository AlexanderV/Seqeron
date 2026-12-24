// IO-FAIDX-001 — Indexed FASTA/FASTQ: region fetch and reverse complement (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/IO-FAIDX-001-Evidence.md
// TestSpec: tests/TestSpecs/IO-FAIDX-001.md
// Sources:
//   - htslib faidx.c (fai_retrieve, fai_get_val): https://raw.githubusercontent.com/samtools/htslib/1.19/faidx.c
//   - htslib hts.c (hts_parse_region): https://raw.githubusercontent.com/samtools/htslib/1.19/hts.c
//   - htslib faidx.h: https://raw.githubusercontent.com/samtools/htslib/1.19/htslib/faidx.h
//   - samtools faidx.c (comp_base): https://raw.githubusercontent.com/samtools/samtools/1.19/faidx.c
//   - Oracle: tools/review/oracles/B27/iofaidx_oracle.py (samtools 1.19.2 / htslib 1.19, pysam 0.24.1)
using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Tests.Unit.IO;

[TestFixture]
public class IndexedFasta_Fetch_Tests
{
    // Cases of TestSpec M13/M19/M21.
    private static readonly string[] CoordinateCaseIds =
    [
        "basic_uneven_last", "last_line_full", "crlf", "case_iupac", "long_name", "no_final_newline", "single_line",
        "blank_lines_between", "faidx5_example_lf", "faidx5_example_crlf",
    ];

    private static IndexedFasta Open(string content) =>
        new(new MemoryStream(Encoding.ASCII.GetBytes(content)), IndexedFasta.BuildIndex(content));

    private static IndexedFasta OpenCase(string id) => Open(IndexedFastaOracle.Case(id).Content);

    private static string Oracle(string id, string region, bool reverseComplement = false)
    {
        var row = IndexedFastaOracle.Case(id).Fetches.Single(f => f.Region == region && f.ReverseComplement == reverseComplement);
        Assert.That(row.Status, Is.EqualTo("ok"), $"oracle precondition {id} {region}");
        return row.Seq;
    }

    // Compares every plain-region oracle row of one strand through both Fetch overloads; returns the rows compared.
    private static int AssertPlainRegions(bool reverseComplement)
    {
        int compared = 0;
        foreach (string id in CoordinateCaseIds)
        {
            var oracle = IndexedFastaOracle.Case(id);
            var fasta = Open(oracle.Content);
            var records = IndexedFastaOracle.Unwrap(oracle.Content);

            foreach (var row in oracle.Fetches.Where(f => f.Status == "ok" && f.ReverseComplement == reverseComplement))
            {
                var match = IndexedFastaOracle.PlainRegion().Match(row.Region);
                if (!match.Success)
                    continue;

                string name = match.Groups["name"].Value;
                long start = match.Groups["start"].Success ? long.Parse(match.Groups["start"].Value, CultureInfo.InvariantCulture) : 1;
                long end = match.Groups["end"].Success ? long.Parse(match.Groups["end"].Value, CultureInfo.InvariantCulture) : records[name].Length;
                if (start < 1 || start > end)
                    continue;

                Assert.That(fasta.Fetch(row.Region, reverseComplement), Is.EqualTo(row.Seq), $"samtools {id} {row.Region}");
                Assert.That(fasta.Fetch(name, start, end, reverseComplement), Is.EqualTo(row.Seq),
                    $"samtools {id} {row.Region} (coordinates)");
                compared++;
            }
        }

        return compared;
    }

    #region Fetch — oracle regions, forward and reverse complement

    // M13 / M20 / M21 - line-boundary crossings, single bases, last base, whole sequence, CRLF (faidx.c fai_retrieve).
    // 44 = plain rows of the listed cases in the oracle script (13+6+6+4+3+2+2+2+3+3), so the loop cannot be vacuous.
    [Test]
    public void Fetch_ForwardRegions_EqualSamtools()
    {
        int compared = 0;
        Assert.Multiple(() => compared = AssertPlainRegions(reverseComplement: false));
        Assert.That(compared, Is.EqualTo(44), "all plain oracle regions compared");
    }

    // M19 / INV-3 - the same regions with samtools faidx -i.
    [Test]
    public void Fetch_ReverseComplementRegions_EqualSamtools()
    {
        int compared = 0;
        Assert.Multiple(() => compared = AssertPlainRegions(reverseComplement: true));
        Assert.That(compared, Is.EqualTo(44), "all plain oracle regions compared");
    }

    // M20 - case, N and IUPAC letters are returned as stored.
    [Test]
    public void Fetch_SoftMaskedAndAmbiguousBases_ArePreserved()
    {
        Assert.That(OpenCase("case_iupac").Fetch("m"), Is.EqualTo("acgtNNNNnnACGTRYKMSWbdhvBDHVu"),
            "samtools faidx keeps sequence bytes (oracle case_iupac)");
    }

    // M21 - CR never leaks into a sequence; LINEWIDTH = LINEBASES + 2 (faidx.c isgraph; INV-6).
    [Test]
    public void Fetch_CrlfFile_ReturnsNoCarriageReturn()
    {
        var oracle = IndexedFastaOracle.Case("crlf");
        var fasta = Open(oracle.Content);

        Assert.Multiple(() =>
        {
            Assert.That(fasta.Fetch("c1"), Is.EqualTo("ACGTACGTACGTACGTACGTACG"), "oracle crlf c1");
            Assert.That(fasta.Fetch("c1", 10, 11), Is.EqualTo(Oracle("crlf", "c1:10-11")), "across the CRLF");
            Assert.That(IndexedFasta.BuildIndex(oracle.Content).Select(e => e.LineWidth - e.LineBases), Is.All.EqualTo(2),
                "faidx.5: LINEWIDTH counts the line terminator");
        });
    }

    // M14 - end past the sequence is truncated, start past the end gives "" (faidx.c fai_get_val; ASSUMPTION A4).
    [TestCase("basic_uneven_last", "chr1:20-100", "chr1", 20, 100, "TACG")]
    [TestCase("basic_uneven_last", "chr1:24-30", "chr1", 24, 30, "")]
    [TestCase("last_line_full", "s:19-25", "s", 19, 25, "GT")]
    public void Fetch_RegionBeyondTheEnd_IsClamped(string id, string region, string name, long start, long end, string expected)
    {
        var fasta = OpenCase(id);

        Assert.Multiple(() =>
        {
            Assert.That(Oracle(id, region), Is.EqualTo(expected), "oracle precondition");
            Assert.That(fasta.Fetch(region), Is.EqualTo(expected), $"samtools {region}");
            Assert.That(fasta.Fetch(name, start, end), Is.EqualTo(expected), "faidx.c fai_get_val clamping");
            Assert.That(fasta.Fetch(region, reverseComplement: true), Is.EqualTo(Oracle(id, region, true)), $"samtools -i {region}");
        });
    }

    // M9 - a duplicated name returns the first record.
    [Test]
    public void Fetch_DuplicateName_ReturnsFirstRecord()
    {
        Assert.That(OpenCase("duplicate_names").Fetch("d"), Is.EqualTo("AAAA"), "samtools-faidx.1; oracle duplicate_names");
    }

    // M8 - the omitted empty record cannot be fetched; its neighbour can (oracle empty_sequence_mid).
    [Test]
    public void Fetch_OmittedEmptyRecord_ThrowsKeyNotFound()
    {
        var fasta = OpenCase("empty_sequence_mid");

        Assert.Multiple(() =>
        {
            Assert.That(() => fasta.Fetch("empty"), NUnit.Framework.Throws.TypeOf<KeyNotFoundException>(), "samtools: not found");
            Assert.That(fasta.Fetch("b"), Is.EqualTo("GGCC"), "oracle empty_sequence_mid b");
        });
    }

    #endregion

    #region Fetch — errors

    // M15 - unknown name (faidx.c point 12).
    [Test]
    public void Fetch_UnknownName_ThrowsKeyNotFound()
    {
        var fasta = OpenCase("basic_uneven_last");

        Assert.Multiple(() =>
        {
            Assert.That(() => fasta.Fetch("chrX"), NUnit.Framework.Throws.TypeOf<KeyNotFoundException>(), "samtools: chrX not found");
            Assert.That(() => fasta.Fetch("chrX:1-5"), NUnit.Framework.Throws.TypeOf<KeyNotFoundException>(), "samtools: chrX not found");
            Assert.That(() => fasta.Fetch("chrX", 1, 5), NUnit.Framework.Throws.TypeOf<KeyNotFoundException>(), "samtools: chrX not found");
        });
    }

    // M15 - start > end is rejected (hts.c: *beg >= *end).
    [Test]
    public void Fetch_StartAfterEnd_ThrowsArgumentException()
    {
        var fasta = OpenCase("basic_uneven_last");

        Assert.Multiple(() =>
        {
            Assert.That(() => fasta.Fetch("chr1:5-3"), NUnit.Framework.Throws.ArgumentException, "hts.c hts_parse_region");
            Assert.That(() => fasta.Fetch("chr1", 5, 3), NUnit.Framework.Throws.ArgumentException, "hts.c hts_parse_region");
        });
    }

    // S4 - start < 1 is rejected: deliberate deviation from the samtools quirk (ASSUMPTION A2).
    [Test]
    public void Fetch_StartBelowOne_ThrowsArgumentOutOfRange()
    {
        var fasta = OpenCase("basic_uneven_last");

        Assert.Multiple(() =>
        {
            Assert.That(() => fasta.Fetch("chr1:0-5"), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(), "ASSUMPTION A2");
            Assert.That(() => fasta.Fetch("chr1", 0, 5), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(), "ASSUMPTION A2");
            Assert.That(() => fasta.Fetch("chr1", -3, 5), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(), "ASSUMPTION A2");
        });
    }

    // S3 - the index claims more bases than the stream holds (faidx.c fai_retrieve "unexpected end of file").
    [Test]
    public void Fetch_TruncatedFile_ThrowsInvalidData()
    {
        const string full = ">a\nACGTACGT\n";
        var fasta = new IndexedFasta(new MemoryStream(Encoding.ASCII.GetBytes(">a\nACGT")), IndexedFasta.BuildIndex(full));

        Assert.That(() => fasta.Fetch("a"), NUnit.Framework.Throws.TypeOf<InvalidDataException>(), "faidx.c fai_retrieve");
    }

    // M22 - null arguments (ASSUMPTION A1).
    [Test]
    public void ConstructorAndFetch_Null_ThrowArgumentNullException()
    {
        var fasta = OpenCase("basic_uneven_last");

        Assert.Multiple(() =>
        {
            Assert.That(() => new IndexedFasta(null!, []), NUnit.Framework.Throws.ArgumentNullException, "ASSUMPTION A1");
            Assert.That(() => new IndexedFasta(Stream.Null, null!), NUnit.Framework.Throws.ArgumentNullException, "ASSUMPTION A1");
            Assert.That(() => fasta.Fetch((string)null!), NUnit.Framework.Throws.ArgumentNullException, "ASSUMPTION A1");
            Assert.That(() => fasta.Fetch(null!, 1, 2), NUnit.Framework.Throws.ArgumentNullException, "ASSUMPTION A1");
        });
    }

    #endregion

    #region Fetch(region) — region grammar

    // M16 - samtools convention of hts_parse_region: name:a = to the end, name:-b, name:a-, commas, {name}.
    [TestCase("chr1:5", "ACGTACGTACGTACGTACG")]
    [TestCase("chr1:-5", "ACGTA")]
    [TestCase("chr1:5-", "ACGTACGTACGTACGTACG")]
    [TestCase("chr1:1,0-1,5", "CGTACG")]
    [TestCase("{chr1}:2-4", "CGT")]
    public void Fetch_RegionForms_EqualSamtools(string region, string expected)
    {
        var fasta = OpenCase("basic_uneven_last");

        Assert.Multiple(() =>
        {
            Assert.That(Oracle("basic_uneven_last", region), Is.EqualTo(expected), "oracle precondition");
            Assert.That(fasta.Fetch(region), Is.EqualTo(expected), $"hts.c / hts.h; samtools {region}");
            Assert.That(fasta.Fetch(region, reverseComplement: true), Is.EqualTo(Oracle("basic_uneven_last", region, true)),
                $"samtools -i {region}");
        });
    }

    // S12 - numbers go through hts_parse_decimal (exponent, k suffix, decimals) and the other branches of
    // hts_parse_region. Sequence ACGTACGTACGT; every expected value is the output of samtools faidx 1.19.2 for the same
    // region on the 12-base sequence (hts.c).
    [TestCase("s:1e1", "CGT")]
    [TestCase("s:2-0.005k", "CGTA")]
    [TestCase("s:1k", "")]
    [TestCase("s:", "ACGTACGTACGT")]
    [TestCase("s:-0", "ACGTACGTACGT")]
    public void Fetch_HtslibNumberForms_EqualSamtools(string region, string expected)
    {
        var fasta = Open(">s\nACGTACGTAC\nGT\n");

        Assert.That(fasta.Fetch(region), Is.EqualTo(expected), $"hts.c; samtools {region}");
    }

    // S13 - text that is not a range after a known name is refused (hts.c "Unexpected string"; samtools exit 1).
    [TestCase("chr1:2-3x")]
    [TestCase("chr1:abc")]
    [TestCase("chr1:5-abc")]
    [TestCase("{chr1")]
    public void Fetch_MalformedRegion_ThrowsFormatException(string region)
    {
        var fasta = OpenCase("basic_uneven_last");

        Assert.That(() => fasta.Fetch(region), NUnit.Framework.Throws.TypeOf<FormatException>(), "hts.c hts_parse_region");
    }

    // S4 - explicit zero or negative starts (hts.c "Coordinates must be > 0"; "name:0" follows ASSUMPTION A2).
    [TestCase("chr1:0")]
    [TestCase("chr1:-3-5")]
    public void Fetch_NonPositiveStartInRegion_ThrowsArgumentOutOfRange(string region)
    {
        var fasta = OpenCase("basic_uneven_last");

        Assert.That(() => fasta.Fetch(region), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(), "ASSUMPTION A2");
    }

    // M17 - "chr1:100-200" is a name and also a range of name "chr1": braces disambiguate (hts.c, faidx.h).
    [Test]
    public void Fetch_AmbiguousName_RequiresBraces()
    {
        var fasta = OpenCase("ambiguous_names");

        Assert.Multiple(() =>
        {
            Assert.That(() => fasta.Fetch("chr1:100-200"), NUnit.Framework.Throws.TypeOf<FormatException>(), "hts.c: range is ambiguous");
            Assert.That(fasta.Fetch("{chr1:100-200}"), Is.EqualTo(Oracle("ambiguous_names", "{chr1:100-200}")), "faidx.h");
            Assert.That(fasta.Fetch("{chr1}:100-200"), Is.EqualTo(Oracle("ambiguous_names", "{chr1}:100-200")), "start beyond 8");
            Assert.That(fasta.Fetch("{chr1}:2-4"), Is.EqualTo(Oracle("ambiguous_names", "{chr1}:2-4")), "faidx.h");
            Assert.That(fasta.Fetch("chr1"), Is.EqualTo(Oracle("ambiguous_names", "chr1")), "no colon: whole sequence");
        });
    }

    // C4 - the name is split at the LAST colon (hts.c hts_memrchr); confirmed with samtools 1.19.
    [Test]
    public void Fetch_NameContainingColon_SplitsAtLastColon()
    {
        var fasta = Open(">HLA-DRB1*12:17\nACGTAC\n");

        Assert.Multiple(() =>
        {
            Assert.That(fasta.Fetch("HLA-DRB1*12:17"), Is.EqualTo("ACGTAC"), "whole string is a name");
            Assert.That(fasta.Fetch("HLA-DRB1*12:17:1-3"), Is.EqualTo("ACG"), "range after the last colon");
        });
    }

    #endregion

    #region Fetch — reverse complement

    // M18 - samtools comp_base over every letter; delegation to the canonical SequenceExtensions implementation.
    [Test]
    public void Fetch_ReverseComplement_FollowsSamtoolsTable()
    {
        var fasta = OpenCase("revcomp_table");
        string expected = Oracle("revcomp_table", "t", reverseComplement: true);

        Assert.Multiple(() =>
        {
            Assert.That(expected, Has.Length.EqualTo(55).And.StartsWith(".*-zxqpoljifeZXQPOLJIFE"), "oracle precondition");
            Assert.That(fasta.Fetch("t", reverseComplement: true), Is.EqualTo(expected), "samtools faidx -i");
            Assert.That(fasta.Fetch("t", reverseComplement: true),
                Is.EqualTo(SequenceExtensions.ReverseComplementKeepingCase(fasta.Fetch("t"))),
                "canonical reverse complement is reused (DUP_MAP)");
        });
    }

    // INV-4 - involution on the IUPAC DNA letters (U maps to A, so it is excluded) (samtools comp_base).
    [Test]
    public void Fetch_ReverseComplementTwice_RestoresIupacSequence()
    {
        const string letters = "ACGTBDHKMNRSVWYacgtbdhkmnrsvwy";
        var fasta = Open($">s\n{letters}\n");

        string once = fasta.Fetch("s", reverseComplement: true);

        Assert.That(Open($">s\n{once}\n").Fetch("s", reverseComplement: true), Is.EqualTo(letters), "INV-4");
    }

    #endregion

    #region FASTQ, BGZF-derived index, invariants, large input

    // S5 - FASTQ sequence fetch through the sequence offsets.
    [Test]
    public void Fetch_Fastq_ReturnsSequenceOnly()
    {
        var oracle = IndexedFastaOracle.Case("fastq_basic");
        var fasta = Open(oracle.Content);

        Assert.Multiple(() =>
        {
            Assert.That(oracle.Fetches, Has.Count.EqualTo(3), "oracle precondition");
            foreach (var row in oracle.Fetches)
                Assert.That(fasta.Fetch(row.Region), Is.EqualTo(row.Seq), $"samtools fqidx {row.Region}");
            Assert.That(fasta.Fetch("r1", 3, 7), Is.EqualTo("GTACG"), "1-based inclusive");
        });
    }

    // S6 - the .fai of a BGZF file indexes the uncompressed text (the offsets are those of the text).
    [Test]
    public void Fetch_BgzfIndexOnDecompressedText_EqualsSamtools()
    {
        var oracle = IndexedFastaOracle.Case("bgzf_basic");
        var fasta = new IndexedFasta(new MemoryStream(Encoding.ASCII.GetBytes(oracle.Content)), IndexedFasta.ReadFai(oracle.Fai));

        Assert.Multiple(() =>
        {
            Assert.That(IndexedFasta.WriteFai(IndexedFasta.BuildIndex(oracle.Content)), Is.EqualTo(oracle.Fai), "uncompressed offsets");
            Assert.That(oracle.Fetches, Is.Not.Empty, "oracle precondition");
            foreach (var row in oracle.Fetches)
                Assert.That(fasta.Fetch(row.Region, row.ReverseComplement), Is.EqualTo(row.Seq), $"samtools {row.Region}");
        });
    }

    // S7 - INV-1, INV-2, INV-3, INV-9 for every record of every indexable FASTA case, every (a,b) up to Length + 2.
    [Test]
    public void Fetch_EveryWindow_EqualsSubstringOfUnwrappedSequence()
    {
        var cases = IndexedFastaOracle.Cases().Where(c => c.Status == "ok" && c.Kind == "fasta").ToList();
        Assert.That(cases, Is.Not.Empty, "oracle corpus precondition");

        foreach (var oracle in cases)
        {
            var fasta = Open(oracle.Content);
            foreach (var (name, sequence) in IndexedFastaOracle.Unwrap(oracle.Content))
            {
                // Braces quote the name, so names that look like ranges stay unambiguous.
                Assert.That(fasta.Fetch($"{{{name}}}"), Is.EqualTo(sequence), $"INV-1 {oracle.Id} {name}");
                for (int start = 1; start <= sequence.Length; start++)
                {
                    for (int end = start; end <= sequence.Length + 2; end++)
                    {
                        string expected = sequence[(start - 1)..Math.Min(end, sequence.Length)];
                        string forward = fasta.Fetch(name, start, end);
                        if (forward != expected)
                            Assert.Fail($"INV-2/INV-9 {oracle.Id} {name}:{start}-{end}: {forward} != {expected}");

                        string reverse = fasta.Fetch(name, start, end, reverseComplement: true);
                        if (reverse != SequenceExtensions.ReverseComplementKeepingCase(expected))
                            Assert.Fail($"INV-3 {oracle.Id} {name}:{start}-{end}: {reverse}");
                    }
                }
            }
        }
    }

    // S9 - successive fetches on one stream are independent.
    [Test]
    public void Fetch_Repeated_GivesSameResult()
    {
        var fasta = OpenCase("basic_uneven_last");

        string first = fasta.Fetch("chr2");
        string other = fasta.Fetch("chr1:5-15");

        Assert.Multiple(() =>
        {
            Assert.That(other, Is.EqualTo(Oracle("basic_uneven_last", "chr1:5-15")), "earlier record after a later one");
            Assert.That(fasta.Fetch("chr2"), Is.EqualTo(first).And.EqualTo("TTTTCCCCGGAAAAC"), "determinism");
        });
    }

    // C1 - 100 000 bases, hand-derived offsets (confirmed with samtools 1.19).
    // LF, width 60: 1666 full lines of 61 bytes + 41 bytes = 101667; second OFFSET = 5 + 101667 + 4 = 101676.
    // CRLF, width 61: 1639 full lines of 63 bytes + 23 bytes = 103280; second OFFSET = 6 + 103280 + 5 = 103291.
    [TestCase(60, "\n", 5, 101676)]
    [TestCase(61, "\r\n", 6, 103291)]
    public void Fetch_LargeSequence_HandDerivedOffsetsAndWindows(int width, string newline, long firstOffset, long secondOffset)
    {
        var random = new Random(20261223);
        string sequence = string.Create(100_000, random, static (span, rng) =>
        {
            for (int i = 0; i < span.Length; i++)
                span[i] = "ACGT"[rng.Next(4)];
        });
        var text = new StringBuilder(">syn").Append(newline);
        for (int i = 0; i < sequence.Length; i += width)
            text.Append(sequence, i, Math.Min(width, sequence.Length - i)).Append(newline);
        text.Append(">t2").Append(newline).Append("GG").Append(newline);
        string content = text.ToString();
        var fasta = Open(content);

        Assert.Multiple(() =>
        {
            Assert.That(IndexedFasta.BuildIndex(content), Is.EqualTo(new[]
                {
                    new FaiEntry("syn", 100_000, firstOffset, width, width + newline.Length, null),
                    new FaiEntry("t2", 2, secondOffset, 2, 2 + newline.Length, null),
                }), "faidx.5 arithmetic");
            for (int i = 0; i < 200; i++)
            {
                int start = random.Next(sequence.Length);
                int length = random.Next(1, Math.Min(500, sequence.Length - start) + 1);
                Assert.That(fasta.Fetch("syn", start + 1, start + length), Is.EqualTo(sequence.Substring(start, length)),
                    $"INV-2 window {start + 1}-{start + length}");
            }

            Assert.That(fasta.Fetch("syn"), Is.EqualTo(sequence), "INV-1");
            Assert.That(fasta.Fetch("t2"), Is.EqualTo("GG"), "record after the large one");
        });
    }

    #endregion
}
