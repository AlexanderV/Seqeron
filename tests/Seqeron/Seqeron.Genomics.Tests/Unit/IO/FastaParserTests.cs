namespace Seqeron.Genomics.Tests.Unit.IO;

/// <summary>
/// Tests for FASTA format parsing and formatting.
/// Test Unit: PARSE-FASTA-001
/// Evidence: Wikipedia (FASTA format), NCBI BLAST Help
/// </summary>
[TestFixture]
public class FastaParserTests
{
    #region Parse - Basic Functionality

    /// <summary>
    /// M1: Single sequence with header and description parses correctly.
    /// Evidence: Wikipedia - "A sequence begins with a greater-than character followed by a description"
    /// </summary>
    [Test]
    public void Parse_SingleSequence_ReturnsCorrectEntry()
    {
        const string fasta = ">seq1 Test sequence\nACGTACGT\nACGTACGT";

        var entries = FastaParser.Parse(fasta).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(entries, Has.Count.EqualTo(1));
            Assert.That(entries[0].Id, Is.EqualTo("seq1"));
            Assert.That(entries[0].Description, Is.EqualTo("Test sequence"));
            Assert.That(entries[0].Sequence.Sequence, Is.EqualTo("ACGTACGTACGTACGT"));
        });
    }

    /// <summary>
    /// M2: Multiple sequences in multi-FASTA format are all returned.
    /// Evidence: Wikipedia - "A multiple-sequence FASTA format would be obtained by concatenating several single-sequence FASTA files"
    /// </summary>
    [Test]
    public void Parse_MultiSequence_ReturnsAllEntries()
    {
        const string fasta = ">seq1 First\nAAAA\n>seq2 Second\nCCCC\n>seq3 Third\nGGGG";

        var entries = FastaParser.Parse(fasta).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(entries, Has.Count.EqualTo(3));
            Assert.That(entries[0].Id, Is.EqualTo("seq1"));
            Assert.That(entries[0].Sequence.Sequence, Is.EqualTo("AAAA"));
            Assert.That(entries[1].Id, Is.EqualTo("seq2"));
            Assert.That(entries[1].Sequence.Sequence, Is.EqualTo("CCCC"));
            Assert.That(entries[2].Id, Is.EqualTo("seq3"));
            Assert.That(entries[2].Sequence.Sequence, Is.EqualTo("GGGG"));
        });
    }

    /// <summary>
    /// M3: Multi-line sequence is concatenated into single sequence.
    /// Evidence: Wikipedia - "interleaved, or on multiple lines"
    /// </summary>
    [Test]
    public void Parse_MultilineSequence_ConcatenatesLines()
    {
        const string fasta = ">gene1\nAAAA\nCCCC\nGGGG\nTTTT";

        var entries = FastaParser.Parse(fasta).ToList();

        Assert.That(entries[0].Sequence.Sequence, Is.EqualTo("AAAACCCCGGGGTTTT"));
    }

    /// <summary>
    /// M4: Empty input returns empty enumerable.
    /// </summary>
    [Test]
    public void Parse_EmptyInput_ReturnsEmpty()
    {
        var entries = FastaParser.Parse("").ToList();

        Assert.That(entries, Is.Empty);
    }

    /// <summary>
    /// M4b: Whitespace-only input returns empty.
    /// </summary>
    [Test]
    public void Parse_WhitespaceOnlyInput_ReturnsEmpty()
    {
        var entries = FastaParser.Parse("   \n  \n   ").ToList();

        Assert.That(entries, Is.Empty);
    }

    #endregion

    #region Parse - Header Handling

    /// <summary>
    /// M5: Header with description separates ID and description correctly.
    /// Evidence: Wikipedia - "first word of header" is ID, rest is description
    /// </summary>
    [Test]
    public void Parse_HeaderWithDescription_ParsesBoth()
    {
        const string fasta = ">NM_001 Homo sapiens gene X (GeneX), mRNA\nATGC";

        var entries = FastaParser.Parse(fasta).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(entries[0].Id, Is.EqualTo("NM_001"));
            Assert.That(entries[0].Description, Is.EqualTo("Homo sapiens gene X (GeneX), mRNA"));
        });
    }

    /// <summary>
    /// M6: Header without description yields null description.
    /// Evidence: Wikipedia - description is optional
    /// </summary>
    [Test]
    public void Parse_HeaderWithoutDescription_ParsesIdOnly()
    {
        const string fasta = ">sequence_only\nACGT";

        var entries = FastaParser.Parse(fasta).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(entries[0].Id, Is.EqualTo("sequence_only"));
            Assert.That(entries[0].Description, Is.Null);
        });
    }

    /// <summary>
    /// M12: Special characters in header (pipes, colons) are preserved.
    /// Evidence: NCBI identifiers use pipes and colons (e.g., gi|12345|gb|AAA00000.1|)
    /// </summary>
    [Test]
    public void Parse_SpecialCharsInHeader_PreservesChars()
    {
        const string fasta = ">gi|12345|gb|AAA00000.1| hypothetical protein\nATGC";

        var entries = FastaParser.Parse(fasta).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(entries[0].Id, Is.EqualTo("gi|12345|gb|AAA00000.1|"));
            Assert.That(entries[0].Description, Is.EqualTo("hypothetical protein"));
        });
    }

    /// <summary>
    /// S6: Header property combines ID and description correctly.
    /// </summary>
    [Test]
    public void FastaEntry_Header_CombinesIdAndDescription()
    {
        var entryWithDesc = new FastaEntry("seq1", "A description", new DnaSequence("ATGC"));
        var entryNoDesc = new FastaEntry("seq2", null, new DnaSequence("ATGC"));

        Assert.Multiple(() =>
        {
            Assert.That(entryWithDesc.Header, Is.EqualTo("seq1 A description"));
            Assert.That(entryNoDesc.Header, Is.EqualTo("seq2"));
        });
    }

    /// <summary>
    /// S7: ToString returns useful debugging information.
    /// </summary>
    [Test]
    public void FastaEntry_ToString_ReturnsIdAndLength()
    {
        var entry = new FastaEntry("seq1", "Description", new DnaSequence("ATGCATGC"));

        var result = entry.ToString();

        Assert.That(result, Is.EqualTo("seq1 (8 bp)"));
    }

    #endregion

    #region Parse - Whitespace Handling

    /// <summary>
    /// M7: Whitespace within sequence lines is ignored, including internal whitespace.
    /// Evidence: Wikipedia - "Anything other than a valid character would be ignored (including spaces, tabulators)"
    /// </summary>
    [Test]
    public void Parse_WhitespaceInSequence_IgnoresWhitespace()
    {
        const string fasta = ">seq1\nAT GC\nGG\tCC";

        var entries = FastaParser.Parse(fasta).ToList();

        Assert.That(entries[0].Sequence.Sequence, Is.EqualTo("ATGCGGCC"));
    }

    /// <summary>
    /// M13: Leading and trailing whitespace in sequence lines is trimmed.
    /// Evidence: NCBI/Wikipedia - whitespace handling
    /// </summary>
    [Test]
    public void Parse_LeadingTrailingWhitespaceInSequence_Trimmed()
    {
        const string fasta = ">seq1\n   AAAA   \n   TTTT   ";

        var entries = FastaParser.Parse(fasta).ToList();

        Assert.That(entries[0].Sequence.Sequence, Is.EqualTo("AAAATTTT"));
    }

    /// <summary>
    /// CRLF line endings are tolerated; no stray carriage return leaks into the sequence.
    /// Evidence: FASTA parsers must tolerate both LF and CRLF line endings (Windows/Unix).
    /// </summary>
    [Test]
    public void Parse_CrlfLineEndings_NoCarriageReturnInSequence()
    {
        const string fasta = ">seq1 desc here\r\nACGT\r\nTTGG\r\n>seq2\r\nGGCC\r\n";

        var entries = FastaParser.Parse(fasta).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(entries, Has.Count.EqualTo(2));
            Assert.That(entries[0].Id, Is.EqualTo("seq1"));
            Assert.That(entries[0].Description, Is.EqualTo("desc here"));
            Assert.That(entries[0].Sequence.Sequence, Is.EqualTo("ACGTTTGG"));
            Assert.That(entries[0].Sequence.Sequence, Does.Not.Contain("\r"));
            Assert.That(entries[1].Id, Is.EqualTo("seq2"));
            Assert.That(entries[1].Sequence.Sequence, Is.EqualTo("GGCC"));
        });
    }

    /// <summary>
    /// S5: Blank lines in input are skipped.
    /// Evidence: Common real-world data contains extra blank lines
    /// </summary>
    [Test]
    public void Parse_BlankLinesInInput_SkipsBlankLines()
    {
        const string fasta = ">seq1\nATGC\n\n\n>seq2\nGGCC\n\n";

        var entries = FastaParser.Parse(fasta).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(entries, Has.Count.EqualTo(2));
            Assert.That(entries[0].Sequence.Sequence, Is.EqualTo("ATGC"));
            Assert.That(entries[1].Sequence.Sequence, Is.EqualTo("GGCC"));
        });
    }

    /// <summary>
    /// A title line without sequence lines is a record with an empty sequence.
    /// Biopython 1.89 <c>SeqIO.parse(">empty_seq\n>has_seq\nATGC", "fasta")</c> →
    /// [("empty_seq", ""), ("has_seq", "ATGC")].
    /// </summary>
    [Test]
    public void Parse_HeaderWithoutSequence_YieldsEmptyRecord()
    {
        const string fasta = ">empty_seq\n>has_seq\nATGC";

        var entries = FastaParser.Parse(fasta).ToList();

        Assert.That(entries.Select(e => (e.Id, e.Sequence.Sequence)),
            Is.EqualTo(new[] { ("empty_seq", ""), ("has_seq", "ATGC") }));
    }

    /// <summary>
    /// Biopython 1.89: ">a\n>b d\nAC\n>\n" → (a, a, ''), (b, "b d", AC), ('', '', '').
    /// </summary>
    [Test]
    public void Parse_HeaderOnlyAndEmptyTitle_MatchBiopython()
    {
        const string fasta = ">a\n>b d\nAC\n>\n";

        var records = FastaParser.Parse(fasta, SequenceAlphabet.Any).ToList();

        Assert.That(records.Select(r => (r.Id, r.Header, r.Sequence)),
            Is.EqualTo(new[] { ("a", "a", ""), ("b", "b d", "AC"), ("", "", "") }));
    }

    /// <summary>
    /// Empty records round-trip: Biopython FastaWriter writes ">a\n" (wrapped) and ">a\n\n" (wrap=0).
    /// </summary>
    [Test]
    public void ToFasta_EmptySequence_MatchesBiopythonWriter()
    {
        var entry = new FastaEntry("a", null, new DnaSequence(""));

        Assert.Multiple(() =>
        {
            Assert.That(FastaParser.ToFasta(new[] { entry }), Is.EqualTo(">a\n"));
            Assert.That(FastaParser.ToFasta(new[] { entry }, lineWidth: 0), Is.EqualTo(">a\n\n"));
        });
    }

    /// <summary>
    /// PreserveCase keeps soft-masking (Biopython keeps the letters as written); validation stays
    /// case-insensitive and the default path still upper-cases.
    /// </summary>
    [Test]
    public void Parse_PreserveCase_KeepsSoftMasking()
    {
        const string fasta = ">s\nacgtNNac\nGGtt\n";
        var options = new FastaReadOptions { Alphabet = SequenceAlphabet.IupacNucleotide, PreserveCase = true };

        Assert.Multiple(() =>
        {
            Assert.That(FastaParser.Parse(fasta, options).Single().Sequence, Is.EqualTo("acgtNNacGGtt"));
            Assert.That(FastaParser.Parse(fasta, SequenceAlphabet.IupacNucleotide).Single().Sequence,
                Is.EqualTo("ACGTNNACGGTT"));
            Assert.Throws<ArgumentException>(() => FastaParser.Parse(">s\nacje\n",
                options).ToList());
        });
    }

    /// <summary>
    /// fasta36 <c>agetlib</c> (src/nmgetlib.c): the first line beginning with '&gt;' or ';' is the title of
    /// the first record; later ';' lines are comments. Example: the Pearson-format "LCBO" record.
    /// </summary>
    [Test]
    public async Task Parse_LegacySemicolonTitle_FollowsAgetlib()
    {
        const string fasta = ";LCBO - Prolactin precursor - Bovine\n; a sample sequence\nMDSKGSSQKG\nSRLLLL*\n>next\nMKV\n";
        var options = new FastaReadOptions { Alphabet = SequenceAlphabet.Protein, LegacySemicolonTitle = true };
        var expected = new[]
        {
            ("LCBO", "- Prolactin precursor - Bovine", "MDSKGSSQKGSRLLLL*"),
            ("next", (string?)null, "MKV"),
        };

        var fromString = FastaParser.Parse(fasta, options).Select(r => (r.Id, r.Description, r.Sequence)).ToList();
        string path = Path.GetTempFileName();
        try
        {
            File.WriteAllText(path, fasta);
            var fromFile = FastaParser.ParseFile(path, options).Select(r => (r.Id, r.Description, r.Sequence)).ToList();
            var fromAsync = new List<(string, string?, string)>();
            await foreach (var r in FastaParser.ParseFileAsync(path, options))
                fromAsync.Add((r.Id, r.Description, r.Sequence));

            Assert.Multiple(() =>
            {
                Assert.That(fromString, Is.EqualTo(expected));
                Assert.That(fromFile, Is.EqualTo(expected));
                Assert.That(fromAsync, Is.EqualTo(expected));
                // Default: ';' lines are comments, text before the first '>' is ignored.
                Assert.That(FastaParser.Parse(fasta, SequenceAlphabet.Protein).Select(r => r.Id),
                    Is.EqualTo(new[] { "next" }));
            });
        }
        finally { File.Delete(path); }
    }

    #endregion

    #region ToFasta - Output Formatting

    /// <summary>
    /// M8: Single entry formats correctly with header and sequence.
    /// Evidence: Wikipedia/NCBI FASTA format specification
    /// </summary>
    [Test]
    public void ToFasta_SingleEntry_FormatsCorrectly()
    {
        var entry = new FastaEntry("seq1", "Test description", new DnaSequence("ACGTACGT"));

        string fasta = FastaParser.ToFasta(new[] { entry }, lineWidth: 80);
        var lines = fasta.Split('\n')
            .Select(l => l.TrimEnd('\r'))
            .Where(l => !string.IsNullOrWhiteSpace(l))
            .ToArray();

        Assert.Multiple(() =>
        {
            Assert.That(lines, Has.Length.EqualTo(2));
            Assert.That(lines[0], Is.EqualTo(">seq1 Test description"));
            Assert.That(lines[1], Is.EqualTo("ACGTACGT"));
        });
    }

    /// <summary>
    /// M9: Long sequence is wrapped at specified line width.
    /// Evidence: Wikipedia - "typically no more than 80 characters in length"
    /// </summary>
    [Test]
    public void ToFasta_LongSequence_WrapsAtLineWidth()
    {
        var seq = new DnaSequence(new string('A', 100));
        var entry = new FastaEntry("long", null, seq);

        string fasta = FastaParser.ToFasta(new[] { entry }, lineWidth: 80);
        var lines = fasta.Split('\n')
            .Where(l => !l.StartsWith('>') && !string.IsNullOrWhiteSpace(l))
            .ToList();

        Assert.Multiple(() =>
        {
            Assert.That(lines, Has.Count.EqualTo(2));
            Assert.That(lines[0].Trim().Length, Is.EqualTo(80));
            Assert.That(lines[1].Trim().Length, Is.EqualTo(20));
        });
    }

    /// <summary>
    /// M10: Entry without description omits description from header.
    /// </summary>
    [Test]
    public void ToFasta_NoDescription_OmitsDescription()
    {
        var entry = new FastaEntry("seq1", null, new DnaSequence("ATGC"));

        string fasta = FastaParser.ToFasta(new[] { entry });
        var lines = fasta.Split('\n').Select(l => l.TrimEnd('\r')).ToArray();

        Assert.Multiple(() =>
        {
            Assert.That(lines[0], Is.EqualTo(">seq1"));
            Assert.That(lines[0], Does.Not.Contain(" "));
        });
    }

    /// <summary>
    /// S1: Custom line width wraps correctly.
    /// </summary>
    [Test]
    public void ToFasta_CustomLineWidth_WrapsCorrectly()
    {
        var seq = new DnaSequence(new string('G', 50));
        var entry = new FastaEntry("test", null, seq);

        string fasta = FastaParser.ToFasta(new[] { entry }, lineWidth: 20);
        var seqLines = fasta.Split('\n')
            .Select(l => l.TrimEnd('\r'))
            .Where(l => !l.StartsWith('>') && !string.IsNullOrWhiteSpace(l))
            .ToList();

        Assert.Multiple(() =>
        {
            Assert.That(seqLines, Has.Count.EqualTo(3)); // 20 + 20 + 10
            Assert.That(seqLines[0].Length, Is.EqualTo(20));
            Assert.That(seqLines[1].Length, Is.EqualTo(20));
            Assert.That(seqLines[2].Length, Is.EqualTo(10));
        });
    }

    /// <summary>
    /// S2: Multiple entries format as valid multi-FASTA with correct structure.
    /// Evidence: Wikipedia - "A multiple-sequence FASTA format would be obtained by concatenating several single-sequence FASTA files"
    /// </summary>
    [Test]
    public void ToFasta_MultipleEntries_FormatsAll()
    {
        var entries = new[]
        {
            new FastaEntry("seq1", "First", new DnaSequence("AAAA")),
            new FastaEntry("seq2", "Second", new DnaSequence("CCCC"))
        };

        string fasta = FastaParser.ToFasta(entries);
        var lines = fasta.Split('\n')
            .Select(l => l.TrimEnd('\r'))
            .Where(l => !string.IsNullOrWhiteSpace(l))
            .ToArray();

        Assert.Multiple(() =>
        {
            Assert.That(lines, Has.Length.EqualTo(4));
            Assert.That(lines[0], Is.EqualTo(">seq1 First"));
            Assert.That(lines[1], Is.EqualTo("AAAA"));
            Assert.That(lines[2], Is.EqualTo(">seq2 Second"));
            Assert.That(lines[3], Is.EqualTo("CCCC"));
        });
    }

    #endregion

    #region Round Trip Integrity

    /// <summary>
    /// M11: Parse → Format → Parse preserves all data.
    /// </summary>
    [Test]
    public void RoundTrip_ParseAndFormat_PreservesData()
    {
        const string original = ">seq1 Description here\nACGTACGTACGTACGT\n>seq2 Another one\nTTTTCCCCGGGGAAAA";

        var entries = FastaParser.Parse(original).ToList();
        string written = FastaParser.ToFasta(entries);
        var reparsed = FastaParser.Parse(written).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(reparsed, Has.Count.EqualTo(entries.Count));
            Assert.That(reparsed[0].Id, Is.EqualTo(entries[0].Id));
            Assert.That(reparsed[0].Description, Is.EqualTo(entries[0].Description));
            Assert.That(reparsed[0].Sequence.Sequence, Is.EqualTo(entries[0].Sequence.Sequence));
            Assert.That(reparsed[1].Id, Is.EqualTo(entries[1].Id));
            Assert.That(reparsed[1].Description, Is.EqualTo(entries[1].Description));
            Assert.That(reparsed[1].Sequence.Sequence, Is.EqualTo(entries[1].Sequence.Sequence));
        });
    }

    /// <summary>
    /// Round trip with special characters in header.
    /// </summary>
    [Test]
    public void RoundTrip_SpecialCharsInHeader_PreservesData()
    {
        const string original = ">gi|12345|ref|NM_001.1| Homo sapiens\nATGCATGC";

        var entries = FastaParser.Parse(original).ToList();
        string written = FastaParser.ToFasta(entries);
        var reparsed = FastaParser.Parse(written).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(reparsed[0].Id, Is.EqualTo(entries[0].Id));
            Assert.That(reparsed[0].Description, Is.EqualTo(entries[0].Description));
        });
    }

    #endregion

    #region File I/O

    /// <summary>
    /// S3: ParseFile reads FASTA file correctly.
    /// </summary>
    [Test]
    public void ParseFile_ValidFile_ReturnsEntries()
    {
        var tempFile = Path.GetTempFileName();
        try
        {
            File.WriteAllText(tempFile, ">seq1 Test\nATGCATGC\n>seq2\nGGGGCCCC");

            var entries = FastaParser.ParseFile(tempFile).ToList();

            Assert.Multiple(() =>
            {
                Assert.That(entries, Has.Count.EqualTo(2));
                Assert.That(entries[0].Id, Is.EqualTo("seq1"));
                Assert.That(entries[0].Sequence.Sequence, Is.EqualTo("ATGCATGC"));
                Assert.That(entries[1].Id, Is.EqualTo("seq2"));
                Assert.That(entries[1].Sequence.Sequence, Is.EqualTo("GGGGCCCC"));
            });
        }
        finally
        {
            if (File.Exists(tempFile)) File.Delete(tempFile);
        }
    }

    /// <summary>
    /// S4: WriteFile creates valid FASTA file with exact content.
    /// Verified by reading back and checking exact lines.
    /// </summary>
    [Test]
    public void WriteFile_ValidEntries_CreatesFile()
    {
        var tempFile = Path.GetTempFileName();
        try
        {
            var entries = new[]
            {
                new FastaEntry("seq1", "Test", new DnaSequence("ATGCATGC"))
            };

            FastaParser.WriteFile(tempFile, entries, lineWidth: 80);

            var lines = File.ReadAllLines(tempFile)
                .Where(l => !string.IsNullOrWhiteSpace(l))
                .ToArray();

            Assert.Multiple(() =>
            {
                Assert.That(lines, Has.Length.EqualTo(2));
                Assert.That(lines[0], Is.EqualTo(">seq1 Test"));
                Assert.That(lines[1], Is.EqualTo("ATGCATGC"));
            });
        }
        finally
        {
            if (File.Exists(tempFile)) File.Delete(tempFile);
        }
    }

    /// <summary>
    /// C1: ParseFileAsync reads file asynchronously.
    /// </summary>
    [Test]
    public async System.Threading.Tasks.Task ParseFileAsync_ValidFile_ReturnsEntries()
    {
        var tempFile = Path.GetTempFileName();
        try
        {
            await File.WriteAllTextAsync(tempFile, ">seq1 Async test\nATGCGGCC");

            var entries = new System.Collections.Generic.List<FastaEntry>();
            await foreach (var entry in FastaParser.ParseFileAsync(tempFile))
            {
                entries.Add(entry);
            }

            Assert.Multiple(() =>
            {
                Assert.That(entries, Has.Count.EqualTo(1));
                Assert.That(entries[0].Id, Is.EqualTo("seq1"));
                Assert.That(entries[0].Sequence.Sequence, Is.EqualTo("ATGCGGCC"));
            });
        }
        finally
        {
            if (File.Exists(tempFile)) File.Delete(tempFile);
        }
    }

    #endregion

    #region Edge Cases

    /// <summary>
    /// C2: Very long sequence is handled correctly — length and content preserved.
    /// </summary>
    [Test]
    public void Parse_VeryLongSequence_HandlesCorrectly()
    {
        var longSeq = new string('A', 10000);
        var fasta = $">long_seq\n{longSeq}";

        var entries = FastaParser.Parse(fasta).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(entries[0].Id, Is.EqualTo("long_seq"));
            Assert.That(entries[0].Sequence.Sequence.Length, Is.EqualTo(10000));
            Assert.That(entries[0].Sequence.Sequence, Is.EqualTo(longSeq));
        });
    }

    /// <summary>
    /// Lowercase sequence is normalized to uppercase during parsing.
    /// Evidence: Wikipedia/NCBI - "lower-case letters are accepted and are mapped into upper-case"
    /// </summary>
    [Test]
    public void Parse_LowercaseSequence_NormalizedToUppercase()
    {
        const string fasta = ">seq1\nacgtacgt";

        var entries = FastaParser.Parse(fasta).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(entries, Has.Count.EqualTo(1));
            Assert.That(entries[0].Sequence.Sequence, Is.EqualTo("ACGTACGT"));
        });
    }

    /// <summary>
    /// Tab delimiter in header separates ID and description.
    /// </summary>
    [Test]
    public void Parse_TabInHeader_SeparatesIdAndDescription()
    {
        const string fasta = ">seq1\tDescription with tab\nATGC";

        var entries = FastaParser.Parse(fasta).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(entries[0].Id, Is.EqualTo("seq1"));
            Assert.That(entries[0].Description, Is.EqualTo("Description with tab"));
        });
    }

    /// <summary>
    /// Sequence exactly at line width boundary wraps correctly.
    /// </summary>
    [Test]
    public void ToFasta_SequenceExactlyLineWidth_NoExtraLine()
    {
        var seq = new DnaSequence(new string('T', 80));
        var entry = new FastaEntry("exact", null, seq);

        string fasta = FastaParser.ToFasta(new[] { entry }, lineWidth: 80);
        var seqLines = fasta.Split('\n')
            .Select(l => l.TrimEnd('\r'))
            .Where(l => !l.StartsWith('>') && !string.IsNullOrWhiteSpace(l))
            .ToList();

        Assert.That(seqLines, Has.Count.EqualTo(1));
        Assert.That(seqLines[0].Length, Is.EqualTo(80));
    }

    /// <summary>
    /// C3: Line width of 1 wraps every character onto its own line.
    /// </summary>
    [Test]
    public void ToFasta_LineWidthOne_WrapsEveryChar()
    {
        var entry = new FastaEntry("tiny", null, new DnaSequence("ACGT"));

        string fasta = FastaParser.ToFasta(new[] { entry }, lineWidth: 1);
        var seqLines = fasta.Split('\n')
            .Select(l => l.TrimEnd('\r'))
            .Where(l => !l.StartsWith('>') && !string.IsNullOrWhiteSpace(l))
            .ToList();

        Assert.Multiple(() =>
        {
            Assert.That(seqLines, Has.Count.EqualTo(4));
            Assert.That(seqLines[0], Is.EqualTo("A"));
            Assert.That(seqLines[1], Is.EqualTo("C"));
            Assert.That(seqLines[2], Is.EqualTo("G"));
            Assert.That(seqLines[3], Is.EqualTo("T"));
        });
    }

    #endregion

    #region Review 2026-09 — sourced fixes (Biopython 1.88 / fasta36 cross-checks)

    /// <summary>
    /// lineWidth = 0 previously looped forever (step 0). Biopython 1.88 <c>FastaWriter(wrap=0)</c>
    /// ("Use zero (or None) for no line wrapping") writes the whole sequence on one line:
    /// SeqRecord("ACGTACGTAC", id="s1", description="demo") → ">s1 demo\nACGTACGTAC\n".
    /// </summary>
    [Test]
    [CancelAfter(5000)]
    public void ToFasta_LineWidthZero_WritesUnwrappedSequence()
    {
        var entries = new[] { new FastaEntry("s1", "demo", new DnaSequence("ACGTACGTAC")) };

        Assert.That(FastaParser.ToFasta(entries, lineWidth: 0), Is.EqualTo(">s1 demo\nACGTACGTAC\n"));
    }

    /// <summary>
    /// Negative widths are invalid (Biopython FastaWriter raises ValueError for wrap=-1);
    /// previously <c>AsSpan</c> threw an unrelated ArgumentOutOfRange from inside the loop.
    /// </summary>
    [Test]
    public void ToFasta_NegativeLineWidth_ThrowsArgumentOutOfRange()
    {
        var entries = new[] { new FastaEntry("s1", null, new DnaSequence("ACGT")) };

        var ex = Assert.Throws<ArgumentOutOfRangeException>(() => FastaParser.ToFasta(entries, lineWidth: -1));
        Assert.That(ex!.ParamName, Is.EqualTo("lineWidth"));
    }

    /// <summary>
    /// ';' lines are comments in the original Pearson FASTA format (fasta36 src/nmgetlib.c agetlib:
    /// <c>if (*seqb==';') ... continue;</c>). Biopython 1.88 SeqIO "fasta-pearson" on
    /// ">s1 desc\n;comment line\nACGT\n;another\nGGCC\n>s2\n;c\nTTAA\n" →
    /// [("s1","ACGTGGCC"), ("s2","TTAA")]. Previously the default parser threw on ';'.
    /// </summary>
    [Test]
    public void Parse_SemicolonCommentLines_AreIgnored()
    {
        const string fasta = ">s1 desc\n;comment line\nACGT\n;another\nGGCC\n>s2\n;c\nTTAA\n";

        var entries = FastaParser.Parse(fasta).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(entries.Select(e => e.Id), Is.EqualTo(new[] { "s1", "s2" }));
            Assert.That(entries[0].Description, Is.EqualTo("desc"));
            Assert.That(entries[0].Sequence.Sequence, Is.EqualTo("ACGTGGCC"));
            Assert.That(entries[1].Sequence.Sequence, Is.EqualTo("TTAA"));
        });
    }

    /// <summary>
    /// Leading ';' comments before the first record (Biopython "fasta-pearson":
    /// ";leading comment\n;more\n>s1 d\nAC\n" → [("s1", "s1 d", "AC")]).
    /// </summary>
    [Test]
    public void Parse_LeadingSemicolonComments_AreIgnored()
    {
        var entries = FastaParser.Parse(";leading comment\n;more\n>s1 d\nAC\n").ToList();

        Assert.Multiple(() =>
        {
            Assert.That(entries, Has.Count.EqualTo(1));
            Assert.That(entries[0].Id, Is.EqualTo("s1"));
            Assert.That(entries[0].Description, Is.EqualTo("d"));
            Assert.That(entries[0].Sequence.Sequence, Is.EqualTo("AC"));
        });
    }

    /// <summary>
    /// Comment handling is shared by the alphabet overloads and the async file path (single
    /// state machine). CRLF variant; Biopython "fasta-pearson" → [("s1","ACGTGGCC"), ("s2","TTAA")].
    /// </summary>
    [Test]
    public async System.Threading.Tasks.Task ParseFileAsync_And_AlphabetOverload_IgnoreCommentLines()
    {
        const string fasta = ">s1 desc\r\n;comment line\r\nACGT\r\n;another\r\nGGCC\r\n>s2\r\n;c\r\nTTAA\r\n";
        var tempFile = Path.GetTempFileName();
        try
        {
            await File.WriteAllTextAsync(tempFile, fasta);

            var asyncEntries = new System.Collections.Generic.List<FastaEntry>();
            await foreach (var e in FastaParser.ParseFileAsync(tempFile))
                asyncEntries.Add(e);
            var asyncRecords = new System.Collections.Generic.List<FastaRecord>();
            await foreach (var r in FastaParser.ParseFileAsync(tempFile, SequenceAlphabet.IupacNucleotide))
                asyncRecords.Add(r);
            var typed = FastaParser.Parse(fasta, SequenceAlphabet.StrictDna).ToList();

            Assert.Multiple(() =>
            {
                Assert.That(asyncEntries.Select(e => e.Sequence.Sequence), Is.EqualTo(new[] { "ACGTGGCC", "TTAA" }));
                Assert.That(asyncRecords.Select(r => r.Sequence), Is.EqualTo(new[] { "ACGTGGCC", "TTAA" }));
                Assert.That(typed.Select(r => r.Sequence), Is.EqualTo(new[] { "ACGTGGCC", "TTAA" }));
            });
        }
        finally
        {
            if (File.Exists(tempFile)) File.Delete(tempFile);
        }
    }

    /// <summary>
    /// id = first whitespace-delimited word for ANY whitespace (Biopython <c>title.split(None, 1)[0]</c>):
    /// ">s1\u000Bdesc" → id "s1"; ">s1\u00A0desc x" → id "s1". Previously only ' '/'\t' split.
    /// </summary>
    [TestCase("s1\u000Bdesc", "desc")]
    [TestCase("s1\u00A0desc x", "desc x")]
    public void Parse_HeaderSplitOnAnyWhitespace_MatchesBiopythonId(string title, string expectedDescription)
    {
        var entry = FastaParser.Parse(">" + title + "\nAC\n").Single();

        Assert.Multiple(() =>
        {
            Assert.That(entry.Id, Is.EqualTo("s1"));
            Assert.That(entry.Description, Is.EqualTo(expectedDescription));
        });
    }

    /// <summary>
    /// Serialization of alphabet-typed records (previously "not implemented"). Layout matches
    /// Biopython 1.88 FastaWriter(wrap=4) on ">p1 prot\nmwyx\nBZJUO*\n" →
    /// ">p1 prot\nmwyx\nBZJU\nO*\n" (Seqeron additionally uppercases on parse, per NCBI/Wikipedia).
    /// </summary>
    [Test]
    public void ToFasta_FastaRecords_Protein_WrapsLikeBiopython()
    {
        var records = FastaParser.Parse(">p1 prot\nmwyx\nBZJUO*\n", SequenceAlphabet.Protein).ToList();

        string fasta = FastaParser.ToFasta(records, lineWidth: 4);

        Assert.Multiple(() =>
        {
            Assert.That(fasta, Is.EqualTo(">p1 prot\nMWYX\nBZJU\nO*\n"));
            var reparsed = FastaParser.Parse(fasta, SequenceAlphabet.Protein).Single();
            Assert.That(reparsed.Sequence, Is.EqualTo("MWYXBZJUO*"));
            Assert.That(reparsed.Header, Is.EqualTo("p1 prot"));
        });
    }

    /// <summary>WriteFile overload for FastaRecord writes exactly ToFasta output.</summary>
    [Test]
    public void WriteFile_FastaRecords_WritesToFastaOutput()
    {
        var records = new[] { new FastaRecord("r1", "rna", "AUGCAUGC", SequenceAlphabet.Rna) };
        var tempFile = Path.GetTempFileName();
        try
        {
            FastaParser.WriteFile(tempFile, records, lineWidth: 0);

            Assert.That(File.ReadAllText(tempFile), Is.EqualTo(">r1 rna\nAUGCAUGC\n"));
        }
        finally
        {
            if (File.Exists(tempFile)) File.Delete(tempFile);
        }
    }

    #endregion
}
