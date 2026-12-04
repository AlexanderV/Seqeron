using System.Text;
using SuffixTree.Esa.External;

namespace SuffixTree.Esa.Tests.Ingest;

/// <summary>
/// The FASTA reader of work package S2.11 (ADR-005 section 7.2) against the reference parser of the tests, and the rulings of the package one by one. Tests (a) and (b) of the brief: the corpus, equal cleaned text, equal table, equal error line and offset, at every size of
/// piece from 1 to 17 bytes (every CRLF, every header, every blank line, every byte order mark is cut by a border of a piece somewhere), at every single cut of every small file, and in one piece.
/// </summary>
[TestFixture]
public sealed class FastaReaderTests
{
    private static byte[] B(string latin1) => Encoding.Latin1.GetBytes(latin1);

    private static FastaParse Run(string latin1, FastaOptions? options = null, int piece = 1 << 20) => FastaRun.Parse(B(latin1), options ?? new FastaOptions(), Math.Max(1, Math.Min(piece, latin1.Length)));

    private static string TextOf(FastaParse p) => Encoding.Latin1.GetString(p.Text);

    // ------------------------------------------------------------------------------------------------ the corpus against the reference

    [TestCaseSource(typeof(FastaCorpus), nameof(FastaCorpus.Cases))]
    public void TheReader_EqualsTheReferenceParser_OnTheWholeInput(byte[] file, FastaOptions options)
    {
        FastaParse expected = FastaReference.Parse(file, options);
        FastaParse actual = FastaRun.Parse(file, options, Math.Max(1, file.Length));
        Assert.That(actual.Difference(expected), Is.Null);
    }

    [TestCaseSource(typeof(FastaCorpus), nameof(FastaCorpus.Cases))]
    public void TheReader_GivesTheSameAtEverySizeOfPiece_From1To17Bytes(byte[] file, FastaOptions options)
    {
        FastaParse expected = FastaReference.Parse(file, options);
        for (int piece = 1; piece <= 17; piece++)
        {
            FastaParse actual = FastaRun.Parse(file, options, piece);
            Assert.That(actual.Difference(expected), Is.Null, $"pieces of {piece} bytes");
        }
        foreach (int piece in new[] { 64, 4093, 1 << 20 })
        {
            FastaParse actual = FastaRun.Parse(file, options, piece);
            Assert.That(actual.Difference(expected), Is.Null, $"pieces of {piece} bytes");
        }
    }

    [Test]
    public void TheReader_GivesTheSameAtEverySingleCut_OfEverySmallFile()
    {
        int files = 0;
        foreach ((string name, byte[] file) in FastaCorpus.Files)
        {
            if (file.Length > 600) continue;
            files++;
            foreach ((string label, FastaOptions options) in FastaCorpus.OptionSets)
            {
                FastaParse expected = FastaReference.Parse(file, options);
                for (int cut = 1; cut < file.Length; cut++)
                {
                    FastaParse actual = FastaRun.ParseCut(file, options, cut);
                    Assert.That(actual.Difference(expected), Is.Null, $"{name} / {label}, cut at {cut}");
                }
            }
        }
        Assert.That(files, Is.GreaterThan(60));
    }

    [Test]
    public void TheReader_GivesTheSameAtEveryPairOfCuts_OfTheFilesThatHaveLineEndsAndHeaders()
    {
        foreach (string name in new[] { "mixed-eol", "blank-lines-crlf", "bom-crlf", "empty-records", "lone-cr-at-a-line-start", "cr-cr-lf" })
        {
            byte[] file = FastaCorpus.Files.First(f => f.Name == name).Bytes;
            foreach ((string label, FastaOptions options) in FastaCorpus.OptionSets)
            {
                FastaParse expected = FastaReference.Parse(file, options);
                for (int a = 1; a < file.Length; a++)
                {
                    for (int b = a + 1; b < file.Length; b++)
                    {
                        Assert.That(FastaRun.ParseCut(file, options, a, b).Difference(expected), Is.Null, $"{name} / {label}, cuts at {a} and {b}");
                    }
                }
            }
        }
    }

    // ------------------------------------------------------------------------------------------------ the reference is not trusted: hand-computed errors

    public static IEnumerable<TestCaseData> PinnedErrors()
    {
        (string File, string Option, string? Kind, long Line, long Offset)[] table =
        [
            ("lone-cr-in-a-sequence-line", "default", "LoneCr", 2, 5),
            ("lone-cr-at-the-end", "default", "LoneCr", 2, 7),
            ("lone-cr-in-a-header", "default", "LoneCr", 1, 2),
            ("lone-cr-at-a-line-start", "default", "LoneCr", 2, 3),
            ("cr-cr-lf", "default", "LoneCr", 2, 7),
            ("cr-after-a-space", "default", "ControlByte", 2, 5),
            ("cr-at-the-end-of-a-header", "default", "LoneCr", 2, 5),
            ("only-cr", "default", "LoneCr", 1, 0),
            ("comment-line", "default", "Comment", 2, 3),
            ("comment-first", "default", "Comment", 1, 0),
            ("comment-after-first-record", "default", "Comment", 4, 9),
            ("comment-after-first-record", "first", null, 0, 0),
            ("sequence-before-header", "default", "SequenceBeforeHeader", 1, 0),
            ("sequence-after-blank-lines", "default", "SequenceBeforeHeader", 3, 3),
            ("bom-partial", "default", "SequenceBeforeHeader", 1, 0),
            ("bom-partial-1", "default", "SequenceBeforeHeader", 1, 0),
            ("bom-twice", "default", "SequenceBeforeHeader", 1, 3),
            ("space-in-a-line", "default", "ControlByte", 2, 5),
            ("tab-in-a-line", "default", "ControlByte", 2, 5),
            ("trailing-space", "default", "ControlByte", 2, 7),
            ("leading-space", "default", "ControlByte", 2, 3),
            ("control-byte", "default", "ControlByte", 2, 5),
            ("nul-byte", "default", "ControlByte", 2, 5),
            ("del-byte", "default", "ControlByte", 2, 5),
            ("vertical-tab", "default", "ControlByte", 2, 5),
            ("invalid-utf8-name", "default", "NameNotUtf8", 1, 4),
            ("truncated-utf8-name", "default", "NameNotUtf8", 1, 3),
            ("truncated-utf8-name-at-eof", "default", "NameNotUtf8", 1, 3),
            ("overlong-utf8-name", "default", "NameNotUtf8", 1, 2),
            ("surrogate-utf8-name", "default", "NameNotUtf8", 1, 2),
            ("above-10ffff-utf8-name", "default", "NameNotUtf8", 1, 2),
            ("continuation-byte-name", "default", "NameNotUtf8", 1, 2),
            ("too-long-name", "default", "NameTooLong", 1, 0),
            ("too-long-name-with-cr", "default", "LoneCr", 1, FastaReaderLimits.MaxName + 2),
            ("too-long-invalid-utf8-name", "default", "NameTooLong", 1, 0),
            ("second-header-has-bad-name", "default", "NameNotUtf8", 3, 8),
            ("second-header-has-bad-name", "first", null, 0, 0),
            ("second-record-has-a-space", "default", "ControlByte", 4, 10),
            ("second-record-has-a-space", "first", null, 0, 0),
            ("first-record-ok-then-garbage", "default", "ControlByte", 4, 10),
            ("first-record-ok-then-garbage", "first", null, 0, 0),
            ("high-bytes", "reject", "NotNucleotide", 2, 5),
            ("n-lowercase", "reject", "NotNucleotide", 2, 7),
            ("n-lowercase", "nofold-reject-first", "NotNucleotide", 2, 7),
            ("n-in-the-middle", "reject", "NotNucleotide", 2, 5),
            ("record-of-n", "reject", "NotNucleotide", 2, 3),
            ("iupac", "reject", "NotNucleotide", 2, 7),
            ("bom-in-a-sequence-line", "reject", "NotNucleotide", 2, 5),
            ("lowercase", "nofold-reject-first", "NotNucleotide", 2, 6),
            ("lowercase", "reject", "NotNucleotide", 2, 10),
            ("star-dash", "reject", "NotNucleotide", 2, 5),
        ];
        foreach ((string file, string option, string? kind, long line, long offset) in table)
        {
            yield return new TestCaseData(file, option, kind, line, offset).SetName($"{file}__{option}");
        }
    }

    [TestCaseSource(nameof(PinnedErrors))]
    public void TheErrors_OfTheCorpus_AreTheOnesThatWereComputedByHand_ByTheReaderAndTheReference(string file, string option, string? kind, long line, long offset)
    {
        FastaErrorInfo? expected = kind is null ? null : new FastaErrorInfo(Enum.Parse<FastaError>(kind), line, offset);
        byte[] bytes = FastaCorpus.Files.First(f => f.Name == file).Bytes;
        FastaOptions options = FastaCorpus.OptionSets.First(o => o.Label == option).Options;
        Assert.That(FastaReference.Parse(bytes, options).Error, Is.EqualTo(expected), "the reference");
        Assert.That(FastaRun.Parse(bytes, options, Math.Max(1, bytes.Length)).Error, Is.EqualTo(expected), "the reader");
        Assert.That(FastaRun.Parse(bytes, options, 1).Error, Is.EqualTo(expected), "the reader, one byte at a time");
    }

    [Test]
    public void TheMessage_NamesTheLine_AndTheByteOffset()
    {
        var sink = new RecordingSink();
        var reader = new FastaReader(new FastaOptions(), sink);
        InvalidDataException e = Assert.Throws<InvalidDataException>(() => reader.Feed(B(">a\nACGT\nAC GT\n")))!;
        Assert.That(e.Message, Does.Contain("line 3").And.Contain("offset 10"));
        Assert.That(FastaFailure.Of(e), Is.EqualTo(new FastaErrorInfo(FastaError.ControlByte, 3, 10)));
        Assert.That(e, Is.TypeOf<InvalidDataException>());
    }

    // ------------------------------------------------------------------------------------------------ ruling 1: terminators and the byte order mark

    [Test]
    public void Ruling1_LfAndCrLf_AreTerminators_AndMayBeMixedInOneFile()
    {
        FastaParse p = Run(">a\r\nAC\nGT\r\nTT\n>b\nCC\r\n");
        Assert.That(p.Error, Is.Null);
        Assert.That(TextOf(p), Is.EqualTo("ACGTTTCC"));
        Assert.That(p.Records.Select(r => (r.NameText, r.Start, r.Length)), Is.EqualTo(new[] { ("a", 0L, 6L), ("b", 6L, 2L) }));
    }

    [Test]
    public void Ruling1_TheLastLine_MayLackItsTerminator()
    {
        Assert.That(TextOf(Run(">a\nACGT")), Is.EqualTo("ACGT"));
        Assert.That(TextOf(Run(">a\r\nACGT")), Is.EqualTo("ACGT"));
        Assert.That(Run(">a\nAC\n>b").Records.Select(r => r.NameText), Is.EqualTo(new[] { "a", "b" }));
    }

    [Test]
    public void Ruling1_ACrThatIsNotFollowedByLf_IsAnError_Everywhere()
    {
        foreach (string input in new[] { ">a\nAC\rGT\n", ">a\nACGT\r", ">a\rb\nAC\n", ">a\n\rAC\n", ">a\nAC\r\rGT\n", ">a\n>b\r", "\r", "\rACGT", ">a\nAC\r" })
        {
            Assert.That(Run(input).Error?.Error, Is.EqualTo(FastaError.LoneCr), input.ReplaceLineEndings("|"));
            Assert.That(Run(input, piece: 1).Error?.Error, Is.EqualTo(FastaError.LoneCr), input.ReplaceLineEndings("|") + " one byte at a time");
        }
    }

    [Test]
    public void Ruling1_ACrThatEndsAPiece_WaitsForItsLf_AndIsAnErrorAtTheEndOfTheInput()
    {
        var sink = new RecordingSink();
        var reader = new FastaReader(new FastaOptions(), sink);
        Assert.That(reader.Feed(B(">a\nAC\r")), Is.True, "a CR at the end of a piece is not yet an error");
        Assert.That(reader.Feed(B("\nGT\n")), Is.True);
        reader.Finish();
        Assert.That(TextOf(sink.Result(null)), Is.EqualTo("ACGT"));

        var again = new FastaReader(new FastaOptions(), new RecordingSink());
        again.Feed(B(">a\nAC\r"));
        Assert.That(FastaFailure.Of(Assert.Throws<InvalidDataException>(again.Finish)!), Is.EqualTo(new FastaErrorInfo(FastaError.LoneCr, 2, 5)));
    }

    [Test]
    public void Ruling1_ABomAtOffset0_IsSkipped_AndCountsInTheOffsets()
    {
        FastaParse p = Run("ï»¿>a\nAC GT\n");
        Assert.That(p.Error, Is.EqualTo(new FastaErrorInfo(FastaError.ControlByte, 2, 8)));
        FastaParse ok = Run("ï»¿>a\nACGT\n");
        Assert.That((TextOf(ok), ok.Records.Single().NameText), Is.EqualTo(("ACGT", "a")));
        Assert.That(TextOf(Run("ï»¿\n\r\n>a\nACGT\n")), Is.EqualTo("ACGT"), "blank lines after the mark");
        Assert.That(Run("ï»¿").Error, Is.Null, "a mark and nothing else is an empty input");
    }

    [Test]
    public void Ruling1_ABomAnywhereElse_IsThreeOrdinaryBytes_ALetterEachInASequenceLine_AndPartOfTheNameInAHeader()
    {
        const string Bom = "ï»¿";
        FastaParse inLine = Run(">a\nAC" + Bom + "GT\n");
        Assert.That(TextOf(inLine), Is.EqualTo("AC" + Bom + "GT"), "bytes of 0x80 and above are letters (ruling 4)");
        Assert.That(Run(">a\nAC" + Bom + "GT\n", new FastaOptions { NPolicy = FastaNPolicy.Reject }).Error, Is.EqualTo(new FastaErrorInfo(FastaError.NotNucleotide, 2, 5)), "and an error under Reject");
        Assert.That(TextOf(Run(">a\nAC\n" + Bom + "GT\n")), Is.EqualTo("AC" + Bom + "GT"), "also at the start of a line");
        FastaParse inName = Run(">a" + Bom + "b\nAC\n");
        Assert.That(inName.Records.Single().Name, Is.EqualTo(B("a" + Bom + "b")), "U+FEFF is valid UTF-8 in a name");
        Assert.That(Run(Bom + Bom + ">a\nAC\n").Error, Is.EqualTo(new FastaErrorInfo(FastaError.SequenceBeforeHeader, 1, 3)), "a second mark is not skipped: it starts a sequence line before the first header");
    }

    // ------------------------------------------------------------------------------------------------ ruling 2: blank lines, headers, comments

    [Test]
    public void Ruling2_ABlankLine_IsSkippedAnywhere_AndAHeaderIsTheRestOfItsLine()
    {
        FastaParse p = Run("\n>a b \n\nAC\r\n\r\n\nGT\n>\n>>x\n\n");
        Assert.That(p.Error, Is.Null);
        Assert.That(TextOf(p), Is.EqualTo("ACGT"));
        Assert.That(p.Records.Select(r => (r.NameText, r.Start, r.Length)), Is.EqualTo(new[] { ("a b ", 0L, 4L), ("", 4L, 0L), (">x", 4L, 0L) }));
    }

    [Test]
    public void Ruling2_ALineOfSpaces_IsNotBlank_ItIsASequenceLineWithABadByte()
    {
        Assert.That(Run(">a\n  \nAC\n").Error, Is.EqualTo(new FastaErrorInfo(FastaError.ControlByte, 2, 3)));
    }

    [Test]
    public void Ruling2_ANameIsAnyValidUtf8_ItMayBeEmpty_AndKeepsItsBytesOneForOne()
    {
        FastaParse p = FastaRun.Parse(Encoding.UTF8.GetBytes(">séquence ✓ \U0001F9EC\u0000x\nAC\n>\nGT\n"), new FastaOptions(), 5);
        Assert.That(p.Error, Is.Null);
        Assert.That(p.Records[0].Name, Is.EqualTo(Encoding.UTF8.GetBytes("séquence ✓ \U0001F9EC\u0000x")));
        Assert.That(p.Records[1].Name, Is.Empty);
    }

    [Test]
    public void Ruling2_ANameOfExactlyTheLimit_IsAccepted_OneByteMore_IsRefusedByName()
    {
        byte[] at = [.. B(">"), .. Enumerable.Repeat((byte)'n', FastaReader.MaxNameBytes), .. B("\nAC\n")];
        byte[] over = [.. B(">"), .. Enumerable.Repeat((byte)'n', FastaReader.MaxNameBytes + 1), .. B("\nAC\n")];
        Assert.That(FastaReader.MaxNameBytes, Is.EqualTo(1 << 20));
        foreach (int piece in new[] { 1 << 20, 4093, 1000, 7 })
        {
            Assert.That(FastaRun.Parse(at, new FastaOptions(), piece).Records.Single().Name, Has.Length.EqualTo(FastaReader.MaxNameBytes), $"pieces of {piece}");
            Assert.That(FastaRun.Parse(over, new FastaOptions(), piece).Error, Is.EqualTo(new FastaErrorInfo(FastaError.NameTooLong, 1, 0)), $"pieces of {piece}");
        }
        Assert.That(FastaFailure.Of(Assert.Throws<InvalidDataException>(() => new FastaReader(new FastaOptions(), new RecordingSink()).Feed(over))!)!.Value.Error, Is.EqualTo(FastaError.NameTooLong));
    }

    [Test]
    public void Ruling2_AnInvalidNameInAHeader_IsRefusedWhetherOrNotTheTableIsKept()
    {
        byte[] file = B(">aÿ\nAC\n");
        Assert.That(FastaRun.Parse(file, new FastaOptions { RecordTable = false }, 3).Error, Is.EqualTo(new FastaErrorInfo(FastaError.NameNotUtf8, 1, 2)), "RecordTable is not the reader's business: the grammar is the same");
    }

    [Test]
    public void Ruling2_ALineThatStartsWithSemicolon_IsRefused_AtTheStartOfALineOnly()
    {
        Assert.That(Run(">a\n;x\nAC\n").Error, Is.EqualTo(new FastaErrorInfo(FastaError.Comment, 2, 3)));
        Assert.That(Run("\n\n;x\n").Error, Is.EqualTo(new FastaErrorInfo(FastaError.Comment, 3, 2)));
        Assert.That(TextOf(Run(">a;b\nAC;GT\n")), Is.EqualTo("AC;GT"), "a semicolon elsewhere is a letter in a sequence line and part of a name");
    }

    // ------------------------------------------------------------------------------------------------ ruling 3: sequence before the first header

    [Test]
    public void Ruling3_SequenceDataBeforeTheFirstHeader_IsRefused_AndTheErrorNamesTheLine()
    {
        Assert.That(Run("ACGT\n>a\nAC\n").Error, Is.EqualTo(new FastaErrorInfo(FastaError.SequenceBeforeHeader, 1, 0)));
        Assert.That(Run("\n\nAC\n>a\n").Error, Is.EqualTo(new FastaErrorInfo(FastaError.SequenceBeforeHeader, 3, 2)));
        Assert.That(Run("A").Error, Is.EqualTo(new FastaErrorInfo(FastaError.SequenceBeforeHeader, 1, 0)));
    }

    // ------------------------------------------------------------------------------------------------ ruling 4: the letters

    [Test]
    public void Ruling4_EveryByteOfASequenceLine_IsALetter_AfterTheFold()
    {
        FastaParse p = Run(">a\nacgtnACGTN*-.?Ã©\n");
        Assert.That(p.Error, Is.Null);
        Assert.That(TextOf(p), Is.EqualTo("ACGTNACGTN*-.?Ã©"), "a to z are folded, nothing else changes: bytes of 0x80 and above, * and - are kept");
        Assert.That(TextOf(Run(">a\nacgtn\n", new FastaOptions { CaseFold = false })), Is.EqualTo("acgtn"));
    }

    [Test]
    public void Ruling4_EveryLetterFromAToZ_IsFolded_AndNoOtherByteOfThePrintableRangeIs()
    {
        const string lower = "abcdefghijklmnopqrstuvwxyz";
        Assert.That(TextOf(Run(">a\n" + lower + "\n")), Is.EqualTo(lower.ToUpperInvariant()), "a, m and z included");
        for (int b = 0x21; b < 0x7F; b++)
        {
            string one = ((char)b).ToString();
            string folded = b is >= 'a' and <= 'z' ? one.ToUpperInvariant() : one;
            Assert.That(TextOf(Run(">a\nA" + one + "\n")), Is.EqualTo("A" + folded), $"byte {b}"); // after an A: a > or a ; at the start of a line is a header or a comment
            Assert.That(TextOf(Run(">a\nA" + one + "\n", new FastaOptions { CaseFold = false })), Is.EqualTo("A" + one), $"byte {b} without the fold");
        }
    }

    [Test]
    public void Ruling4_ASpace_ATab_AnyControlByte_AndDel_AreRefusedByByteAndLine()
    {
        for (int b = 0; b < 256; b++)
        {
            if (b is '\n' or '\r') continue;
            string input = ">a\nAC" + (char)b + "GT\n";
            FastaParse p = Run(input);
            bool refused = b < 0x21 || b == 0x7F;
            Assert.That(p.Error is not null, Is.EqualTo(refused), $"byte {b}");
            if (refused) Assert.That(p.Error, Is.EqualTo(new FastaErrorInfo(FastaError.ControlByte, 2, 5)), $"byte {b}");
            else Assert.That(p.Text, Has.Length.EqualTo(5), $"byte {b}");
        }
    }

    [Test]
    public void Ruling4_NPolicyReject_RefusesAnythingButACGT_AfterTheFold_AndKeepDoesNot()
    {
        var reject = new FastaOptions { NPolicy = FastaNPolicy.Reject };
        Assert.That(TextOf(Run(">a\nacgtACGT\n", reject)), Is.EqualTo("ACGTACGT"));
        foreach (string bad in new[] { "N", "n", "R", "U", "-", "*", "Ã" })
        {
            Assert.That(Run(">a\nAC" + bad + "GT\n", reject).Error, Is.EqualTo(new FastaErrorInfo(FastaError.NotNucleotide, 2, 5)), bad);
            Assert.That(Run(">a\nAC" + bad + "GT\n").Error, Is.Null, $"{bad} under Keep");
        }
        Assert.That(Run(">a\nacgt\n", new FastaOptions { NPolicy = FastaNPolicy.Reject, CaseFold = false }).Error, Is.EqualTo(new FastaErrorInfo(FastaError.NotNucleotide, 2, 3)), "without the fold a lower-case letter is not A, C, G or T");
    }

    // ------------------------------------------------------------------------------------------------ ruling 5: records

    [Test]
    public void Ruling5_ConcatenateKeepsNoSeparator_AndEveryRecordHasAStartAndALength()
    {
        FastaParse p = Run(">one\nACGT\nAC\n>two\nGGGG\n>three\nTT\n");
        Assert.That(TextOf(p), Is.EqualTo("ACGTACGGGGTT"));
        Assert.That(p.Records.Select(r => (r.NameText, r.Start, r.Length)), Is.EqualTo(new[] { ("one", 0L, 6L), ("two", 6L, 4L), ("three", 10L, 2L) }));
    }

    [Test]
    public void Ruling5_AnEmptyRecord_HasLengthZero_AndTheStartOfTheNextRecord()
    {
        FastaParse p = Run(">a\n>b\nAC\n>c\n>d\n>e\nGT\n>f\n");
        Assert.That(p.Records.Select(r => (r.NameText, r.Start, r.Length)), Is.EqualTo(new[] { ("a", 0L, 0L), ("b", 0L, 2L), ("c", 2L, 0L), ("d", 2L, 0L), ("e", 2L, 2L), ("f", 4L, 0L) }));
    }

    [Test]
    public void Ruling5_RecordsFirst_ListsOneRecord_StopsAtTheSecondHeader_AndDoesNotValidateTheRest()
    {
        var first = new FastaOptions { Records = FastaRecords.First };
        byte[] file = B(">a\nAC\nGT\n>bÿ\nA C\n;x\r");
        var sink = new RecordingSink();
        var reader = new FastaReader(first, sink);
        Assert.That(reader.Feed(file.AsSpan(0, 8)), Is.True, "the first record is still being read");
        Assert.That(reader.Done, Is.False);
        Assert.That(reader.Feed(file.AsSpan(8)), Is.False, "the second header ends the reading");
        Assert.That(reader.Done, Is.True);
        reader.Finish();
        FastaParse p = sink.Result(null);
        Assert.That(TextOf(p), Is.EqualTo("ACGT"));
        Assert.That(p.Records.Select(r => (r.NameText, r.Start, r.Length)), Is.EqualTo(new[] { ("a", 0L, 4L) }));
        Assert.That(reader.Feed(B("not read at all \u0001")), Is.False, "once done, nothing more is read");
        Assert.That(FastaRun.Parse(file, new FastaOptions(), 4).Error, Is.Not.Null, "the same file under Concatenate is refused");
    }

    [Test]
    public void Ruling5_RecordsFirst_OfAFileWhoseFirstRecordIsEmpty_HasAnEmptyText()
    {
        FastaParse p = Run(">a\n>b\nAC\n", new FastaOptions { Records = FastaRecords.First });
        Assert.That((TextOf(p), p.Records.Single().Length), Is.EqualTo(("", 0L)));
    }

    // ------------------------------------------------------------------------------------------------ ruling 6: no letter at all

    [Test]
    public void Ruling6_AnInputWithNoLetter_IsAnEmptyText_NotAnErrorOfTheReader()
    {
        foreach (string input in new[] { "", "\n", "\r\n\n", ">only\n", ">only", ">a\n>b\n\n", "ï»¿", "ï»¿>a\r\n" })
        {
            FastaParse p = Run(input);
            Assert.That(p.Error, Is.Null, input.ReplaceLineEndings("|"));
            Assert.That(p.Text, Is.Empty, input.ReplaceLineEndings("|"));
        }
        Assert.That(Run(">only\n").Records.Single().NameText, Is.EqualTo("only"));
        Assert.That(Run("").Records, Is.Empty);
    }

    // ------------------------------------------------------------------------------------------------ the reader's own state

    [Test]
    public void TheCounters_FollowTheInput()
    {
        var sink = new CountingSink();
        var reader = new FastaReader(new FastaOptions(), sink);
        reader.Feed(B(">a\nACGT\r\nAC\n\n>b\nGG\n"));
        reader.Finish();
        Assert.That((reader.Offset, reader.Letters, reader.Records, sink.LetterBytes, sink.Records), Is.EqualTo((19L, 8L, 2L, 8L, 2L)));
        Assert.That(reader.Line, Is.EqualTo(7), "the line the reader is in after the last LF: the one after the sixth");
    }

    [Test]
    public void WithoutNames_TheReaderCallsNoRecord_AndDoesNotJudgeTheNames_ButTheLettersAreTheSame()
    {
        byte[] file = B(">aÿ\nAC\n>b\nGT\n");
        var sink = new RecordingSink();
        var reader = new FastaReader(new FastaOptions(), sink, collectNames: false);
        Assert.That(reader.Feed(file), Is.True);
        reader.Finish();
        Assert.That(sink.RecordCalls, Is.Zero);
        Assert.That(TextOf(sink.Result(null)), Is.EqualTo("ACGT"));
        Assert.That(reader.Records, Is.EqualTo(2));
        byte[] crName = B(">a\rb\nAC\n");
        var crSink = new RecordingSink();
        var crReader = new FastaReader(new FastaOptions(), crSink, collectNames: false);
        Assert.That(FastaFailure.Of(Assert.Throws<InvalidDataException>(() => crReader.Feed(crName))!)!.Value.Error, Is.EqualTo(FastaError.LoneCr), "the CR rule is still the grammar's");
    }

    [Test]
    public void TheConstructor_RefusesNull()
    {
        Assert.Throws<ArgumentNullException>(() => _ = new FastaReader(null!, new RecordingSink()));
        Assert.Throws<ArgumentNullException>(() => _ = new FastaReader(new FastaOptions(), null!));
    }

    [Test]
    public void AnEmptyPiece_ChangesNothing()
    {
        var sink = new RecordingSink();
        var reader = new FastaReader(new FastaOptions(), sink);
        Assert.That(reader.Feed(ReadOnlySpan<byte>.Empty), Is.True);
        Assert.That(reader.Feed(B(">a\nAC")), Is.True);
        Assert.That(reader.Feed(ReadOnlySpan<byte>.Empty), Is.True);
        Assert.That(reader.Feed(B("GT\n")), Is.True);
        reader.Finish();
        Assert.That(TextOf(sink.Result(null)), Is.EqualTo("ACGT"));
    }
}
