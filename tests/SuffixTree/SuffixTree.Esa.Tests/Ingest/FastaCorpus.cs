using System.Text;

namespace SuffixTree.Esa.Tests.Ingest;

/// <summary>
/// The FASTA corpus of work package S2.11 (test (a)): every shape that the grammar of ADR-005 section 7.2 has a rule for, as bytes. A string of the table is Latin-1: a char is the byte of the same value (so <c>ï</c> is the byte 0xEF), which lets a
/// byte that is not ASCII, a lone CR, a NUL or a BOM be written down. The corpus is read by the reference parser, by the Python oracle (<c>analysis/bench/gen/fasta_oracle.py</c>) and by the reader at every piece size.
/// </summary>
internal static class FastaCorpus
{
    private static byte[] B(string latin1) => Encoding.Latin1.GetBytes(latin1);

    private static byte[] Utf8(string text) => Encoding.UTF8.GetBytes(text);

    /// <summary>Name and bytes of every file of the corpus.</summary>
    internal static IReadOnlyList<(string Name, byte[] Bytes)> Files { get; } = Make();

    /// <summary>The option sets every file is read with.</summary>
    internal static IReadOnlyList<(string Label, FastaOptions Options)> OptionSets { get; } =
    [
        ("default", new FastaOptions()),
        ("nofold", new FastaOptions { CaseFold = false }),
        ("reject", new FastaOptions { NPolicy = FastaNPolicy.Reject }),
        ("first", new FastaOptions { Records = FastaRecords.First }),
        ("nofold-reject-first", new FastaOptions { CaseFold = false, NPolicy = FastaNPolicy.Reject, Records = FastaRecords.First }),
    ];

    /// <summary>Test case data: one case for every file and every option set (the case name says both).</summary>
    internal static IEnumerable<TestCaseData> Cases()
    {
        foreach ((string name, byte[] bytes) in Files)
        {
            foreach ((string label, FastaOptions options) in OptionSets) yield return new TestCaseData(bytes, options).SetName($"{name}__{label}");
        }
    }

    private static List<(string, byte[])> Make()
    {
        const string Bom = "ï»¿";
        var list = new List<(string, byte[])>
        {
            ("plain", B(">seq1 a description\nACGTACGTAC\nGTACGT\n")),
            ("crlf", B(">seq1 a description\r\nACGTACGTAC\r\nGTACGT\r\n")),
            ("mixed-eol", B(">a\r\nAC\nGT\r\nTT\n>b\nCC\r\n")),
            ("lowercase", B(">soft\nacgtnnACGTnacgt\nggccaa\n")),
            ("blank-lines", B(">a\n\nAC\n\n\nGT\n\n>b\n\nTT\n\n")),
            ("blank-lines-crlf", B(">a\r\n\r\nAC\r\n\r\n\r\nGT\r\n>b\r\n\r\nTT\r\n")),
            ("empty-records", B(">a\n>b\nAC\n>c\n>d\n")),
            ("empty-record-last", B(">a\nAC\n>b\n")),
            ("empty-record-first-and-last", B(">a\n>b\nAC\n>c")),
            ("record-of-n", B(">n\nNNNNNNNN\nNNNN\n>x\nACGT\n")),
            ("iupac", B(">i\nACGTRYKMSWBDHVNU-*\nacgtrykmswbdhvnu\n")),
            ("three-records", B(">one\nACGTACGT\nAC\n>two\nGGGG\nCCCC\n>three\nTTTT\n")),
            ("header-only", B(">only\n")),
            ("header-only-no-eol", B(">only")),
            ("headers-only", B(">a\n>b\n>c\n")),
            ("bom", B(Bom + ">a\nACGT\n")),
            ("bom-crlf", B(Bom + ">a\r\nACGT\r\n")),
            ("bom-only", B(Bom)),
            ("bom-partial", B("ï»>a\nACGT\n")),
            ("bom-partial-1", B("ï")),
            ("bom-twice", B(Bom + Bom + ">a\nACGT\n")),
            ("bom-then-blank-then-header", B(Bom + "\n>a\nACGT\n")),
            ("bom-in-a-sequence-line", B(">a\nAC" + Bom + "GT\n")),
            ("bom-at-a-line-start", B(">a\nAC\n" + Bom + "GT\n")),
            ("bom-in-a-name", B(">a" + Bom + "b\nACGT\n")),
            ("lone-cr-in-a-sequence-line", B(">a\nAC\rGT\n")),
            ("lone-cr-at-the-end", B(">a\nACGT\r")),
            ("lone-cr-in-a-header", B(">a\rb\nACGT\n")),
            ("lone-cr-at-a-line-start", B(">a\n\rACGT\n")),
            ("cr-cr-lf", B(">a\nACGT\r\r\n")),
            ("cr-after-a-space", B(">a\nAC \rGT\n")),
            ("cr-at-the-end-of-a-header", B(">a\n>b\r")),
            ("comment-line", B(">a\n;a comment\nACGT\n")),
            ("comment-first", B(";a comment\n>a\nACGT\n")),
            ("comment-after-first-record", B(">a\nAC\n>b\n;x\nGT\n")),
            ("sequence-before-header", B("ACGT\n>a\nAC\n")),
            ("sequence-after-blank-lines", B("\n\r\nACGT\n>a\n")),
            ("space-in-a-line", B(">a\nAC GT\n")),
            ("tab-in-a-line", B(">a\nAC\tGT\n")),
            ("trailing-space", B(">a\nACGT \nAC\n")),
            ("leading-space", B(">a\n ACGT\n")),
            ("control-byte", B(">a\nAC\u0001GT\n")),
            ("nul-byte", B(">a\nAC\u0000GT\n")),
            ("del-byte", B(">a\nAC\u007FGT\n")),
            ("vertical-tab", B(">a\nAC\u000BGT\n")),
            ("high-bytes", B(">a\nACÃ©GT\n")),
            ("star-dash", B(">a\nAC-GT*AC\n")),
            ("gt-in-a-line", B(">a\nAC>GT\n")),
            ("semicolon-in-a-line", B(">a\nAC;GT\n")),
            ("utf8-name", Utf8(">séquence ✓ 序列 \U0001F9EC\nACGT\n")),
            ("utf8-name-crlf", Utf8(">séquence\r\nACGT\r\n")),
            ("invalid-utf8-name", B(">badÿþname\nAC\n")),
            ("truncated-utf8-name", B(">abâ\u0082\nAC\n")),
            ("truncated-utf8-name-at-eof", B(">abâ")),
            ("overlong-utf8-name", B(">aÀ\u0080b\nAC\n")),
            ("surrogate-utf8-name", B(">aí \u0080b\nAC\n")),
            ("above-10ffff-utf8-name", B(">aô\u0090\u0080\u0080b\nAC\n")),
            ("continuation-byte-name", B(">a\u0080b\nAC\n")),
            ("nul-in-a-name", B(">a\u0000b\nAC\n")),
            ("name-with-spaces", B(">  a b  \nAC\n")),
            ("name-with-trailing-space-crlf", B(">a b \r\nAC\r\n")),
            ("empty-name", B(">\nAC\n")),
            ("empty-name-crlf", B(">\r\nAC\r\n")),
            ("double-gt", B(">>x\nAC\n")),
            ("long-name", [.. B(">"), .. new byte[FastaReaderLimits.MaxName].Select(_ => (byte)'n'), .. B("\nACGT\n")]),
            ("too-long-name", [.. B(">"), .. new byte[FastaReaderLimits.MaxName + 1].Select(_ => (byte)'n'), .. B("\nACGT\n")]),
            ("too-long-name-with-cr", [.. B(">"), .. new byte[FastaReaderLimits.MaxName + 1].Select(_ => (byte)'n'), .. B("\rx\nACGT\n")]),
            ("too-long-invalid-utf8-name", [.. B(">ÿ"), .. new byte[FastaReaderLimits.MaxName].Select(_ => (byte)'n'), .. B("\nACGT\n")]),
            ("unterminated-last-line", B(">a\nACGT\nAC")),
            ("unterminated-last-header", B(">a\nACGT\n>b")),
            ("unterminated-crlf-last-line", B(">a\r\nACGT")),
            ("empty-file", []),
            ("only-blank-lines", B("\n\r\n\n")),
            ("only-lf", B("\n")),
            ("only-cr", B("\r")),
            ("only-a-name-and-blank-lines", B(">a\n\n\n")),
            ("n-lowercase", B(">a\nACGTn\n")),
            ("n-in-the-middle", B(">a\nACNGT\n")),
            ("long-lines", B(">a\n" + new string('A', 5000) + "\n" + new string('c', 3000) + "\n")),
            ("two-letters-each-line", B(">a\nAC\nGT\nAC\nGT\nTT\nAA\n")),
            ("one-letter-lines", B(">a\nA\nC\nG\nT\n>b\nT\nT\n")),
            ("many-records", B(string.Concat(Enumerable.Range(0, 40).Select(i => $">r{i}\n{new string("ACGT"[i % 4], 1 + (i % 7))}\n")))),
            ("second-header-has-bad-name", B(">a\nAC\n>bÿ\nGT\n")),
            ("second-record-has-a-space", B(">a\nAC\n>b\nG T\n")),
            ("first-record-ok-then-garbage", B(">a\nAC\n>b\nG\u0001T\n;x\r")),
        };
        return list;
    }
}

/// <summary>The limit of the reader that the corpus needs (the same number as <see cref="SuffixTree.Esa.External.FastaReader.MaxNameBytes"/>, written down again so that a change of the constant is seen by a test).</summary>
internal static class FastaReaderLimits
{
    internal const int MaxName = 1 << 20;
}
