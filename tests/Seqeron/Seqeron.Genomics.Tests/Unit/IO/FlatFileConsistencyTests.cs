using NUnit.Framework;
using Seqeron.Genomics.IO;

namespace Seqeron.Genomics.Tests.Unit.IO;

/// <summary>
/// CONTIG / CO assembly (GenBank release notes 3.4.15, EMBL User Manual 3.4.14) and the non-fatal
/// record diagnostics (Biopython record_end length warning; EMBL User Manual 3.3 / 3.4.17).
/// </summary>
[TestFixture]
public class FlatFileConsistencyTests
{
    private const string SmallContig =
        "join(AB000001.1:2..7,gap(3),complement(AB000002.1:3..9),gap(unk2),AB000001.1:1..3)";

    private static string? Resolve(string accession, int? version) => accession switch
    {
        "AB000001" => "aaccggttac",
        "AB000002" => "NNRYACGTAG",
        _ => null
    };

    // Biopython 1.89 Location.extract on each span; gaps are runs of N.
    private const string SmallExpected = "accggtNNNTACGTRYNNaac";

    private static string ConRecord(int declared, string contig) =>
        $"LOCUS       CON1 {declared} bp    DNA     linear   CON 01-JAN-2000\n" +
        $"CONTIG      {contig[..30]}\n            {contig[30..]}\n//\n";

    [Test]
    public void AssembleContig_JoinComplementAndGaps_MatchesBiopythonSpans()
    {
        var record = GenBankParser.Parse(ConRecord(21, SmallContig)).Single();

        var assembled = GenBankParser.AssembleContig(record, Resolve);

        Assert.Multiple(() =>
        {
            Assert.That(record.Contig, Is.EqualTo(SmallContig));
            Assert.That(record.Sequence, Is.Empty);
            Assert.That(record.Diagnostics, Is.Empty, "no sequence: nothing to compare (Biopython)");
            Assert.That(assembled.Sequence, Is.EqualTo(SmallExpected.ToUpperInvariant()));
            Assert.That(assembled.Diagnostics, Is.Empty);
            Assert.That(FeatureLocationHelper.AssembleContig(SmallContig, Resolve), Is.EqualTo(SmallExpected));
        });
    }

    [Test]
    public void AssembleContig_WrongLocusLength_ReportsDiagnostic()
    {
        var assembled = GenBankParser.AssembleContig(
            GenBankParser.Parse(ConRecord(99, SmallContig)).Single(), Resolve);

        Assert.That(assembled.Diagnostics.Single().Kind,
            Is.EqualTo(FlatFileDiagnosticKind.SequenceLengthMismatch));
    }

    [Test]
    public void TryParseContig_OuterComplement_ReversesElements()
    {
        const string contig = "complement(join(AB000001.1:1..4,gap(2),AB000001.1:5..6))";

        // reverse complement of "aacc" + "NN" + "gg"
        Assert.That(FeatureLocationHelper.AssembleContig(contig, Resolve), Is.EqualTo("ccNNggtt"));
    }

    [Test]
    public void AssembleContig_GapWithoutLength_NeedsCallerLength()
    {
        const string contig = "join(AB000001.1:1..2,gap(),AB000001.1:9..10)";

        Assert.Multiple(() =>
        {
            Assert.Throws<InvalidOperationException>(() => FeatureLocationHelper.AssembleContig(contig, Resolve));
            Assert.That(FeatureLocationHelper.AssembleContig(contig, Resolve, unknownGapLength: 4),
                Is.EqualTo("aaNNNNac"));
        });
    }

    [TestCase("join(AB000009.1:1..2)", typeof(InvalidOperationException), TestName = "Unresolved entry")]
    [TestCase("join(AB000001.1:1..11)", typeof(InvalidOperationException), TestName = "Span past the entry end")]
    [TestCase("join(1..2)", typeof(FormatException), TestName = "No accession")]
    [TestCase("join(gap(unk))", typeof(FormatException), TestName = "unk without a number")]
    [TestCase("join(complement(complement(AB000001.1:1..2)))", typeof(FormatException), TestName = "Double complement")]
    public void AssembleContig_NeverReturnsPartialAssembly(string contig, Type exception)
        => Assert.Throws(exception, () => FeatureLocationHelper.AssembleContig(contig, Resolve));

    // Real NCBI CON record NT_019265 (Biopython Tests/GenBank/NT_019265.gb): LOCUS 1250660 bp.
    private const string Nt019265Contig =
        "join(AL391218.9:105173..108462,gap(100),complement(AL512330.12:1..182490),comple" +
        "ment(AL590128.4:9034..81287),gap(100),AL591163.7:85799..94832,gap(100),AL591163." +
        "7:94933..113245,gap(100),AL591163.7:42173..44897,complement(AL590128.4:1..6208)," +
        "AL591163.7:51307..52779,gap(100),AL591163.7:52880..85698,gap(100),AL591163.7:113" +
        "346..126143,complement(AL159177.12:184729..186047),AL031447.4:1..112158,compleme" +
        "nt(AL159177.12:1..72671),complement(AL591866.12:23507..86371),AL031848.11:1..142" +
        "965,AL031847.17:1..166418,AL035406.25:1..161651,complement(AL356261.20:94599..98" +
        "345),complement(AC026968.3:54432..54579),gap(100),complement(AC062024.2:98529..1" +
        "07911),gap(100),AC062024.2:7713..11594,gap(100),complement(AL356261.20:1..94498)" +
        ",complement(AL356693.18:19988..70853),gap(100),AL356693.18:17351..19887,gap(100)" +
        ",complement(AL356693.18:3037..17250),gap(100),complement(AL356693.18:1..2936),ga" +
        "p(100),AC026968.3:675..2393,gap(100),AC026968.3:1..574,gap(100),AL356261.20:1790" +
        "29..182233)";

    [Test]
    public void AssembleContig_Nt019265_LengthEqualsLocusLength()
    {
        Assert.That(FeatureLocationHelper.TryParseContig(Nt019265Contig, out var elements), Is.True);
        string assembled = FeatureLocationHelper.AssembleContig(Nt019265Contig, (_, _) => new string('A', 200_000));

        Assert.Multiple(() =>
        {
            Assert.That(elements, Has.Count.EqualTo(44));
            Assert.That(elements.Count(e => e.IsGap), Is.EqualTo(15));
            Assert.That(assembled, Has.Length.EqualTo(1_250_660));
        });
    }

    // Biopython 1.89 warns "Expected sequence length 8, found 4".
    [TestCase(4, 0)]
    [TestCase(8, 1)]
    [TestCase(0, 1)]
    public void GenBank_LocusLength_IsChecked(int declared, int diagnostics)
    {
        var record = GenBankParser.Parse(
            $"LOCUS       X1 {declared} bp    DNA     linear   SYN 01-JAN-2000\nORIGIN\n        1 acgt\n//\n").Single();

        Assert.Multiple(() =>
        {
            Assert.That(record.Sequence, Is.EqualTo("ACGT"), "the record is kept");
            Assert.That(record.Diagnostics, Has.Count.EqualTo(diagnostics));
        });
    }

    private const string EmblEntry =
        "ID   X1; SV 1; linear; genomic DNA; STD; SYN; 8 BP.\nXX\nAC   X1;\nXX\n" +
        "DT   01-JAN-2000 (Rel. 1, Created)\nDT   01-JAN-2000 (Rel. 1, Last updated, Version 1)\nXX\n" +
        "DE   test\nXX\nKW   .\nXX\nOS   synthetic construct\nOC   other sequences.\nXX\n" +
        "RN   [1]\nRP   1-8\nRA   A B.;\nRT   ;\nRL   Unpublished.\nXX\n" +
        "FH   Key             Location/Qualifiers\nFH\nFT   source          1..8\nFT                   /mol_type=\"genomic DNA\"\nXX\n" +
        "SQ   Sequence 8 BP; 2 A; 1 C; 3 G; 1 T; 1 other;\n     aacgggtn                                                                  8\n//\n";

    [Test]
    public void Embl_ConformingEntry_HasNoDiagnostics()
        => Assert.That(EmblParser.Parse(EmblEntry).Single().Diagnostics, Is.Empty);

    [TestCase("2 A;", "3 A;", FlatFileDiagnosticKind.BaseCompositionMismatch, "SQ line states 3 A, the sequence has 2.")]
    [TestCase("1 other;", "0 other;", FlatFileDiagnosticKind.BaseCompositionMismatch, "SQ line states 0 other, the sequence has 1.")]
    [TestCase("Sequence 8 BP", "Sequence 9 BP", FlatFileDiagnosticKind.SequenceLengthMismatch, "Expected sequence length 9, found 8 (SQ).")]
    [TestCase("SYN; 8 BP.", "SYN; 7 BP.", FlatFileDiagnosticKind.SequenceLengthMismatch, "Expected sequence length 7, found 8 (ID).")]
    [TestCase("AC   X1;\n", "", FlatFileDiagnosticKind.LineOccurrence, "AC line occurs 0 times; expected at least 1 per entry.")]
    [TestCase("DT   01-JAN-2000 (Rel. 1, Created)\n", "", FlatFileDiagnosticKind.LineOccurrence, "DT line occurs 1 times; expected 2..2 per entry.")]
    [TestCase("RL   Unpublished.\nXX\n", "RL   Unpublished.\nRN   [2]\nRP   1-8\nRT   ;\nRL   x.\nXX\n", FlatFileDiagnosticKind.LineOccurrence, "Reference block 2 has no RA or RG line.")]
    [TestCase("\n//\n", "\n", FlatFileDiagnosticKind.LineOccurrence, "// termination line is missing.")]
    public void Embl_Inconsistency_IsReportedAndRecordKept(string from, string to, FlatFileDiagnosticKind kind, string message)
    {
        var record = EmblParser.Parse(EmblEntry.Replace(from, to)).Single();

        Assert.Multiple(() =>
        {
            Assert.That(record.Sequence, Is.EqualTo("AACGGGTN"));
            Assert.That(record.Diagnostics, Is.EqualTo(new[] { new FlatFileDiagnostic(kind, message) }));
        });
    }

    [Test]
    public void Embl_ConEntry_AssemblesCoLines()
    {
        // CON entries carry CO lines instead of SQ and sequence data (User Manual 3.4.14).
        string con = EmblEntry[..EmblEntry.IndexOf("SQ   ", StringComparison.Ordinal)]
            .Replace("STD; SYN; 8 BP.", "CON; SYN; 21 BP.") +
            $"CO   {SmallContig[..30]}\nCO   {SmallContig[30..]}\n//\n";

        var record = EmblParser.Parse(con).Single();
        var assembled = EmblParser.AssembleContig(record, Resolve);

        Assert.Multiple(() =>
        {
            Assert.That(record.Construct, Is.EqualTo(SmallContig));
            Assert.That(record.Diagnostics, Is.Empty);
            Assert.That(assembled.Sequence, Is.EqualTo(SmallExpected.ToUpperInvariant()));
            Assert.That(assembled.Diagnostics, Is.Empty);
            Assert.That(GenBankParser.Parse(GenBankParser.ToGenBankString(EmblParser.ToGenBank(record))).Single().Contig,
                Is.EqualTo(SmallContig));
        });
    }
}
