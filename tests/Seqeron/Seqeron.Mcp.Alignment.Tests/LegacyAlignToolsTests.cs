using System.Text.Json.Nodes;
using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// R14-10b (B09 WP67, F307): the MCP tools <c>codon_aligner</c>, <c>multiple_seq_alignment</c> and the gap-score functions / gap scores above zero of <c>pairwise_aligner</c>. Expected values: Biopython 1.88 (the doctests of Bio.Align.CodonAligner and
/// MultipleSeqAlignment, and the runs named in each test).
/// </summary>
[TestFixture]
public class LegacyAlignToolsTests
{
    [Test]
    public void PairwiseAligner_GapFunction_EqualsBiopython()
    {
        // aligner.gap_score = lambda i, l: -(2 + 0.5 * l); match 2, mismatch -1: 'Waterman-Smith-Beyer global alignment algorithm', score 11.0, one alignment
        var r = AlignmentTools.PairwiseAlignerAlign("ACGTTACGT", "ACGACGT", matchScore: 2, mismatchScore: -1, gapFunctionsJson: "{\"gap_score\": {\"kind\": \"lin\", \"p\": [2, 0.5]}}");
        Assert.Multiple(() =>
        {
            Assert.That(r.Algorithm, Is.EqualTo("Waterman-Smith-Beyer global alignment algorithm"));
            Assert.That(r.Score, Is.EqualTo(11.0));
            Assert.That(r.Count, Is.EqualTo(1));
            Assert.That(r.Alignments[0].Coordinates, Is.EqualTo(new[] { new long[] { 0, 3, 5, 9 }, [0, 3, 3, 7] }));
        });
        Assert.Throws<ArgumentException>(() => AlignmentTools.PairwiseAlignerAlign("A", "A", gapFunctionsJson: "{\"gap_score\": {\"kind\": \"nope\", \"p\": []}}"));
    }

    [Test]
    public void PairwiseAligner_PositiveGapScore_LocalEqualsBiopython()
    {
        // local, match 3, mismatch -1, gap_score +1: Smith-Waterman, score 11.0 and the three alignments Biopython lists (two of them end at cells it did not clear)
        var r = AlignmentTools.PairwiseAlignerAlign("GTTCA", "TTACC", mode: "local", matchScore: 3, mismatchScore: -1, gapScoresJson: "{\"gap_score\": 1}");
        Assert.Multiple(() =>
        {
            Assert.That(r.Algorithm, Is.EqualTo("Smith-Waterman"));
            Assert.That(r.Score, Is.EqualTo(11.0));
            Assert.That(r.Alignments.Select(a => string.Join("|", a.Coordinates.Select(c => string.Join(",", c)))), Is.EquivalentTo(new[] { "1,1,2|0,1,2", "0,1,2|1,1,2", "1,3|0,2" }));
        });
    }

    [Test]
    public void CodonAligner_FrameshiftDoctests_EqualBiopython()
    {
        var r = AlignmentTools.CodonAlign("MLGSNESRVCPKLSPS", "ATGCTGGGCTCGAACGAGTCCGTGTATGCCCTAAGCTGAGCCCGTCG");
        Assert.That(r.Score, Is.EqualTo(13.0));
        Assert.That(r.Count, Is.EqualTo(1));
        Assert.That(r.Alignments[0].Coordinates, Is.EqualTo(new[] { new long[] { 0, 7, 7, 16 }, [0, 21, 20, 47] }));
        var ambiguous = AlignmentTools.CodonAlign("FKKKKF", "TTTAAAAAAAAAAATTT", frameshiftScore: -1);
        Assert.That(ambiguous.Score, Is.EqualTo(5.0));
        Assert.That(ambiguous.Alignments.Select(a => string.Join("|", a.Coordinates.Select(c => string.Join(",", c)))),
            Is.EqualTo(new[] { "0,4,4,6|0,12,11,17", "0,3,3,6|0,9,8,17", "0,2,2,6|0,6,5,17" }));
        Assert.That(AlignmentTools.CodonAlign("MSR", "AUGUCUCGU", scoreOnly: true).Score, Is.EqualTo(3.0));
        Assert.Throws<ArgumentException>(() => AlignmentTools.CodonAlign("MSR", "AT?TCTCGT", scoreOnly: true));
    }

    [Test]
    public void CodonAligner_UndefinedReference_IsRefused()
    {
        // 'GD' against 'GGGG': the optimal alignment skips the first residue; Biopython's iterator then returns [[1], [3]] for ever (a heap overflow in PathGenerator_create_path), score() is 0.0
        Assert.That(AlignmentTools.CodonAlign("GD", "GGGG", scoreOnly: true).Score, Is.EqualTo(0.0));
        Assert.Throws<InvalidOperationException>(() => AlignmentTools.CodonAlign("GD", "GGGG"));
    }

    private const string Rows = "[{\"id\": \"Alpha\", \"seq\": \"AAAACGT\"}, {\"id\": \"Beta\", \"seq\": \"AAA-CGT\"}, {\"id\": \"Gamma\", \"seq\": \"AAAAGGT\"}, {\"id\": \"Delta\", \"seq\": \"AAAACGT\"}, {\"id\": \"Epsilon\", \"seq\": \"AAA-GGT\"}]";

    [Test]
    public void MultipleSeqAlignment_Indexing_EqualsBiopythonDoctests()
    {
        Assert.Multiple(() =>
        {
            Assert.That(AlignmentTools.MultipleSeqAlignmentOperation("cell", Rows, row: 3, column: 4).ResultJson, Is.EqualTo("\"C\""));
            Assert.That(AlignmentTools.MultipleSeqAlignmentOperation("column", Rows, column: 4).ResultJson, Is.EqualTo("\"CCGCG\""));
            Assert.That(AlignmentTools.MultipleSeqAlignmentOperation("column", Rows, rows: "1:3", column: 4).ResultJson, Is.EqualTo("\"CG\""));
            Assert.That(AlignmentTools.MultipleSeqAlignmentOperation("slice", Rows, rows: "1:5", columns: "3:6").Text, Is.EqualTo("Alignment with 4 rows and 3 columns\n-CG Beta\nAGG Gamma\nACG Delta\n-GG Epsilon"));
            Assert.That(AlignmentTools.MultipleSeqAlignmentOperation("rows", Rows, rows: "::-1").Text, Is.EqualTo("Alignment with 5 rows and 7 columns\nAAA-GGT Epsilon\nAAAACGT Delta\nAAAAGGT Gamma\nAAA-CGT Beta\nAAAACGT Alpha"));
            Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.MultipleSeqAlignmentOperation("row", Rows, row: 9));
            Assert.Throws<ArgumentException>(() => AlignmentTools.MultipleSeqAlignmentOperation("append", Rows, newRecordsJson: "{\"seq\": \"AC\"}"));
        });
    }

    [Test]
    public void MultipleSeqAlignment_AddSortSubstitutions_EqualBiopythonDoctests()
    {
        var left = "[{\"id\": \"Alpha\", \"seq\": \"AAAAC\"}, {\"id\": \"Beta\", \"seq\": \"AAA-C\"}, {\"id\": \"Gamma\", \"seq\": \"AAAAG\"}]";
        var other = "{\"records\": [{\"id\": \"Alpha\", \"seq\": \"GT\"}, {\"id\": \"Beta\", \"seq\": \"GT\"}, {\"id\": \"Gamma\", \"seq\": \"GT\"}], \"annotations\": {\"tool\": \"demo\", \"name\": \"end\"}, \"column_annotations\": {\"stats\": \"CC\"}}";
        var added = AlignmentTools.MultipleSeqAlignmentOperation("add", left, annotationsJson: "{\"tool\": \"demo\", \"name\": \"start\"}", columnAnnotationsJson: "{\"stats\": \"CCCXC\"}", otherJson: other);
        var json = JsonNode.Parse(added.ResultJson)!;
        Assert.Multiple(() =>
        {
            Assert.That(added.Text, Is.EqualTo("Alignment with 3 rows and 7 columns\nAAAACGT Alpha\nAAA-CGT Beta\nAAAAGGT Gamma"));
            Assert.That(json["annotations"]!.ToJsonString(), Is.EqualTo("{\"tool\":\"demo\"}"));
            Assert.That(json["column_annotations"]!.ToJsonString(), Is.EqualTo("{\"stats\":\"CCCXCCC\"}"));
        });

        var four = "[{\"id\": \"seq1\", \"seq\": \"ACGT\"}, {\"id\": \"seq2\", \"seq\": \"A--A\"}, {\"id\": \"seq3\", \"seq\": \"ACGT\"}, {\"id\": \"seq4\", \"seq\": \"TTTC\"}]";
        var m = JsonNode.Parse(AlignmentTools.MultipleSeqAlignmentOperation("substitutions", four).ResultJson)!;
        Assert.Multiple(() =>
        {
            Assert.That(m["letters"]!.GetValue<string>(), Is.EqualTo("ACGT"));
            Assert.That(m["values"]!.ToJsonString(), Is.EqualTo("[[3,0.5,0,2.5],[0.5,1,0,2],[0,0,1,1],[2.5,2,1,1]]"));
        });

        var sorted = AlignmentTools.MultipleSeqAlignmentOperation("sort", "[{\"id\": \"Human\", \"seq\": \"ACGT\"}, {\"id\": \"Mouse\", \"seq\": \"ACGG\"}, {\"id\": \"Chicken\", \"seq\": \"ACGC\"}]", reverse: true);
        Assert.That(sorted.Text, Is.EqualTo("Alignment with 3 rows and 4 columns\nACGG Mouse\nACGT Human\nACGC Chicken"));
    }

    private const string TwoRows = "[{\"id\": \"seq 1\", \"description\": \"first one\", \"seq\": \"ACGT-ACGTA\"}, {\"id\": \"seq2\", \"description\": \"\", \"seq\": \"ACGTAACGTA\"}]";

    [Test]
    public void MultipleSeqAlignment_Format_EqualsBiopythonAlignIO()
    {
        // format(aln, fmt) of Biopython 1.88 (Bio.AlignIO.write) for two rows 'seq 1' (description 'first one') and 'seq2'
        string Format(string fmt, string? version = null, string? star = null, string? maf = null) => JsonNode.Parse(AlignmentTools.MultipleSeqAlignmentOperation("format", TwoRows, format: fmt, clustalVersion: version, starInfo: star, mafAnnotationsJson: maf).ResultJson)!.GetValue<string>();
        Assert.Multiple(() =>
        {
            Assert.That(Format("clustal"), Is.EqualTo("CLUSTAL X (1.81) multiple sequence alignment\n\n\nseq_1                               ACGT-ACGTA\nseq2                                ACGTAACGTA\n\n\n"));
            Assert.That(Format("clustal", version: "2.0.5"), Does.StartWith("CLUSTAL 2.0.5 multiple sequence alignment\n\n\n"));
            Assert.That(Format("clustal", version: "1.83", star: "*** :::***"), Is.EqualTo("CLUSTAL X (1.83) multiple sequence alignment\n\n\nseq_1                               ACGT-ACGTA\nseq2                                ACGTAACGTA\n                                    *** :::***\n\n\n"));
            Assert.That(Format("phylip"), Is.EqualTo(" 2 10\nseq 1      ACGT-ACGTA \nseq2       ACGTAACGTA \n"));
            Assert.That(Format("phylip-sequential"), Is.EqualTo(" 2 10\nseq 1     ACGT-ACGTA\nseq2      ACGTAACGTA\n"));
            Assert.That(Format("fasta"), Is.EqualTo(">seq 1 first one\nACGT-ACGTA\n>seq2\nACGTAACGTA\n"));
            Assert.That(Format("stockholm"), Is.EqualTo("# STOCKHOLM 1.0\n#=GF SQ 2\nseq_1 ACGT-ACGTA\n#=GS seq_1 AC seq 1\n#=GS seq_1 DE first one\nseq2 ACGTAACGTA\n#=GS seq2 AC seq2\n//\n"));
            Assert.That(Format("maf", maf: "{\"score\": 12.5, \"pass\": 2, \"other\": 1}"), Does.Contain("a score=12.5 pass=2\n"));
            Assert.That(Format("tab"), Is.EqualTo("seq 1\tACGT-ACGTA\nseq2\tACGTAACGTA\n"));
            Assert.That(Format("pir"), Is.EqualTo(">XX;seq 1\n<unknown name> - first one\nACGT-ACGTA*\n>XX;seq2\n<unknown name>\nACGTAACGTA*\n"));
            Assert.That(AlignmentTools.MultipleSeqAlignmentOperation("format", TwoRows, format: "").Text, Does.StartWith("Alignment with 2 rows and 10 columns"));
        });
        // the refusals of AlignIO.write
        var relaxed = Assert.Throws<ArgumentException>(() => Format("phylip-relaxed"));
        Assert.That(relaxed!.Message, Is.EqualTo("Whitespace not allowed in identifier: seq 1"));
        Assert.That(Assert.Throws<ArgumentException>(() => Format("FASTA"))!.Message, Is.EqualTo("Format string 'FASTA' should be lower case"));
        Assert.That(Assert.Throws<ArgumentException>(() => Format("emboss"))!.Message, Is.EqualTo("Reading format 'emboss' is supported, but not writing"));
        Assert.That(Assert.Throws<ArgumentException>(() => Format("nonsense"))!.Message, Is.EqualTo("Unknown format 'nonsense'"));
    }

    [Test]
    public void MultipleSeqAlignment_Features_AreKeptBySlicing_AsBiopython()
    {
        // Biopython 1.88: alignment[:, 2:8] of rows a (features CDS [2:6](+), gene [<0:9], exon [4:8]) and b keeps CDS -> [0:4](+) and exon -> [2:6], not the gene that leaves the slice
        const string rows = "[{\"id\": \"a\", \"seq\": \"ACGTAACGTA\", \"features\": [" +
            "{\"type\": \"CDS\", \"id\": \"f1\", \"qualifiers\": {\"gene\": [\"x\"]}, \"location\": {\"start\": 2, \"end\": 6, \"strand\": 1}}," +
            "{\"type\": \"gene\", \"location\": {\"start\": {\"kind\": \"before\", \"value\": 0}, \"end\": 9, \"strand\": null}}," +
            "{\"type\": \"exon\", \"location\": {\"start\": 4, \"end\": 8, \"strand\": null}}]}, {\"id\": \"b\", \"seq\": \"ACGTAACGTA\"}]";
        var result = JsonNode.Parse(AlignmentTools.MultipleSeqAlignmentOperation("slice", rows, columns: "2:8").ResultJson)!.AsObject();
        var features = result["records"]![0]!["features"]!.AsArray();
        Assert.Multiple(() =>
        {
            Assert.That(features.Count, Is.EqualTo(2));
            Assert.That(features[0]!["type"]!.GetValue<string>(), Is.EqualTo("CDS"));
            Assert.That(features[0]!["location"]!["start"]!.GetValue<long>(), Is.EqualTo(0));
            Assert.That(features[0]!["location"]!["end"]!.GetValue<long>(), Is.EqualTo(4));
            Assert.That(features[0]!["location"]!["strand"]!.GetValue<int>(), Is.EqualTo(1));
            Assert.That(features[1]!["type"]!.GetValue<string>(), Is.EqualTo("exon"));
            Assert.That(features[1]!["location"]!["start"]!.GetValue<long>(), Is.EqualTo(2));
            Assert.That(features[1]!["location"]!["end"]!.GetValue<long>(), Is.EqualTo(6));
            Assert.That(result["records"]![1]!["features"]!.AsArray(), Is.Empty);
        });
    }

    [Test]
    public void ParseAlignmentText_Stockholm_GivesOperationsAsBiopython()
    {
        // Biopython 1.88: Align.parse of this file gives rows AC--G-T / AC--GAT / A-CAG-T, operations MIDIMDM (the '.' columns are insertions, the '-' columns deletions) and the annotation identifier
        var r = AlignmentTools.ParseAlignmentText("# STOCKHOLM 1.0\n#=GF ID fam\nA  AC-.G-T\nB  AC-.GAT\nC  A.CAG-T\n//\n", "stockholm");
        var alignment = JsonNode.Parse(r.AlignmentsJson)!.AsArray()[0]!;
        Assert.Multiple(() =>
        {
            Assert.That(r.Count, Is.EqualTo(1));
            Assert.That(alignment["operations"]!.GetValue<string>(), Is.EqualTo("MIDIMDM"));
            Assert.That(alignment["records"]!.AsArray().Select(x => x!["row"]!.GetValue<string>()), Is.EqualTo(new[] { "AC--G-T", "AC--GAT", "A-CAG-T" }));
            Assert.That(alignment["annotations"]!["identifier"]!.GetValue<string>(), Is.EqualTo("fam"));
        });
        // a column that mixes '-' and '.' is an assertion error of the reader
        Assert.Throws<InvalidOperationException>(() => AlignmentTools.ParseAlignmentText("# STOCKHOLM 1.0\nA  AG-T\nB  AGAT\nC  AG.T\n//\n", "stockholm"));
    }

    [Test]
    public void ParseAlignmentText_Nexus_ReadsSetsAndTrees_AsBioNexus()
    {
        // Biopython 1.88 Bio.Nexus: ntax 3, nchar 6, charsets {'first': [0, 1, 2]}, taxsets {'pair': ['A', 'B']}, the tree t1 = ((A:1,B:2):0.5,C:3)
        const string nexus = "#NEXUS\nbegin data;\ndimensions ntax=3 nchar=6;\nformat datatype=dna missing=? gap=-;\nmatrix\nA ACGTAC\nB AC-TAC\nC ACGTAT\n;\nend;\nbegin sets;\ncharset first = 1-3;\ntaxset pair = A B;\nend;\nbegin trees;\ntree t1 = ((A:1,B:2):0.5,C:3);\nend;\n";
        var r = AlignmentTools.ParseAlignmentText(nexus, "nexus");
        var n = JsonNode.Parse(r.NexusJson!)!;
        Assert.Multiple(() =>
        {
            Assert.That(n["ntax"]!.GetValue<string>(), Is.EqualTo("3"));
            Assert.That(n["nchar"]!.GetValue<string>(), Is.EqualTo("6"));
            Assert.That(n["datatype"]!.GetValue<string>(), Is.EqualTo("dna"));
            Assert.That(n["charsets"]!["first"]!.AsArray().Select(x => x!.GetValue<long>()), Is.EqualTo(new long[] { 0, 1, 2 }));
            Assert.That(n["taxsets"]!["pair"]!.AsArray().Select(x => x!.GetValue<string>()), Is.EqualTo(new[] { "A", "B" }));
            Assert.That(n["trees"]![0]!["plain"]!.GetValue<string>(), Is.EqualTo("tree t1 = ((A,B),C);"));
            Assert.That(n["trees"]![0]!["newick"]!.GetValue<string>(), Is.EqualTo("((A:1.00000,B:2.00000)0.00000:0.50000,C:3.00000)"));
            Assert.That(JsonNode.Parse(r.AlignmentsJson)!.AsArray()[0]!["records"]!.AsArray().Count, Is.EqualTo(3));
        });
        Assert.Throws<FormatException>(() => AlignmentTools.ParseAlignmentText("begin data;\n", "nexus"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.ParseAlignmentText("x", "bogus"));
    }
    private const string InsdcRecord = "[{\"id\": \"X1.1\", \"name\": \"X1\", \"description\": \"a test\", \"seq\": \"ACGTACGTAC\", \"annotations\": {\"molecule_type\": \"DNA\", \"topology\": \"linear\", \"date\": {\"__type__\": \"date\", \"value\": \"2020-01-31\"}, " +
        "\"organism\": \"Homo sapiens\", \"taxonomy\": [\"Eukaryota\", \"Metazoa\"], \"references\": [{\"__type__\": \"Reference\", \"location\": [{\"start\": 0, \"end\": 10}], \"authors\": \"Doe J.\", \"title\": \"A title\", \"journal\": \"J 1:2\"}]}, " +
        "\"features\": [{\"type\": \"CDS\", \"qualifiers\": {\"gene\": [\"abc\"], \"codon_start\": 1, \"bad key!\": \"x\"}, \"location\": {\"start\": 2, \"end\": 8, \"strand\": -1}}]}]";

    [Test]
    public void MultipleSeqAlignment_Format_InsdcWriters_AreBiopythons_AndReturnTheWarnings()
    {
        // Biopython 1.88: AlignIO.write of this record (date as datetime.date, one Reference, one CDS on the minus strand) in genbank and embl, each with the BiopythonWarning for the qualifier key 'bad key!'
        var genbank = AlignmentTools.MultipleSeqAlignmentOperation("format", InsdcRecord, format: "genbank");
        var embl = AlignmentTools.MultipleSeqAlignmentOperation("format", InsdcRecord, format: "embl");
        const string warning = "BiopythonWarning: Feature qualifier key 'bad key!' contains characters not allowed by standard.";
        Assert.Multiple(() =>
        {
            Assert.That(genbank.Text, Is.EqualTo("LOCUS       X1                        10 bp    DNA     linear   UNK 31-JAN-2020\nDEFINITION  a test.\nACCESSION   X1\nVERSION     X1.1\nKEYWORDS    .\nSOURCE      .\n  ORGANISM  Homo sapiens\n            Eukaryota; Metazoa.\n" +
                "REFERENCE   1  (bases 1 to 10)\n  AUTHORS   Doe J.\n  TITLE     A title\n  JOURNAL   J 1:2\nFEATURES             Location/Qualifiers\n     CDS             complement(3..8)\n                     /gene=\"abc\"\n                     /codon_start=1\n                     /bad key!=\"x\"\nORIGIN\n        1 acgtacgtac\n//\n"));
            Assert.That(genbank.Warnings, Is.EqualTo(new[] { warning }));
            Assert.That(embl.Text, Is.EqualTo("ID   X1; SV 1; linear; DNA; ; UNC; 10 BP.\nXX\nAC   X1;\nXX\nDE   a test\nXX\nOS   Homo sapiens\nOC   Eukaryota; Metazoa.\nXX\nRN   [1]\nRP   1-10\nRA   Doe J.;\nRT   \"A title\";\nRL   J 1:2\nXX\n" +
                "FH   Key             Location/Qualifiers\nFH\nFT   CDS             complement(3..8)\nFT                   /gene=\"abc\"\nFT                   /codon_start=1\nFT                   /bad key!=\"x\"\nXX\nSQ   Sequence 10 BP; 3 A; 3 C; 2 G; 2 T; 0 other;\n     acgtacgtac                                                               10\n//\n"));
            Assert.That(embl.Warnings, Is.EqualTo(new[] { warning }));
            Assert.That(AlignmentTools.MultipleSeqAlignmentOperation("format", InsdcRecord, format: "imgt").Text, Does.StartWith("ID   X1; SV 1; linear; DNA; ; UNC; 10 BP.\n"));
        });
        // a missing molecule type and an undefined sequence are Biopython's refusals
        Assert.That(Assert.Catch<ArgumentException>(() => AlignmentTools.MultipleSeqAlignmentOperation("format", "[{\"id\": \"a\", \"seq\": \"ACGT\"}]", format: "genbank"))!.Message, Is.EqualTo("missing molecule_type in annotations"));
        var undefinedResult = AlignmentTools.MultipleSeqAlignmentOperation("format", "[{\"id\": \"a\", \"seq\": \"\", \"undefined_length\": 1000, \"annotations\": {\"molecule_type\": \"DNA\", \"contig\": \"join(AB1.1:1..500,AB2.1:1..500)\"}}]", format: "embl");
        Assert.That(undefinedResult.Text, Does.Contain("ID   a; ; ; DNA; ; UNC; 1000 BP.\n").And.Contain("CO   join(AB1.1:1..500,AB2.1:1..500)\n//\n"));
        Assert.That(Assert.Catch<ArgumentException>(() => AlignmentTools.MultipleSeqAlignmentOperation("format", "[{\"id\": \"a\", \"seq\": \"\", \"undefined_length\": 5}]", format: "fasta"))!.Message, Is.EqualTo("Sequence content is undefined"));
    }

    [Test]
    public void ParseAlignmentText_Records_AreTheRecordsJsonOfMultipleSeqAlignment()
    {
        var r = AlignmentTools.ParseAlignmentText(">a first\nACGT-ACGT\n>b\nACGTAACGT\n", "fasta");
        var records = JsonNode.Parse(r.AlignmentsJson)!.AsArray()[0]!["records"]!.AsArray();
        Assert.That(records[0]!["seq"]!.GetValue<string>(), Is.EqualTo(records[0]!["row"]!.GetValue<string>()));
        Assert.That(records[0]!["features"]!.AsArray(), Is.Empty);
        var fasta = AlignmentTools.MultipleSeqAlignmentOperation("format", records.ToJsonString(), format: "fasta");
        Assert.That(fasta.Text, Is.EqualTo(">a first\nACGT-ACGT\n>b\nACGTAACGT\n"));
    }
}
