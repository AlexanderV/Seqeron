using System.Diagnostics;
using Seqeron.Genomics.IO;
using static Seqeron.Genomics.IO.GffParser;

namespace Seqeron.Genomics.Tests.Unit.IO;

/// <summary>
/// PARSE-GFF-001 (B11 F70): the spec-complete GFF3 line parser / encoder exposed by <see cref="GffParser"/>
/// (GFF3 Specification v1.26; acceptance rule = GenomeTools <c>gt gff3validator</c>).
/// </summary>
[TestFixture]
public class GffParser_Gff3Line_Tests
{
    private static string Line(params string[] cols) => string.Join('\t', cols);

    private const string Valid = "ctg1\tsrc\tgene\t1\t100\t.\t+\t.\tID=g1";

    #region TryParseGff3Line: column rules

    [Test]
    public void TryParse_SpecExampleLine_AllColumns()
    {
        // Sequence Ontology GFF3 v1.26, "Description of the Format" example.
        string line = "ctg123\t.\tCDS\t1201\t1500\t.\t+\t0\tID=cds00001;Parent=mRNA00001;Name=edenprotein.1";
        Assert.That(TryParseGff3Line(line, out var r), Is.True);
        Assert.Multiple(() =>
        {
            Assert.That(r.Seqid, Is.EqualTo("ctg123"));
            Assert.That(r.Source, Is.EqualTo("."));
            Assert.That(r.Type, Is.EqualTo("CDS"));
            Assert.That(r.Start, Is.EqualTo(1201));
            Assert.That(r.End, Is.EqualTo(1500));
            Assert.That(r.Score, Is.Null);
            Assert.That(r.Strand, Is.EqualTo('+'));
            Assert.That(r.Phase, Is.EqualTo(0));
            Assert.That(r.Attributes["Name"], Is.EqualTo("edenprotein.1"));
        });
    }

    [TestCase("ctg1\t.\tgene\t1\t100\t.\t+\t.")]                       // 8 columns
    [TestCase("ctg1\t.\tgene\t1\t100\t.\t+\t.\tID=a\tID=evil")]       // 10 columns (B11 repro)
    [TestCase("ctg1\t.\tgene\t0\t100\t.\t+\t.\tID=a")]                // start 0
    [TestCase("ctg1\t.\tgene\t-5\t100\t.\t+\t.\tID=a")]               // negative
    [TestCase("ctg1\t.\tgene\t100\t1\t.\t+\t.\tID=a")]                // start > end
    [TestCase("ctg1\t.\tgene\t1\t100\tabc\t+\t.\tID=a")]              // score not a number
    [TestCase("ctg1\t.\tgene\t1\t100\t.\tZ\t.\tID=a")]                // strand
    [TestCase("ctg1\t.\tgene\t1\t100\t.\t\t.\tID=a")]                 // empty strand
    [TestCase("ctg1\t.\tgene\t1\t100\t.\t++\t.\tID=a")]               // two-char strand
    [TestCase("ctg1\t.\tgene\t1\t100\t.\t+\t3\tID=a")]                // phase 3
    [TestCase("ctg1\t.\tgene\t1\t100\t.\t+\t-1\tID=a")]               // phase -1
    [TestCase("ctg1\t.\tgene\t1\t100\t.\t+\tx\tID=a")]                // phase letter
    [TestCase("ctg1\t.\tgene\t1\t100\t.\t+\t.\tID=a;ID=b")]           // repeated tag
    [TestCase("ctg1\t.\tgene\t1\t100\t.\t+\t.\tID")]                  // no '='
    [TestCase("ctg1\t.\tgene\t1\t100\t.\t+\t.\tID=")]                 // empty value
    [TestCase("ctg1\t.\tgene\t1\t100\t.\t+\t.\t=v")]                  // empty tag
    [TestCase("")]
    public void TryParse_MalformedLine_IsRejected(string line)
    {
        Assert.That(TryParseGff3Line(line, out var r), Is.False);
        Assert.That(r, Is.EqualTo(default(GffRecord)));
    }

    [TestCase("+")]
    [TestCase("-")]
    [TestCase(".")]
    [TestCase("?")]
    public void TryParse_AllStrandSymbols_Accepted(string strand)
    {
        Assert.That(TryParseGff3Line(Line("c", ".", "x", "1", "2", ".", strand, ".", "."), out var r), Is.True);
        Assert.That(r.Strand, Is.EqualTo(strand[0]));
    }

    [TestCase("0", 0)]
    [TestCase("1", 1)]
    [TestCase("2", 2)]
    public void TryParse_Phase_ZeroOneTwo(string text, int expected)
    {
        Assert.That(TryParseGff3Line(Line("c", ".", "CDS", "1", "9", ".", "+", text, "."), out var r), Is.True);
        Assert.That(r.Phase, Is.EqualTo(expected));
    }

    [Test]
    public void TryParse_CdsWithUndefinedPhase_IsAccepted()
    {
        // gt gff3validator accepts it although the spec requires a phase for CDS.
        Assert.That(TryParseGff3Line(Line("c", ".", "CDS", "1", "9", ".", "+", ".", "ID=a"), out var r), Is.True);
        Assert.That(r.Phase, Is.Null);
    }

    [Test]
    public void TryParse_ZeroLengthFeature_StartEqualsEnd_IsAccepted()
    {
        Assert.That(TryParseGff3Line(Line("c", ".", "insertion_site", "5", "5", ".", "+", ".", "."), out var r), Is.True);
        Assert.That((r.Start, r.End), Is.EqualTo((5, 5)));
    }

    [TestCase("0.5", 0.5)]
    [TestCase("-3", -3.0)]
    [TestCase("1e-5", 1e-5)]
    [TestCase("2.5E3", 2500.0)]
    public void TryParse_Score_Float(string text, double expected)
    {
        Assert.That(TryParseGff3Line(Line("c", ".", "x", "1", "2", text, "+", ".", "."), out var r), Is.True);
        Assert.That(r.Score, Is.EqualTo(expected));
    }

    [Test]
    public void TryParse_ScoreAndPhase_AreCultureInvariant()
    {
        var saved = System.Globalization.CultureInfo.CurrentCulture;
        try
        {
            System.Globalization.CultureInfo.CurrentCulture = new System.Globalization.CultureInfo("de-DE");
            Assert.That(TryParseGff3Line(Line("c", ".", "CDS", "1", "9", "1.5", "+", "2", "."), out var r), Is.True);
            Assert.That(r.Score, Is.EqualTo(1.5));
            Assert.That(r.Phase, Is.EqualTo(2));
            // a decimal comma is not a float in GFF3
            Assert.That(TryParseGff3Line(Line("c", ".", "CDS", "1", "9", "1,5", "+", "2", "."), out _), Is.False);
        }
        finally { System.Globalization.CultureInfo.CurrentCulture = saved; }
    }

    #endregion

    #region TryParseGff3Line: column 9 and decoding

    [Test]
    public void TryParse_B11Repro_TenColumnLine_IsNotRecordWithId()
    {
        // ctg1 . gene 1 100 . + . ID=c<TAB>ID=evil used to yield a record with ID=c.
        Assert.That(TryParseGff3Line("ctg1\t.\tgene\t1\t100\t.\t+\t.\tID=c\tID=evil", out _), Is.False);
        Assert.That(GffParser.Parse("##gff-version 3\nctg1\t.\tgene\t1\t100\t.\t+\t.\tID=c\tID=evil\n").ToList(), Is.Empty);
    }

    [Test]
    public void TryParse_AttributeValues_AreNotTrimmed_TagsAre()
    {
        Assert.That(TryParseGff3Line(Line("c", ".", "x", "1", "2", ".", "+", ".", "Note= x y ; Name =v"), out var r), Is.True);
        Assert.That(r.Attributes["Note"], Is.EqualTo(" x y "));
        Assert.That(r.Attributes["Name"], Is.EqualTo("v"));
    }

    [Test]
    public void TryParse_MultiValueList_SplitOnUnescapedComma()
    {
        // Spec: Parent=AF0001,AF0002 is a list; %2C is a literal comma inside one value.
        Assert.That(TryParseGff3Line(Line("c", ".", "x", "1", "2", ".", "+", ".", "Parent=mRNA00001,mRNA00002,mRNA00003;Note=a%2Cb"), out var r), Is.True);
        Assert.That(r.AttributeValues!["Parent"], Is.EqualTo(new[] { "mRNA00001", "mRNA00002", "mRNA00003" }));
        Assert.That(r.AttributeValues["Note"], Is.EqualTo(new[] { "a,b" }));
        Assert.That(r.Attributes["Parent"], Is.EqualTo("mRNA00001,mRNA00002,mRNA00003"));
    }

    [Test]
    public void TryParse_PercentDecoding_AllReservedSets()
    {
        Assert.That(TryParseGff3Line(Line("ctg%201", "a%09b", "t%25", "1", "2", ".", "+", ".", "k%3Bk%3D%26%2C=v%3B%3D%26%2C%0A%0D%09%25"), out var r), Is.True);
        Assert.Multiple(() =>
        {
            Assert.That(r.Seqid, Is.EqualTo("ctg 1"));
            Assert.That(r.Source, Is.EqualTo("a\tb"));
            Assert.That(r.Type, Is.EqualTo("t%"));
            Assert.That(r.Attributes["k;k=&,"], Is.EqualTo("v;=&,\n\r\t%"));
        });
    }

    [Test]
    public void TryParse_DoubleEncodedPercent_DecodedOnce()
    {
        Assert.That(TryParseGff3Line(Line("c", ".", "x", "1", "2", ".", "+", ".", "Note=%2541"), out var r), Is.True);
        Assert.That(r.Attributes["Note"], Is.EqualTo("%41"));
    }

    [TestCase(".")]
    [TestCase("")]
    public void TryParse_UndefinedAttributeColumn_GivesNoAttributes(string col9)
    {
        Assert.That(TryParseGff3Line(Line("c", ".", "x", "1", "2", ".", "+", ".", col9), out var r), Is.True);
        Assert.That(r.Attributes, Is.Empty);
    }

    [Test]
    public void TryParse_TrailingSemicolon_IsTolerated()
    {
        Assert.That(TryParseGff3Line(Line("c", ".", "x", "1", "2", ".", "+", ".", "ID=a;"), out var r), Is.True);
        Assert.That(r.Attributes["ID"], Is.EqualTo("a"));
    }

    #endregion

    #region ParseGff3 / Parse (document level)

    [Test]
    public void Parse_FastaDirective_StopsFeatureParsing()
    {
        string doc = "##gff-version 3\nc\t.\tgene\t1\t10\t.\t+\t.\tID=a\n##FASTA\n>c\nc\t.\tgene\t1\t10\t.\t+\t.\tID=b\n";
        Assert.That(GffParser.Parse(doc).Select(r => r.Attributes["ID"]), Is.EqualTo(new[] { "a" }));
        Assert.That(GffParser.ParseGff3(doc.Split('\n')).Select(r => r.Attributes["ID"]), Is.EqualTo(new[] { "a" }));
    }

    [Test]
    public void Parse_ImpliedFasta_GreaterThanLine_StopsFeatureParsing()
    {
        string doc = "##gff-version 3\nc\t.\tgene\t1\t10\t.\t+\t.\tID=a\n>c\nc\t.\tgene\t1\t10\t.\t+\t.\tID=b\n";
        Assert.That(GffParser.Parse(doc).Count(), Is.EqualTo(1));
    }

    [Test]
    public void Parse_Gff3_SkipsMalformedLines_KeepsGoodOnes()
    {
        string doc = "##gff-version 3\n" + Valid + "\nctg1\t.\tgene\t100\t1\t.\t+\t.\tID=bad\n" + Valid.Replace("g1", "g2") + "\n";
        Assert.That(GffParser.Parse(doc).Select(r => r.Attributes["ID"]), Is.EqualTo(new[] { "g1", "g2" }));
    }

    [Test]
    public void ParseGff3_CrLfLines_AndNullEntries()
    {
        var lines = new string?[] { "##gff-version 3\r", Valid + "\r", null, "", "# comment" };
        var recs = GffParser.ParseGff3(lines!).ToList();
        Assert.That(recs, Has.Count.EqualTo(1));
        Assert.That(recs[0].Attributes["ID"], Is.EqualTo("g1"));
    }

    [Test]
    public void ParseGff3_GffVersionDirective_DoesNotSwitchFormat()
    {
        // ParseGff3 is the GFF3 entry point: a "##gff-version 2" line must not turn tag=value into GFF2 reading.
        var recs = GffParser.ParseGff3(new[] { "##gff-version 2", Valid }).ToList();
        Assert.That(recs[0].Attributes.ContainsKey("id"), Is.False, "tags stay case-sensitive");
        Assert.That(recs[0].Attributes.ContainsKey("ID"), Is.True);
    }

    [Test]
    public void ParseGff3_NullLines_Throws() =>
        Assert.Throws<ArgumentNullException>(() => GffParser.ParseGff3(null!));

    [Test]
    public void Parse_Gtf_StaysLenient()
    {
        // GTF/GFF2 keep the historical reading (8 columns allowed, no strand/phase validation).
        var recs = GffParser.Parse("chr1\tsrc\texon\t5\t10\t.\t+\t.\tgene_id \"g\";\n", GffFormat.GTF).ToList();
        Assert.That(recs, Has.Count.EqualTo(1));
        Assert.That(recs[0].Attributes["gene_id"], Is.EqualTo("g"));
        Assert.That(GffParser.Parse("chr1\tsrc\texon\t5\t10\t.\t+\t.", GffFormat.GTF).Count(), Is.EqualTo(1));
    }

    [Test]
    public void BuildGeneModels_ParentWithEscapedComma_IsNotSplit()
    {
        string doc = "##gff-version 3\n" +
            "c\t.\tgene\t1\t100\t.\t+\t.\tID=a%2Cb\n" +
            "c\t.\texon\t1\t50\t.\t+\t.\tID=e1;Parent=a%2Cb\n";
        var model = GffParser.BuildGeneModels(GffParser.Parse(doc)).Single();
        Assert.That(model.Exons, Has.Count.EqualTo(1));
    }

    #endregion

    #region Encoder

    [Test]
    public void EncodeGff3Field_EncodesTabNewlineCrPercentControl_NotSpaceNorReserved()
    {
        Assert.That(EncodeGff3Field("a\tb\nc\rd%e\u0001f\u007Fg h;=&,"), Is.EqualTo("a%09b%0Ac%0Dd%25e%01f%7Fg h;=&,"));
    }

    [Test]
    public void EncodeGff3Field_AttributeReserved_AlsoEncodesSemicolonEqualsAmpersandComma()
    {
        Assert.That(EncodeGff3Field("a;b=c&d,e f", attributeReserved: true), Is.EqualTo("a%3Bb%3Dc%26d%2Ce f"));
    }

    [TestCase("chr1", "chr1")]
    [TestCase("chr 1", "chr%201")]
    [TestCase(">chr1", "%3Echr1")]
    [TestCase("a.:^*$@!+_?-|b", "a.:^*$@!+_?-|b")]
    [TestCase("c\u00e9", "c%C3%A9")]
    [TestCase("a,b;c=d", "a%2Cb%3Bc%3Dd")]
    public void EncodeGff3Seqid_EscapesEverythingOutsideAllowedSet(string seqid, string expected)
    {
        Assert.That(EncodeGff3Seqid(seqid), Is.EqualTo(expected));
    }

    [Test]
    public void FormatGff3Line_RoundTripsThroughParser_IncludingMultiValues()
    {
        Assert.That(TryParseGff3Line(Line("ctg%201", "s%C3%A9", "gene", "10", "20", "1.5", "-", ".", "ID=a%3Bb;Parent=m1,m2;Note=x%2Cy z"), out var r), Is.True);
        string written = FormatGff3Line(r);
        Assert.That(written, Is.EqualTo(Line("ctg%201", "s\u00e9", "gene", "10", "20", "1.5", "-", ".", "ID=a%3Bb;Parent=m1,m2;Note=x%2Cy z")));
        Assert.That(TryParseGff3Line(written, out var r2), Is.True);
        Assert.That(r2.Attributes, Is.EqualTo(r.Attributes));
        Assert.That(r2.AttributeValues!["Parent"], Is.EqualTo(new[] { "m1", "m2" }));
    }

    [Test]
    public void FormatGff3Line_HandBuiltRecord_CommaInSingleValueIsEncoded_EmptyValueOmitted_NoTagIsDot()
    {
        var rec = new GffRecord("c", "", "gene", 1, 5, null, '.', null,
            new Dictionary<string, string> { ["Note"] = "a,b", ["Empty"] = "" });
        Assert.That(FormatGff3Line(rec), Is.EqualTo("c\t.\tgene\t1\t5\t.\t.\t.\tNote=a%2Cb"));
        var none = new GffRecord("c", ".", "gene", 1, 5, null, '+', null, new Dictionary<string, string>());
        Assert.That(FormatGff3Line(none), Is.EqualTo("c\t.\tgene\t1\t5\t.\t+\t.\t."));
    }

    [Test]
    public void FormatGff3Line_StaleAttributeValues_AreIgnored()
    {
        var parsed = new GffRecord("c", ".", "x", 1, 2, null, '+', null,
            new Dictionary<string, string> { ["Parent"] = "changed" },
            new Dictionary<string, IReadOnlyList<string>> { ["Parent"] = new[] { "m1", "m2" } });
        Assert.That(FormatGff3Line(parsed), Does.EndWith("\tParent=changed"));
    }

    [Test]
    public void FormatGff3Line_ControlCharsAndSeqid_NeverBreakColumns()
    {
        var rec = new GffRecord("chr 1\t>", "s\ro", "ty\npe", 1, 2, null, '+', null,
            new Dictionary<string, string> { ["k\u0001"] = "v\tw" });
        string line = FormatGff3Line(rec);
        Assert.That(line.Split('\t'), Has.Length.EqualTo(9));
        Assert.That(line.Contains('\n'), Is.False);
        Assert.That(line.Contains('\r'), Is.False);
        Assert.That(line.Contains('\u0001'), Is.False);
        Assert.That(TryParseGff3Line(line, out var back), Is.True);
        Assert.That((back.Seqid, back.Source, back.Type), Is.EqualTo(("chr 1\t>", "s\ro", "ty\npe")));
        Assert.That(back.Attributes["k\u0001"], Is.EqualTo("v\tw"));
    }

    [TestCase('Z', 1, 2, null)]
    [TestCase('+', 0, 2, null)]
    [TestCase('+', 5, 4, null)]
    [TestCase('+', 1, 2, 3)]
    [TestCase('+', 1, 2, -1)]
    public void FormatGff3Line_InvalidFields_Throw(char strand, int start, int end, int? phase)
    {
        var rec = new GffRecord("c", ".", "x", start, end, null, strand, phase, new Dictionary<string, string>());
        Assert.Throws<ArgumentException>(() => FormatGff3Line(rec));
    }

    [Test]
    public void FormatGff3Line_EmptySeqidOrType_Throws()
    {
        Assert.Throws<ArgumentException>(() => FormatGff3Line(new GffRecord("", ".", "x", 1, 2, null, '+', null, new Dictionary<string, string>())));
        Assert.Throws<ArgumentException>(() => FormatGff3Line(new GffRecord("c", ".", "", 1, 2, null, '+', null, new Dictionary<string, string>())));
    }

    [Test]
    public void WriteToStream_Gff3_UsesSpecEncoding_AndWriteToFile_HasNoBom()
    {
        var rec = new GffRecord("chr 1", "s", "x", 1, 2, 0.25, '+', null, new Dictionary<string, string> { ["ID"] = "a;b" });
        var sw = new StringWriter();
        WriteToStream(sw, new[] { rec });
        Assert.That(sw.ToString(), Does.Contain("chr%201\ts\tx\t1\t2\t0.25\t+\t.\tID=a%3Bb"));

        string path = Path.Combine(Path.GetTempPath(), $"gff3-nobom-{Guid.NewGuid():N}.gff3");
        try
        {
            WriteToFile(path, new[] { rec });
            var bytes = File.ReadAllBytes(path);
            Assert.That(bytes.Take(3), Is.Not.EqualTo(new byte[] { 0xEF, 0xBB, 0xBF }));
            Assert.That(System.Text.Encoding.ASCII.GetString(bytes, 0, 14), Is.EqualTo("##gff-version "));
        }
        finally { File.Delete(path); }
    }

    #endregion

    #region Oracle: gt gff3validator

    private static bool GtAvailable()
    {
        try
        {
            using var p = Process.Start(new ProcessStartInfo("gt", "--version") { RedirectStandardOutput = true, RedirectStandardError = true });
            p!.WaitForExit(10000);
            return p.ExitCode == 0;
        }
        catch { return false; }
    }

    private static bool GtAccepts(string file)
    {
        using var p = Process.Start(new ProcessStartInfo("gt", $"gff3validator \"{file}\"") { RedirectStandardOutput = true, RedirectStandardError = true })!;
        p.StandardOutput.ReadToEnd(); p.StandardError.ReadToEnd();
        p.WaitForExit(30000);
        return p.ExitCode == 0;
    }

    [Test]
    public void Oracle_GtGff3Validator_AgreesWithTryParseGff3Line_AndWriterOutputValidates()
    {
        if (!GtAvailable()) Assert.Ignore("GenomeTools (gt) not installed");

        // Lines on which gt gff3validator is decisive (feature lines only; a ##sequence-region is not needed).
        var lines = new (string Line, bool Valid)[]
        {
            (Line("ctg1", ".", "gene", "1", "100", ".", "+", ".", "ID=g1"), true),
            (Line("ctg1", ".", "gene", "1", "100", "0.5", "-", ".", "ID=g2;Name=a b"), true),
            (Line("ctg1", ".", "gene", "1", "100", ".", "?", ".", "ID=g3"), true),
            (Line("ctg1", ".", "CDS", "1", "100", ".", "+", "2", "ID=c1"), true),
            (Line("ctg1", ".", "gene", "1", "100", ".", "+", ".", "ID=g4;ID=g5"), false),
            (Line("ctg1", ".", "gene", "1", "100", ".", "Z", ".", "ID=g6"), false),
            (Line("ctg1", ".", "gene", "100", "1", ".", "+", ".", "ID=g7"), false),
            (Line("ctg1", ".", "gene", "1", "100", ".", "+", "3", "ID=g8"), false),
            (Line("ctg1", ".", "gene", "1", "100", ".", "+", ".", "ID=g9", "ID=evil"), false),
            (Line("ctg1", ".", "gene", "1", "100", ".", "+", "."), false),
            (Line("ctg1", ".", "gene", "1", "100", "x", "+", ".", "ID=g10"), false),
        };

        string dir = Path.Combine(Path.GetTempPath(), $"gt-oracle-{Guid.NewGuid():N}");
        Directory.CreateDirectory(dir);
        try
        {
            for (int i = 0; i < lines.Length; i++)
            {
                string f = Path.Combine(dir, $"l{i}.gff3");
                File.WriteAllText(f, "##gff-version 3\n" + lines[i].Line + "\n");
                bool gt = GtAccepts(f);
                bool ours = TryParseGff3Line(lines[i].Line, out _);
                Assert.That(ours, Is.EqualTo(gt), $"line {i}: {lines[i].Line.Replace("\t", "<TAB>")}");
                Assert.That(gt, Is.EqualTo(lines[i].Valid), $"expectation for line {i}");
            }

            // Writer output (awkward seqid / attribute text) must be accepted by gt.
            var recs = new[]
            {
                new GffRecord("chr 1", "s;x", "gene", 1, 10, 1.5, '+', null, new Dictionary<string, string> { ["ID"] = "a;b=c&d,e\tf" }),
                new GffRecord(">odd|id", ".", "CDS", 3, 9, null, '-', 1, new Dictionary<string, string> { ["Alias"] = "m1,m2" },
                    new Dictionary<string, IReadOnlyList<string>> { ["Alias"] = new[] { "m1", "m2" } }),
            };
            string outFile = Path.Combine(dir, "out.gff3");
            using (var w = new StreamWriter(outFile)) WriteToStream(w, recs);
            Assert.That(GtAccepts(outFile), Is.True, File.ReadAllText(outFile));
        }
        finally { Directory.Delete(dir, true); }
    }

    #endregion
}
