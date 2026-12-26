// ONCO-FUSION-001 — the scripts that work on the results: exon numbers, VCF file, supporting alignments and expression of viruses of Arriba, fusions by cell of STAR-Fusion (review campaign 2026-09, B23, WP30 / A3-8, A3-17).
// The expected values come from EXECUTING the unmodified scripts of Arriba v2.5.1 (suhrig/arriba 02bfd7d, scripts/) and STAR-Fusion (b200123, util/sc/starF_partition_final_by_sc.pl, util/column_exclusions.pl) with bash, awk, samtools 1.19 and perl.
// Data: TestData/Oncology/fusion_scripts_oracle.jsonl.gz (fusion_scripts_oracle.py next to it).
// TestSpec: tests/TestSpecs/ONCO-FUSION-001.md   Evidence: docs/Evidence/ONCO-FUSION-001-Evidence.md

using System.Globalization;
using System.Text.Json;
using Seqeron.Genomics.IO;
using Seqeron.Genomics.Oncology;
using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
[Category("ONCO-FUSION-001")]
public class OncologyAnalyzer_FusionScripts_Tests
{
    // ------------------------------------------------------------------------------------------------ the executed scripts

    private static readonly Lazy<ILookup<string, JsonElement>> Oracle = new(() =>
        ArribaPipelineOracle.Resource("fusion_scripts_oracle.jsonl.gz").Select(line => JsonDocument.Parse(line).RootElement).ToLookup(c => c.GetProperty("kind").GetString()!));

    private static string[] Strings(JsonElement c, string name) => [.. c.GetProperty(name).EnumerateArray().Select(e => e.GetString()!)];

    private static string Text(IEnumerable<string> lines) => string.Concat(lines.Select(line => line + "\n"));

    private static (SequenceIO.SamHeader, SequenceIO.SamRecord[]) Sam(IEnumerable<string> lines)
    {
        (SequenceIO.SamHeader header, IEnumerable<SequenceIO.SamRecord> records) = SequenceIO.ReadSam(new StringReader(Text(lines)));
        return (header, records.ToArray());
    }

    private static string Written(Action<StringWriter> write)
    {
        using var writer = new StringWriter(CultureInfo.InvariantCulture);
        write(writer);
        return writer.ToString();
    }

    private static void ForEachCase(string kind, Action<JsonElement, string> compare)
    {
        Assert.That(Oracle.Value[kind].Count(), Is.EqualTo(16));
        Assert.Multiple(() =>
        {
            foreach (JsonElement c in Oracle.Value[kind])
            {
                compare(c, $"{kind} {c.GetProperty("case").GetInt32()}");
            }
        });
    }

    [Test]
    public void ExonNumbersAndVcf_EqualTheScripts()
    {
        int numbers = 0;
        ForEachCase("table", (c, name) =>
        {
            string[] fusions = Strings(c, "fusions");
            (string, string)[] genome = [.. c.GetProperty("genome").EnumerateArray().Select(e => (e[0].GetString()!, e[1].GetString()!))];
            IReadOnlyList<string> exons = AnnotateArribaExonNumbers(fusions, GffParser.Parse(Text(Strings(c, "gtf")), GffParser.GffFormat.GTF));
            Assert.That(exons, Is.EqualTo(Strings(c, "exons")), name);
            Assert.That(Written(w => WriteArribaVcf(w, fusions, genome, "file:///genome.fa")), Is.EqualTo(Text(Strings(c, "vcf"))), name);
            Assert.That(Written(w => WriteArribaVcf(w, exons, genome, "file:///genome.fa")), Is.EqualTo(Text(Strings(c, "exonVcf"))), name);
            numbers += exons.Skip(1).Sum(line => line.Split('\t')[30..].Count(n => n != "."));
        });
        Assert.That(numbers, Is.GreaterThan(50));
    }

    [Test]
    public void VirusExpression_EqualsTheScript()
    {
        int viruses = 0;
        ForEachCase("virus", (c, name) =>
        {
            // the script counts lines of the header as reads
            var options = new ArribaVirusExpressionOptions(OtherMappedReads: c.GetProperty("headerLines").GetInt32());
            foreach (JsonProperty variable in c.GetProperty("environment").EnumerateObject())
            {
                string text = variable.Value.GetString()!;
                double Number() => double.Parse(text, CultureInfo.InvariantCulture);
                options = variable.Name switch
                {
                    "VIRAL_CONTIGS" => options with { ViralContigs = text },
                    "MAX_LENGTH" => options with { KmerLength = (int)Number() },
                    "MAX_SHARED_KMERS" => options with { MaxSharedKmersPercent = Number() },
                    "MIN_COVERED_GENOME_PCT" => options with { MinCoveredGenomePercent = Number() },
                    "MIN_COVERED_GENOME_BASES" => options with { MinCoveredGenomeBases = Number() },
                    _ => throw new InvalidDataException(variable.Name)
                };
            }

            IReadOnlyList<ArribaVirusExpression> result = QuantifyArribaVirusExpression(Sam(Strings(c, "sam")), options);
            Assert.That(Written(w => WriteArribaVirusExpression(w, result)), Is.EqualTo(Text(Strings(c, "virus"))), name);
            viruses += result.Count;
        });
        Assert.That(viruses, Is.GreaterThan(15));
    }

    // Executed: quantify_virus_expression.sh with MIN_COVERED_GENOME_BASES=10. NC_9 comes first in the header and has 10 words of 12 bases (22 bases without the last word). NC_1 has two reads, one of which begins with the last bases
    // of that read: 13 bases are one common word (10 %, not more), 14 are two. In the last case both have one read with the same bases, and the contig that comes first in the header stays.
    [TestCase("TTAACCGTCAAGCTGATC", true, "NC_1\t100\t38\t0.38\t2\t5000000;NC_9\t100\t22\t0.22\t1\t2500000")]
    [TestCase("CTTAACCGTCAAGCTGATC", true, "NC_1\t100\t39\t0.39\t2\t5000000;NC_9\t100\t22\t0.22\t1\t2500000")]
    [TestCase("GCTTAACCGTCAAGCTGATC", true, "NC_1\t100\t40\t0.4\t2\t5000000")]
    [TestCase("GATTACAGGCTTAACCGTCAAG", false, "NC_9\t100\t22\t0.22\t1\t3.33333e+06")]
    public void VirusExpression_RelatedStrains_EqualTheScript(string read, bool hasSecondRead, string expected)
    {
        static string Read(string name, string contig, int position, string bases) => $"{name}\t0\t{contig}\t{position}\t60\t{bases.Length}M\t*\t0\t0\t{bases}\t*";
        List<string> sam = ["@SQ\tSN:NC_9\tLN:100", "@SQ\tSN:NC_1\tLN:100", Read("a", "NC_9", 1, "GATTACAGGCTTAACCGTCAAG"), Read("b", "NC_1", 1, read)];
        if (hasSecondRead)
        {
            sam.Add(Read("c", "NC_1", 50, "CCGATAGGACATTGACCAGT"));
        }

        // the script counts the line that samtools adds to the header (@PG) as a read
        IReadOnlyList<ArribaVirusExpression> result = QuantifyArribaVirusExpression(Sam([.. sam]), new ArribaVirusExpressionOptions(MinCoveredGenomeBases: 10, OtherMappedReads: 1));
        Assert.That(string.Join(';', result), Is.EqualTo(expected));
    }

    [Test]
    public void SupportingAlignments_EqualTheScript()
    {
        ForEachCase("reads", (c, name) =>
        {
            (SequenceIO.SamHeader, SequenceIO.SamRecord[]) alignments = Sam(Strings(c, "sam"));
            string[][] expected = [.. c.GetProperty("reads").EnumerateArray().Select(e => e.EnumerateArray().Select(r => r.GetString()!).ToArray())];
            string[][] actual = [.. Strings(c, "fusions").Skip(1).Select(line => line.Split('\t')).Select(f => GetArribaSupportingAlignments(Row(f[4], f[5], f[29]), alignments).Select(SequenceIO.FormatSamLine).ToArray())];
            Assert.That(actual, Is.EqualTo(expected), name);
        });
    }

    [Test]
    public void StarFusionByCell_EqualsTheScript() =>
        ForEachCase("cells", (c, name) =>
        {
            Assert.That(Written(w => WriteStarFusionOutputByCell(w, Strings(c, "table"))), Is.EqualTo(Text(Strings(c, "cells"))), name);
            Assert.That(Written(w => WriteStarFusionOutputByCell(w, Strings(c, "table"), abridged: true)), Is.EqualTo(Text(Strings(c, "abridged"))), $"{name} abridged");
        });

    // ------------------------------------------------------------------------------------------------ rules

    private static ArribaOutputRow Row(string breakpoint1, string breakpoint2, string reads = ".", string transcript1 = ".", string transcript2 = ".", string transcript = ".") => new()
    {
        Event = null!, Gene1 = "A", Gene2 = "B", Strand1 = "+/+", Strand2 = "-/-", Breakpoint1 = breakpoint1, Breakpoint2 = breakpoint2, Site1 = "CDS", Site2 = "CDS", Type = "translocation", ReadingFrame = ".", Tags = ".",
        RetainedProteinDomains = ".", ClosestGenomicBreakpoint1 = ".", ClosestGenomicBreakpoint2 = ".", GeneId1 = "a", GeneId2 = "b", TranscriptId1 = transcript1, TranscriptId2 = transcript2,
        Direction1 = BreakpointDirection.Downstream, Direction2 = BreakpointDirection.Upstream, Filters = ".", FusionTranscript = transcript, PeptideSequence = ".", ReadIdentifiers = reads
    };

    private static string[] Table(params ArribaOutputRow[] rows) => [ArribaOutputHeader, .. rows.Select(r => r.ToString())];

    private static IEnumerable<GffParser.GffRecord> Exons(params (int Start, int End, string Transcript, string Attributes)[] exons) => GffParser.Parse(
        Text(exons.Select(e => $"1\tx\texon\t{e.Start}\t{e.End}\t.\t+\t.\ttranscript_id \"{e.Transcript}\";{e.Attributes}")), GffParser.GffFormat.GTF);

    // annotate_exon_numbers.sh prints "." for the first two rows, because it compares 99995 with 100102 as text; for the exons with two bases between them it prints 2 with mawk and gawk.
    [TestCase("1:99995", "4")]
    [TestCase("1:100005", "4")]
    [TestCase("1:99988", "4")]
    [TestCase("1:99987", ".")]
    [TestCase("1:100102", "4")]
    [TestCase("1:100103", ".")]
    [TestCase("1:500151", "2")]
    [TestCase("1:700005", ".", Description = "exon without number")]
    [TestCase("1:800005", "9", Description = "a second attribute that ends with transcript_id, for which the script prints .")]
    public void AnnotateArribaExonNumbers_ComparesPositionsAsNumbers(string breakpoint, string expected)
    {
        IEnumerable<GffParser.GffRecord> annotation = Exons((99990, 100100, "T", " exon_number \"4\";"), (500100, 500150, "T", " exon_number 1;"), (500152, 500200, "T", " exon_number \"2\";"), (700000, 700100, "T", ""),
            (99000, 800000, "other", " exon_number \"9\";"), (800001, 800100, "T", " exon_number \"9\"; orig_transcript_id \"O\";"));
        IReadOnlyList<string> lines = AnnotateArribaExonNumbers(Table(Row(breakpoint, "1:500100", transcript1: "T")), annotation);
        Assert.That(lines, Is.EqualTo(new[] { ArribaOutputHeader + "\texon_number1\texon_number2", Row(breakpoint, "1:500100", transcript1: "T") + $"\t{expected}\t." }));
    }

    [Test]
    public void ArribaOutputLines_AreTheLinesOfTheFile()
    {
        // case 2001212 of arriba_output_oracle.txt.gz
        string[] lines = [.. ArribaPipelineOracle.Resource("arriba_output_oracle.txt.gz").SkipWhile(l => l != "CASE 2001212").TakeWhile(l => l != "ENDCASE")];
        ArribaPipelineOracle.Input input = ArribaPipelineOracle.Input.Parse(ArribaPipelineOracle.ByKind(lines));
        ArribaRun run = RunArriba(input.Assembly, input.Annotation, input.Records, input.ChimericRecords, input.Options);
        Assert.Multiple(() =>
        {
            Assert.That(Text(GetArribaOutputLines(run)), Is.EqualTo(Written(w => WriteArribaOutput(w, run))));
            Assert.That(Text(GetArribaOutputLines(run, discarded: true)), Is.EqualTo(Written(w => WriteArribaOutput(w, run, discarded: true))));
            Assert.That(GetArribaOutputRows(run), Is.Not.Empty);
            Assert.That(Written(w => WriteArribaVcf(w, GetArribaOutputLines(run), input.Assembly, "x")).Split('\n').Count(l => l.Contains("SVTYPE=BND", StringComparison.Ordinal)), Is.EqualTo(2 * GetArribaOutputRows(run).Count));
        });
    }

    /// <summary>The same alignments for the caller and for the scripts that work on its result, as in the example of Fusion_Gene_Detection.md. Before F173 the scripts found one record or none, without an error.</summary>
    [Test]
    public void AlignmentsOfAReader_AreRefusedAfterTheCaller_AndServeAllStepsAsAList()
    {
        string[] lines = [.. ArribaPipelineOracle.Resource("arriba_output_oracle.txt.gz").SkipWhile(l => l != "CASE 2001212").TakeWhile(l => l != "ENDCASE")];
        ArribaPipelineOracle.Input input = ArribaPipelineOracle.Input.Parse(ArribaPipelineOracle.ByKind(lines));
        (SequenceIO.SamHeader Header, IEnumerable<SequenceIO.SamRecord> Records) alignments = input.Records;
        ArribaRun run = RunArriba(input.Assembly, input.Annotation, alignments, input.ChimericRecords, input.Options);
        ArribaOutputRow[] rows = [.. GetArribaOutputRows(run)];
        Assert.That(rows, Is.Not.Empty);
        Assert.Throws<InvalidOperationException>(() => GetArribaSupportingAlignments(rows[0], alignments));
        Assert.Throws<InvalidOperationException>(() => QuantifyArribaVirusExpression(alignments));
        Assert.Throws<InvalidOperationException>(() => RunArriba(input.Assembly, input.Annotation, alignments, input.ChimericRecords, input.Options));

        alignments.Records = input.Records.Item2.ToList();
        ArribaRun again = RunArriba(input.Assembly, input.Annotation, alignments, input.ChimericRecords, input.Options);
        Assert.Multiple(() =>
        {
            Assert.That(GetArribaOutputLines(again), Is.EqualTo(GetArribaOutputLines(run)));
            int[] supporting = [.. rows.Select(row => GetArribaSupportingAlignments(row, alignments).Count)];
            Assert.That(supporting, Is.EqualTo(rows.Select(row => GetArribaSupportingAlignments(row, input.Records).Count)));
            Assert.That(supporting.Sum(), Is.GreaterThan(rows.Length));
        });
    }

    [Test]
    public void FusionsOfCells_FromCalls_EqualThoseOfTheTable()
    {
        FusionCandidate candidate = new("A", "B", 3, 0, 2, JunctionReadIds: ["AC@U1@r1", "AC@U1@r2", "GT@U2@r3"], SpanningFragmentIds: ["GT@U3@r4", "&CC@U4@r5"]);
        IReadOnlyList<FusionCall> calls = DetectFusions([candidate]);
        string[] lines = Written(w => WriteStarFusionOutputByCell(w, calls)).Split('\n');
        Assert.Multiple(() =>
        {
            Assert.That(calls, Has.Count.EqualTo(1));
            Assert.That(lines[0].Split('\t').Take(4), Is.EqualTo(new[] { "#FusionName", "Cell", "JunctionReadCount", "SpanningFragCount" }));
            Assert.That(lines[0], Does.Not.Contain("est_").And.Not.Contain("FFPM"));
            Assert.That(lines.Skip(1).Select(l => string.Join(' ', l.Split('\t').Take(4))), Is.EqualTo(new[] { "A--B AC 2 0", "A--B CC 0 1", "A--B GT 1 1", "" }));
            string[] kept = [.. lines[0].Split('\t').Except(["JunctionReads", "SpanningFrags"])];
            string[] abridged = Written(w => WriteStarFusionOutputByCell(w, calls, abridged: true)).Split('\n');
            Assert.That(abridged[0].Split('\t'), Is.EqualTo(kept).And.Length.EqualTo(lines[0].Split('\t').Length - 2));
            Assert.That(abridged, Has.Length.EqualTo(lines.Length));
        });
    }

    // ------------------------------------------------------------------------------------------------ invalid input

    [Test]
    public void InvalidInput_Throws()
    {
        (string, string)[] genome = [("1", "ACGT")];
        (SequenceIO.SamHeader, SequenceIO.SamRecord[]) sam = Sam(["@SQ\tSN:1\tLN:10"]);
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => AnnotateArribaExonNumbers([], []));
            Assert.Throws<ArgumentException>(() => AnnotateArribaExonNumbers([ArribaOutputHeader, "A\tB"], []));
            Assert.Throws<ArgumentException>(() => AnnotateArribaExonNumbers(Table(Row("1", "1:2")), []));
            Assert.Throws<ArgumentException>(() => AnnotateArribaExonNumbers(Table(Row("1:x", "1:2")), []));
            Assert.DoesNotThrow(() => WriteArribaVcf(TextWriter.Null, Table(Row("1:1", "1:4")), genome, ""));
            Assert.Throws<ArgumentException>(() => WriteArribaVcf(TextWriter.Null, Table(Row("1:1", "1:5")), genome, ""));
            Assert.Throws<ArgumentException>(() => WriteArribaVcf(TextWriter.Null, Table(Row("1:0", "1:4")), genome, ""));
            Assert.Throws<ArgumentException>(() => WriteArribaVcf(TextWriter.Null, Table(Row("2:1", "1:4")), genome, ""));
            Assert.Throws<ArgumentException>(() => WriteArribaVcf(TextWriter.Null, [ArribaOutputHeader + "\texon_number1\texon_number2", Row("1:1", "1:4").ToString()], genome, ""));
            Assert.Throws<ArgumentException>(() => GetArribaSupportingAlignments(Row("1:1", "2:1"), sam));
            Assert.Throws<ArgumentException>(() => QuantifyArribaVirusExpression(sam, new ArribaVirusExpressionOptions(KmerLength: 0)));
            Assert.Throws<ArgumentException>(() => WriteStarFusionOutputByCell(TextWriter.Null, Array.Empty<string>()));
            Assert.Throws<ArgumentException>(() => WriteStarFusionOutputByCell(TextWriter.Null, ["#FusionName\tJunctionReadCount"])); // the abridged table
            Assert.Throws<ArgumentException>(() => WriteStarFusionOutputByCell(TextWriter.Null, ["#FusionName\tJunctionReads\tSpanningFrags", "A--B\t."]));
            Assert.Throws<ArgumentNullException>(() => WriteStarFusionOutputByCell(TextWriter.Null, (IEnumerable<string>)null!));
            Assert.Throws<ArgumentNullException>(() => WriteArribaVcf(null!, [], genome, ""));
            Assert.Throws<ArgumentNullException>(() => QuantifyArribaVirusExpression((null!, [])));
        });
    }

    /// <summary>
    /// The script looks at the share of common words only for strains that have one, so a negative limit acts as 0 there; here it would also remove strains without a common word. "nan" and other negative limits have no meaning either.
    /// </summary>
    [Test]
    public void VirusExpression_OptionsOutOfRange_AreRefused()
    {
        (SequenceIO.SamHeader, SequenceIO.SamRecord[]) sam = Sam(["@SQ\tSN:NC_1\tLN:10"]);
        var defaults = new ArribaVirusExpressionOptions();
        Assert.Multiple(() =>
        {
            foreach (double value in new[] { -1, -1e-9, double.NaN, double.NegativeInfinity })
            {
                foreach ((string name, ArribaVirusExpressionOptions options) in new[]
                {
                    (nameof(defaults.MaxSharedKmersPercent), defaults with { MaxSharedKmersPercent = value }),
                    (nameof(defaults.MinCoveredGenomePercent), defaults with { MinCoveredGenomePercent = value }),
                    (nameof(defaults.MinCoveredGenomeBases), defaults with { MinCoveredGenomeBases = value }),
                })
                {
                    Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => QuantifyArribaVirusExpression(sam, options))!.ParamName, Is.EqualTo(name));
                }
            }

            Assert.That(Assert.Throws<ArgumentOutOfRangeException>(() => QuantifyArribaVirusExpression(sam, defaults with { OtherMappedReads = -1 }))!.ParamName, Is.EqualTo("OtherMappedReads"));
            Assert.Throws<ArgumentNullException>(() => QuantifyArribaVirusExpression(sam, defaults with { ViralContigs = null! }));
            Assert.That(QuantifyArribaVirusExpression(sam, new ArribaVirusExpressionOptions(".", 1, 0, 0, 0)), Is.Empty, "0 is a limit");
            Assert.That(QuantifyArribaVirusExpression(sam, defaults with { MaxSharedKmersPercent = double.PositiveInfinity }), Is.Empty);
        });
    }

    [Test]
    public void VirusExpression_DefaultsOfTheScript()
    {
        Assert.That(new ArribaVirusExpressionOptions(), Is.EqualTo(new ArribaVirusExpressionOptions("^[AN]C_", 12, 10, 5, 100, 0)));
        Assert.That(Written(w => WriteArribaVirusExpression(w, QuantifyArribaVirusExpression(Sam(["@SQ\tSN:1\tLN:10"])))), Is.EqualTo("VIRUS\tGENOME_SIZE\tCOVERED_BASES\tCOVERED_GENOME_FRACTION\tHIGH_QUALITY_ALIGNMENTS\tRPKM\n"));
    }
}
