// ONCO-FUSION-001 — the output files fusions.tsv and fusions.discarded.tsv (review campaign 2026-09, B23, WP19 / A2-8, A2-45).
// The expected lines come from EXECUTING the whole program Arriba v2.5.1 (suhrig/arriba 02bfd7d, source/, unmodified, htslib 1.22.1, hat-trie 0.6.0) on SAM, GTF, FastA, tag and GFF3 files.
// Data: TestData/Oncology/arriba_output_oracle.txt.gz (run18.sh ... rows, harness18.cpp, select19.py next to it), read by ArribaPipelineOracle.cs. The peptides with unknown bases are printed by harness13.cpp.
// TestSpec: tests/TestSpecs/ONCO-FUSION-001.md   Evidence: docs/Evidence/ONCO-FUSION-001-Evidence.md

using Seqeron.Genomics.IO;
using Seqeron.Genomics.Oncology;
using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_ArribaOutput_Tests
{
    // ------------------------------------------------------------------------------------------------ the executed original

    /// <summary>
    /// The text of both files, line by line, for cases that are made for them (genes with UTRs and open reading frames, a sample that differs from the reference, non-template bases). The lines of the cases of
    /// arriba_pipeline_oracle.txt.gz are compared in OncologyAnalyzer_ArribaPipeline_Tests. VIRAL: also proper pairs on two contigs, one of them viral (A2-45).
    /// ABORT: a hard-clipped primary alignment ends the original with an exception.
    /// </summary>
    [Test]
    public void OutputFiles_EqualArriba()
    {
        List<ArribaFindFusionsOracle.CaseResult> cases = ArribaPipelineOracle.StoredCases.Value.Output;
        Assert.Multiple(() =>
        {
            Assert.That(cases.SelectMany(c => c.Differences).Take(20), Is.Empty);
            Assert.That(cases, Has.Count.EqualTo(18));
            Assert.That(cases.SelectMany(c => c.Comparisons).GroupBy(c => c.Key).ToDictionary(g => g.Key, g => g.Sum(c => c.Value)), Is.EquivalentTo(new Dictionary<string, int>
            {
                ["ABORT"] = 1, ["DROW"] = 902, ["ERROR"] = 17, ["LENGTH"] = 17, ["MAPPED"] = 17, ["ROW"] = 81, ["STAGE"] = 1332, ["STRANDED"] = 13, ["VIRAL"] = 144, ["WARNINGS"] = 34
            }));
        });
    }

    private static readonly Lazy<Dictionary<string, string>[]> OracleRows = new(() => ArribaPipelineOracle.Resource("arriba_output_oracle.txt.gz")
        .Where(l => (l.StartsWith("ROW ", StringComparison.Ordinal) || l.StartsWith("DROW ", StringComparison.Ordinal)) && !l.Contains('#', StringComparison.Ordinal))
        .Select(l => ArribaOutputHeader.TrimStart('#').Split('\t').Zip(l[(l.IndexOf(' ', StringComparison.Ordinal) + 1)..].Split('\t')).ToDictionary(c => c.First, c => c.Second)).ToArray());

    [Test]
    public void OutputOracle_CoversTheColumns()
    {
        HashSet<string> Values(string column, params char[] separators) => OracleRows.Value.SelectMany(r => r[column].Split(separators)).ToHashSet();
        Assert.Multiple(() =>
        {
            Assert.That(Values("site1").Union(Values("site2")), Is.EquivalentTo(new[]
            {
                "CDS", "CDS/splice-site", "5'UTR", "5'UTR/splice-site", "3'UTR", "3'UTR/splice-site", "UTR", "UTR/splice-site", "exon", "exon/splice-site", "intron", "intergenic"
            }));
            Assert.That(Values("type"), Is.EquivalentTo(ArribaTypes.Keys.Except(["deletion/5'-5'", "deletion/3'-3'"]))); // these need breakpoints that are 400 kb apart
            Assert.That(Values("reading_frame"), Is.EquivalentTo(new[] { "in-frame", "out-of-frame", "stop-codon", "." }));
            Assert.That(Values("confidence"), Is.EquivalentTo(new[] { "low", "medium", "high" }));
            Assert.That(Values("tags", ','), Is.EquivalentTo(new[] { ".", "Mitelman", "CCLE", "tag_with_special|__", "zz", "~!" }));
            Assert.That(Values("strand1(gene/fusion)"), Is.EquivalentTo(new[] { "+/+", "+/-", "+/.", "-/+", "-/-", "-/.", "./+", "./-", "./." }));
            foreach (string part in new[] { "...", "___", "|", "[", "]", "-", "?", "(", ")", "^", "$" })
            {
                Assert.That(OracleRows.Value.Count(r => r["fusion_transcript"].Contains(part, StringComparison.Ordinal)), Is.GreaterThan(1), part);
            }

            Assert.That(OracleRows.Value.Select(r => r["peptide_sequence"].Count(c => c == '|')).ToHashSet(), Is.EquivalentTo(new[] { 0, 1, 2 }));
            Assert.That(OracleRows.Value.Count(r => r["peptide_sequence"].Contains('?', StringComparison.Ordinal)), Is.GreaterThan(1));
            Assert.That(OracleRows.Value.Count(r => r["gene1"].Contains("),", StringComparison.Ordinal)), Is.GreaterThan(1), "closest genes on both sides");
        });
    }

    // number of the combinations below with each type, printed by harness18.cpp ("from18 types")
    private static readonly Dictionary<string, int> ArribaTypes = new()
    {
        ["deletion"] = 88, ["deletion/3'-3'"] = 4, ["deletion/5'-5'"] = 4, ["deletion/read-through"] = 264, ["deletion/read-through/3'-3'"] = 12, ["deletion/read-through/5'-5'"] = 12, ["duplication"] = 268,
        ["duplication/3'-3'"] = 16, ["duplication/5'-5'"] = 16, ["duplication/ITD"] = 36, ["duplication/non-canonical_splicing"] = 48, ["inversion"] = 448, ["inversion/3'-3'"] = 240, ["inversion/5'-5'"] = 80,
        ["translocation"] = 1152, ["translocation/3'-3'"] = 192, ["translocation/5'-5'"] = 192
    };

    /// <summary>Every combination of contigs, directions, strands, intergenic partner, same gene, distance and splice sites; the checksum is that of the types in this order.</summary>
    [Test]
    public void GetArribaFusionType_EveryCombination_EqualsArriba()
    {
        int[] distances = [99, 100, 399_999, 400_000];
        var types = new List<string>();
        for (int n = 0; n < 2 * 4 * 4 * 3 * 2 * 4 * 4; n++)
        {
            int k = n;
            int Next(int count)
            {
                (k, int value) = Math.DivRem(k, count);
                return value;
            }

            BreakpointDirection NextDirection() => Next(2) == 1 ? BreakpointDirection.Upstream : BreakpointDirection.Downstream;
            int contig2 = Next(2);
            (BreakpointDirection direction1, BreakpointDirection direction2, bool forward1, bool forward2, int dummy) = (NextDirection(), NextDirection(), Next(2) == 1, Next(2) == 1, Next(3));
            var gene1 = new ArribaGene { Id = 0, Contig = 0, Start = 0, End = 2000, ForwardStrand = forward1, IsDummy = dummy == 1 };
            ArribaGene gene2 = Next(2) == 1 ? gene1 : new ArribaGene { Id = 1, Contig = contig2, Start = 0, End = 2000, ForwardStrand = forward2, IsDummy = dummy == 2 };
            types.Add(GetArribaFusionType(new ArribaFusionEvent
            {
                Gene1 = gene1, Gene2 = gene2, Contig1 = 0, Contig2 = contig2, Direction1 = direction1, Direction2 = direction2, Breakpoint1 = 1000, Breakpoint2 = 1000 + distances[Next(4)],
                Spliced1 = Next(2) == 1, Spliced2 = Next(2) == 1
            }));
        }

        ulong hash = types.SelectMany(t => t + "\n").Aggregate(14695981039346656037UL, (h, c) => unchecked((h ^ c) * 1099511628211UL));
        Assert.That(types.GroupBy(t => t).ToDictionary(g => g.Key, g => g.Count()), Is.EquivalentTo(ArribaTypes));
        Assert.That(hash, Is.EqualTo(456731800899845781UL));
    }

    // ------------------------------------------------------------------------------------------------ the typed row

    /// <summary>The example of docs/algorithms/Oncology/Fusion_Gene_Detection.md: the line that Arriba has written for the same files.</summary>
    [Test]
    public void GetArribaOutputRows_WorkedExample()
    {
        ArribaRun run = Run(new ArribaOptions());
        ArribaOutputRow row = GetArribaOutputRows(run).Single();
        Assert.Multiple(() =>
        {
            Assert.That((row.Gene1, row.Gene2, row.Strand1, row.Strand2, row.Breakpoint1, row.Breakpoint2, row.Site1, row.Site2), Is.EqualTo(("A", "B", "+/+", "+/+", "chr1:1200", "chr2:2201", "exon/splice-site", "exon/splice-site")));
            Assert.That((row.Type, row.SplitReads1, row.SplitReads2, row.DiscordantMates, row.Coverage1, row.Coverage2, row.Confidence), Is.EqualTo(("translocation", 8, 12, 2, (int?)15, (int?)22, ArribaConfidence.High)));
            Assert.That((row.ReadingFrame, row.Tags, row.RetainedProteinDomains, row.ClosestGenomicBreakpoint1, row.ClosestGenomicBreakpoint2, row.PeptideSequence), Is.EqualTo((".", ".", ".", ".", ".", ".")));
            Assert.That((row.GeneId1, row.GeneId2, row.TranscriptId1, row.TranscriptId2, row.Direction1, row.Direction2), Is.EqualTo(("A", "B", "A1", "B1", BreakpointDirection.Downstream, BreakpointDirection.Upstream)));
            Assert.That(row.Filters, Is.EqualTo("."));
            Assert.That(row.FusionTranscript, Is.EqualTo("GTTAGGGTCCGAATTCGGCCGCTACCGACAACACAGGCAACTATGGAGCATAGCTTC...GGTACGCGTCCTGATCAAGAGACCCTAGATTTAGCTTACATCAATTTATGTCTCGCCCCATAGGTCTCCGATGGCCGCAC|CCCCTACCCATTCGGGCCAGTTTTCTGCACCACTTAAGCCACAATGACTTGAGGTTCGGAGCGTGGATGATAGCCATAGCCAAGAACG...ACATACGAAGGCAAACTCTTATCATGAAGCTGATTCGTTATCTGCGCGCCGAATCTTCA"));
            Assert.That(row.ReadIdentifiers.Split(','), Has.Length.EqualTo(22));
            Assert.That(row.Event, Is.SameAs(run.Remaining.Single()));
            Assert.That(GetArribaOutputRows(run, discarded: true).Select(r => (r.Filters, r.FusionTranscript, r.ReadIdentifiers, r.TranscriptId1)), Is.All.EqualTo(("relative_support", ".", ".", ".")));
        });
    }

    private static ArribaRun Run(ArribaOptions options, string changeGtf = "")
    {
        ((string, string)[] assembly, string gtf, string sam) = OncologyAnalyzer_ArribaPipeline_Tests.Example();
        return RunArriba(assembly, BuildFusionGeneAnnotation(GffParser.Parse(gtf + changeGtf, GffParser.GffFormat.GTF)), SequenceIO.ReadSam(new StringReader(sam)), options: options);
    }

    [Test]
    public void WriteArribaOutput_WritesHeaderAndLines()
    {
        ArribaRun run = Run(new ArribaOptions { PrintExtraInfoForDiscardedFusions = true });
        using var fusions = new StringWriter { NewLine = "\r\n" };
        using var discarded = new StringWriter();
        WriteArribaOutput(fusions, run);
        WriteArribaOutput(discarded, run, discarded: true);
        Assert.Multiple(() =>
        {
            Assert.That(fusions.ToString(), Is.EqualTo($"{ArribaOutputHeader}\n{GetArribaOutputRows(run).Single()}\n")); // \n on every system
            Assert.That(discarded.ToString().Split('\n'), Has.Length.EqualTo(1 + 2 + 1));
            Assert.That(discarded.ToString().Split('\n')[1].Split('\t')[^1], Is.Not.EqualTo("."));
        });
    }

    [Test]
    public void WriteArribaOutput_InvalidArguments()
    {
        ArribaRun run = Run(new ArribaOptions { ProteinDomains = ["chr1\tx\tx\t1101\t1200\t.\t+\t.\tName=d;gene_id=Z;gene_name=Z"] });
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => GetArribaOutputRows(null!));
            Assert.Throws<ArgumentNullException>(() => WriteArribaOutput(null!, run));
            Assert.Throws<ArgumentNullException>(() => GetArribaFusionType(null!));
            Assert.That(Assert.Throws<ArgumentException>(() => GetArribaOutputRows(run))!.Message, Does.Contain("No protein domain belongs to a gene")); // "failed to parse GFF3 file" in the original
        });
    }

    /// <summary>The names, sites and isoforms of the output come from the gene models, which genes made by the caller do not have.</summary>
    [Test]
    public void GetArribaOutputRows_GenesWithoutModel_Throws()
    {
        ((string Name, string Sequence)[] assembly, string gtf, string sam) = OncologyAnalyzer_ArribaPipeline_Tests.Example();
        Dictionary<int, string> sequences = assembly.Select((c, i) => (c.Sequence, i)).ToDictionary(c => c.i, c => c.Sequence);
        ArribaGeneAnnotation annotation = BuildArribaGeneAnnotation(BuildFusionGeneAnnotation(GffParser.Parse(gtf, GffParser.GffFormat.GTF)), assembly.Select(c => c.Name).ToArray(), sequences);
        ArribaGene[] genes = annotation.Genes.Select(g => new ArribaGene { Id = g.Id, Contig = g.Contig, Start = g.Start, End = g.End, ForwardStrand = g.ForwardStrand, Name = g.Name, ExonicLength = g.ExonicLength }).ToArray();
        ArribaExon[] exons = annotation.ExonIndex.Exons.Select(e => new ArribaExon { Gene = genes[e.Gene.Id], Start = e.Start, End = e.End, HasPreviousExon = e.HasPreviousExon, HasNextExon = e.HasNextExon, NextExonStart = e.NextExonStart }).ToArray();
        var own = new ArribaGeneAnnotation(genes, exons, annotation.Contigs);
        ArribaRun run = RunArriba(ReadArribaChimericAlignments(own, sequences, SequenceIO.ReadSam(new StringReader(sam))), own, sequences);
        Assert.That(run.Remaining, Has.Count.EqualTo(1));
        Assert.That(Assert.Throws<ArgumentException>(() => GetArribaOutputRows(run))!.Message, Does.StartWith("The gene A has no gene model"));
    }

    // ------------------------------------------------------------------------------------------------ functions of ONCO-FUSION-003 that share their code with the output table

    /// <summary>
    /// harness13.cpp on these four genes (genome in <see cref="Genome"/>). Arriba replaces unknown bases by question marks before it translates; the C# code left them out, which shifted the reading frame
    /// (MQYGlsllh|eifNTQSCGFGDLKPIDC for the first one). At 680 only gene C has an exon, although an exon of D belongs to a transcript with the same identifier: intron, not CDS; D has no coding region.
    /// </summary>
    [TestCase("B", 404, "", BreakpointSite.Cds, "MQYG??PYCM|KS?NTQSCGFGDLKPIDC", BreakpointFrameStatus.InFrame)]
    [TestCase("B", 406, "", BreakpointSite.Cds, "MQYG??PYCM|if?ysilrvr*", BreakpointFrameStatus.OutOfFrame)]
    [TestCase("B", 404, "AN", BreakpointSite.Cds, "MQYG??PYCM|?|nl?ilnpagsvt*", BreakpointFrameStatus.OutOfFrame)]
    [TestCase("D", 680, "", BreakpointSite.Intron, "MQYG??PYCM|ialn*", BreakpointFrameStatus.OutOfFrame)]
    [TestCase("D", 750, "", BreakpointSite.Exon, "MQYG??PYCM|*", BreakpointFrameStatus.OutOfFrame)]
    [TestCase("D", 570, "", BreakpointSite.Exon, "MQYG??PYCM|vpss*", BreakpointFrameStatus.OutOfFrame)]
    [TestCase("C", 680, "", BreakpointSite.Cds, "MQYG??PYCM|ialn*", BreakpointFrameStatus.OutOfFrame)]
    public void ResolveFusionTranscripts_UnknownBasesAndSharedTranscriptIdentifiers_EqualArriba(string gene3, long position3, string nonTemplateBases, BreakpointSite site3, string peptide, BreakpointFrameStatus frame)
    {
        string Line(string feature, int start, int end, string gene, string transcript) => $"chr1\tx\t{feature}\t{start}\t{end}\t.\t+\t.\tgene_id \"{gene}\"; transcript_id \"{transcript}\"; gene_name \"{gene}\";\n";
        string gtf = Line("exon", 101, 160, "A", "TA") + Line("CDS", 101, 160, "A", "TA") + Line("exon", 401, 460, "B", "TB") + Line("CDS", 401, 460, "B", "TB")
            + Line("exon", 601, 700, "C", "TC") + Line("CDS", 601, 700, "C", "TC") + Line("exon", 561, 580, "D", "TC") + Line("exon", 741, 760, "D", "TC");
        FusionGeneAnnotation annotation = BuildFusionGeneAnnotation(GffParser.Parse(gtf, GffParser.GffFormat.GTF));

        FusionTranscriptResolution result = ResolveFusionTranscripts(annotation, annotation.FindGene("A")!, new FusionGenomicBreakpoint("chr1", 130, BreakpointDirection.Downstream), annotation.FindGene(gene3)!,
            new FusionGenomicBreakpoint("chr1", position3, BreakpointDirection.Upstream), new FusionTranscriptOptions((_, start, end) => Genome[(int)(start - 1)..(int)end], NonTemplateBases: nonTemplateBases));

        Assert.Multiple(() =>
        {
            Assert.That((result.Site5Prime, result.Site3Prime), Is.EqualTo((BreakpointSite.Cds, site3)));
            Assert.That((result.Pairs.Single().FusionPeptide, result.Pairs.Single().FrameStatus), Is.EqualTo((peptide, frame)));
        });
    }

    private const string Genome = 
        "GGATCACAGTCTACACTGCTCACTCCAACCCCGGCCCCTGAGTCCGAGGAGAGGGTGCTTCAGAGTATGTATACCACTGGGTAGGATACGGCGGAGGGCAATGCAATACGGTNCTATNCCCTACTGCATGCTCTTGTGGTTCATCTGCATGGAGAGGGTG"
        + "GGCATGGGTGGGGGTGCTGGCCCGTGATCTGGACCTCCCATCCACAGCTCATTGTACCGAGTGTAGAGAGGGGCTTGTCCTTCCAGATAGCGTTTCTGTTTCGGTGTAGGTGCTAATCGACTATGCTACTGCGGTTAACGGGGATGGCAAGTACATTTTT"
        + "TCGTAGATGTGCCTTGCTAACGAAAGTATTAAACACGTCCCTCACAATAGAATCATAGTTGGACGCGCGACGGCCGTTCCATGAAATCTTTNAATACTCAATCCTGCGGGTTCGGTGACCTAAAACCCATTGATTGTGTTACCCAGTTCGAGCGCATAGG"
        + "GAATTCAGGTCCACACATGGCTGGATCCCCATGATATTCAAGAACTATACATTAAGTTGAACCTCCAGAACACATGTTTCAGTCACGTAGTGCCATCATCGATCACGGAATGTAGCATCAATGATCGAGCCGTGGAAAAAACGTGACTCGCGGACCAGCC"
        + "TTTAGGTCTTCTACTTAACTACAACTGTTCCGCGGCGGCATTGCCCTTAACTAGCGTTACTAACTAGAGTTTTACTGACGGAAAGTGAGCAAAGGCTAACGTTATTCCGTGAGCACGGGACATCCATTCTTCGTGAGCTACAGCTCGAGAATCAGCTTCT";
}
