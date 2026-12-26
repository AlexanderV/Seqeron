// ONCO-FUSION-003 — from an event of RunArriba to its isoforms, cDNA and protein domains (review campaign 2026-09, B23, WP35 / A5-2).
// Expected values come from EXECUTED originals:
//  * Arriba v2.5.1 (suhrig/arriba 02bfd7d), whole program: strands, sites, isoforms, reading_frame, peptide_sequence and retained_protein_domains of TestData/Oncology/arriba_output_oracle.txt.gz;
//  * AGFusion 1.5.0 with pyensembl 2.47.0, which reads the same lines with its own parser for Arriba: TestData/Oncology/arriba_rows_agfusion_oracle.tsv.gz (arriba_rows_agfusion_oracle.py);
//  * STAR-Fusion b200123, fusion_to_coding_region_effect.pl: starfusion_coding_effect_oracle.txt.gz.
// TestSpec: tests/TestSpecs/ONCO-FUSION-003.md   Evidence: docs/Evidence/ONCO-FUSION-003-Evidence.md

using System.Globalization;
using Seqeron.Genomics.IO;
using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_ArribaEventTranscripts_Tests
{
    /// <summary>A line of fusions.tsv (first) or fusions.discarded.tsv of the original with the row and the resolution of the library.</summary>
    /// <param name="Number">Number of the line in both files together, from 0.</param>
    /// <param name="HasExtraInfo">The original wrote the columns that it leaves out for discarded events without <c>-X</c>.</param>
    private sealed record Line(string Case, int Number, bool HasExtraInfo, string[] Columns, ArribaOutputRow Row, FusionTranscriptResolution Resolution, ArribaRun Run)
    {
        private static readonly string[] Header = ArribaOutputHeader.Split('\t');

        public string this[string column] => Columns[Array.IndexOf(Header, column)];

        public override string ToString() => $"{Case}:{Number} {string.Join(' ', Columns.Take(29))}";
    }

    private static readonly Lazy<Line[]> Lines = new(() => OncologyAnalyzer_ArribaOutput_Tests.StoredOutputCases.Value.Where(c => c.Contains("DROW")).SelectMany(stored =>
    {
        ArribaPipelineOracle.Input input = ArribaPipelineOracle.Input.Parse(stored);
        ArribaRun run = RunArriba(input.Assembly, input.Annotation, input.Records, input.ChimericRecords, input.Options);
        string[] expected = [.. stored["ROW"].Skip(1), .. stored["DROW"].Skip(1)]; // without the header
        ArribaOutputRow[] rows = [.. GetArribaOutputRows(run), .. GetArribaOutputRows(run, discarded: true)];
        Assert.That(rows, Has.Length.EqualTo(expected.Length));
        return rows.Zip(expected, (row, line) => (row, line)).Select((x, i) =>
            new Line(stored["CASE"].Single(), i, i < run.Remaining.Count || run.Options.PrintExtraInfoForDiscardedFusions, x.line.Split('\t'), x.row, ResolveFusionTranscripts(x.row, run), run));
    }).ToArray());

    /// <summary>The reads show the end of a gene that is not joined if the predicted strand is right: the original has guessed the 5' gene of a read-through event.</summary>
    private static bool IsWrongEnd(Line l) =>
        (l.Resolution.FivePrimeSense && l.Row.Direction1 == BreakpointDirection.Downstream != l["strand1(gene/fusion)"].EndsWith('+'))
        || (l.Resolution.FivePrimeSense && l.Resolution.ThreePrimeSense && l.Row.Direction2 == BreakpointDirection.Upstream != l["strand2(gene/fusion)"].EndsWith('+'));

    /// <summary>The run has no sequence of contigs that are not of interest.</summary>
    private static bool HasSequences(Line l) => l.Run.Assembly.ContainsKey(l.Row.Event.Contig1) && l.Run.Assembly.ContainsKey(l.Row.Event.Contig2);

    // ------------------------------------------------------------------------------------------------ Arriba

    /// <summary>Senses, sites and isoforms of every line of both files, for remaining and discarded events, with and without prediction of the strands, for genes and intergenic regions.</summary>
    [Test]
    public void ResolveFusionTranscripts_ArribaEvent_HasTheSitesStrandsAndIsoformsOfArriba()
    {
        static string Site(BreakpointSite s) => s switch
        {
            BreakpointSite.Cds => "CDS", BreakpointSite.FivePrimeUtr => "5'UTR", BreakpointSite.ThreePrimeUtr => "3'UTR", BreakpointSite.Utr => "UTR", BreakpointSite.Exon => "exon", BreakpointSite.Intergenic => "intergenic", _ => "intron"
        };
        static bool IsSense(string strands) => strands[0] != '.' && strands[0] == strands[2];
        var mismatches = new List<string>();
        foreach (Line l in Lines.Value)
        {
            FusionTranscriptResolution r = l.Resolution;
            string expected = string.Join(' ', l["site1"].Split('/')[0], l["site2"].Split('/')[0], IsSense(l["strand1(gene/fusion)"]), IsSense(l["strand2(gene/fusion)"]));
            string actual = string.Join(' ', Site(r.Site5Prime), Site(r.Site3Prime), r.FivePrimeSense, r.ThreePrimeSense);
            if (l.HasExtraInfo)
            {
                expected += $" {l["transcript_id1"]} {l["transcript_id2"]}";
                actual += $" {r.Selected?.FivePrime.TranscriptId ?? "."} {r.ThreePrimeTranscript?.TranscriptId ?? "."}";
            }

            if (actual != expected || (r.Selected?.ThreePrime is { } three && three != r.ThreePrimeTranscript))
            {
                mismatches.Add($"{l} <> {actual}");
            }
        }

        // the strand of the gene is a dot for an intergenic region; "intergenic" is also the site of a breakpoint outside of the gene that its reads belong to
        static string Partner(string strands) => strands[0] == '.' ? "none" : strands[2] == '.' ? "unknown" : IsSense(strands) ? "sense" : "antisense";
        static string Kind(Line l) => $"{Partner(l["strand1(gene/fusion)"])} {Partner(l["strand2(gene/fusion)"])}";
        Assert.Multiple(() =>
        {
            Assert.That(mismatches, Is.Empty);
            Assert.That(Lines.Value.GroupBy(Kind).ToDictionary(g => g.Key, g => (g.Count(), g.Count(l => l.Resolution.Pairs.Count > 0), g.Count(l => l.Resolution.Selected is not null))), Is.EquivalentTo(new Dictionary<string, (int, int, int)>
            {
                ["sense sense"] = (718, 698, 364), ["sense antisense"] = (45, 0, 34), ["sense none"] = (227, 0, 120), ["antisense sense"] = (21, 0, 0), ["antisense antisense"] = (52, 0, 0), ["none sense"] = (27, 0, 0), ["none antisense"] = (40, 0, 0),
                ["antisense none"] = (9, 0, 0), ["none none"] = (57, 0, 0), ["unknown unknown"] = (88, 0, 0), ["none unknown"] = (50, 0, 0), ["unknown none"] = (36, 0, 0)
            }));
            Assert.That(Lines.Value.Select(l => l.Resolution.Selected).OfType<FusionTranscriptPair>().Where(p => p.ThreePrime is null).Select(p => p.FusionCdna), Is.All.Null);
            Assert.That(Lines.Value.Where(l => l["strand2(gene/fusion)"][0] == '.' && l.Resolution.Selected is not null).Select(l => (l.Resolution.Site3Prime, l.Resolution.Selected!.ThreePrime, l.Resolution.Selected.Breakpoint.Gene3Prime)),
                Is.All.EqualTo((BreakpointSite.Intergenic, (FusionTranscript?)null, "?")));
            Assert.That(Lines.Value.Count(l => !l.HasExtraInfo), Is.EqualTo(153), "without the names of the isoforms");
        });
    }

    /// <summary>
    /// <c>reading_frame</c> and <c>peptide_sequence</c>. The original translates what the reads show; the resolution translates the isoforms with the bases of the reference. So the frames can differ where a read differs from the reference (the 13 lines here), and, in none of these lines,
    /// where the reads do not reach a stop codon of the isoform or have other exons (Fusion_Breakpoint_Analysis.md). The
    /// peptides are equal when the reads show nothing else and Arriba fills the gaps between them (<c>-I</c>).
    /// </summary>
    [Test]
    public void ResolveFusionTranscripts_ArribaEvent_HasTheFrameAndPeptideOfArriba()
    {
        var counts = new Dictionary<string, int>();
        var mismatches = new List<string>();
        foreach (Line l in Lines.Value.Where(l => l.HasExtraInfo))
        {
            FusionTranscriptResolution r = l.Resolution;
            string frame = r.FrameStatus switch { BreakpointFrameStatus.InFrame => "in-frame", BreakpointFrameStatus.OutOfFrame => "out-of-frame", BreakpointFrameStatus.StopCodon => "stop-codon", _ => "." };
            string reads = l["fusion_transcript"].Replace("___", "", StringComparison.Ordinal); // an intron
            bool isSampleDifferent = reads.Any(c => char.IsAsciiLetterLower(c) || c is '-' or '[' or '?'), hasGap = reads.Contains("...", StringComparison.Ordinal), isFilled = l.Run.Options.FillSequenceGaps;
            string kind = !HasSequences(l) ? "no reference sequence" : !r.IsJunctionExact ? "no split reads" : IsWrongEnd(l) ? "wrong end" : isSampleDifferent ? "other bases in the reads" : hasGap || !isFilled ? "gaps" : "complete";
            string result = l["reading_frame"] == frame ? "equal" : (l["reading_frame"], frame) switch { (".", _) => "Arriba gives none", (_, ".") => "Arriba only", _ => "different" };
            counts[$"{kind}: {result}"] = counts.GetValueOrDefault($"{kind}: {result}") + 1;
            bool isPeptideEqual = l["peptide_sequence"] == (r.FrameStatus == BreakpointFrameStatus.StopCodon ? "." : r.Selected?.FusionPeptide ?? ".");
            if ((result == "different" && kind != "other bases in the reads") || (kind == "complete" && result == "equal" && !isPeptideEqual)
                || (kind == "no split reads" && (r.FrameStatus != BreakpointFrameStatus.NotPredicted || r.Selected?.FusionPeptide is not null || (l["reading_frame"] != "." && !isFilled))))
            {
                mismatches.Add($"{l} <> {frame} {r.Selected?.FusionPeptide}");
            }
        }

        Assert.Multiple(() =>
        {
            Assert.That(mismatches, Is.Empty);
            Assert.That(counts, Is.EquivalentTo(new Dictionary<string, int>
            {
                ["complete: equal"] = 48, ["gaps: equal"] = 89, ["gaps: Arriba gives none"] = 4, ["other bases in the reads: equal"] = 231, ["other bases in the reads: Arriba gives none"] = 14, ["other bases in the reads: different"] = 13,
                ["no split reads: equal"] = 665, ["no split reads: Arriba only"] = 10, ["wrong end: equal"] = 8, ["wrong end: Arriba only"] = 3, ["no reference sequence: equal"] = 119, ["no reference sequence: Arriba gives none"] = 13
            }));
        });
    }

    // ------------------------------------------------------------------------------------------------ AGFusion

    /// <summary>
    /// AGFusion reads the table of Arriba, whose positions are 1-based; the event has the same positions 0-based. The cDNA of every pair of isoforms is the same (up to the documented base at the edge of an exon), and it is another one for most pairs if the
    /// positions of the event are given to the overload with <see cref="FusionGenomicBreakpoint"/> as they are.
    /// </summary>
    [Test]
    public void ResolveFusionTranscripts_ArribaEvent_HasTheCdnaOfAgFusion()
    {
        string[][] oracle = ArribaPipelineOracle.Resource("arriba_rows_agfusion_oracle.tsv.gz").Select(l => l.Split('\t')).ToArray();
        Dictionary<(string, string), string> exons = oracle.Where(o => o[0] == "TRANSCRIPT").ToDictionary(o => (o[1], o[2]), o => o[3]);
        Dictionary<(string, string, string, string), string[]> agFusion = oracle.Where(o => o[0] != "TRANSCRIPT").ToDictionary(o => (o[0], o[1], o[2], o[3]));
        var mismatches = new List<string>();
        int equal = 0, outside = 0, edges = 0, withoutSequence = 0, otherModels = 0, withInsertion = 0, inexact = 0, wrongIfZeroBased = 0;
        foreach (Line l in Lines.Value)
        {
            int position5 = int.Parse(l["breakpoint1"].Split(':')[^1], CultureInfo.InvariantCulture), position3 = int.Parse(l["breakpoint2"].Split(':')[^1], CultureInfo.InvariantCulture);
            bool HasSameExons(FusionTranscript t) => exons.GetValueOrDefault((l.Case, t.TranscriptId)) == string.Join(' ', t.Exons.Select(e => $"{e.Start}-{e.End}"));
            var written = new Lazy<Dictionary<(FusionTranscript, FusionTranscript?), string?>>(() => CdnaOf(ResolveWrittenPositions(l, 0)));
            var shifted = new Lazy<Dictionary<(FusionTranscript, FusionTranscript?), string?>>(() => CdnaOf(ResolveWrittenPositions(l, -1)));
            foreach (FusionTranscriptPair p in l.Resolution.Pairs)
            {
                if (!HasSameExons(p.FivePrime) || !HasSameExons(p.ThreePrime!))
                {
                    otherModels++; // -G, or exons of the transcript overlap or have several contigs or genes
                    continue;
                }

                string[] e = agFusion[(l.Case, l.Number.ToString(CultureInfo.InvariantCulture), p.FivePrime.TranscriptId, p.ThreePrime!.TranscriptId)];
                if (e[4] == "outside" || !HasSequences(l))
                {
                    outside += e[4] == "outside" ? 1 : 0;
                    withoutSequence += e[4] == "outside" ? 0 : 1;
                    Assert.That((p.RetainedFivePrimeCdna, p.RetainedThreePrimeCdna, p.FusionCdna), Is.EqualTo(((string?)null, (string?)null, (string?)null)));
                    continue;
                }

                string edge5 = IsExonEdge(p.FivePrime, position5, first: true) ? p.RetainedFivePrimeCdna![^1..] : "", edge3 = IsExonEdge(p.ThreePrime, position3, first: false) ? p.RetainedThreePrimeCdna![..1] : "";
                edges += edge5.Length + edge3.Length;
                int junction5 = int.Parse(e[6], CultureInfo.InvariantCulture);
                if (p.RetainedFivePrimeCdna!.Length != junction5 + edge5.Length || p.FusionCdna != e[8].Insert(junction5, edge5 + edge3) || p.FusionCdna != written.Value[(p.FivePrime, p.ThreePrime)]
                    || (p.FivePrimeLocation == FusionJunctionLocation.Intron, p.ThreePrimeLocation == FusionJunctionLocation.Intron) != (e[4] == "intron", e[5] == "intron"))
                {
                    mismatches.Add($"{l} {p.FivePrime.TranscriptId} {p.ThreePrime.TranscriptId}");
                }

                equal++;
                withInsertion += l["fusion_transcript"].Count(c => c == '|') == 2 ? 1 : 0;
                inexact += l.Resolution.IsJunctionExact ? 0 : 1;
                wrongIfZeroBased += shifted.Value.GetValueOrDefault((p.FivePrime, p.ThreePrime)) != p.FusionCdna ? 1 : 0;
            }
        }

        // AGFusion joins the genes of every line. The library has no pairs when a gene is transcribed in antisense or unknown direction, or when the reads show the wrong end of a gene.
        ILookup<(string, string), string[]> agFusionRows = oracle.Where(o => o[0] != "TRANSCRIPT").ToLookup(o => (o[0], o[1]));
        Line[] without = Lines.Value.Where(l => l.Resolution.Pairs.Count == 0 && agFusionRows.Contains((l.Case, l.Number.ToString(CultureInfo.InvariantCulture)))).ToArray();
        Assert.Multiple(() =>
        {
            Assert.That(mismatches, Is.Empty);
            Assert.That((equal, outside, edges, withoutSequence, otherModels, withInsertion, inexact), Is.EqualTo((3617, 1351, 127, 431, 818, 303, 2447)));
            Assert.That(wrongIfZeroBased, Is.EqualTo(3004), "without the +1");
            Assert.That((without.Length, without.Count(l => !l.Resolution.FivePrimeSense || !l.Resolution.ThreePrimeSense), without.Count(l => l.Resolution is { FivePrimeSense: true, ThreePrimeSense: true } && IsWrongEnd(l))), Is.EqualTo((205, 185, 20)));
        });

        static Dictionary<(FusionTranscript, FusionTranscript?), string?> CdnaOf(FusionTranscriptResolution r) => r.Pairs.ToDictionary(p => (p.FivePrime, p.ThreePrime), p => p.FusionCdna);
        static bool IsExonEdge(FusionTranscript transcript, long position, bool first) => transcript.Exons.Any(x => position == (first == transcript.OnForwardStrand ? x.Start : x.End));
    }

    /// <summary>The overload with explicit breakpoints for the text of the line; with a shift of -1 it gets the positions of the event, as from a caller who does not convert them.</summary>
    private static FusionTranscriptResolution ResolveWrittenPositions(Line l, int shift)
    {
        (ArribaGene five, ArribaGene three) = l.Row.Event.TranscriptStartsInGene1 ? (l.Row.Event.Gene1, l.Row.Event.Gene2) : (l.Row.Event.Gene2, l.Row.Event.Gene1);
        (FusionGenomicBreakpoint at5, FusionTranscribedStrand strand5) = OncologyAnalyzer_ArribaOutput_Tests.PartnerOf(l["breakpoint1"], l.Row.Direction1, l["strand1(gene/fusion)"]);
        (FusionGenomicBreakpoint at3, FusionTranscribedStrand strand3) = OncologyAnalyzer_ArribaOutput_Tests.PartnerOf(l["breakpoint2"], l.Row.Direction2, l["strand2(gene/fusion)"]);
        string? Reference(string chromosome, long start, long end)
        {
            string sequence = l.Run.Assembly[five.Source!.Chromosome == chromosome ? five.Contig : three.Contig];
            return start >= 1 && end <= sequence.Length ? sequence[(int)(start - 1)..(int)end] : null;
        }

        return ResolveFusionTranscripts(l.Run.GeneModels, five.Source!, at5 with { Position = at5.Position + shift }, strand5, three.Source!, at3 with { Position = at3.Position + shift }, strand3, new FusionTranscriptOptions(Reference));
    }

    // ------------------------------------------------------------------------------------------------ what an event cannot give

    private static readonly Lazy<ArribaRun> Example = new(() => ExampleRun());

    private static ArribaRun ExampleRun(ArribaOptions? options = null)
    {
        ((string, string)[] assembly, string gtf, string sam) = OncologyAnalyzer_ArribaPipeline_Tests.Example();
        return RunArriba(assembly, BuildFusionGeneAnnotation(GffParser.Parse(gtf, GffParser.GffFormat.GTF)), SequenceIO.ReadSam(new StringReader(sam)), options: options);
    }

    /// <summary>The event of docs/algorithms/Oncology/Fusion_Gene_Detection.md: A keeps chr1:1101-1200, B keeps its exons from chr2:2201 on.</summary>
    [Test]
    public void ResolveFusionTranscripts_ArribaEvent_WorkedExample()
    {
        ArribaFusionEvent fusion = Example.Value.Remaining.Single();
        FusionTranscriptResolution r = ResolveFusionTranscripts(fusion, Example.Value);
        string a = Example.Value.Assembly[fusion.Contig1], b = Example.Value.Assembly[fusion.Contig2];
        FusionTranscriptPair pair = r.Pairs.Single();
        Assert.Multiple(() =>
        {
            Assert.That((fusion.Breakpoint1, fusion.Breakpoint2), Is.EqualTo((1199, 2200)), "0-based");
            Assert.That((r.FivePrimeSense, r.ThreePrimeSense, r.IsJunctionExact, r.Selected, r.FrameStatus), Is.EqualTo((true, true, true, pair, BreakpointFrameStatus.NotPredicted)));
            Assert.That((pair.FivePrime.TranscriptId, pair.ThreePrime!.TranscriptId), Is.EqualTo(("A1", "B1")));
            Assert.That(a, Does.Contain(pair.RetainedFivePrimeCdna![^100..]));
            Assert.That(a.IndexOf(pair.RetainedFivePrimeCdna![^100..], StringComparison.Ordinal) + 100, Is.EqualTo(1200));
            Assert.That(b.IndexOf(pair.RetainedThreePrimeCdna![..100], StringComparison.Ordinal), Is.EqualTo(2200));
        });
    }

    /// <summary>
    /// The example without gene B, with a CDS for A, and with other bases at chr2:2201 and chr2:2202 in the reads that cross the junction: the assembled transcript has no position for these two, but the 3' part begins at the breakpoint.
    /// </summary>
    [Test]
    public void ResolveFusionTranscripts_ArribaEvent_IntergenicPartnerWithVariantsAtTheBreakpoint()
    {
        ((string Name, string Sequence)[] assembly, string gtf, string sam) = OncologyAnalyzer_ArribaPipeline_Tests.Example();
        string a = assembly[0].Sequence, b = assembly[1].Sequence;
        int start = a.IndexOf("ATG", 500, StringComparison.Ordinal) + 1; // in the first exon of A
        string cds = string.Concat(new[] { (start, 700), (1001, 1200), (1501, 1503) }.Select(e => $"chr1\tx\tCDS\t{e.Item1}\t{e.Item2}\t.\t+\t.\tgene_id \"A\"; transcript_id \"A1\"; gene_name \"A\";\n"));
        string changed = $"{string.Concat(b[2200..2202].Select(c => c == 'A' ? 'C' : 'A'))}{b[2202..2212]}";
        string reads = string.Join('\n', sam.Split('\n').Select(l => l[0] is 's' or 't' ? l.Replace(b[2200..2212], changed, StringComparison.Ordinal) : l));
        string onlyA = string.Concat(gtf.Split('\n', StringSplitOptions.RemoveEmptyEntries).Where(l => l.StartsWith("chr1", StringComparison.Ordinal)).Select(l => l + "\n"));
        ArribaRun run = RunArriba(assembly, BuildFusionGeneAnnotation(GffParser.Parse(onlyA + cds, GffParser.GffFormat.GTF)), SequenceIO.ReadSam(new StringReader(reads)));
        ArribaFusionEvent fusion = run.Events.Single(f => (f.Breakpoint1, f.Breakpoint2) == (1199, 2200));

        FusionTranscriptResolution r = ResolveFusionTranscripts(fusion, run);
        Assert.Multiple(() =>
        {
            Assert.That(GetArribaOutputRows(run).First(l => ReferenceEquals(l.Event, fusion)).FusionTranscript, Does.Contain($"{a[1190..1200]}|aa|{b[2202..2212]}"));
            Assert.That((r.Site5Prime, r.Site3Prime, r.Pairs.Count, r.Selected!.FivePrime.TranscriptId, r.Selected.ThreePrime), Is.EqualTo((BreakpointSite.Cds, BreakpointSite.Intergenic, 0, "A1", (FusionTranscript?)null)));
            // the CDS of A has one base after its last codon: C|CC CCT ACC CAT TCG GGC CAG TTT TCT GCA CCA CTT AAG CCA CAA TGA
            Assert.That(b[2200..2246], Is.EqualTo("CCCCTACCCATTCGGGCCAGTTTTCTGCACCACTTAAGCCACAATG"));
            Assert.That(r.Selected.FusionPeptide!.Split('|')[1], Is.EqualTo("ppthsgqfsaplkpq*"));
        });
    }

    [Test]
    public void ResolveFusionTranscripts_ArribaEvent_InvalidArguments()
    {
        ArribaRun run = Example.Value, other = ExampleRun();
        ArribaFusionEvent fusion = run.Remaining.Single();
        FusionProteinDomainAnnotation domains = LoadProteinDomains(Array.Empty<string>(), run.GeneModels);
        ArribaGene own = new() { Id = 0, Contig = 0, Start = 0, End = 10, ForwardStrand = true, Name = "own" };
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => ResolveFusionTranscripts((ArribaFusionEvent)null!, run));
            Assert.Throws<ArgumentNullException>(() => ResolveFusionTranscripts((ArribaOutputRow)null!, run));
            Assert.Throws<ArgumentNullException>(() => ResolveFusionTranscripts(fusion, null!));
            Assert.Throws<ArgumentNullException>(() => ResolveFusionTranscripts(GetArribaOutputRows(run).Single() with { Event = null! }, run));
            Assert.That(Assert.Throws<ArgumentException>(() => ResolveFusionTranscripts(other.Remaining.Single(), run))!.Message, Does.StartWith("The event is not from this run"));
            Assert.Throws<ArgumentNullException>(() => GetRetainedProteinDomains(null!, fusion));
            Assert.Throws<ArgumentNullException>(() => GetRetainedProteinDomains(domains, (ArribaFusionEvent)null!));
            Assert.Throws<ArgumentNullException>(() => GetRetainedProteinDomains(domains, (ArribaOutputRow)null!));
            Assert.Throws<ArgumentNullException>(() => AnnotateRetainedProteinDomains(domains, null!));
            Assert.That(AnnotateRetainedProteinDomains(domains, fusion), Is.EqualTo("."));
            Assert.That(Assert.Throws<ArgumentException>(() => GetRetainedProteinDomains(domains, other.Remaining.Single()))!.Message, Does.StartWith("The domains were loaded for other gene models"));
            foreach (ArribaGene gene in new[] { fusion.Gene1, fusion.Gene2 })
            {
                FusionProteinDomainAnnotation ofOneGene = LoadProteinDomains(Array.Empty<string>(), new FusionGeneAnnotation([gene.Source!]));
                Assert.That(Assert.Throws<ArgumentException>(() => GetRetainedProteinDomains(ofOneGene, fusion))!.Message, Does.StartWith("The domains were loaded for other gene models"));
            }

            Assert.That(Assert.Throws<ArgumentException>(() => GetRetainedProteinDomains(domains, new ArribaFusionEvent { Gene1 = own, Gene2 = own }))!.Message, Does.StartWith("The gene own has no gene model"));
        });
    }

    // ------------------------------------------------------------------------------------------------ STAR-Fusion

    /// <summary>
    /// The columns LeftBreakpoint and RightBreakpoint of STAR-Fusion are 1-based like the gene models: with the position of the text and the side that follows from its strand, the coding sequences are those of fusion_to_coding_region_effect.pl.
    /// The overload for a call reads both from the text; with a shifted position the breakpoints are given.
    /// </summary>
    [Test]
    public void ResolveFusionTranscripts_BreakpointsOfStarFusion_GiveItsFusionCds()
    {
        using Stream stream = typeof(OncologyAnalyzer_ArribaEventTranscripts_Tests).Assembly.GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Oncology.starfusion_coding_effect_oracle.txt.gz")!;
        var mismatches = new List<string>();
        int equal = 0, withoutRules = 0, otherStrand = 0, incomplete = 0, wrongIfZeroBased = 0;
        foreach (StarFusionOutputOracle stored in StarFusionOutputOracle.Load(stream))
        {
            FusionGeneAnnotation annotation = stored.BuildAnnotation();
            Dictionary<string, string> contigs = stored["CONTIG"].Select(c => c.Split('\t')).ToDictionary(c => c[0], c => c[1], StringComparer.Ordinal);
            var options = new FusionTranscriptOptions((contig, start, end) => contigs[contig][((int)start - 1)..(int)end]);
            IReadOnlyList<FusionCall> calls = stored.ReadCalls();
            foreach (string[] e in stored["ALL"].Select(l => l.Split('\t')).Where(x => x[1] != ".")) // row, transcript and range of both genes, type, model, FUSION_CDS
            {
                FusionCall call = calls[int.Parse(e[0], CultureInfo.InvariantCulture)];
                (string Cds, bool IsWhole)? Cds(int shift)
                {
                    (FusionGene gene5, FusionGenomicBreakpoint at5) = Partner(call.Candidate!.Value.LeftGene!, call.LeftBreakpoint!, true, shift);
                    (FusionGene gene3, FusionGenomicBreakpoint at3) = Partner(call.Candidate!.Value.RightGene!, call.RightBreakpoint!, false, shift);
                    FusionTranscriptResolution resolution = shift == 0 ? ResolveFusionTranscripts(call, annotation, options)! : ResolveFusionTranscripts(annotation, gene5, at5, gene3, at3, options);
                    return resolution.Pairs.SingleOrDefault(p => p.FivePrime.TranscriptId == e[1] && p.ThreePrime!.TranscriptId == e[3]) is { } pair
                        ? pair.FivePrime.StopCodon.Count % 3 == 0 && pair.ThreePrime!.StopCodon.Count % 3 == 0 ? CdsAsStarFusion(pair, at5.Position, at3.Position) : ("", false) : null;
                }

                (string Cds, bool IsWhole)? actual = Cds(0);
                if (GeneOf(call.Candidate!.Value.LeftGene!).OnForwardStrand != call.LeftBreakpoint!.EndsWith('+') || GeneOf(call.Candidate!.Value.RightGene!).OnForwardStrand != call.RightBreakpoint!.EndsWith('+'))
                {
                    otherStrand++; // the original does not compare the strand of the breakpoint with that of the gene
                    Assert.That(actual, Is.Null);
                    continue;
                }

                if (actual?.Cds.Length == 0)
                {
                    incomplete++; // a part of the stop codon is outside of the exons: FUSION_CDS has the other part, the CDS of the library (as that of pyensembl) has not
                    continue;
                }

                equal++;
                withoutRules += actual?.IsWhole == true ? 1 : 0;
                wrongIfZeroBased += Cds(-1)?.Cds != e[7] ? 1 : 0;
                if (actual?.Cds != e[7])
                {
                    mismatches.Add($"{stored.Name} {string.Join(' ', e)} <> {actual?.Cds}");
                }
            }

            FusionGene GeneOf(string gene) => annotation.FindGene(gene.Split('^')[^1])!;
            (FusionGene, FusionGenomicBreakpoint) Partner(string gene, string breakpoint, bool isFivePrime, int shift)
            {
                string[] text = breakpoint.Split(':');
                return (GeneOf(gene), new FusionGenomicBreakpoint(text[0], long.Parse(text[1], CultureInfo.InvariantCulture) + shift, (text[2] == "+") == isFivePrime ? BreakpointDirection.Downstream : BreakpointDirection.Upstream));
            }
        }

        Assert.Multiple(() =>
        {
            Assert.That(mismatches, Is.Empty);
            Assert.That((equal, withoutRules, otherStrand, incomplete, wrongIfZeroBased), Is.EqualTo((996, 745, 103, 15, 990)));
        });
    }

    /// <summary>
    /// FUSION_CDS: the original leaves out a breakpoint on the first base of a coding segment of the left gene or on the last base of one of the right gene, as AGFusion does, and it has a stop codon only when the annotation has records for it (the library takes the next three bases then).
    /// IsWhole: neither rule applies.
    /// </summary>
    private static (string Cds, bool IsWhole) CdsAsStarFusion(FusionTranscriptPair pair, long position5, long position3)
    {
        static bool IsCoding(FusionTranscript t, FusionExon e, long p) => e.Start <= p && p <= e.End && ((e.CodingStart <= p && p <= e.CodingEnd) || t.StopCodon.Contains(p));
        static bool IsEdge(FusionTranscript t, long position, bool first) => t.Exons.Any(e => IsCoding(t, e, position) && (first == t.OnForwardStrand
            ? !IsCoding(t, e, position - 1) && IsCoding(t, e, position + 1) // a segment of one base is kept on this side
            : !IsCoding(t, e, position + 1)));
        string left = pair.FivePrimeCds![..pair.FivePrimeCdsLength], cds3 = pair.ThreePrimeCds!;
        string right = cds3[pair.ThreePrimeCdsOffset..(pair.ThreePrime!.StopCodon.Count == 0 && cds3[^3..] is "TAA" or "TAG" or "TGA" ? ^3 : ^0)];
        string cds = (IsEdge(pair.FivePrime, position5, true) ? left[..^1] : left).ToLowerInvariant() + (IsEdge(pair.ThreePrime, position3, false) ? right[1..] : right).ToUpperInvariant();
        return (cds, cds.Length == left.Length + cds3.Length - pair.ThreePrimeCdsOffset);
    }
}
