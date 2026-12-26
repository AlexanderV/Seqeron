// ONCO-FUSION-003 — isoform resolution of genomic fusion breakpoints (review campaign 2026-09, B23, WP13 / A1-14).
// Expected values come from EXECUTED originals:
//  * Arriba v2.5.1 (suhrig/arriba 02bfd7d, source/annotation.cpp, output_fusions.cpp, annotate_protein_domains.cpp; driver harness13.cpp) — sites, reported isoforms, reading_frame, peptide;
//  * AGFusion 1.5.0 model.FusionTranscript with pyensembl 2.47.0 (driver agf13.py) — junction location, coding potential, CDS junctions, effect, protein, cDNA.
// Data: TestData/Oncology/fusion_transcripts_arriba_agfusion_oracle.tsv.gz (gen13.py, select13.py) and eml4_alk_ensembl116_arriba_oracle.tsv.gz (Ensembl 116 GFF3 + GRCh38).
// TestSpec: tests/TestSpecs/ONCO-FUSION-003.md   Evidence: docs/Evidence/ONCO-FUSION-003-Evidence.md

using System.IO.Compression;
using System.Text;
using Seqeron.Genomics.IO;
using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_FusionTranscripts_Tests
{
    private static readonly string[] LocationNames =
        ["CDS", "CDS (start)", "CDS (end)", "5UTR", "5UTR (end)", "3UTR", "3UTR (start)", "exon", "intron", "intron (cds)", "intron (before cds)", "intron (after cds)", "outside"];

    private sealed record Oracle(FusionGeneAnnotation Annotation, FusionProteinDomainAnnotation Domains, Func<string, long, long, string?> Reference, Dictionary<string, FusionTranscriptResolution> Results,
        Dictionary<string, string[]> Cases, List<string[]> Selected, List<string[]> Pairs, List<string[]> AgFusion, List<string[]> AgFusionCdna);

    private static readonly Lazy<Oracle> Synthetic = new(LoadSynthetic);
    private static readonly Lazy<Dictionary<string, List<string>>> EmlAlk = new(() => ReadSections("eml4_alk_ensembl116_arriba_oracle.tsv.gz"));

    internal static Dictionary<string, List<string>> ReadSections(string resource)
    {
        using Stream raw = typeof(OncologyAnalyzer_FusionTranscripts_Tests).Assembly.GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Oncology." + resource)!;
        using var reader = new StreamReader(new GZipStream(raw, CompressionMode.Decompress));
        var sections = new Dictionary<string, List<string>>();
        List<string>? current = null;
        while (reader.ReadLine() is { } line)
        {
            if (line.StartsWith('@'))
            {
                sections[line[1..]] = current = new List<string>();
            }
            else
            {
                current?.Add(line);
            }
        }

        return sections;
    }

    internal static IEnumerable<GffParser.GffRecord> ParseGtf(IEnumerable<string> lines) => GffParser.Parse(string.Join('\n', lines), GffParser.GffFormat.GTF);

    private static Oracle LoadSynthetic()
    {
        Dictionary<string, List<string>> s = ReadSections("fusion_transcripts_arriba_agfusion_oracle.tsv.gz");
        var genome = new Dictionary<string, string>();
        for (int i = 0; i < s["genome"].Count; i += 2)
        {
            genome[s["genome"][i][1..]] = s["genome"][i + 1];
        }

        string? Reference(string contig, long start, long end) => genome.TryGetValue(contig, out string? g) ? g.Substring((int)start - 1, (int)(end - start + 1)) : null;
        FusionGeneAnnotation annotation = BuildFusionGeneAnnotation(ParseGtf(s["gtf"]));
        var results = new Dictionary<string, FusionTranscriptResolution>();
        Dictionary<string, string[]> cases = s["cases"].Select(l => l.Split('\t')).ToDictionary(f => f[0]);
        foreach ((string id, string[] f) in cases)
        {
            FusionGene gene5 = annotation.FindGene(f[1])!, gene3 = annotation.FindGene(f[2])!;
            results[id] = ResolveFusionTranscripts(annotation, gene5, Breakpoint(gene5, f[3], f[5]), gene3, Breakpoint(gene3, f[4], f[6]),
                new FusionTranscriptOptions(Reference, Segments(f[7]), Segments(f[8]), f[9] == "." ? "" : f[9]));
        }

        List<string[]> Rows(string name) => s[name].Select(l => l.Split('\t')).ToList();
        return new Oracle(annotation, LoadProteinDomains(s["domains"], annotation), Reference, results, cases, Rows("S"), Rows("P"), Rows("A"), Rows("C"));
    }

    // The oracle files hold Arriba's 0-based positions; 1 = DOWNSTREAM.
    private static FusionGenomicBreakpoint Breakpoint(FusionGene gene, string position, string downstream) =>
        new(gene.Chromosome, long.Parse(position) + 1, downstream == "1" ? BreakpointDirection.Downstream : BreakpointDirection.Upstream);

    private static List<(long, long)>? Segments(string text) => text == "." ? null
        : text.Split(',').Select(x => x.Split('-')).Select(q => (long.Parse(q[0]) + 1, long.Parse(q[1]) + 1)).ToList();

    private static string Name(BreakpointSite site) => site switch
    {
        BreakpointSite.Cds => "CDS",
        BreakpointSite.FivePrimeUtr => "5'UTR",
        BreakpointSite.ThreePrimeUtr => "3'UTR",
        BreakpointSite.Utr => "UTR",
        BreakpointSite.Exon => "exon",
        BreakpointSite.Intron => "intron",
        _ => "intergenic",
    };

    private static string Name(BreakpointFrameStatus frame) => frame switch
    {
        BreakpointFrameStatus.InFrame => "in-frame",
        BreakpointFrameStatus.OutOfFrame => "out-of-frame",
        BreakpointFrameStatus.StopCodon => "stop-codon",
        _ => ".",
    };

    #region Executed Arriba and AGFusion

    [Test]
    public void ResolveFusionTranscripts_ReportsIsoformsFrameAndDomainsOfExecutedArriba()
    {
        Oracle o = Synthetic.Value;
        var mismatches = new List<string>();
        foreach (string[] e in o.Selected)
        {
            string[] c = o.Cases[e[0]];
            FusionTranscriptResolution r = o.Results[e[0]];
            FusionGene gene5 = o.Annotation.FindGene(c[1])!, gene3 = o.Annotation.FindGene(c[2])!;
            string[] actual = [e[0], Name(r.Site5Prime), Name(r.Site3Prime), r.Selected?.FivePrime.TranscriptId ?? ".", r.Selected?.ThreePrime?.TranscriptId ?? ".", Name(r.FrameStatus),
                AnnotateRetainedProteinDomains(o.Domains, gene5, Breakpoint(gene5, c[3], c[5]), gene3, Breakpoint(gene3, c[4], c[6]))];
            if (!actual.SequenceEqual(e) || (r.Selected is { } pair && pair.ThreePrime != r.ThreePrimeTranscript))
            {
                mismatches.Add($"{string.Join(' ', e)} <> {string.Join(' ', actual)}");
            }
        }

        Assert.Multiple(() =>
        {
            Assert.That(o.Selected, Has.Count.EqualTo(523));
            Assert.That(mismatches, Is.Empty);
        });
    }

    /// <summary>
    /// Given strands (A2-50): the genes of the synthetic oracle, random directions and strands, sites, isoforms, frame and domains printed by the original. Where the strand is not the one that follows from the side of
    /// the breakpoint, the original still reports isoforms for a gene in sense orientation, but no frame; without strand it reports neither.
    /// </summary>
    [Test]
    public void ResolveFusionTranscripts_WithTranscribedStrands_EqualsExecutedArriba()
    {
        Oracle o = Synthetic.Value;
        Dictionary<string, List<string>> stored = ReadSections("fusion_transcripts_strands_arriba_oracle.tsv.gz");
        Dictionary<string, string[]> expected = stored["S"].Select(l => l.Split('\t')).ToDictionary(e => e[0]);
        var mismatches = new List<string>();
        int ofTheSide = 0, unknown = 0, other = 0, otherWithIsoform = 0, onlyThreePrime = 0, inFrame = 0, otherSites = 0;
        foreach (string[] c in stored["cases"].Select(l => l.Split('\t')))
        {
            string[] e = expected[c[0]];
            FusionGene gene5 = o.Annotation.FindGene(c[1])!, gene3 = o.Annotation.FindGene(c[2])!;
            FusionGenomicBreakpoint at5 = Breakpoint(gene5, c[3], c[5]), at3 = Breakpoint(gene3, c[4], c[6]);
            FusionTranscribedStrand strand5 = Strand(c[10]), strand3 = Strand(c[11]);
            var options = new FusionTranscriptOptions(o.Reference, Segments(c[7]), Segments(c[8]), c[9] == "." ? "" : c[9]);
            FusionTranscriptResolution r = ResolveFusionTranscripts(o.Annotation, gene5, at5, strand5, gene3, at3, strand3, options);
            string[] actual = [c[0], Name(r.Site5Prime), Name(r.Site3Prime), r.Selected?.FivePrime.TranscriptId ?? ".", r.ThreePrimeTranscript?.TranscriptId ?? ".", Name(r.FrameStatus),
                AnnotateRetainedProteinDomains(o.Domains, gene5, at5, strand5, gene3, at3, strand3)];
            if (!actual.SequenceEqual(e) || (r.Selected is { } s && s.ThreePrime != r.ThreePrimeTranscript))
            {
                mismatches.Add($"{string.Join(' ', c)}: {string.Join(' ', e)} <> {string.Join(' ', actual)}");
            }

            FusionTranscribedStrand side5 = at5.Direction == BreakpointDirection.Downstream ? FusionTranscribedStrand.Forward : FusionTranscribedStrand.Reverse;
            if (strand5 == side5)
            {
                // the overload without strands gives the same
                ofTheSide++;
                FusionTranscriptResolution without = ResolveFusionTranscripts(o.Annotation, gene5, at5, gene3, at3, options);
                Assert.That((without.Selected?.FivePrime, without.ThreePrimeTranscript, without.FrameStatus, without.Pairs.Count), Is.EqualTo((r.Selected?.FivePrime, r.ThreePrimeTranscript, r.FrameStatus, r.Pairs.Count)));
                inFrame += r.FrameStatus == BreakpointFrameStatus.InFrame ? 1 : 0;
            }
            else
            {
                unknown += strand5 == FusionTranscribedStrand.Unknown ? 1 : 0;
                other += strand5 != FusionTranscribedStrand.Unknown ? 1 : 0;
                otherWithIsoform += r.Selected is null ? 0 : 1;
                if (r.Selected is { ThreePrime: { } isoform3 } wrongSide)
                {
                    // the sites of an isoform do not depend on the direction: those of the pair for the sides that fit to the strands
                    FusionTranscriptPair pair = ResolveFusionTranscripts(o.Annotation, gene5, at5 with { Direction = Opposite(at5.Direction) }, strand5, gene3, at3 with { Direction = Opposite(at3.Direction) }, strand3)
                        .Pairs.Single(p => p.FivePrime == wrongSide.FivePrime && p.ThreePrime == isoform3);
                    Assert.That((wrongSide.Breakpoint.Site5Prime, wrongSide.Breakpoint.Site3Prime), Is.EqualTo((pair.Breakpoint.Site5Prime, pair.Breakpoint.Site3Prime)), c[0]);
                    otherSites += (wrongSide.Breakpoint.Site5Prime, wrongSide.Breakpoint.Site3Prime) != (r.Site5Prime, r.Site3Prime) ? 1 : 0;
                }
            }

            onlyThreePrime += r.Selected is null && r.ThreePrimeTranscript is not null ? 1 : 0;
        }

        Assert.Multiple(() =>
        {
            Assert.That(mismatches, Is.Empty);
            Assert.That((ofTheSide, unknown, other, otherWithIsoform, onlyThreePrime), Is.EqualTo((225, 117, 258, 117, 123)));
            Assert.That((inFrame, otherSites), Is.EqualTo((3, 3)));
        });
    }

    private static BreakpointDirection Opposite(BreakpointDirection direction) => direction == BreakpointDirection.Downstream ? BreakpointDirection.Upstream : BreakpointDirection.Downstream;

    private static FusionTranscribedStrand Strand(string text) => text switch { "+" => FusionTranscribedStrand.Forward, "-" => FusionTranscribedStrand.Reverse, _ => FusionTranscribedStrand.Unknown };

    [Test]
    public void ResolveFusionTranscripts_EveryIsoformPairHasSiteFrameAndPeptideOfExecutedArriba()
    {
        Oracle o = Synthetic.Value;
        var pairs = o.Results.SelectMany(r => r.Value.Pairs.Select(p => (Key: (r.Key, p.FivePrime.TranscriptId, p.ThreePrime!.TranscriptId), Pair: p))).ToDictionary(x => x.Key, x => x.Pair);
        List<string> mismatches = o.Pairs.Where(e => pairs[(e[0], e[1], e[2])] is var p
            && (Name(p.Breakpoint.Site5Prime), Name(p.Breakpoint.Site3Prime), Name(p.FrameStatus), p.FusionPeptide) != (e[3], e[4], e[5], e[6])).Select(e => string.Join(' ', e)).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(o.Pairs, Has.Count.EqualTo(3210));
            Assert.That(mismatches, Is.Empty);
        });
    }

    [Test]
    public void ResolveFusionTranscripts_EveryIsoformPairHasLocationCdsAndProteinOfExecutedAgFusion()
    {
        Oracle o = Synthetic.Value;
        var pairs = o.Results.SelectMany(r => r.Value.Pairs.Select(p => (Key: (r.Key, p.FivePrime.TranscriptId, p.ThreePrime!.TranscriptId), Pair: p))).ToDictionary(x => x.Key, x => x.Pair);
        var mismatches = new List<string>();
        int coding = 0, edges = 0, trimmed = 0;
        var locationPairs = new HashSet<(string, string)>();
        foreach (string[] e in o.AgFusion)
        {
            FusionTranscriptPair p = pairs[(e[0], e[1], e[2])];
            string[] c = o.Cases[e[0]];
            if (e[3] == "outside")
            {
                Check(p.FivePrimeLocation == FusionJunctionLocation.OutsideTranscript || p.ThreePrimeLocation == FusionJunctionLocation.OutsideTranscript);
                continue;
            }

            if (p.FivePrime is { HasStartCodon: true, StopCodon.Count: 3 } && p.ThreePrime is { HasStartCodon: true, StopCodon.Count: 3 })
            {
                locationPairs.Add((e[3], e[4]));
            }

            Check((LocationNames[(int)p.FivePrimeLocation], LocationNames[(int)p.ThreePrimeLocation], p.HasCodingPotential ? "1" : "0") == (e[3], e[4], e[5]));
            if (e[5] == "0")
            {
                Check(p.Protein is null);
                continue;
            }

            // Documented deviation: AGFusion drops the junction base when it is the first base of a 5' segment or the last base of a 3' segment.
            coding++;
            int edge5 = IsSegmentEdge(p.FivePrime, long.Parse(c[3]) + 1, first: true) ? 1 : 0, edge3 = IsSegmentEdge(p.ThreePrime!, long.Parse(c[4]) + 1, first: false) ? 1 : 0;
            Check((p.FivePrimeCdsLength, p.ThreePrimeCdsOffset) == (int.Parse(e[6]) + edge5, int.Parse(e[7]) - edge3));
            if (edge5 + edge3 > 0)
            {
                edges++;
                continue;
            }

            // Documented deviation (F21): AGFusion cuts the last residue of a protein without stop codon.
            FusionProteinPrediction protein = p.Protein!.Value;
            string effect = !IsInFrame(p.FivePrimeCdsLength, p.ThreePrimeCdsOffset % 3) ? "out-of-frame" : protein.InFrameWithMutation ? "in-frame (with mutation)" : "in-frame";
            bool cut = protein.Peptide != e[9];
            trimmed += cut ? 1 : 0;
            Check(effect == e[8] && protein.ChimericCds == e[10] && (!cut || protein.Peptide[..^1] == e[9]));

            void Check(bool ok)
            {
                if (!ok)
                {
                    mismatches.Add(string.Join(' ', e.Take(9)));
                }
            }
        }

        Assert.Multiple(() =>
        {
            Assert.That(o.AgFusion, Has.Count.EqualTo(3246));
            Assert.That(coding, Is.EqualTo(1256));
            Assert.That(locationPairs, Has.Count.EqualTo(99), "of the 10 x 10 pairs AGFusion can assign to complete transcripts");
            Assert.That(edges, Is.GreaterThan(0));
            Assert.That(trimmed, Is.GreaterThan(0));
            Assert.That(mismatches, Is.Empty);
        });
    }

    /// <summary>AGFusion writes the cDNA (<c>*_cdna.fa</c>) of every pair of isoforms with both breakpoints inside, with and without coding potential.</summary>
    [Test]
    public void ResolveFusionTranscripts_EveryIsoformPairHasTheCdnaOfExecutedAgFusion()
    {
        Oracle o = Synthetic.Value;
        var pairs = o.Results.SelectMany(r => r.Value.Pairs.Select(p => (Key: (r.Key, p.FivePrime.TranscriptId, p.ThreePrime!.TranscriptId), Pair: p))).ToDictionary(x => x.Key, x => x.Pair);
        var mismatches = new List<string>();
        int outside = 0, notCoding = 0, inIntron = 0, withInsertion = 0, edges = 0, atEnd = 0;
        foreach (string[] e in o.AgFusionCdna)
        {
            FusionTranscriptPair p = pairs[(e[0], e[1], e[2])];
            if (e[3] == "outside")
            {
                outside++;
                Assert.That((p.RetainedFivePrimeCdna, p.RetainedThreePrimeCdna, p.FusionCdna), Is.EqualTo(((string?)null, (string?)null, (string?)null)));
                continue;
            }

            // Documented deviation, as for the CDS: AGFusion drops the junction base when it is the first base of a 5' exon or the last base of a 3' exon.
            string[] c = o.Cases[e[0]];
            string edge5 = IsExonEdge(p.FivePrime, long.Parse(c[3]) + 1, first: true) ? p.RetainedFivePrimeCdna![^1..] : "", edge3 = IsExonEdge(p.ThreePrime!, long.Parse(c[4]) + 1, first: false) ? p.RetainedThreePrimeCdna![..1] : "";
            edges += edge5.Length + edge3.Length;
            int junction5 = int.Parse(e[3]);
            if ((p.RetainedFivePrimeCdna!.Length, ExonicLength(p.ThreePrime!) - p.RetainedThreePrimeCdna!.Length) != (junction5 + edge5.Length, int.Parse(e[4]) - edge3.Length)
                || p.FusionCdna != e[5].Insert(junction5, edge5 + edge3))
            {
                mismatches.Add(string.Join(' ', e.Take(5)));
            }

            if (p is { HasCodingPotential: true, FivePrimeCdsLength: var coding5 })
            {
                // the 5' part of the CDS is the end of the 5' cDNA, unless the breakpoint lies behind the CDS
                atEnd += p.RetainedFivePrimeCdna.EndsWith(p.FivePrimeCds![..coding5], StringComparison.Ordinal) ? 1 : 0;
                Assert.That(p.RetainedFivePrimeCdna, Does.Contain(p.FivePrimeCds![..coding5]));
                Assert.That(p.RetainedThreePrimeCdna, Does.Contain(p.ThreePrimeCds![p.ThreePrimeCdsOffset..]));
            }

            notCoding += p.HasCodingPotential ? 0 : 1;
            inIntron += p.FivePrimeLocation is FusionJunctionLocation.Intron or FusionJunctionLocation.IntronCds or FusionJunctionLocation.IntronBeforeCds or FusionJunctionLocation.IntronAfterCds ? 1 : 0;
            withInsertion += o.Cases[e[0]][9] == "." ? 0 : 1;
        }

        Assert.Multiple(() =>
        {
            Assert.That(mismatches, Is.Empty);
            Assert.That((o.AgFusionCdna.Count, outside), Is.EqualTo((3246, 272)));
            Assert.That(edges, Is.EqualTo(317));
            Assert.That(atEnd, Is.GreaterThan(0));
            Assert.That((notCoding, inIntron, withInsertion), Is.EqualTo((1718, 576, 624)));
        });

        static bool IsExonEdge(FusionTranscript transcript, long position, bool first) =>
            transcript.Exons.Any(x => position == (first == transcript.OnForwardStrand ? x.Start : x.End));

        static long ExonicLength(FusionTranscript transcript) => transcript.Exons.Sum(x => x.End - x.Start + 1);
    }

    [Test]
    public void ResolveFusionTranscripts_WithoutReferenceSequence_HasNoCdna()
    {
        Oracle o = Synthetic.Value;
        string[] c = o.Cases["r1"];
        FusionGene gene5 = o.Annotation.FindGene(c[1])!, gene3 = o.Annotation.FindGene(c[2])!;
        FusionTranscriptResolution r = ResolveFusionTranscripts(o.Annotation, gene5, Breakpoint(gene5, c[3], c[5]), gene3, Breakpoint(gene3, c[4], c[6]));
        Assert.That(r.Pairs, Is.Not.Empty);
        Assert.That(r.Pairs.Select(p => p.FusionCdna), Is.All.Null);
    }

    private static bool IsSegmentEdge(FusionTranscript transcript, long position, bool first)
    {
        // Coding segments including the stop codon (pyensembl coding_sequence_position_ranges).
        var bases = new HashSet<long>(transcript.StopCodon);
        foreach (FusionExon exon in transcript.Exons.Where(x => x.IsCoding))
        {
            for (long p = exon.CodingStart; p <= exon.CodingEnd; p++)
            {
                bases.Add(p);
            }
        }

        long outside = first == transcript.OnForwardStrand ? position - 1 : position + 1;
        return bases.Contains(position) && !bases.Contains(outside);
    }

    [Test]
    public void ResolveFusionTranscripts_BreakpointFeedsTheExistingFrameAndProteinApi()
    {
        Oracle o = Synthetic.Value;
        int proteins = 0;
        foreach (FusionTranscriptPair p in o.Results.Values.SelectMany(r => r.Pairs).Where(p => p.Protein is not null))
        {
            proteins++;
            FusionProteinPrediction expected = PredictFusionProtein(p.CdsBreakpoint, (p.FivePrimeCds!, p.ThreePrimeCds!));
            Assert.That((p.Protein!.Value.ChimericCds, p.Protein.Value.Peptide, p.Protein.Value.Effect), Is.EqualTo((expected.ChimericCds, expected.Peptide, expected.Effect)));
        }

        Assert.That(proteins, Is.GreaterThan(500));
        foreach ((string id, string[] c) in o.Cases)
        {
            FusionGene gene5 = o.Annotation.FindGene(c[1])!, gene3 = o.Annotation.FindGene(c[2])!;
            FusionTranscriptResolution r = ResolveFusionTranscripts(o.Annotation, gene5, Breakpoint(gene5, c[3], c[5]), gene3, Breakpoint(gene3, c[4], c[6]));
            Assert.That(r.Pairs.Where(p => p.FivePrime.HasStartCodon == true && p.FrameStatus != AnalyzeBreakpoint(p.Breakpoint).FrameStatus
                && p.FrameStatus != BreakpointFrameStatus.NotPredicted), Is.Empty, id);
        }
    }

    #endregion

    #region Real gene models (Ensembl 116, GRCh38): EML4-ALK

    private static FusionTranscriptPair EmlAlkPair(string caseId, string transcript5, string transcript3, Func<string, long, long, string?>? loaderReference = null)
    {
        FusionGeneAnnotation annotation = BuildFusionGeneAnnotation(GffParser.ParseGff3(EmlAlk.Value["gff3"]), referenceSequence: loaderReference);
        string[] c = EmlAlk.Value["cases"].Select(l => l.Split('\t')).Single(f => f[0] == caseId);
        FusionGene eml4 = annotation.FindGene("ENSG00000143924.18")!, alk = annotation.FindGene("ALK")!;
        return ResolveFusionTranscripts(annotation, eml4, Breakpoint(eml4, c[3], c[5]), alk, Breakpoint(alk, c[4], c[6]))
            .Pairs.Single(p => p.FivePrime.TranscriptId == transcript5 && p.ThreePrime!.TranscriptId == transcript3);
    }

    // Frames: executed Arriba on the GRCh38 sequence. 5' coding bases = CDS length up to the end of the EML4 exon; ALK exon 20 starts after 3172 CDS bases.
    [TestCase("E2;A20", 208, BreakpointFrameStatus.InFrame)]
    [TestCase("E6;A20", 667, BreakpointFrameStatus.InFrame)]
    [TestCase("E13;A20", 1489, BreakpointFrameStatus.InFrame)]
    [TestCase("E14;A20", 1641, BreakpointFrameStatus.OutOfFrame)]
    [TestCase("E15;A20", 1767, BreakpointFrameStatus.OutOfFrame)]
    [TestCase("E17;A20", 1967, BreakpointFrameStatus.OutOfFrame)]
    [TestCase("E18;A20", 2056, BreakpointFrameStatus.InFrame)]
    [TestCase("E20;A20", 2242, BreakpointFrameStatus.InFrame)]
    public void ResolveFusionTranscripts_Eml4AlkVariantsFromEnsemblGff3(string junction, int codingBases5, BreakpointFrameStatus frame)
    {
        FusionTranscriptPair p = EmlAlkPair(junction, "ENST00000318522", "ENST00000389048");
        Assert.Multiple(() =>
        {
            Assert.That(p.FrameStatus, Is.EqualTo(frame));
            Assert.That((p.Breakpoint.Site5Prime, p.Breakpoint.Site3Prime), Is.EqualTo((BreakpointSite.Cds, BreakpointSite.Cds)));
            Assert.That((p.Breakpoint.FivePrimeCodingBases, p.Breakpoint.ThreePrimeStartPhase, p.Breakpoint.ThreePrimeCodingBases, p.Breakpoint.FivePrimeStopCodonRetained),
                Is.EqualTo((codingBases5, 3172 % 3, 4863 - 3 - 3172, false)));
            Assert.That((p.FivePrimeCdsLength, p.ThreePrimeCdsOffset), Is.EqualTo((codingBases5, 3172)));
            Assert.That((p.FivePrime.IsCanonical, p.ThreePrime!.IsCanonical), Is.EqualTo((true, true)));
        });
    }

    [Test]
    public void ResolveFusionTranscripts_AnnotationOnlyFrameAgreesWithArribaForCompleteIsoformsAtTheClinicalJunctions()
    {
        // ENST00000453137 / ENST00000431873 are 5'-incomplete (see the next test); all other isoforms agree without sequence.
        List<string[]> rows = EmlAlk.Value["P"].Select(l => l.Split('\t')).Where(f => f[0][0] == 'E' && f[2] is "ENST00000389048" or "ENST00000618119").ToList();
        Assert.That(rows, Has.Count.EqualTo(8 * 3 * 2));
        foreach (string[] e in rows)
        {
            Assert.That(Name(EmlAlkPair(e[0], e[1], e[2]).FrameStatus), Is.EqualTo(e[3]), string.Join(' ', e));
        }
    }

    [Test]
    public void BuildFusionGeneAnnotation_ReferenceRevealsIncompleteCdsThatEnsemblGff3DoesNotMark()
    {
        // ENST00000453137: phase 0, no tag in the GFF3, but the CDS starts with TCC (29223394..29223392 on the reverse strand) -> no reading frame, Arriba: out-of-frame at E13;A20.
        string expected = EmlAlk.Value["P"].Select(l => l.Split('\t')).Single(f => f[0] == "E13;A20" && f[1] == "ENST00000318522" && f[2] == "ENST00000453137")[3];
        string? FirstCodonOnly(string contig, long start, long end) => new(Enumerable.Range(0, (int)(end - start + 1)).Select(i => "GGA"[(int)((start + i - 29223392 + 3000000000) % 3)]).ToArray());
        FusionTranscriptPair assumed = EmlAlkPair("E13;A20", "ENST00000318522", "ENST00000453137");
        FusionTranscriptPair verified = EmlAlkPair("E13;A20", "ENST00000318522", "ENST00000453137", FirstCodonOnly);
        Assert.Multiple(() =>
        {
            Assert.That(expected, Is.EqualTo("out-of-frame"));
            Assert.That((assumed.ThreePrime!.HasStartCodon, verified.ThreePrime!.HasStartCodon), Is.EqualTo(((bool?)true, (bool?)false)));
            Assert.That(verified.Breakpoint.ThreePrimeCodingBases, Is.Zero);
            Assert.That(AnalyzeBreakpoint(verified.Breakpoint with { FivePrimeCodingBases = 1489 }).FrameStatus, Is.EqualTo(BreakpointFrameStatus.OutOfFrame));
        });
    }

    #endregion

    #region Loading GTF and GFF3

    private const string GtfAttributes = "gene_id \"ENSG01.4\"; transcript_id \"ENST01.2\"; gene_name \"AAA\";";

    private static string Row(string type, long start, long end, string attributes, char strand = '+', string phase = ".") => $"chr1\tsrc\t{type}\t{start}\t{end}\t.\t{strand}\t{phase}\t{attributes}";

    private static FusionTranscript Single(FusionGeneAnnotation annotation) => annotation.Genes.Single().Transcripts.Single();

    // Exons 101-130, 201-230; 24 coding bases (22 + 2) and the stop codon behind them: a GFF3 CDS of 9 codons.
    [TestCase('+')]
    [TestCase('-')]
    public void BuildFusionGeneAnnotation_GtfAndGff3GiveTheSameCodingBounds(char strand)
    {
        bool plus = strand == '+';
        string[] gtf =
        [
            Row("exon", 101, 130, GtfAttributes, strand), Row("exon", 201, 230, GtfAttributes, strand),
            Row("CDS", plus ? 109 : 129, 130, GtfAttributes, strand, "0"), Row("CDS", 201, plus ? 202 : 222, GtfAttributes, strand, "0"),
            Row("stop_codon", plus ? 203 : 126, plus ? 205 : 128, GtfAttributes, strand), Row("start_codon", plus ? 109 : 220, plus ? 111 : 222, GtfAttributes, strand),
        ];
        string[] gff3 =
        [
            "##gff-version 3", Row("gene", 101, 230, "ID=gene:ENSG01;Name=AAA;gene_id=ENSG01", strand), Row("mRNA", 101, 230, "ID=transcript:ENST01;Parent=gene:ENSG01;transcript_id=ENST01", strand),
            Row("exon", 101, 130, "Parent=transcript:ENST01", strand), Row("exon", 201, 230, "Parent=transcript:ENST01", strand),
            Row("CDS", plus ? 109 : 126, 130, "Parent=transcript:ENST01", strand, "0"), Row("CDS", 201, plus ? 205 : 222, "Parent=transcript:ENST01", strand, "0"),
        ];
        FusionTranscript a = Single(BuildFusionGeneAnnotation(ParseGtf(gtf))), b = Single(BuildFusionGeneAnnotation(GffParser.ParseGff3(gff3)));
        FusionExon[] expected = plus ? [new(101, 130, 109, 130), new(201, 230, 201, 202)] : [new(101, 130, 129, 130), new(201, 230, 201, 222)];
        long[] stop = plus ? [203, 204, 205] : [126, 127, 128];
        Assert.Multiple(() =>
        {
            Assert.That(a.Exons, Is.EqualTo(expected));
            Assert.That(b.Exons, Is.EqualTo(expected));
            Assert.That(a.StopCodon, Is.EqualTo(stop));
            Assert.That(b.StopCodon, Is.EqualTo(stop));
            Assert.That((a.HasStartCodon, b.HasStartCodon), Is.EqualTo(((bool?)true, (bool?)true)));
            Assert.That((a.TranscriptId, b.TranscriptId, a.CodingLength), Is.EqualTo(("ENST01.2", "ENST01", 24L)));
        });
    }

    [TestCase('+', new long[] { 130, 201, 202 }, 129L)]
    [TestCase('-', new long[] { 129, 130, 201 }, 202L)]
    public void BuildFusionGeneAnnotation_Gff3StopCodonSplitByAnIntronIsCutFromBothExons(char strand, long[] stop, long lastCodingBase)
    {
        bool plus = strand == '+';
        FusionTranscript t = Single(BuildFusionGeneAnnotation(GffParser.ParseGff3(
        [
            "##gff-version 3", Row("mRNA", 101, 230, "ID=t1;Name=AAA", strand), Row("exon", 101, 130, "Parent=t1", strand), Row("exon", 201, 230, "Parent=t1", strand),
            Row("CDS", plus ? 115 : 129, 130, "Parent=t1", strand, "0"), Row("CDS", 201, plus ? 202 : 216, "Parent=t1", strand, "0"),
        ])));
        Assert.Multiple(() =>
        {
            Assert.That(t.StopCodon, Is.EqualTo(stop));
            Assert.That(plus ? t.Exons[0].CodingEnd : t.Exons[1].CodingStart, Is.EqualTo(lastCodingBase));
            Assert.That(t.Exons[plus ? 1 : 0].IsCoding, Is.False);
        });
    }

    [Test]
    public void BuildFusionGeneAnnotation_IncompleteCdsHasNoStopCodon()
    {
        FusionTranscript Load(long cdsEnd, string extra, Func<string, long, long, string?>? reference = null, string transcriptTags = "") => Single(BuildFusionGeneAnnotation(GffParser.ParseGff3(
            ["##gff-version 3", Row("mRNA", 101, 200, "ID=t1" + transcriptTags), Row("exon", 101, 200, "Parent=t1"), Row("CDS", 111, cdsEnd, "Parent=t1" + extra, phase: "0")]), referenceSequence: reference));

        // Forward strand with the given codons at 111-113 (first) and 138-140 (last).
        Func<string, long, long, string?> Codons(string first, string last) => (_, start, end) =>
            string.Concat(Enumerable.Range((int)start, (int)(end - start + 1)).Select(p => p is >= 111 and <= 113 ? first[p - 111] : p is >= 138 and <= 140 ? last[p - 138] : 'C'));
        Assert.Multiple(() =>
        {
            Assert.That(Load(140, "").StopCodon, Is.EqualTo(new long[] { 138, 139, 140 }), "30 bases, no tag: GFF3 v1.26 convention");
            Assert.That(Load(141, "").StopCodon, Is.Empty, "31 bases are no whole number of codons");
            Assert.That(Load(140, ";tag=cds_end_NF").StopCodon, Is.Empty);
            Assert.That(Load(140, ";tag=cds_start_NF").HasStartCodon, Is.False);
            Assert.That(Load(140, "", transcriptTags: ";tag=basic,cds_end_NF,cds_start_NF") is { HasStartCodon: false, StopCodon.Count: 0 }, Is.True, "tags of the transcript record (Ensembl GFF3)");
            Assert.That(Load(140, "", Codons("ATG", "TGA")) is { HasStartCodon: true, StopCodon.Count: 3 }, Is.True);
            Assert.That(Load(140, "", Codons("CTG", "CAA")) is { HasStartCodon: false, StopCodon.Count: 0, CodingLength: 30 }, Is.True);
            Assert.That(Load(140, "", (_, _, _) => null) is { HasStartCodon: true, StopCodon.Count: 3 }, Is.True, "unknown contig: annotation only");
        });
    }

    [Test]
    public void BuildFusionGeneAnnotation_CdsConventionCanBeOverridden()
    {
        string[] gtf = [Row("exon", 101, 200, GtfAttributes), Row("CDS", 111, 140, GtfAttributes, phase: "0")];
        Assert.Multiple(() =>
        {
            Assert.That(Single(BuildFusionGeneAnnotation(ParseGtf(gtf))).CodingLength, Is.EqualTo(30));
            Assert.That(Single(BuildFusionGeneAnnotation(ParseGtf(gtf), cdsIncludesStopCodon: true)).CodingLength, Is.EqualTo(27));
            Assert.That(Single(BuildFusionGeneAnnotation(ParseGtf(gtf))).HasStartCodon, Is.Null, "no start_codon records: unknown");
        });
    }

    [Test]
    public void BuildFusionGeneAnnotation_Gff3ExonSharedByIsoforms()
    {
        FusionGene gene = BuildFusionGeneAnnotation(GffParser.ParseGff3(
        [
            "##gff-version 3", Row("gene", 101, 300, "ID=g1;Name=AAA"), Row("mRNA", 101, 300, "ID=t1;Parent=g1"), Row("mRNA", 101, 300, "ID=t2;Parent=g1"),
            Row("exon", 101, 150, "Parent=t1,t2"), Row("exon", 201, 220, "Parent=t1"), Row("exon", 251, 300, "Parent=t1,t2"),
        ])).Genes.Single();
        Assert.Multiple(() =>
        {
            Assert.That((gene.GeneName, gene.GeneId, gene.Start, gene.End, gene.IsProteinCoding), Is.EqualTo(("AAA", "g1", 101L, 300L, false)));
            Assert.That(gene.Transcripts.Select(t => (t.TranscriptId, t.Exons.Count)), Is.EqualTo(new[] { ("t1", 3), ("t2", 2) }));
        });
    }

    [Test]
    public void BuildFusionGeneAnnotation_DropsGiantGenesAndMalformedGencodeTranscriptsLikeArriba()
    {
        // read_annotation_gtf: genes > 3 Mb are non-unique identifiers; six erroneous GENCODE transcripts are removed.
        FusionGeneAnnotation annotation = BuildFusionGeneAnnotation(ParseGtf(
        [
            Row("exon", 100, 200, "gene_id \"g1\"; transcript_id \"t1\"; gene_name \"BIG\";"), Row("exon", 3000101, 3000200, "gene_id \"g1\"; transcript_id \"t2\"; gene_name \"BIG\";"),
            Row("exon", 100, 200, "gene_id \"g2\"; transcript_id \"t3\"; gene_name \"FITS\";"), Row("exon", 3000001, 3000100, "gene_id \"g2\"; transcript_id \"t4\"; gene_name \"FITS\";"),
            "chr4\tsrc\texon\t100\t200\t.\t+\t.\tgene_id \"g3\"; transcript_id \"ENST00000507166.1\"; gene_name \"FIP1L1\";",
            "chr4\tsrc\texon\t100\t200\t.\t+\t.\tgene_id \"g3\"; transcript_id \"ENST00000337488.11\"; gene_name \"FIP1L1\";",
        ]));
        Assert.Multiple(() =>
        {
            Assert.That(annotation.Genes.Select(g => g.GeneName), Is.EqualTo(new[] { "FITS", "FIP1L1" }));
            Assert.That(annotation.FindGene("g3")!.Transcripts.Select(t => t.TranscriptId), Is.EqualTo(new[] { "ENST00000337488.11" }));
            Assert.That(annotation.FindGene("BIG"), Is.Null);
        });
    }

    // A3-2: an identifier of a transcript that is used again more than 3 Mb away. The expected lines are the genes and exons that read_annotation_gtf (executed) leaves: every exon of the transcript is removed, but only the gene of the last of
    // its exon records shrinks (b, k) or is removed (d, e, g); the others keep their bounds (a, c, f, j). At exactly 3 Mb nothing is removed (h, i), and the named GENCODE transcript goes on its own strand only (j, k, but not l).
    // The size of a gene counts from its second exon record on (m stays), and before transcripts are removed (r goes, although its transcript s would fit).
    [Test]
    public void BuildFusionGeneAnnotation_TranscriptOfMoreThan3Mb_IsRemovedLikeInArriba()
    {
        static string Exon(string contig, int start, int end, char strand, string gene, string transcript, string kind = "exon") =>
            $"{contig}\tsrc\t{kind}\t{start}\t{end}\t.\t{strand}\t.\tgene_id \"{gene}\"; transcript_id \"{transcript}\"; gene_name \"{gene.ToUpperInvariant()}\";";
        const string Named = "ENST00000404796.4";
        FusionGeneAnnotation annotation = BuildFusionGeneAnnotation(ParseGtf(
        [
            Exon("chr1", 100, 200, '+', "a", "x"), Exon("chr1", 300, 400, '+', "a", "x"), Exon("chr1", 320, 400, '+', "a", "x", "CDS"), Exon("chr1", 3000201, 3000300, '+', "b", "x"), Exon("chr1", 3000251, 3000350, '+', "b", "y"),
            Exon("chr1", 500, 600, '-', "c", "z"), Exon("chr1", 3000500, 3000600, '-', "d", "z"), Exon("chr1", 1000, 3001001, '+', "e", "w"), Exon("chr1", 700, 800, '+', "f", "v"), Exon("chr1", 3000700, 3000800, '+', "g", "v"),
            Exon("chr2", 100, 200, '+', "h", "u"), Exon("chr2", 3000001, 3000100, '+', "i", "u"),
            Exon("chr9", 100, 200, '+', "j", Named), Exon("chr9", 900, 990, '+', "k", Named), Exon("chr9", 800, 850, '+', "k", "k1"), Exon("chr9", 500, 600, '-', "l", Named),
            Exon("chr3", 1000, 3001001, '+', "m", "q"), Exon("chr3", 3002000, 3002100, '+', "n", "q"), Exon("chr3", 3002050, 3002200, '+', "n", "p"),
            Exon("chr5", 100, 200, '+', "r", "s"), Exon("chr5", 100, 200, '+', "r", "o"), Exon("chr5", 3000300, 3000400, '+', "r", "o"),
        ]));
        Assert.That(annotation.Genes.Select(g => $"{g.GeneId} {g.Start}-{g.End} {g.IsProteinCoding}: {string.Join(' ', g.Transcripts.SelectMany(t => g.OwnExons(t).Select(e => $"{t.TranscriptId}:{e.Start}-{e.End}")))}"), Is.EqualTo(new[]
        {
            "a 100-400 True: ", "b 3000251-3000350 False: y:3000251-3000350", "c 500-600 False: ", "f 700-800 False: ", "h 100-200 False: u:100-200", "i 3000001-3000100 False: u:3000001-3000100",
            "j 100-200 False: ", "k 800-850 False: k1:800-850", $"l 500-600 False: {Named}:500-600",
            "m 1000-3001001 False: ", "n 3002050-3002200 False: p:3002050-3002200"
        }));

        // output_fusions.cpp get_fusion_site: inside of a gene without exons is an intron; there is no isoform to report
        FusionTranscriptResolution resolution = ResolveFusionTranscripts(annotation, annotation.FindGene("a")!, new("chr1", 350, BreakpointDirection.Downstream), annotation.FindGene("b")!, new("chr1", 3000260, BreakpointDirection.Upstream));
        Assert.That((resolution.Site5Prime, resolution.Site3Prime, resolution.Pairs.Count, resolution.Selected), Is.EqualTo((BreakpointSite.Intron, BreakpointSite.Exon, 0, (FusionTranscriptPair?)null)));
        Assert.That(GetFusionGeneSpans(annotation)["A"], Is.EqualTo(new GeneSpan("chr1", 100, 400)));
    }

    // A3-2: get_fusion_site compares with the bounds of the gene, not with those of all exons of its isoforms (one identifier in two genes of one strand, less than 3 Mb apart).
    [Test]
    public void ResolveFusionTranscripts_IsoformWithExonsInTwoGenes_SiteOutsideOfTheGeneIsIntergenic()
    {
        FusionGeneAnnotation annotation = BuildFusionGeneAnnotation(ParseGtf(
        [
            Row("exon", 100, 200, "gene_id \"a\"; transcript_id \"x\";"), Row("exon", 900, 1000, "gene_id \"b\"; transcript_id \"x\";"), Row("exon", 2000, 2100, "gene_id \"c\"; transcript_id \"y\";"),
        ]));
        FusionTranscriptResolution resolution = ResolveFusionTranscripts(annotation, annotation.Genes[0], new(annotation.Genes[0].Chromosome, 950, BreakpointDirection.Downstream), annotation.Genes[2], new(annotation.Genes[2].Chromosome, 2050, BreakpointDirection.Upstream));
        Assert.That((resolution.Site5Prime, resolution.Site3Prime), Is.EqualTo((BreakpointSite.Intergenic, BreakpointSite.Exon)));
    }

    // A3-4: get_gtf_attribute searches the text of the attributes for `gene_name "`, so the first attribute counts whose name ends with it; of a repeated attribute the first value counts.
    [TestCase("""gene_id "MSTRG.1"; transcript_id "MSTRG.1.1"; exon_number "1"; reference_id "ENST1"; ref_gene_id "ENSG1"; ref_gene_name "ALK";""", "MSTRG.1", "MSTRG.1.1", "ALK")] // StringTie
    [TestCase("""gene_id "g"; transcript_id "t"; ref_gene_name "REF"; gene_name "OWN";""", "g", "t", "REF")]
    [TestCase("""gene_id "g"; transcript_id "t"; gene_name "OWN"; ref_gene_name "REF";""", "g", "t", "OWN")]
    [TestCase("""gene_id "g"; transcript_id "t"; gene_name "ONE"; gene_name "TWO";""", "g", "t", "ONE")]
    [TestCase("""my_gene_id "K"; gene_id "g"; old_transcript_id "o"; transcript_id "t"; gene_names "N";""", "K", "o", "K")]
    [TestCase("""gene_id "g"; transcript_id "t"; gene_name ""; ref_gene_name "REF";""", "g", "t", "")] // A3-16: the empty name counts (STAR-Fusion reads REF)
    public void BuildFusionGeneAnnotation_GtfAttribute_IsTheFirstWhoseNameEndsWithTheTag(string attributes, string gene, string transcript, string symbol)
    {
        FusionGene result = BuildFusionGeneAnnotation(ParseGtf([Row("exon", 100, 200, attributes)])).Genes.Single();
        Assert.That((result.GeneId, result.Transcripts.Single().TranscriptId, result.GeneName), Is.EqualTo((gene, transcript, symbol)));
    }

    // A3-10: the names of the option -G.  The first name that a record has counts; "gene" is found at the end of "ref_gene"; a feature in both lists is an exon.
    [Test]
    public void BuildFusionGeneAnnotation_OtherGtfFeatureNames()
    {
        string[] gtf =
        [
            Row("noncoding", 100, 200, """gid "g"; tid "t"; ref_gene "N"; symbol "S";"""), Row("part", 300, 400, """gid "g"; tid "t"; symbol "S";"""), Row("part", 320, 370, """gid "g"; tid "u"; symbol "S";"""),
            Row("cds", 310, 399, """gid "g"; tid "t"; symbol "S";"""), Row("exon", 500, 600, """gid "g"; tid "t"; symbol "S";"""),
        ];
        GtfFeatureNames names = GtfFeatureNames.Parse("gene_name=gene|symbol gene_id=gid transcript_id=tid feature_exon=part|noncoding feature_CDS=part|cds");
        FusionGene gene = BuildFusionGeneAnnotation(ParseGtf(gtf), null, null, names).Genes.Single();
        Assert.Multiple(() =>
        {
            Assert.That((gene.GeneId, gene.GeneName, gene.Start, gene.End), Is.EqualTo(("g", "N", 100L, 400L)));
            Assert.That(gene.Transcripts.Select(t => (t.TranscriptId, t.Exons.Count, t.CodingLength)), Is.EqualTo(new[] { ("t", 2, 90), ("u", 1, 0) }));
            Assert.That(BuildFusionGeneAnnotation(ParseGtf(gtf)).Genes, Is.Empty, "with the default names");
            Assert.Throws<ArgumentNullException>(() => BuildFusionGeneAnnotation(ParseGtf(gtf), null, null, null!));
            Assert.Throws<ArgumentException>(() => BuildFusionGeneAnnotation(ParseGtf(gtf), null, null, names with { Exon = [] }));
            Assert.Throws<ArgumentException>(() => BuildFusionGeneAnnotation(ParseGtf(gtf), null, null, names with { GeneId = ["a", ""] }));
        });
    }

    // Printed by "harness18 features", which calls parse_gtf_features of annotation.cpp.
    [TestCase("gene_name=gene_name|gene_id gene_id=gene_id transcript_id=transcript_id feature_exon=exon feature_CDS=CDS", "gene_name|gene_id/gene_id/transcript_id/exon/CDS/")]
    [TestCase("gene_name=n,gene_id=i,transcript_id=t feature_exon=e feature_CDS=c", "n/i/t/e/c/")]
    [TestCase(" gene_name=a|b,,gene_id=|i|\ttranscript_id=t feature_exon=e feature_CDS=c ", "a|b/i/t/e/c/")]
    [TestCase("gene_name=a gene_name=b gene_id=i transcript_id=t feature_exon=e feature_CDS=c", "a|b/i/t/e/c/")]
    [TestCase("gene_name=a=b gene_id=i transcript_id=t feature_exon=e feature_CDS=c", "a/i/t/e/c/")]
    [TestCase("gene_name=n gene_id=i =x transcript_id=t feature_exon=e feature_CDS=c", "n/i/t/e/c/")]
    [TestCase("gene_name=| gene_id=i transcript_id=t feature_exon=e feature_CDS=c", "malformed")]
    [TestCase("gene_name= gene_id=i transcript_id=t feature_exon=e feature_CDS=c", "malformed")]
    [TestCase("gene_name gene_id=i transcript_id=t feature_exon=e feature_CDS=c", "malformed")]
    [TestCase("gene_id=i transcript_id=t feature_exon=e feature_CDS=c", "malformed")]
    [TestCase("Gene_name=n gene_id=i transcript_id=t feature_exon=e feature_CDS=c", "malformed")]
    [TestCase("gene_name=n gene_id=i feature_cds=c transcript_id=t feature_exon=e", "malformed")]
    [TestCase("gene_name = n gene_id=i transcript_id=t feature_exon=e feature_CDS=c", "malformed")]
    [TestCase("", "malformed")]
    public void GtfFeatureNames_Parse_EqualsArriba(string text, string expected) => Assert.That(FeatureText(text), Is.EqualTo(expected));

    private static string FeatureText(string text)
    {
        try
        {
            GtfFeatureNames names = GtfFeatureNames.Parse(text);
            return string.Concat(new[] { names.GeneName, names.GeneId, names.TranscriptId, names.Exon, names.Cds }.Select(v => string.Join('|', v) + "/"));
        }
        catch (ArgumentException e) when (e is not ArgumentNullException)
        {
            return "malformed";
        }
    }

    [Test]
    public void GtfFeatureNames_RandomTexts_EqualArriba()
    {
        uint x = 1;
        int R(uint n)
        {
            x = unchecked(x * 1103515245 + 12345);
            return (int)((x >> 16 & 0x7FFF) % n);
        }

        string[] parts = ["gene_name=", "gene_id=", "transcript_id=", "feature_exon=", "feature_CDS=", "a", "b", "|", "=", ",", " "];
        int accepted = 0;
        ulong hash = 14695981039346656037;
        for (int i = 0; i < 50000; i++)
        {
            var text = new System.Text.StringBuilder();
            for (int k = 0; k < 5; k++)
            {
                for (int n = R(12) != 0 ? 0 : 1 + R(3); n > 0; n--)
                {
                    text.Append(parts[R(11)]);
                }

                text.Append(R(30) != 0 ? parts[k] : "");
                for (int n = R(20) != 0 ? 1 + R(3) : 0; n > 0; n--)
                {
                    text.Append(parts[5 + (R(4) != 0 ? R(3) : R(5))]);
                }

                text.Append(R(2) != 0 ? ',' : ' ');
            }

            string result = FeatureText(text.ToString());
            accepted += result == "malformed" ? 0 : 1;
            hash = (result + "\n").Aggregate(hash, (h, c) => unchecked((h ^ c) * 1099511628211));
        }

        Assert.That((accepted, hash), Is.EqualTo((4776, 8033033674868858730UL)));
    }

    [Test]
    public void GtfFeatureNames_DefaultAndText()
    {
        Assert.That(GtfFeatureNames.Default.ToString(), Is.EqualTo("gene_name=gene_name|gene_id gene_id=gene_id transcript_id=transcript_id feature_exon=exon feature_CDS=CDS")); // DEFAULT_GTF_FEATURES
        const string Refseq = "gene_name=gene|gene_id gene_id=gene_id transcript_id=transcript_id|ID feature_exon=exon feature_CDS=CDS|cds";
        Assert.That(GtfFeatureNames.Parse(Refseq).ToString(), Is.EqualTo(Refseq));
        Assert.Throws<ArgumentNullException>(() => GtfFeatureNames.Parse(null!));
    }

    // read_annotation_gtf (executed) numbers the contigs by the first line that names a gene, whatever its feature is: KI1 by a CDS, GL5 by a gene that is left out, X by a gene line.
    [Test]
    public void BuildArribaGeneAnnotation_FurtherContigs_HaveTheOrderOfTheirFirstLine()
    {
        static string Line(string contig, string kind, int start, int end, string gene, string transcript) =>
            $"{contig}\tsrc\t{kind}\t{start}\t{end}\t.\t+\t.\tgene_id \"{gene}\"; transcript_id \"{transcript}\"; gene_name \"{gene}\";";
        FusionGeneAnnotation annotation = BuildFusionGeneAnnotation(ParseGtf(
        [
            Line("KI1", "CDS", 120, 180, "a", "x"), Line("GL5", "exon", 1, 3000100, "b", "y"), Line("chrX", "gene", 5, 90, "c", ""), Line("KI2", "exon", 100, 200, "d", "z"), Line("KI1", "exon", 100, 200, "a", "x"),
            Line("X", "exon", 5, 90, "c", "w"),
        ]));
        Assert.That(BuildArribaGeneAnnotation(annotation, []).Contigs, Is.EqualTo(new[] { "KI1", "GL5", "X", "KI2" }));
        Assert.That(BuildArribaGeneAnnotation(annotation, ["1", "chrX"]).Contigs, Is.EqualTo(new[] { "1", "X", "KI1", "GL5", "KI2" }));
    }

    [Test]
    public void BuildFusionGeneAnnotation_Gff3Attribute_IsMatchedAsAWhole()
    {
        FusionGene gene = BuildFusionGeneAnnotation(GffParser.Parse("1\tx\tgene\t1\t9\t.\t+\t.\tID=gene:g;ref_gene_name=REF\n1\tx\tmRNA\t1\t9\t.\t+\t.\tID=transcript:t;Parent=gene:g\n1\tx\texon\t1\t9\t.\t+\t.\tParent=transcript:t\n", GffParser.GffFormat.GFF3)).Genes.Single();
        Assert.That(gene.GeneName, Is.EqualTo(gene.GeneId));
    }

    #endregion

    #region Orientation and validation

    private static FusionGeneAnnotation TwoGenes() => BuildFusionGeneAnnotation(ParseGtf(
    [
        Row("exon", 101, 200, "gene_id \"a\"; transcript_id \"ta\"; gene_name \"A\";"), Row("CDS", 111, 190, "gene_id \"a\"; transcript_id \"ta\"; gene_name \"A\";", phase: "0"),
        Row("exon", 501, 600, "gene_id \"b\"; transcript_id \"tb\"; gene_name \"B\";", '-'), Row("CDS", 511, 590, "gene_id \"b\"; transcript_id \"tb\"; gene_name \"B\";", '-', "0"),
    ]));

    // 5' gene on + keeps low coordinates (downstream); 3' gene on - keeps low coordinates (downstream).
    [TestCase(BreakpointDirection.Downstream, BreakpointDirection.Downstream, true, true, 1)]
    [TestCase(BreakpointDirection.Upstream, BreakpointDirection.Downstream, false, true, 0)]
    [TestCase(BreakpointDirection.Downstream, BreakpointDirection.Upstream, true, false, 0)]
    public void ResolveFusionTranscripts_AntisenseOrientationHasNoIsoformPairs(BreakpointDirection direction5, BreakpointDirection direction3, bool sense5, bool sense3, int pairs)
    {
        FusionGeneAnnotation annotation = TwoGenes();
        FusionTranscriptResolution r = ResolveFusionTranscripts(annotation, annotation.FindGene("A")!, new("1", 150, direction5), annotation.FindGene("B")!, new("chr1", 550, direction3));
        Assert.Multiple(() =>
        {
            Assert.That((r.FivePrimeSense, r.ThreePrimeSense, r.Pairs.Count), Is.EqualTo((sense5, sense3, pairs)));
            Assert.That(r.Selected is null, Is.EqualTo(!sense5), "a sense 5' gene is always reported");
            Assert.That(r.Selected?.ThreePrime is null, Is.EqualTo(!sense5 || !sense3));
            Assert.That((r.Site5Prime, r.Site3Prime), Is.EqualTo((BreakpointSite.Cds, BreakpointSite.Cds)));
            Assert.That(sense5 && sense3 || r.FrameStatus == BreakpointFrameStatus.NotPredicted, Is.True);
        });
    }

    // Gene A is on the forward strand, gene B on the reverse strand. A 5' part of A that ends at its breakpoint is downstream (lower coordinates), a 3' part of B that starts there, too.
    [TestCase(BreakpointDirection.Upstream, FusionTranscribedStrand.Forward, BreakpointDirection.Upstream, FusionTranscribedStrand.Reverse, "ta", "tb")] // both in sense orientation, both with the wrong side
    [TestCase(BreakpointDirection.Upstream, FusionTranscribedStrand.Forward, BreakpointDirection.Downstream, FusionTranscribedStrand.Reverse, "ta", "tb")] // only A has the wrong side
    [TestCase(BreakpointDirection.Downstream, FusionTranscribedStrand.Forward, BreakpointDirection.Upstream, FusionTranscribedStrand.Reverse, "ta", "tb")] // only B
    [TestCase(BreakpointDirection.Upstream, FusionTranscribedStrand.Forward, BreakpointDirection.Upstream, FusionTranscribedStrand.Forward, "ta", null)] // B is antisense
    [TestCase(BreakpointDirection.Upstream, FusionTranscribedStrand.Reverse, BreakpointDirection.Upstream, FusionTranscribedStrand.Reverse, null, "tb")] // A is antisense
    [TestCase(BreakpointDirection.Upstream, FusionTranscribedStrand.Reverse, BreakpointDirection.Upstream, FusionTranscribedStrand.Forward, null, null)] // the strands of the sides
    [TestCase(BreakpointDirection.Downstream, FusionTranscribedStrand.Unknown, BreakpointDirection.Downstream, FusionTranscribedStrand.Unknown, null, null)]
    public void ResolveFusionTranscripts_StrandAgainstTheSideOfTheBreakpoint_NamesIsoformsWithoutJunction(BreakpointDirection direction5, FusionTranscribedStrand strand5, BreakpointDirection direction3,
        FusionTranscribedStrand strand3, string? isoform5, string? isoform3)
    {
        FusionGeneAnnotation annotation = TwoGenes();
        var options = new FusionTranscriptOptions((_, start, end) => new string('A', (int)(end - start + 1)), [direction5 == BreakpointDirection.Upstream ? (150, 170) : (130, 150)],
            [direction3 == BreakpointDirection.Upstream ? (550, 570) : (530, 550)]);
        FusionTranscriptResolution r = ResolveFusionTranscripts(annotation, annotation.FindGene("A")!, new("chr1", 150, direction5), strand5, annotation.FindGene("B")!, new("chr1", 550, direction3), strand3, options);
        Assert.Multiple(() =>
        {
            Assert.That((r.FivePrimeSense, r.ThreePrimeSense), Is.EqualTo((isoform5 is not null, isoform3 is not null)));
            Assert.That((r.Site5Prime, r.Site3Prime, r.FrameStatus), Is.EqualTo((BreakpointSite.Cds, BreakpointSite.Cds, BreakpointFrameStatus.NotPredicted)));
            Assert.That(r.Pairs, Is.Empty);
            Assert.That((r.Selected?.FivePrime.TranscriptId, r.ThreePrimeTranscript?.TranscriptId), Is.EqualTo((isoform5, isoform3)));
            if (r.Selected is { } pair)
            {
                Assert.That(pair.ThreePrime, Is.SameAs(r.ThreePrimeTranscript));
                Assert.That((pair.Breakpoint.Site5Prime, pair.Breakpoint.Site3Prime, pair.FrameStatus), Is.EqualTo((BreakpointSite.Cds, BreakpointSite.Cds, BreakpointFrameStatus.NotPredicted)));
                Assert.That((pair.Breakpoint.FivePrimeCodingBases, pair.Breakpoint.ThreePrimeCodingBases, pair.FivePrimeCdsLength, pair.ThreePrimeCdsOffset), Is.EqualTo((0, 0, 0, 0)));
                Assert.That((pair.FusionPeptide, pair.Protein, pair.HasCodingPotential), Is.EqualTo(((string?)null, (FusionProteinPrediction?)null, false)));
            }
        });
    }

    /// <summary>
    /// The stop codon lies on two exons, and the record of its second part is missing. pyensembl 2.47.0, which AGFusion reads the annotation with, gives <c>complete</c> = False and a
    /// ValueError for <c>coding_sequence</c> then (executed), so there is no protein; with both records <c>coding_sequence</c> has 138 bases.
    /// </summary>
    [TestCase(false, 136, 138, true)]
    [TestCase(true, 135, 135, false)]
    public void ResolveFusionTranscripts_StopCodonWithoutItsSecondPart_HasNoProtein(bool isIncomplete, int codingBases, int cdsLength, bool hasProtein)
    {
        const string a = """gene_id "A"; transcript_id "TA"; gene_name "A";""", b = """gene_id "B"; transcript_id "TB"; gene_name "B";""";
        List<string> lines =
        [
            Row("exon", 103, 137, a), Row("exon", 173, 285, a), Row("exon", 335, 339, a), Row("CDS", 115, 137, a), Row("CDS", 173, 284, a), Row("start_codon", 115, 117, a), Row("stop_codon", 285, 285, a),
            Row("exon", 501, 600, b), Row("CDS", 511, 570, b), Row("start_codon", 511, 513, b), Row("stop_codon", 571, 573, b),
        ];
        if (!isIncomplete)
        {
            lines.Add(Row("stop_codon", 335, 336, a));
        }

        FusionGeneAnnotation annotation = BuildFusionGeneAnnotation(GffParser.Parse(string.Join('\n', lines), GffParser.GffFormat.GTF));
        var options = new FusionTranscriptOptions((_, start, end) => new string('G', (int)(end - start + 1)));
        FusionGenomicBreakpoint intronOfA = new("chr1", 326, BreakpointDirection.Downstream), intronOfAReversed = new("chr1", 326, BreakpointDirection.Upstream);
        FusionTranscriptPair pair = ResolveFusionTranscripts(annotation, annotation.FindGene("A")!, intronOfA, annotation.FindGene("B")!, new("chr1", 505, BreakpointDirection.Upstream), options).Pairs.Single();
        Assert.That((pair.FivePrimeCdsLength, pair.FivePrimeCds!.Length, pair.HasCodingPotential, pair.Protein is not null), Is.EqualTo((codingBases, cdsLength, hasProtein, hasProtein)));

        pair = ResolveFusionTranscripts(annotation, annotation.FindGene("B")!, new("chr1", 540, BreakpointDirection.Downstream), annotation.FindGene("A")!, intronOfAReversed, options).Pairs.Single();
        Assert.That((pair.ThreePrimeCdsOffset, pair.ThreePrimeCds!.Length, pair.HasCodingPotential, pair.Protein is not null), Is.EqualTo((codingBases, cdsLength, hasProtein, hasProtein)));
    }

    // Genes on 1-700 of one contig, 5' gene A (ATG AAA GGT CCT ...). The 3' genes read ATG GAC TGG AAA CTG GAA TTC CAC TAA: B 301-327, C 401-428 with one more base behind the stop codon, D 501-527 on the reverse strand, E 601-624 without the stop codon.
    private const string EndingGenome =
        "AAGTATGTTTCAATAGGTGACTAAAGACAGGCAACGCGAGGCTCCGATTAAGCATCGGAACACCGTACGCCACTAGGAACCTTGACAGACCTTGGACGAGATGAAAGGTCCTTGCGATGAATTTCACATTAAACTGATGAACCCGCAGCGTAGCACCGTG"
        + "CACCTTTGCCACAGTGCCCTAAACACGGCCTGGTTTTACGTGATACTTTGGCTCCTTCGATACAAGAAGCATGTGACATCGTCGTGGCTTGGACTTACACCACCTAGCTTCACTGTGCACTTCTTCACCAAGGACAGCGGATGGACTGGAAACTGGAATT"
        + "CCACTAATCCTTGTGCTAAGAGGTGTACTGATTCTGATAACTGCGGGGTTACATCTCCCCTTGCTGCTTGCCGCGCGCGTATGGACTGGAAACTGGAATTCCACTAAGGGGTCAAGTATTGGGAGAGACTGCTTTTTGTGTTGAAGGGAAACGGTAACAC"
        + "AGTACTTTCGGGTATCGAGCTTAGTGGAATTCCAGTTTCCAGTCCATGTATGCCAGTCATTTGCCTAAGGTACCCCAGCGAAGAACCTCAATCGTTGTAGGTACTCTTGGTGGAGGTGTCATGGACTGGAAACTGGAATTCCACGCTTGTGTAGTAGGAG"
        + "ACTTCTCTAATCGCGGGGGGGTTACCAACGCGAGGGGGTTATTGGGGCGAACATTGGGGA";

    private static FusionGeneAnnotation EndingGenes()
    {
        static string Attributes(string gene) => $"gene_id \"{gene}\"; transcript_id \"T{gene}\"; gene_name \"{gene}\";";
        return BuildFusionGeneAnnotation(ParseGtf(
        [
            Row("exon", 101, 160, Attributes("A")), Row("CDS", 101, 160, Attributes("A")), Row("exon", 301, 327, Attributes("B")), Row("CDS", 301, 324, Attributes("B")),
            Row("exon", 401, 428, Attributes("C")), Row("CDS", 401, 424, Attributes("C")), Row("exon", 501, 527, Attributes("D"), '-'), Row("CDS", 504, 527, Attributes("D"), '-'),
            Row("exon", 601, 624, Attributes("E")), Row("CDS", 601, 624, Attributes("E")),
        ]));
    }

    /// <summary>
    /// The 3' part is translated up to the last base of its isoform (F196): <c>fill_gaps_in_fusion_transcript_sequence</c> puts a <c>$</c> behind it, and <c>get_fusion_peptide_sequence</c> leaves out the last character. Values: harness13.cpp on these genes.
    /// </summary>
    [TestCase(112, "B", 304, "", "MKGP|DWKLEFH*", BreakpointFrameStatus.InFrame)]
    [TestCase(112, "B", 325, "", "MKGP|*", BreakpointFrameStatus.OutOfFrame)] // the 3' part is the stop codon
    [TestCase(113, "B", 326, "", "MKGP|*", BreakpointFrameStatus.OutOfFrame)] // two bases of it
    [TestCase(114, "B", 327, "", "MKGP*|", BreakpointFrameStatus.NotPredicted)] // one base of it: the codon counts for the 5' part
    [TestCase(112, "B", 327, "", "MKGP|", BreakpointFrameStatus.NotPredicted)]
    [TestCase(112, "B", 304, "GCA", "MKGP|a|DWKLEFH*", BreakpointFrameStatus.InFrame)]
    [TestCase(112, "B", 327, "GC", "MKGP|a|", BreakpointFrameStatus.NotPredicted)]
    [TestCase(112, "C", 404, "", "MKGP|DWKLEFH*", BreakpointFrameStatus.InFrame)]
    [TestCase(112, "C", 425, "", "MKGP|*", BreakpointFrameStatus.OutOfFrame)]
    [TestCase(112, "D", 524, "", "MKGP|DWKLEFH*", BreakpointFrameStatus.InFrame)]
    [TestCase(112, "D", 503, "", "MKGP|*", BreakpointFrameStatus.OutOfFrame)]
    [TestCase(112, "E", 604, "", "MKGP|DWKLEFH", BreakpointFrameStatus.InFrame)]
    [TestCase(112, "E", 622, "", "MKGP|H", BreakpointFrameStatus.InFrame)]
    public void ResolveFusionTranscripts_ReadingFrameToTheLastBaseOfTheIsoform_EqualsArriba(int position5, string gene3, int position3, string nonTemplateBases, string peptide, BreakpointFrameStatus frame)
    {
        FusionGeneAnnotation annotation = EndingGenes();
        FusionTranscriptPair pair = ResolveFusionTranscripts(annotation, annotation.FindGene("A")!, new("chr1", position5, BreakpointDirection.Downstream),
            annotation.FindGene(gene3)!, new("chr1", position3, gene3 == "D" ? BreakpointDirection.Downstream : BreakpointDirection.Upstream),
            new FusionTranscriptOptions((_, start, end) => EndingGenome[((int)start - 1)..(int)end], NonTemplateBases: nonTemplateBases)).Pairs.Single();
        Assert.That((pair.FusionPeptide, pair.FrameStatus), Is.EqualTo((peptide, frame)));
    }

    /// <summary>Without a 3' isoform nothing is filled up and no <c>$</c> is written: the last base of the reads is not translated (harness13.cpp, 3' reads on 331-339 and 331-341 behind gene B: TTG TGC TAA GA).</summary>
    [TestCase(339, "MKGP|lc")]
    [TestCase(341, "MKGP|lc*")]
    public void ResolveFusionTranscripts_ReadsWithoutIsoform_LeaveOutTheLastBaseAsArriba(int lastBase, string peptide)
    {
        FusionGeneAnnotation annotation = EndingGenes();
        FusionTranscriptPair pair = ResolveFusionTranscripts(annotation, annotation.FindGene("A")!, new("chr1", 112, BreakpointDirection.Downstream), annotation.FindGene("B")!, new("chr1", 331, BreakpointDirection.Upstream),
            new FusionTranscriptOptions((_, start, end) => EndingGenome[((int)start - 1)..(int)end], TranscribedSegments3Prime: [(331, lastBase)])).Selected!;
        Assert.That((pair.ThreePrime, pair.FusionPeptide, pair.FrameStatus), Is.EqualTo(((FusionTranscript?)null, peptide, BreakpointFrameStatus.OutOfFrame)));
    }

    private static IndexedFasta Fasta(string contig, string bases)
    {
        byte[] file = Encoding.ASCII.GetBytes($">{contig}\n{bases}\n");
        return new IndexedFasta(new MemoryStream(file), IndexedFasta.BuildIndex(new MemoryStream(file)));
    }

    /// <summary>An indexed FASTA file as reference (F195). It throws for an unknown contig; the annotation and the isoforms are those without a reference then, as with a callback that returns null.</summary>
    [Test]
    public void FusionTranscripts_WithIndexedFasta_UnknownContigHasNoSequence()
    {
        IndexedFasta fasta = Fasta("chr1", EndingGenome), other = Fasta("chr2", EndingGenome);
        FusionGeneAnnotation annotation = EndingGenes();
        FusionTranscriptPair Resolve(Func<string, long, long, string?> reference) => ResolveFusionTranscripts(annotation, annotation.FindGene("A")!, new("chr1", 112, BreakpointDirection.Downstream),
            annotation.FindGene("B")!, new("chr1", 304, BreakpointDirection.Upstream), new FusionTranscriptOptions(reference)).Pairs.Single();
        FusionTranscriptPair known = Resolve((contig, start, end) => fasta.Fetch(contig, start, end)), unknown = Resolve((contig, start, end) => other.Fetch(contig, start, end)), isNull = Resolve((_, _, _) => null);
        string[] gff3 = [Row("mRNA", 301, 327, "ID=T;Parent=G"), Row("exon", 301, 327, "Parent=T"), Row("CDS", 301, 327, "Parent=T")];
        FusionTranscript Build(Func<string, long, long, string?>? reference) => Single(BuildFusionGeneAnnotation(GffParser.Parse(string.Join('\n', gff3), GffParser.GffFormat.GFF3), referenceSequence: reference));
        FusionTranscript read = Build((contig, start, end) => fasta.Fetch(contig, start, end)), unread = Build((contig, start, end) => other.Fetch(contig, start, end)), without = Build(null);
        Assert.Multiple(() =>
        {
            Assert.That((known.FusionPeptide, known.FrameStatus), Is.EqualTo(("MKGP|DWKLEFH*", BreakpointFrameStatus.InFrame)));
            Assert.That((unknown.FusionPeptide, unknown.FrameStatus, unknown.FusionCdna, unknown.FivePrimeCds), Is.EqualTo(((string?)null, isNull.FrameStatus, (string?)null, (string?)null)));
            Assert.That((read.HasStartCodon, read.CodingLength), Is.EqualTo(((bool?)true, 24L)));
            Assert.That((unread.HasStartCodon, unread.CodingLength), Is.EqualTo((without.HasStartCodon, without.CodingLength)));
        });
    }

    /// <summary>
    /// The first coding exon ends with the contig after one or two bases. Arriba reads three bases of the contig from the start of the CDS (<c>substr</c>, which stops at the end), finds no ATG there and gives no reading frame.
    /// With three bases the start codon is complete.
    /// </summary>
    [TestCase('+', 1)]
    [TestCase('+', 2)]
    [TestCase('-', 1)]
    [TestCase('-', 2)]
    [TestCase('+', 3, "M|kkkkkkkk")]
    [TestCase('-', 3, "M|ffffffff")]
    public void ResolveFusionTranscripts_CdsStartsAtTheEndOfTheContig_NeedsThreeBasesForTheStartCodon(char strand, int bases, string peptide = ".")
    {
        const string ab = "gene_id \"A\"; transcript_id \"TA\"; gene_name \"A\";", bb = "gene_id \"B\"; transcript_id \"TB\"; gene_name \"B\";";
        const int length = 60;
        (int start, int end) = strand == '+' ? (length - bases + 1, length) : (1, bases);
        (int start3, int end3) = strand == '+' ? (1, 27) : (length - 26, length);
        FusionGeneAnnotation annotation = BuildFusionGeneAnnotation(ParseGtf([Row("exon", start, end, ab, strand), Row("CDS", start, end, ab, strand), Row("exon", start3, end3, bb, strand), Row("CDS", start3, end3, bb, strand)]));
        IndexedFasta fasta = Fasta("chr1", bases < 3 ? new string('A', length) : strand == '+' ? new string('A', length - 3) + "ATG" : "CAT" + new string('A', length - 3));
        BreakpointDirection five = strand == '+' ? BreakpointDirection.Downstream : BreakpointDirection.Upstream, three = strand == '+' ? BreakpointDirection.Upstream : BreakpointDirection.Downstream;

        FusionTranscriptPair pair = ResolveFusionTranscripts(annotation, annotation.FindGene("A")!, new("chr1", strand == '+' ? end : start, five), annotation.FindGene("B")!, new("chr1", strand == '+' ? 4 : length - 3, three),
            new FusionTranscriptOptions((contig, from, to) => fasta.Fetch(contig, from, to))).Pairs.Single();

        Assert.That((pair.FusionPeptide, pair.FrameStatus), Is.EqualTo((peptide, bases < 3 ? BreakpointFrameStatus.NotPredicted : BreakpointFrameStatus.OutOfFrame)));
    }

    /// <summary>
    /// A wrong end in the record of a stop codon: it is no codon then and does not count, so the CDS stays as Arriba reads it (it takes no notice of stop_codon records). The length of the record must
    /// not be used up as memory: with one position per base an end of 2147483647 takes more than there is.
    /// </summary>
    [Test]
    public void BuildFusionGeneAnnotation_StopCodonOfMillionsOfBases_IsIgnoredWithoutMemoryForThem()
    {
        string[] lines = [Row("exon", 101, 400, GtfAttributes), Row("CDS", 201, 314, GtfAttributes), Row("start_codon", 201, 203, GtfAttributes), Row("stop_codon", 315, 5_000_000, GtfAttributes)];
        GffParser.GffRecord[] records = [.. GffParser.Parse(string.Join('\n', lines), GffParser.GffFormat.GTF)];
        long before = GC.GetAllocatedBytesForCurrentThread();
        FusionTranscript transcript = Single(BuildFusionGeneAnnotation(records));
        Assert.That(GC.GetAllocatedBytesForCurrentThread() - before, Is.LessThan(5_000_000));
        Assert.That((transcript.CodingLength, transcript.StopCodon.Count, transcript.HasStartCodon), Is.EqualTo((114L, 0, (bool?)true)));
    }

    [Test]
    public void ResolveFusionTranscripts_InvalidArguments()
    {
        FusionGeneAnnotation annotation = TwoGenes();
        FusionGene a = annotation.FindGene("A")!, b = annotation.FindGene("B")!;
        FusionGenomicBreakpoint p = new("chr1", 150, BreakpointDirection.Downstream), q = new("chr1", 550, BreakpointDirection.Downstream);
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => BuildFusionGeneAnnotation(null!));
            Assert.Throws<ArgumentNullException>(() => annotation.FindGene(null!));
            Assert.Throws<ArgumentNullException>(() => ResolveFusionTranscripts(null!, a, p, b, q));
            Assert.Throws<ArgumentNullException>(() => ResolveFusionTranscripts(annotation, null!, p, b, q));
            Assert.Throws<ArgumentNullException>(() => ResolveFusionTranscripts(annotation, a, p, null!, q));
            Assert.Throws<ArgumentException>(() => ResolveFusionTranscripts(annotation, a, p with { Chromosome = "chr2" }, b, q));
            Assert.Throws<ArgumentException>(() => ResolveFusionTranscripts(annotation, a, p, b, q, new FusionTranscriptOptions(TranscribedSegments5Prime: [(140, 160)])));
            Assert.Throws<ArgumentException>(() => ResolveFusionTranscripts(annotation, a, p, b, q, new FusionTranscriptOptions((_, _, _) => "A")));
            const FusionTranscribedStrand plus = FusionTranscribedStrand.Forward, minus = FusionTranscribedStrand.Reverse;
            Assert.Throws<ArgumentNullException>(() => ResolveFusionTranscripts(null!, a, p, plus, b, q, minus));
            Assert.Throws<ArgumentNullException>(() => ResolveFusionTranscripts(annotation, a, p, plus, null!, q, minus));
            Assert.Throws<ArgumentNullException>(() => ResolveFusionTranscripts(annotation, null!, p, plus, b, q, minus));
            Assert.Throws<ArgumentException>(() => ResolveFusionTranscripts(annotation, a, p, plus, b, q with { Chromosome = "chr2" }, minus));
            Assert.Throws<ArgumentException>(() => ResolveFusionTranscripts(annotation, a, p, plus, b, q, minus, new FusionTranscriptOptions(TranscribedSegments3Prime: [(540, 560)])));
        });
    }

    #endregion
}
