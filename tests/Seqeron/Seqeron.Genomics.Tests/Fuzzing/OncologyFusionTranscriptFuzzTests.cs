using System.Globalization;
using Seqeron.Genomics.Tests.Properties;
using Seqeron.Genomics.Tests.Unit.Oncology;
using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Damaged input files for the fusion transcripts, the protein domains and the chain of STAR-Fusion (ONCO-FUSION-001 and 003): GTF, GFF3, <c>Chimeric.out.junction</c>, the FusionAnnotator files,
/// <c>PFAM.domtblout.dat</c>, the final table, and calls with breakpoints of any text. A result or a documented exception is allowed, and a result must fit together.
/// </summary>
[TestFixture]
[Category("Fuzzing")]
[Category("Oncology")]
public class OncologyFusionTranscriptFuzzTests
{
    private static readonly Lazy<StarFusionPredictOracle[]> Chains = new(() => [.. StarFusionPredictOracle.Load(ArribaPipelineOracle.Resource("starfusion_chain_oracle.txt.gz"))]);

    private static readonly Lazy<StarFusionOutputOracle[]> Outputs = new(() =>
    {
        using Stream stream = typeof(OncologyFusionTranscriptFuzzTests).Assembly.GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Oncology.starfusion_coding_effect_oracle.txt.gz")!;
        return [.. StarFusionOutputOracle.Load(stream)];
    });

    private static IReadOnlyList<GffParser.GffRecord>? Parse(IEnumerable<string> lines, GffParser.GffFormat format)
    {
        try
        {
            return [.. GffParser.Parse(string.Join('\n', lines), format)];
        }
        catch (FormatException)
        {
            return null;
        }
    }

    [Test]
    public void ResolveFusionTranscripts_DamagedAnnotation_GivesTranscriptsThatFitTogether()
    {
        int resolved = 0;
        int accepted = TextFuzzing.CountAccepted(2000, (random, mutator) =>
        {
            RandomFusionGenes genes = RandomFusionGenes.Create(random);
            bool isGtf = random.Next(2) == 0;
            if (Parse(mutator.Lines(isGtf ? genes.ToGtf() : genes.ToGff3(), 0.2), isGtf ? GffParser.GffFormat.GTF : GffParser.GffFormat.GFF3) is not { } records)
            {
                return;
            }

            FusionGeneAnnotation annotation = BuildFusionGeneAnnotation(records);
            Assert.That(GetFusionGeneSpans(annotation).Values, Is.All.Matches<GeneSpan>(s => s.Start <= s.End));
            if (annotation.FindGene("ID_G0") is not { } five || annotation.FindGene("ID_G1") is not { } three)
            {
                return;
            }

            var options = new FusionTranscriptOptions((contig, start, end) => start >= 1 && end <= RandomFusionGenes.ContigLength ? genes.Bases(contig, start, end) : null);
            FusionTranscriptResolution result = ResolveFusionTranscripts(annotation, five, Breakpoint(five), three, Breakpoint(three), options);
            resolved += result.Pairs.Count;
            foreach (FusionTranscriptPair pair in result.Pairs.Where(p => p.FusionCdna is not null))
            {
                Assert.That(pair.FusionCdna, Is.EqualTo(pair.RetainedFivePrimeCdna + pair.RetainedThreePrimeCdna));
            }

            FusionGenomicBreakpoint Breakpoint(FusionGene gene) => new(gene.Chromosome, random.Next(-1, RandomFusionGenes.ContigLength + 2), random.Next(2) == 0 ? BreakpointDirection.Downstream : BreakpointDirection.Upstream);
        }, typeof(ArgumentException));
        Assert.That(accepted, Is.GreaterThan(1000));
        Assert.That(resolved, Is.GreaterThan(1000));
    }

    [Test]
    public void ResolveFusionTranscripts_CallWithAnyText_GivesAResultOrNull()
    {
        RandomFusionGenes genes = RandomFusionGenes.Create(new Random(1));
        FusionGeneAnnotation annotation = genes.BuildAnnotation();
        int resolved = 0;
        int accepted = TextFuzzing.CountAccepted(5000, (random, mutator) =>
        {
            string left = Text("chr1:100:+"), right = Text("chr2:200:-"), leftGene = Text("G0^ID_G0"), rightGene = Text("G1^ID_G1");
            var call = new FusionCall("G0", "G1", 1, 0, 1, FusionReadingFrame.Unknown, LeftBreakpoint: left, RightBreakpoint: right, Candidate: new FusionCandidate("G0", "G1", 1, 0, 0, LeftBreakpoint: left, RightBreakpoint: right, LeftGene: leftGene, RightGene: rightGene));
            resolved += ResolveFusionTranscripts(call, annotation) is null ? 0 : 1;
            PredictStarFusionCodingEffects(call, annotation, (contig, start, end) => genes.Bases(contig, start, end));

            string Text(string text) => random.Next(3) == 0 ? mutator.Line(text) : text;
        });
        Assert.That(accepted, Is.EqualTo(5000));
        Assert.That(resolved, Is.InRange(1000, 4900));
    }

    [Test]
    public void LoadProteinDomains_DamagedLines_GivesSharesBetween0And100()
    {
        int found = 0;
        int accepted = TextFuzzing.CountAccepted(2000, (random, mutator) =>
        {
            RandomFusionGenes genes = RandomFusionGenes.Create(random);
            FusionGeneAnnotation annotation = genes.BuildAnnotation();
            string[] lines = [.. annotation.Genes.SelectMany(g => Enumerable.Range(0, 4).Select(i => $"{g.Chromosome}\tpfam\tprotein_domain\t{random.Next((int)g.Start, (int)g.End)}\t{random.Next((int)g.Start, (int)g.End + 40)}\t.\t+\t.\tName=D{i % 3}%20x;gene_id={g.GeneId};gene_name={g.GeneName}"))];
            FusionProteinDomainAnnotation domains = LoadProteinDomains(mutator.Lines(lines, 0.5), annotation);
            foreach (FusionGene gene in annotation.Genes)
            {
                IReadOnlyList<RetainedProteinDomain> retained = GetRetainedProteinDomains(domains, gene, new FusionGenomicBreakpoint(gene.Chromosome, random.Next((int)gene.Start, (int)gene.End + 1), random.Next(2) == 0 ? BreakpointDirection.Downstream : BreakpointDirection.Upstream), random.Next(2) == 0);
                Assert.That(retained.Select(d => d.RetainedPercent), Is.All.InRange(0, 100));
                found += retained.Count;
            }
        }, typeof(ArgumentException), typeof(FormatException));
        Assert.That(accepted, Is.GreaterThan(1000));
        Assert.That(found, Is.GreaterThan(1000));
    }

    [Test]
    public void StarFusionChain_DamagedJunctions_WritesTablesThatFitTogether()
    {
        int written = 0;
        int accepted = TextFuzzing.CountAccepted(400, (random, mutator) =>
        {
            StarFusionPredictOracle stored = Chains.Value[random.Next(Chains.Value.Length)];
            FusionGeneAnnotation annotation = stored.BuildAnnotation();
            string[] lines = [.. stored.JunctionLines];

            // Some files with any damage; in the others the lines that can be read, so that the damage gets further.
            StarChimericJunctionFile file = ReadStarChimericJunctions(random.Next(4) == 0 ? mutator.Lines(lines, 0.02) : [.. lines.Select((l, i) => i > 0 && random.Next(10) == 0 && mutator.Line(l) is var damaged && CanBeRead(lines[0], damaged) ? damaged : l)]);
            StarFusionPrediction prediction = PredictStarFusionCandidates(file.Junctions, annotation, stored.Options);
            Assert.That(prediction.Candidates, Is.All.Matches<FusionCandidate>(c => c.SplitReads5Prime >= 0 && c.DiscordantMates >= 0 && c.SplitReads5Prime + c.DiscordantMates > 0));
            FusionCall[] calls = [.. prediction.Candidates.Select(c => new FusionCall(c.Gene5Prime, c.Gene3Prime, c.SplitReads5Prime, c.DiscordantMates, c.SplitReads5Prime + c.DiscordantMates, FusionReadingFrame.Unknown, LeftBreakpoint: c.LeftBreakpoint, RightBreakpoint: c.RightBreakpoint, Candidate: c))];
            IReadOnlyList<string> table = StarFusionOutputOracle.Write(calls);
            Assert.That(table, Has.Count.EqualTo(calls.Length + 1));
            Assert.That(table.Select(l => l.Count(c => c == '\t')).Distinct().ToArray(), Has.Length.EqualTo(1));
            written += calls.Length;
        }, typeof(ArgumentException), typeof(FormatException));
        Assert.That(accepted, Is.GreaterThan(150));
        Assert.That(written, Is.GreaterThan(1000));
    }

    private static bool CanBeRead(string header, string line)
    {
        try
        {
            return ReadStarChimericJunctions([header, line]).Junctions.Count == 1;
        }
        catch (Exception e) when (e is ArgumentException or FormatException)
        {
            return false;
        }
    }

    [Test]
    public void WriteStarFusionOutputByCell_DamagedTable_KeepsTheColumnsOrThrowsAnArgumentException()
    {
        int accepted = TextFuzzing.CountAccepted(1000, (random, mutator) =>
        {
            StarFusionOutputOracle stored = Outputs.Value[random.Next(Outputs.Value.Length)];
            IReadOnlyList<string> table = StarFusionOutputOracle.Write(stored.ReadCalls()), damaged = [.. table.Select((l, i) => random.Next(i == 0 ? 30 : 12) == 0 ? mutator.Line(l) : l)];
            using var writer = new StringWriter(CultureInfo.InvariantCulture);
            WriteStarFusionOutputByCell(writer, damaged);
            string[] lines = writer.ToString().TrimEnd('\n').Split('\n');
            Assert.That(lines[0].Split('\t')[1], Is.EqualTo("Cell"));
            Assert.That(lines.Select(l => l.Count(c => c == '\t')).Distinct().ToArray(), Has.Length.EqualTo(1));
        }, typeof(ArgumentException));
        Assert.That(accepted, Is.GreaterThan(300));
    }

    [Test]
    public void AnnotateFusion_DamagedFiles_GivesAnAnnotationOrADocumentedException()
    {
        string[] pairs = ["A--B\tCosmic\t{\"Cosmic\":[\"x=1\"]}", "C--D\tHaasMedCancer\tx", "B--A\tMitelman\t{}"], hits = ["#query_gene_acc\ttarget_gene_acc\tavg_per_id\tmin_Evalue\tpct_query_len\tpct_target_len", "A\tC\t99.1\t1e-50\t12.5\t80", "B\tD\t85\t2e-9\t40\t3", "D\tD\t100\t0\t100\t100"];
        int annotated = 0;
        int accepted = TextFuzzing.CountAccepted(3000, (random, mutator) =>
        {
            RandomFusionGenes genes = RandomFusionGenes.Create(random);
            FusionAnnotationLibrary library = BuildFusionAnnotationLibrary(random.Next(2) == 0 ? null : genes.BuildAnnotation(), mutator.Lines(pairs, 0.5), random.Next(2) == 0 ? hits : mutator.Lines(hits, 0.5));
            foreach (string name in new[] { "A--B", "G0--G1", "ID_G0--ID_G1" })
            {
                annotated += AnnotateFusion(mutator.Line(name), library, includeReciprocal: true) is null ? 0 : 1;
                library.AreGenesSimilar(mutator.Line("A"), "C");
            }
        }, typeof(ArgumentException), typeof(FormatException));
        Assert.That(accepted, Is.GreaterThan(1500));
        Assert.That(annotated, Is.GreaterThan(500));
    }

    [Test]
    public void ReadPfamDomainTable_DamagedLines_GivesDomainsOrAFormatException()
    {
        string[] lines = [.. Outputs.Value.SelectMany(c => c["PFAM"]).Take(200)];
        Assert.That(ReadPfamDomainTable(lines), Is.Not.Empty);
        int accepted = TextFuzzing.CountAccepted(1000, (_, mutator) =>
        {
            IReadOnlyDictionary<string, IReadOnlyList<PfamDomainHit>> domains = ReadPfamDomainTable(mutator.Lines(lines, 0.05));
            Assert.That(domains.Values, Is.All.Not.Empty);
            Assert.That(domains.Values.Sum(d => d.Count), Is.LessThanOrEqualTo(lines.Length + 10));
        }, typeof(FormatException));
        Assert.That(accepted, Is.GreaterThan(200));
    }

    [Test]
    public void GtfFeatureNames_DamagedText_GivesNamesOrAnArgumentException()
    {
        int accepted = TextFuzzing.CountAccepted(5000, (_, mutator) =>
        {
            GtfFeatureNames names = GtfFeatureNames.Parse(mutator.Line("gene_name=a|b gene_id=c transcript_id=d feature_exon=e feature_CDS=f"));
            Assert.That(new[] { names.GeneName, names.GeneId, names.TranscriptId, names.Exon, names.Cds }, Is.All.Not.Empty);
        }, typeof(ArgumentException), typeof(FormatException));
        Assert.That(accepted, Is.InRange(500, 4900));
    }
}
