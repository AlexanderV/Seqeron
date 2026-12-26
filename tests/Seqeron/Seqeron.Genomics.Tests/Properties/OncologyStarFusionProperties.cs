using System.Globalization;
using FsCheck;
using Seqeron.Genomics.Tests.Unit.Oncology;
using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Properties;

/// <summary>
/// Properties of the path from <c>Chimeric.out.junction</c> to the tables of STAR-Fusion (ONCO-FUSION-001 and 003), read from its scripts:
/// <list type="bullet">
/// <item><c>STAR-Fusion.predict</c>: one line per pair of genes and breakpoints, by 4 J + S; the counts are those of the listed reads; a read that the filter for multiple alignments removes supports nothing.</item>
/// <item><c>column_exclusions.pl</c>: the abridged table lacks the two columns of read names. <c>starF_partition_final_by_sc.pl</c>: the reads of a line are divided among the cells.</item>
/// <item><c>fusion_to_coding_region_effect.pl</c>: <c>FUSION_CDS</c> has the left part in lower and the right part in upper case, and the ranges are their lengths.</item>
/// </list>
/// The inputs are random parts of the 60 stored files, whose complete contents are compared with the original elsewhere.
/// </summary>
[TestFixture]
[Category("Property")]
[Category("Oncology")]
public class OncologyStarFusionProperties
{
    private static readonly Lazy<(StarFusionPredictOracle Stored, FusionGeneAnnotation Annotation, IReadOnlyList<StarChimericJunction> Junctions)[]> Cases = new(() =>
        [.. new[] { "starfusion_predict_oracle.txt.gz", "starfusion_chain_oracle.txt.gz" }.SelectMany(f => StarFusionPredictOracle.Load(ArribaPipelineOracle.Resource(f)))
            .Select(s => (s, s.BuildAnnotation(), ReadStarChimericJunctions(s.JunctionLines).Junctions))]);

    /// <summary>A part of the alignments of a stored file, the names of the reads with the barcode of a cell.</summary>
    private static (StarFusionPrediction Prediction, StarChimericJunction[] Junctions, StarFusionPredictOracle Stored, FusionGeneAnnotation Annotation) Predict(Random random)
    {
        (StarFusionPredictOracle stored, FusionGeneAnnotation annotation, IReadOnlyList<StarChimericJunction> all) = Cases.Value[random.Next(Cases.Value.Length)];
        double share = 0.2 + (0.8 * random.NextDouble());
        int cells = random.Next(1, 5);
        Dictionary<string, string> names = all.Select(j => j.ReadName).Distinct().ToDictionary(n => n, n => $"{(random.Next(6) == 0 ? "&" : "")}CELL{random.Next(cells)}@UMI@{n}", StringComparer.Ordinal);
        StarChimericJunction[] junctions = [.. all.Where(_ => random.NextDouble() < share).Select(j => j with { ReadName = names[j.ReadName], ReadGroup = null })];
        return (PredictStarFusionCandidates(junctions, annotation, stored.Options), junctions, stored, annotation);
    }

    [FsCheck.NUnit.Property(MaxTest = 300)]
    public Property PredictStarFusionCandidates_PartsOfFiles_AreSortedUniqueAndCounted() => RandomSeeds.ForAll(seed =>
    {
        (StarFusionPrediction prediction, StarChimericJunction[] junctions, _, _) = Predict(new Random(seed));
        IReadOnlyList<FusionCandidate> candidates = prediction.Candidates;
        // STAR-Fusion.predict: reverse sort by score, left_coords and right_coords (cmp).
        Assert.That(candidates.Zip(candidates.Skip(1)).All(p => (Score(p.First) - Score(p.Second), string.CompareOrdinal(p.First.LeftBreakpoint, p.Second.LeftBreakpoint), string.CompareOrdinal(p.First.RightBreakpoint, p.Second.RightBreakpoint)) is
            ( > 0, _, _) or (0, > 0, _) or (0, 0, >= 0)));
        Assert.That(candidates.Select(c => (c.LeftGene, c.RightGene, c.LeftBreakpoint, c.RightBreakpoint)), Is.Unique);
        HashSet<string> names = [.. junctions.Select(j => j.ReadName)], removed = [.. prediction.RemovedReads.Select(r => r.ReadName)];
        Assert.That(removed.IsSubsetOf(names));
        foreach (FusionCandidate c in candidates)
        {
            Assert.That(c.JunctionReadIds, Is.Unique);
            Assert.That(c.SpanningFragmentIds, Is.Unique);
            Assert.That((c.JunctionReadIds!.Count, c.SpanningFragmentIds!.Count), Is.EqualTo((c.SplitReads5Prime + c.SplitReads3Prime, c.DiscordantMates)));
            Assert.That(c.NoJunctionReadsIdentified, Is.EqualTo(c.JunctionReadIds.Count == 0));
            Assert.That(c.JunctionReadIds.Concat(c.SpanningFragmentIds).All(names.Contains));
            Assert.That((c.LeftGene!.Split('^')[0], c.RightGene!.Split('^')[0]), Is.EqualTo((c.Gene5Prime, c.Gene3Prime)));
        }

        // Reads with one block of alignments in the file are kept or removed as a whole.
        HashSet<string> inOneBlock = [.. junctions.Where((j, i) => i == 0 || junctions[i - 1].ReadName != j.ReadName).GroupBy(j => j.ReadName).Where(g => g.Count() == 1).Select(g => g.Key)];
        Assert.That(candidates.SelectMany(c => c.JunctionReadIds!.Concat(c.SpanningFragmentIds!)).Where(inOneBlock.Contains).Intersect(removed), Is.Empty);

        static int Score(FusionCandidate c) => (4 * (c.SplitReads5Prime + c.SplitReads3Prime)) + c.DiscordantMates;
    });

    private static IReadOnlyList<FusionCall> CallsOf(StarFusionPrediction prediction, StarFusionPredictOracle stored, FusionGeneAnnotation annotation) => stored.Detect(prediction.Candidates, annotation, Math.Max(stored.Fragments, 1000), applyAnnotationFilter: false);

    [FsCheck.NUnit.Property(MaxTest = 200)]
    public Property WriteStarFusionOutput_AbridgedAndByCell_AreThePartsOfTheWholeTable() => RandomSeeds.ForAll(seed =>
    {
        (StarFusionPrediction prediction, _, StarFusionPredictOracle stored, FusionGeneAnnotation annotation) = Predict(new Random(seed));

        // All candidates as calls: more lines than the filters leave.
        FusionCall[] calls = [.. prediction.Candidates.Select(c => new FusionCall(c.Gene5Prime, c.Gene3Prime, c.SplitReads5Prime, c.DiscordantMates, c.SplitReads5Prime + c.DiscordantMates, FusionReadingFrame.Unknown,
            LeftBreakpoint: c.LeftBreakpoint, RightBreakpoint: c.RightBreakpoint, Candidate: c)), .. CallsOf(prediction, stored, annotation)];
        string[][] full = Table(StarFusionOutputOracle.Write(calls)), abridged = Table(StarFusionOutputOracle.Write(calls, new StarFusionOutputOptions(Abridged: true)));
        int[] kept = [.. Enumerable.Range(0, full[0].Length).Where(i => full[0][i] is not ("JunctionReads" or "SpanningFrags"))];
        Assert.That(full[0].Length - kept.Length, Is.EqualTo(2));
        Assert.That(abridged, Is.EqualTo(full.Select(line => kept.Select(i => line[i]).ToArray())));

        calls = calls[..prediction.Candidates.Count];
        full = Table(StarFusionOutputOracle.Write(calls));
        string[][] byCell = Table(ByCell(false)), byCellAbridged = Table(ByCell(true));
        int[] keptByCell = [.. Enumerable.Range(0, byCell[0].Length).Where(i => byCell[0][i] is not ("JunctionReads" or "SpanningFrags"))];
        Assert.That(byCellAbridged, Is.EqualTo(byCell.Select(line => keptByCell.Select(i => line[i]).ToArray())));

        (string, string, string)[] keys = [.. full.Skip(1).Select(l => Key(full[0], l))];
        foreach (string[] line in full.Skip(1))
        {
            string[][] cells = [.. byCell.Skip(1).Where(l => Key(byCell[0], l) == Key(full[0], line))];
            string[] junctionReads = Reads(Field(full[0], line, "JunctionReads")), spanning = Reads(Field(full[0], line, "SpanningFrags"));
            Assert.That(cells.Sum(l => Number(byCell[0], l, "JunctionReadCount")), Is.EqualTo(Number(full[0], line, "JunctionReadCount")));
            Assert.That(cells.SelectMany(l => Reads(Field(byCell[0], l, "JunctionReads"))).Order(StringComparer.Ordinal), Is.EqualTo(junctionReads.Order(StringComparer.Ordinal)));

            // A cell without junction reads for this line is left out if it has some for another line with the same genes.
            HashSet<string> elsewhere = [.. byCell.Skip(1).Where(l => l[0] == line[0] && Number(byCell[0], l, "JunctionReadCount") > 0).Select(l => l[1])], here = [.. junctionReads.Select(Cell)];
            string[] expected = [.. spanning.Where(r => here.Contains(Cell(r)) || !elsewhere.Contains(Cell(r)))];
            Assert.That(cells.SelectMany(l => Reads(Field(byCell[0], l, "SpanningFrags"))).Order(StringComparer.Ordinal), Is.EqualTo(expected.Order(StringComparer.Ordinal)));
            Assert.That(cells.SelectMany(l => Reads(Field(byCell[0], l, "JunctionReads")).Concat(Reads(Field(byCell[0], l, "SpanningFrags"))).Select(r => Cell(r) == l[1])), Is.All.True);
        }

        Assert.That(byCell.Skip(1).Select(l => Key(byCell[0], l)).Except(keys), Is.Empty);

        IReadOnlyList<string> ByCell(bool isAbridged)
        {
            using var writer = new StringWriter(CultureInfo.InvariantCulture);
            WriteStarFusionOutputByCell(writer, calls, isAbridged);
            return writer.ToString().TrimEnd('\n').Split('\n');
        }

        static string[][] Table(IEnumerable<string> lines) => [.. lines.Select(l => l.Split('\t'))];
        static string Field(string[] header, string[] line, string column) => line[Array.IndexOf(header, column)];
        static int Number(string[] header, string[] line, string column) => int.Parse(Field(header, line, column), CultureInfo.InvariantCulture);
        static (string, string, string) Key(string[] header, string[] line) => (Field(header, line, "LeftGene") + Field(header, line, "RightGene"), Field(header, line, "LeftBreakpoint"), Field(header, line, "RightBreakpoint"));
        static string[] Reads(string text) => text == "." ? [] : text.Split(',');
        static string Cell(string read) => read.TrimStart('&').Split('@')[0];
    });

    [FsCheck.NUnit.Property(MaxTest = 300)]
    public Property PredictStarFusionCodingEffects_RandomBreakpoints_AreTheTwoPartsOfTheCds() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        RandomFusionGenes genes = RandomFusionGenes.Create(random);
        FusionGeneAnnotation annotation = genes.BuildAnnotation();
        FusionGene left = annotation.FindGene("ID_G0")!, right = annotation.FindGene("ID_G1")!;
        FusionCall call = Call(At(left), At(right));
        IReadOnlyList<StarFusionCodingEffect> effects = PredictStarFusionCodingEffects(call, annotation, genes.Bases);
        Assert.That(effects.Select(e => (e.LeftCdsId, e.RightCdsId)), Is.Unique);
        Assert.That(effects.Select(e => e.IsInFrame ? 1 : 0), Is.Ordered.Descending, "the best effect comes first");
        foreach (StarFusionCodingEffect e in effects)
        {
            int length = e.FusionCds.TakeWhile(char.IsAsciiLetterLower).Count();
            Assert.That(e.FusionCds.Skip(length).All(char.IsAsciiLetterUpper));
            Assert.That((length, e.FusionCds.Length - length), Is.EqualTo((e.LeftCdsEnd, e.RightCdsLength - e.RightCdsStart + 1)));
            Assert.That(e.LeftCdsEnd, Is.GreaterThan(0));
        }

        // The overload for a call reads the breakpoints as this function does: the breakpoints of the text, in the order left and right, on the side that follows from the strand.
        Assert.That(Describe(ResolveFusionTranscripts(call, annotation, new FusionTranscriptOptions(genes.Bases))!), Is.EqualTo(Describe(ResolveFusionTranscripts(annotation,
            left, Breakpoint(left, call.LeftBreakpoint!, true), right, Breakpoint(right, call.RightBreakpoint!, false), new FusionTranscriptOptions(genes.Bases)))));

        // A breakpoint without strand has that of its gene.
        FusionCall sense = Call($"chr1:{call.LeftBreakpoint!.Split(':')[1]}:{Strand(left)}", $"chr2:{call.RightBreakpoint!.Split(':')[1]}:{Strand(right)}"), noStrand = Call(sense.LeftBreakpoint![..^2], sense.RightBreakpoint![..^2]);
        Assert.That(PredictStarFusionCodingEffects(noStrand, annotation, genes.Bases), Is.EqualTo(PredictStarFusionCodingEffects(sense, annotation, genes.Bases)));
        Assert.That(Describe(ResolveFusionTranscripts(noStrand, annotation)!), Is.EqualTo(Describe(ResolveFusionTranscripts(sense, annotation)!)));

        string At(FusionGene g) => string.Create(CultureInfo.InvariantCulture, $"{g.Chromosome}:{random.Next((int)g.Start, (int)g.End + 1)}:{(random.Next(8) == 0 ? "?" : Strand(g))}");
        static char Strand(FusionGene g) => g.OnForwardStrand ? '+' : '-';
        static FusionGenomicBreakpoint Breakpoint(FusionGene gene, string text, bool isLeft) =>
            new(gene.Chromosome, long.Parse(text.Split(':')[1], CultureInfo.InvariantCulture), text.EndsWith('+') == isLeft ? BreakpointDirection.Downstream : BreakpointDirection.Upstream);
        static string Describe(FusionTranscriptResolution r) => $"{r.Site5Prime} {r.Site3Prime} {r.FrameStatus} {r.FivePrimeSense} {r.ThreePrimeSense} " + string.Join('\n', r.Pairs.Select(p => $"{p.FivePrime.TranscriptId} {p.ThreePrime!.TranscriptId} {p.FusionCdna} {p.FusionPeptide}"));
        FusionCall Call(string leftBreakpoint, string rightBreakpoint) => new("G0", "G1", 1, 0, 1, FusionReadingFrame.Unknown, LeftBreakpoint: leftBreakpoint, RightBreakpoint: rightBreakpoint,
            Candidate: new FusionCandidate("G0", "G1", 1, 0, 0, LeftBreakpoint: leftBreakpoint, RightBreakpoint: rightBreakpoint, LeftGene: "G0^ID_G0", RightGene: "G1^ID_G1"));
    });
}
