using System.Globalization;
using Seqeron.Genomics.IO;
using Seqeron.Genomics.Oncology;
using Candidate = Seqeron.Genomics.Oncology.OncologyAnalyzer.FusionCandidate;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

/// <summary>
/// One case of <c>starfusion_predict_oracle.txt.gz</c> or <c>starfusion_chain_oracle.txt.gz</c>: a random genome, GTF and <c>Chimeric.out.junction</c> with the output of the unmodified STAR-Fusion scripts (TestData/Oncology/gen_starfusion_predict.py), and the comparison
/// of the library with it as text.
/// </summary>
internal sealed class StarFusionPredictOracle
{
    private readonly string[] _parameters;
    private readonly HashSet<string> _pairs = new(StringComparer.Ordinal);
    private readonly Dictionary<string, OncologyAnalyzer.StarSimilarRegions> _similar = new(StringComparer.Ordinal);
    private readonly Dictionary<string, string> _annotations = new(StringComparer.Ordinal);
    private readonly List<string> _keyPairs = [], _blastPairs = [];

    private StarFusionPredictOracle(string[] parameters) => _parameters = parameters;

    private int Number(int parameter) => int.Parse(_parameters[parameter], CultureInfo.InvariantCulture);

    public string Name => _parameters[0];
    public int MinPctMultimapping => Number(1);
    public bool RemoveDuplicates => _parameters[2] == "0";
    public long Fragments => long.Parse(_parameters[3], CultureInfo.InvariantCulture);
    public Dictionary<string, string> Contigs { get; } = new(StringComparer.Ordinal);
    public List<string> Gtf { get; } = [];
    public List<string> Spans { get; } = [];
    public List<string> JunctionLines { get; } = [];
    public List<string> Hits { get; } = [];
    public List<string> Failed { get; } = [];
    public List<string> Preliminary { get; } = [];
    public List<string> Table { get; } = [];
    public List<string> Scores { get; } = [];

    public static List<StarFusionPredictOracle> Load(IEnumerable<string> lines)
    {
        var cases = new List<StarFusionPredictOracle>();
        foreach (string line in lines)
        {
            int tab = line.IndexOf('\t');
            if (tab < 0)
            {
                continue;
            }

            string content = line[(tab + 1)..];
            string[] t = content.Split('\t');
            switch (line[..tab])
            {
                case "CASE": cases.Add(new StarFusionPredictOracle(t)); break;
                case "CONTIG": cases[^1].Contigs.Add(t[0], t[1]); break;
                case "GTF": cases[^1].Gtf.Add(content); break;
                case "SPAN": cases[^1].Spans.Add(content); break;
                case "PAIR": cases[^1]._pairs.Add(content); break;
                case "KEY": cases[^1]._keyPairs.Add(content); break;
                case "BLAST": cases[^1]._blastPairs.Add(content); break;
                case "SIM": cases[^1]._similar.Add(t[0] + "--" + t[1], new OncologyAnalyzer.StarSimilarRegions(Regions(t[2]), Regions(t[3]))); break;
                case "JUNC": cases[^1].JunctionLines.Add(content); break;
                case "HITS": cases[^1].Hits.Add(content); break;
                case "FAIL": cases[^1].Failed.Add(content); break;
                case "PRE": cases[^1].Preliminary.Add(content); break;
                case "ANNOT": cases[^1]._annotations.Add(t[0], t[1]); break;
                case "SCORE": cases[^1].Scores.Add(content); break;
                case "HEAD" or "OUT": cases[^1].Table.Add(content); break;
            }
        }

        return cases;

        static (long Start, long End)[] Regions(string text) => [.. text.Split(',').Select(r => r.Split('-')).Select(r => (long.Parse(r[0], CultureInfo.InvariantCulture), long.Parse(r[1], CultureInfo.InvariantCulture)))];
    }

    public OncologyAnalyzer.FusionGeneAnnotation BuildAnnotation() => OncologyAnalyzer.BuildFusionGeneAnnotation(GffParser.Parse(string.Join('\n', Gtf), GffParser.GffFormat.GTF));

    public OncologyAnalyzer.StarFusionPredictOptions Options => new(
        (contig, start, end) => Contigs.TryGetValue(contig, out string? bases) ? start > bases.Length ? "" : bases[((int)start - 1)..(int)Math.Min(end, bases.Length)] : null,
        AreSimilar, (a, b) => _similar.GetValueOrDefault(a + "--" + b), MinPctMultimapping, RemoveDuplicates, Number(8));

    private static string Fixed(double value, string format) => value.ToString(format, CultureInfo.InvariantCulture);

    /// <summary>The pairs of <c>blast_pairs.idx</c>: names only, or the table that <c>index_blast_pairs.pl</c> reads.</summary>
    private Func<string, string, bool> AreSimilar => HasAnnotationLibrary ? BuildAnnotationLibrary(null).AreGenesSimilar : (a, b) => _pairs.Contains(a + "--" + b);

    /// <summary>Whether FusionAnnotator wrote the annotations of this case. Otherwise they are random input.</summary>
    public bool HasAnnotationLibrary => _blastPairs.Count > 0;

    private OncologyAnalyzer.FusionAnnotationLibrary BuildAnnotationLibrary(OncologyAnalyzer.FusionGeneAnnotation? annotation) => OncologyAnalyzer.BuildFusionAnnotationLibrary(annotation, _keyPairs, _blastPairs);

    public IReadOnlyList<Candidate> Annotate(IEnumerable<Candidate> candidates) => HasAnnotationLibrary ? [.. candidates] : [.. candidates.Select(c => c with { Annotations = _annotations[c.Gene5Prime + "--" + c.Gene3Prime] })];

    /// <summary>DetectFusions as the driver runs the filters.</summary>
    public IReadOnlyList<OncologyAnalyzer.FusionCall> Detect(IEnumerable<Candidate> candidates, OncologyAnalyzer.FusionGeneAnnotation annotation, long fragments, bool applyAnnotationFilter = true)
    {
        OncologyAnalyzer.FusionAnnotationLibrary library = BuildAnnotationLibrary(annotation);
        IReadOnlyDictionary<string, OncologyAnalyzer.GeneSpan> spans = OncologyAnalyzer.GetFusionGeneSpans(annotation);
        return OncologyAnalyzer.DetectFusions(candidates, new OncologyAnalyzer.FusionDetectionThresholds(MinJunctionReads: Number(7)), new OncologyAnalyzer.FusionFilterOptions(
            TotalRnaSeqFragments: fragments, MaxPromiscuity: Number(4), AggregateNovelJunctionDist: Number(5),
            MinFfpm: double.Parse(_parameters[6], CultureInfo.InvariantCulture), ArePartnersParalogs: AreSimilar, GeneSpanLookup: g => spans[g],
            ApplyAnnotationFilter: applyAnnotationFilter, FusionAnnotator: HasAnnotationLibrary ? name => OncologyAnalyzer.AnnotateFusion(name, library) : null));
    }

    /// <summary>The library's lines for every kind of expected line.</summary>
    public IEnumerable<(string Kind, IReadOnlyList<string> Expected, IReadOnlyList<string> Actual)> Compare()
    {
        OncologyAnalyzer.FusionGeneAnnotation annotation = BuildAnnotation();
        IReadOnlyDictionary<string, OncologyAnalyzer.GeneSpan> spans = OncologyAnalyzer.GetFusionGeneSpans(annotation);
        // gene_id, contig, start, end, strand, symbol. Gene_overlap_check.pm keeps the last line with a name, first the symbol, then the identifier.
        var expected = new SortedDictionary<string, string>(StringComparer.Ordinal);
        foreach (string[] line in Spans.Select(s => s.Split('\t')))
        {
            expected[line[5]] = expected[line[0]] = $"{line[1]}:{line[2]}-{line[3]}";
        }

        yield return ("spans", [.. expected.Select(e => $"{e.Key} {e.Value}")],
            [.. spans.OrderBy(s => s.Key, StringComparer.Ordinal).Select(s => $"{s.Key} {s.Value.Chromosome}:{s.Value.Start}-{s.Value.End}")]);

        OncologyAnalyzer.StarChimericJunctionFile file = OncologyAnalyzer.ReadStarChimericJunctions(JunctionLines);
        yield return ("fragments, skipped lines", [$"{Fragments} {Number(9)}"], [$"{file.TotalFragments ?? 0} {file.SkippedLines}"]);

        var exons = new OncologyAnalyzer.StarExonIndex(annotation);
        yield return ("hits", Hits, [.. file.Junctions.Select(j => OncologyAnalyzer.MapStarAlignment(j, exons)).Select(a => HitText(a.Left) + "\t" + HitText(a.Right))]);

        OncologyAnalyzer.StarFusionPrediction prediction = OncologyAnalyzer.PredictStarFusionCandidates(file.Junctions, annotation, Options);
        yield return ("removed reads", Failed, [.. prediction.RemovedReads.Select(r => r.ReadName + "\t" + r.Reason)]);
        yield return ("candidates", Preliminary, CandidateTexts(prediction));

        IReadOnlyList<OncologyAnalyzer.FusionCall> calls = Detect(Annotate(prediction.Candidates), annotation, file.TotalFragments ?? 0);
        yield return ("final table", Table, StarFusionOutputOracle.Write(calls, new OncologyAnalyzer.StarFusionOutputOptions(IncludeFfpm: Fragments > 0)));
        yield return ("scores", Scores, [.. calls.Select(c => Fixed(c.Score, "G15"))]);
    }

    private static string HitText(OncologyAnalyzer.StarSegment side) => side.Hits.Count == 0
        ? "."
        : string.Join(';', side.Hits.Select(h => $"{h.Gene}|{h.Delta}|{(h.Sense ? 's' : 'a')}|{(h.GeneForward ? '+' : '-')}|{side.Breakpoint}|{side.AnchorLength}|{side.Chromosome}"));

    public static IReadOnlyList<string> CandidateTexts(OncologyAnalyzer.StarFusionPrediction prediction) => [.. prediction.Candidates.Select(CandidateText)];

    // The preliminary table has no estimated reads, no FFPM and no annotations.
    private static string CandidateText(Candidate c)
    {
        int junction = c.SplitReads5Prime + c.SplitReads3Prime;
        var call = new OncologyAnalyzer.FusionCall(c.Gene5Prime, c.Gene3Prime, junction, c.DiscordantMates, junction + c.DiscordantMates, OncologyAnalyzer.FusionReadingFrame.Unknown,
            LeftBreakpoint: c.LeftBreakpoint, RightBreakpoint: c.RightBreakpoint, Candidate: c);
        string[] x = StarFusionOutputOracle.Write([call], new OncologyAnalyzer.StarFusionOutputOptions(IncludeFfpm: false))[1].Split('\t');
        return string.Join('\t', [.. x[..3], .. x[5..^1]]);
    }
}
