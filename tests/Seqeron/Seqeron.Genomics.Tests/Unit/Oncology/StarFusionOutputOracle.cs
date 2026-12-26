using System.Globalization;
using System.IO.Compression;
using Seqeron.Genomics.IO;
using Seqeron.Genomics.Oncology;
using Candidate = Seqeron.Genomics.Oncology.OncologyAnalyzer.FusionCandidate;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

/// <summary>
/// One case of <c>starfusion_annotator_oracle.txt.gz</c> or <c>starfusion_coding_effect_oracle.txt.gz</c>: random input with the output of the unmodified scripts (TestData/Oncology/gen_starfusion_output.py), and the comparison of the library
/// with it as text.
/// </summary>
internal sealed class StarFusionOutputOracle
{
    private const int EffectColumns = 10;

    private readonly string[] _parameters;
    private readonly Dictionary<string, List<string>> _lines = new(StringComparer.Ordinal);

    private StarFusionOutputOracle(string[] parameters) => _parameters = parameters;

    public string Name => _parameters[0];

    public IReadOnlyList<string> this[string kind] => _lines.GetValueOrDefault(kind) ?? [];

    public static List<StarFusionOutputOracle> Load(Stream compressed)
    {
        using var reader = new StreamReader(new GZipStream(compressed, CompressionMode.Decompress));
        var cases = new List<StarFusionOutputOracle>();
        while (reader.ReadLine() is { } line)
        {
            int tab = line.IndexOf('\t');
            string kind = tab < 0 ? "" : line[..tab], content = line[(tab + 1)..];
            if (kind == "CASE")
            {
                cases.Add(new StarFusionOutputOracle(content.Split('\t')));
            }
            else if (tab > 0)
            {
                if (!cases[^1]._lines.TryGetValue(kind, out List<string>? lines))
                {
                    cases[^1]._lines[kind] = lines = [];
                }

                lines.Add(content);
            }
        }

        return cases;
    }

    public OncologyAnalyzer.FusionGeneAnnotation BuildAnnotation() => OncologyAnalyzer.BuildFusionGeneAnnotation(GffParser.Parse(string.Join('\n', this["GTF"]), GffParser.GffFormat.GTF));

    /// <summary>The lines <c>name, annotations</c> of FusionAnnotator; a name that it cannot read has no annotations.</summary>
    public IReadOnlyList<string> Annotate()
    {
        OncologyAnalyzer.FusionAnnotationLibrary library = OncologyAnalyzer.BuildFusionAnnotationLibrary(BuildAnnotation(), this["KEY"], this["BLAST"]);
        return [.. this["NAME"].Select(l => l.Split('\t')[0]).Select(name =>
            OncologyAnalyzer.AnnotateFusion(name, library, int.Parse(_parameters[1], CultureInfo.InvariantCulture), _parameters[2] == "1") is { } annotations ? name + "\t" + annotations : name)];
    }

    /// <summary>The calls behind the lines <c>FULL</c>.</summary>
    public IReadOnlyList<OncologyAnalyzer.FusionCall> ReadCalls()
    {
        string[] header = this["FULL"][0].Split('\t');
        return [.. this["FULL"].Skip(1).Select(l => l.Split('\t')).Select(x => ReadCall(column => Array.IndexOf(header, column) is >= 0 and var i ? x[i] : null))];
    }

    public static OncologyAnalyzer.FusionCall ReadCall(Func<string, string?> column)
    {
        string[] genes = column("#FusionName")!.Split("--");
        int junction = int.Parse(column("JunctionReadCount")!, CultureInfo.InvariantCulture), spanning = int.Parse(column("SpanningFragCount")!, CultureInfo.InvariantCulture);
        var candidate = new Candidate(genes[0], genes[1], junction, 0, spanning, NonReferenceSplice: column("SpliceType") == "INCL_NON_REF_SPLICE", NoJunctionReadsIdentified: column("SpliceType") == "NO_JUNCTION_READS_IDENTIFIED",
            LargeAnchorSupport: column("LargeAnchorSupport") == "YES_LDAS", LeftBreakpoint: column("LeftBreakpoint"), RightBreakpoint: column("RightBreakpoint"), LeftGene: column("LeftGene"), RightGene: column("RightGene"),
            JunctionReadIds: Reads("JunctionReads"), SpanningFragmentIds: Reads("SpanningFrags"), LeftBreakDinuc: column("LeftBreakDinuc"), RightBreakDinuc: column("RightBreakDinuc"),
            LeftBreakEntropy: Number("LeftBreakEntropy"), RightBreakEntropy: Number("RightBreakEntropy"), Annotations: column("annots"));
        return new OncologyAnalyzer.FusionCall(genes[0], genes[1], junction, spanning, junction + spanning, OncologyAnalyzer.FusionReadingFrame.Unknown, 0, Number("FFPM") ?? double.NaN, false, candidate.LeftBreakpoint, candidate.RightBreakpoint,
            Number("est_J") ?? double.NaN, Number("est_S") ?? double.NaN, candidate);

        string[] Reads(string name) => column(name) is { } text and not "." ? text.Split(',') : [];
        double? Number(string name) => column(name) is { } text and not "NA" ? double.Parse(text, CultureInfo.InvariantCulture) : null;
    }

    /// <summary>The table that the library writes, as lines.</summary>
    public static IReadOnlyList<string> Write(IEnumerable<OncologyAnalyzer.FusionCall> calls, OncologyAnalyzer.StarFusionOutputOptions? options = null)
    {
        using var writer = new StringWriter(CultureInfo.InvariantCulture);
        OncologyAnalyzer.WriteStarFusionOutput(writer, calls, options);
        string text = writer.ToString();
        return text.EndsWith('\n') ? text[..^1].Split('\n') : throw new InvalidOperationException("The last line has no line break.");
    }


    /// <summary>The library's lines for every kind of expected line of the coding suite.</summary>
    public IEnumerable<(string Kind, IReadOnlyList<string> Expected, IReadOnlyList<string> Actual)> CompareTables()
    {
        IReadOnlyList<OncologyAnalyzer.FusionCall> calls = ReadCalls();
        Dictionary<string, string> contigs = this["CONTIG"].Select(c => c.Split('\t')).ToDictionary(c => c[0], c => c[1], StringComparer.Ordinal);
        yield return ("full", this["FULL"], Write(calls));
        yield return ("abridged", this["ABRIDGED"], Write(calls, new OncologyAnalyzer.StarFusionOutputOptions(Abridged: true)));

        OncologyAnalyzer.FusionGeneAnnotation annotation = BuildAnnotation();
        var options = new OncologyAnalyzer.StarFusionCodingEffectOptions(_parameters[1] == "1" ? OncologyAnalyzer.ReadPfamDomainTable(this["PFAM"]) : null);
        IReadOnlyList<OncologyAnalyzer.StarFusionCodingEffect> Predict(OncologyAnalyzer.FusionCall call) => OncologyAnalyzer.PredictStarFusionCodingEffects(call, annotation, (contig, start, end) => contigs[contig][((int)start - 1)..(int)end], options);
        string[] Effects(int row, bool all) => [.. Write([calls[row]], new OncologyAnalyzer.StarFusionOutputOptions(Abridged: true, CodingEffects: call => all ? Predict(call) : Predict(call).Take(1)))
            .Skip(1).Select(l => $"{row}\t" + string.Join('\t', l.Split('\t')[^EffectColumns..]))];

        // --show_all, without its random order
        string[] every = [.. Enumerable.Range(0, calls.Count).SelectMany(i => Effects(i, true))];
        yield return ("all effects", [.. this["ALL"].Order(StringComparer.Ordinal)], [.. every.Order(StringComparer.Ordinal)]);

        // The best one. Where several are equally good the original takes a random one of them.
        string[] best = [.. Enumerable.Range(0, calls.Count).SelectMany(i => Effects(i, false))];
        yield return ("best effect", [.. this["BEST"].Select((l, i) => Rank(l) == Rank(best[i]) && every.Contains(l) ? best[i] : l)], best);
        yield return ("header", this["EFFECTHEAD"], [Write([], new OncologyAnalyzer.StarFusionOutputOptions(true, calls.Any(c => !double.IsNaN(c.Ffpm)), _ => []))[0]]);

        static (string Type, int Length) Rank(string line) => line.Split('\t') is var x ? (x[5], x[8].Length) : default;
    }
}
