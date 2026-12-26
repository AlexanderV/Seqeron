using System.Globalization;
using System.IO.Compression;
using Seqeron.Genomics.IO;
using Seqeron.Genomics.Oncology;
using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

/// <summary>
/// Replays the output of TestData/Oncology/harness18.cpp (the whole program Arriba v2.5.1 on random files). Read are the command line, the genome and the lines of the input files; everything else is made by the
/// C# functions and compared: the state after reading, the counts of all stages, every event with its filter, and the lines of the two output files.
/// </summary>
internal static class ArribaPipelineOracle
{
    private static int I(string s) => int.Parse(s, CultureInfo.InvariantCulture);

    private static float F(string s) => s switch { "inf" => float.PositiveInfinity, "nan" or "-nan" => float.NaN, _ => float.Parse(s, CultureInfo.InvariantCulture) };

    private static string Join(params object[] values) => string.Join(' ', values.Select(v => v is bool b ? b ? "1" : "0" : Convert.ToString(v, CultureInfo.InvariantCulture)));

    /// <summary>Equal values that follow each other as value*number.</summary>
    private static string Runs<T>(IReadOnlyList<T> values)
    {
        var runs = new List<string>();
        for (int i = 0, j; i < values.Count; i = j)
        {
            for (j = i; j < values.Count && Equals(values[j], values[i]); j++)
            {
            }

            string value = values[i] is bool b ? b ? "1" : "0" : Convert.ToString(values[i], CultureInfo.InvariantCulture)!;
            runs.Add(j - i > 1 ? $"{value}*{j - i}" : value);
        }

        return string.Join(',', runs);
    }

    private static ulong Hash(string text, ulong hash = 14695981039346656037) => text.Aggregate(hash, (h, c) => unchecked((h ^ c) * 1099511628211)); // FNV-1a

    /// <summary>
    /// The cases of arriba_pipeline_oracle.txt.gz with the output files that arriba_output_oracle.txt.gz has for them; and the other cases of that file, for which it has no state between reading and writing.
    /// </summary>
    public static readonly Lazy<(List<ArribaFindFusionsOracle.CaseResult> Pipeline, List<ArribaFindFusionsOracle.CaseResult> Output)> StoredCases = new(() =>
    {
        const int FirstOutputCase = 2000000;
        int number = 0;
        ILookup<int, string> output = Resource("arriba_output_oracle.txt.gz").ToLookup(l => number = l.StartsWith("CASE ", StringComparison.Ordinal) ? I(l[5..]) : number);
        IEnumerable<string> pipeline = Resource("arriba_pipeline_oracle.txt.gz").SelectMany(l =>
        {
            number = l.StartsWith("CASE ", StringComparison.Ordinal) ? I(l[5..]) : number;
            return l == "ENDCASE" && output.Contains(number) ? output[number].Skip(1) : [l];
        });
        return (Replay(pipeline).ToList(), Replay(output.Where(c => c.Key >= FirstOutputCase).SelectMany(c => c)).ToList());
    });

    /// <summary>The inputs of both files that Arriba finishes, without the two that repeat their reads many times; for tests that compare the library with itself.</summary>
    public static readonly Lazy<IReadOnlyList<(string Name, Input Input)>> StoredInputs = new(() =>
    [
        .. new[] { "arriba_pipeline_oracle.txt.gz", "arriba_output_oracle.txt.gz" }.SelectMany(file => Blocks(Resource(file))).Select(block => (Name: block[0], Lines: ByKind(block)))
            .Where(c => c.Lines.Contains("GTF") && !c.Lines.Contains("REPEAT") && !c.Lines.Contains("ABORT") && !c.Lines["ERR"].Any(l => l.StartsWith("ERROR", StringComparison.Ordinal)))
            .Select(c => (c.Name, Input.Parse(c.Lines)))
    ]);

    private static IEnumerable<List<string>> Blocks(IEnumerable<string> lines)
    {
        var block = new List<string>();
        foreach (string line in lines)
        {
            block.Add(line);
            if (line == "ENDCASE")
            {
                yield return block;
                block = [];
            }
        }
    }

    /// <summary>The lines of a file of TestData/Oncology without comments.</summary>
    public static string[] Resource(string name)
    {
        using Stream raw = typeof(ArribaPipelineOracle).Assembly.GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Oncology." + name)!;
        using var reader = new StreamReader(new GZipStream(raw, CompressionMode.Decompress));
        return reader.ReadToEnd().Split('\n', StringSplitOptions.RemoveEmptyEntries).Where(l => l[0] != '#').ToArray();
    }

    /// <param name="lines">Output of the harness.</param>
    public static IEnumerable<ArribaFindFusionsOracle.CaseResult> Replay(IEnumerable<string> lines)
    {
        return Blocks(lines.Where(l => !l.StartsWith('#'))).Select(ReplayCase);
    }

    /// <summary>The input of a case.</summary>
    internal sealed class Input
    {
        public required (string Name, string Sequence)[] Assembly { get; init; }

        public required string Gtf { get; init; }

        public required string Alignments { get; init; }

        public required string ChimericAlignments { get; init; }

        public required ArribaOptions Options { get; init; }

        public IEnumerable<GffParser.GffRecord> AnnotationRecords => GffParser.Parse(Gtf, GffParser.GffFormat.GTF);

        public FusionGeneAnnotation Annotation => BuildFusionGeneAnnotation(AnnotationRecords, null, null, Options.GtfFeatures ?? GtfFeatureNames.Default);

        public (SequenceIO.SamHeader, IEnumerable<SequenceIO.SamRecord>) Records => SequenceIO.ReadSam(new StringReader(Alignments));

        public (SequenceIO.SamHeader, IEnumerable<SequenceIO.SamRecord>)? ChimericRecords => ChimericAlignments.Length == 0 ? null : SequenceIO.ReadSam(new StringReader(ChimericAlignments));

        public static Input Parse(ILookup<string, string> byKind)
        {
            string[] sam = byKind["SAM"].ToArray();
            if (byKind["REPEAT"].SingleOrDefault() is { } repeat)
            {
                string[] records = sam.Where(l => l[0] != '@').ToArray();
                sam = sam.Where(l => l[0] == '@').Concat(Enumerable.Range(0, I(repeat)).SelectMany(k => records.Select(l => l.Insert(l.IndexOf('\t', StringComparison.Ordinal), $"_{k}")))).ToArray();
            }

            return new Input
            {
                Assembly = byKind["CONTIG"].Select(l => l.Split(' ')).Select(t => (t[0], t[1])).ToArray(), Gtf = string.Join('\n', byKind["GTF"]), Alignments = string.Join('\n', sam),
                ChimericAlignments = string.Join('\n', byKind["CHIM"]), Options = ParseOptions(byKind)
            };
        }

        private static ArribaOptions ParseOptions(ILookup<string, string> byKind)
        {
            IEnumerable<string>? Lines(string kind) => byKind.Contains(kind) ? byKind[kind].ToArray() : null;
            var options = new ArribaOptions { Blacklist = Lines("BLACK"), KnownFusions = Lines("KNOWN"), StructuralVariants = Lines("SV"), Tags = Lines("TAG"), ProteinDomains = Lines("DOMAIN") };
            Dictionary<string, ArribaFilter> filters = Enum.GetValues<ArribaFilter>().ToDictionary(GetArribaFilterName, f => f, StringComparer.Ordinal);
            var arguments = new Queue<string>(byKind["ARG"]);
            while (arguments.TryDequeue(out string? name))
            {
                string value = name is "-u" or "-X" or "-I" ? "" : arguments.Dequeue();
                options = name switch
                {
                    "-u" => options with { ExternalDuplicateMarking = true },
                    "-X" => options with { PrintExtraInfoForDiscardedFusions = true },
                    "-I" => options with { FillSequenceGaps = true },
                    "-f" => options with { DisabledFilters = value.Split(',').Select(f => filters[f]).ToHashSet() },
                    "-s" => options with { Strandedness = value switch { "yes" => ArribaStrandedness.Yes, "no" => ArribaStrandedness.No, "reverse" => ArribaStrandedness.Reverse, _ => null } },
                    "-i" => options with { InterestingContigs = value },
                    "-v" => options with { ViralContigs = value },
                    "-E" => options with { EValueCutoff = F(value) },
                    "-S" => options with { MinSupport = I(value) },
                    "-m" => options with { MaxMismapperFraction = F(value) },
                    "-L" => options with { MaxHomologIdentity = F(value) },
                    "-H" => options with { HomopolymerLength = I(value) },
                    "-D" => options with { MaxGenomicBreakpointDistance = I(value) },
                    "-R" => options with { MinReadThroughDistance = I(value) },
                    "-A" => options with { MinAnchorLength = I(value) },
                    "-M" => options with { MinSplicedEvents = I(value) },
                    "-K" => options with { MaxKmerContent = F(value) },
                    "-V" => options with { MismatchPValueCutoff = F(value) },
                    "-F" => options with { FragmentLength = I(value) },
                    "-U" => options with { SubsamplingThreshold = I(value) },
                    "-Q" => options with { HighExpressionQuantile = F(value) },
                    "-e" => options with { ExonicFraction = F(value) },
                    "-T" => options with { TopViralContigs = I(value) },
                    "-C" => options with { ViralContigMinCoveredFraction = F(value) },
                    "-l" => options with { MaxItdLength = I(value) },
                    "-z" => options with { MinItdAlleleFraction = F(value) },
                    "-Z" => options with { MinItdSupport = I(value) },
                    "-G" => options with { GtfFeatures = GtfFeatureNames.Parse(value) },
                    _ => throw new InvalidDataException(name)
                };
            }

            return options;
        }
    }

    /// <summary>The lines of a case by their first word; <c>SAM</c> and <c>CHIM</c> lines contain tabs.</summary>
    internal static ILookup<string, string> ByKind(IEnumerable<string> lines) =>
        lines.ToLookup(l => l.Split(' ')[0], l => l.Contains(' ', StringComparison.Ordinal) ? l[(l.IndexOf(' ', StringComparison.Ordinal) + 1)..] : "");

    private static readonly (string Error, string Message)[] Errors =
    [
        ("could not find sequence of contig", "sequence of the contig"), ("no normal reads found", "No read is mapped to an interesting contig"),
        ("no split reads or discordant mates found", "no split reads and no discordant mates"), ("failed to parse GFF3 file", "No protein domain belongs to a gene")
    ];

    private static ArribaFindFusionsOracle.CaseResult ReplayCase(List<string> lines)
    {
        var result = new ArribaFindFusionsOracle.CaseResult { Id = lines[0].Split(' ')[1] };
        ILookup<string, string> byKind = ByKind(lines);
        Input input = Input.Parse(byKind);
        result.Effects.UnionWith(EffectsOf(byKind, input));
        string[] errors = byKind["ERR"].Where(l => l.StartsWith("ERROR", StringComparison.Ordinal)).ToArray();
        if (byKind["ABORT"].SingleOrDefault() is { } exception)
        {
            string outcome;
            try
            {
                ArribaRun written = RunArriba(input.Assembly, input.Annotation, input.Records, input.ChimericRecords, input.Options);
                outcome = OutputLines(written, false).Length + OutputLines(written, true).Length + " lines"; // the original can stop in either file
            }
            catch (ArgumentException e)
            {
                outcome = e.Message.Contains("end before its CIGAR string", StringComparison.Ordinal) ? "basic_string::substr" : e.Message;
            }

            result.Compare("ABORT", exception.Split(' ', StringSplitOptions.RemoveEmptyEntries)[1].TrimEnd(':'), outcome);
            return result;
        }

        ArribaRun run;
        string[] rows, discarded;
        try
        {
            run = RunArriba(input.Assembly, input.AnnotationRecords, input.Records, input.ChimericRecords, input.Options);
            rows = byKind.Contains("ROW") || errors.Length > 0 ? OutputLines(run, false) : [];
            discarded = byKind.Contains("DROW") ? OutputLines(run, true) : [];
        }
        catch (ArgumentException e) when (errors.Length > 0)
        {
            (string Error, string Message) expected = Errors.Single(x => errors[0].Contains(x.Error, StringComparison.Ordinal));
            result.Compare("ERROR", expected.Message, e.Message.Contains(expected.Message, StringComparison.Ordinal) ? expected.Message : e.Message);
            return result;
        }

        result.Compare("ERROR", string.Join(' ', errors), "");
        CompareReading(result, byKind, input);
        CompareRun(result, byKind, run);
        CompareOutput(result, "ROW", byKind["ROW"], rows);
        CompareOutput(result, "DROW", byKind["DROW"], discarded);
        return result;
    }

    private static string[] OutputLines(ArribaRun run, bool discarded)
    {
        using var file = new StringWriter();
        WriteArribaOutput(file, run, discarded);
        return file.ToString().Split('\n')[..^1];
    }

    // The text of the lines; the difference names the columns.
    private static void CompareOutput(ArribaFindFusionsOracle.CaseResult result, string kind, IEnumerable<string> expected, string[] actual)
    {
        string[] e = expected.ToArray(), columns = ArribaOutputHeader.Split('\t');
        result.Compare(kind, Join("lines", e.Length), Join("lines", actual.Length));
        for (int i = 0; i < Math.Min(e.Length, actual.Length); i++)
        {
            string[] x = e[i].Split('\t'), y = actual[i].Split('\t');
            string different = x.Length == columns.Length && y.Length == columns.Length ? string.Concat(columns.Where((_, k) => x[k] != y[k]).Select(c => " " + c)) : "";
            result.Compare(kind + different, e[i], actual[i]);
        }
    }

    // ---------------------------------------------------------------- the state after reading

    private static void CompareReading(ArribaFindFusionsOracle.CaseResult result, ILookup<string, string> byKind, Input input)
    {
        Dictionary<int, string> assembly = input.Assembly.Select((c, i) => (c.Sequence, i)).ToDictionary(c => c.i, c => c.Sequence);
        bool[] interesting = input.Assembly.Select(c => input.Options.DisabledFilters.Contains(ArribaFilter.UninterestingContigs) || IsArribaContigMatch(c.Name, input.Options.InterestingContigs)).ToArray();
        ArribaGeneAnnotation annotation = BuildArribaGeneAnnotation(input.Annotation, input.Assembly.Select(c => c.Name).ToArray(), assembly.Where(c => interesting[c.Key]).ToDictionary());
        ArribaChimericReads reads = ReadArribaChimericAlignments(annotation, assembly, input.Records, input.ChimericRecords, input.Options);

        int Warned(string text) => byKind["ERR"].Where(l => l.Contains(text, StringComparison.Ordinal)).Sum(l => I(l.Split(' ')[1]));
        result.Compare("WARNINGS", Join(Warned("SAM records were malformed"), Warned("secondary alignments lack")), Join(reads.MalformedCount, reads.MissingHitIndexCount));
        result.Compare("MAPPED", byKind["MAPPED"].Single(), Join(reads.MappedReads));
        string[] names = byKind["NAMES"].SelectMany(l => l.Split(' ')).ToArray();
        HashSet<string> inHeader = byKind["SAM"].Concat(byKind["CHIM"]).Where(l => l.StartsWith("@SQ", StringComparison.Ordinal)).Select(l => l.Split('\t')[1][3..]).ToHashSet();
        if (names.Length == 0) // arriba_output_oracle.txt.gz has only the numbers
        {
            result.Compare("VIRAL", byKind["VIRAL"].Single(), string.Join(' ', reads.MappedViralReads));
            return;
        }

        result.Compare("NAMES", string.Join(' ', names.Select(n => inHeader.Contains(n) ? n : "?")), string.Join(' ', reads.ContigNames.Select(n => inHeader.Contains(n) ? n : "?"))); // no read has the others
        result.Compare("VIRAL", byKind["VIRAL"].Single(), string.Join(' ', reads.MappedViralReads));
        Lines(result, "COV", byKind["COV"], Enumerable.Range(0, reads.Contigs.Count).Where(c => reads.Coverage.Coverage[c].Length > 0).Select(c =>
            Join(c, Runs(reads.Coverage.Coverage[c]), Runs(reads.Coverage.FragmentStarts[c]), Runs(reads.Coverage.FragmentEnds[c]))));
        string[] fragments = reads.Fragments.Select(f => Join(f.Name, f.IsSingleEnd, f.IsDuplicate, string.Join(' ', f.Alignments.Select(a => Join(
            a.Contig, a.Start, a.End, a.ForwardStrand, a.IsFirstInPair, string.Concat(a.Cigar.Select(e => $"{e.Length}{"MIDNSHP=X"[(int)e.Operation]}")), $"{a.Sequence.Length}:{(uint)Hash(a.Sequence):x}"))))).ToArray();
        if (byKind["FRAGS"].SingleOrDefault() is { } summary)
        {
            result.Compare("FRAGS", summary, $"{fragments.Length} {fragments.Aggregate(Hash(""), (h, l) => Hash($"FRAG {l}\n", h)):x}");
        }
        else
        {
            Lines(result, "FRAG", byKind["FRAG"], fragments);
        }
    }

    private static void Lines(ArribaFindFusionsOracle.CaseResult result, string kind, IEnumerable<string> expected, IEnumerable<string> actual)
    {
        string[] e = expected.ToArray(), a = actual.ToArray();
        result.Compare(kind, Join("lines", e.Length), Join("lines", a.Length));
        for (int i = 0; i < Math.Min(e.Length, a.Length); i++)
        {
            result.Compare(kind, e[i], a[i]);
        }
    }

    // ---------------------------------------------------------------- the end of the run

    private static void CompareRun(ArribaFindFusionsOracle.CaseResult result, ILookup<string, string> byKind, ArribaRun run)
    {
        Lines(result, "STAGE", byKind["STAGE"], run.Stages.Select(s => Join(s.Name, s.Count)));
        if (byKind["STRANDED"].SingleOrDefault() is { } strandedness)
        {
            result.Compare("STRANDED", strandedness, run.Strandedness.ToString().ToLowerInvariant());
        }

        result.Compare("LENGTH", byKind["LENGTH"].Single(), run.FragmentLength is { } l
            ? string.Create(CultureInfo.InvariantCulture, $"{l.MateGapMean:G6} {l.MateGapStandardDeviation:G6} {l.ReadLengthMean:G6}") : "-");
        if (!byKind.Contains("PAR"))
        {
            return;
        }

        Lines(result, "PAR", byKind["PAR"], [Join("max_mate_gap", run.MaxMateGap), Join("max_itd_length", run.Options.MaxItdLength)]);
        result.Compare("NAMES", string.Join(' ', run.Reads.Contigs), string.Join(' ', run.Annotation.Contigs)); // also those that only the header of the SAM file has
        Lines(result, "DUMMY", byKind["DUMMY"], run.Annotation.Genes.Where(g => g.IsDummy).Select(g => Join(g.Id, g.Contig, g.Start, g.End)));
        IReadOnlyList<ArribaFragment> fragments = run.Reads.Fragments;
        result.Compare("READS", byKind["READS"].Single(), Runs(fragments.Select(f => $"{(int)f.Filter}{(f.IsMultimapper ? "m" : "")}").ToArray()));
        Dictionary<ArribaFragment, int> index = fragments.Select((f, i) => (f, i)).ToDictionary(x => x.f, x => x.i);
        Lines(result, "FUS", byKind["FUS"].Select(e =>
        {
            string[] t = e.Split(' ');
            t[19] = Join(F(t[19]));
            return string.Join(' ', t);
        }), run.Events.Select(f => Join(
            f.Gene1.Id, f.Gene2.Id, f.Contig1, f.Contig2, f.Breakpoint1, f.Breakpoint2, f.Direction1 == BreakpointDirection.Upstream, f.Direction2 == BreakpointDirection.Upstream, f.SplitReads1, f.SplitReads2,
            f.DiscordantMates, f.Spliced1, f.Spliced2, f.Exonic1, f.Exonic2, f.AnchorStart1, f.AnchorStart2, (int)f.Filter, (int)f.Confidence, f.EValue, f.ClosestGenomicBreakpoint1, f.ClosestGenomicBreakpoint2,
            f.TranscriptStartsInGene1, f.TranscriptStartAmbiguous, f.PredictedStrand1Forward, f.PredictedStrand2Forward, f.PredictedStrandsAmbiguous)));
        string List(IEnumerable<ArribaFragment> list) => string.Concat(list.Select(f => $"{index[f]} "));
        Lines(result, "LIST", byKind["LIST"], run.Events.Select(f => $"{List(f.SplitReadList1)}/ {List(f.SplitReadList2)}/ {List(f.DiscordantMateList)}".TrimEnd()));
        result.Compare("RESULT", byKind["FUS"].Count(l => l.Split(' ')[17] == "0").ToString(CultureInfo.InvariantCulture), Join(run.Remaining.Count));
        result.Compare("RESULT", Join(run.Events.Count), Join(run.Remaining.Count + run.Discarded.Count));
    }

    // ---------------------------------------------------------------- what the case contains

    private static IEnumerable<string> EffectsOf(ILookup<string, string> byKind, Input input)
    {
        foreach (string error in byKind["ERR"].Where(l => l.StartsWith("ERROR", StringComparison.Ordinal)))
        {
            yield return "error: " + Errors.Single(x => error.Contains(x.Error, StringComparison.Ordinal)).Error;
        }

        foreach (string warning in byKind["ERR"].Where(l => l.StartsWith("WARNING", StringComparison.Ordinal)))
        {
            yield return "warning: " + string.Concat(warning.Split(' ').Skip(1).SkipWhile(w => char.IsAsciiDigit(w[0])).Take(3).Select(w => w + " ")).TrimEnd();
        }

        foreach (ArribaFilter filter in input.Options.DisabledFilters)
        {
            yield return "disabled " + GetArribaFilterName(filter);
        }

        foreach (string argument in byKind["ARG"].Where(a => a.Length == 2 && a[0] == '-' && char.IsAsciiLetter(a[1])))
        {
            yield return "option " + argument;
        }

        foreach (string kind in new[] { "CHIM", "BLACK", "KNOWN", "SV", "REPEAT", "TAG", "DOMAIN" }.Where(byKind.Contains))
        {
            yield return "input " + kind;
        }

        foreach (string line in byKind["FRAG"])
        {
            string[] t = line.Split(' ');
            yield return t[1] == "1" ? "single-end" : "paired-end";
            yield return t.Length == 3 + 3 * 7 ? "split read" : "discordant mates";
            if (t[0].EndsWith("ITD", StringComparison.Ordinal))
            {
                yield return "tandem duplication";
            }
        }

        foreach (string line in byKind["STRANDED"])
        {
            yield return "strandedness " + line;
        }

        if (byKind["LENGTH"].Any(l => l != "-"))
        {
            yield return "fragment length";
        }

        foreach (string line in byKind["FUS"])
        {
            string[] t = line.Split(' ');
            yield return "event filter " + GetArribaFilterName((ArribaFilter)I(t[17]));
            yield return "confidence " + t[18];
        }

        foreach (string run in byKind["READS"].SelectMany(l => l.Split(',', StringSplitOptions.RemoveEmptyEntries)))
        {
            yield return "read filter " + GetArribaFilterName((ArribaFilter)I(run.Split('*')[0].TrimEnd('m')));
            if (run.Contains('m', StringComparison.Ordinal))
            {
                yield return "multimapper";
            }
        }
    }
}
