using System.Collections.Concurrent;
using System.Globalization;
using System.Text.Json;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// The reader and comparer of the <c>blastp</c> oracle corpora of B09 (<c>scripts/alignment/generate_blastp_*_oracle.py</c>: one TSV of HSP rows and one of cases per corpus, embedded resources
/// <c>TestData/Alignment/&lt;name&gt;.tsv.gz</c> and <c>&lt;name&gt;_cases.tsv.gz</c>). A case is one run of the program: queries, subjects (<c>-db</c> of a <c>makeblastdb</c> database or <c>-subject</c> FASTA) and the options as
/// <c>key=value;key=value</c>; its answer is the HSP rows and the iteration identifiers at the printed precision.
/// </summary>
internal sealed class BlastpOracleHarness
{
    public sealed record Case(int Id, string Group, string Options, bool SubjectMode, string Status, string Determinism, (string Defline, string Sequence)[] Queries,
        (string Defline, string Sequence)[] Subjects, string[][] Iterations);

    public List<Case> Cases { get; }

    public Dictionary<int, List<string>> Rows { get; }

    public int RowCount { get; }

    // the corpus of the shared identifiers (generate_blastp_duplicate_oracle.py) also holds Hit_len (a 16th column) and Iteration_message (the fourth field of an iteration)
    private readonly bool _extended;

    private BlastpOracleHarness(List<Case> cases, Dictionary<int, List<string>> rows, int rowCount, bool extended)
    {
        Cases = cases;
        Rows = rows;
        RowCount = rowCount;
        _extended = extended;
    }

    private static string G6(double d) => d.ToString("G6", CultureInfo.InvariantCulture).Replace("E", "e", StringComparison.Ordinal);

    private static List<string[]> ReadTable(string resource)
    {
        using var stream = TestDataResource.Open(resource) ?? throw new InvalidOperationException(resource);
        using var reader = new StreamReader(stream);
        reader.ReadLine();
        var rows = new List<string[]>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length > 0)
                rows.Add(line.Split('\t'));
        }

        return rows;
    }

    private static (string, string)[] Pairs(string json) => JsonSerializer.Deserialize<string[][]>(json)!.Select(x => (x[0], x[1])).ToArray();

    // the identifier oracle writes a TAB, line break or backslash of an identifier, definition or accession with a backslash escape (generate_blastp_identifier_oracle.py)
    private static string Unescape(string x, bool escaped)
    {
        if (!escaped || !x.Contains('\\', StringComparison.Ordinal))
            return x;
        var sb = new System.Text.StringBuilder(x.Length);
        bool escape = false;
        foreach (char c in x)
        {
            if (escape)
            {
                sb.Append(c switch { 't' => '\t', 'n' => '\n', 'r' => '\r', _ => c });
                escape = false;
            }
            else if (c == '\\')
            {
                escape = true;
            }
            else
            {
                sb.Append(c);
            }
        }

        if (escape)
            sb.Append('\\');
        return sb.ToString();
    }

    private static string Expected(string[] r, bool escaped, bool extended) =>
        string.Join("\t", r[1], Unescape(r[2], escaped), Unescape(r[3], escaped), Unescape(r[4], escaped), r[5], r[6], r[7], r[8], r[9], G6(double.Parse(r[10], CultureInfo.InvariantCulture)), G6(double.Parse(r[11], CultureInfo.InvariantCulture)), r[12], r[13], r[14])
        + (extended ? "\t" + r[15] : string.Empty);

    /// <summary>Loads the corpus of the embedded resources <c>{resource}.tsv</c> and <c>{resource}_cases.tsv</c>.</summary>
    public static BlastpOracleHarness Load(string resource)
    {
        var cases = ReadTable($"{resource}_cases.tsv")
            .Select(c => new Case(int.Parse(c[0], CultureInfo.InvariantCulture), c[1], c[3], c[4] == "subject", c[5], c[7], Pairs(c[15]), Pairs(c[16]), JsonSerializer.Deserialize<string[][]>(c[17])!))
            .ToList();
        bool extended = resource.Contains("duplicate", StringComparison.Ordinal);
        bool escaped = extended || resource.Contains("identifier", StringComparison.Ordinal);
        var hsps = ReadTable($"{resource}.tsv");
        var rows = hsps.GroupBy(r => int.Parse(r[0], CultureInfo.InvariantCulture)).ToDictionary(g => g.Key, g => g.Select(r => Expected(r, escaped, extended)).ToList());
        return new BlastpOracleHarness(cases, rows, hsps.Count, extended);
    }

    /// <summary>The command line of a case: <c>key=value;key=value</c> with the long option names of the program (a flag has the value 1).</summary>
    public static BlastpArguments ParseArguments(string text)
    {
        var o = text.Split(';', StringSplitOptions.RemoveEmptyEntries).Select(x => x.Split('=', 2)).ToDictionary(x => x[0], x => x[1]);
        double? D(string k) => o.TryGetValue(k, out var v) ? double.Parse(v, CultureInfo.InvariantCulture) : null;
        int? I(string k) => o.TryGetValue(k, out var v) ? int.Parse(v, CultureInfo.InvariantCulture) : null;
        BlastProteinSearch.SegOptions? seg = null;
        if (o.TryGetValue("seg", out var sg) && sg != "no")
        {
            var f = sg.Split(' ');
            seg = sg == "yes" ? new BlastProteinSearch.SegOptions()
                : new BlastProteinSearch.SegOptions(int.Parse(f[0], CultureInfo.InvariantCulture), double.Parse(f[1], CultureInfo.InvariantCulture), double.Parse(f[2], CultureInfo.InvariantCulture));
        }

        return new BlastpArguments
        {
            Task = o.GetValueOrDefault("task"),
            Matrix = o.GetValueOrDefault("matrix"),
            GapOpen = I("gapopen"),
            GapExtend = I("gapextend"),
            CompBasedStatsText = o.GetValueOrDefault("comp_based_stats"),
            EValue = D("evalue"),
            WordSize = I("word_size"),
            Threshold = I("threshold"),
            WindowSize = I("window_size"),
            XDropUngap = D("xdrop_ungap"),
            XDropGap = D("xdrop_gap"),
            XDropGapFinal = D("xdrop_gap_final"),
            Ungapped = o.ContainsKey("ungapped"),
            DbSize = (long)(D("dbsize") ?? 0),
            SearchSpace = (long)(D("searchsp") ?? 0),
            Seg = seg,
            SoftMasking = o.GetValueOrDefault("soft_masking") == "true",
            LowercaseMasking = o.ContainsKey("lcase_masking"),
            MaxTargetSeqs = I("max_target_seqs"),
            MaxHsps = I("max_hsps"),
            QueryCoverageHspPercent = D("qcov_hsp_perc"),
            CullingLimit = I("culling_limit"),
            BestHitOverhang = D("best_hit_overhang"),
            BestHitScoreEdge = D("best_hit_score_edge"),
            SubjectBestHit = o.ContainsKey("subject_besthit"),
            UseSwTback = o.ContainsKey("use_sw_tback"),
            QueryLoc = o.GetValueOrDefault("query_loc"),
            ParseDeflines = o.ContainsKey("parse_deflines"),
        };
    }

    /// <summary>What a comparison found: equal, the engine declines (and why), or a difference.</summary>
    public enum Kind
    {
        Equal,
        DeclinedIdentifier,
        DeclinedUndefined,
        DeclinedLastQuery,
        Different,
    }

    public sealed record Outcome(Kind Kind, string Message = "");

    private static Kind? DeclinedKind(Exception e) =>
        e is not NotSupportedException ? null
        : e.Message.Contains("not modelled", StringComparison.Ordinal) ? Kind.DeclinedIdentifier
        : e.Message.Contains("undefined behaviour", StringComparison.Ordinal) ? Kind.DeclinedUndefined
        : null;

    /// <summary>
    /// Compares one case with the engine. A refused case must be refused by the engine. An answered case is compared on every query the engine defines: a query
    /// whose result the program does not define (the last query of a run with unified p-values) is not compared and reported as <see cref="Kind.DeclinedLastQuery"/> when the rest is equal.
    /// </summary>
    public Outcome Compare(Case c)
    {
        var arguments = ParseArguments(c.Options);
        if (c.Status == "refused")
        {
            try
            {
                BlastpRun.RunDefined(c.Queries, c.Subjects, c.SubjectMode, arguments);
                return new Outcome(Kind.Different, $"case {c.Id} ({c.Options}): the program refuses, the engine answers");
            }
            catch (Exception e) when (e is ArgumentException or NotSupportedException)
            {
                return new Outcome(Kind.Equal);
            }
        }

        List<BlastpIteration> result;
        try
        {
            result = BlastpRun.RunDefined(c.Queries, c.Subjects, c.SubjectMode, arguments);
        }
        catch (Exception e) when (DeclinedKind(e) is not null)
        {
            return new Outcome(DeclinedKind(e)!.Value);
        }

        var actual = new List<string>();
        int defined = result.Count(i => !i.Undefined);
        for (int q = 0; q < result.Count; q++)
        {
            if (result[q].Undefined)
                continue;
            foreach (var row in result[q].Rows)
            {
                var h = row.Hsp;
                actual.Add(string.Join("\t", q, row.HitId, row.HitDef, row.HitAccession, h.QueryStart, h.QueryEnd, h.SubjectStart, h.SubjectEnd, h.Score, G6(h.BitScore), G6(h.EValue), h.Identities, h.Positives, h.Columns) + (_extended ? "\t" + row.HitLength : string.Empty));
            }
        }

        Rows.TryGetValue(c.Id, out var expectedAll);
        var undefinedQueries = result.Select((r, i) => (r, i)).Where(x => x.r.Undefined).Select(x => x.i).ToHashSet();
        var expected = (expectedAll ?? []).Where(r => !undefinedQueries.Contains(int.Parse(r.Split('\t', 2)[0], CultureInfo.InvariantCulture))).ToList();
        var iterationsActual = result.Where(r => !r.Undefined).Select(r => $"{r.QueryId}\t{r.QueryDef}\t{r.QueryLength}" + (_extended ? "\t" + (r.Message ?? string.Empty) : string.Empty));
        var iterationsExpected = c.Iterations.Where((_, i) => !undefinedQueries.Contains(i)).Select(x => string.Join("\t", x));
        bool equal = actual.SequenceEqual(expected) && iterationsActual.SequenceEqual(iterationsExpected) && result.Count == c.Iterations.Length;
        if (!equal)
            return new Outcome(Kind.Different, $"case {c.Id} group {c.Group} ({c.Options})");
        return new Outcome(defined == result.Count ? Kind.Equal : Kind.DeclinedLastQuery);
    }

    /// <summary>Compares the cases in parallel; returns the differences and the number of each kind of decline.</summary>
    public (List<string> Failures, Dictionary<Kind, int> Counts) CompareAll(IEnumerable<Case> cases)
    {
        var failures = new ConcurrentBag<string>();
        var counts = new ConcurrentDictionary<Kind, int>();
        Parallel.ForEach(cases.Where(c => c.Status is "ok" or "refused"), new ParallelOptions { MaxDegreeOfParallelism = Math.Min(Environment.ProcessorCount, 8) }, c =>
        {
            var outcome = Compare(c);
            counts.AddOrUpdate(outcome.Kind, 1, (_, n) => n + 1);
            if (outcome.Kind == Kind.Different)
                failures.Add(outcome.Message);
        });
        return ([.. failures.OrderBy(x => x, StringComparer.Ordinal)], counts.ToDictionary(x => x.Key, x => x.Value));
    }

    /// <summary>Every <paramref name="stride"/>-th case of a group and every case that is not an ordinary answer.</summary>
    public IEnumerable<Case> Sample(string group, int stride) =>
        Cases.Where(c => c.Group == group).Select((c, i) => (c, i)).Where(x => x.i % stride == 0 || x.c.Status != "ok").Select(x => x.c);
}
