using System.Collections.Concurrent;
using System.Globalization;
using System.Text.Json;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// B09 WP114h (F499 ff., R15-14g): the remaining options of <c>blastp</c> that no earlier oracle varied, proven against NCBI BLAST+ 2.12.0
/// (<c>blastp -outfmt 5 -num_threads 1</c>, <c>-db</c> of a <c>makeblastdb</c> database of the generated subjects or <c>-subject</c> FASTA, every case run twice and byte-compared by
/// <c>scripts/alignment/generate_blastp_more_oracle.py</c>, 0 nondeterministic cases): <c>-task blastp-short / blastp-fast</c>, <c>-qcov_hsp_perc</c>, <c>-culling_limit</c>,
/// <c>-best_hit_overhang / -best_hit_score_edge</c>, <c>-subject_besthit</c>, <c>-use_sw_tback</c>, <c>-query_loc</c>, <c>-subject</c> FASTA mode, several queries per run,
/// <c>-parse_deflines</c>, many subjects, mixed option sets and the options the program refuses. The corpus holds 14 groups x 320 cases; the fast tier compares every <see cref="Stride"/>-th case of a
/// group and every refused case, the explicit test <see cref="EveryCase_IsEqualToBlastp"/> compares all of them.
/// </summary>
[TestFixture]
[Category("Alignment")]
[Category("ALIGN-MULTI-001")]
public class AlignmentSignificance_BlastpMoreOptions_Tests
{
    private const int Stride = 8;

    private const string Resource = "Seqeron.Genomics.Tests.TestData.Alignment.blastp_more_oracle";

    private sealed record Case(int Id, string Group, string Options, bool SubjectMode, string Status, bool Deterministic, (string Defline, string Sequence)[] Queries,
        (string Defline, string Sequence)[] Subjects, string[][] Iterations);

    private sealed record Corpus(List<Case> Cases, Dictionary<int, List<string>> Rows, int RowCount);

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

    private static string Expected(string[] r) =>
        string.Join("\t", r[1], r[2], r[3], r[4], r[5], r[6], r[7], r[8], r[9], G6(double.Parse(r[10], CultureInfo.InvariantCulture)), G6(double.Parse(r[11], CultureInfo.InvariantCulture)), r[12], r[13], r[14]);

    private static Corpus Load()
    {
        var cases = ReadTable($"{Resource}_cases.tsv")
            .Select(c => new Case(int.Parse(c[0], CultureInfo.InvariantCulture), c[1], c[3], c[4] == "subject", c[5], c[7] == "1", Pairs(c[15]), Pairs(c[16]), JsonSerializer.Deserialize<string[][]>(c[17])!))
            .ToList();
        var hsps = ReadTable($"{Resource}.tsv");
        var rows = hsps.GroupBy(r => int.Parse(r[0], CultureInfo.InvariantCulture)).ToDictionary(g => g.Key, g => g.Select(Expected).ToList());
        return new Corpus(cases, rows, hsps.Count);
    }

    private static readonly Lazy<Corpus> Data = new(Load);

    /// <summary>The command line of a case: <c>key=value;key=value</c> with the long option names of the program (a flag has the value 1).</summary>
    private static BlastpArguments ParseArguments(string text)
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
            CompBasedStats = I("comp_based_stats"),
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

    /// <summary>
    /// The engine declines (NotSupportedException) what the program answers but the engine does not reproduce: identifier types it does not model (patent, TPA, GIIM, bbs / bbm and bare accessions of
    /// the toolkit's table: owner decision of B09 WP114h) and the cases in which blastp reads freed memory (valgrind-proven undefined behaviour, F501).
    /// </summary>
    private static string? DeclinedKind(Exception e) =>
        e is not NotSupportedException ? null
        : e.Message.Contains("not modelled", StringComparison.Ordinal) ? "declined-identifier"
        : e.Message.Contains("undefined behaviour", StringComparison.Ordinal) ? "declined-undefined"
        : null;

    /// <summary>Compares one case: null when equal, "declined" when the engine declines an identifier type it does not model, else a description of the difference.</summary>
    private static string? Compare(Corpus corpus, Case c)
    {
        var arguments = ParseArguments(c.Options);
        if (c.Status == "refused")
        {
            // the program refuses the command line: so must the engine, never an answer
            try
            {
                BlastpRun.Run(c.Queries, c.Subjects, c.SubjectMode, arguments);
                return $"case {c.Id} ({c.Options}): the program refuses, the engine answers";
            }
            catch (Exception e) when (e is ArgumentException or NotSupportedException)
            {
                return null;
            }
        }

        List<BlastpIteration> result;
        try
        {
            result = BlastpRun.Run(c.Queries, c.Subjects, c.SubjectMode, arguments);
        }
        catch (Exception e) when (DeclinedKind(e) is not null)
        {
            return DeclinedKind(e);
        }

        var actual = new List<string>();
        for (int q = 0; q < result.Count; q++)
        {
            foreach (var row in result[q].Rows)
            {
                var h = row.Hsp;
                actual.Add(string.Join("\t", q, row.HitId, row.HitDef, row.HitAccession, h.QueryStart, h.QueryEnd, h.SubjectStart, h.SubjectEnd, h.Score, G6(h.BitScore), G6(h.EValue), h.Identities, h.Positives, h.Columns));
            }
        }

        corpus.Rows.TryGetValue(c.Id, out var expected);
        var iterationsActual = result.Select(r => $"{r.QueryId}\t{r.QueryDef}\t{r.QueryLength}");
        var iterationsExpected = c.Iterations.Select(x => string.Join("\t", x));
        bool equal = actual.SequenceEqual(expected ?? []) && iterationsActual.SequenceEqual(iterationsExpected);
        return equal ? null : $"case {c.Id} group {c.Group} ({c.Options})";
    }

    private static (List<string> Failures, int Identifier, int Undefined) CompareAll(Corpus corpus, IEnumerable<Case> cases)
    {
        var failures = new ConcurrentBag<string>();
        int identifier = 0, undefined = 0;
        Parallel.ForEach(cases.Where(c => c.Status is "ok" or "refused"), new ParallelOptions { MaxDegreeOfParallelism = Math.Min(Environment.ProcessorCount, 8) }, c =>
        {
            string? f = Compare(corpus, c);
            if (f == "declined-identifier")
                Interlocked.Increment(ref identifier);
            else if (f == "declined-undefined")
                Interlocked.Increment(ref undefined);
            else if (f is not null)
                failures.Add(f);
        });
        return ([.. failures.OrderBy(x => x, StringComparer.Ordinal)], identifier, undefined);
    }

    private static IEnumerable<Case> Sample(Corpus corpus, string group) =>
        corpus.Cases.Where(c => c.Group == group).Select((c, i) => (c, i)).Where(x => x.i % Stride == 0 || x.c.Status != "ok").Select(x => x.c);

    [Test]
    public void Corpus_Has14Groups_320CasesEach_AndNoNondeterministicCase()
    {
        var corpus = Data.Value;
        Assert.That(corpus.Cases, Has.Count.EqualTo(CorpusCases));
        Assert.That(corpus.RowCount, Is.EqualTo(CorpusRows));
        var groups = corpus.Cases.GroupBy(c => c.Group).ToDictionary(g => g.Key, g => g.Count());
        Assert.That(groups.Keys, Is.EquivalentTo(Groups));
        Assert.That(groups.Values, Is.All.EqualTo(320));
        Assert.That(corpus.Cases.All(c => c.Deterministic), Is.True, "every case ran twice with the same bytes");
        Assert.That(corpus.Cases.Count(c => c.Status == "refused"), Is.EqualTo(CorpusRefused), "command lines the program itself refuses");
        Assert.That(corpus.Cases.Count(c => c.Status == "dbrefused"), Is.EqualTo(CorpusDbRefused), "databases makeblastdb refuses (not blastp cases)");
        Assert.That(corpus.Cases.Count(c => c.SubjectMode), Is.GreaterThan(800), "-subject FASTA mode is widely covered");
        Assert.That(corpus.Cases.Count(c => c.Queries.Length > 1), Is.GreaterThan(300), "several queries per run");
    }

    private const int CorpusCases = 4480;
    private const int CorpusRows = 27563;
    private const int CorpusRefused = 219;
    private const int CorpusDbRefused = 0;
    private const int CorpusDeclinedIdentifier = 9;
    private const int CorpusDeclinedUndefined = 42;

    private static readonly string[] Groups =
    [
        "task_short", "task_fast", "qcov_hsp_perc", "culling_limit", "best_hit", "subject_besthit", "use_sw_tback", "query_loc", "subject_fasta", "multi_query", "parse_deflines", "many_subjects", "combos", "refusals",
    ];

    [TestCaseSource(nameof(Groups))]
    public void Group_StridedCases_AreEqualToBlastp(string group)
    {
        var (failures, _, _) = CompareAll(Data.Value, Sample(Data.Value, group));
        Assert.That(failures, Is.Empty, $"{group}: every {Stride}th case of the group, every refused case, all HSP rows and iteration identifiers at the printed precision");
    }

    [Test]
    [Explicit("All 4 480 cases (about 10 minutes): dotnet test --filter FullyQualifiedName~EveryCase_IsEqualToBlastp")]
    public void EveryCase_IsEqualToBlastp()
    {
        var (failures, identifier, undefined) = CompareAll(Data.Value, Data.Value.Cases);
        Assert.That(failures, Is.Empty);
        Assert.That((identifier, undefined), Is.EqualTo((CorpusDeclinedIdentifier, CorpusDeclinedUndefined)));
    }

    [Test]
    public void RefusedCases_AreRefusedByTheEngine()
    {
        var refused = Data.Value.Cases.Where(c => c.Status == "refused").ToList();
        Assert.That(refused, Has.Count.EqualTo(CorpusRefused));
        Assert.That(CompareAll(Data.Value, refused).Failures, Is.Empty);
    }

    [Test]
    public void IdentifierTypesTheEngineDoesNotModel_AreDeclinedNotGuessed()
    {
        // the program answers these (patent, TPA, bbs and bare accessions of the accession table); the engine declines instead of printing a guessed identifier
        var (failures, identifier, undefined) = CompareAll(Data.Value, Data.Value.Cases.Where(c => c.Group == "refusals"));
        Assert.That(failures, Is.Empty);
        Assert.That((identifier, undefined), Is.EqualTo((CorpusDeclinedIdentifier, 0)));
        Assert.Throws<NotSupportedException>(() => BlastDefline.Parse("pat|US|123|4 x"));
        Assert.Throws<NotSupportedException>(() => BlastDefline.Parse("XP_123456 x"));
    }

    // ---------------------------------------------------------------- the pieces

    private const string Query = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWERVMGDGERQFSTLKSTVEAIWAGIKATEAAV";

    [Test]
    public void Arguments_TaskPresets_AreThePrograms()
    {
        var shortTask = new BlastpArguments { Task = "blastp-short" }.ToOptions();
        Assert.That((shortTask.Matrix, shortTask.GapOpen, shortTask.GapExtend, shortTask.WordSize), Is.EqualTo(("PAM30", 9, 1, 2)));
        var fast = new BlastpArguments { Task = "blastp-fast" }.ToOptions();
        Assert.That((fast.Matrix, fast.WordSize, fast.Threshold), Is.EqualTo(("BLOSUM62", 6, 21)));
        var plain = new BlastpArguments().ToOptions();
        Assert.That((plain.Matrix, plain.GapOpen, plain.GapExtend, plain.WordSize, plain.MaxTargetSeqs), Is.EqualTo(("BLOSUM62", 11, 1, 3, 500)));
        var pam = new BlastpArguments { Matrix = "BLOSUM45" }.ToOptions();
        Assert.That((pam.GapOpen, pam.GapExtend), Is.EqualTo((14, 2)), "a matrix without gap costs on the command line takes its own default costs");
        var best = new BlastpArguments { BestHitOverhang = 0.2 }.ToOptions();
        Assert.That((best.BestHitOverhang, best.BestHitScoreEdge), Is.EqualTo((0.2, BlastHspFilters.BestHitScoreEdgeDefault)));
    }

    [TestCase("blastp-medium")]
    public void Arguments_UnknownTask_IsRefused(string task) =>
        Assert.Throws<ArgumentException>(() => new BlastpArguments { Task = task }.ToOptions());

    [Test]
    public void Arguments_ValuesTheProgramRefuses_AreRefused()
    {
        BlastpArguments[] refused =
        [
            new() { QueryCoverageHspPercent = -1 }, new() { QueryCoverageHspPercent = 100.5 }, new() { CullingLimit = -1 }, new() { CullingLimit = 2, BestHitOverhang = 0.1 },
            new() { CullingLimit = 2, BestHitScoreEdge = 0.1 }, new() { MaxTargetSeqs = 0 }, new() { MaxHsps = 0 }, new() { EValue = 0 }, new() { EValue = -1 }, new() { Threshold = 0 },
            new() { Threshold = -5 }, new() { WindowSize = -1 }, new() { CompBasedStats = -1 }, new() { UseSwTback = true, Ungapped = true, CompBasedStats = 0 },
        ];
        foreach (var a in refused)
            Assert.That(Assert.Catch(() => a.ToOptions()), Is.InstanceOf<ArgumentException>().Or.InstanceOf<NotSupportedException>(), a.ToString());
    }

    [Test]
    public void Arguments_CompBasedStatsFirstDigit_IsTheProgramsRule()
    {
        // blastp reads the first character of the text only: 4 and 5 are no value of the list and run without adjustment
        Assert.That(new BlastpArguments { CompBasedStats = 4 }.ToOptions().CompositionBasedStatistics, Is.EqualTo(BlastCompositionAdjustment.Mode.None));
        Assert.That(new BlastpArguments { CompBasedStats = 3 }.ToOptions().CompositionBasedStatistics, Is.EqualTo(BlastCompositionAdjustment.Mode.Unconditional));
        Assert.That(new BlastpArguments().ToOptions().CompositionBasedStatistics, Is.EqualTo(BlastCompositionAdjustment.Mode.Conditional));
    }

    [TestCase("1-2", 10, 1, 2)]
    [TestCase("3-10000", 10, 3, 10)]
    [TestCase("05-030", 100, 5, 30)]
    [TestCase("11-12", 10, 11, 10)]
    public void QueryLoc_IsParsed_WithTheStopClampedToTheQuery(string text, int length, int start, int stop) =>
        Assert.That(BlastpArguments.ParseQueryLoc(text, length), Is.EqualTo((start, stop)));

    [TestCase("")]
    [TestCase("5")]
    [TestCase("0-5")]
    [TestCase("5-5")]
    [TestCase("9-5")]
    [TestCase("a-b")]
    [TestCase("1-2-3")]
    [TestCase("-1-5")]
    public void QueryLoc_FormatTheProgramRefuses_IsRefused(string text) =>
        Assert.Throws<ArgumentException>(() => BlastpArguments.ParseQueryLoc(text, 100));

    [Test]
    public void QueryLoc_BeyondTheQuery_FollowsTheProgramsRules()
    {
        string[] q = [Query, Query[..40], Query[..20]];
        var subjects = new[] { ("s1", Query) };
        var queries = q.Select((s, i) => ($"q{i + 1}", s)).ToList();
        // start 41: the 40-residue query is empty (iteration of length 0), the 20-residue query is dropped (start beyond length + 1)
        var result = BlastpRun.Run(queries, subjects, false, new BlastpArguments { QueryLoc = "41-60", CompBasedStats = 0 });
        Assert.That(result.Select(r => (r.QueryId, r.QueryLength)), Is.EqualTo(new[] { ("Query_1", 20), ("Query_2", 0) }));
        Assert.That(result[1].Rows, Is.Empty);
        // no query with a non-empty range: the program stops
        Assert.Throws<ArgumentException>(() => BlastpRun.Run(queries.Skip(1).ToList(), subjects, false, new BlastpArguments { QueryLoc = "41-60" }));
        Assert.Throws<ArgumentException>(() => BlastpRun.Run(queries.Skip(2).ToList(), subjects, false, new BlastpArguments { QueryLoc = "41-60" }));
    }

    [Test]
    public void QueryLoc_SearchesTheRange_AndReportsWholeQueryCoordinates()
    {
        var subjects = new[] { ("s1", Query) };
        var queries = new[] { ("q1", Query) };
        var all = BlastpRun.Run(queries, subjects, false, new BlastpArguments { CompBasedStats = 0 })[0];
        var part = BlastpRun.Run(queries, subjects, false, new BlastpArguments { CompBasedStats = 0, QueryLoc = "51-100" })[0];
        Assert.That(part.QueryLength, Is.EqualTo(50));
        Assert.That(part.Rows.All(r => r.Hsp.QueryStart >= 51 && r.Hsp.QueryEnd <= 100), Is.True);
        Assert.That(all.Rows, Is.Not.Empty);
    }

    [Test]
    public void SubjectMode_And_DatabaseMode_UseTheProgramsIdentifiers()
    {
        var queries = new[] { ("q1 query title", Query) };
        var subjects = new[] { ("sbj1 subject title", Query[10..120]) };
        var arguments = new BlastpArguments { CompBasedStats = 0 };
        var db = BlastpRun.Run(queries, subjects, false, arguments)[0];
        var fasta = BlastpRun.Run(queries, subjects, true, arguments)[0];
        Assert.That(db.QueryId, Is.EqualTo("Query_1"));
        Assert.That(db.QueryDef, Is.EqualTo("q1 query title"));
        Assert.That(db.Rows[0].HitId, Is.EqualTo("gnl|BL_ORD_ID|0"));
        Assert.That(db.Rows[0].HitDef, Is.EqualTo("sbj1 subject title"));
        Assert.That(fasta.Rows[0].HitId, Is.EqualTo("sbj1"));
        Assert.That(fasta.Rows[0].HitAccession, Is.EqualTo("Subject_1"));
    }

    [Test]
    public void ParseDeflines_ReadsTheSequenceIdentifiers()
    {
        var parsed = BlastDefline.Parse("gi|43960|ref|NP_043960.1|  some   protein");
        Assert.That(parsed.Label, Is.EqualTo("NP_043960.1"));
        Assert.That(parsed.FastaId, Is.EqualTo("gi|43960|ref|NP_043960.1|"));
        Assert.That(parsed.Accession, Is.EqualTo("NP_043960"));
        Assert.That(parsed.Title, Is.EqualTo("some protein"));
        Assert.That(BlastDefline.Parse("lcl|abc").Label, Is.EqualTo("abc"));
        Assert.That(BlastDefline.Parse("plain").Title, Is.EqualTo(BlastDefline.NoTitle));
        Assert.That(BlastDefline.Parse("pdb|1ABC|C").Label, Is.EqualTo("1ABC_C"));
        Assert.That(BlastDefline.Parse("sp|P12345.2|NAME_HUMAN x").Label, Is.EqualTo("P12345.2"));
        Assert.Throws<ArgumentException>(() => BlastDefline.Parse("|x"));
        Assert.Throws<ArgumentException>(() => BlastDefline.Parse("gi|abc"));
        Assert.Throws<NotSupportedException>(() => BlastDefline.Parse("bbs|1"));
    }

    [Test]
    public void QcovWithSubjectBestHit_WhenTheCoverageFilterEmptiesASubject_IsDeclinedAsUndefinedBehaviour()
    {
        // blastp frees the emptied HSP list and then reads it in Blast_HSPListSubjectBestHit (valgrind: invalid read, see the WP114h-valgrind table)
        var undefined = Data.Value.Cases.Where(c => c.Group == "subject_besthit" && c.Options.Contains("qcov_hsp_perc", StringComparison.Ordinal)).ToList();
        Assert.That(undefined, Is.Not.Empty);
        var (failures, _, count) = CompareAll(Data.Value, undefined);
        Assert.That(failures, Is.Empty);
        Assert.That(count, Is.GreaterThan(0));
    }

    [Test]
    public void SameIdentifierAmongQueriesAndSubjects_IsDeclined()
    {
        // the program then prints the title and the residues of the other sequence: the engine does not model that artefact
        var queries = new[] { ("same", Query) };
        var subjects = new[] { ("same", Query) };
        Assert.Throws<NotSupportedException>(() => BlastpRun.Run(queries, subjects, true, new BlastpArguments { ParseDeflines = true }));
    }

    [Test]
    public void UseSwTback_WithUngapped_IsDeclinedWithTheProgramsCrash()
    {
        var e = Assert.Throws<NotSupportedException>(() => new BlastpArguments { UseSwTback = true, Ungapped = true, CompBasedStats = 0 }.ToOptions());
        Assert.That(e!.Message, Does.Contain("segmentation fault"));
    }

    // ---------------------------------------------------------------- HSP filters

    private static BlastHspFilters.Item<string> Item(string name, int begin, int end, int score, double evalue) => new(name, 0, begin, end, score, 0, evalue);

    [Test]
    public void Culling_DropsAnHspCoveredByEnoughBetterHsps()
    {
        var a = Item("a", 0, 100, 200, 1e-40);
        var b = Item("b", 10, 50, 50, 1e-5);
        var c = Item("c", 200, 260, 70, 1e-8);
        var one = BlastHspFilters.Culling([a, b, c], 300, 1).Select(x => x.Payload).OrderBy(x => x, StringComparer.Ordinal).ToList();
        Assert.That(one, Is.EqualTo(new[] { "a", "c" }), "b is dominated by a (a covers b and scores higher)");
        var two = BlastHspFilters.Culling([a, b, c], 300, 2).Select(x => x.Payload).OrderBy(x => x, StringComparer.Ordinal).ToList();
        Assert.That(two, Is.EqualTo(new[] { "a", "b", "c" }), "one dominating HSP is not enough for a limit of two");
    }

    [Test]
    public void BestHit_DropsAnHspCoveredByABetterOne()
    {
        var strong = Item("strong", 0, 100, 400, 1e-100);
        var weak = Item("weak", 10, 90, 60, 1e-4);
        var other = Item("other", 150, 250, 90, 1e-12);
        var kept = BlastHspFilters.BestHit([strong, weak, other], 300, BlastHspFilters.BestHitOverhangDefault, BlastHspFilters.BestHitScoreEdgeDefault).Select(x => x.Payload).ToList();
        Assert.That(kept, Is.EquivalentTo(new[] { "strong", "other" }));
    }

    [Test]
    public void SubjectBestHit_DropsAnHspInsideAnEarlierOnesRangeWithMargin()
    {
        // (offset, end): the second lies within the first's range widened by 3, the third does not
        var survivors = BlastHspFilters.SubjectBestHit([(0, 100), (5, 60), (101 + BlastHspFilters.SubjectBestHitRangeDifference + 10, 200)]);
        Assert.That(survivors, Is.EqualTo(new[] { 0, 2 }));
    }

    // ---------------------------------------------------------------- Smith-Waterman traceback

    [Test]
    public void SmithWaterman_ScoreOnly_OfIdenticalSequences_IsTheDiagonalSum()
    {
        var matrix = BlastScoringMatrix.Get("BLOSUM62").ExtendedScores;
        byte[] seq = BlastProteinExtension.Codes("ACDE");
        var none = new BlastSmithWaterman.ForbiddenRanges(seq.Length);
        var (score, matchEnd, queryEnd) = BlastSmithWaterman.ScoreOnly(seq, seq, matrix, 11, 1, none);
        Assert.That((score, matchEnd, queryEnd), Is.EqualTo((4 + 9 + 6 + 5, 3, 3)));
        var (back, matchStart, queryStart) = BlastSmithWaterman.FindStart(seq, seq, matrix, 11, 1, matchEnd, queryEnd, score, none);
        Assert.That((back, matchStart, queryStart), Is.EqualTo((24, 0, 0)));
    }

    [Test]
    public void SmithWaterman_ForbiddenRange_ExcludesTheCellsOfAnEarlierAlignment()
    {
        var matrix = BlastScoringMatrix.Get("BLOSUM62").ExtendedScores;
        byte[] seq = BlastProteinExtension.Codes("ACDEFGHIKL");
        var forbidden = new BlastSmithWaterman.ForbiddenRanges(seq.Length);
        var first = BlastSmithWaterman.ScoreOnly(seq, seq, matrix, 11, 1, forbidden);
        forbidden.Push(0, seq.Length, 0, seq.Length - 1);
        Assert.That(forbidden.IsEmpty, Is.False);
        var second = BlastSmithWaterman.ScoreOnly(seq, seq, matrix, 11, 1, forbidden);
        Assert.That(second.Score, Is.LessThan(first.Score), "the whole diagonal is forbidden: only off-diagonal cells remain");
        forbidden.Clear();
        Assert.That(forbidden.IsEmpty, Is.True);
        Assert.That(BlastSmithWaterman.ScoreOnly(seq, seq, matrix, 11, 1, forbidden), Is.EqualTo(first));
    }

    [Test]
    public void UseSwTback_ReportsTheSmithWatermanAlignment_OfTheTracebackStage()
    {
        // composition-adjusted statistics with the Smith-Waterman traceback keep the HSPs of the oracle (use_sw_tback group); here only the shape of the answer
        var queries = new[] { ("q1", Query) };
        var subjects = new[] { ("s1", Query[20..140]) };
        var sw = BlastpRun.Run(queries, subjects, false, new BlastpArguments { UseSwTback = true })[0];
        Assert.That(sw.Rows, Is.Not.Empty);
        Assert.That(sw.Rows[0].Hsp.Identities, Is.EqualTo(120));
    }
}
