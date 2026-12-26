using System.Collections.Concurrent;
using System.Globalization;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// B09 WP114c (F496 ff., R15-14b + R15-14c): the matrices and the options of <c>blastp</c> the first oracle (<c>blastp_cbs_oracle*.tsv.gz</c>: BLOSUM62, default options) did not vary.
/// Truth: NCBI BLAST+ 2.12.0 <c>blastp -db ... -outfmt 5 -num_threads 1</c>, one generated protein query against a database of 1 - 6 generated proteins per case, score, bit score and E-value compared at
/// the printed precision (6 significant digits), every case run twice and byte-compared by the generator (0 nondeterministic).
/// <list type="bullet">
/// <item><c>blastp_matrix_oracle*.tsv.gz</c> (scripts/alignment/generate_blastp_options_oracle.py --piece matrices): BLOSUM45, BLOSUM50, BLOSUM80, BLOSUM90, PAM30, PAM70, PAM250 x 320 cases,
/// gap costs of the NCBI table of the matrix, -comp_based_stats 0 / 1 / 2 / 3, -evalue, related / composition-skewed / low-complexity / two-domain / unrelated pairs.</item>
/// <item><c>blastp_options_oracle*.tsv.gz</c> (--piece options): 17 groups x 320 cases varying -seg, -soft_masking, -lcase_masking, -word_size (2 - 7), -threshold, -window_size, -dbsize, -searchsp,
/// -xdrop_ungap, -xdrop_gap, -xdrop_gap_final, -ungapped, X / B / Z / U / O / J / * residues, -evalue, -max_target_seqs, -max_hsps, and a mixed group.</item>
/// </list>
/// The fast tier compares every <see cref="Stride"/>-th case of each group; the explicit test <see cref="EveryCase_OfBothCorpora_IsEqualToBlastp"/> compares all of them (about 10 minutes).
/// </summary>
[TestFixture]
[Category("Alignment")]
[Category("ALIGN-MULTI-001")]
public class AlignmentSignificance_BlastpOptions_Tests
{
    private const int Stride = 8;

    private sealed record Case(int Id, string Group, string Options, string Status, bool Deterministic, string Query, string[] Subjects);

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

    private static Corpus Load(string stem)
    {
        var cases = ReadTable($"Seqeron.Genomics.Tests.TestData.Alignment.{stem}_cases.tsv")
            .Select(c => new Case(int.Parse(c[0], CultureInfo.InvariantCulture), c[1], c[3], c[4], c[6] == "1", c[14], c[15].Split(',').Select(s => s[(s.IndexOf(':', StringComparison.Ordinal) + 1)..]).ToArray()))
            .ToList();
        var hsps = ReadTable($"Seqeron.Genomics.Tests.TestData.Alignment.{stem}.tsv");
        var rows = hsps.GroupBy(r => int.Parse(r[0], CultureInfo.InvariantCulture))
            .ToDictionary(g => g.Key, g => g.Select(r => string.Join("|", r.Skip(1))).ToList());
        return new Corpus(cases, rows, hsps.Count);
    }

    private static readonly Lazy<Corpus> Matrices = new(() => Load("blastp_matrix_oracle"));
    private static readonly Lazy<Corpus> Options = new(() => Load("blastp_options_oracle"));

    private static BlastProteinSearch.Options ParseOptions(string text)
    {
        var o = text.Split(';', StringSplitOptions.RemoveEmptyEntries).Select(x => x.Split('=', 2)).ToDictionary(x => x[0], x => x[1]);
        string Get(string k, string d) => o.TryGetValue(k, out var v) ? v : d;
        double D(string k, double d) => o.TryGetValue(k, out var v) ? double.Parse(v, CultureInfo.InvariantCulture) : d;
        int I(string k, int d) => o.TryGetValue(k, out var v) ? int.Parse(v, CultureInfo.InvariantCulture) : d;
        SegOptions? seg = null;
        if (o.TryGetValue("seg", out var sg) && sg != "no")
        {
            var f = sg.Split(' ');
            seg = sg == "yes" ? new SegOptions()
                : new SegOptions { Window = int.Parse(f[0], CultureInfo.InvariantCulture), Locut = double.Parse(f[1], CultureInfo.InvariantCulture), Hicut = double.Parse(f[2], CultureInfo.InvariantCulture) };
        }

        return new BlastProteinSearch.Options
        {
            CompositionBasedStatistics = (BlastCompositionAdjustment.Mode)I("comp_based_stats", 2),
            MaxEValue = D("evalue", 10),
            GapOpen = I("gapopen", 11),
            GapExtend = I("gapextend", 1),
            NeighborhoodThreshold = o.ContainsKey("threshold") ? I("threshold", 11) : null,
            TwoHitWindow = o.ContainsKey("window_size") ? I("window_size", 40) : null,
            WordSize = I("word_size", 3),
            Matrix = Get("matrix", "BLOSUM62"),
            XDropUngap = D("xdrop_ungap", 7),
            XDropGap = D("xdrop_gap", 15),
            XDropGapFinal = D("xdrop_gap_final", 25),
            Ungapped = o.ContainsKey("ungapped"),
            EffectiveDatabaseLength = (long)D("dbsize", 0) is var dbSize && dbSize != 0 ? dbSize : null,
            SearchSpace = (long)D("searchsp", 0),
            Seg = seg,
            SoftMasking = Get("soft_masking", "false") == "true",
            LowercaseMasking = o.ContainsKey("lcase_masking"),
            MaxTargetSequences = I("max_target_seqs", 500),
            MaxHsps = I("max_hsps", 0),
        };
    }

    /// <summary>Compares one case; returns null when equal, else a description.</summary>
    private static string? Compare(Corpus corpus, Case c)
    {
        var options = ParseOptions(c.Options);
        var subjects = c.Subjects.Select((s, i) => ($"s{i + 1}", s)).ToList();
        if (c.Status == "refused")
        {
            // the program refuses the option set (message in the corpus): so must the engine, never an answer
            try
            {
                AlignmentSignificance.BlastpSignificance(c.Query, subjects, options);
                return $"case {c.Id} ({c.Options}): the program refuses, the engine answers";
            }
            catch (Exception e) when (e is ArgumentException or NotSupportedException)
            {
                return null;
            }
        }

        corpus.Rows.TryGetValue(c.Id, out var expected);
        var actual = AlignmentSignificance.BlastpSignificance(c.Query, subjects, options)
            .Select(h => string.Join("|", h.SubjectId, h.QueryStart, h.QueryEnd, h.SubjectStart, h.SubjectEnd, h.Score, G6(h.BitScore), G6(h.EValue), h.Identities, h.Positives, h.Columns))
            .ToList();
        return actual.SequenceEqual(expected ?? []) ? null : $"case {c.Id} group {c.Group} ({c.Options})";
    }

    private static List<string> CompareAll(Corpus corpus, IEnumerable<Case> cases)
    {
        var failures = new ConcurrentBag<string>();
        Parallel.ForEach(cases.Where(c => c.Status is "ok" or "refused"), new ParallelOptions { MaxDegreeOfParallelism = Math.Min(Environment.ProcessorCount, 8) }, c =>
        {
            string? f = Compare(corpus, c);
            if (f is not null)
                failures.Add(f);
        });
        return [.. failures.OrderBy(x => x, StringComparer.Ordinal)];
    }

    private static IEnumerable<Case> Sample(Corpus corpus, string group) =>
        corpus.Cases.Where(c => c.Group == group).Select((c, i) => (c, i)).Where(x => x.i % Stride == 0 || x.c.Status != "ok").Select(x => x.c);

    [Test]
    public void MatrixCorpus_HasTheSevenMatrices_320CasesEach()
    {
        var corpus = Matrices.Value;
        Assert.That(corpus.Cases, Has.Count.EqualTo(2240));
        Assert.That(corpus.RowCount, Is.EqualTo(7218));
        Assert.That(corpus.Cases.GroupBy(c => c.Group).ToDictionary(g => g.Key, g => g.Count()),
            Is.EqualTo(new[] { "BLOSUM45", "BLOSUM50", "BLOSUM80", "BLOSUM90", "PAM30", "PAM70", "PAM250" }.ToDictionary(n => n, _ => 320)));
        Assert.That(corpus.Cases.All(c => c.Status == "ok" && c.Deterministic), Is.True, "every case ran twice with the same bytes");
        Assert.That(corpus.Cases.Select(c => ParseOptions(c.Options).CompositionBasedStatistics).Distinct().Count(), Is.EqualTo(4), "comp_based_stats 0 / 1 / 2 / 3");
        Assert.That(corpus.Cases.Where(c => c.Group == "PAM30").Select(c => ParseOptions(c.Options).GapOpen).Distinct().Count(), Is.GreaterThanOrEqualTo(8), "the gap costs of the NCBI table");
    }

    [Test]
    public void OptionsCorpus_Has17Groups_320CasesEach_AndNoNondeterministicCase()
    {
        var corpus = Options.Value;
        Assert.That(corpus.Cases, Has.Count.EqualTo(5440));
        Assert.That(corpus.RowCount, Is.EqualTo(23036));
        var groups = corpus.Cases.GroupBy(c => c.Group).ToDictionary(g => g.Key, g => g.Count());
        Assert.That(groups.Keys, Is.EquivalentTo(new[] { "seg", "soft_masking", "lcase_masking", "word_size", "threshold", "window_size", "dbsize", "searchsp", "xdrop_ungap", "xdrop_gap",
            "xdrop_gap_final", "ungapped", "x_residues", "evalue", "max_target_seqs", "max_hsps", "combos" }));
        Assert.That(groups.Values, Is.All.EqualTo(320));
        Assert.That(corpus.Cases.Count(c => c.Status == "refused"), Is.EqualTo(24), "option sets the program itself refuses");
        Assert.That(corpus.Cases.Count(c => c.Status == "dbrefused"), Is.EqualTo(8), "databases makeblastdb refuses (not blastp cases)");
        Assert.That(corpus.Cases.All(c => c.Deterministic), Is.True, "every case ran twice with the same bytes");
        Assert.That(corpus.Cases.Where(c => c.Status == "ok").Select(c => c.Id).Distinct().Count(), Is.EqualTo(5408));
    }

    [TestCase("BLOSUM45")]
    [TestCase("BLOSUM50")]
    [TestCase("BLOSUM80")]
    [TestCase("BLOSUM90")]
    [TestCase("PAM30")]
    [TestCase("PAM70")]
    [TestCase("PAM250")]
    public void Matrix_StridedCases_AreEqualToBlastp(string matrix)
    {
        var corpus = Matrices.Value;
        var failures = CompareAll(corpus, Sample(corpus, matrix));
        Assert.That(failures, Is.Empty, $"{matrix}: every {Stride}th case of the group, all HSP rows at the printed precision");
    }

    [TestCase("seg")]
    [TestCase("soft_masking")]
    [TestCase("lcase_masking")]
    [TestCase("word_size")]
    [TestCase("threshold")]
    [TestCase("window_size")]
    [TestCase("dbsize")]
    [TestCase("searchsp")]
    [TestCase("xdrop_ungap")]
    [TestCase("xdrop_gap")]
    [TestCase("xdrop_gap_final")]
    [TestCase("ungapped")]
    [TestCase("x_residues")]
    [TestCase("evalue")]
    [TestCase("max_target_seqs")]
    [TestCase("max_hsps")]
    [TestCase("combos")]
    public void Options_StridedCases_AreEqualToBlastp(string group)
    {
        var corpus = Options.Value;
        var failures = CompareAll(corpus, Sample(corpus, group));
        Assert.That(failures, Is.Empty, $"{group}: every {Stride}th case of the group and every refused case");
    }

    [Test]
    [Explicit("All 7 680 cases of both corpora (about 10 minutes): dotnet test --filter FullyQualifiedName~EveryCase_OfBothCorpora_IsEqualToBlastp")]
    public void EveryCase_OfBothCorpora_IsEqualToBlastp()
    {
        Assert.That(CompareAll(Matrices.Value, Matrices.Value.Cases), Is.Empty);
        Assert.That(CompareAll(Options.Value, Options.Value.Cases), Is.Empty);
    }

    [Test]
    public void OptionsThatTheProgramRefuses_AreRefusedByTheEngine_WithTheProgramsRule()
    {
        // blastp: -ungapped with -comp_based_stats 1/2/3, gap costs without a statistics row of the matrix, X-drop and word-size outside the accepted range
        var refused = Options.Value.Cases.Where(c => c.Status == "refused").ToList();
        Assert.That(refused, Has.Count.EqualTo(24));
        Assert.That(CompareAll(Options.Value, refused), Is.Empty);
    }

    [Test]
    public void DefaultEvalueFloor_IsPrintedAsZeroBelow1e180()
    {
        // 1 200 identical-pair measurements of the program: E 1.28e-180 is printed, 7.15e-181 is printed as 0 (the XML formatter's floor equals the epsilon of s_EvalueComp)
        Assert.That(BlastProteinSearch.ReportedEValueFloor, Is.EqualTo(1.0e-180));
        string q = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWERVMGDGERQFSTLKSTVEAIWAGIKATEAAVSEEFGLAPFLPDQIHFVHSQELLSRYPDLDAKGRERAIAKDLGAVFLVGIGGKLSDGHRHDVRAPDYDDWSTPSELGHAGLNGDILVWNPVLEDAFELSSMGIRVDADTLKHQLALTGDEDRLELEWHQALLRGEMPQTIGGGIGQSRLTMLLLQLPHIGQVQAGVWPAAVRESVAGLL";
        var h = AlignmentSignificance.BlastpSignificance(q, [("s1", q)], new BlastProteinSearch.Options { CompositionBasedStatistics = BlastCompositionAdjustment.Mode.None, MaxEValue = 10, GapOpen = 11, GapExtend = 2, Matrix = "PAM70" });
        Assert.That(h[0].EValue, Is.EqualTo(0.0), "a full-length identical hit has E far below 1e-180");
    }
}
