using System.Text;
using SuffixTree;

namespace SuffixTree.Esa.Tests.S3;

/// <summary>
/// S3.1, D5 and the loaders: the four recorded corpora of the real MUMmer 3.23 (read in place from the Genomics tests' data, never copied) load into typed
/// rows with the counts of the registered rows R3; a second parser agrees on every row; and the by-definition MEM / MUM (the existing definition-level code,
/// no ESA, no Ukkonen tree) reproduce the recorded forward and reverse-strand sets on every row of the mgaps corpus (R4, tolerance none).
/// The nucopts rows are REPORTED: the corpus records the final delta, which needs the clustering (S3.9) and the extension of postnuc.
/// </summary>
[TestFixture]
public class MummerCorpusTests
{
    private static IReadOnlyList<MgapsRow>? _mgaps;

    private static IReadOnlyList<MgapsRow> Mgaps => _mgaps ??= MummerCorpus.ReadMgaps();

    // ---------------------------------------------------------------------------------------------------------------------------- the loaders

    [Test]
    public void TheCorpora_AreReadInPlace_FromTheGenomicsTestData()
    {
        string root = MummerCorpus.RepositoryRoot;
        Assert.That(File.Exists(Path.Combine(root, "Seqeron.sln")), Is.True);
        foreach (CorpusKind kind in Enum.GetValues<CorpusKind>())
        {
            string path = MummerCorpus.PathOf(kind);
            Assert.That(path, Does.Contain(Path.Combine("tests", "Seqeron", "Seqeron.Genomics.Tests", "TestData", "Assembly")));
            Assert.That(File.Exists(path), Is.True, path);
        }

        string[] copies = Directory.GetFiles(Path.Combine(root, "tests", "SuffixTree"), "mummer_suite_*", SearchOption.AllDirectories);
        Assert.That(copies, Is.Empty, "no copy of the data under tests/SuffixTree");
    }

    [Test]
    public void TheMgapsCorpus_Loads200Rows_With2030ForwardAnd1055ReverseMatches_In140Rows()
    {
        IReadOnlyList<MgapsRow> rows = Mgaps;
        int forward = rows.Sum(r => r.Matches.Count(m => !m.Reverse));
        int reverse = rows.Sum(r => r.Matches.Count(m => m.Reverse));
        int rowsWithReverse = rows.Count(r => r.Matches.Any(m => m.Reverse));
        int clusters = rows.Sum(r => r.Clusters.Count);
        TestContext.Out.WriteLine($"S31-REPORT loader=mgaps rows={rows.Count} forward={forward} reverse={reverse} rowsWithReverse={rowsWithReverse} clusters={clusters} modes=" +
            string.Join(',', rows.GroupBy(r => r.Mode).OrderBy(g => g.Key, StringComparer.Ordinal).Select(g => $"{g.Key}:{g.Count()}")));
        Assert.That(rows, Has.Count.EqualTo(200));
        Assert.That(forward, Is.EqualTo(2030));
        Assert.That(reverse, Is.EqualTo(1055));
        Assert.That(rowsWithReverse, Is.EqualTo(140));
        Assert.That(rows.All(r => r.References.Count == 1 && r.Queries.Count == 1), Is.True);
        Assert.That(rows.Select(r => r.Mode).Distinct().Order(StringComparer.Ordinal), Is.EqualTo(new[] { "-maxmatch", "-mum", "-mumreference" }));
    }

    [Test]
    public void TheOtherCorpora_Load60_40_And50Rows()
    {
        IReadOnlyList<NucoptsRow> nucopts = MummerCorpus.ReadNucopts();
        IReadOnlyList<ToolsRow> tools = MummerCorpus.ReadTools();
        IReadOnlyList<DnadiffRow> dnadiff = MummerCorpus.ReadDnadiff();
        TestContext.Out.WriteLine($"S31-REPORT loader=others nucopts={nucopts.Count} tools={tools.Count} dnadiff={dnadiff.Count} " +
            $"nucoptsAlignments={nucopts.Sum(r => r.Alignments.Count)} toolsCoordsRuns={tools.Sum(r => r.CoordsRuns)} dnadiffReturnCodes={string.Join(',', dnadiff.Select(r => r.ReturnCode).Distinct())}");
        Assert.That(nucopts, Has.Count.EqualTo(60));
        Assert.That(tools, Has.Count.EqualTo(40));
        Assert.That(dnadiff, Has.Count.EqualTo(50));
        Assert.That(nucopts.All(r => r.References.Count >= 1 && r.Queries.Count >= 1 && r.DeltaText.StartsWith("reference.fa", StringComparison.Ordinal)), Is.True);
        Assert.That(tools.All(r => r.References.Count >= 1 && r.DeltaText.Length > 0), Is.True);
        Assert.That(dnadiff.All(r => r.Files.Count > 0), Is.True);
        Assert.That(nucopts.Sum(r => r.Alignments.Count), Is.GreaterThan(40));
    }

    [Test]
    public void TheSecondParser_AgreesOnEveryRow_MatchesAndClusters()
    {
        foreach (MgapsRow row in Mgaps)
        {
            Assert.That(MummerTextTwin.ParseMatches(row.MummerText), Is.EqualTo(row.Matches), $"row {row.Index} mummer text");
            IReadOnlyList<RecordedCluster> twin = MummerTextTwin.ParseClusters(row.MgapsText, row.Queries[0].Sequence.Length);
            Assert.That(twin.Select(c => c.ToString()), Is.EqualTo(row.Clusters.Select(c => c.ToString())), $"row {row.Index} mgaps text");
        }
    }

    [Test]
    public void EveryClusterMatch_IsASubIntervalOnTheDiagonalOfARecordedMatch_AndTheGapsAreConsistent()
    {
        int lines = 0, exact = 0, trimmed = 0;
        foreach (MgapsRow row in Mgaps)
        {
            foreach (RecordedCluster cluster in row.Clusters)
            {
                ClusterLine? previous = null;
                foreach (ClusterLine line in cluster.Lines)
                {
                    lines++;
                    RecordedMatch m = line.Match;
                    if (row.Matches.Contains(m)) exact++;
                    else if (row.Matches.Any(r => r.Reverse == m.Reverse && r.Reference - r.Query == m.Reference - m.Query && r.Reference <= m.Reference && m.Reference + m.Length <= r.Reference + r.Length)) trimmed++;
                    else Assert.Fail($"row {row.Index}: the cluster line {m} is no sub-interval of a recorded match");
                    if (previous is null) Assert.That(line.ReferenceGap, Is.Null, $"row {row.Index}: the first match of a cluster has no gap");
                    else
                    {
                        Assert.That(line.ReferenceGap, Is.EqualTo(m.Reference - (previous.Match.Reference + previous.Match.Length)), $"row {row.Index}");
                        Assert.That(line.QueryGap, Is.EqualTo(m.Query - (previous.Match.Query + previous.Match.Length)), $"row {row.Index}");
                    }

                    previous = line;
                }
            }
        }

        TestContext.Out.WriteLine($"S31-REPORT loader=mgaps clusterLines={lines} exact={exact} trimmedSubIntervals={trimmed}");
        Assert.That(lines, Is.EqualTo(2423));
        Assert.That(exact + trimmed, Is.EqualTo(lines));
        Assert.That(trimmed, Is.EqualTo(147));
    }

    [Test]
    public void TheExtentsOfAReverseCluster_AreOnTheForwardStrandOfTheQuery()
    {
        RecordedCluster c = Mgaps.SelectMany(r => r.Clusters.Select(x => (r, x))).First(t => t.x.Reverse && t.x.Lines.Count >= 2).x;
        int queryLength = Mgaps.First(r => r.Clusters.Contains(c)).Queries[0].Sequence.Length;
        int s2 = c.Lines.Min(l => l.Match.Query) - 1, e2 = c.Lines.Max(l => l.Match.Query + l.Match.Length - 1) - 1;
        Assert.That(c.QueryStart, Is.EqualTo(queryLength - 1 - e2));
        Assert.That(c.QueryEnd, Is.EqualTo(queryLength - 1 - s2));
        Assert.That(c.ReferenceStart, Is.EqualTo(c.Lines.Min(l => l.Match.Reference) - 1));
    }

    // ---------------------------------------------------------------------------------------------------------------------------- R4

    [Test]
    public void TheByDefinitionMemAndMum_ReproduceTheRecordedSets_On200Of200Rows()
    {
        int rowsEqual = 0, forward = 0, reverse = 0;
        var failures = new List<string>();
        foreach (MgapsRow row in Mgaps)
        {
            IReadOnlyList<StrandMatch> got = MummerReplay.ByDefinition(row);
            (HashSet<RecordedMatch> f, HashSet<RecordedMatch> r) = MummerReplay.Split(got);
            bool ok = f.SetEquals(row.ForwardSet) && r.SetEquals(row.ReverseSet);
            if (ok) rowsEqual++; else failures.Add($"row {row.Index} {row.Mode} -l {row.Args.MinMatch}: forward {f.Count} of {row.ForwardSet.Count}, reverse {r.Count} of {row.ReverseSet.Count}");
            forward += row.ForwardSet.Count;
            reverse += row.ReverseSet.Count;
        }

        TestContext.Out.WriteLine($"S31-REPORT row=R4 oracle=FindMaximalExactMatchesByDefinition/FindMaximalUniqueMatchesByDefinition rowsEqual={rowsEqual} of {Mgaps.Count} forwardMatches={forward} reverseMatches={reverse} tolerance=none");
        Assert.That(failures, Is.Empty, string.Join("\n", failures.Take(5)));
        Assert.That(rowsEqual, Is.EqualTo(200));
        Assert.That(forward, Is.EqualTo(2030));
        Assert.That(reverse, Is.EqualTo(1055));
    }

    [Test]
    public void TheDiagonalRunTwin_ReproducesTheRecordedSets_On200Of200Rows()
    {
        int rowsEqual = 0;
        foreach (MgapsRow row in Mgaps)
        {
            (HashSet<RecordedMatch> f, HashSet<RecordedMatch> r) = MummerReplay.Split(MummerReplay.ByTwin(row));
            if (f.SetEquals(row.ForwardSet) && r.SetEquals(row.ReverseSet)) rowsEqual++;
            else Assert.Fail($"row {row.Index} {row.Mode} -l {row.Args.MinMatch}: the twin gives forward {f.Count} of {row.ForwardSet.Count}, reverse {r.Count} of {row.ReverseSet.Count}");
        }

        TestContext.Out.WriteLine($"S31-REPORT row=R4 oracle=diagonal-run twin rowsEqual={rowsEqual} of {Mgaps.Count}");
        Assert.That(rowsEqual, Is.EqualTo(200));
    }

    // ---------------------------------------------------------------------------------------------------------------------------- nucopts (reported)

    [Test]
    public void TheNucoptsRows_AreReported_WhichAlignmentsAreSeededByAnAnchorOfTheDefinitions()
    {
        var report = new StringBuilder();
        int rows = 0, alignments = 0, seeded = 0, rowsAllSeeded = 0, rowsWithAlignments = 0, anchors = 0;
        foreach (NucoptsRow row in MummerCorpus.ReadNucopts())
        {
            NucoptsSeeding s = NucoptsSeeding.Analyze(row);
            rows++;
            alignments += s.Alignments;
            seeded += s.Seeded;
            anchors += s.Anchors;
            if (s.Alignments > 0) rowsWithAlignments++;
            if (s.Alignments > 0 && s.Seeded == s.Alignments) rowsAllSeeded++;
            report.AppendLine($"S31-NUCOPTS row={row.Index} refs={row.References.Count} qrys={row.Queries.Count} mode={row.Mode} minMatch={row.MinMatch} strand={row.Strand} alignments={s.Alignments} seeded={s.Seeded} anchorsByDefinition={s.Anchors}");
        }

        TestContext.Out.Write(report.ToString());
        TestContext.Out.WriteLine($"S31-REPORT row=R4-nucopts rows={rows} rowsWithAlignments={rowsWithAlignments} alignments={alignments} seededByAnAnchor={seeded} rowsAllSeeded={rowsAllSeeded} anchorsByDefinition={anchors}; " +
            "the corpus records the final delta (clustering and postnuc extension), not the anchors: no row is reproducible from the definitions alone");
        Assert.That(rows, Is.EqualTo(60));
        Assert.That(alignments, Is.GreaterThan(40));
    }
}
