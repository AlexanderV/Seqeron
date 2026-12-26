extern alias FrozenS2;
using System.Globalization;
using System.Text;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.S3.Collections;
using SuffixTree.Esa.Tests.S3.Ms;
using SuffixTree.Esa.Tests.S3.Strands;
using SuffixTree.Esa.Tests.TestSupport;
using Frozen = FrozenS2::SuffixTree.Esa.FrozenS2.FrozenS2Reader;

namespace SuffixTree.Esa.Tests.S3.CollectionQueries;

/// <summary>The comparisons of the recorded <c>nucopts</c> corpus (1 - 3 references pooled as documents) and of the sampled patterns of a larger collection: the code that the default tests and the Exhaustive category share.</summary>
internal static class CollectionCorpus
{
    private static string Fold(string s, char other) => new([.. s.Select(char.ToUpperInvariant).Select(c => c is 'A' or 'C' or 'G' or 'T' ? c : other)]);

    private static StrandMode ModeOf(string strand) => strand switch { "f" => StrandMode.Forward, "r" => StrandMode.Reverse, _ => StrandMode.Both };

    private static List<CollectionMatch> Product(CollectionIndex index, string query, string kind, int minLength, StrandMode mode)
    {
        var list = new List<CollectionMatch>();
        var sink = new MatchListSink(list);
        if (kind == "maxmatch") index.FindMaximalExactMatches(query, minLength, mode, StrandAlphabet.Dna, ref sink);
        else index.FindMaximalUniqueMatches(query, minLength, mode, StrandAlphabet.Dna, kind == "mum" ? MumUniqueness.Both : MumUniqueness.Reference, ref sink);
        return list;
    }

    private static string[] Expected(CollectionLayout pooled, string query, string kind, int minLength, StrandMode mode)
    {
        OracleStrandMode om = CollectionChecks.OracleMode(mode);
        var matches = kind == "maxmatch" ? StrandsByDefinition.Mems(pooled.Text, query, minLength, om, OracleAlphabet.Dna) : StrandsByDefinition.Mums(pooled.Text, query, minLength, kind == "mum" ? MumUniqueness.Both : MumUniqueness.Reference, om, OracleAlphabet.Dna);
        return [.. matches.Select(m =>
        {
            CollectionsByDefinition.TryDocumentOf(pooled, m.TextStart, out int d, out long o);
            return Key(new CollectionMatch(StrandSupport.StrandOf(m.Strand), d, o, m.QueryStart, m.ForwardQueryStart, m.Length));
        }).Order(StringComparer.Ordinal)];
    }

    private static string Key(CollectionMatch m) => $"{m.Strand}:{m.QueryStart}:{m.Document}:{m.Offset}:{m.ForwardQueryStart}:{m.Length}";

    /// <summary>All 60 rows: the anchors of the row's own mode, minimum length and strand per query record equal the oracle's, their number and the number of alignments that an anchor seeds equal <see cref="NucoptsSeeding"/>; the Exhaustive category runs three modes, three strand modes and four minimum lengths on every row.</summary>
    internal static void Anchors(bool exhaustive, string stage)
    {
        var tally = new Tally();
        using var dir = new TempDir();
        int rows = 0, alignments = 0, seeded = 0, anchors = 0, references = 0;
        foreach (NucoptsRow row in MummerCorpus.ReadNucopts())
        {
            string[] docs = [.. row.References.Select(r => Fold(r.Sequence, 'X'))];
            references += docs.Length;
            using MemoryCollection mc = MemoryCollection.Of(docs, '#');
            using ContainerCollection cc = ContainerCollection.Of(dir, docs, '#', row.Index, "nu" + row.Index);
            NucoptsSeeding oracle = NucoptsSeeding.Analyze(row);
            StrandMode mode = ModeOf(row.Strand);
            var perQuery = new Dictionary<string, List<CollectionMatch>>(StringComparer.Ordinal);
            int rowAnchors = 0;
            foreach (MummerRecord q in row.Queries)
            {
                string query = Fold(q.Sequence, 'N');
                List<CollectionMatch> found = Product(mc.Index, query, row.Mode, row.MinMatch, mode);
                List<CollectionMatch> foundInContainer = Product(cc.Index, query, row.Mode, row.MinMatch, mode);
                string[] expected = Expected(mc.Layout, query, row.Mode, row.MinMatch, mode);
                tally.Count(0, 1, expected.Length);
                if (!found.Select(Key).Order(StringComparer.Ordinal).SequenceEqual(expected)) tally.Differ($"row {row.Index} query {q.Name}: {found.Count} anchors against the oracle's {expected.Length}");
                if (!foundInContainer.Select(Key).Order(StringComparer.Ordinal).SequenceEqual(expected)) tally.Differ($"row {row.Index} query {q.Name}: the container gives {foundInContainer.Count} anchors against the oracle's {expected.Length}");
                perQuery[q.Name] = found;
                rowAnchors += found.Count;
            }

            if (rowAnchors != oracle.Anchors) tally.Differ($"row {row.Index}: {rowAnchors} anchors against NucoptsSeeding's {oracle.Anchors}");
            int rowSeeded = 0;
            foreach (DeltaAlignment a in row.Alignments)
            {
                int refIndex = row.References.ToList().FindIndex(r => r.Name == a.Reference);
                if (!perQuery.TryGetValue(a.Query, out List<CollectionMatch>? list)) continue;
                long r0 = Math.Min(a.ReferenceStart, a.ReferenceEnd) - 1, r1 = Math.Max(a.ReferenceStart, a.ReferenceEnd), q0 = Math.Min(a.QueryStart, a.QueryEnd) - 1, q1 = Math.Max(a.QueryStart, a.QueryEnd);
                if (list.Any(x => x.Document == refIndex && (x.Strand == Strand.Reverse) == a.Reverse && x.Offset >= r0 && x.Offset + x.Length <= r1 && x.ForwardQueryStart >= q0 && x.ForwardQueryStart + x.Length <= q1)) rowSeeded++;
            }

            if (rowSeeded != oracle.Seeded) tally.Differ($"row {row.Index}: {rowSeeded} seeded alignments against NucoptsSeeding's {oracle.Seeded}");
            rows++;
            alignments += oracle.Alignments;
            seeded += rowSeeded;
            anchors += rowAnchors;
            if (!exhaustive) continue;
            foreach (string kind in new[] { "maxmatch", "mum", "mumreference" })
            {
                foreach (StrandMode m in CollectionChecks.Modes)
                {
                    foreach (int minLength in new[] { row.MinMatch, 8, 12, 20 })
                    {
                        foreach (MummerRecord q in row.Queries)
                        {
                            string query = Fold(q.Sequence, 'N');
                            string[] expected = Expected(mc.Layout, query, kind, minLength, m);
                            tally.Count(0, 1, expected.Length);
                            if (!Product(mc.Index, query, kind, minLength, m).Select(Key).Order(StringComparer.Ordinal).SequenceEqual(expected)) tally.Differ($"row {row.Index} query {q.Name} {kind} {m} min {minLength}: the anchors differ from the oracle's");
                        }
                    }
                }
            }
        }

        TestContext.Out.WriteLine($"S37-REPORT definition=NucoptsAnchors stage={stage} rows={rows} references={references} alignments={alignments} seeded={seeded} anchors={anchors} comparisons={tally.Queries} differences={tally.Differences}");
        Assert.That(tally.Differences, Is.Zero, tally.First);
        Assert.That(rows, Is.EqualTo(60));
        Assert.That(references, Is.InRange(60, 180));
    }
}

/// <summary>A collection of <c>r</c> documents cut at random points from a random DNA text of <c>n</c> letters, built from FASTA with the separator by the product's builder.</summary>
internal sealed class SampledCell : IDisposable
{
    private readonly string _root;

    internal SampledCell(long n, long r, ulong seed)
    {
        N = n;
        R = r;
        _root = Path.Combine(Path.GetTempPath(), $"s37-cell-{Environment.ProcessId}-{r}-{seed:x}");
        Directory.CreateDirectory(_root);
        string textFile = Path.Combine(_root, "t.txt");
        var rng = new SplitMix64(seed);
        var letters = new byte[n];
        for (long i = 0; i < n; i++) letters[i] = (byte)"ACGT"[rng.NextInt(4)];
        File.WriteAllBytes(textFile, letters);
        Text = Encoding.ASCII.GetString(letters);
        string fasta = Path.Combine(_root, "in.fa");
        _ = FastaMaker.Write(textFile, n, r, seed + 1, fasta);
        File.Delete(textFile);
        Target = Path.Combine(_root, "c.sesa");
        string scratch = Path.Combine(_root, "w");
        Directory.CreateDirectory(scratch);
        _ = EsaIndexBuilder.Build(IIndexInput.FromFasta(fasta, new FastaOptions { Separator = '#' }), Target, new EsaBuildOptions { Threads = 2, Fsync = false, ScratchDirectory = scratch });
        File.Delete(fasta);
    }

    internal long N { get; }

    internal long R { get; }

    /// <summary>The letters of the documents, joined without a separator (the document <c>k</c> starts at the sum of the lengths before it).</summary>
    internal string Text { get; }

    internal string Target { get; }

    public void Dispose()
    {
        if (Directory.Exists(_root)) Directory.Delete(_root, true);
    }
}

/// <summary>
/// Work package S3.7, deliverable G (rows R2, R5, R6 of the registered rows): the named tests of the plan. The comparisons run over an in-memory tree with the in-memory record table of S3.6 (10^5 collections in the Exhaustive category) and over
/// containers that the head's builder wrote (a smaller number in the default stage); the answers are those of the S3.1 oracles (the oracle wins where the brief differs: the empty pattern and a pattern that holds the separator are refused by name).
/// </summary>
[TestFixture]
public class CollectionIndexTests
{
    private const int Default = 300;

    [Test]
    public void CountLocate_EqualTheOracle_DocumentOffsetStrand() => CollectionStreams.CountAndLocate(Default, S3Seeds.Default, "default", CollectionStreams.ContainerEveryDefault);

    [Test]
    public void MsMemMumSmem_PerDocument_EqualTheOracle() => CollectionStreams.Walks(150, S3Seeds.Default, "default", CollectionStreams.ContainerEveryDefault);

    [Test]
    public void Listing_AndCounting_EqualTheOracle() => CollectionStreams.Listing(Default, S3Seeds.Default, "default", CollectionStreams.ContainerEveryDefault);

    [Test]
    public void KCommon_EqualsTheOracle_AndFindLongestCommonSubstrings() => CollectionStreams.KCommon(300, S3Seeds.Default, "default", 60);

    [Test]
    public void RecordedCorpus_OneToThreeReferences_Anchors() => CollectionCorpus.Anchors(exhaustive: false, "default");

    [Test]
    public void Containers_OfBothKinds_AnswerLikeTheMemoryForm_On200CollectionsEach() => CollectionStreams.ContainersOfBothKinds(200, S3Seeds.Default + 17, "default");

    [Test]
    public void LegacyContainer_CountLocate_EqualTheBorderFilterOracle() => CollectionStreams.LegacyCountLocate(6000, S3Seeds.Default, "default", 1000);

    [Test]
    public void Count_EqualsTheListing_OnEverySampledPattern()
    {
        int patternsRun = 0;
        foreach (long r in new long[] { 24, 1_000, 100_000 })
        {
            using var cell = new SampledCell(1_000_000, r, 0x5337_0001UL + (ulong)r);
            using EsaSuffixTree tree = CollectionSupport.Open(cell.Target);
            CollectionIndex index = CollectionIndex.Open(tree);
            DocumentMap map = index.Documents;
            Assert.That((map.Count, index.Separator), Is.EqualTo((r, (char?)'#')));
            long[] plainStarts = new long[r + 1];
            for (long k = 0; k < r; k++) plainStarts[k + 1] = plainStarts[k] + map.Length(k);
            Assert.That(plainStarts[r], Is.EqualTo(cell.N));
            var rng = new SplitMix64(0x5337_0002UL + (ulong)r);
            var buffer = new long[r + 1];
            int perCell = 0;
            foreach (int length in new[] { 8, 5, 2 })
            {
                for (int i = 0; i < 40; i++)
                {
                    string pattern = cell.Text.Substring(rng.NextInt((int)cell.N - length), length);
                    foreach (StrandMode mode in CollectionChecks.Modes)
                    {
                        HashSet<long> expected = DocumentsByScan(cell.Text, plainStarts, pattern, mode);
                        int n = index.ListDocuments(pattern, mode, StrandAlphabet.Dna, 0, buffer);
                        Assert.That(buffer.AsSpan(0, n).ToArray().Order(), Is.EqualTo(expected.Order()), $"r = {r}: the listing of '{pattern}' {mode}");
                        Assert.That(index.CountDocuments(pattern, mode, StrandAlphabet.Dna), Is.EqualTo(n), $"r = {r}: the stored count of '{pattern}' {mode} against the listing");
                    }

                    perCell++;
                }
            }

            Assert.That(perCell, Is.GreaterThanOrEqualTo(120));
            patternsRun += perCell;
        }

        TestContext.Out.WriteLine($"S37-REPORT definition=CountEqualsListing cells=3 patterns={patternsRun} modes=3 differences=0");
    }

    /// <summary>The documents of the occurrences of a pattern by a scan of the plain text (a hit lies inside one document), written without the product.</summary>
    internal static HashSet<long> DocumentsByScan(string text, long[] starts, string pattern, StrandMode mode)
    {
        var documents = new HashSet<long>();
        void Scan(string p)
        {
            for (int at = text.IndexOf(p, StringComparison.Ordinal); at >= 0; at = text.IndexOf(p, at + 1, StringComparison.Ordinal))
            {
                int k = Array.BinarySearch(starts, at);
                if (k < 0) k = ~k - 1;
                while (k + 1 < starts.Length - 1 && starts[k + 1] == starts[k]) k++;
                if (at + p.Length <= starts[k + 1]) documents.Add(k);
            }
        }

        if (mode != StrandMode.Reverse) Scan(pattern);
        if (mode != StrandMode.Forward) Scan(StrandAlphabet.Dna.ReverseComplement(pattern));
        return documents;
    }

    [Test]
    public void LegacyContainer_RefusesMsMemMumSmem_ByName_WithTheWayOut()
    {
        using var dir = new TempDir();
        string[] docs = ["ACGTACGT", "GGTTAACC", "ACGGT", ""];
        foreach (bool frozen in new[] { false, true })
        {
            string path;
            if (!frozen)
            {
                path = CollectionSupport.Build(dir, docs, null, tag: "refuse").Target;
            }
            else
            {
                path = dir.File("frozen.sesa");
                string work = dir.Sub("frozen-work");
                Directory.CreateDirectory(work);
                string input = dir.File("frozen.fa");
                File.WriteAllBytes(input, CollectionSupport.Fasta(docs));
                Frozen.BuildFasta(input, path, work, caseFold: true, rejectN: false, firstOnly: false, recordTable: true, psi: true);
            }

            using EsaSuffixTree tree = CollectionSupport.Open(path);
            CollectionIndex index = CollectionIndex.Open(tree);
            Assert.That((index.IsLegacy, index.Separator), Is.EqualTo((true, (char?)null)), frozen ? "the frozen S2 builder" : "the head's builder");
            var statistic = new StrandMatchingStatistic(Strand.Forward, 0, 0, 3, 1, 2);
            var seed = new Seed(Strand.Forward, 0, 3, 2, 1, 2, false);
            var hits = new CollectionHit[4];
            Action[] walks =
            [
                () => { var sink = new MsStrandListSink([]); index.StreamMatchingStatistics("ACGT", StrandMode.Both, StrandAlphabet.Dna, ref sink); },
                () => index.Locate(statistic, 0, hits),
                () => { var sink = new MatchCountSink(); index.FindMaximalExactMatches("ACGT", 2, StrandMode.Both, StrandAlphabet.Dna, ref sink); },
                () => { var sink = new MatchCountSink(); index.FindMaximalUniqueMatches("ACGT", 2, StrandMode.Both, StrandAlphabet.Dna, MumUniqueness.Both, ref sink); },
                () => index.CreateSeedFinder(new SeedOptions(3)),
                () => index.Locate(seed, 0, hits),
                () => index.KCommon(),
                () => index.PrepareCounting(),
            ];
            string[] names = ["StreamMatchingStatistics", "Locate(statistic)", "FindMaximalExactMatches", "FindMaximalUniqueMatches", "CreateSeedFinder", "Locate(seed)", "KCommon", "PrepareCounting"];
            for (int i = 0; i < walks.Length; i++)
            {
                NotSupportedException e = Assert.Throws<NotSupportedException>(() => walks[i](), names[i])!;
                Assert.That(e.Message, Does.Contain("FastaOptions.Separator"), names[i] + ": the way out is the option");
                Assert.That(e.Message, Does.Contain("no separator"), names[i] + ": the message says what is missing");
            }

            // what a legacy container does answer
            Assert.That(index.LongCount("ACG", StrandMode.Forward, StrandAlphabet.Dna), Is.EqualTo(3));
            Assert.That(index.LongCount("GTAC", StrandMode.Forward, StrandAlphabet.Dna), Is.EqualTo(1));
            Assert.That(index.LongCount("TGG", StrandMode.Forward, StrandAlphabet.Dna), Is.Zero, "a pattern that crosses the border of two documents is not a hit");
            Assert.That(index.CountDocuments("GG", StrandMode.Forward, StrandAlphabet.Dna), Is.EqualTo(2));
        }
    }

    [Test]
    public void S36Containers_AreReadByTheCollectionIndex_SeparatedAndLegacy()
    {
        using var dir = new TempDir();
        string[] docs = ["ACGTAC", "TTGACA", "", "CCATGG"];
        using ContainerCollection separated = ContainerCollection.Of(dir, docs, '#', 1, "sep");
        using ContainerCollection legacy = ContainerCollection.Of(dir, docs, null, 2, "leg");
        Assert.That((separated.Index.IsLegacy, separated.Index.Separator, separated.Index.Documents.Count), Is.EqualTo((false, (char?)'#', 4L)));
        Assert.That((legacy.Index.IsLegacy, legacy.Index.Separator, legacy.Index.Documents.Count), Is.EqualTo((true, (char?)null, 4L)));
        string input = dir.File("frozen2.fa");
        File.WriteAllBytes(input, CollectionSupport.Fasta(docs));
        string path = dir.File("frozen2.sesa");
        string work = dir.Sub("frozen2-work");
        Directory.CreateDirectory(work);
        Frozen.BuildFasta(input, path, work, caseFold: true, rejectN: false, firstOnly: false, recordTable: true, psi: true);
        using ContainerCollection frozen = ContainerCollection.OfFile(path, docs, null);
        Assert.That((frozen.Index.IsLegacy, frozen.Index.Documents.Count), Is.EqualTo((true, 4L)));
        var tally = new Tally();
        string[] patterns = ["A", "AC", "CA", "GT", "TGA", "ATGG", "ACGTAC", "CCATGG", "ACT"];
        CollectionChecks.CountAndLocate(tally, separated.Index, separated.Layout, patterns, 0, "separated container");
        CollectionChecks.CountAndLocate(tally, legacy.Index, legacy.Layout, patterns, 0, "legacy container");
        CollectionChecks.CountAndLocate(tally, frozen.Index, frozen.Layout, patterns, 0, "legacy container of the frozen S2 builder");
        CollectionChecks.ListingAndCounting(tally, frozen.Index, frozen.Layout, patterns, 0, "legacy container of the frozen S2 builder");
        Assert.That(tally.Differences, Is.Zero, tally.First);
        Assert.That(CollectionStreams.HasText(frozen.Layout), Is.True);
        TestContext.Out.WriteLine(string.Create(CultureInfo.InvariantCulture, $"S37-REPORT definition=S36Containers separated=1 legacy=2 frozen=1 values={tally.Positions} differences={tally.Differences}"));
    }
}
