using System.Globalization;
using SuffixTree.Esa.Tests.S3.CollectionQueries;
using SuffixTree.Esa.Tests.S3.Strands;
using SuffixTree.Esa.Tests.TestSupport;
using ProductMatch = SuffixTree.Esa.StrandMatch;

namespace SuffixTree.Esa.Tests.S3.Chaining;

/// <summary>
/// S3.9 (chaining), rows R2 - R6 and R8: the clusters of <see cref="MatchChaining"/> equal the recorded <c>mgaps</c> output (200 of 200 rows, every field of every line, three sources of anchors, both models), the Genomics nucmer pipeline
/// (<c>FindSyntenicBlocks</c> on 10^4 generated multi-reference cases, the private clusterer on 10^4 cases built to sit on the boundaries of the conditions), the recorded nucmer deltas and the anchors of the collection walk; the order is the mgaps order
/// and any permutation of the input gives the same output.
/// </summary>
[TestFixture]
public class MatchChainingTests
{
    private static string MatchesOf(ChainCluster c) => string.Join(' ', c.Matches.Select(m => $"({m.ReferenceOffset + 1},{m.QueryOffset + 1},{m.Length}|{m.Overlap}|{m.ReferenceGap}|{m.QueryGap})"));

    private static string MatchesOf(RecordedCluster r)
        => string.Join(' ', r.Lines.Select(l => $"({l.Match.Reference},{l.Match.Query},{l.Match.Length}|{-(l.Overlap ?? 0)}|{l.ReferenceGap ?? 0}|{l.QueryGap ?? 0})"));

    private static IReadOnlyList<(string Name, List<Anchor> Anchors)> Sources(MgapsRow row)
    {
        string reference = row.References[0].Sequence, query = row.Queries[0].Sequence;
        int l = row.Args.MinMatch;
        Strand Of(OracleStrand s) => s == OracleStrand.Reverse ? Strand.Reverse : Strand.Forward;
        var result = new List<(string, List<Anchor>)>
        {
            ("definition", [.. MummerReplay.ByDefinition(row).Select(m => new Anchor(0, m.TextStart, m.QueryStart, m.Length, Of(m.Strand)))]),
            ("twin", [.. MummerReplay.ByTwin(row).Select(m => new Anchor(0, m.TextStart, m.QueryStart, m.Length, Of(m.Strand)))]),
        };
        using (EsaSuffixTree tree = StrandSupport.Memory(reference))
        {
            IReadOnlyList<ProductMatch> walk = row.Mode switch
            {
                "-maxmatch" => tree.FindMaximalExactMatches(query, l, StrandMode.Both, StrandAlphabet.Dna),
                "-mum" => tree.FindMaximalUniqueMatches(query, l, StrandMode.Both, StrandAlphabet.Dna, MumUniqueness.Both),
                _ => tree.FindMaximalUniqueMatches(query, l, StrandMode.Both, StrandAlphabet.Dna, MumUniqueness.Reference),
            };
            result.Add(("tree-walk", [.. walk.Select(m => Anchor.Of(0, m))]));
        }

        using (MemoryCollection collection = MemoryCollection.Of([reference], '#'))
        {
            var anchors = new List<Anchor>();
            var sink = new AnchorSink(anchors);
            if (row.Mode == "-maxmatch") collection.Index.FindMaximalExactMatches(query, l, StrandMode.Both, StrandAlphabet.Dna, ref sink);
            else collection.Index.FindMaximalUniqueMatches(query, l, StrandMode.Both, StrandAlphabet.Dna, row.Mode == "-mum" ? MumUniqueness.Both : MumUniqueness.Reference, ref sink);
            result.Add(("collection-walk", anchors));
        }

        return result;
    }

    [Test]
    public void MgapsCorpus_200Of200_ClusterExtentsAndMatches_Equal()
    {
        var failures = new List<string>();
        var rowsEqual = new Dictionary<string, int>();
        var perMode = new Dictionary<string, int>();
        int rows = 0, clusters = 0, lines = 0, trimmedLines = 0, reverseRows = 0, rowsWithTrimmed = 0, forward = 0, reverse = 0;
        foreach (MgapsRow row in MummerCorpus.ReadMgaps())
        {
            rows++;
            perMode[row.Mode] = perMode.GetValueOrDefault(row.Mode) + 1;
            int length = row.Queries[0].Sequence.Length;
            var options = new ChainOptions(row.Args.MinCluster, row.Args.MaxGap, row.Args.DiagonalFactor, row.Args.DiagonalDifference);
            clusters += row.Clusters.Count;
            lines += row.Clusters.Sum(c => c.Lines.Count);
            int trimmed = row.Clusters.Sum(c => c.Lines.Count(x => x.Overlap is not null));
            trimmedLines += trimmed;
            if (trimmed > 0) rowsWithTrimmed++;
            if (row.ReverseSet.Count > 0) reverseRows++;
            forward += row.ForwardSet.Count;
            reverse += row.ReverseSet.Count;
            foreach ((string name, List<Anchor> anchors) in Sources(row))
            {
                for (int model = 0; model < 2; model++)
                {
                    IReadOnlyList<ChainCluster> got = model == 0
                        ? MatchChaining.Cluster(anchors, options)
                        : MatchChaining.ClusterPooled(anchors, [row.References[0].Sequence.Length], options);
                    string key = name + (model == 0 ? "/per-document" : "/pooled");
                    string? failure = Compare(row, length, got);
                    if (failure is null) rowsEqual[key] = rowsEqual.GetValueOrDefault(key) + 1;
                    else failures.Add($"row {row.Index} {row.Mode} {key}: {failure}");
                }
            }
        }

        foreach ((string key, int equal) in rowsEqual.OrderBy(k => k.Key, StringComparer.Ordinal))
            S39Report.Print("R2", $"source={key} rowsEqual={equal} of {rows} clusters={clusters} lines={lines} trimmedLines={trimmedLines} tolerance=none");
        S39Report.Print("R2", $"rows={rows} modes={string.Join(',', perMode.OrderBy(k => k.Key, StringComparer.Ordinal).Select(k => $"{k.Key}:{k.Value}"))} clusters={clusters} lines={lines} trimmedLines={trimmedLines} forwardMatches={forward} reverseMatches={reverse} rowsWithReverse={reverseRows} rowsWithTrimmedLines={rowsWithTrimmed}");
        Assert.That(failures, Is.Empty, string.Join("\n", failures.Take(5)));
        Assert.That((rows, clusters, lines, trimmedLines, forward, reverse, reverseRows), Is.EqualTo((200, 491, 2423, 147, 2030, 1055, 140)));
        Assert.That(perMode, Is.EquivalentTo(new Dictionary<string, int> { ["-maxmatch"] = 70, ["-mum"] = 64, ["-mumreference"] = 66 }));
        Assert.That(rowsEqual.Values, Is.All.EqualTo(200));
        Assert.That(rowsEqual, Has.Count.EqualTo(8));
    }

    private static string? Compare(MgapsRow row, int queryLength, IReadOnlyList<ChainCluster> got)
    {
        if (got.Count != row.Clusters.Count) return $"{got.Count} clusters, recorded {row.Clusters.Count}";
        for (int i = 0; i < got.Count; i++)
        {
            ChainCluster c = got[i];
            RecordedCluster r = row.Clusters[i];
            if ((c.Strand == Strand.Reverse) != r.Reverse || c.DocumentId != 0) return $"cluster {i}: strand or document";
            if (c.Matches.Count != r.Lines.Count) return $"cluster {i}: {c.Matches.Count} lines, recorded {r.Lines.Count}";
            if (MatchesOf(c) != MatchesOf(r)) return $"cluster {i}: lines\n got {MatchesOf(c)}\nwant {MatchesOf(r)}";
            if (c.ReferenceStart != r.ReferenceStart || c.ReferenceEnd - 1 != r.ReferenceEnd) return $"cluster {i}: reference extent [{c.ReferenceStart},{c.ReferenceEnd}) recorded [{r.ReferenceStart},{r.ReferenceEnd}]";
            if (c.ForwardQueryStart(queryLength) != r.QueryStart || c.ForwardQueryEnd(queryLength) - 1 != r.QueryEnd) return $"cluster {i}: query extent [{c.ForwardQueryStart(queryLength)},{c.ForwardQueryEnd(queryLength)}) recorded [{r.QueryStart},{r.QueryEnd}]";
        }

        return null;
    }

    [Test]
    public void AgainstFindSyntenicBlocks_On10000GeneratedCases()
    {
        const int cases = 10_000;
        var perFamily = new int[SequenceCase.FamilyCount];
        int judged = 0, differences = 0, firstEmpty = 0, firstEmptyDifferences = 0, firstEmptyRefused = 0, withClusters = 0, severalDocuments = 0, modelsDiffer = 0;
        long anchorTotal = 0, clusterTotal = 0, matchTotal = 0;
        string? first = null;
        for (long i = 0; i < cases; i++)
        {
            SequenceCase c = SequenceCase.Of(S3Seeds.Default, i);
            perFamily[i % SequenceCase.FamilyCount]++;
            List<Anchor> anchors = GenomicsOracle.Anchors(c.References, c.Query, c.Kmer, c.UniqueInBoth);
            var options = new ChainOptions(c.MinCluster, c.MaxGap, c.Factor, c.DiagonalDifference);
            long[] lengths = [.. c.References.Select(r => (long)r.Length)];
            IReadOnlyList<ChainCluster> pooled;
            try
            {
                pooled = MatchChaining.ClusterPooled(anchors, lengths, options);
            }
            catch (ArgumentException) when (c.FirstEmpty)
            {
                // a leading empty reference gives two equal starts to the pooled text of Genomics, so its RecordOf (and the anchors it reports) name the empty document: the anchors do not lie inside their document, the product refuses them. Counted apart, as registered.
                firstEmpty++;
                firstEmptyDifferences++;
                firstEmptyRefused++;
                continue;
            }

            string[] wantBlocks = GenomicsOracle.SyntenicBlocks(c.References, c.Query, c.MinCluster, c.Kmer, c.MaxGap, c.Factor, c.DiagonalDifference, c.UniqueInBoth);
            string[] gotBlocks = GenomicsOracle.BlocksOf(pooled, c.Query.Length);
            string[] wantClusters = ChainKit.OracleLines(GenomicsOracle.NucmerClusters(c.References, c.Query, c.MinCluster, c.Kmer, c.MaxGap, c.Factor, c.DiagonalDifference, c.UniqueInBoth));
            string[] gotClusters = ChainKit.OracleLines(pooled);
            bool equal = gotBlocks.SequenceEqual(wantBlocks, StringComparer.Ordinal) && gotClusters.SequenceEqual(wantClusters, StringComparer.Ordinal);
            if (c.FirstEmpty)
            {
                firstEmpty++;
                if (!equal) firstEmptyDifferences++;
            }
            else
            {
                judged++;
                if (!equal)
                {
                    differences++;
                    first ??= $"case {c.Family}#{c.Index}: refs=[{string.Join('|', c.References)}] query={c.Query} kmer={c.Kmer} c={c.MinCluster} g={c.MaxGap} D={c.DiagonalDifference} d={c.Factor.ToString(CultureInfo.InvariantCulture)} both={c.UniqueInBoth}\n got {string.Join(" ; ", gotBlocks)}\nwant {string.Join(" ; ", wantBlocks)}";
                }
            }

            anchorTotal += anchors.Count;
            clusterTotal += pooled.Count;
            matchTotal += pooled.Sum(x => x.Matches.Count);
            if (pooled.Count > 0) withClusters++;
            if (pooled.Select(x => x.DocumentId).Distinct().Count() > 1) severalDocuments++;
            if (!ChainKit.OracleLines(MatchChaining.Cluster(anchors, options)).SequenceEqual(gotClusters, StringComparer.Ordinal)) modelsDiffer++;
        }

        S39Report.Print("R3", $"cases={cases} judged={judged} differences={differences} firstEmptyCases={firstEmpty} firstEmptyDifferences={firstEmptyDifferences} firstEmptyRefusedByTheProduct={firstEmptyRefused} anchors={anchorTotal} clusters={clusterTotal} matches={matchTotal} casesWithClusters={withClusters} casesWithSeveralDocuments={severalDocuments} casesWherePerDocumentAndPooledDiffer={modelsDiffer}");
        S39Report.Print("R3", "families=" + string.Join(',', perFamily.Select((n, f) => $"{SequenceCase.FamilyName(f)}:{n}")));
        Assert.That(differences, Is.Zero, first);
        Assert.That(perFamily, Is.All.GreaterThanOrEqualTo(500));
        Assert.That(firstEmpty, Is.GreaterThanOrEqualTo(200));
        Assert.That(withClusters, Is.GreaterThan(cases / 4));
    }

    [Test]
    public void ConstructedAnchors_EqualTheGenomicsClusterer_On10000Cases()
    {
        const int cases = 10_000;
        var perFamily = new int[AnchorCase.FamilyCount];
        int differences = 0, withClusters = 0, trimmedCases = 0;
        string? first = null;
        long anchorTotal = 0, clusterTotal = 0;
        for (long i = 0; i < cases; i++)
        {
            AnchorCase c = AnchorCase.Of(S3Seeds.Default, i);
            perFamily[i % AnchorCase.FamilyCount]++;
            IReadOnlyList<ChainCluster> perDocument = MatchChaining.Cluster(c.Anchors, c.Options);
            IReadOnlyList<ChainCluster> pooled = MatchChaining.ClusterPooled(c.Anchors, c.Lengths, c.Options);
            string[] wantDocument = ChainKit.OracleLines(GenomicsOracle.PerDocument(c.Anchors, c.Options));
            string[] wantPooled = ChainKit.OracleLines(GenomicsOracle.Pooled(c.Anchors, c.Lengths, c.Options));
            bool streamEqual = ChainKit.OracleLines(ChainKit.Stream(c.Anchors.ToArray(), c.Options)).SequenceEqual(wantDocument, StringComparer.Ordinal)
                && ChainKit.OracleLines(ChainKit.Stream(c.Anchors.ToArray(), c.Options, c.Lengths)).SequenceEqual(wantPooled, StringComparer.Ordinal);
            if (!ChainKit.OracleLines(perDocument).SequenceEqual(wantDocument, StringComparer.Ordinal) || !ChainKit.OracleLines(pooled).SequenceEqual(wantPooled, StringComparer.Ordinal) || !streamEqual)
            {
                differences++;
                first ??= $"case {c.Family}#{c.Index} options c={c.Options.MinClusterLength} g={c.Options.MaxGap} D={c.Options.DiagonalDifference} d={c.Options.DiagonalFactor.ToString(CultureInfo.InvariantCulture)} lengths=[{string.Join(',', c.Lengths)}]\nanchors {string.Join(' ', c.Anchors.Select(a => $"({a.DocumentId},{a.ReferenceOffset},{a.QueryOffset},{a.Length},{a.Strand})"))}\n document got {string.Join(" ; ", ChainKit.OracleLines(perDocument))}\n document want {string.Join(" ; ", wantDocument)}\n pooled got {string.Join(" ; ", ChainKit.OracleLines(pooled))}\n pooled want {string.Join(" ; ", wantPooled)}";
            }

            anchorTotal += c.Anchors.Count;
            clusterTotal += perDocument.Count + pooled.Count;
            if (perDocument.Count > 0) withClusters++;
            if (perDocument.Any(x => x.Matches.Any(m => m.Overlap > 0))) trimmedCases++;
        }

        S39Report.Print("R4", $"cases={cases} differences={differences} anchors={anchorTotal} clusters={clusterTotal} casesWithClusters={withClusters} casesWithTrimmedMatches={trimmedCases}");
        S39Report.Print("R4", "families=" + string.Join(',', perFamily.Select((n, f) => $"{AnchorCase.FamilyName(f)}:{n}")));
        Assert.That(differences, Is.Zero, first);
        Assert.That(perFamily, Is.All.GreaterThanOrEqualTo(300));
        Assert.That(withClusters, Is.GreaterThan(cases / 4));
        Assert.That(trimmedCases, Is.GreaterThan(300));
    }

    [Test]
    public void NucoptsAnchors_AreChainedLikeTheRecordedDelta_Seeding()
    {
        int alignments = 0, explained = 0, rowsWithAlignments = 0, wholeMatch = 0, wholeCluster = 0, orphanClusters = 0, exactExtents = 0, noExtendAlignments = 0;
        var unexplained = new List<string>();
        foreach (NucoptsRow row in MummerCorpus.ReadNucopts())
        {
            NucoptsAnchors set = NucoptsAnchors.Of(row);
            var options = new ChainOptions(set.MinCluster, set.MaxGap, set.DiagonalFactor, set.DiagonalDifference);
            var clusters = new Dictionary<string, IReadOnlyList<ChainCluster>>(StringComparer.Ordinal);
            foreach ((string query, List<Anchor> anchors) in set.AnchorsByQuery)
                clusters[query] = MatchChaining.ClusterPooled(anchors, set.Lengths, options);

            int rowAlignments = 0, rowExplained = 0, rowWholeMatch = 0, rowWholeCluster = 0, rowExact = 0;
            var met = new HashSet<ChainCluster>();
            foreach (DeltaAlignment a in row.Alignments)
            {
                rowAlignments++;
                int document = row.References.ToList().FindIndex(r => r.Name == a.Reference);
                long r0 = Math.Min(a.ReferenceStart, a.ReferenceEnd) - 1, r1 = Math.Max(a.ReferenceStart, a.ReferenceEnd);
                long q0 = Math.Min(a.QueryStart, a.QueryEnd) - 1, q1 = Math.Max(a.QueryStart, a.QueryEnd);
                long length = set.QueryLengths[a.Query];
                bool any = false, whole = false, wholeAll = false, exact = false;
                foreach (ChainCluster c in clusters.GetValueOrDefault(a.Query) ?? [])
                {
                    if (c.DocumentId != document || (c.Strand == Strand.Reverse) != a.Reverse) continue;
                    long cq0 = c.ForwardQueryStart(length), cq1 = c.ForwardQueryEnd(length);
                    if (c.Matches.Any(m => Meets(m.ReferenceOffset, m.ReferenceOffset + m.Length, r0, r1) && Meets(Forward(c, m, length).Start, Forward(c, m, length).End, q0, q1))) { any = true; met.Add(c); }
                    if (c.Matches.Any(m => m.ReferenceOffset >= r0 && m.ReferenceOffset + m.Length <= r1 && Forward(c, m, length).Start >= q0 && Forward(c, m, length).End <= q1)) whole = true;
                    if (c.ReferenceStart >= r0 && c.ReferenceEnd <= r1 && cq0 >= q0 && cq1 <= q1) wholeAll = true;
                    if (c.ReferenceStart == r0 && c.ReferenceEnd == r1 && cq0 == q0 && cq1 == q1) exact = true;
                }

                if (any) rowExplained++;
                else unexplained.Add($"row {row.Index}: {a}");
                if (whole) rowWholeMatch++;
                if (wholeAll) rowWholeCluster++;
                if (exact) rowExact++;
            }

            int orphans = clusters.Values.SelectMany(l => l).Count(c => !met.Contains(c));
            alignments += rowAlignments;
            explained += rowExplained;
            wholeMatch += rowWholeMatch;
            wholeCluster += rowWholeCluster;
            orphanClusters += orphans;
            if (rowAlignments > 0) rowsWithAlignments++;
            if (set.NoExtend)
            {
                noExtendAlignments += rowAlignments;
                exactExtents += rowExact;
            }

            S39Report.Print("R5", $"nucopts={row.Index} mode={row.Mode} strand={(row.Strand.Length == 0 ? "both" : row.Strand)} c={set.MinCluster} g={set.MaxGap} D={set.DiagonalDifference} d={set.DiagonalFactor.ToString(CultureInfo.InvariantCulture)} anchors={set.Anchors} clusters={clusters.Values.Sum(l => l.Count)} alignments={rowAlignments} explained={rowExplained} containWholeMatch={rowWholeMatch} containWholeCluster={rowWholeCluster} clustersMeetingNoAlignment={orphans} noExtend={set.NoExtend} extentsEqual={rowExact}");
        }

        S39Report.Print("R5", $"rowsWithAlignments={rowsWithAlignments} alignments={alignments} explained={explained} containWholeMatch={wholeMatch} containWholeCluster={wholeCluster} clustersMeetingNoAlignment={orphanClusters} noExtendAlignments={noExtendAlignments} noExtendExtentsEqual={exactExtents}");
        Assert.That(unexplained, Is.Empty, string.Join("\n", unexplained.Take(5)));
        Assert.That((rowsWithAlignments, alignments, explained), Is.EqualTo((49, 224, 224)));
    }

    private static bool Meets(long a0, long a1, long b0, long b1) => a0 < b1 && b0 < a1;

    private static (long Start, long End) Forward(ChainCluster c, ChainMatch m, long queryLength)
        => c.Strand == Strand.Reverse ? (queryLength - (m.QueryOffset + m.Length), queryLength - m.QueryOffset) : (m.QueryOffset, m.QueryOffset + m.Length);

    private const int MaxAnchorsPerCase = 1500;

    [Test]
    public void AnchorsOfTheCollectionWalk_ChainLikeFindSyntenicBlocks()
    {
        const int wanted = 1500;
        int cases = 0, differences = 0, anchorSetsEqual = 0, maxMatchCases = 0, withClusters = 0, skippedForCost = 0;
        string? first = null;
        long i = -1;
        while (cases < wanted)
        {
            i++;
            SequenceCase c = SequenceCase.Of(S3Seeds.Exhaustive, i, acgtOnly: true);
            if (c.FirstEmpty || c.References.Any(r => r.Length == 0)) continue;
            bool maxMatch = i % 3 == 0;
            var options = new ChainOptions(c.MinCluster, c.MaxGap, c.Factor, c.DiagonalDifference);
            long[] lengths = [.. c.References.Select(r => (long)r.Length)];
            using MemoryCollection collection = MemoryCollection.Of(c.References, '#');
            var anchors = new List<Anchor>();
            var sink = new AnchorSink(anchors);
            if (maxMatch) collection.Index.FindMaximalExactMatches(c.Query, c.Kmer, StrandMode.Both, StrandAlphabet.Dna, ref sink);
            else collection.Index.FindMaximalUniqueMatches(c.Query, c.Kmer, StrandMode.Both, StrandAlphabet.Dna, c.UniqueInBoth ? MumUniqueness.Both : MumUniqueness.Reference, ref sink);
            if (anchors.Count > MaxAnchorsPerCase)
            {
                // the clustering of mgaps is quadratic in a set of joined anchors and repeated for every chain taken (a MEM of 3 letters over 1,400 x 2,000 letters is 45,000 anchors): the cases whose walk gives more than 1,500 anchors are left out, counted
                skippedForCost++;
                continue;
            }

            cases++;
            IReadOnlyList<ChainCluster> got = MatchChaining.ClusterPooled(anchors, lengths, options);
            string[] gotLines = ChainKit.OracleLines(got);
            string[] wantLines = maxMatch
                ? ChainKit.OracleLines(GenomicsOracle.NucmerClusters(c.References, c.Query, c.MinCluster, c.Kmer, c.MaxGap, c.Factor, c.DiagonalDifference, false, maxMatch: true))
                : ChainKit.OracleLines(GenomicsOracle.NucmerClusters(c.References, c.Query, c.MinCluster, c.Kmer, c.MaxGap, c.Factor, c.DiagonalDifference, c.UniqueInBoth));
            if (!maxMatch)
            {
                string[] gotBlocks = GenomicsOracle.BlocksOf(got, c.Query.Length);
                string[] wantBlocks = GenomicsOracle.SyntenicBlocks(c.References, c.Query, c.MinCluster, c.Kmer, c.MaxGap, c.Factor, c.DiagonalDifference, c.UniqueInBoth);
                if (!gotBlocks.SequenceEqual(wantBlocks, StringComparer.Ordinal)) wantLines = [.. wantLines, "blocks differ: " + string.Join(" ; ", wantBlocks)];
            }
            else
            {
                maxMatchCases++;
            }

            if (!gotLines.SequenceEqual(wantLines, StringComparer.Ordinal))
            {
                differences++;
                first ??= $"case {c.Family}#{c.Index} maxMatch={maxMatch}\n got {string.Join(" ; ", gotLines)}\nwant {string.Join(" ; ", wantLines)}";
            }

            var genomics = GenomicsOracle.Anchors(c.References, c.Query, c.Kmer, c.UniqueInBoth && !maxMatch, maxMatch);
            if (SameAnchorSet(genomics, anchors)) anchorSetsEqual++;
            if (got.Count > 0) withClusters++;
        }

        S39Report.Print("R6", $"cases={cases} differences={differences} maxMatchCases={maxMatchCases} casesWithClusters={withClusters} anchorSetsEqualToFindNucmerAnchors={anchorSetsEqual} casesLeftOutForMoreThan{MaxAnchorsPerCase}Anchors={skippedForCost}");
        Assert.That(differences, Is.Zero, first);
        Assert.That(cases, Is.EqualTo(wanted));
        Assert.That(withClusters, Is.GreaterThan(wanted / 4));
    }

    private static (Strand, long, long, long, long) Key(Anchor a) => (a.Strand, a.DocumentId, a.ReferenceOffset, a.QueryOffset, a.Length);

    private static bool SameAnchorSet(IReadOnlyCollection<Anchor> left, IReadOnlyCollection<Anchor> right)
        => left.Count == right.Count && left.Select(Key).Order().SequenceEqual(right.Select(Key).Order());

    [Test]
    public void OutputOrder_IsTheMgapsOrder()
    {
        // two documents, both strands, given in an order that is not the output order: the forward strand first, the documents ascending, in a group the order of the roots of the union-find (the Genomics order)
        var anchors = new List<Anchor>
        {
            ChainKit.A(1, 100, 0, 40, Strand.Reverse), ChainKit.A(1, 150, 60, 40, Strand.Forward), ChainKit.A(0, 100, 0, 40, Strand.Forward), ChainKit.A(0, 300, 400, 40, Strand.Forward),
            ChainKit.A(0, 145, 50, 40, Strand.Forward), ChainKit.A(0, 100, 0, 40, Strand.Reverse), ChainKit.A(0, 345, 450, 40, Strand.Forward), ChainKit.A(1, 100, 100, 40, Strand.Forward),
        };
        ChainOptions options = ChainKit.Options(minCluster: 1);
        IReadOnlyList<ChainCluster> got = MatchChaining.Cluster(anchors, options);
        Assert.That(ChainKit.OracleLines(got), Is.EqualTo(ChainKit.OracleLines(GenomicsOracle.PerDocument(anchors, options))));
        Assert.That(got.Select(c => (c.Strand, c.DocumentId)), Is.Ordered, "the strand first, then the document");
        Assert.That(got.Select(c => c.Strand), Is.EqualTo(got.Select(c => c.Strand).OrderBy(s => s)));
        Assert.That(got.Count(c => c.Strand == Strand.Forward && c.DocumentId == 0), Is.EqualTo(2));
    }

    [Test]
    public void AnyPermutationOfTheInput_GivesTheSameOutput()
    {
        int inputs = 0, permutations = 0;
        long i = -1;
        while (inputs < 500)
        {
            i++;
            AnchorCase c = AnchorCase.Of(S3Seeds.Default, i * 7);
            if (c.Anchors.Count < 2) continue;
            inputs++;
            string[] expected = ChainKit.Lines(MatchChaining.Cluster(c.Anchors, c.Options));
            string[] expectedPooled = ChainKit.Lines(MatchChaining.ClusterPooled(c.Anchors, c.Lengths, c.Options));
            SplitMix64 rng = S3Random.For(S3Seeds.Default, 8, 0, (ulong)i);
            for (int p = 0; p < 10; p++)
            {
                Anchor[] copy = [.. c.Anchors];
                switch (p)
                {
                    case 0: Array.Reverse(copy); break;
                    case 1: Array.Sort(copy, (x, y) => (x.DocumentId, x.Strand, x.QueryOffset, x.ReferenceOffset).CompareTo((y.DocumentId, y.Strand, y.QueryOffset, y.ReferenceOffset))); break;
                    default:
                        for (int k = copy.Length - 1; k > 0; k--)
                        {
                            int j = rng.NextInt(k + 1);
                            (copy[k], copy[j]) = (copy[j], copy[k]);
                        }

                        break;
                }

                Assert.That(ChainKit.Lines(MatchChaining.Cluster(copy, c.Options)), Is.EqualTo(expected), $"{c.Family}#{c.Index} permutation {p}");
                Assert.That(ChainKit.Lines(MatchChaining.ClusterPooled(copy, c.Lengths, c.Options)), Is.EqualTo(expectedPooled), $"{c.Family}#{c.Index} permutation {p} pooled");
                permutations++;
            }
        }

        S39Report.Print("R8", $"inputs={inputs} permutations={permutations} differences=0");
    }

    [Test]
    public void EqualAnchorsAndEqualStartPairs_InAnyPosition_GiveTheSameOutput()
    {
        // equal (query start, reference start) with different lengths, and exact duplicates, in every order of three
        Anchor[] set = [ChainKit.A(0, 100, 50, 30), ChainKit.A(0, 100, 50, 45), ChainKit.A(0, 100, 50, 30), ChainKit.A(0, 160, 120, 40)];
        ChainOptions options = ChainKit.Options(minCluster: 1);
        string[] expected = ChainKit.Lines(MatchChaining.Cluster(set, options));
        foreach (int[] order in Permutations(4))
            Assert.That(ChainKit.Lines(MatchChaining.Cluster(order.Select(k => set[k]).ToArray(), options)), Is.EqualTo(expected), string.Join(',', order));
    }

    private static IEnumerable<int[]> Permutations(int n)
    {
        int[] a = [.. Enumerable.Range(0, n)];
        return Recurse(a, 0);

        static IEnumerable<int[]> Recurse(int[] a, int k)
        {
            if (k == a.Length) { yield return [.. a]; yield break; }
            for (int i = k; i < a.Length; i++)
            {
                (a[k], a[i]) = (a[i], a[k]);
                foreach (int[] p in Recurse(a, k + 1)) yield return p;
                (a[k], a[i]) = (a[i], a[k]);
            }
        }
    }

    [Test]
    public void FourThreads_GiveTheSameOutputAsOne()
    {
        AnchorCase c = AnchorCase.Of(S3Seeds.Default, 12 * AnchorCase.FamilyCount + 8);
        string[] expected = ChainKit.Lines(MatchChaining.Cluster(c.Anchors, c.Options));
        var results = new string[4][];
        Parallel.For(0, 4, new ParallelOptions { MaxDegreeOfParallelism = 4 }, t =>
        {
            string[] last = [];
            for (int k = 0; k < 200; k++) last = ChainKit.Lines(MatchChaining.Cluster(c.Anchors, c.Options));
            results[t] = last;
        });
        foreach (string[] r in results) Assert.That(r, Is.EqualTo(expected));
    }

    [Test]
    public void TheStreamingAndTheMaterialisedForms_AreTheSame()
    {
        for (long i = 0; i < 400; i++)
        {
            AnchorCase c = AnchorCase.Of(S3Seeds.Default, i);
            string[] materialised = ChainKit.OracleLines(MatchChaining.Cluster(c.Anchors, c.Options));
            string[] streamed = ChainKit.OracleLines(ChainKit.Stream(c.Anchors.ToArray(), c.Options));
            Assert.That(streamed, Is.EqualTo(materialised), $"{c.Family}#{c.Index}");
            string[] pooledMaterialised = ChainKit.OracleLines(MatchChaining.ClusterPooled(c.Anchors, c.Lengths, c.Options));
            Assert.That(ChainKit.OracleLines(ChainKit.Stream(c.Anchors.ToArray(), c.Options, c.Lengths)), Is.EqualTo(pooledMaterialised), $"{c.Family}#{c.Index} pooled");
        }
    }
}

/// <summary>The anchors of a nucopts row, as <c>NucoptsSeeding</c> builds them (the pooled references with a separator, X and N for the letters that never match, the mode and the strand of the row, the definition-level code) but as product anchors, with the row's options.</summary>
internal sealed class NucoptsAnchors
{
    private NucoptsAnchors() { }

    internal int MinCluster { get; private init; }

    internal int MaxGap { get; private init; }

    internal int DiagonalDifference { get; private init; }

    internal double DiagonalFactor { get; private init; }

    internal bool NoExtend { get; private init; }

    internal int Anchors { get; private init; }

    internal long[] Lengths { get; private init; } = [];

    internal Dictionary<string, long> QueryLengths { get; } = new(StringComparer.Ordinal);

    internal List<(string Query, List<Anchor> Anchors)> AnchorsByQuery { get; } = [];

    private static string Fold(string s, char other) => new([.. s.Select(char.ToUpperInvariant).Select(c => c is 'A' or 'C' or 'G' or 'T' ? c : other)]);

    private static int Int(NucoptsRow row, string key, int fallback) => row.Options.TryGetValue(key, out string? v) ? int.Parse(v, CultureInfo.InvariantCulture) : fallback;

    internal static NucoptsAnchors Of(NucoptsRow row)
    {
        CollectionLayout pooled = CollectionsByDefinition.Build([.. row.References.Select(r => Fold(r.Sequence, 'X'))], '#');
        OracleStrandMode mode = row.Strand switch { "f" => OracleStrandMode.Forward, "r" => OracleStrandMode.Reverse, _ => OracleStrandMode.Both };
        var result = new NucoptsAnchors
        {
            MinCluster = Int(row, "minCluster", 65),
            MaxGap = Int(row, "maxGap", 90),
            DiagonalDifference = Int(row, "diagDiff", 5),
            DiagonalFactor = row.Options.TryGetValue("diagFactor", out string? f) ? double.Parse(f, CultureInfo.InvariantCulture) : 0.12,
            NoExtend = row.Options.TryGetValue("extend", out string? e) && e.Equals("False", StringComparison.OrdinalIgnoreCase),
            Lengths = [.. pooled.Lengths.Select(l => (long)l)],
        };
        int anchors = 0;
        foreach (MummerRecord q in row.Queries)
        {
            string query = Fold(q.Sequence, 'N');
            IReadOnlyList<S3.StrandMatch> matches = row.Mode switch
            {
                "maxmatch" => StrandsByDefinition.Mems(pooled.Text, query, row.MinMatch, mode, OracleAlphabet.Dna),
                "mum" => StrandsByDefinition.Mums(pooled.Text, query, row.MinMatch, MumUniqueness.Both, mode, OracleAlphabet.Dna),
                _ => StrandsByDefinition.Mums(pooled.Text, query, row.MinMatch, MumUniqueness.Reference, mode, OracleAlphabet.Dna),
            };
            var list = new List<Anchor>();
            foreach (S3.StrandMatch m in matches)
            {
                if (!CollectionsByDefinition.TryDocumentOf(pooled, m.TextStart, out int d, out long o)) continue;
                list.Add(new Anchor(d, o, m.QueryStart, m.Length, m.Strand == OracleStrand.Reverse ? Strand.Reverse : Strand.Forward));
            }

            result.AnchorsByQuery.Add((q.Name, list));
            result.QueryLengths[q.Name] = q.Sequence.Length;
            anchors += list.Count;
        }

        return new NucoptsAnchors
        {
            MinCluster = result.MinCluster,
            MaxGap = result.MaxGap,
            DiagonalDifference = result.DiagonalDifference,
            DiagonalFactor = result.DiagonalFactor,
            NoExtend = result.NoExtend,
            Lengths = result.Lengths,
            Anchors = anchors,
        }.WithQueries(result);
    }

    private NucoptsAnchors WithQueries(NucoptsAnchors from)
    {
        AnchorsByQuery.AddRange(from.AnchorsByQuery);
        foreach ((string key, long value) in from.QueryLengths) QueryLengths[key] = value;
        return this;
    }
}
