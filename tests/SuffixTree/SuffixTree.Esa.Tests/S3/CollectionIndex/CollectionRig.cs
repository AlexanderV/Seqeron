using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.Ingest;
using SuffixTree.Esa.Tests.S3.Collections;
using SuffixTree.Esa.Tests.S3.Ms;
using SuffixTree.Esa.Tests.S3.Seeds;
using SuffixTree.Esa.Tests.S3.Strands;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.CollectionQueries;

/// <summary>
/// A <see cref="CollectionIndex"/> over an in-memory tree of the separated (or separator-free) text of the oracle's layout and the in-memory record table of S3.6 (<see cref="MemoryDocumentMap"/>), so that 10^5 collections need no container;
/// the same checks run over opened containers for a smaller number of them (<see cref="ContainerCollection"/>).
/// </summary>
internal sealed class MemoryCollection : IDisposable
{
    private readonly MemoryDocumentMap _map;

    private MemoryCollection(CollectionLayout layout, EsaSuffixTree tree, MemoryDocumentMap map, CollectionIndex index)
    {
        Layout = layout;
        Tree = tree;
        _map = map;
        Index = index;
    }

    internal CollectionLayout Layout { get; }

    internal EsaSuffixTree Tree { get; }

    internal CollectionIndex Index { get; }

    internal static MemoryCollection Of(IReadOnlyList<string> documents, char? separator, long budget = CollectionIndex.DefaultCountingBudgetBytes)
    {
        CollectionLayout layout = CollectionsByDefinition.Build(documents, separator);
        EsaSuffixTree tree = EsaSuffixTree.Build(layout.Text);
        var map = new MemoryDocumentMap(tree, layout);
        return new MemoryCollection(layout, tree, map, new CollectionIndex(tree, map.Map, budget));
    }

    public void Dispose()
    {
        Tree.Dispose();
        _map.Dispose();
    }
}

/// <summary>A <see cref="CollectionIndex"/> over a container that the head's builder wrote from the documents as FASTA (separated, or legacy when the separator is null).</summary>
internal sealed class ContainerCollection : IDisposable
{
    private ContainerCollection(CollectionLayout layout, EsaSuffixTree tree, CollectionIndex index)
    {
        Layout = layout;
        Tree = tree;
        Index = index;
    }

    internal CollectionLayout Layout { get; }

    internal EsaSuffixTree Tree { get; }

    internal CollectionIndex Index { get; }

    /// <summary>The container of the documents (the builder's tiny parameters rotate with <paramref name="v"/>), opened at the Structure level.</summary>
    internal static ContainerCollection Of(TempDir dir, IReadOnlyList<string> documents, char? separator, int v, string tag, bool psi = true)
    {
        IngestBuild.Built built = CollectionSupport.Build(dir, documents, separator, table: true, psi: psi, v: v, tag: tag);
        EsaSuffixTree tree = CollectionSupport.Open(built.Target);
        return new ContainerCollection(CollectionsByDefinition.Build(documents, separator), tree, CollectionIndex.Open(tree));
    }

    /// <summary>Wraps a container that was built elsewhere (the frozen S2 builder, a probe).</summary>
    internal static ContainerCollection OfFile(string path, IReadOnlyList<string> documents, char? separator)
    {
        EsaSuffixTree tree = CollectionSupport.Open(path);
        return new ContainerCollection(CollectionsByDefinition.Build(documents, separator), tree, CollectionIndex.Open(tree));
    }

    public void Dispose() => Tree.Dispose();
}

/// <summary>Keeps the collection matches in a list.</summary>
internal readonly struct MatchListSink(List<CollectionMatch> list) : ICollectionMatchSink
{
    internal List<CollectionMatch> List => list;

    public void Add(in CollectionMatch match) => list.Add(match);
}

/// <summary>Counts what a walk produces, so that the work is not removed and a test sees the events.</summary>
internal struct MatchCountSink : ICollectionMatchSink
{
    internal long Matches;
    internal long Sum;

    public void Add(in CollectionMatch match)
    {
        Matches++;
        Sum += match.Length + match.Document + match.Offset;
    }
}

/// <summary>The alphabets of the bulk tests: the stream of S3.1 is over A, C, G, T and N; the cases are turned into RNA (T becomes U) and into DNA with IUPAC letters (N becomes another letter) in turn, so that three complement tables are exercised.</summary>
internal static class CollectionAlphabets
{
    internal const int Kinds = 3;

    internal static string Convert(string s, int kind, long index)
    {
        if (kind == 1) return s.Replace('T', 'U');
        if (kind == 2) return s.Replace('N', "RYKMBVDHSW"[(int)(index % 10)]);
        return s;
    }

    internal static string[] Convert(IEnumerable<string> docs, int kind, long index) => [.. docs.Select(d => Convert(d, kind, index))];

    internal static OracleAlphabet OracleOf(int kind) => kind == 1 ? OracleAlphabet.Rna : OracleAlphabet.Dna;

    internal static StrandAlphabet ProductOf(int kind) => kind == 1 ? StrandAlphabet.Rna : StrandAlphabet.Dna;

    internal static string Letters(int kind) => kind == 1 ? "ACGUN" : "ACGTN";
}

/// <summary>The comparisons of the product with the S3.1 oracles (they call it, they do not copy it); every check counts into a <see cref="Tally"/> and records a difference, it never throws for one.</summary>
internal static class CollectionChecks
{
    internal static readonly StrandMode[] Modes = [StrandMode.Forward, StrandMode.Reverse, StrandMode.Both];

    internal static OracleStrandMode OracleMode(StrandMode mode) => mode switch
    {
        StrandMode.Forward => OracleStrandMode.Forward,
        StrandMode.Reverse => OracleStrandMode.Reverse,
        _ => OracleStrandMode.Both,
    };

    internal static void Report(string definition, string stage, string backing, Tally tally)
        => TestContext.Out.WriteLine($"S37-REPORT definition={definition} stage={stage} backing={backing} cases={tally.Cases} patterns={tally.Queries} values={tally.Positions} differences={tally.Differences}");

    private static string Show(IEnumerable<CollectionHit> hits) => string.Join(' ', hits.Take(10).Select(h => $"({h.Document},{h.Offset},{h.Strand.ToString()[0]},{h.StrandOffset})"));

    /// <summary>The hits of the oracle in the product's shape.</summary>
    internal static CollectionHit[] ExpectedHits(CollectionLayout layout, string pattern, OracleStrandMode om, OracleAlphabet oa)
        => [.. CollectionsByDefinition.Hits(layout, pattern, om, oa).Select(h => new CollectionHit(h.Document, h.Offset, StrandSupport.StrandOf(h.Strand), h.StrandOffset, pattern.Length))];

    private static CollectionHit[] Ordered(IEnumerable<CollectionHit> hits) => [.. hits.OrderBy(h => h.Strand).ThenBy(h => h.Document).ThenBy(h => h.Offset)];

    /// <summary>The first difference of two multisets of hits (compared sorted by strand, document and offset), or null.</summary>
    internal static string? DiffHits(IEnumerable<CollectionHit> actual, IEnumerable<CollectionHit> expected)
    {
        CollectionHit[] a = Ordered(actual), e = Ordered(expected);
        return a.AsSpan().SequenceEqual(e) ? null : $"{a.Length} hits [{Show(a)}] against {e.Length} [{Show(e)}]";
    }

    /// <summary>Every hit of a pattern by pages of <paramref name="page"/> hits, in the order of the engine.</summary>
    internal static List<CollectionHit> LocateAll(CollectionIndex index, string pattern, StrandMode mode, StrandAlphabet alphabet, int page)
    {
        var hits = new List<CollectionHit>();
        var buffer = new CollectionHit[page];
        long skip = 0;
        while (true)
        {
            int got = index.Locate(pattern, mode, alphabet, skip, buffer);
            hits.AddRange(buffer.AsSpan(0, got));
            skip += got;
            if (got < buffer.Length) break;
        }

        return hits;
    }

    /// <summary>Count and locate of the patterns on the three modes against the oracle's hits; a pattern that the oracle refuses must be refused by the product (an <see cref="ArgumentException"/>).</summary>
    internal static void CountAndLocate(Tally tally, CollectionIndex index, CollectionLayout layout, IEnumerable<string> patterns, int kind, string where)
    {
        OracleAlphabet oa = CollectionAlphabets.OracleOf(kind);
        StrandAlphabet pa = CollectionAlphabets.ProductOf(kind);
        int round = 0;
        foreach (string pattern in patterns)
        {
            foreach (StrandMode mode in Modes)
            {
                CollectionHit[]? expected = null;
                try { expected = ExpectedHits(layout, pattern, OracleMode(mode), oa); }
                catch (ArgumentException) { /* the oracle refuses the pattern: the product must too */ }

                tally.Count(0, 1, (expected?.Length ?? 0) + 1);
                if (expected is null)
                {
                    try
                    {
                        _ = index.LongCount(pattern, mode, pa);
                        tally.Differ($"{where} pattern '{pattern}' {mode}: the oracle refuses it, the product counted it");
                    }
                    catch (ArgumentException)
                    {
                        // refused by both
                    }

                    continue;
                }

                long count = index.LongCount(pattern, mode, pa);
                if (count != expected.Length) tally.Differ($"{where} pattern '{pattern}' {mode}: count {count} against the oracle {expected.Length}");
                int page = (round++ % 5) switch { 0 => 1, 1 => 2, 2 => 7, 3 => 64, _ => Math.Max(1, expected.Length) };
                string? diff = DiffHits(LocateAll(index, pattern, mode, pa, page), expected);
                if (diff is not null) tally.Differ($"{where} pattern '{pattern}' {mode} page {page}: {diff}");
            }
        }
    }

    /// <summary>Listing and counting of the distinct documents against the oracle (the listing as a set; paged by one, the same sequence as one call).</summary>
    internal static void ListingAndCounting(Tally tally, CollectionIndex index, CollectionLayout layout, IEnumerable<string> patterns, int kind, string where)
    {
        OracleAlphabet oa = CollectionAlphabets.OracleOf(kind);
        StrandAlphabet pa = CollectionAlphabets.ProductOf(kind);
        foreach (string pattern in patterns)
        {
            foreach (StrandMode mode in Modes)
            {
                IReadOnlyList<int>? expected = null;
                try { expected = CollectionsByDefinition.ListDocuments(layout, pattern, OracleMode(mode), oa); }
                catch (ArgumentException) { /* refused by the oracle */ }

                tally.Count(0, 1, (expected?.Count ?? 0) + 2);
                if (expected is null)
                {
                    try
                    {
                        _ = index.CountDocuments(pattern, mode, pa);
                        tally.Differ($"{where} pattern '{pattern}' {mode}: the oracle refuses it, the product counted its documents");
                    }
                    catch (ArgumentException)
                    {
                        // refused by both
                    }

                    continue;
                }

                var buffer = new long[layout.Count + 1];
                int n = index.ListDocuments(pattern, mode, pa, 0, buffer);
                long[] got = [.. buffer.AsSpan(0, n).ToArray().Order()];
                if (n != expected.Count || !got.SequenceEqual(expected.Select(d => (long)d))) tally.Differ($"{where} pattern '{pattern}' {mode}: the listing [{string.Join(',', got)}] against the oracle [{string.Join(',', expected)}]");
                long count = index.CountDocuments(pattern, mode, pa);
                if (count != expected.Count) tally.Differ($"{where} pattern '{pattern}' {mode}: {count} documents against the oracle {expected.Count}");
                var byOne = new List<long>();
                var one = new long[1];
                for (long skip = 0; index.ListDocuments(pattern, mode, pa, skip, one) == 1; skip++) byOne.Add(one[0]);
                if (!byOne.SequenceEqual(buffer.Take(n))) tally.Differ($"{where} pattern '{pattern}' {mode}: the listing paged by one [{string.Join(',', byOne)}] is not the listing of one call [{string.Join(',', buffer.Take(n))}]");
            }
        }
    }

    /// <summary>The queries of a case: windows of the documents with substitutions, the reverse complement of a window, a window over two documents, a random word and sometimes the empty query.</summary>
    internal static List<string> QueriesOf(IReadOnlyList<string> docs, string letters, OracleAlphabet oa, SplitMix64 rng)
    {
        var queries = new List<string>();
        string[] nonEmpty = [.. docs.Where(d => d.Length > 0)];
        if (nonEmpty.Length > 0)
        {
            string a = nonEmpty[rng.NextInt(nonEmpty.Length)], b = nonEmpty[rng.NextInt(nonEmpty.Length)];
            int la = 1 + rng.NextInt(Math.Min(a.Length, 12));
            string wa = a.Substring(rng.NextInt(a.Length - la + 1), la);
            string rest = b[rng.NextInt(b.Length)..];
            string wb = rest[..Math.Min(rest.Length, 1 + rng.NextInt(10))];
            queries.Add(wa + wb);
            var mutated = (wa + wb).ToCharArray();
            for (int i = 0; i < mutated.Length; i++)
            {
                if (rng.NextInt(12) == 0) mutated[i] = letters[rng.NextInt(letters.Length)];
            }

            queries.Add(new string(mutated));
            if (StrandsByDefinition.TryReverseComplement(wa + wb, oa, out string? rc)) queries.Add(rc!);
            queries.Add(string.Concat(a.AsSpan(0, Math.Min(a.Length, 20)), b.AsSpan(0, Math.Min(b.Length, 20))));
        }

        queries.Add(S3Random.Word(rng, letters, 3 + rng.NextInt(25)));
        if (rng.NextInt(8) == 0) queries.Add(string.Empty);
        return queries;
    }

    /// <summary>The matching statistics, the MEMs, the MUMs and the SMEM seeds of the queries, per document, against the oracle over the separated text mapped by the oracle's <c>TryDocumentOf</c>.</summary>
    internal static void Walks(Tally tally, CollectionIndex index, CollectionLayout layout, IEnumerable<string> queries, int kind, long caseIndex, string where)
    {
        OracleAlphabet oa = CollectionAlphabets.OracleOf(kind);
        StrandAlphabet pa = CollectionAlphabets.ProductOf(kind);
        int minLength = 1 + (int)(caseIndex % 4);
        foreach (string query in queries)
        {
            foreach (StrandMode mode in Modes)
            {
                string? refusal = WalkRefusal(layout.Separator, query, mode, pa);
                if (refusal is not null)
                {
                    ExpectWalksRefused(tally, index, layout.Separator, query, minLength, mode, pa, refusal, where);
                    continue;
                }

                OracleStrandMode om = OracleMode(mode);
                MatchingStatisticsOfQuery(tally, index, layout, query, mode, om, oa, pa, where);
                MemsAndMums(tally, index, layout, query, minLength, mode, om, oa, pa, where);
                Seeds(tally, index, layout, query, minLength, mode, oa, pa, where);
            }
        }
    }

    /// <summary>Why the walks of a collection refuse <paramref name="query"/> on <paramref name="mode"/>: <c>complement</c> (a letter has none, in a mode that needs it), <c>forward</c> or <c>reverse</c> (the query, or its reverse complement, holds the separator letter on a strand that is searched), or null.</summary>
    internal static string? WalkRefusal(char? separator, string query, StrandMode mode, StrandAlphabet alphabet)
    {
        if (mode != StrandMode.Forward && query.Any(c => !alphabet.TryComplement(c, out _))) return "complement";
        if (separator is not { } s) return null;
        if (mode != StrandMode.Reverse && query.Contains(s)) return "forward";
        if (mode != StrandMode.Forward && query.Any(c => alphabet.TryComplement(c, out char x) && x == s)) return "reverse";
        return null;
    }

    /// <summary>Every walk of the collection refuses the query by name: <see cref="ArgumentException"/> with the parameter <c>query</c>; for the separator the message names the letter, its index in the query and the strand.</summary>
    internal static void ExpectWalksRefused(Tally tally, CollectionIndex index, char? separator, string query, int minLength, StrandMode mode, StrandAlphabet pa, string refusal, string where)
    {
        var calls = new List<(string Name, Action Call)>
        {
            ("StreamMatchingStatistics", () => { var sink = new MsStrandListSink([]); index.StreamMatchingStatistics(query, mode, pa, ref sink); }),
            ("FindMaximalExactMatches", () => { var sink = new MatchCountSink(); index.FindMaximalExactMatches(query, minLength, mode, pa, ref sink); }),
            ("FindMaximalUniqueMatches both", () => { var sink = new MatchCountSink(); index.FindMaximalUniqueMatches(query, minLength, mode, pa, MumUniqueness.Both, ref sink); }),
            ("FindMaximalUniqueMatches reference", () => { var sink = new MatchCountSink(); index.FindMaximalUniqueMatches(query, minLength, mode, pa, MumUniqueness.Reference, ref sink); }),
            ("seed finder", () => { var sink = new SeedListSink([]); index.CreateSeedFinder(new SeedOptions(minLength)).Find(query, mode, pa, ref sink); }),
        };
        if (mode == StrandMode.Forward) calls.Add(("seed finder, forward only", () => { var sink = new SeedListSink([]); index.CreateSeedFinder(new SeedOptions(minLength)).Find(query, ref sink); }));
        int at = -1;
        char letter = '\0';
        if (refusal == "forward")
        {
            at = query.IndexOf(separator!.Value);
            letter = separator.Value;
        }
        else if (refusal == "reverse")
        {
            at = query.ToCharArray().Select((c, i) => (c, i)).First(x => pa.TryComplement(x.c, out char y) && y == separator!.Value).i;
            letter = query[at];
        }

        tally.Count(0, 1, calls.Count);
        foreach ((string name, Action call) in calls)
        {
            try
            {
                call();
                tally.Differ($"{where} query '{query}' {mode}: {name} walked a query that must be refused ({refusal})");
            }
            catch (ArgumentException e)
            {
                if (e.ParamName != "query") tally.Differ($"{where} query '{query}' {mode}: {name} refused it for the parameter '{e.ParamName}', not 'query'");
                if (refusal == "complement" && !e.Message.Contains("complement", StringComparison.Ordinal)) tally.Differ($"{where} query '{query}' {mode}: {name} refused it, the message does not speak of the complement: {e.Message}");
                if (refusal is "forward" or "reverse")
                {
                    string strand = refusal == "forward" ? "forward strand" : "reverse strand";
                    if (!e.Message.Contains($"'{letter}'", StringComparison.Ordinal) || !e.Message.Contains($"index {at}", StringComparison.Ordinal) || !e.Message.Contains(strand, StringComparison.Ordinal))
                        tally.Differ($"{where} query '{query}' {mode}: {name} refused it, the message does not name the letter '{letter}', the index {at} and the {strand}: {e.Message}");
                }
            }
        }
    }

    private static CollectionHit Mapped(CollectionLayout layout, long position, Strand strand, long length)
    {
        if (!CollectionsByDefinition.TryDocumentOf(layout, position, out int d, out long o)) throw new InvalidOperationException($"the oracle gives no document to the text position {position}");
        return new CollectionHit(d, o, strand, strand == Strand.Forward ? o : layout.Lengths[d] - (o + length), (int)length);
    }

    private static void MatchingStatisticsOfQuery(Tally tally, CollectionIndex index, CollectionLayout layout, string query, StrandMode mode, OracleStrandMode om, OracleAlphabet oa, StrandAlphabet pa, string where)
    {
        var events = new List<StrandMatchingStatistic>();
        var sink = new MsStrandListSink(events);
        index.StreamMatchingStatistics(query, mode, pa, ref sink);
        foreach (Strand strand in new[] { Strand.Forward, Strand.Reverse })
        {
            if (strand == Strand.Forward ? om == OracleStrandMode.Reverse : om == OracleStrandMode.Forward) continue;
            string onStrand = strand == Strand.Forward ? query : StrandsByDefinition.ReverseComplement(query, oa);
            MsResult ms = MatchingStatisticsByDefinition.Compute(layout.Text, onStrand);
            StrandMatchingStatistic[] mine = [.. events.Where(e => e.Strand == strand).OrderBy(e => e.QueryStart)];
            tally.Count(0, 1, query.Length * 2);
            if (mine.Length != query.Length) { tally.Differ($"{where} query '{query}' {mode} {strand}: {mine.Length} events for {query.Length} starts"); continue; }
            for (int i = 0; i < query.Length; i++)
            {
                StrandMatchingStatistic e = mine[i];
                if (e.QueryStart != i || e.Length != ms.Lengths[i] || e.Count != ms.Counts[i] || e.ForwardQueryStart != (strand == Strand.Forward ? i : query.Length - (i + ms.Lengths[i])))
                {
                    tally.Differ($"{where} query '{query}' {mode} {strand} start {i}: event {e} against ms {ms.Lengths[i]} count {ms.Counts[i]}");
                    continue;
                }

                var buffer = new CollectionHit[(int)e.Count + 1];
                int got = index.Locate(e, 0, buffer);
                CollectionHit[] expected = [.. ms.Positions[i].Select(p => Mapped(layout, p, strand, ms.Lengths[i]))];
                string? diff = DiffHits(buffer.AsSpan(0, got).ToArray(), expected);
                if (diff is not null) tally.Differ($"{where} query '{query}' {mode} {strand} start {i}: positions {diff}");
            }
        }
    }

    private static void MemsAndMums(Tally tally, CollectionIndex index, CollectionLayout layout, string query, int minLength, StrandMode mode, OracleStrandMode om, OracleAlphabet oa, StrandAlphabet pa, string where)
    {
        for (int variant = 0; variant < 3; variant++)
        {
            var found = new List<CollectionMatch>();
            var sink = new MatchListSink(found);
            if (variant == 0) index.FindMaximalExactMatches(query, minLength, mode, pa, ref sink);
            else index.FindMaximalUniqueMatches(query, minLength, mode, pa, variant == 1 ? MumUniqueness.Both : MumUniqueness.Reference, ref sink);
            var matches = variant == 0 ? StrandsByDefinition.Mems(layout.Text, query, minLength, om, oa) : StrandsByDefinition.Mums(layout.Text, query, minLength, variant == 1 ? MumUniqueness.Both : MumUniqueness.Reference, om, oa);
            CollectionMatch[] expected = [.. matches.Select(m =>
            {
                CollectionHit h = Mapped(layout, m.TextStart, StrandSupport.StrandOf(m.Strand), m.Length);
                return new CollectionMatch(h.Strand, h.Document, h.Offset, m.QueryStart, m.ForwardQueryStart, m.Length);
            })];
            tally.Count(0, 1, expected.Length + 1);
            string label = variant == 0 ? "MEM" : variant == 1 ? "MUM both" : "MUM reference";
            string Key(CollectionMatch m) => $"{m.Strand}:{m.QueryStart}:{m.Document}:{m.Offset}:{m.ForwardQueryStart}:{m.Length}";
            string[] a = [.. found.Select(Key).Order(StringComparer.Ordinal)], e = [.. expected.Select(Key).Order(StringComparer.Ordinal)];
            if (!a.SequenceEqual(e)) tally.Differ($"{where} query '{query}' {mode} min {minLength} {label}: [{string.Join(' ', a.Take(8))}] against the oracle [{string.Join(' ', e.Take(8))}]");
        }
    }

    private static void Seeds(Tally tally, CollectionIndex index, CollectionLayout layout, string query, int minLength, StrandMode mode, OracleAlphabet oa, StrandAlphabet pa, string where)
    {
        var finder = index.CreateSeedFinder(new SeedOptions(minLength));
        var seeds = new List<Seed>();
        var sink = new SeedListSink(seeds);
        finder.Find(query, mode, pa, ref sink);
        foreach (Strand strand in new[] { Strand.Forward, Strand.Reverse })
        {
            if (strand == Strand.Forward ? mode == StrandMode.Reverse : mode == StrandMode.Forward) continue;
            string onStrand = strand == Strand.Forward ? query : StrandsByDefinition.ReverseComplement(query, oa);
            IReadOnlyList<SmemHit> expected = SmemByDefinition.Hits(layout.Text, onStrand, minLength);
            Seed[] mine = [.. seeds.Where(s => s.Strand == strand).OrderBy(s => s.QueryStart)];
            tally.Count(0, 1, expected.Count + 1);
            if (mine.Length != expected.Count) { tally.Differ($"{where} query '{query}' {mode} {strand} min {minLength}: {mine.Length} seeds against {expected.Count}"); continue; }
            for (int i = 0; i < mine.Length; i++)
            {
                SmemHit e = expected[i];
                Seed s = mine[i];
                if (s.QueryStart != e.QueryStart || s.Length != e.Length || s.Count != e.Count) { tally.Differ($"{where} query '{query}' {mode} {strand}: seed {s} against ({e.QueryStart}, {e.Length}, {e.Count})"); continue; }
                var buffer = new CollectionHit[e.Count + 1];
                int got = index.Locate(s, 0, buffer);
                string? diff = DiffHits(buffer.AsSpan(0, got).ToArray(), e.Positions.Select(p => Mapped(layout, p, strand, e.Length)));
                if (diff is not null) tally.Differ($"{where} query '{query}' {mode} {strand} seed {i}: positions {diff}");
            }
        }
    }

    /// <summary>The k-common substrings of the documents against the oracle and against <c>FindLongestCommonSubstrings</c> of the Ukkonen-based code (for every q when the case is small).</summary>
    internal static void KCommon(Tally tally, CollectionIndex index, IReadOnlyList<string> documents, bool againstCore, string where)
    {
        KCommonSubstrings result = index.KCommon();
        KCommonResult expected = CollectionsByDefinition.KCommon(documents);
        tally.Count(documents.Count, 1, documents.Count * 2);
        if (result.Documents != documents.Count) { tally.Differ($"{where}: {result.Documents} documents for {documents.Count}"); return; }
        for (int q = 1; q <= documents.Count; q++)
        {
            string[] mine = [.. result.Substrings(q)];
            if (result.Length(q) != expected.Lengths[q]) tally.Differ($"{where} q={q}: l(q) = {result.Length(q)} against the oracle {expected.Lengths[q]}");
            if (!mine.SequenceEqual(expected.Substrings[q])) tally.Differ($"{where} q={q}: S(q) = {{{string.Join(',', mine.Take(6))}}} against the oracle {{{string.Join(',', expected.Substrings[q].Take(6))}}}");
            if (!againstCore || (documents.Count > 8 && q is not (1 or 2) && q != documents.Count && q != (documents.Count + 1) / 2)) continue;
            IReadOnlyList<string> core = global::SuffixTree.SuffixTree.FindLongestCommonSubstrings(documents, q);
            if (!mine.SequenceEqual(core)) tally.Differ($"{where} q={q}: S(q) = {{{string.Join(',', mine.Take(6))}}} against FindLongestCommonSubstrings {{{string.Join(',', core.Take(6))}}}");
        }
    }
}
