using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.S3.Strands;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.CollectionQueries;

/// <summary>The streams of cases that the default tests and their Exhaustive twins share: the same code, only the number of cases differs.</summary>
internal static class CollectionStreams
{
    /// <summary>Every <c>containerEvery</c>-th case is also run over an opened container (0: none).</summary>
    internal const int ContainerEveryDefault = 50;

    /// <summary>The patterns that the stream of S3.1 does not give: a palindrome, a one-letter pattern, a window of the first non-empty document, a letter that is in no text and a pattern that holds the separator.</summary>
    internal static string[] ExtraPatterns(IReadOnlyList<string> docs, int kind)
    {
        string pal = kind == 1 ? "AU" : "AT";
        string first = docs.FirstOrDefault(d => d.Length > 0) ?? "A";
        return [pal, "A", first[..Math.Min(first.Length, 4)], "Z", "A#C", kind == 1 ? "GAAUUC" : "GAATTC"];
    }

    /// <summary>The separators that the streams rotate through: <c>#</c> (the letter that the complement table does not know) half of the time, and the letters of the complement table that are in no document (R, Y, N, K, M, S, W, B, V, D, H): the separator of a collection may be a letter that a reverse complement produces.</summary>
    internal const string Separators = "#R#Y#N#K#M#S#W#B#V#D#H#";

    /// <summary>The letters of the complement table that a separator may be (the Exhaustive streams of the round of the separator letter use only these).</summary>
    internal const string TableLetters = "RYKMBVDHSWN";

    /// <summary>The separator of the case with the index <paramref name="index"/>, from <paramref name="palette"/> (the default rotation, <see cref="Separators"/>, when null).</summary>
    internal static char SeparatorOf(long index, string? palette = null)
    {
        palette ??= Separators;
        return palette[(int)(index % palette.Length)];
    }

    /// <summary>The documents of a case without the separator letter (a document may not hold it): the letter is replaced by A.</summary>
    internal static string[] Sanitize(string[] documents, char separator) => separator == '#' ? documents : [.. documents.Select(d => d.Replace(separator, 'A'))];

    private static (string Separator, string Complement, string Window) SeparatorParts(IReadOnlyList<string> docs, char separator, int kind)
    {
        CollectionAlphabets.ProductOf(kind).TryComplement(separator, out char complement);
        string first = docs.FirstOrDefault(d => d.Length > 0) ?? "A";
        return (separator.ToString(), complement.ToString(), first[..Math.Min(first.Length, 3)]);
    }

    /// <summary>The patterns that hold the separator letter or its complement (the reverse complement of the second holds the separator: no hit, no refusal; the first is refused by name); none for <c>#</c>, which no table knows (<see cref="ExtraPatterns"/> has one with it).</summary>
    internal static string[] SeparatorPatterns(IReadOnlyList<string> docs, char separator, int kind)
    {
        if (separator == '#') return [];
        (string s, string k, string w) = SeparatorParts(docs, separator, kind);
        return [s, k, w + k, k + w, w + k + w, w + s, s + w, w + s + w, k + s];
    }

    /// <summary>The queries that hold the separator letter or its complement, alone and inside a window of a document.</summary>
    internal static string[] SeparatorQueries(IReadOnlyList<string> docs, char separator, int kind)
    {
        if (separator == '#') return [];
        (string s, string k, string w) = SeparatorParts(docs, separator, kind);
        return [w + s + w, w + k + w, k, s, w + k, s + w];
    }

    internal static bool HasText(CollectionLayout layout) => layout.Text.Length > 0;

    internal static void CountAndLocate(int cases, ulong seed, string stage, int containerEvery, string? separators = null)
    {
        var memory = new Tally();
        var containers = new Tally();
        using var dir = new TempDir();
        int collections = 0;
        foreach (CollectionCase c in S3Cases.CollectionCases(seed, cases, 60))
        {
            collections++;
            int kind = (int)(c.Index % CollectionAlphabets.Kinds);
            char sep = SeparatorOf(c.Index, separators);
            string[] docs = Sanitize(CollectionAlphabets.Convert(c.Documents, kind, c.Index), sep);
            string[] patterns = [.. CollectionAlphabets.Convert(c.Patterns, kind, c.Index), .. ExtraPatterns(docs, kind), .. SeparatorPatterns(docs, sep, kind)];
            using (MemoryCollection mc = MemoryCollection.Of(docs, sep))
            {
                CollectionChecks.CountAndLocate(memory, mc.Index, mc.Layout, patterns, kind, c.ToString());
            }

            if (containerEvery > 0 && c.Index % containerEvery == 0 && docs.Any(d => d.Length > 0))
            {
                using ContainerCollection cc = ContainerCollection.Of(dir, docs, sep, (int)c.Index, "cl" + c.Index);
                CollectionChecks.CountAndLocate(containers, cc.Index, cc.Layout, patterns, kind, c + " [container]");
            }
        }

        CollectionChecks.Report("CountLocate", stage, "memory", memory);
        CollectionChecks.Report("CountLocate", stage, "container", containers);
        Assert.That(memory.Differences + containers.Differences, Is.Zero, memory.First ?? containers.First);
        Assert.That(collections, Is.EqualTo(cases));
    }

    internal static void Walks(int cases, ulong seed, string stage, int containerEvery, string? separators = null)
    {
        var memory = new Tally();
        var containers = new Tally();
        using var dir = new TempDir();
        int collections = 0;
        foreach (CollectionCase c in S3Cases.CollectionCases(seed, cases, 60))
        {
            collections++;
            int kind = (int)(c.Index % CollectionAlphabets.Kinds);
            char sep = SeparatorOf(c.Index, separators);
            string[] docs = Sanitize(CollectionAlphabets.Convert(c.Documents, kind, c.Index), sep);
            SplitMix64 rng = S3Random.For(seed, 37, 1, (ulong)c.Index);
            List<string> queries = CollectionChecks.QueriesOf(docs, CollectionAlphabets.Letters(kind), CollectionAlphabets.OracleOf(kind), rng);
            queries.AddRange(SeparatorQueries(docs, sep, kind));
            using (MemoryCollection mc = MemoryCollection.Of(docs, sep))
            {
                CollectionChecks.Walks(memory, mc.Index, mc.Layout, queries, kind, c.Index, c.ToString());
            }

            if (containerEvery > 0 && c.Index % containerEvery == 0 && docs.Any(d => d.Length > 0))
            {
                using ContainerCollection cc = ContainerCollection.Of(dir, docs, sep, (int)c.Index, "wk" + c.Index);
                CollectionChecks.Walks(containers, cc.Index, cc.Layout, queries, kind, c.Index, c + " [container]");
            }
        }

        CollectionChecks.Report("Walks", stage, "memory", memory);
        CollectionChecks.Report("Walks", stage, "container", containers);
        Assert.That(memory.Differences + containers.Differences, Is.Zero, memory.First ?? containers.First);
        Assert.That(collections, Is.EqualTo(cases));
    }

    internal static void Listing(int cases, ulong seed, string stage, int containerEvery, string? separators = null)
    {
        var memory = new Tally();
        var legacy = new Tally();
        var containers = new Tally();
        using var dir = new TempDir();
        int collections = 0;
        foreach (CollectionCase c in S3Cases.CollectionCases(seed, cases, 60))
        {
            collections++;
            int kind = (int)(c.Index % CollectionAlphabets.Kinds);
            char sep = SeparatorOf(c.Index, separators);
            string[] docs = Sanitize(CollectionAlphabets.Convert(c.Documents, kind, c.Index), sep);
            string[] patterns = [.. CollectionAlphabets.Convert(c.Patterns, kind, c.Index), .. ExtraPatterns(docs, kind), .. SeparatorPatterns(docs, sep, kind)];
            using (MemoryCollection mc = MemoryCollection.Of(docs, sep))
            {
                CollectionChecks.ListingAndCounting(memory, mc.Index, mc.Layout, patterns, kind, c.ToString());
            }

            using (MemoryCollection lc = MemoryCollection.Of(docs, null))
            {
                CollectionChecks.ListingAndCounting(legacy, lc.Index, lc.Layout, patterns.Where(p => !p.Contains('#')), kind, c + " [legacy]");
            }

            if (containerEvery > 0 && c.Index % containerEvery == 0 && docs.Any(d => d.Length > 0))
            {
                using ContainerCollection cc = ContainerCollection.Of(dir, docs, sep, (int)c.Index, "ls" + c.Index);
                CollectionChecks.ListingAndCounting(containers, cc.Index, cc.Layout, patterns, kind, c + " [container]");
            }
        }

        CollectionChecks.Report("Listing", stage, "memory", memory);
        CollectionChecks.Report("Listing", stage, "legacy", legacy);
        CollectionChecks.Report("Listing", stage, "container", containers);
        Assert.That(memory.Differences + legacy.Differences + containers.Differences, Is.Zero, memory.First ?? legacy.First ?? containers.First);
        Assert.That(collections, Is.EqualTo(cases));
    }

    internal static void KCommon(int cases, ulong seed, string stage, int containerEvery, string? separators = null)
    {
        var memory = new Tally();
        var containers = new Tally();
        using var dir = new TempDir();
        int collections = 0;
        foreach (CollectionCase c in S3Cases.CollectionCases(seed, cases, 60))
        {
            collections++;
            int kind = (int)(c.Index % CollectionAlphabets.Kinds);
            char sep = SeparatorOf(c.Index, separators);
            string[] docs = Sanitize(CollectionAlphabets.Convert(c.KCommonDocuments, kind, c.Index), sep);
            using (MemoryCollection mc = MemoryCollection.Of(docs, sep))
            {
                CollectionChecks.KCommon(memory, mc.Index, docs, againstCore: true, c.ToString());
            }

            if (containerEvery > 0 && c.Index % containerEvery == 0 && docs.Any(d => d.Length > 0))
            {
                using ContainerCollection cc = ContainerCollection.Of(dir, docs, sep, (int)c.Index, "kc" + c.Index);
                CollectionChecks.KCommon(containers, cc.Index, docs, againstCore: false, c + " [container]");
            }
        }

        CollectionChecks.Report("KCommon", stage, "memory", memory);
        CollectionChecks.Report("KCommon", stage, "container", containers);
        Assert.That(memory.Differences + containers.Differences, Is.Zero, memory.First ?? containers.First);
        Assert.That(collections, Is.EqualTo(cases));
    }

    /// <summary>The legacy container: count and locate through the border filter against the oracle (the hits of each document scanned alone, the occurrences of the concatenation that lie inside one document, the twin that scans each document).</summary>
    /// <summary>Row R17: the containers of both kinds (separated: built with the separator; legacy: no separator) answer like the in-memory form: count, locate, listing and counting of the documents, and for the separated ones the k-common substrings, on <paramref name="cases"/> collections of each kind (small ones: the cost is the build of the container, so the collections are taken by four threads: the clock of the test is what R11 adds up).</summary>
    internal static void ContainersOfBothKinds(int cases, ulong seed, string stage)
    {
        var chosen = new List<(CollectionCase Case, string[] Docs, int Kind, string[] Patterns)>();
        foreach (CollectionCase c in S3Cases.CollectionCases(seed, cases * 3, 24))
        {
            if (chosen.Count >= cases) break;
            int kind = (int)(c.Index % CollectionAlphabets.Kinds);
            char sep = SeparatorOf(c.Index);
            string[] docs = Sanitize(CollectionAlphabets.Convert(c.Documents, kind, c.Index), sep);
            if (!docs.Any(d => d.Length > 0)) continue;
            chosen.Add((c, docs, kind, [.. CollectionAlphabets.Convert(c.Patterns, kind, c.Index).Take(6), .. ExtraPatterns(docs, kind).Take(2), .. SeparatorPatterns(docs, sep, kind).Take(3)]));
        }

        Assert.That(chosen.Count, Is.EqualTo(cases), "the generator gave enough collections with a letter in them");
        using var dir = new TempDir();
        var separated = new Tally();
        var legacy = new Tally();
        var gate = new object();
        Parallel.For(0, chosen.Count, new ParallelOptions { MaxDegreeOfParallelism = 4 }, i =>
        {
            (CollectionCase c, string[] docs, int kind, string[] patterns) = chosen[i];
            var s = new Tally();
            var l = new Tally();
            using (ContainerCollection cc = ContainerCollection.Of(dir, docs, SeparatorOf(c.Index), (int)c.Index, "ob" + c.Index))
            {
                CollectionChecks.CountAndLocate(s, cc.Index, cc.Layout, patterns, kind, c + " [separated container]");
                if (i % 4 == 0) CollectionChecks.ListingAndCounting(s, cc.Index, cc.Layout, patterns, kind, c + " [separated container]");
                if (i % 20 == 0) CollectionChecks.KCommon(s, cc.Index, docs, againstCore: true, c + " [separated container]");
            }

            using (ContainerCollection lc = ContainerCollection.Of(dir, docs, null, (int)c.Index, "ol" + c.Index))
            {
                if (!lc.Index.IsLegacy) l.Differ(c + ": a container built without the separator is not legacy");
                string[] plain = [.. patterns.Where(p => !p.Contains('#'))];
                CollectionChecks.CountAndLocate(l, lc.Index, lc.Layout, plain, kind, c + " [legacy container]");
                if (i % 4 == 0) CollectionChecks.ListingAndCounting(l, lc.Index, lc.Layout, plain, kind, c + " [legacy container]");
            }

            lock (gate)
            {
                Merge(separated, s);
                Merge(legacy, l);
            }
        });

        TestContext.Out.WriteLine($"S37-REPORT definition=ContainersOfBothKinds stage={stage} separated_collections={chosen.Count} legacy_collections={chosen.Count}");
        CollectionChecks.Report("ContainersOfBothKinds", stage, "separated", separated);
        CollectionChecks.Report("ContainersOfBothKinds", stage, "legacy", legacy);
        Assert.That(separated.Differences + legacy.Differences, Is.Zero, separated.First ?? legacy.First);
    }

    private static void Merge(Tally into, Tally from)
    {
        into.Count(from.Texts, from.Queries, from.Positions);
        for (long k = 0; k < from.Differences; k++) into.Differ(from.First ?? "a difference");
    }

    internal static void LegacyCountLocate(int cases, ulong seed, string stage, int containerEvery)
    {
        var memory = new Tally();
        var containers = new Tally();
        using var dir = new TempDir();
        int collections = 0;
        foreach (CollectionCase c in S3Cases.CollectionCases(seed, cases, 60))
        {
            collections++;
            int kind = (int)(c.Index % CollectionAlphabets.Kinds);
            string[] docs = CollectionAlphabets.Convert(c.Documents, kind, c.Index);
            string[] patterns = [.. CollectionAlphabets.Convert(c.Patterns, kind, c.Index), .. ExtraPatterns(docs, kind), .. CrossingPatterns(docs)];
            using (MemoryCollection mc = MemoryCollection.Of(docs, null))
            {
                CollectionChecks.CountAndLocate(memory, mc.Index, mc.Layout, patterns, kind, c + " [legacy]");
                CheckBorderOracles(memory, mc, patterns, kind, c.ToString());
            }

            if (containerEvery > 0 && c.Index % containerEvery == 0 && docs.Any(d => d.Length > 0))
            {
                using ContainerCollection cc = ContainerCollection.Of(dir, docs, null, (int)c.Index, "lg" + c.Index);
                Assert.That(cc.Index.IsLegacy, Is.True);
                CollectionChecks.CountAndLocate(containers, cc.Index, cc.Layout, patterns, kind, c + " [legacy container]");
                CheckBorderOracles(containers, cc, patterns, kind, c + " [legacy container]");
            }
        }

        CollectionChecks.Report("LegacyCountLocate", stage, "memory", memory);
        CollectionChecks.Report("LegacyCountLocate", stage, "container", containers);
        Assert.That(memory.Differences + containers.Differences, Is.Zero, memory.First ?? containers.First);
        Assert.That(collections, Is.EqualTo(cases));
    }

    /// <summary>Patterns that cross a border of the separator-free text: the last letters of a document and the first of the next (the oracle drops them, an unfiltered index finds them).</summary>
    internal static IEnumerable<string> CrossingPatterns(IReadOnlyList<string> docs)
    {
        for (int k = 0; k + 1 < docs.Count && k < 4; k++)
        {
            string left = docs[k], right = docs[k + 1];
            if (left.Length == 0 || right.Length == 0) continue;
            yield return left[^Math.Min(left.Length, 2)..] + right[..Math.Min(right.Length, 2)];
        }
    }

    private static void CheckBorderOracles(Tally tally, MemoryCollection mc, IEnumerable<string> patterns, int kind, string where) => CheckBorderOracles(tally, mc.Index, mc.Layout, patterns, kind, where);

    private static void CheckBorderOracles(Tally tally, ContainerCollection cc, IEnumerable<string> patterns, int kind, string where) => CheckBorderOracles(tally, cc.Index, cc.Layout, patterns, kind, where);

    /// <summary>The Forward count and locate against <c>BorderFilteredLocate</c> (the positions of the concatenation, the documents and the offsets) and against the twin that scans every document.</summary>
    private static void CheckBorderOracles(Tally tally, CollectionIndex index, CollectionLayout layout, IEnumerable<string> patterns, int kind, string where)
    {
        StrandAlphabet pa = CollectionAlphabets.ProductOf(kind);
        foreach (string pattern in patterns)
        {
            if (pattern.Length == 0) continue;
            IReadOnlyList<BorderHit> filtered = CollectionsByDefinition.BorderFilteredLocate(layout, pattern);
            IReadOnlyList<BorderHit> twin = CollectionsTwin.BorderFilteredByDocumentScan(layout, pattern);
            tally.Count(0, 1, filtered.Count * 2 + 2);
            if (!filtered.SequenceEqual(twin)) tally.Differ($"{where} pattern '{pattern}': the two oracles differ");
            long count = index.LongCount(pattern, StrandMode.Forward, pa);
            if (count != filtered.Count) tally.Differ($"{where} pattern '{pattern}': count {count} against the border filter {filtered.Count}");
            string? diff = CollectionChecks.DiffHits(CollectionChecks.LocateAll(index, pattern, StrandMode.Forward, pa, 3), filtered.Select(h => new CollectionHit(h.Document, h.Offset, Strand.Forward, h.Offset, pattern.Length)));
            if (diff is not null) tally.Differ($"{where} pattern '{pattern}': locate {diff}");
        }
    }
}
