using System.Globalization;
using System.Reflection;
using System.Runtime.CompilerServices;
using System.Text;
using Seqeron.Genomics.Chromosome;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.Chaining;

/// <summary>A cluster as the oracles give it: the document, the strand and the matches (reference offset in the document, query offset on the strand searched, length) as mgaps trimmed them.</summary>
internal sealed record OracleCluster(long Document, Strand Strand, (long Reference, long Query, long Length)[] Matches)
{
    /// <summary>One line: <c>0F (1,2,3) (4,5,6)</c>.</summary>
    internal string Line => $"{Document}{(Strand == Strand.Reverse ? 'R' : 'F')} " + string.Join(' ', Matches.Select(m => $"({m.Reference},{m.Query},{m.Length})"));
}

/// <summary>A struct sink that keeps a copy of every cluster it is given (the streaming form of the product, collected).</summary>
internal readonly struct CollectingSink(List<(long Document, Strand Strand, ChainMatch[] Matches)> into) : IChainSink
{
    public void Add(long documentId, Strand strand, ReadOnlySpan<ChainMatch> matches) => into.Add((documentId, strand, matches.ToArray()));
}

/// <summary>A struct sink that keeps nothing but the counts (the A1 form).</summary>
internal struct CountingSink : IChainSink
{
    internal long Clusters;
    internal long Matches;
    internal long Checksum;

    public void Add(long documentId, Strand strand, ReadOnlySpan<ChainMatch> matches)
    {
        Clusters++;
        Matches += matches.Length;
        Checksum = unchecked((Checksum * 31) + documentId + (long)strand + matches[0].ReferenceOffset + matches[^1].QueryOffset);
    }
}

/// <summary>A struct sink that cancels a token after it has been given a number of clusters.</summary>
internal struct CancellingSink(CancellationTokenSource source, int after) : IChainSink
{
    internal int Seen;

    public void Add(long documentId, Strand strand, ReadOnlySpan<ChainMatch> matches)
    {
        Seen++;
        if (Seen >= after) source.Cancel();
    }
}

/// <summary>The one printed line per row that the registered rows ask for.</summary>
internal static class S39Report
{
    internal static void Print(string row, string text) => TestContext.Out.WriteLine($"S39-REPORT row={row} {text}");
}

/// <summary>Shorthands and the canonical text of a result.</summary>
internal static class ChainKit
{
    internal static Anchor A(long document, long reference, long query, long length, Strand strand = Strand.Forward) => new(document, reference, query, length, strand);

    internal static ChainOptions Options(long minCluster = 65, long maxGap = 90, double factor = 0.12, long diagonalDifference = 5) => new(minCluster, maxGap, factor, diagonalDifference);

    /// <summary>The cluster as one line: document, strand, extents, length and every match with its overlap and gaps.</summary>
    internal static string Line(ChainCluster c)
        => $"{c.DocumentId}{(c.Strand == Strand.Reverse ? 'R' : 'F')} ref[{c.ReferenceStart},{c.ReferenceEnd}) q[{c.QueryStart},{c.QueryEnd}) len={c.Length} "
           + string.Join(' ', c.Matches.Select(m => $"({m.ReferenceOffset},{m.QueryOffset},{m.Length}|{m.Overlap}|{m.ReferenceGap}|{m.QueryGap})"));

    internal static string[] Lines(IEnumerable<ChainCluster> clusters) => [.. clusters.Select(Line)];

    /// <summary>The product's clusters as the oracle's lines (document, strand and the trimmed matches only).</summary>
    internal static string[] OracleLines(IEnumerable<ChainCluster> clusters)
        => [.. clusters.Select(c => new OracleCluster(c.DocumentId, c.Strand, [.. c.Matches.Select(m => (m.ReferenceOffset, m.QueryOffset, m.Length))]).Line)];

    internal static string[] OracleLines(IEnumerable<(long Document, Strand Strand, ChainMatch[] Matches)> clusters)
        => [.. clusters.Select(c => new OracleCluster(c.Document, c.Strand, [.. c.Matches.Select(m => (m.ReferenceOffset, m.QueryOffset, m.Length))]).Line)];

    internal static string[] OracleLines(IEnumerable<OracleCluster> clusters) => [.. clusters.Select(c => c.Line)];

    /// <summary>The prefix sums of the document lengths with one separator letter each: the pooled start of every document.</summary>
    internal static long[] PooledStarts(IReadOnlyList<long> lengths)
    {
        var starts = new long[lengths.Count];
        long at = 0;
        for (int i = 0; i < lengths.Count; i++)
        {
            starts[i] = at;
            at += lengths[i] + 1;
        }

        return starts;
    }

    /// <summary>The materialised result of the streaming form, for the equality of the two forms.</summary>
    internal static List<(long Document, Strand Strand, ChainMatch[] Matches)> Stream(ReadOnlySpan<Anchor> anchors, ChainOptions options, IReadOnlyList<long>? lengths = null)
    {
        var list = new List<(long, Strand, ChainMatch[])>();
        var sink = new CollectingSink(list);
        if (lengths is null) MatchChaining.Cluster(anchors, options, ref sink);
        else MatchChaining.ClusterPooled(anchors, lengths.ToArray(), options, ref sink);
        return list;
    }
}

/// <summary>The Genomics clusterer and the Genomics nucmer pipeline, reached by reflection from the TEST project only (the product never references them).</summary>
internal static class GenomicsOracle
{
    private static readonly Type Analyzer = typeof(GenomeAssemblyAnalyzer);

    private static readonly Type MgapsType = Analyzer.GetNestedType("MgapsClusterer", BindingFlags.NonPublic)
        ?? throw new InvalidOperationException("MgapsClusterer was not found in GenomeAssemblyAnalyzer.");

    private static readonly MethodInfo MgapsCluster = MgapsType.GetMethod("Cluster", BindingFlags.Public | BindingFlags.Instance)
        ?? throw new InvalidOperationException("MgapsClusterer.Cluster was not found.");

    private static readonly MethodInfo NucmerClustersMethod = Analyzer.GetMethod("FindNucmerClusters", BindingFlags.NonPublic | BindingFlags.Static)
        ?? throw new InvalidOperationException("FindNucmerClusters was not found.");

    private static readonly MethodInfo Normalize = Analyzer.GetMethod("NormalizeForMatching", BindingFlags.NonPublic | BindingFlags.Static)
        ?? throw new InvalidOperationException("NormalizeForMatching was not found.");

    /// <summary>The mgaps clusterer of Genomics for the options: <c>(ref, query, length)</c> in, the chains out (each ordered as mgaps prints it).</summary>
    internal static Func<List<(int Ref, int Query, int Length)>, List<List<(int Start1, int Start2, int Len)>>> Clusterer(long minCluster, long maxGap, long diagonalDifference, double factor)
    {
        object clusterer = Activator.CreateInstance(MgapsType, BindingFlags.Public | BindingFlags.NonPublic | BindingFlags.Instance, null,
            [(int)diagonalDifference, maxGap, minCluster, factor], CultureInfo.InvariantCulture)!;
        return matches => (List<List<(int, int, int)>>)MgapsCluster.Invoke(clusterer, [matches])!;
    }

    internal static Func<List<(int Ref, int Query, int Length)>, List<List<(int Start1, int Start2, int Len)>>> Clusterer(ChainOptions o)
        => Clusterer(o.MinClusterLength, o.MaxGap, o.DiagonalDifference, o.DiagonalFactor);

    /// <summary>The oracle of the per-document model: the Genomics clusterer once per (strand, document) group in document-relative coordinates, the forward strand first, the documents ascending.</summary>
    internal static List<OracleCluster> PerDocument(IReadOnlyList<Anchor> anchors, ChainOptions o)
    {
        var clusterer = Clusterer(o);
        var result = new List<OracleCluster>();
        foreach (Strand strand in new[] { Strand.Forward, Strand.Reverse })
        {
            foreach (long document in anchors.Where(a => a.Strand == strand).Select(a => a.DocumentId).Distinct().Order())
            {
                var list = anchors.Where(a => a.Strand == strand && a.DocumentId == document).Select(a => ((int)a.ReferenceOffset, (int)a.QueryOffset, (int)a.Length)).ToList();
                foreach (var chain in clusterer(list))
                    result.Add(new OracleCluster(document, strand, [.. chain.Select(m => ((long)m.Start1, (long)m.Start2, (long)m.Len))]));
            }
        }

        return result;
    }

    /// <summary>The oracle of the pooled model: the Genomics clusterer on the pooled coordinates of a strand, every chain cut into runs of one document by the trimmed start (a twin of <c>RecordOf</c>).</summary>
    internal static List<OracleCluster> Pooled(IReadOnlyList<Anchor> anchors, IReadOnlyList<long> lengths, ChainOptions o)
    {
        long[] starts = ChainKit.PooledStarts(lengths);
        var clusterer = Clusterer(o);
        var result = new List<OracleCluster>();
        foreach (Strand strand in new[] { Strand.Forward, Strand.Reverse })
        {
            var list = anchors.Where(a => a.Strand == strand).Select(a => ((int)(starts[a.DocumentId] + a.ReferenceOffset), (int)a.QueryOffset, (int)a.Length)).ToList();
            foreach (var chain in clusterer(list))
            {
                for (int i = 0; i < chain.Count;)
                {
                    int record = RecordOf(starts, chain[i].Start1);
                    int end = i;
                    while (end < chain.Count && RecordOf(starts, chain[end].Start1) == record) end++;
                    long offset = starts[record];
                    result.Add(new OracleCluster(record, strand, [.. chain.GetRange(i, end - i).Select(m => (m.Start1 - offset, (long)m.Start2, (long)m.Len))]));
                    i = end;
                }
            }
        }

        return result;
    }

    private static int RecordOf(long[] starts, long position)
    {
        int index = Array.BinarySearch(starts, position);
        return index >= 0 ? index : ~index - 1;
    }

    /// <summary>The private <c>FindNucmerClusters</c> of Genomics for one query: its clusters in its order.</summary>
    internal static List<OracleCluster> NucmerClusters(IReadOnlyList<string> references, string query, int minCluster, int minMatch, int maxGap, double factor, int diagonalDifference, bool uniqueInBoth, bool maxMatch = false)
    {
        string forward = (string)Normalize.Invoke(null, [query, '$'])!;
        var queries = new List<(string Id, string Forward)> { ("q", forward) };
        IEnumerable<(string Id, string Sequence)> refs = references.Select((s, i) => ("r" + i.ToString(CultureInfo.InvariantCulture), s));
        object?[] arguments = [refs, queries, minCluster, minMatch, maxGap, factor, diagonalDifference, uniqueInBoth ? MumUniqueness.Both : MumUniqueness.Reference, false, false, maxMatch];
        var tuple = (ITuple)NucmerClustersMethod.Invoke(null, arguments)!;
        var result = new List<OracleCluster>();
        foreach (object cluster in (System.Collections.IEnumerable)tuple[1]!)
        {
            Type t = cluster.GetType();
            int record = (int)t.GetProperty("Record")!.GetValue(cluster)!;
            bool inverted = (bool)t.GetProperty("Inverted")!.GetValue(cluster)!;
            var matches = (List<(int Start1, int Start2, int Len)>)t.GetProperty("Matches")!.GetValue(cluster)!;
            result.Add(new OracleCluster(record, inverted ? Strand.Reverse : Strand.Forward, [.. matches.Select(m => ((long)m.Start1, (long)m.Start2, (long)m.Len))]));
        }

        return result;
    }

    /// <summary>The anchors of <see cref="GenomeAssemblyAnalyzer.FindNucmerAnchors"/> as product anchors (the document is the index of the reference, offsets are 0-based).</summary>
    internal static List<Anchor> Anchors(IReadOnlyList<string> references, string query, int minMatch, bool uniqueInBoth, bool maxMatch = false)
    {
        var refs = references.Select((s, i) => ("r" + i.ToString(CultureInfo.InvariantCulture), s)).ToList();
        var options = new GenomeAssemblyAnalyzer.NucmerOptions { MinMatch = minMatch, UniqueInBoth = uniqueInBoth, MaxMatch = maxMatch };
        return [.. GenomeAssemblyAnalyzer.FindNucmerAnchors(refs, [("q", query)], options)
            .Select(a => new Anchor(long.Parse(a.Reference.AsSpan(1), CultureInfo.InvariantCulture), a.ReferenceStart - 1, a.QueryStart - 1, a.Length, a.Reverse ? Strand.Reverse : Strand.Forward))];
    }

    /// <summary>The blocks of <see cref="GenomeAssemblyAnalyzer.FindSyntenicBlocks"/> as lines: reference, start, end (inclusive), query, start, end (inclusive), inverted.</summary>
    internal static string[] SyntenicBlocks(IReadOnlyList<string> references, string query, int minBlock, int kmer, int maxGap, double factor, int diagonalDifference, bool uniqueInBoth)
    {
        var refs = references.Select((s, i) => ("r" + i.ToString(CultureInfo.InvariantCulture), s)).ToList();
        return [.. GenomeAssemblyAnalyzer.FindSyntenicBlocks(refs, [("q", query)], minBlock, kmer, maxGap, factor, diagonalDifference, uniqueInBoth)
            .Select(b => $"{b.Seq1} {b.Start1} {b.End1} {b.Seq2} {b.Start2} {b.End2} {b.IsInverted}")];
    }

    /// <summary>The product's pooled clusters as the lines of <see cref="SyntenicBlocks"/>, ordered as <c>FindSyntenicBlocks</c> orders them.</summary>
    internal static string[] BlocksOf(IEnumerable<ChainCluster> clusters, long queryLength)
    {
        var found = clusters.Select(c => (Ref: c.DocumentId, Start1: c.ReferenceStart, End1: c.ReferenceEnd - 1, Start2: c.ForwardQueryStart(queryLength), End2: c.ForwardQueryEnd(queryLength) - 1, Inverted: c.Strand == Strand.Reverse));
        return [.. found.OrderBy(f => f.Ref).ThenBy(f => f.Start1).ThenBy(f => f.Start2).ThenBy(f => f.Inverted)
            .Select(f => $"r{f.Ref} {f.Start1} {f.End1} q {f.Start2} {f.End2} {f.Inverted}")];
    }
}

/// <summary>The cases of the sequence level (rows R3 and R6): references, a query and the options, a pure function of (seed, index); 16 families, every one with at least 600 of the 10,000.</summary>
internal sealed record SequenceCase(string Family, long Index, string[] References, string Query, int Kmer, int MinCluster, int MaxGap, int DiagonalDifference, double Factor, bool UniqueInBoth, bool FirstEmpty)
{
    internal const int FamilyCount = 16;

    private static readonly string[] Names =
    [
        "plain", "many-references", "shared-segments", "tandem", "all-equal", "inner-repeats", "short-and-empty", "first-empty",
        "case-and-iupac", "reverse-heavy", "length-boundary", "gap-boundary", "diagonal-boundary", "unique-in-both", "long", "soup",
    ];

    private static readonly int[] MinClusters = [1, 2, 5, 20, 30, 45, 65, 65, 100, 150];
    private static readonly int[] MaxGaps = [0, 1, 5, 30, 60, 90, 90, 150];
    private static readonly int[] Differences = [0, 1, 2, 5, 5, 10, 12];
    private static readonly double[] Factors = [0, 0.05, 0.12, 0.12, 0.3, 0.5];

    internal static string FamilyName(int family) => Names[family];

    internal static SequenceCase Of(ulong seed, long index, bool acgtOnly = false)
    {
        int family = (int)(index % FamilyCount);
        SplitMix64 rng = S3Random.For(seed, 39, (ulong)family, (ulong)(index / FamilyCount));
        int count = family switch { 0 => 1 + rng.NextInt(3), 1 => 4 + rng.NextInt(3), 2 => 2 + rng.NextInt(4), 14 => 2 + rng.NextInt(3), _ => 1 + rng.NextInt(4) };
        int maxLength = family == 14 ? 1200 : 220;
        var references = new string[count];
        for (int i = 0; i < count; i++) references[i] = Reference(rng, family, maxLength);
        if (family == 2 || family == 5) Share(rng, references);
        bool firstEmpty = family == 7;
        if (firstEmpty) references[0] = string.Empty;
        if (family == 6 && count > 1) references[1 + rng.NextInt(count - 1)] = rng.NextInt(2) == 0 ? string.Empty : S3Random.Word(rng, "ACGT", 1 + rng.NextInt(3));

        int minCluster = MinClusters[rng.NextInt(MinClusters.Length)], maxGap = MaxGaps[rng.NextInt(MaxGaps.Length)], diagonalDifference = Differences[rng.NextInt(Differences.Length)];
        double factor = Factors[rng.NextInt(Factors.Length)];
        int kmer = 3 + rng.NextInt(family == 14 ? 20 : 14);
        string query = MakeQuery(rng, family, references, kmer, ref maxGap, ref diagonalDifference, ref factor, ref minCluster);
        if (family == 8 && !acgtOnly) query = Decorate(rng, query);
        if (family == 8 && !acgtOnly) for (int i = 0; i < references.Length; i++) references[i] = Decorate(rng, references[i]);
        return new SequenceCase(Names[family], index, references, query, kmer, minCluster, maxGap, diagonalDifference, factor, family == 13 || rng.NextInt(5) == 0, firstEmpty);
    }

    private static string Reference(SplitMix64 rng, int family, int maxLength)
    {
        int length = 1 + rng.NextInt(maxLength);
        switch (family)
        {
            case 3:
            {
                string unit = S3Random.Word(rng, "ACGT", 1 + rng.NextInt(6));
                return string.Concat(Enumerable.Repeat(unit, (length / unit.Length) + 1))[..length];
            }

            case 4: return new string("ACGT"[rng.NextInt(4)], length);
            case 5:
            {
                string piece = S3Random.Word(rng, "ACGT", 8 + rng.NextInt(25));
                var sb = new StringBuilder();
                while (sb.Length < length) sb.Append(piece).Append(S3Random.Word(rng, "ACGT", rng.NextInt(12)));
                return sb.ToString()[..length];
            }

            default: return S3Random.Word(rng, "ACGT", length);
        }
    }

    private static void Share(SplitMix64 rng, string[] references)
    {
        string common = S3Random.Word(rng, "ACGT", 30 + rng.NextInt(60));
        for (int i = 0; i < references.Length; i++)
        {
            string r = references[i];
            int at = rng.NextInt(r.Length + 1);
            references[i] = r[..at] + common + r[at..];
        }
    }

    private static string Decorate(SplitMix64 rng, string s)
    {
        var c = s.ToCharArray();
        for (int i = 0; i < c.Length; i++)
        {
            switch (rng.NextInt(40))
            {
                case 0: c[i] = 'N'; break;
                case 1: c[i] = char.ToLowerInvariant(c[i]); break;
                case 2: c[i] = "RYKMSW"[rng.NextInt(6)]; break;
                default: break;
            }
        }

        return new string(c);
    }

    private static string RevComp(string s)
    {
        var c = new char[s.Length];
        for (int i = 0; i < s.Length; i++) c[s.Length - 1 - i] = s[i] switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => s[i] };
        return new string(c);
    }

    private static string MakeQuery(SplitMix64 rng, int family, string[] references, int kmer, ref int maxGap, ref int diagonalDifference, ref double factor, ref int minCluster)
    {
        var sb = new StringBuilder();
        var usable = references.Where(r => r.Length >= 1).ToArray();
        int segments = 1 + rng.NextInt(family == 14 ? 14 : 6);
        long planted = 0;
        for (int s = 0; s < segments && usable.Length > 0; s++)
        {
            string r = usable[rng.NextInt(usable.Length)];
            int length = Math.Min(r.Length, family == 14 ? 40 + rng.NextInt(200) : kmer + rng.NextInt(40));
            int at = rng.NextInt(r.Length - length + 1);
            string piece = r.Substring(at, length);
            if (family == 12 && s > 0 && at + length < r.Length) piece = piece.Length > 4 ? piece[(1 + rng.NextInt(3))..] : piece;
            if (rng.NextInt(family == 9 ? 1 : 4) == 0) piece = RevComp(piece);
            if (rng.NextInt(6) == 0 && piece.Length > 3) piece = piece.Remove(rng.NextInt(piece.Length), 1).Insert(rng.NextInt(piece.Length - 1), S3Random.Word(rng, "ACGT", 1));
            sb.Append(piece);
            planted += piece.Length;
            int gap = family switch
            {
                11 => Math.Max(0, maxGap + rng.NextInt(3) - 1),
                12 => Math.Max(0, diagonalDifference + rng.NextInt(3) - 1),
                _ => rng.NextInt(4) == 0 ? rng.NextInt(130) : rng.NextInt(25),
            };
            sb.Append(S3Random.Word(rng, "ACGT", gap));
        }

        if (family == 10) minCluster = (int)Math.Max(1, planted + rng.NextInt(3) - 1);
        if (family == 12) factor = rng.NextInt(2) == 0 ? 0 : 0.12;
        if (sb.Length == 0) sb.Append(S3Random.Word(rng, "ACGT", 1 + rng.NextInt(30)));
        return sb.ToString();
    }
}

/// <summary>The cases of the anchor level (row R4): anchors and options built to sit on the boundaries of the conditions, and the lengths of the documents for the pooled model; 16 families.</summary>
internal sealed record AnchorCase(string Family, long Index, List<Anchor> Anchors, ChainOptions Options, long[] Lengths)
{
    internal const int FamilyCount = 16;

    private static readonly string[] Names =
    [
        "equal-diagonals", "gap-boundary", "overlap-one-diagonal", "overlap-two-diagonals", "diagonal-boundary", "length-boundary", "duplicates", "repeat-ties",
        "documents-and-strands", "empty-and-one", "threshold-multiples", "inside-overlap", "long-chain", "pooled-border", "zero-options", "dense-soup",
    ];

    internal static string FamilyName(int family) => Names[family];

    private static (long, Anchor[]) Chain(SplitMix64 rng, long document, Strand strand, long reference, long query, int count, Func<int, (long Gap, long Drift, long Length)> next)
    {
        var list = new List<Anchor>();
        long r = reference, q = query;
        for (int i = 0; i < count; i++)
        {
            (long gap, long drift, long length) = next(i);
            list.Add(new Anchor(document, r, q, length, strand));
            q += length + gap;
            r += length + gap + drift;
            if (r < 0) r = 0;
        }

        _ = rng;
        return (q, [.. list]);
    }

    internal static AnchorCase Of(ulong seed, long index)
    {
        int family = (int)(index % FamilyCount);
        SplitMix64 rng = S3Random.For(seed, 391, (ulong)family, (ulong)(index / FamilyCount));
        var anchors = new List<Anchor>();
        long minCluster = new[] { 1, 20, 30, 45, 65, 100 }[rng.NextInt(6)], maxGap = new[] { 0, 5, 30, 60, 90, 150 }[rng.NextInt(6)];
        long difference = new[] { 0, 1, 2, 5, 10, 12 }[rng.NextInt(6)];
        double factor = new[] { 0, 0.05, 0.12, 0.3, 0.5 }[rng.NextInt(5)];
        int documents = family is 8 or 13 or 15 ? 1 + rng.NextInt(4) : 1 + rng.NextInt(2);
        Strand Pick() => rng.NextInt(3) == 0 ? Strand.Reverse : Strand.Forward;
        long Len() => 5 + rng.NextInt(60);
        var lengths = new long[documents];

        switch (family)
        {
            case 0:
                for (int d = 0; d < documents; d++) anchors.AddRange(Chain(rng, d, Pick(), 50 + rng.NextInt(500), rng.NextInt(300), 2 + rng.NextInt(10), _ => (rng.NextInt((int)maxGap + 1), 0, Len())).Item2);
                break;
            case 1:
            {
                long g = maxGap;
                for (int d = 0; d < documents; d++) anchors.AddRange(Chain(rng, d, Pick(), 50 + rng.NextInt(300), rng.NextInt(300), 3 + rng.NextInt(6), _ => (Math.Max(0, g + rng.NextInt(3) - 1), 0, Len())).Item2);
                break;
            }

            case 2:
                for (int d = 0; d < documents; d++) anchors.AddRange(Overlapping(rng, d, Pick(), 0));
                break;
            case 3:
                for (int d = 0; d < documents; d++) anchors.AddRange(Overlapping(rng, d, Pick(), 1 + rng.NextInt(9)));
                break;
            case 4:
            {
                for (int d = 0; d < documents; d++)
                {
                    long sep = rng.NextInt(40), threshold = Math.Max(difference, (long)(factor * sep));
                    long delta = threshold + rng.NextInt(3) - 1;
                    long length = 20 + rng.NextInt(20);
                    long q0 = rng.NextInt(100), r0 = 200 + rng.NextInt(100);
                    Strand s = Pick();
                    anchors.Add(new Anchor(d, r0, q0, length, s));
                    anchors.Add(new Anchor(d, r0 + length + sep + (rng.NextInt(2) == 0 ? delta : -delta), q0 + length + sep, 20 + rng.NextInt(20), s));
                }

                break;
            }

            case 5:
            {
                long total = 0;
                int n = 2 + rng.NextInt(5);
                var lens = Enumerable.Range(0, n).Select(_ => 10 + (long)rng.NextInt(30)).ToArray();
                total = lens.Sum();
                minCluster = Math.Max(1, total + rng.NextInt(3) - 1);
                long q = 5, r = 100;
                for (int i = 0; i < n; i++)
                {
                    anchors.Add(new Anchor(0, r, q, lens[i], Strand.Forward));
                    long gap = rng.NextInt((int)Math.Max(1, maxGap) + 1);
                    q += lens[i] + gap;
                    r += lens[i] + gap;
                }

                break;
            }

            case 6:
            {
                for (int d = 0; d < documents; d++) anchors.AddRange(Chain(rng, d, Pick(), 100, 10, 2 + rng.NextInt(5), _ => (rng.NextInt(20), 0, Len())).Item2);
                int copies = 1 + rng.NextInt(3);
                var original = anchors.ToArray();
                for (int c = 0; c < copies; c++) anchors.AddRange(original.Where(_ => rng.NextInt(2) == 0));
                foreach (Anchor a in original.Where(_ => rng.NextInt(3) == 0)) anchors.Add(a with { Length = Math.Max(1, a.Length + rng.NextInt(9) - 4) });
                break;
            }

            case 7:
            {
                long r0 = 200, q0 = 50;
                int n = 2 + rng.NextInt(6);
                for (int i = 0; i < n; i++)
                {
                    long len = 10 + rng.NextInt(30);
                    switch (rng.NextInt(3))
                    {
                        case 0: anchors.Add(new Anchor(0, r0, q0 + rng.NextInt(25), len, Strand.Forward)); break;
                        case 1: anchors.Add(new Anchor(0, r0 + rng.NextInt(25), q0, len, Strand.Forward)); break;
                        default: anchors.Add(new Anchor(0, r0 + rng.NextInt(40), q0 + rng.NextInt(40), len, Strand.Forward)); break;
                    }
                }

                break;
            }

            case 8:
                for (int d = 0; d < documents; d++)
                {
                    foreach (Strand s in new[] { Strand.Forward, Strand.Reverse })
                        if (rng.NextInt(4) != 0) anchors.AddRange(Chain(rng, d, s, 30 + rng.NextInt(200), rng.NextInt(200), 1 + rng.NextInt(8), _ => (rng.NextInt(60), rng.NextInt(5) - 2, Len())).Item2);
                }

                Shuffle(rng, anchors);
                break;
            case 9:
                if (rng.NextInt(3) != 0) anchors.Add(new Anchor(rng.NextInt(documents), rng.NextInt(100), rng.NextInt(100), 1 + rng.NextInt(100), Pick()));
                break;
            case 10:
            {
                long step = Math.Max(1, new[] { 5L, 10L, 13L }[rng.NextInt(3)]);
                minCluster = step * (1 + rng.NextInt(8));
                maxGap = step * rng.NextInt(6);
                for (int d = 0; d < documents; d++) anchors.AddRange(Chain(rng, d, Pick(), 100, 10, 2 + rng.NextInt(8), _ => (step * rng.NextInt(4), 0, step * (1 + rng.NextInt(5)))).Item2);
                break;
            }

            case 11:
            {
                long l1 = 40 + rng.NextInt(60);
                anchors.Add(new Anchor(0, 100, 100, l1, Strand.Forward));
                long inner = 1 + rng.NextInt(10);
                anchors.Add(new Anchor(0, 100 + rng.NextInt((int)l1 - 5) + 1, 100 + rng.NextInt((int)Math.Max(1, l1 - inner)) + 1, inner, Strand.Forward));
                if (rng.NextInt(2) == 0) anchors.Add(new Anchor(0, 100 + l1 + rng.NextInt(10), 100 + l1 + rng.NextInt(10), 20 + rng.NextInt(30), Strand.Forward));
                break;
            }

            case 12:
                anchors.AddRange(Chain(rng, 0, Pick(), 1000, 500, 200 + rng.NextInt(200), _ => (rng.NextInt(40), rng.NextInt(5) - 2, Len())).Item2);
                for (int i = 0, n = 20 + rng.NextInt(50); i < n; i++) anchors.Add(new Anchor(0, rng.NextInt(1000), 500 + rng.NextInt(1500), Len(), anchors[0].Strand));
                break;
            case 13:
            {
                var lens = new long[documents];
                for (int d = 0; d < documents; d++) lens[d] = 60 + rng.NextInt(200);
                lengths = lens;
                long q = 10;
                Strand s = Pick();
                for (int d = 0; d < documents; d++)
                {
                    long end = lens[d];
                    long len1 = 20 + rng.NextInt(30);
                    anchors.Add(new Anchor(d, end - len1 - rng.NextInt(3), q, len1, s));
                    q += len1 + rng.NextInt(6);
                    long len2 = 20 + rng.NextInt(30);
                    if (d + 1 < documents) { anchors.Add(new Anchor(d + 1, rng.NextInt(3), q, len2, s)); q += len2 + rng.NextInt(6); }
                }

                maxGap = 30 + rng.NextInt(60);
                minCluster = new[] { 1, 40, 65, 100 }[rng.NextInt(4)];
                break;
            }

            case 14:
                maxGap = rng.NextInt(2) == 0 ? 0 : maxGap;
                difference = rng.NextInt(2) == 0 ? 0 : difference;
                factor = rng.NextInt(2) == 0 ? 0 : factor;
                for (int d = 0; d < documents; d++) anchors.AddRange(Chain(rng, d, Pick(), 100, 10, 3 + rng.NextInt(6), _ => (rng.NextInt(3), rng.NextInt(3), Len())).Item2);
                break;
            default:
            {
                int n = 30 + rng.NextInt(50);
                for (int i = 0; i < n; i++) anchors.Add(new Anchor(rng.NextInt(documents), rng.NextInt(200), rng.NextInt(200), 5 + rng.NextInt(36), Pick()));
                break;
            }
        }

        if (family != 13)
        {
            for (int d = 0; d < documents; d++)
            {
                long end = anchors.Where(a => a.DocumentId == d).Select(a => a.ReferenceOffset + a.Length).DefaultIfEmpty(0).Max();
                lengths[d] = end + rng.NextInt(6);
            }
        }
        else
        {
            foreach (Anchor a in anchors) lengths[a.DocumentId] = Math.Max(lengths[a.DocumentId], a.ReferenceOffset + a.Length);
        }

        return new AnchorCase(Names[family], index, anchors, new ChainOptions(minCluster, maxGap, factor, difference), lengths);
    }

    private static IEnumerable<Anchor> Overlapping(SplitMix64 rng, long document, Strand strand, long drift)
    {
        long r = 100 + rng.NextInt(100), q = rng.NextInt(100);
        int n = 2 + rng.NextInt(5);
        for (int i = 0; i < n; i++)
        {
            long len = 10 + rng.NextInt(40);
            yield return new Anchor(document, r, q, len, strand);
            long overlap = 1 + rng.NextInt((int)len - 1);
            q += len - overlap;
            r += len - overlap + drift;
        }
    }

    private static void Shuffle(SplitMix64 rng, List<Anchor> list)
    {
        for (int i = list.Count - 1; i > 0; i--)
        {
            int j = rng.NextInt(i + 1);
            (list[i], list[j]) = (list[j], list[i]);
        }
    }
}
