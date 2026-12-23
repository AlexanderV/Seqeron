using SuffixTree.Esa.Tests.S3.Ms;
using SuffixTree.Esa.Tests.S3.Strands;

namespace SuffixTree.Esa.Tests.S3.Seeds;

/// <summary>A sink that keeps the seeds in a list.</summary>
internal readonly struct SeedListSink(List<Seed> list) : ISeedSink
{
    internal List<Seed> List => list;

    public void Add(in Seed seed) => list.Add(seed);
}

/// <summary>A sink that sums what a timed or counted walk produces, so that the work is not removed.</summary>
internal struct SeedSumSink : ISeedSink
{
    internal long Seeds;
    internal long SumLength;
    internal long SumCount;

    public void Add(in Seed seed)
    {
        Seeds++;
        SumLength += seed.Length;
        SumCount += seed.Count;
    }
}

/// <summary>The glue of the tests of work package S3.5: the instantiations behind one signature, the chunked stream, the comparisons with the oracle and the printed line of the registered rows (<c>S35-REPORT</c>).</summary>
internal static class SeedRun
{
    /// <summary>Every <see cref="ContainerStride"/>-th case of the default stage is also run over an opened container (the rest in memory only).</summary>
    internal const int ContainerStride = 12;

    internal static void Report(string definition, string stage, string backing, Tally tally)
        => TestContext.Out.WriteLine($"S35-REPORT definition={definition} stage={stage} backing={backing} cases={tally.Cases} queries={tally.Queries} values={tally.Positions} differences={tally.Differences}");

    /// <summary>The seeds of one forward-strand call over the instantiation <paramref name="variant"/> (the public path chooses by the index).</summary>
    internal static List<Seed> Find(EsaSuffixTree tree, string query, SeedOptions options, MsVariant variant = MsVariant.Public)
    {
        var sink = new SeedListSink([]);
        switch (variant)
        {
            case MsVariant.Public:
                new SeedFinder(tree, options).Find(query, ref sink);
                break;
            case MsVariant.Narrow:
                SeedFinder.Run(MsNavigators.Narrow(tree.Index), tree.Index, new SpanQuery(query), options, Strand.Forward, ref sink);
                break;
            default:
                SeedFinder.Run(MsNavigators.Long(tree.Index), tree.Index, new SpanQuery(query), options, Strand.Forward, ref sink);
                break;
        }

        return sink.List;
    }

    internal static List<Seed> Strands(EsaSuffixTree tree, string query, SeedOptions options, StrandMode mode, StrandAlphabet alphabet)
    {
        var sink = new SeedListSink([]);
        new SeedFinder(tree, options).Find(query, mode, alphabet, ref sink);
        return sink.List;
    }

    /// <summary>The seeds of the stream: the chunks of <paramref name="chunk"/> symbols in order (the reverse strand from the last chunk to the first), then <c>Finish</c>.</summary>
    internal static List<Seed> Chunked(EsaSuffixTree tree, string query, SeedOptions options, int chunk, Strand strand = Strand.Forward, StrandAlphabet? alphabet = null, long queryOffset = 0)
    {
        using SeedStream stream = SeedStream.Create(tree, options, strand, alphabet, queryOffset);
        var sink = new SeedListSink([]);
        ReadOnlySpan<char> q = query;
        if (strand == Strand.Forward)
        {
            for (int from = 0; from < q.Length; from += chunk) stream.Feed(q.Slice(from, Math.Min(chunk, q.Length - from)), ref sink);
        }
        else
        {
            for (int end = q.Length; end > 0; end -= chunk) stream.Feed(q[Math.Max(0, end - chunk)..end], ref sink);
        }

        Assert.That(stream.Consumed, Is.EqualTo(query.Length));
        stream.Finish(ref sink);
        return sink.List;
    }

    /// <summary>The first difference between the seeds of the product and those of the oracle (in the same order), or null: start, length, count, the re-seed flag, the strand, the interval (empty when the count is above <c>MaxOccurrences</c>) and its positions.</summary>
    internal static string? Diff(List<OracleSeed> expected, List<Seed> actual, EsaSuffixTree tree, SeedOptions options, Strand strand = Strand.Forward)
    {
        if (expected.Count != actual.Count) return $"{actual.Count} seeds against {expected.Count}: [{Show(actual)}] against [{Show(expected)}]";
        for (int i = 0; i < expected.Count; i++)
        {
            OracleSeed e = expected[i];
            Seed a = actual[i];
            if (a.Strand != strand || a.QueryStart != e.QueryStart || a.Length != e.Length || a.Count != e.Count || a.IsReseed != e.IsReseed)
                return $"seed {i}: {a} against ({e.QueryStart}, {e.Length}, count {e.Count}, reseed {e.IsReseed}) on {strand}";
            var found = new long[e.Count + 1];
            int written = MatchingStatistics.Locate(tree, a.Lo, a.Hi, 0, found);
            if (e.Count > options.MaxOccurrences)
            {
                if (a.HasPositions || a.Lo != 0 || a.Hi != -1 || written != 0) return $"seed {i}: {a} holds positions although its count {e.Count} is above MaxOccurrences {options.MaxOccurrences}";
                continue;
            }

            if (!a.HasPositions || a.Hi - a.Lo + 1 != e.Count || written != e.Count) return $"seed {i}: {a} has the interval of {written} positions, expected {e.Count}";
            long[] positions = found[..written];
            Array.Sort(positions);
            if (!positions.SequenceEqual(e.Positions.Select(p => (long)p))) return $"seed {i}: positions [{string.Join(',', positions)}] against [{string.Join(',', e.Positions)}]";
        }

        return null;
    }

    internal static string Show(List<Seed> seeds) => string.Join(' ', seeds.Take(12).Select(s => $"({s.QueryStart},{s.Length},{s.Count}{(s.IsReseed ? ",re" : string.Empty)})"));

    internal static string Show(List<OracleSeed> seeds) => string.Join(' ', seeds.Take(12).Select(s => $"({s.QueryStart},{s.Length},{s.Count}{(s.IsReseed ? ",re" : string.Empty)})"));

    /// <summary>The options of case <paramref name="index"/> that exercise every option and every combination of them over a stream of cases.</summary>
    internal static SeedOptions OptionsOf(long index, int minLength)
    {
        long[] occurrences = [1, 2, 3, 4, 6, 11];
        long[] maxima = [long.MaxValue, 0, 1, 2, 5];
        double[] factors = [0, 1.5, 1.5, 0.5, 1.0, 2.0, 3.0];
        return new SeedOptions(minLength)
        {
            MinOccurrences = occurrences[index % 6],
            MaxOccurrences = maxima[(index / 6) % 5],
            ReseedFactor = factors[(index / 3) % 7],
        };
    }
}
