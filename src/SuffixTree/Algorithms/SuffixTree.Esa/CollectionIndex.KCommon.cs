using System.Globalization;

namespace SuffixTree.Esa;

public sealed partial class CollectionIndex
{
    private const int MaxCandidates = 1 << 24;

    /// <summary>
    /// The k-common substrings of the documents (ADR-006 section 6, Gusfield 1997 section 7.6) in one pass of the counting walk: the depth of every interval is capped at the first separator of its leaves' suffix (the remainder of the document of its first leaf), <c>l(q)</c> is
    /// the largest capped depth of an interval with count at least <c>q</c> (the longest document for <c>q</c> = 1), and the strings are the labels at that depth, read from the text. The result equals <c>SuffixTreeAlgorithms.FindLongestCommonSubstrings</c> for every <c>q</c> (up to its limit of
    /// 60,000 documents) and the brute-force definition of the oracle of S3.1 elsewhere. The counts are not kept: the pass keeps the bit vector of the starts, 8 bytes a document for three arrays and the candidates (the answer). <b>Refused by name in a legacy collection</b>
    /// (the border rule would need a different cap for every leaf of an interval, which one pass cannot give), and when the pass needs more than the budget of the instance.
    /// </summary>
    /// <returns>The lengths and the strings, for every <c>q</c> from 1 to the number of documents.</returns>
    /// <exception cref="NotSupportedException">The collection is legacy; the pass needs more than the budget; the open repeats nest deeper than the budget leaves room for; or the answer has more than 16,777,216 strings.</exception>
    /// <exception cref="InvalidDataException">The container is damaged where the pass reads it.</exception>
    /// <exception cref="ObjectDisposedException">The tree is disposed.</exception>
    public KCommonSubstrings KCommon()
    {
        using EsaSuffixTree.WideReadScope scope = _tree.EnterReaders();
        RequireSeparated("The k-common substrings");
        long n = _textLength, r = _documentCount;
        long bytes = StartsBitVector.BytesFor(n) + (3 * (r + 1) * 8);
        if (bytes > _budget) throw new NotSupportedException(string.Create(CultureInfo.InvariantCulture, $"the k-common substrings of {r} documents over {n} letters need {bytes} bytes (the bit vector of the starts, 0.133 bytes a letter, and 24 bytes a document), more than the {_budget} bytes that this CollectionIndex may use: split the collection"));
        long maxLength = 0;
        for (long k = 0; k < r; k++) maxLength = Math.Max(maxLength, _map.Length(k));
        var longest = new List<long>();
        if (maxLength > 0)
        {
            for (long k = 0; k < r; k++)
            {
                if (_map.Length(k) == maxLength) longest.Add(k);
            }
        }

        var best = new long[r + 1];
        var collector = new Collector();
        var lookup = new StartsBitVector(_map, n);
        var sink = new KCommonSink(_tree.Index.Sa, lookup, _map, n, r, best, collector);
        ColourPass.Run(_tree.Index, r, lookup, Math.Max(MinimumFrames, (_budget - bytes) / FrameBytes), ref sink);
        var lengths = new long[r + 1];
        for (long q = r; q >= 2; q--) lengths[q] = Math.Max(best[q], q < r ? lengths[q + 1] : 0);
        lengths[1] = Math.Max(maxLength, r >= 2 ? lengths[2] : 0);
        collector.Compact(best);
        return new KCommonSubstrings(_tree, _map, lengths, [.. longest], collector.Counts[..collector.Size], collector.Depths[..collector.Size], collector.Positions[..collector.Size]);
    }

    /// <summary>The candidate strings of the pass: (count, depth, text position) of the intervals that held the best depth of their count when they were closed.</summary>
    private sealed class Collector
    {
        private int _compactAt = 1024;

        internal long[] Counts { get; private set; } = new long[1024];

        internal long[] Depths { get; private set; } = new long[1024];

        internal long[] Positions { get; private set; } = new long[1024];

        internal int Size { get; private set; }

        internal void Add(long count, long depth, long position, long[] best)
        {
            if (Size == Counts.Length)
            {
                int capacity = Counts.Length * 2;
                Counts = Resize(Counts, capacity);
                Depths = Resize(Depths, capacity);
                Positions = Resize(Positions, capacity);
            }

            Counts[Size] = count;
            Depths[Size] = depth;
            Positions[Size] = position;
            Size++;
            if (Size >= _compactAt) Compact(best);
        }

        /// <summary>Drops the candidates that a later interval of the same count has beaten, and refuses an answer that is too large to keep.</summary>
        internal void Compact(long[] best)
        {
            int kept = 0;
            for (int i = 0; i < Size; i++)
            {
                if (Depths[i] != best[Counts[i]]) continue;
                Counts[kept] = Counts[i];
                Depths[kept] = Depths[i];
                Positions[kept] = Positions[i];
                kept++;
            }

            Size = kept;
            if (kept > MaxCandidates) throw new NotSupportedException(string.Create(CultureInfo.InvariantCulture, $"the answer of the k-common substrings has more than {MaxCandidates} strings: the collection is too repetitive to keep it"));
            _compactAt = Math.Max(1024, 2 * kept);
        }

        private static long[] Resize(long[] source, int capacity)
        {
            var result = new long[capacity];
            Array.Copy(source, result, source.Length);
            return result;
        }
    }

    private readonly struct KCommonSink(SaView sa, StartsBitVector lookup, DocumentMap map, long n, long documents, long[] best, Collector collector) : IColourSink
    {
        public void Interval(long first, long lb, long ell, long parentEll, long count)
        {
            if (count < 2 || ell < best[count]) return;
            long position = sa[lb];
            if ((ulong)position >= (ulong)n) throw ColourReader.DamagedPosition(lb, position, n);
            long document = lookup.Colour(position);
            if (document < 0) return;
            long end = document + 1 < documents ? map.Start(document + 1) - 1 : n;
            long depth = Math.Min(ell, end - position);
            if (depth <= parentEll || depth < best[count]) return;
            best[count] = depth;
            collector.Add(count, depth, position, best);
        }
    }
}
