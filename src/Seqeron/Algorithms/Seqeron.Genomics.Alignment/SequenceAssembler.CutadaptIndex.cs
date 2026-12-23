namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-TRIM-001 (B10 R25b, F2340) - cutadapt's adapter index for many anchored adapters (cutadapt 4.4 modifiers.py AdapterCutter._regroup_into_indexed_adapters,
// adapters.py IndexedAdapters / IndexedPrefixAdapters / IndexedSuffixAdapters, _align.pyx edit_environment / hamming_sphere), read as text from the installed apt package.
// The index is not only a speed-up: it assigns every read affix to the FIRST adapter (in command-line order) whose edit (or Hamming) neighbourhood contains it, scores a
// match by its number of matching bases, and moves the indexed adapters behind the others, so its results differ from --no-index.
public static partial class SequenceAssembler
{
    private const int CutadaptIndexingThreshold = 5;

    /// <summary>A compiled adapter at another place of the search list than its index in the input list (cutadapt's regrouping).</summary>
    private sealed class ReindexedAdapter : ICompiledAdapter
    {
        private readonly ICompiledAdapter _inner;
        private readonly int _index;

        public ReindexedAdapter(ICompiledAdapter inner, int index) => (_inner, _index) = (inner, index);

        public RoundMatch? MatchRound(string read, int index) => _inner.MatchRound(read, _index);
    }

    // modifiers.py AdapterCutter._regroup_into_indexed_adapters
    private static ICompiledAdapter[] RegroupIntoIndexedAdapters(IReadOnlyList<IAdapterSpec> specs, ICompiledAdapter[] compiled)
    {
        var prefix = new List<int>();
        var suffix = new List<int>();
        var other = new List<int>();
        for (int i = 0; i < compiled.Length; i++)
        {
            if (compiled[i] is CompiledAdapter a && a.IsIndexable(AdapterType.AnchoredFront)) prefix.Add(i);
            else if (compiled[i] is CompiledAdapter b && b.IsIndexable(AdapterType.AnchoredBack)) suffix.Add(i);
            else other.Add(i);
        }

        if (prefix.Count <= CutadaptIndexingThreshold && suffix.Count <= CutadaptIndexingThreshold)
            return compiled;

        var result = new List<ICompiledAdapter>();
        foreach (int i in other) result.Add(new ReindexedAdapter(compiled[i], i));
        foreach (var (group, isPrefix) in new[] { (prefix, true), (suffix, false) })
        {
            if (group.Count > 1)
                result.Add(new CompiledAdapterIndex(group.Select(i => ((CompiledAdapter)compiled[i], i)).ToList(), isPrefix));
            else
                foreach (int i in group) result.Add(new ReindexedAdapter(compiled[i], i));
        }

        return result.ToArray();
    }

    // adapters.py IndexedPrefixAdapters / IndexedSuffixAdapters
    private sealed class CompiledAdapterIndex : ICompiledAdapter
    {
        private readonly Dictionary<string, (CompiledAdapter Adapter, int Index, int Errors, int Matches)> _index = new(StringComparer.Ordinal);
        private readonly int[] _lengths;
        private readonly bool _prefix;

        public CompiledAdapterIndex(IReadOnlyList<(CompiledAdapter Adapter, int Index)> adapters, bool prefix)
        {
            _prefix = prefix;
            var lengths = new HashSet<int>();
            long budget = 4_000_000;
            foreach (var (adapter, position) in adapters)
            {
                string sequence = adapter.Sequence;
                int k = (int)(adapter.MaxErrorRate * sequence.Length);
                var environment = adapter.Indels ? EditEnvironment(sequence, k) : HammingEnvironment(sequence, k);
                foreach (var (s, errors, matches) in environment)
                {
                    if (--budget < 0)
                        throw new ArgumentException("The adapter index would hold more than 4 million strings; set AdapterIndex = false.");
                    if (_index.TryGetValue(s, out var old))
                    {
                        if (matches < old.Matches) continue;
                    }
                    else
                    {
                        _index[s] = (adapter, position, errors, matches);
                    }

                    lengths.Add(s.Length);
                }
            }

            _lengths = lengths.OrderByDescending(x => x).ToArray();
        }

        private string Affix(string s, int n)
        {
            if (n >= s.Length) return s;
            if (_prefix) return s[..n];
            return n == 0 ? s : s[^n..];   // Python s[-0:] is the whole string
        }

        private (int Index, CompiledAdapter Adapter, int Errors, int Matches)? Lookup(string affix)
        {
            if (affix.Contains('N'))
            {
                // _lookup_with_n: look the affix up with A for N, then align that adapter to the affix
                if (!_index.TryGetValue(affix.Replace('N', 'A'), out var r)) return null;
                var m = r.Adapter.MatchTo(affix, r.Index);
                if (m is null) return null;
                return (r.Index, r.Adapter, m.Value.Errors, m.Value.Score);
            }

            if (!_index.TryGetValue(affix, out var hit)) return null;
            return (hit.Index, hit.Adapter, hit.Errors, hit.Matches);
        }

        public RoundMatch? MatchRound(string read, int index)
        {
            string affix = SequenceCase.ToUpperAscii(read);
            (int Index, CompiledAdapter Adapter, int Errors, int Matches)? best = null;
            int bestLength = 0, bestMatches = -1, bestErrors = 1000;
            if (_lengths.Length == 1)
            {
                best = Lookup(Affix(affix, _lengths[0]));
                if (best is null) return null;
                (bestLength, bestMatches, bestErrors) = (_lengths[0], best.Value.Matches, best.Value.Errors);
            }
            else
            {
                foreach (int length in _lengths)
                {
                    if (length < bestMatches) break;
                    affix = Affix(affix, length);
                    var hit = Lookup(affix);
                    if (hit is not { } h) continue;
                    if (h.Matches > bestMatches || (h.Matches == bestMatches && h.Errors < bestErrors))
                        (best, bestLength, bestMatches, bestErrors) = (h, length, h.Matches, h.Errors);
                }

                if (best is null) return null;
            }

            var (position, adapter, _, _) = best.Value;
            int n = adapter.Sequence.Length;
            if (_prefix)
            {
                var m = new AdapterMatch(position, AdapterType.AnchoredFront, true, 0, bestLength, 0, n, bestMatches, bestErrors);
                int cut = Math.Min(bestLength, read.Length);
                return new RoundMatch(m, cut, read.Length, 0, read.Length) { Unclamped = bestLength > read.Length ? (bestLength, read.Length) : null };
            }

            int start = read.Length - bestLength;
            var back = new AdapterMatch(position, AdapterType.AnchoredBack, false, start, read.Length, 0, n, bestMatches, bestErrors);
            int stop = start >= 0 ? start : Math.Max(0, read.Length + start);   // Python read[:negative]
            return new RoundMatch(back, 0, stop, 0, read.Length) { Unclamped = start < 0 ? (0, start) : null };
        }
    }

    // _align.pyx hamming_sphere for every distance 0..k (k <= 2 for an indexable adapter)
    private static IEnumerable<(string S, int Errors, int Matches)> HammingEnvironment(string s, int k)
    {
        const string Acgt = "ACGT";
        int n = s.Length;
        yield return (s, 0, n);
        static string With(string source, int position, char c) => string.Concat(source.AsSpan(0, position), [c], source.AsSpan(position + 1));
        if (k >= 1)
            for (int i = 0; i < n; i++)
                foreach (char c in Acgt)
                    if (s[i] != c)
                        yield return (With(s, i, c), 1, n - 1);

        if (k >= 2)
            for (int i = 0; i < n; i++)
                foreach (char c1 in Acgt)
                {
                    if (s[i] == c1) continue;
                    string first = With(s, i, c1);
                    for (int j = i + 1; j < n; j++)
                        foreach (char c2 in Acgt)
                            if (s[j] != c2)
                                yield return (With(first, j, c2), 2, n - 2);
                }
    }

    // _align.pyx edit_environment: every string within edit distance k of t with the matches of the alignment the DP picks (diagonal, then left, then up)
    private static List<(string S, int Errors, int Matches)> EditEnvironment(string t, int k)
    {
        int n = t.Length;
        var result = new List<(string, int, int)>();
        var costs = new int[n + k + 1][];
        var matches = new int[n + k + 1][];
        for (int i = 0; i <= n + k; i++)
        {
            costs[i] = new int[n + 1];
            matches[i] = new int[n + 1];
            costs[i][0] = i;
        }

        for (int j = 0; j <= n; j++) costs[0][j] = j;
        var chars = new char[n + k];
        const string Acgt = "ACGT";

        void Visit(int i, int minCost)
        {
            if (costs[i][n] <= k)
            {
                result.Add((new string(chars, 0, i), costs[i][n], matches[i][n]));
                if (result.Count > 4_000_000)
                    throw new ArgumentException("The adapter index would hold more than 4 million strings; set AdapterIndex = false.");
            }

            if (minCost > k || i >= n + k) return;
            foreach (char ch in Acgt)
            {
                chars[i] = ch;
                int row = i + 1, min = int.MaxValue;
                var cur = costs[row];
                var prev = costs[i];
                // banded as the Cython code: cells outside the band hold k + 1
                for (int j = 1; j <= n; j++) { cur[j] = k + 1; matches[row][j] = 0; }
                for (int j = Math.Max(1, row - k); j < Math.Min(n + 1, row + k + 1); j++)
                {
                    int match = t[j - 1] == ch ? 0 : 1;
                    int diag = prev[j - 1] + match, left = cur[j - 1] + 1, up = prev[j] + 1;
                    int c, m;
                    if (diag <= left && diag <= up) (c, m) = (diag, matches[i][j - 1] + (1 - match));
                    else if (left <= up) (c, m) = (left, matches[row][j - 1]);
                    else (c, m) = (up, matches[i][j]);
                    cur[j] = c;
                    matches[row][j] = m;
                    min = Math.Min(min, c);
                }

                Visit(row, min);
            }
        }

        Visit(0, 0);
        return result;
    }
}
