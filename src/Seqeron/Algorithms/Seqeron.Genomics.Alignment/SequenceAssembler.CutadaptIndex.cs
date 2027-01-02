namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-TRIM-001 (B10 R25b, F2340; R26b, F2450) - cutadapt's adapter index for anchored adapters, as cutadapt 5.2 (the port's reference) builds it:
// modifiers.py AdapterCutter._regroup_into_indexed_adapters (indexed as soon as there are two anchored 5' or two anchored 3' adapters), adapters.py AdapterIndex
// (at most three errors; affixes that two adapters claim with the same number of matches are removed, so such reads are not trimmed), IndexedPrefixAdapters /
// IndexedSuffixAdapters, _align.pyx edit_environment / hamming_sphere. cutadapt 4.4 (opt-in cutadapt44Index): indexed only above five anchored adapters, at most
// two errors, an ambiguous affix goes to the first adapter. Sources read as text.
// The index is not only a speed-up: it scores a match by its number of matching bases and moves the indexed adapters behind the others, so its results differ from --no-index.
public static partial class SequenceAssembler
{
    private const int Cutadapt44IndexingThreshold = 5;
    private const int AdapterIndexMaxStrings = 10_000_000;
    private const string AdapterIndexTooLarge = "The adapter index would hold more than 10 million strings; set AdapterIndex = false (cutadapt --no-index).";

    /// <summary>A compiled adapter at another place of the search list than its index in the input list (cutadapt's regrouping).</summary>
    private sealed class ReindexedAdapter : ICompiledAdapter
    {
        private readonly ICompiledAdapter _inner;
        private readonly int _index;

        public ReindexedAdapter(ICompiledAdapter inner, int index) => (_inner, _index) = (inner, index);

        public RoundMatch? MatchRound(string read, int index) => _inner.MatchRound(read, _index);
    }

    // modifiers.py AdapterCutter._regroup_into_indexed_adapters
    private static ICompiledAdapter[] RegroupIntoIndexedAdapters(ICompiledAdapter[] compiled, bool cutadapt44Index)
    {
        var prefix = new List<int>();
        var suffix = new List<int>();
        var other = new List<int>();
        int maxErrors = cutadapt44Index ? 2 : 3;
        int threshold = cutadapt44Index ? Cutadapt44IndexingThreshold : 1;
        for (int i = 0; i < compiled.Length; i++)
        {
            if (compiled[i] is CompiledAdapter a && a.IsIndexable(AdapterType.AnchoredFront, maxErrors)) prefix.Add(i);
            else if (compiled[i] is CompiledAdapter b && b.IsIndexable(AdapterType.AnchoredBack, maxErrors)) suffix.Add(i);
            else other.Add(i);
        }

        if (prefix.Count <= threshold && suffix.Count <= threshold)
            return compiled;

        var result = new List<ICompiledAdapter>();
        foreach (int i in other) result.Add(new ReindexedAdapter(compiled[i], i));
        foreach (var (group, isPrefix) in new[] { (prefix, true), (suffix, false) })
        {
            if (group.Count > 1)
                result.Add(new CompiledAdapterIndex(group.Select(i => ((CompiledAdapter)compiled[i], i)).ToList(), isPrefix, cutadapt44Index));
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

        public CompiledAdapterIndex(IReadOnlyList<(CompiledAdapter Adapter, int Index)> adapters, bool prefix, bool cutadapt44Index)
        {
            _prefix = prefix;
            var lengths = new HashSet<int>();
            var ambiguous = new HashSet<string>(StringComparer.Ordinal);
            long budget = AdapterIndexMaxStrings;
            foreach (var (adapter, position) in adapters)
            {
                string sequence = adapter.Sequence;
                int k = (int)(adapter.MaxErrorRate * sequence.Length);
                var environment = adapter.Indels ? EditEnvironment(sequence, k) : HammingEnvironment(sequence, k);
                foreach (var (s, errors, matches) in environment)
                {
                    if (--budget < 0)
                        throw new ArgumentException(AdapterIndexTooLarge);
                    bool present = _index.TryGetValue(s, out var old);
                    if (present && matches < old.Matches)
                        continue;
                    // 5.2: a tie makes the affix ambiguous and the later entry replaces the earlier one; 4.4: the first entry stays
                    if (present && !cutadapt44Index && matches == old.Matches)
                        ambiguous.Add(s);
                    if (!present || !cutadapt44Index)
                        _index[s] = (adapter, position, errors, matches);
                    lengths.Add(s.Length);
                }
            }

            foreach (string s in ambiguous)
                _index.Remove(s);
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

                // adapters.py: "if best_m == -1: return None" (an N lookup can score -1 or less)
                if (best is null || bestMatches == -1) return null;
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

    // _align.pyx hamming_sphere for every distance 0..k (k <= 3 for an indexable adapter)
    private static IEnumerable<(string S, int Errors, int Matches)> HammingEnvironment(string s, int k)
    {
        var buffer = s.ToCharArray();
        for (int e = 0; e <= Math.Min(k, s.Length); e++)
            foreach (var t in HammingSphere(buffer, 0, e))
                yield return (t, e, s.Length - e);
    }

    // every string that differs from buffer in exactly k positions at or after 'from' (alphabet ACGT)
    private static IEnumerable<string> HammingSphere(char[] buffer, int from, int k)
    {
        if (k == 0)
        {
            yield return new string(buffer);
            yield break;
        }

        for (int i = from; i <= buffer.Length - k; i++)
        {
            char original = buffer[i];
            foreach (char c in "ACGT")
            {
                if (c == original)
                    continue;
                buffer[i] = c;
                foreach (var t in HammingSphere(buffer, i + 1, k - 1))
                    yield return t;
            }

            buffer[i] = original;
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

        void Record(int i)
        {
            if (costs[i][n] > k) return;
            result.Add((new string(chars, 0, i), costs[i][n], matches[i][n]));
            if (result.Count > AdapterIndexMaxStrings)
                throw new ArgumentException(AdapterIndexTooLarge);
        }

        // Depth-first over the strings in ACGT order. An explicit stack: the depth is the adapter length + k.
        var stack = new Stack<(int Row, int Next)>();
        Record(0);
        if (n + k > 0) stack.Push((0, 0));
        while (stack.Count > 0)
        {
            var (i, next) = stack.Pop();
            if (next == Acgt.Length) continue;
            stack.Push((i, next + 1));
            char ch = Acgt[next];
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

            Record(row);
            if (min <= k && row < n + k) stack.Push((row, 0));
        }

        return result;
    }
}
