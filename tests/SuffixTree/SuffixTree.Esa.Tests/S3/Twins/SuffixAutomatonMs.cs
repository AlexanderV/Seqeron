namespace SuffixTree.Esa.Tests.S3;

/// <summary>
/// The twin of D1 (matching statistics): a suffix automaton of the REVERSED text walked by the REVERSED query. The longest suffix of rev(Q)[0..j] that occurs in rev(T) is the
/// reverse of the longest prefix of Q[L-1-j..] that occurs in T, so <c>ms[i]</c> is the length that the walk holds after reading j = L - 1 - i letters; the number of occurrences is the
/// automaton's end-position count of the state reached, and the occurrences are its end positions e' mapped to the start positions n - 1 - e'. It shares no code with
/// <see cref="MatchingStatisticsByDefinition"/>, with the ESA or with the Ukkonen tree.
/// </summary>
public static class SuffixAutomatonMs
{
    /// <summary>The matching statistics of <paramref name="query"/> against <paramref name="text"/> by the automaton of the reversed text.</summary>
    public static MsResult Compute(string text, string query, bool positions)
    {
        ArgumentNullException.ThrowIfNull(text);
        ArgumentNullException.ThrowIfNull(query);
        int n = text.Length, length = query.Length;
        var automaton = new Automaton(text);
        var lengths = new int[length];
        var counts = new int[length];
        var all = new int[length][];
        int state = 0, matched = 0;
        var cache = new Dictionary<int, int[]>();
        for (int j = 0; j < length; j++)
        {
            int i = length - 1 - j;
            char c = query[i];
            int letter = automaton.LetterOf(c);
            if (letter < 0)
            {
                state = 0;
                matched = 0;
            }
            else
            {
                while (state != 0 && automaton.Next(state, letter) < 0)
                {
                    state = automaton.Link[state];
                    matched = automaton.Len[state];
                }

                int next = automaton.Next(state, letter);
                if (next >= 0)
                {
                    state = next;
                    matched++;
                }
                else
                {
                    state = 0;
                    matched = 0;
                }
            }

            lengths[i] = matched;
            if (matched == 0)
            {
                all[i] = [];
                continue;
            }

            counts[i] = automaton.Count[state];
            if (!positions)
            {
                all[i] = [];
                continue;
            }

            if (!cache.TryGetValue(state, out int[]? list))
            {
                list = automaton.EndPositions(state).Select(e => n - 1 - e).Order().ToArray();
                cache[state] = list;
            }

            all[i] = list;
        }

        return new MsResult(lengths, counts, positions ? all : null);
    }

    private sealed class Automaton
    {
        private readonly Dictionary<char, int> _letters = [];
        private readonly int _width;
        private readonly int[] _next;
        private readonly List<int> _firstEnd = [];

        public Automaton(string text)
        {
            foreach (char c in text)
                if (!_letters.ContainsKey(c)) _letters[c] = _letters.Count;
            _width = Math.Max(1, _letters.Count);
            int capacity = (2 * text.Length) + 2;
            _next = new int[capacity * _width];
            Array.Fill(_next, -1);
            Len = new int[capacity];
            Link = new int[capacity];
            Count = new int[capacity];
            Link[0] = -1;
            int states = 1, last = 0;
            _firstEnd.Add(-1);
            for (int k = 0; k < text.Length; k++)
            {
                // the reversed text is read from its start: letter k of rev(T) is T[n - 1 - k]
                int letter = _letters[text[text.Length - 1 - k]];
                int cur = states++;
                Len[cur] = Len[last] + 1;
                Count[cur] = 1;
                _firstEnd.Add(k);
                int p = last;
                while (p != -1 && _next[(p * _width) + letter] < 0)
                {
                    _next[(p * _width) + letter] = cur;
                    p = Link[p];
                }

                if (p == -1)
                {
                    Link[cur] = 0;
                }
                else
                {
                    int q = _next[(p * _width) + letter];
                    if (Len[p] + 1 == Len[q])
                    {
                        Link[cur] = q;
                    }
                    else
                    {
                        int clone = states++;
                        Len[clone] = Len[p] + 1;
                        Array.Copy(_next, q * _width, _next, clone * _width, _width);
                        Link[clone] = Link[q];
                        _firstEnd.Add(-1);
                        while (p != -1 && _next[(p * _width) + letter] == q)
                        {
                            _next[(p * _width) + letter] = clone;
                            p = Link[p];
                        }

                        Link[q] = clone;
                        Link[cur] = clone;
                    }
                }

                last = cur;
            }

            StateCount = states;
            // end-position counts: children before parents (by decreasing length)
            int[] order = [.. Enumerable.Range(0, states).OrderByDescending(s => Len[s])];
            foreach (int s in order)
                if (s != 0) Count[Link[s]] += Count[s];
        }

        public int[] Len { get; }

        public int[] Link { get; }

        public int[] Count { get; }

        public int StateCount { get; }

        public int LetterOf(char c) => _letters.TryGetValue(c, out int id) ? id : -1;

        public int Next(int state, int letter) => _next[(state * _width) + letter];

        /// <summary>The end positions (in the reversed text) of the state: the creation steps of the non-clone states of its subtree of suffix links.</summary>
        public IEnumerable<int> EndPositions(int state)
        {
            var result = new List<int>();
            for (int s = 1; s < StateCount; s++)
            {
                if (_firstEnd[s] < 0) continue;
                for (int a = s; a > 0; a = Link[a])
                {
                    if (a != state) continue;
                    result.Add(_firstEnd[s]);
                    break;
                }
            }

            return result;
        }
    }
}
