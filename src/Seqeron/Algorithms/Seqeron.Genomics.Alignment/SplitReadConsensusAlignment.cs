namespace Seqeron.Genomics.Alignment;

// The alignment kernels of DELLY's split-read consensus stage, ported from dellytools/delly 2.8.5
// (BSD-3-Clause, Copyright (c) 2012- European Molecular Biology Laboratory): msa.h, align.h, gotoh.h, needle.h
// (longNeedle) and split.h (splitAlign, longestHomology's banded edit distance); edlib's (MIT, Martin Sosic)
// infix/prefix edit-distance locations and traceback order are reproduced by a plain dynamic program.
//
// SequenceAligner was checked first: its progressive profile aligner is linear-gap with averaged pair scores and
// penalised end gaps, and none of its aligners performs the forward/reverse split join or uses these traceback
// orders, so it cannot reproduce DELLY. The plain LCS score is taken from SequenceAligner.GlobalAlign.
internal static class SplitReadConsensusAlignment
{
    #region Multiple alignment and consensus (msa.h)

    /// <summary>
    /// Progressive multiple alignment (LCS similarity, UPGMA guide tree, end-gap-free affine profile alignment)
    /// and coverage-filtered majority consensus of at least two sequences.
    /// </summary>
    internal static string MsaConsensus(IReadOnlyList<string> sequences, int minCliqueSize)
    {
        int num = sequences.Count;
        if (num < 2)
            throw new ArgumentException("At least two sequences are required.", nameof(sequences));

        int size = 2 * num + 1;
        var distance = new int[size, size];
        for (int i = 0; i < size; i++)
        {
            for (int j = i + 1; j < size; j++)
                distance[i, j] = -1;
        }

        var lcsScoring = new ScoringMatrix(Match: 1, Mismatch: 0, GapOpen: 0, GapExtend: 0);
        for (int i = 0; i < num; i++)
        {
            for (int j = i + 1; j < num; j++)
            {
                int minLength = Math.Min(sequences[i].Length, sequences[j].Length);
                distance[i, j] = minLength == 0
                    ? 0
                    : SequenceAligner.GlobalAlign(sequences[i], sequences[j], lcsScoring).Score * 100 / minLength;
            }
        }

        // UPGMA: node -> (parent, left child, right child).
        var parent = new int[size];
        var left = new int[size];
        var right = new int[size];
        Array.Fill(parent, -1);
        Array.Fill(left, -1);
        Array.Fill(right, -1);

        int nn = num;
        for (; nn < size; nn++)
        {
            int best = -1, di = 0, dj = 0;
            for (int i = 0; i < nn; i++)
            {
                for (int j = i + 1; j < nn; j++)
                {
                    if (distance[i, j] > best)
                    {
                        best = distance[i, j];
                        di = i;
                        dj = j;
                    }
                }
            }

            if (best == -1)
                break;

            parent[di] = parent[dj] = nn;
            left[nn] = di;
            right[nn] = dj;
            for (int i = 0; i < nn; i++)
            {
                if (parent[i] == -1)
                {
                    distance[i, nn] = ((di < i ? distance[di, i] : distance[i, di]) +
                                       (dj < i ? distance[dj, i] : distance[i, dj])) / 2;
                }
            }

            for (int i = 0; i < di; i++) distance[i, di] = -1;
            for (int i = di + 1; i <= nn; i++) distance[di, i] = -1;
            for (int i = 0; i < dj; i++) distance[i, dj] = -1;
            for (int i = dj + 1; i <= nn; i++) distance[dj, i] = -1;
        }

        char[][] alignment = Align(nn - 1);
        return Consensus(alignment, minCliqueSize);

        char[][] Align(int node) =>
            left[node] == -1
                ? new[] { sequences[node].ToCharArray() }
                : AlignProfilesEndGapFree(Align(left[node]), Align(right[node]));
    }

    private static string Consensus(char[][] alignment, int minCliqueSize)
    {
        int rows = alignment.Length, columns = alignment[0].Length;
        var ranges = alignment.Select(ResidueRange).ToArray();
        int threshold = Math.Max(2, Math.Min(minCliqueSize, rows));

        var consensus = new System.Text.StringBuilder(columns);
        Span<int> count = stackalloc int[5]; // A C G T other
        for (int j = 0; j < columns; j++)
        {
            count.Clear();
            int coverage = 0;
            for (int i = 0; i < rows; i++)
            {
                if (j < ranges[i].First || j > ranges[i].Last)
                    continue;
                coverage++;
                int code = BaseCode(alignment[i][j]);
                count[code is >= 0 and < 4 ? code : 4]++;
            }

            if (coverage < threshold)
                continue;

            int max = 0;
            for (int k = 1; k < 5; k++)
            {
                if (count[k] > count[max])
                    max = k;
            }

            if (max < 4)
                consensus.Append("ACGT"[max]);
        }

        return consensus.ToString();
    }

    private static (int First, int Last) ResidueRange(char[] row)
    {
        int first = 0, last = -1;
        for (int j = 0; j < row.Length; j++)
        {
            if (row[j] != '-')
                last = j;
            else if (last == -1)
                first = j + 1;
        }

        return (first, last);
    }

    private static int BaseCode(char c) => c switch
    {
        'A' or 'a' => 0,
        'C' or 'c' => 1,
        'G' or 'g' => 2,
        'T' or 't' => 3,
        'N' or 'n' => 4,
        '-' => 5,
        _ => -1
    };

    /// <summary>Base frequencies per column over the rows that cover it (align.h <c>_createProfile</c>).</summary>
    private static float[][] CreateProfile(char[][] alignment)
    {
        int columns = alignment[0].Length;
        var ranges = alignment.Select(ResidueRange).ToArray();
        var profile = new float[columns][];
        for (int j = 0; j < columns; j++)
        {
            var frequencies = new float[6];
            int sum = 0;
            for (int i = 0; i < alignment.Length; i++)
            {
                if (j < ranges[i].First || j > ranges[i].Last)
                    continue;
                int code = BaseCode(alignment[i][j]);
                if (code < 0)
                    continue;
                frequencies[code] += 1;
                sum++;
            }

            for (int k = 0; k < 6; k++)
                frequencies[k] /= sum;
            profile[j] = frequencies;
        }

        return profile;
    }

    // DELLY's default consensus alignment score (-s): match 5, mismatch -4, gap open -10, gap extension -1.
    private const int Match = 5;
    private const int Mismatch = -4;
    private const int GapOpen = -10;
    private const int GapExtension = -1;
    private const int Infinity = 1_000_000;

    /// <summary>
    /// Affine-gap alignment of two profiles with free end gaps in both (gotoh.h with AlignConfig&lt;true, true&gt;).
    /// Traceback prefers a gap in the first profile, then a gap in the second, then the diagonal.
    /// </summary>
    internal static char[][] AlignProfilesEndGapFree(char[][] a1, char[][] a2)
    {
        int m = a1[0].Length, n = a2[0].Length;
        bool single = a1.Length == 1 && a2.Length == 1;
        float[][]? p1 = single ? null : CreateProfile(a1);
        float[][]? p2 = single ? null : CreateProfile(a2);

        var s = new int[n + 1];
        var v = new int[n + 1];
        int horizontal = 0, previousSubstitution = 0;
        long cells = (long)(m + 1) * (n + 1);
        var trace = new byte[cells]; // 1: horizontal opened, 2: vertical opened, 4: best is horizontal, 8: vertical
        int width = n + 1;

        for (int row = 0; row <= m; row++)
        {
            for (int col = 0; col <= n; col++)
            {
                int cell = row * width + col;
                if (row == 0 && col == 0)
                {
                    s[0] = 0;
                    v[0] = -Infinity;
                    horizontal = -Infinity;
                    trace[cell] = 1 | 2;
                }
                else if (row == 0)
                {
                    v[col] = -Infinity;
                    s[col] = horizontal = HorizontalGap(0, GapOpen + col * GapExtension);
                    trace[cell] = 4;
                }
                else if (col == 0)
                {
                    horizontal = -Infinity;
                    s[0] = VerticalGap(0, GapOpen + row * GapExtension);
                    previousSubstitution = row == 1 ? 0 : VerticalGap(0, GapOpen + (row - 1) * GapExtension);
                    v[0] = VerticalGap(0, GapOpen + row * GapExtension);
                    trace[cell] = 8;
                }
                else
                {
                    int previousHorizontal = horizontal;
                    int previousVertical = v[col];
                    int diagonal = previousSubstitution;
                    previousSubstitution = s[col];
                    horizontal = Math.Max(s[col - 1] + HorizontalGap(row, GapOpen + GapExtension),
                        previousHorizontal + HorizontalGap(row, GapExtension));
                    v[col] = Math.Max(previousSubstitution + VerticalGap(col, GapOpen + GapExtension),
                        previousVertical + VerticalGap(col, GapExtension));
                    s[col] = Math.Max(Math.Max(diagonal + Score(row - 1, col - 1), horizontal), v[col]);

                    int flags = 0;
                    if (s[col] == horizontal) flags |= 4;
                    else if (s[col] == v[col]) flags |= 8;
                    if (horizontal != previousHorizontal + HorizontalGap(row, GapExtension)) flags |= 1;
                    if (v[col] != previousVertical + VerticalGap(col, GapExtension)) flags |= 2;
                    trace[cell] = (byte)flags;
                }
            }
        }

        var backtrace = new List<char>(m + n);
        int r = m, c = n;
        char state = 's';
        while (r > 0 || c > 0)
        {
            int flags = trace[r * width + c];
            if (state == 's')
            {
                if ((flags & 4) != 0) state = 'h';
                else if ((flags & 8) != 0) state = 'v';
                else
                {
                    r--;
                    c--;
                    backtrace.Add('s');
                }
            }
            else if (state == 'h')
            {
                if ((flags & 1) != 0) state = 's';
                c--;
                backtrace.Add('h');
            }
            else
            {
                if ((flags & 2) != 0) state = 's';
                r--;
                backtrace.Add('v');
            }
        }

        var result = new char[a1.Length + a2.Length][];
        for (int i = 0; i < result.Length; i++)
            result[i] = new char[backtrace.Count];

        int index1 = 0, index2 = 0;
        for (int column = 0; column < backtrace.Count; column++)
        {
            char op = backtrace[backtrace.Count - 1 - column];
            for (int i = 0; i < a1.Length; i++)
                result[i][column] = op == 'h' ? '-' : a1[i][index1];
            for (int i = 0; i < a2.Length; i++)
                result[a1.Length + i][column] = op == 'v' ? '-' : a2[i][index2];
            if (op != 'h') index1++;
            if (op != 'v') index2++;
        }

        return result;

        int HorizontalGap(int row, int cost) => row == 0 || row == m ? 0 : cost;

        int VerticalGap(int col, int cost) => col == 0 || col == n ? 0 : cost;

        int Score(int row, int col)
        {
            if (single)
                return a1[0][row] == a2[0][col] ? Match : Mismatch;

            float score = 0;
            var f1 = p1![row];
            var f2 = p2![col];
            for (int k1 = 0; k1 < 5; k1++)
            {
                for (int k2 = 0; k2 < 5; k2++)
                    score += f1[k1] * f2[k2] * (k1 == k2 ? Match : Mismatch);
            }

            return (int)score;
        }
    }

    #endregion

    #region Split alignment of the consensus against the reference (needle.h longNeedle)

    /// <summary>
    /// Split (one large reference gap) alignment of a consensus against a reference: unit scores (match 1,
    /// mismatch and gap -1), reference overhangs free, the best join of a forward and a reverse-complement
    /// dynamic program. Returns (consensus row, reference row), or null when no split scores higher than the
    /// unsplit alignment. The full matrices are filled (DELLY prunes them without changing the result).
    /// </summary>
    internal static (char[] Consensus, char[] Reference)? SplitNeedle(
        string consensus, string reference, Func<string, string> reverseComplement)
    {
        int m = consensus.Length, n = reference.Length;
        if (m == 0 || n == 0)
            return null;

        string consensusReverse = reverseComplement(consensus);
        string referenceReverse = reverseComplement(reference);
        int[] forward = FillSplit(consensus, reference);
        int[] reverse = FillSplit(consensusReverse, referenceReverse);
        int width = n + 1;
        if (forward[m * width + n] != reverse[m * width + n])
            return null;

        int bestScore = forward[m * width + n], consensusLeft = 0, referenceLeft = 0;
        var prefixMax = new int[width];
        for (int row = 0; row <= m; row++)
        {
            int reverseRow = (m - row) * width;
            prefixMax[0] = reverse[reverseRow];
            for (int k = 1; k <= n; k++)
                prefixMax[k] = Math.Max(prefixMax[k - 1], reverse[reverseRow + k]);

            for (int col = 0; col <= n; col++)
            {
                int score = forward[row * width + col] + prefixMax[n - col];
                if (score > bestScore)
                {
                    bestScore = score;
                    consensusLeft = row;
                    referenceLeft = col;
                }
            }
        }

        if (bestScore == forward[m * width + n])
            return null;

        int consensusRight = m - consensusLeft, referenceRight = 0;
        int left = forward[consensusLeft * width + referenceLeft];
        for (int right = 0; right <= n - referenceLeft; right++)
        {
            if (left + reverse[consensusRight * width + right] == bestScore)
                referenceRight = right;
        }

        var row0 = new List<char>(m + n);
        var row1 = new List<char>(m + n);
        TracebackSplit(forward, consensus, reference, consensusLeft, referenceLeft, row0, row1);
        row0.Reverse();
        row1.Reverse();
        for (int j = referenceLeft; j < n - referenceRight; j++)
        {
            row0.Add('-');
            row1.Add(reference[j]);
        }

        // Traced from the join outwards, which is the forward reading order after complementing.
        var tail0 = new List<char>();
        var tail1 = new List<char>();
        TracebackSplit(reverse, consensusReverse, referenceReverse, consensusRight, referenceRight, tail0, tail1);
        row0.AddRange(tail0.Select(Complement));
        row1.AddRange(tail1.Select(Complement));
        return (row0.ToArray(), row1.ToArray());

        static char Complement(char c) => c switch
        {
            'A' => 'T',
            'C' => 'G',
            'G' => 'C',
            'T' => 'A',
            _ => c
        };
    }

    private static int[] FillSplit(string s1, string s2)
    {
        int m = s1.Length, n = s2.Length, width = n + 1;
        var score = new int[checked((m + 1) * width)];
        for (int row = 1; row <= m; row++)
        {
            int offset = row * width, previous = offset - width;
            int horizontal = row == m ? 0 : -1;
            score[offset] = score[previous] - 1;
            for (int col = 1; col <= n; col++)
            {
                int diagonal = score[previous + col - 1] + (s1[row - 1] == s2[col - 1] ? 1 : -1);
                int up = score[previous + col] - 1;
                score[offset + col] = Math.Max(Math.Max(diagonal, up), score[offset + col - 1] + horizontal);
            }
        }

        return score;
    }

    /// <summary>Appends the alignment columns from (row, col) back to the origin, last column first.</summary>
    private static void TracebackSplit(
        int[] score, string s1, string s2, int row, int col, List<char> row0, List<char> row1)
    {
        int m = s1.Length, width = s2.Length + 1;
        while (row > 0 || col > 0)
        {
            int value = score[row * width + col];
            if (row > 0 && value == score[(row - 1) * width + col] - 1)
            {
                row0.Add(s1[--row]);
                row1.Add('-');
            }
            else if (col > 0 && value == score[row * width + col - 1] + (row == 0 || row == m ? 0 : -1))
            {
                row0.Add('-');
                row1.Add(s2[--col]);
            }
            else
            {
                row0.Add(s1[--row]);
                row1.Add(s2[--col]);
            }
        }
    }

    #endregion

    #region Insertion split alignment (split.h splitAlign over edlib)

    /// <summary>
    /// Split alignment for insertions: the consensus is trimmed to the reference prefix and suffix, the reference
    /// is cut where the forward prefix and reverse prefix edit distances are jointly lowest, both parts are placed
    /// in the consensus (infix) and glued. Returns (consensus row, reference row), or null when the insert is not
    /// longer than 15 bases.
    /// </summary>
    internal static (char[] Consensus, char[] Reference)? SplitInsertion(
        string consensus, string reference, Func<string, string> reverseComplement)
    {
        int length = reference.Length;
        if (length < 3 || consensus.Length == 0)
            return null;

        int csStart = EditAlign(reference[..(length / 3)], consensus, infix: true).Start;
        int csEnd = EditAlign(reference[(2 * length / 3)..], consensus, infix: true).End;
        if (csStart >= csEnd)
            return null;

        string cs = consensus[csStart..csEnd];
        int[] forward = PrefixDistances(reference, cs);
        int[] reverse = PrefixDistances(reverseComplement(reference), reverseComplement(cs));

        int bestJoin = 0;
        for (int i = 1; i < length - 1; i++)
        {
            if (forward[i] + reverse[length - i - 2] < forward[bestJoin] + reverse[length - bestJoin - 2])
                bestJoin = i;
        }

        var leftPart = EditAlign(reference[..(bestJoin + 1)], consensus, infix: true);
        var rightPart = EditAlign(reference[(bestJoin + 1)..], consensus, infix: true);
        if ((long)leftPart.End + 15 >= rightPart.Start)
            return null;

        var consensusRow = new List<char>(consensus.Length + reference.Length);
        var referenceRow = new List<char>(consensus.Length + reference.Length);
        int referenceIndex = 0, consensusIndex = 0;

        for (; consensusIndex < leftPart.Start; consensusIndex++)
            Add(consensus[consensusIndex], '-');
        Append(leftPart.Operations);
        for (int j = 0; j < rightPart.Start - leftPart.End - 1; j++)
            Add(consensus[consensusIndex++], '-');
        Append(rightPart.Operations);
        for (; consensusIndex < consensus.Length; consensusIndex++)
            Add(consensus[consensusIndex], '-');

        return (consensusRow.ToArray(), referenceRow.ToArray());

        void Add(char consensusBase, char referenceBase)
        {
            consensusRow.Add(consensusBase);
            referenceRow.Add(referenceBase);
        }

        void Append(List<char> operations)
        {
            foreach (char op in operations)
            {
                char consensusBase = op == 'I' ? '-' : consensus[consensusIndex++];
                char referenceBase = op == 'D' ? '-' : reference[referenceIndex++];
                Add(consensusBase, referenceBase);
            }
        }
    }

    /// <summary>
    /// Unit-cost alignment of the whole query to a prefix (edlib SHW) or infix (HW) of the target, with edlib's
    /// choice of locations (first best end, then longest aligned target) and traceback order (query-only 'I',
    /// then target-only 'D', then diagonal 'M'). Start and End are inclusive target indices.
    /// </summary>
    private static (int Start, int End, List<char> Operations) EditAlign(string query, string target, bool infix)
    {
        int m = query.Length, n = target.Length;
        if (m == 0 || n == 0)
            return (0, -1, new List<char>(Enumerable.Repeat('I', m)));

        int[] column = LastRow(query, target, infix);
        int end = 0;
        for (int j = 1; j < n; j++)
        {
            if (column[j + 1] < column[end + 1])
                end = j;
        }

        int start = 0;
        if (infix)
        {
            // Longest target suffix ending at 'end' that reaches the best distance.
            var reversedQuery = new string(query.Reverse().ToArray());
            var reversedTarget = new string(target[..(end + 1)].Reverse().ToArray());
            int[] row = LastRow(reversedQuery, reversedTarget, infix: false);
            for (int j = reversedTarget.Length - 1; j >= 0; j--)
            {
                if (row[j + 1] == column[end + 1])
                {
                    start = end - j;
                    break;
                }
            }
        }

        string part = target[start..(end + 1)];
        int width = part.Length + 1;
        var d = new int[checked((m + 1) * width)];
        for (int j = 0; j < width; j++)
            d[j] = j;
        for (int i = 1; i <= m; i++)
        {
            d[i * width] = i;
            for (int j = 1; j < width; j++)
            {
                int diagonal = d[(i - 1) * width + j - 1] + (query[i - 1] == part[j - 1] ? 0 : 1);
                d[i * width + j] = Math.Min(diagonal, 1 + Math.Min(d[(i - 1) * width + j], d[i * width + j - 1]));
            }
        }

        var operations = new List<char>(m + part.Length);
        int r = m, c = part.Length;
        while (r > 0 || c > 0)
        {
            int value = d[r * width + c];
            if (r > 0 && value == d[(r - 1) * width + c] + 1)
            {
                operations.Add('I');
                r--;
            }
            else if (c > 0 && value == d[r * width + c - 1] + 1)
            {
                operations.Add('D');
                c--;
            }
            else
            {
                operations.Add('M');
                r--;
                c--;
            }
        }

        operations.Reverse();
        return (start, end, operations);
    }

    /// <summary>Edit distance of the whole query ending at each target position (index 0: before the target).</summary>
    private static int[] LastRow(string query, string target, bool infix)
    {
        int n = target.Length;
        var previous = new int[n + 1];
        var current = new int[n + 1];
        if (!infix)
        {
            for (int j = 0; j <= n; j++)
                previous[j] = j;
        }

        for (int i = 1; i <= query.Length; i++)
        {
            current[0] = i;
            for (int j = 1; j <= n; j++)
            {
                int diagonal = previous[j - 1] + (query[i - 1] == target[j - 1] ? 0 : 1);
                current[j] = Math.Min(diagonal, 1 + Math.Min(previous[j], current[j - 1]));
            }

            (previous, current) = (current, previous);
        }

        return previous;
    }

    /// <summary>For each query position the edits accumulated along its prefix alignment to the target (split.h <c>editDistanceVec</c>).</summary>
    private static int[] PrefixDistances(string query, string target)
    {
        var (_, _, operations) = EditAlign(query, target, infix: false);
        var distances = new int[query.Length];
        int t = -1, q = -1, edits = 0;
        foreach (char op in operations)
        {
            if (op == 'D')
            {
                t++;
                edits++;
                continue;
            }

            q++;
            if (op == 'I')
                edits++;
            else if (query[q] != target[++t])
                edits++;
            distances[q] = edits;
        }

        return distances;
    }

    #endregion

    #region Infix edit distance (edlib HW)

    /// <summary>
    /// Unit-cost edit distance of the whole <paramref name="query"/> to its best infix of <paramref name="target"/>
    /// (edlib mode HW), as DELLY's genotyping compares a read with a breakpoint probe (coverage.h).
    /// </summary>
    internal static int InfixEditDistance(string query, string target) => LastRow(query, target, infix: true).Min();

    #endregion

    #region Breakpoint homology (needle.h longestHomology)

    /// <summary>
    /// Number of leading bases of <paramref name="s1"/> that stay within one edit of <paramref name="s2"/>
    /// (banded edit distance, DELLY <c>longestHomology(s1, s2, -1)</c>, including its 0 result when the end of
    /// <paramref name="s1"/> is reached).
    /// </summary>
    internal static int LongestHomology(string s1, string s2)
    {
        const int Threshold = -1;
        const int Band = 1;
        int n = s2.Length;
        var previous = new int[2 * Band + 1];
        var current = new int[2 * Band + 1];
        for (int h = 0; h <= Band; h++)
            previous[h + Band] = -h;

        for (int row = 1; row <= s1.Length; row++)
        {
            int best = Threshold - 1;
            for (int h = -Band; h <= Band; h++)
            {
                int col = row + h;
                if (col == 0)
                {
                    current[h + Band] = -row;
                }
                else if (col >= 1 && col <= n)
                {
                    int value = previous[h + Band] + (s1[row - 1] == s2[col - 1] ? 0 : -1);
                    if (h + 1 <= Band) value = Math.Max(value, previous[h + 1 + Band] - 1);
                    if (h - 1 >= -Band) value = Math.Max(value, current[h - 1 + Band] - 1);
                    current[h + Band] = value;
                    best = Math.Max(best, value);
                }
            }

            if (best < Threshold)
                return row - 1;
            (previous, current) = (current, previous);
        }

        return 0;
    }

    #endregion
}
