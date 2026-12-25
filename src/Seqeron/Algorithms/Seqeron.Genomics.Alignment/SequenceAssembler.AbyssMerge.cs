using System.Text;

namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-SCAFFOLD-001 R16-WP7 (A23-4): a literal port of the join step of ABySS 2.3.7 MergePaths/MergeContigs.cpp (mergeContigs, createConsensus),
// Align/smith_waterman.cpp (alignOverlap, Backtrack, isMatch), Common/Sequence.h (ambiguityOr / ambiguityAnd / ambiguityIsSubset) and
// Common/StringUtil.h (chomp), verified byte for byte against the real MergeContigs binary (apt abyss 2.3.7, 400 paths).
// Source read as text (raw files of tag 2.3.7); the std::sort of alignOverlap is reproduced as libstdc++'s introsort because equal scores
// are common (the N wildcard) and the order of equal elements decides the alignment that is kept.

public static partial class SequenceAssembler
{
    // ---------------------------------------------------------------- Common/Sequence.h (case quirks kept)

    private static uint AbyssAmbiguityToBitmask(char c)
    {
        // A B C D E F G H I J K L M N O P Q R S T U V W X Y Z
        ReadOnlySpan<byte> table = [0x1, 0xe, 0x2, 0xd, 0, 0, 0x4, 0xb, 0, 0, 0xc, 0, 0x3, 0xf, 0, 0, 0, 0x5, 0x6, 0x8, 0, 0x7, 0x9, 0, 0xa, 0];
        int i = SequenceCase.ToUpperAscii(c) - 'A';
        return (uint)i < 26 && table[i] != 0 ? table[i] : 0xfu;   // an unknown symbol aborts the original (assert); treated as N here
    }

    private static char AbyssBitmaskToAmbiguity(uint x) => "NACMGRSVTWYHKDBN"[(int)x];

    private static char AbyssAmbiguityAnd(char ca, char cb)
    {
        char c = AbyssBitmaskToAmbiguity(AbyssAmbiguityToBitmask(ca) & AbyssAmbiguityToBitmask(cb));
        return char.IsAsciiLetterLower(ca) && char.IsAsciiLetterLower(cb) ? SequenceCase.ToLowerAscii(c) : c;
    }

    private static char AbyssAmbiguityOr(char ca, char cb)
    {
        char c = AbyssBitmaskToAmbiguity(AbyssAmbiguityToBitmask(ca) | AbyssAmbiguityToBitmask(cb));
        return char.IsAsciiLetterLower(ca) || char.IsAsciiLetterLower(cb) ? SequenceCase.ToLowerAscii(c) : c;
    }

    private static bool AbyssAmbiguityIsSubset(char a, char b)
    {
        char intersection = AbyssAmbiguityAnd(a, b);
        return intersection == a || intersection == b;
    }

    // ---------------------------------------------------------------- MergeContigs.cpp createConsensus

    /// <summary><c>createConsensus</c>: the column-wise consensus of equal-length windows, or null when a column conflicts (<c>x</c>).</summary>
    private static string? AbyssCreateConsensus(string a, string b)
    {
        if (a == b) return a;
        var s = new StringBuilder(a.Length);
        for (int i = 0; i < a.Length; i++)
        {
            bool mask = char.IsAsciiLetterLower(a[i]) || char.IsAsciiLetterLower(b[i]);
            char ca = SequenceCase.ToUpperAscii(a[i]), cb = SequenceCase.ToUpperAscii(b[i]);
            char c;
            if (ca == cb) c = ca;
            else if (ca == 'N') c = cb;
            else if (cb == 'N') c = ca;
            else if (AbyssAmbiguityIsSubset(ca, cb)) c = AbyssAmbiguityOr(ca, cb);
            else return null;
            s.Append(mask ? SequenceCase.ToLowerAscii(c) : c);
        }

        return s.ToString();
    }

    // ---------------------------------------------------------------- smith_waterman.cpp

    private static bool AbyssIsMatch(char a, char b, out char c)
    {
        if (a == b) { c = a; }
        else if (SequenceCase.ToUpperAscii(a) == SequenceCase.ToUpperAscii(b))
        {
            c = char.IsAsciiLetterLower(a) || char.IsAsciiLetterLower(b) ? SequenceCase.ToLowerAscii(a) : a;
        }
        else if (a is 'N' or 'n') { c = b; }
        else if (b is 'N' or 'n') { c = a; }
        else
        {
            c = AbyssAmbiguityOr(a, b);
            return AbyssAmbiguityIsSubset(a, b);
        }

        return true;
    }

    private static int AbyssMatchScore(char a, char b) => AbyssIsMatch(a, b, out _) ? 5 : -4;

    private const int AbyssGapOpen = -12, AbyssGapExtend = -4;

    /// <summary>Result of <c>alignOverlap</c> (<c>overlap_align</c>): start of the alignment in A, last aligned position in B, the consensus string and the match count.</summary>
    private readonly record struct AbyssOverlapAlignment(int TPos, int HPos, string Consensus, int Matches);

    /// <summary><c>Backtrack</c> of smith_waterman.cpp; returns the number of matches (0 = not an end-to-end overlap).</summary>
    private static int AbyssBacktrack(int iMax, int jMax, int[,] ii, int[,] ij, string a, string b, out string match, out int tPos, out int hPos)
    {
        int ci = iMax, cj = jMax;
        int ni = ii[ci, cj], nj = ij[ci, cj];
        var m = new StringBuilder();
        int matches = 0;
        tPos = hPos = 0;
        while ((ci != ni || cj != nj) && nj != 0 && ni != 0)
        {
            if (ni == ci)
            {
                m.Append(SequenceCase.ToLowerAscii(b[cj - 1]));
            }
            else if (nj == cj)
            {
                m.Append(SequenceCase.ToLowerAscii(a[ci - 1]));
            }
            else if (AbyssIsMatch(a[ci - 1], b[cj - 1], out char cons)) { m.Append(cons); matches++; }
            else m.Append(AbyssAmbiguityOr(a[ci - 1], b[cj - 1]));

            ci = ni; cj = nj;
            ni = ii[ci, cj]; nj = ij[ci, cj];
        }

        match = "";
        if (cj > 1) return 0;

        if (AbyssIsMatch(a[ci - 1], b[cj - 1], out char last)) { m.Append(last); matches++; }
        else m.Append(AbyssAmbiguityOr(a[ci - 1], b[cj - 1]));
        tPos = ci - 1;
        hPos = jMax - 1;
        var arr = m.ToString().ToCharArray();
        Array.Reverse(arr);
        match = new string(arr);
        return matches;
    }

    /// <summary><c>alignOverlap(seq_a, seq_b, 0, overlaps, multi_align = false)</c>: the end-to-end overlap of the end of A and the start of B.</summary>
    private static AbyssOverlapAlignment? AbyssAlignOverlap(string a, string b)
    {
        int na = a.Length, nb = b.Length;
        var h = new double[na + 1, nb + 1];
        var ii = new int[na + 1, nb + 1];
        var ij = new int[na + 1, nb + 1];
        var v = new bool[na + 1, nb + 1];
        for (int i = 0; i <= na; i++)
        {
            ii[i, 0] = i - 1;
            v[i, 0] = true;
        }

        for (int j = 0; j <= nb; j++)
        {
            ij[0, j] = j - 1;
            v[0, j] = false;
        }

        v[0, 0] = true;
        Span<double> scores = stackalloc double[3];
        for (int i = 1; i <= na; i++)
        {
            for (int j = 1; j <= nb; j++)
            {
                scores[0] = v[i - 1, j - 1] ? h[i - 1, j - 1] + AbyssMatchScore(a[i - 1], b[j - 1]) : -double.MaxValue;
                int gapUp = ij[i - 1, j] == j ? AbyssGapExtend : AbyssGapOpen;
                int gapLeft = ii[i, j - 1] == i ? AbyssGapExtend : AbyssGapOpen;
                scores[1] = v[i - 1, j] ? h[i - 1, j] + gapUp : -double.MaxValue;
                scores[2] = v[i, j - 1] ? h[i, j - 1] + gapLeft : -double.MaxValue;
                int best = 0;                                       // std::max_element: the first maximum
                if (scores[1] > scores[best]) best = 1;
                if (scores[2] > scores[best]) best = 2;
                h[i, j] = scores[best];
                switch (best)
                {
                    case 0: ii[i, j] = i - 1; ij[i, j] = j - 1; break;
                    case 1: ii[i, j] = i - 1; ij[i, j] = j; break;
                    default: ii[i, j] = i; ij[i, j] = j - 1; break;
                }

                v[i, j] = h[i, j] != -double.MaxValue;
            }
        }

        var order = new int[nb];
        for (int j = 0; j < nb; j++) order[j] = j + 1;
        AbyssStdSort(order, (x, y) => h[na, x] > h[na, y]);

        for (int j = 0; j < nb; j++)
        {
            int jMax = order[j];
            double hMax = h[na, jMax];
            if (hMax == 0) break;
            int matches = AbyssBacktrack(na, jMax, ii, ij, a, b, out string cons, out int tPos, out int hPos);
            if (matches != 0) return new AbyssOverlapAlignment(tPos, hPos, cons, matches);
        }

        return null;
    }

    // ---------------------------------------------------------------- libstdc++ std::sort (introsort + insertion sort, threshold 16)

    private static void AbyssStdSort(int[] a, Func<int, int, bool> comp)
    {
        int n = a.Length;
        if (n < 2) return;
        AbyssIntroLoop(a, 0, n, 2 * (31 - System.Numerics.BitOperations.LeadingZeroCount((uint)n)), comp);
        if (n > 16)
        {
            AbyssInsertionSort(a, 0, 16, comp);
            for (int i = 16; i < n; i++) AbyssUnguardedLinearInsert(a, i, comp);
        }
        else
        {
            AbyssInsertionSort(a, 0, n, comp);
        }
    }

    private static void AbyssIntroLoop(int[] a, int first, int last, int depth, Func<int, int, bool> comp)
    {
        while (last - first > 16)
        {
            if (depth == 0)
            {
                AbyssHeapSort(a, first, last, comp);
                return;
            }

            depth--;
            int mid = first + (last - first) / 2;
            AbyssMoveMedianToFirst(a, first, first + 1, mid, last - 1, comp);
            int lo = first + 1, hi = last;
            while (true)
            {
                while (comp(a[lo], a[first])) lo++;
                hi--;
                while (comp(a[first], a[hi])) hi--;
                if (lo >= hi) break;
                (a[lo], a[hi]) = (a[hi], a[lo]);
                lo++;
            }

            AbyssIntroLoop(a, lo, last, depth, comp);
            last = lo;
        }
    }

    private static void AbyssMoveMedianToFirst(int[] a, int result, int x, int y, int z, Func<int, int, bool> comp)
    {
        if (comp(a[x], a[y]))
        {
            if (comp(a[y], a[z])) (a[result], a[y]) = (a[y], a[result]);
            else if (comp(a[x], a[z])) (a[result], a[z]) = (a[z], a[result]);
            else (a[result], a[x]) = (a[x], a[result]);
        }
        else if (comp(a[x], a[z])) (a[result], a[x]) = (a[x], a[result]);
        else if (comp(a[y], a[z])) (a[result], a[z]) = (a[z], a[result]);
        else (a[result], a[y]) = (a[y], a[result]);
    }

    private static void AbyssInsertionSort(int[] a, int first, int last, Func<int, int, bool> comp)
    {
        for (int i = first + 1; i < last; i++)
        {
            if (comp(a[i], a[first]))
            {
                int val = a[i];
                Array.Copy(a, first, a, first + 1, i - first);
                a[first] = val;
            }
            else
            {
                AbyssUnguardedLinearInsert(a, i, comp);
            }
        }
    }

    private static void AbyssUnguardedLinearInsert(int[] a, int i, Func<int, int, bool> comp)
    {
        int val = a[i];
        int next = i - 1;
        while (comp(val, a[next]))
        {
            a[next + 1] = a[next];
            next--;
        }

        a[next + 1] = val;
    }

    /// <summary>The fallback of libstdc++ <c>std::sort</c> when the depth limit is exhausted: <c>make_heap</c> then <c>sort_heap</c>.</summary>
    private static void AbyssHeapSort(int[] a, int first, int last, Func<int, int, bool> comp)
    {
        int length = last - first;
        for (int parent = (length - 2) / 2; parent >= 0; parent--) AbyssAdjustHeap(a, first, parent, length, a[first + parent], comp);
        while (last - first > 1)
        {
            last--;
            int value = a[last];
            a[last] = a[first];
            AbyssAdjustHeap(a, first, 0, last - first, value, comp);
        }
    }

    /// <summary>libstdc++ <c>__adjust_heap</c> and <c>__push_heap</c>.</summary>
    private static void AbyssAdjustHeap(int[] a, int first, int hole, int length, int value, Func<int, int, bool> comp)
    {
        int top = hole, child = hole;
        while (child < (length - 1) / 2)
        {
            child = 2 * (child + 1);
            if (comp(a[first + child], a[first + child - 1])) child--;
            a[first + hole] = a[first + child];
            hole = child;
        }

        if ((length & 1) == 0 && child == (length - 2) / 2)
        {
            child = 2 * (child + 1);
            a[first + hole] = a[first + child - 1];
            hole = child - 1;
        }

        int up = (hole - 1) / 2;
        while (hole > top && comp(a[first + up], value))
        {
            a[first + hole] = a[first + up];
            hole = up;
            up = (hole - 1) / 2;
        }

        a[first + hole] = value;
    }

    // ---------------------------------------------------------------- MergeContigs.cpp mergeContigs

    /// <summary>
    /// <c>mergeContigs</c> for one edge of distance −overlap (overlap = k − 1): consensus of the tail of the placed sequence and the head of the next contig,
    /// retried after chomping a trailing lower-case <c>n</c>; then the <c>alignOverlap</c> fallback; else a single <c>n</c> and the whole contig (returns false).
    /// </summary>
    private static bool AbyssMergeJoin(StringBuilder seq, string next, int overlap, int minOverlap, float minIdentity, char unknownChar)
    {
        string bo = next[..overlap];
        string ao = "";
        string? o = null;
        bool haveAo = false;
        while (true)
        {
            if (seq.Length < overlap) break;                 // the original asserts here
            ao = seq.ToString(seq.Length - overlap, overlap);
            haveAo = true;
            o = AbyssCreateConsensus(ao, bo);
            if (o is { Length: > 0 })
            {
                seq.Length -= overlap;
                seq.Append(o);
                seq.Append(next, overlap, next.Length - overlap);
                return true;
            }

            if (seq.Length > 0 && seq[^1] == 'n') seq.Length--;   // chomp(seq, 'n')
            else break;
        }

        if (haveAo && AbyssAlignOverlap(ao, bo) is { } al)
        {
            float identity = (float)al.Matches / al.Consensus.Length;
            if (al.Matches >= minOverlap && identity >= minIdentity)
            {
                seq.Length = seq.Length - overlap + al.TPos;
                seq.Append(al.Consensus);
                seq.Append(next, al.HPos + 1, next.Length - (al.HPos + 1));
                return true;
            }
        }

        seq.Append(unknownChar);
        seq.Append(next);
        return false;
    }

    /// <summary>
    /// Spells a path as <c>MergeContigs</c> does for the path <c>c0 mN c1 mN c2 …</c> (<c>m = gap + k − 1</c>): every join appends the ambiguous node
    /// (<c>n</c> when m &lt; k, <c>N</c> otherwise; the k − 1 bases it overlaps are the tail already placed) and merges the next contig over k − 1 bases.
    /// A join that ABySS could not express (gap &lt; −(k − 1), or a contig shorter than k − 1) emits <paramref name="unknownGapLength"/> gap characters.
    /// </summary>
    private static string SpellScaffoldAbyss(
        List<PlacedContig> path, IReadOnlyList<string> contigs, int[] joinGap, char gapCharacter, int unknownGapLength,
        (int MinOverlap, double MinIdentity)? alignedOverlap, int k)
    {
        var sb = new StringBuilder();
        char lowerGap = SequenceCase.ToLowerAscii(gapCharacter);
        for (int i = 0; i < path.Count; i++)
        {
            string seq = contigs[path[i].Contig];
            if (path[i].Reversed) seq = ReverseComplementKeepCase(seq);   // ABySS reverseComplement keeps the case (a masked n stays n)
            if (i == 0)
            {
                sb.Append(seq);
                continue;
            }

            int m = joinGap[path[i].EntryEnd] + (k - 1);
            if (m < 0 || sb.Length < k - 1 || seq.Length < k - 1)
            {
                sb.Append(gapCharacter, unknownGapLength);
                sb.Append(seq);
                continue;
            }

            sb.Append(m < k ? lowerGap : gapCharacter, m);
            var (minOverlap, minIdentity) = alignedOverlap ?? (int.MaxValue, 2.0);
            AbyssMergeJoin(sb, seq, k - 1, minOverlap, (float)minIdentity, lowerGap);
        }

        return sb.ToString();
    }
}
