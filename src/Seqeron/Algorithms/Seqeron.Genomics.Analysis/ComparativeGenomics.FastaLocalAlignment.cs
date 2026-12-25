namespace Seqeron.Genomics.Analysis;

// The local alignment of FASTA36's ssearch: scoring matrix, Smith-Waterman end / start location, linear-space traceback and
// the additional non-overlapping alignments of one library sequence. The repository's other local aligners break ties
// differently, so their alignments (identity, coordinates) would not be FASTA's.
//
// Derived from FASTA 36.3.8i (github.com/wrpearson/fasta36, tag v36.3.8i_14-Nov-2020), files src/wm_align.c (algorithms and
// code by Webb Miller, Penn State University), src/compacc2.c (merge_ares_chains), src/initfa.c (init_pam2, init_altpam)
// and src/upam.h (BLOSUM50).
// Copyright (c) 1996, 1997, 1998, 1999, 2002, 2014, 2015 by William R. Pearson and The Rector & Visitors of the University of
// Virginia. Licensed under the Apache License, Version 2.0 (http://www.apache.org/licenses/LICENSE-2.0); distributed on an
// "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND. Changes from the original: rewritten in C#, per-residue
// edit operations instead of the run-length script.
public static partial class ComparativeGenomics
{
    /// <summary>FASTA's protein alphabet (NCBIstdaa); index 0 is not a residue.</summary>
    private const string FastaProteinAlphabet = "-ABCDEFGHIKLMNPQRSTVWXYZU*OJ";

    /// <summary>FASTA's BLOSUM50 (upam.h <c>abl50</c>, lower triangle over <c>ARNDCQEGHILKMFPSTWYVBZX*</c>).</summary>
    private static readonly int[] FastaBlosum50Triangle =
    [
        5,
        -2, 7,
        -1, -1, 7,
        -2, -2, 2, 8,
        -1, -4, -2, -4, 13,
        -1, 1, 0, 0, -3, 7,
        -1, 0, 0, 2, -3, 2, 6,
        0, -3, 0, -1, -3, -2, -3, 8,
        -2, 0, 1, -1, -3, 1, 0, -2, 10,
        -1, -4, -3, -4, -2, -3, -4, -4, -4, 5,
        -2, -3, -4, -4, -2, -2, -3, -4, -3, 2, 5,
        -1, 3, 0, -1, -3, 2, 1, -2, 0, -3, -3, 6,
        -1, -2, -2, -4, -2, 0, -2, -3, -1, 2, 3, -2, 7,
        -3, -3, -4, -5, -2, -4, -3, -4, -1, 0, 1, -4, 0, 8,
        -1, -3, -2, -1, -4, -1, -1, -2, -2, -3, -4, -1, -3, -4, 10,
        1, -1, 1, 0, -1, 0, -1, 0, -1, -3, -3, 0, -2, -3, -1, 5,
        0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 2, 5,
        -3, -3, -4, -5, -5, -1, -3, -3, -3, -3, -2, -3, -1, 1, -4, -4, -3, 15,
        -2, -1, -2, -3, -3, -1, -2, -3, 2, -1, -1, -2, 0, 4, -3, -2, -2, 2, 8,
        0, -3, -3, -4, -1, -3, -3, -4, -4, 4, 1, -3, 1, -1, -3, -2, 0, -3, -1, 5,
        -2, -1, 4, 5, -3, 0, 1, -1, 0, -4, -4, 0, -3, -4, -2, 0, 0, -5, -3, -4, 5,
        -1, 0, 0, 1, -3, 4, 5, -2, 0, -3, -3, 1, -1, -4, -1, 0, -1, -2, -2, -3, 2, 5,
        -1, -1, -1, -1, -2, -1, -1, -2, -1, -1, -1, -1, -1, -2, -2, -1, 0, -3, -1, -1, -1, -1, -1,
        -1, -1, -1, -1, -2, -1, -1, -2, -1, -1, -1, -1, -1, -2, -2, -1, 0, -3, -1, -1, -1, -1, -1, 7,
    ];

    private static readonly int[][] FastaBlosum50 = BuildFastaProteinMatrix(FastaBlosum50Triangle);

    // init_pam2() + init_altpam(): J = the larger of I and L, O scores as K, U as C (and U / * as * / *).
    private static int[][] BuildFastaProteinMatrix(int[] triangle)
    {
        const string labels = "ARNDCQEGHILKMFPSTWYVBZX*";
        var m = new int[FastaProteinAlphabet.Length][];
        for (int i = 0; i < m.Length; i++) m[i] = new int[m.Length];
        int Index(char c) => FastaProteinAlphabet.IndexOf(c);

        int k = 0;
        for (int i = 0; i < labels.Length; i++)
        {
            for (int j = 0; j <= i; j++)
                m[Index(labels[j])][Index(labels[i])] = m[Index(labels[i])][Index(labels[j])] = triangle[k++];
        }

        int iI = Index('I'), iL = Index('L'), iJ = Index('J'), iK = Index('K'), iO = Index('O'), iC = Index('C'),
            iU = Index('U'), stop = Index('*');
        m[iJ][iJ] = Math.Max(m[iI][iI], m[iL][iL]);
        foreach (char c in labels)
        {
            int p = Index(c);
            m[iJ][p] = Math.Max(m[iI][p], m[iL][p]);
            m[p][iJ] = Math.Max(m[p][iI], m[p][iL]);
        }

        m[iO][iO] = m[iK][iK];
        m[iU][iU] = m[iC][iC];
        foreach (char c in labels)
        {
            int p = Index(c);
            m[iO][p] = m[iK][p];
            m[p][iO] = m[p][iK];
            m[iU][p] = m[iC][p];
            m[p][iU] = m[p][iC];
        }

        m[iU][stop] = m[stop][iU] = m[stop][stop];
        return m;
    }

    private static byte[] EncodeFastaProtein(string sequence, string id, string parameter)
    {
        var codes = new byte[sequence.Length];
        for (int i = 0; i < sequence.Length; i++)
        {
            int code = FastaProteinAlphabet.IndexOf(char.ToUpperInvariant(sequence[i]));
            if (code <= 0)
                throw new ArgumentException($"'{sequence[i]}' in '{id}' is not a residue of the FASTA protein alphabet.", parameter);
            codes[i] = (byte)code;
        }

        return codes;
    }

    /// <summary>One local alignment: 0-based half-open ranges and its column operations ('M', 'I' gap in the query, 'D' gap
    /// in the library sequence).</summary>
    private sealed class FastaLocalAlignment
    {
        public int Score;          // best local score of the reported path
        public int QueryStart, QueryEnd, SubjectStart, SubjectEnd;
        public List<char> Operations = [];
    }

    /// <summary>Scratch rows and scoring of one query.</summary>
    private sealed class FastaLocalAligner(byte[] query, int[][] matrix, int gapOpen, int gapExtend)
    {
        private const int MinAdditionalLength = 33;    // MIN_LOCAL_LEN

        private readonly int[] _h = new int[query.Length];
        private readonly int[] _e = new int[query.Length];

        /// <summary>Smith-Waterman score with the first best end (library-major order).</summary>
        public int Score(ReadOnlySpan<byte> subject, out int queryEnd, out int subjectEnd)
        {
            int q = gapOpen, r = gapExtend, qr = q + r, n0 = query.Length;
            for (int j = 0; j < n0; j++)
            {
                _h[j] = 0;
                _e[j] = -q;
            }

            int score = 0;
            queryEnd = subjectEnd = 0;
            for (int i = 0; i < subject.Length; i++)
            {
                int h = 0, p = 0, f = -q;
                var row = matrix[subject[i]];
                for (int j = 0; j < n0; j++)
                {
                    int e;
                    if ((h -= qr) > (f -= r)) f = h;
                    if ((h = _h[j] - qr) > (e = _e[j] - r)) e = h;
                    h = p + row[query[j]];
                    if (h < 0) h = 0;
                    if (h < f) h = f;
                    if (h < e) h = e;
                    p = _h[j];
                    _h[j] = h;
                    _e[j] = e;
                    if (h > score)
                    {
                        score = h;
                        subjectEnd = i;
                        queryEnd = j;
                    }
                }
            }

            return score;
        }

        // sw_walign() + CHECK_SCORE()
        private FastaLocalAlignment Best(ReadOnlySpan<byte> subject)
        {
            var alignment = new FastaLocalAlignment();
            int score = Score(subject, out int endQ, out int endS);
            if (score <= 0) return alignment;

            int q = gapOpen, r = gapExtend;
            int cost = 0, startS = 0, startQ = 0;
            for (int j = endQ; j >= 0; j--) _h[j] = _e[j] = -1;
            bool found = false;
            for (int i = endS; i >= 0 && !found; i--)
            {
                int h = -1, f = -1, p = i == endS ? 0 : -1;
                var row = matrix[subject[i]];
                for (int j = endQ; j >= 0 && !found; j--)
                {
                    f = Math.Max(f, h - q) - r;
                    _e[j] = Math.Max(_e[j], _h[j] - q) - r;
                    h = Math.Max(Math.Max(_e[j], f), p + row[query[j]]);
                    p = _h[j];
                    _h[j] = h;
                    if (h > cost)
                    {
                        cost = h;
                        startS = i;
                        startQ = j;
                        found = cost >= score;
                    }
                }
            }

            alignment.QueryStart = startQ;
            alignment.QueryEnd = endQ + 1;
            alignment.SubjectStart = startS;
            alignment.SubjectEnd = endS + 1;
            var segment = subject[startS..(endS + 1)];
            var forward = new int[segment.Length + 1];
            var forwardE = new int[segment.Length + 1];
            var reverse = new int[segment.Length + 1];
            var reverseE = new int[segment.Length + 1];
            Traceback(segment, startQ, endQ + 1 - startQ, 0, segment.Length, -q, -q,
                new Rows(forward, forwardE, reverse, reverseE), alignment.Operations);
            alignment.Score = LocalScore(alignment, subject);
            return alignment;
        }

        private readonly record struct Rows(int[] FH, int[] FE, int[] RH, int[] RE);

        // nw_align() (Myers-Miller): the query residues [iw, iw + m) against subject residues [offset, offset + n).
        private void Traceback(ReadOnlySpan<byte> subject, int iw, int m, int offset, int n, int tb, int te, Rows rows,
            List<char> operations)
        {
            int q = gapOpen, r = gapExtend, qr = q + r;
            int Gap(int k) => k <= 0 ? 0 : q + r * k;
            void Delete(int k) { while (k-- > 0) operations.Add('D'); }
            void Insert(int k) { while (k-- > 0) operations.Add('I'); }

            if (n <= 0)
            {
                Delete(m);
                return;
            }

            // B[j], j = 1..n
            var b = subject.Slice(offset, n);
            if (m <= 1)
            {
                if (m <= 0)
                {
                    Insert(n);
                    return;
                }

                if (tb < te) tb = te;
                int best = tb - r - Gap(n), at = 0;
                for (int j = 1; j <= n; j++)
                {
                    int c0 = -Gap(j - 1) + matrix[b[j - 1]][query[iw]] - Gap(n - j);
                    if (c0 > best)
                    {
                        best = c0;
                        at = j;
                    }
                }

                if (at == 0)
                {
                    Delete(1);
                    Insert(n);
                }
                else
                {
                    Insert(at - 1);
                    operations.Add('M');
                    Insert(n - at);
                }

                return;
            }

            var (fh, fe, rh, re) = rows;
            int midi = m / 2, t, c, e, d, s;
            fh[0] = 0;
            fe[0] = t = -q;
            for (int j = 1; j <= n; j++)
            {
                fh[j] = t -= r;
                fe[j] = t - q;
            }

            t = tb;
            for (int i = 1; i <= midi; i++)
            {
                s = fh[0];
                fh[0] = c = t -= r;
                e = t - q;
                int residue = query[iw + i - 1];
                for (int j = 1; j <= n; j++)
                {
                    if ((c -= qr) > (e -= r)) e = c;
                    if ((c = fh[j] - qr) > (d = fe[j] - r)) d = c;
                    c = s + matrix[b[j - 1]][residue];
                    if (e > c) c = e;
                    if (d > c) c = d;
                    s = fh[j];
                    fh[j] = c;
                    fe[j] = d;
                }
            }

            fe[0] = fh[0];

            rh[n] = 0;
            t = -q;
            for (int j = n - 1; j >= 0; j--)
            {
                rh[j] = t -= r;
                re[j] = t - q;
            }

            t = te;
            for (int i = m - 1; i >= midi; i--)
            {
                s = rh[n];
                rh[n] = c = t -= r;
                e = t - q;
                int residue = query[iw + i];
                for (int j = n - 1; j >= 0; j--)
                {
                    if ((c -= qr) > (e -= r)) e = c;
                    if ((c = rh[j] - qr) > (d = re[j] - r)) d = c;
                    c = s + matrix[b[j]][residue];
                    if (e > c) c = e;
                    if (d > c) c = d;
                    s = rh[j];
                    rh[j] = c;
                    re[j] = d;
                }
            }

            re[n] = rh[n];

            int midc = fh[0] + rh[0], midj = 0, type = 1;
            for (int j = 0; j <= n; j++)
            {
                if ((c = fh[j] + rh[j]) >= midc && (c > midc || (fh[j] != fe[j] && rh[j] == re[j])))
                {
                    midc = c;
                    midj = j;
                }
            }

            for (int j = n; j >= 0; j--)
            {
                if ((c = fe[j] + re[j] + q) > midc)
                {
                    midc = c;
                    midj = j;
                    type = 2;
                }
            }

            if (type == 1)
            {
                Traceback(subject, iw, midi, offset, midj, tb, -q, rows, operations);
                Traceback(subject, iw + midi, m - midi, offset + midj, n - midj, -q, te, rows, operations);
            }
            else
            {
                Traceback(subject, iw, midi - 1, offset, midj, tb, 0, rows, operations);
                Delete(2);
                Traceback(subject, iw + midi + 1, m - midi - 1, offset + midj, n - midj, 0, te, rows, operations);
            }
        }

        // CHECK_SCORE(): the best local score along the path (rst.score[0] of an alignment).
        private int LocalScore(FastaLocalAlignment a, ReadOnlySpan<byte> subject)
        {
            int i = a.QueryStart, j = a.SubjectStart, running = 0, best = 0;
            char previous = 'M';
            foreach (char op in a.Operations)
            {
                if (op == 'M')
                {
                    running += matrix[subject[j++]][query[i++]];
                }
                else
                {
                    running -= op == previous ? gapExtend : gapOpen + gapExtend;
                    if (op == 'I') j++;
                    else i++;
                }

                previous = op;
                if (running < 0) running = 0;
                if (running > best) best = running;
            }

            return best;
        }

        /// <summary>
        /// nsw_malign(): the best alignment and, while a part of the library sequence left or right of an alignment scores
        /// above <paramref name="threshold"/>, the further alignments there; ordered by score.
        /// </summary>
        public List<FastaLocalAlignment> Align(byte[] subject, int threshold)
        {
            var result = new List<FastaLocalAlignment>();
            var first = Best(subject);
            result.Add(first);
            if (first.Score <= threshold) return result;

            int minLength = Math.Min(MinAdditionalLength, query.Length);
            List<FastaLocalAlignment>? left = null, right = null;
            int bestSub = -1;
            if (first.SubjectStart >= minLength)
            {
                left = Align(subject[..first.SubjectStart], threshold);
                if (left[0].Score > threshold) bestSub = left[0].Score;
                else left = null;
            }

            if (subject.Length - first.SubjectEnd >= minLength)
            {
                right = Align(subject[first.SubjectEnd..], threshold);
                if (right[0].Score > threshold)
                {
                    foreach (var a in right)
                    {
                        a.SubjectStart += first.SubjectEnd;
                        a.SubjectEnd += first.SubjectEnd;
                    }

                    bestSub = Math.Max(bestSub, right[0].Score);
                }
                else right = null;
            }

            if (bestSub <= threshold) return result;
            result = Merge(result, left);
            return Merge(result, right);
        }

        // merge_ares_chains(): merge two score-ordered chains. Among equal scores the chain that supplied the previous
        // alignment goes on (the current one at the head).
        private static List<FastaLocalAlignment> Merge(List<FastaLocalAlignment> current, List<FastaLocalAlignment>? other)
        {
            if (other is null) return current;
            var (from, alternative) = current[0].Score >= other[0].Score ? (current, other) : (other, current);
            var merged = new List<FastaLocalAlignment>(current.Count + other.Count);
            int i = 0, j = 0;
            while (i < from.Count && j < alternative.Count)
            {
                if (from[i].Score >= alternative[j].Score)
                {
                    merged.Add(from[i++]);
                }
                else
                {
                    (from, alternative) = (alternative, from);
                    (i, j) = (j, i);
                }
            }

            merged.AddRange(from.Skip(i));
            merged.AddRange(alternative.Skip(j));
            return merged;
        }
    }
}
