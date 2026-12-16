namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    /// <summary>
    /// The Smith-Waterman library bundled with SPAdes (<c>ext/src/ssw/ssw.c</c> + <c>ssw_cpp.cpp</c>, MIT licence, M. Zhao, Boston College) as <c>SWOverlapAnalyzer</c> uses it: match 1, mismatch 3, gap open 4, gap extend 3.
    /// The SIMD forward and reverse passes are replaced by their scalar equivalent with the reported coordinates of the reference (end column = first column holding the maximum, end row = smallest row of that column
    /// holding the maximum; the reverse pass stops at the first column whose maximum equals the score); <c>banded_sw</c> (traceback in a doubling band) is ported literally.
    /// </summary>
    internal static class SpadesSsw
    {
        private const int Match = 1, Mismatch = 3, GapOpen = 4, GapExtend = 3;

        internal readonly record struct SswAlignment(int Score, int QueryBegin, int QueryEnd, int RefBegin, int RefEnd, int Matches);

        private static int Score(char a, char b)
        {
            if (a == 'N' || b == 'N') return 0;
            return a == b ? Match : -Mismatch;
        }

        private static (int Max, int EndRef, int EndRead) Forward(string read, string reference, bool reverseRef, int terminate)
        {
            int m = read.Length, n = reference.Length;
            var hPrev = new int[m + 1];
            var e = new int[m + 1];
            int best = 0, endRef = -1, endRead = m - 1;
            for (int step = 0; step < n; step++)
            {
                int c = reverseRef ? n - 1 - step : step;
                var h = new int[m + 1];
                int f = 0, colMax = 0;
                for (int i = 1; i <= m; i++)
                {
                    int ev = Math.Max(Math.Max(e[i] - GapExtend, hPrev[i] - GapOpen), 0);
                    e[i] = ev;
                    int hv = Math.Max(Math.Max(Math.Max(hPrev[i - 1] + Score(read[i - 1], reference[c]), ev), f), 0);
                    h[i] = hv;
                    f = Math.Max(Math.Max(f - GapExtend, hv - GapOpen), 0);
                    if (hv > colMax) colMax = hv;
                }

                if (colMax > best)
                {
                    best = colMax;
                    endRef = c;
                    endRead = m - 1;
                    for (int i = 1; i <= m; i++)
                        if (h[i] == best && i - 1 < endRead) endRead = i - 1;
                }

                hPrev = h;
                if (colMax == terminate) break;
            }

            return (best, endRef, endRead);
        }

        private static int RoundUp32(int x)
        {
            --x;
            x |= x >> 1; x |= x >> 2; x |= x >> 4; x |= x >> 8; x |= x >> 16;
            return x + 1;
        }

        /// <summary><c>banded_sw</c>: returns the CIGAR as (op, length) in forward order.</summary>
        private static List<(char Op, int Len)> Banded(string reference, string read, int score, int go, int ge, int bw)
        {
            int refLen = reference.Length, readLen = read.Length;
            int s1 = 8;
            var hb = new int[8];
            var eb = new int[8];
            var hc = new int[8];
            int s2 = 1024;
            var direction = new sbyte[s2];
            int width, widthD;
            int max;
            do
            {
                width = bw * 2 + 3;
                widthD = bw * 2 + 1;
                while (width >= s1)
                {
                    ++s1;
                    s1 = RoundUp32(s1);
                    Array.Resize(ref hb, s1); Array.Resize(ref eb, s1); Array.Resize(ref hc, s1);
                }

                while ((long)widthD * readLen * 3 >= s2)
                {
                    ++s2;
                    s2 = RoundUp32(s2);
                    Array.Resize(ref direction, s2);
                }

                for (int j = 1; j < width - 1; j++) hb[j] = 0;
                max = 0;
                for (int i = 0; i < readLen; i++)
                {
                    int beg = Math.Max(0, i - bw);
                    int end = Math.Min(refLen - 1, i + bw);
                    int edge = end + 1 < width - 1 ? end + 1 : width - 1;
                    int f = 0;
                    hb[0] = eb[0] = hb[edge] = eb[edge] = hc[0] = 0;
                    int line = widthD * i * 3;
                    int u = 0;
                    for (int j = beg; j <= end; j++)
                    {
                        int x = Math.Max(i - bw, 0);
                        u = j - x + 1;
                        int x1 = Math.Max(i - 1 - bw, 0);
                        int e = j - x1 + 1;
                        int b = j - x;
                        int d = j - x1;
                        int x2 = j - x;
                        int de = x2 * 3, df = x2 * 3 + 1, dh = x2 * 3 + 2;
                        int temp1 = i == 0 ? -go : hb[e] - go;
                        int temp2 = i == 0 ? -ge : eb[e] - ge;
                        eb[u] = temp1 > temp2 ? temp1 : temp2;
                        direction[line + de] = (sbyte)(temp1 > temp2 ? 3 : 2);
                        temp1 = hc[b] - go;
                        temp2 = f - ge;
                        f = temp1 > temp2 ? temp1 : temp2;
                        direction[line + df] = (sbyte)(temp1 > temp2 ? 5 : 4);
                        int e1 = eb[u] > 0 ? eb[u] : 0;
                        int f1 = f > 0 ? f : 0;
                        temp1 = e1 > f1 ? e1 : f1;
                        temp2 = hb[d] + Score(reference[j], read[i]);
                        hc[u] = temp1 > temp2 ? temp1 : temp2;
                        if (hc[u] > max) max = hc[u];
                        sbyte towards = e1 > f1 ? direction[line + de] : direction[line + df];
                        direction[line + dh] = temp1 <= temp2 ? (sbyte)1 : towards;
                    }

                    for (int j = 1; j <= u; j++) hb[j] = hc[j];
                }

                bw *= 2;
            }
            while (max < score);

            bw /= 2;
            int ii = readLen - 1, jj = refLen - 1, cnt = 0;
            char op = 'M', prev = 'M';
            int temp = 2;
            var cig = new List<(char, int)>();
            int row = (readLen - 1) * widthD * 3;
            while (ii > 0)
            {
                int x = Math.Max(ii - bw, 0);
                int t = (jj - x) * 3 + temp;
                switch (direction[row + t])
                {
                    case 1: ii--; jj--; temp = 2; row -= widthD * 3; op = 'M'; break;
                    case 2: ii--; temp = 0; row -= widthD * 3; op = 'I'; break;
                    case 3: ii--; temp = 2; row -= widthD * 3; op = 'I'; break;
                    case 4: jj--; temp = 1; op = 'D'; break;
                    case 5: jj--; temp = 2; op = 'D'; break;
                    default: throw new InvalidOperationException("SSW trace back error.");
                }

                if (op == prev) cnt++;
                else
                {
                    cig.Add((prev, cnt));
                    prev = op;
                    cnt = 1;
                }
            }

            if (op == 'M') cig.Add((op, cnt + 1));
            else
            {
                cig.Add((op, cnt));
                cig.Add(('M', 1));
            }

            cig.Reverse();
            return cig;
        }

        /// <summary><c>StripedSmithWaterman::Aligner::Align(query, ref)</c> with the default filter; null when the reference reports no alignment.</summary>
        public static SswAlignment? Align(string query, string reference)
        {
            if (query.Length == 0 || reference.Length == 0) return null;
            var (score, endRef, endRead) = Forward(query, reference, false, -1);
            if (score <= 0 || endRef < 0) return null;
            string rq = new string(query[..(endRead + 1)].Reverse().ToArray());
            var (_, revEndRef, revEndRead) = Forward(rq, reference[..(endRef + 1)], true, score);
            int refBegin = revEndRef;
            int queryBegin = endRead - revEndRead;
            int refLen = endRef - refBegin + 1, readLen = endRead - queryBegin + 1;
            int bw = Math.Abs(refLen - readLen) + 1;
            var cig = Banded(reference.Substring(refBegin, refLen), query.Substring(queryBegin, readLen), score, GapOpen, GapExtend, bw);
            int qi = queryBegin, ri = refBegin, matches = 0;
            foreach (var (op, ln) in cig)
            {
                if (op == 'M')
                {
                    for (int t = 0; t < ln; t++)
                    {
                        if (query[qi] == reference[ri]) matches++;
                        qi++;
                        ri++;
                    }
                }
                else if (op == 'I') qi += ln;
                else ri += ln;
            }

            return new SswAlignment(score, queryBegin, endRead, refBegin, endRef, matches);
        }
    }

    /// <summary>The gap analyzers of <c>path_extend/gap_analyzer.cpp</c>: <c>HammingGapAnalyzer</c>, <c>LAGapAnalyzer</c> (SSW overlap) and <c>CompositeGapAnalyzer</c>.</summary>
    internal static class SpadesGapAnalyzers
    {
        internal interface IGapAnalyzer
        {
            /// <summary>Returns (estimated distance, left trim, right trim) or null for the invalid gap description.</summary>
            (int Estimated, uint LeftTrim, uint RightTrim)? FixGap(int left, int right, int estimated);
        }

        internal sealed class HammingGapAnalyzer : IGapAnalyzer
        {
            private const double MinOverlapCoefficient = 0.05;
            private readonly PeCore.PeGraph _g;
            private readonly double _minGapScore;
            private readonly int _shortOverlap, _basicOverlap;

            public HammingGapAnalyzer(PeCore.PeGraph g, double minGapScore, int shortOverlap, int basicOverlap)
            {
                _g = g; _minGapScore = minGapScore; _shortOverlap = shortOverlap; _basicOverlap = basicOverlap;
            }

            public (int Estimated, uint LeftTrim, uint RightTrim)? FixGap(int left, int right, int estimated)
            {
                int maxOverlap = _basicOverlap;
                if (estimated < 0) maxOverlap -= estimated;
                maxOverlap = Math.Min(maxOverlap, _g.K + Math.Min(_g.Length(left), _g.Length(right)));
                double best = _minGapScore;
                int fixedGap = PeCore.InvalidGap;
                int minOverlap = 1;
                if (estimated < 0) minOverlap = Math.Max(minOverlap, (int)XMath.Round(MinOverlapCoefficient * (double)(-estimated)));
                string ls = _g.Sequence(left), rs = _g.Sequence(right);
                for (int l = maxOverlap; l >= minOverlap; l--)
                {
                    int dist = 0;
                    int off = _g.Length(left) + _g.K - l;
                    for (int i = 0; i < l; i++) if (ls[off + i] != rs[i]) dist++;
                    double score = 1.0 - (double)dist / (double)l;
                    if (XMath.Gr(score, best))
                    {
                        best = score;
                        fixedGap = -l;
                    }

                    if (l == _shortOverlap && fixedGap != PeCore.InvalidGap) break;
                }

                return fixedGap != PeCore.InvalidGap ? (fixedGap, 0u, 0u) : null;
            }
        }

        internal sealed class LaGapAnalyzer : IGapAnalyzer
        {
            private const double IdentityRatio = 0.9, EstimatedGapMultiplier = 2.0;
            private const int GapAdditional = 30;
            private readonly PeCore.PeGraph _g;
            private readonly int _minLaLength, _flankAddition;
            private readonly double _flankMultiplication;

            public LaGapAnalyzer(PeCore.PeGraph g, int minLaLength, double flankMultiplication, int flankAddition)
            {
                _g = g; _minLaLength = minLaLength; _flankMultiplication = flankMultiplication; _flankAddition = flankAddition;
            }

            public (int Estimated, uint LeftTrim, uint RightTrim)? FixGap(int left, int right, int estimated)
            {
                int estOverlap = estimated < 0 ? -estimated : 0;
                int flank = (int)XMath.Round((double)estOverlap * EstimatedGapMultiplier) + GapAdditional;
                string s1 = _g.Sequence(left), s2 = _g.Sequence(right);
                int start1 = flank > s1.Length ? 0 : s1.Length - flank;
                int end2 = flank > s2.Length ? s2.Length : flank;
                var al = SpadesSsw.Align(s1[start1..], s2[..end2]);
                int r1s = 0, r1e = 0, r2s = 0, r2e = 0, match = 0, size = 0;
                if (al.HasValue)
                {
                    r1s = al.Value.QueryBegin + start1; r1e = al.Value.QueryEnd + 1 + start1;
                    r2s = al.Value.RefBegin; r2e = al.Value.RefEnd + 1;
                    match = al.Value.Matches;
                    size = Math.Max(r1e - r1s, r2e - r2s);
                }

                if (size < _minLaLength) return null;
                int maxFlank = Math.Max(r2s, _g.Length(left) + _g.K - r1e);
                if ((int)XMath.Round((double)maxFlank * _flankMultiplication) + _flankAddition > size) return null;
                double identity = match == 0 ? 0.0 : (double)match / (double)size;
                if (XMath.Ls(identity, IdentityRatio)) return null;
                if (r1e <= _g.K || r2s >= _g.Length(right)) return null;
                return (-(r2e - r2s), (uint)(_g.Length(left) + _g.K - r1e), (uint)r2s);
            }
        }

        internal sealed class CompositeGapAnalyzer : IGapAnalyzer
        {
            private readonly List<IGapAnalyzer> _joiners;
            private readonly int _mayOverlap, _mustOverlap, _artificialGap;

            public CompositeGapAnalyzer(List<IGapAnalyzer> joiners, int mayOverlap, int mustOverlap, int artificialGap)
            {
                _joiners = joiners; _mayOverlap = mayOverlap; _mustOverlap = mustOverlap; _artificialGap = artificialGap;
            }

            public (int Estimated, uint LeftTrim, uint RightTrim)? FixGap(int left, int right, int estimated)
            {
                if (estimated > _mayOverlap) return (estimated, 0u, 0u);
                foreach (var j in _joiners)
                {
                    var r = j.FixGap(left, right, estimated);
                    if (r.HasValue) return r;
                }

                if (estimated < _mustOverlap) return null;
                return (Math.Max(estimated, _artificialGap), 0u, 0u);
            }
        }
    }
}
