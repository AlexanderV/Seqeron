namespace Seqeron.Genomics.Analysis;

// The FASTA heuristic for DNA (dropnfa): ktup word diagonals, initn / init1 / opt scores, banded final alignments.
//
// Derived from FASTA 36.3.8i (github.com/wrpearson/fasta36, tag v36.3.8i_14-Nov-2020), files src/dropnfa.c (init_work,
// do_fasta, savemax, spam, sconn, dmatch, FLOCAL_ALIGN, LOCAL_ALIGN, B_ALIGN / bg_align, bd_walign, bd_malign,
// do_walign), src/compacc2.c (merge_ares_chains) and src/upam.h (matrix +5/-4, hash codes).
// Copyright (c) 1996, 1997, 1998, 1999, 2002, 2014, 2015 by William R. Pearson and The Rector & Visitors of the University of
// Virginia. Licensed under the Apache License, Version 2.0 (http://www.apache.org/licenses/LICENSE-2.0); distributed on an
// "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND. Changes from the original: rewritten in C#; DNA only,
// the paths -S, -z 6 and protein comparison use are not carried.
public static partial class ComparativeGenomics
{
    /// <summary>FASTA's DNA alphabet; a residue code is the index plus one (0 ends a sequence).</summary>
    internal const string FastaDnaAlphabet = "ACGTURYMWSKDHVBN";

    private const int FastaDnaCodes = 17;
    private const int FastaBigNumber = 500000000; // BIGNUM

    // upam.h npam: lower triangle over "ACGTURYMWSKDHVBN".
    private static readonly int[] FastaDnaPam = BuildFastaDnaPam();

    private static int[] BuildFastaDnaPam()
    {
        ReadOnlySpan<sbyte> lower =
        [
            5,
            -4, 5,
            -4, -4, 5,
            -4, -4, -4, 5,
            -4, -4, -4, 5, 5,
            2, -1, 2, -1, -1, 2,
            -1, 2, -1, 2, 2, -2, 2,
            2, 2, -1, -1, -1, -1, -1, 2,
            2, -1, -1, 2, 2, 1, 1, 1, 2,
            -1, 2, 2, -1, -1, 1, 1, 1, -1, 2,
            -1, -1, 2, 2, 2, 1, 1, -1, 1, 1, 2,
            1, -2, 1, 1, 1, 1, -1, -1, 1, -1, 1, 1,
            1, 1, -2, 1, 1, -1, 1, 1, 1, -1, -1, -1, 1,
            1, 1, 1, -2, -2, 1, -1, 1, -1, 1, -1, -1, -1, 1,
            -2, 1, 1, 1, 1, -1, 1, -1, -1, 1, 1, -1, -1, -1, 1,
            -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1,
        ];
        var pam = new int[FastaDnaCodes * FastaDnaCodes];
        Array.Fill(pam, -FastaBigNumber);
        int k = 0;
        for (int i = 1; i < FastaDnaCodes; i++)
        {
            for (int j = 1; j <= i; j++)
                pam[i * FastaDnaCodes + j] = pam[j * FastaDnaCodes + i] = lower[k++];
        }

        return pam;
    }

    /// <summary>One alignment of the query frame against (a part of) a library sequence, 0-based half-open ranges.</summary>
    internal sealed class FastaDnaAlignment
    {
        public int QueryStart, QueryEnd, SubjectStart, SubjectEnd;

        /// <summary>The <c>opt</c> score of the search stage that found the alignment.</summary>
        public int Opt;

        /// <summary>Script: 0 = residue pair, k &gt; 0 = k library residues against a gap, k &lt; 0 = query residues.</summary>
        public readonly List<int> Script = [];
    }

    /// <summary>The FASTA heuristic for one query strand (FASTA's <c>f_struct</c> and <c>dropnfa.c</c>).</summary>
    internal sealed class FastaDnaAligner
    {
        private const int Shift = 2;                 // kshft: hash codes 0..3
        private const int NotHashed = 100;           // NMAP
        private const int BestDiagonals = 10;        // MAXSAV
        private const int MinLocalLength = 33;       // MIN_LOCAL_LEN
        private const int BandWidth = 16;            // optwid
        private const int AlignBandWidth = 32;       // optwid * 2 for the alignments
        private const int Minimum = -9999999;        // MININT

        // upam.h hnt: code -> 2-bit hash value; ambiguity codes hash as one base, N and the terminator do not.
        private static readonly int[] HashCode = [NotHashed, 0, 1, 2, 3, 3, 0, 1, 0, 0, 1, 2, 0, 0, 0, 1, NotHashed];

        private readonly byte[] _query;
        private readonly int _n0;
        private readonly int _gapOpen, _gapExtend;
        // Word size by query length (last_params()), and what follows from it.
        private readonly int _ktup, _hashMask;
        private readonly int _matchScore;            // pamh1 = scfact * ktup
        private readonly int _wordScore;             // pamh2 = scfact * ktup * ktup
        private readonly double _eJoin, _eOpt;       // E_join, E_band_opt times ktup_sq
        private readonly int[] _head;
        private readonly int[] _link;
        private Diagonal[] _diagonals = [];
        private readonly int[] _cc = new int[AlignBandWidth + 8], _dd = new int[AlignBandWidth + 8];
        private readonly int[] _cp = new int[AlignBandWidth + 8], _dp = new int[AlignBandWidth + 8];

        internal struct Diagonal
        {
            public int Score, Start, Stop, Saved;
        }

        internal struct Run
        {
            public int Score, Diagonal, Start, Stop;
        }

        /// <summary>Scores of one comparison: FASTA's <c>rstruct</c> and the diagonal of the best initial region.</summary>
        public struct Scores
        {
            public int Initn, Init1, Opt;

            /// <summary>Whether a banded optimization was run (only these scores enter the statistics).</summary>
            public bool Optimized;

            /// <summary>Whether the comparison was run at all (library sequence of at least ktup residues).</summary>
            public bool Compared;

            public int Offset;
        }

        public FastaDnaAligner(byte[] query, int gapOpen, int gapExtend)
        {
            _query = query;
            _n0 = query.Length;
            _gapOpen = gapOpen;
            _gapExtend = gapExtend;
            _ktup = _n0 switch { <= 20 => 1, < 50 => 2, < 100 => 3, _ => 6 };
            int ktupSquare = _ktup <= 3 ? _ktup * _ktup : _ktup;
            if (_ktup == 1) ktupSquare *= 2;
            (_eJoin, _eOpt) = (0.25 * ktupSquare, 0.05 * ktupSquare);
            (_matchScore, _wordScore) = (_ktup, _ktup * _ktup);
            _head = new int[1 << (Shift * _ktup)];
            _hashMask = (_head.Length >> Shift) - 1;
            _link = new int[_n0];
            Array.Fill(_head, -1);
            Array.Fill(_link, -1);

            int hv = 0, lkt = _ktup - 1, i0;
            for (i0 = 0; i0 < Math.Min(lkt, _n0); i0++)
            {
                if (HashCode[query[i0]] >= NotHashed) { hv = 0; lkt = i0 + _ktup; continue; }
                hv = (hv << Shift) + HashCode[query[i0]];
            }

            while (i0 < _n0)
            {
                if (HashCode[query[i0]] >= NotHashed)
                {
                    hv = 0;
                    lkt = i0 + _ktup - 1;
                    while ((i0 < lkt || HashCode[At(query, i0)] >= NotHashed) && i0 < _n0)
                    {
                        if (HashCode[query[i0]] >= NotHashed)
                        {
                            hv = 0;
                            lkt = i0 + _ktup;
                        }
                        else
                        {
                            hv = (hv << Shift) + HashCode[query[i0]];
                        }

                        i0++;
                    }
                }

                if (i0 >= _n0) break;
                hv = ((hv & _hashMask) << Shift) + HashCode[query[i0]];
                _link[i0] = _head[hv];
                _head[hv] = i0;
                i0++;
            }
        }

        private static int At(ReadOnlySpan<byte> sequence, int i) => (uint)i < (uint)sequence.Length ? sequence[i] : 0;

        private static int Pam(int a, int b) => FastaDnaPam[a * FastaDnaCodes + b];

        // ELK_to_s()
        private static int ScoreOfExpect(double e, int n0, int n1) =>
            FastaScoreOfExpect(e, n0, n1, lambda: 0.1915283203125, k: 0.17292511615109113, h: 0.35672371893300681);

        /// <summary>The search stage (<c>do_work</c>): statistical join / optimization thresholds, band of 16.</summary>
        public Scores Score(ReadOnlySpan<byte> subject) =>
            Compare(subject, ScoreOfExpect(_eJoin, _n0, subject.Length), ScoreOfExpect(_eOpt, _n0, subject.Length),
                BandWidth, optimizedWithoutCut: false);

        // do_fasta()
        private Scores Compare(ReadOnlySpan<byte> subject, int joinCut, int optCut, int bandWidth, bool optimizedWithoutCut)
        {
            var result = new Scores();
            int n1 = subject.Length;
            if (n1 < _ktup) return result;
            result.Compared = true;
            result.Optimized = optimizedWithoutCut;

            int nd = _n0 + n1;
            if (_diagonals.Length < nd + 1)
            {
                _diagonals = new Diagonal[nd + 1];
                for (int i = 0; i < _diagonals.Length; i++) _diagonals[i] = new Diagonal { Stop = -1, Saved = -1 };
            }

            var diagonals = _diagonals;
            Span<Run> runs = stackalloc Run[BestDiagonals];
            runs.Clear();
            int low = 0, lowScore = 0;
            int lowest = int.MaxValue, highest = -1; // dpmin, dpmax

            int hash = 0, lkt = _ktup - 1, position;
            for (position = 0; (position < lkt || HashCode[At(subject, position)] >= NotHashed) && position < n1; position++)
            {
                if (HashCode[subject[position]] >= NotHashed)
                {
                    hash = 0;
                    lkt = position + _ktup;
                    continue;
                }

                hash = ((hash & _hashMask) << Shift) + HashCode[subject[position]];
            }

            int noff = _n0 - 1;
            position--;
            while (++position < n1) // the body skips unhashed letters, as FASTA's loop does
            {
                if (HashCode[subject[position]] >= NotHashed)
                {
                    position = NextHashed(subject, position);
                    if (position >= n1) break;
                    hash = 0;
                }

                hash = ((hash & _hashMask) << Shift) + HashCode[subject[position]];
                int t = _head[hash];
                if (t < 0) continue;
                int diagonal = noff + position;
                if (diagonal - t < lowest) lowest = diagonal - t;
                for (; t >= 0; t = _link[t])
                {
                    int d = diagonal - t;
                    ref var run = ref diagonals[d];
                    int score = run.Stop;
                    if (score >= 0)
                    {
                        score += _ktup;
                        score -= position;
                        if (score <= 0)
                        {
                            int old = run.Score;
                            score += _wordScore;
                            if (score < 0 && lowScore < old) lowScore = SaveBest(ref run, d, runs, ref low);
                            score += old;
                            if (score >= _wordScore)
                            {
                                run.Score = score;
                                run.Stop = position;
                            }
                            else
                            {
                                run.Score = _wordScore;
                                run.Stop = position;
                                run.Start = position - (_ktup - 1);
                            }
                        }
                        else
                        {
                            run.Score += _matchScore;
                            run.Stop = position;
                        }
                    }
                    else
                    {
                        run.Score = _wordScore;
                        run.Stop = position;
                        run.Start = position - (_ktup - 1);
                    }

                    if (d > highest) highest = d;
                }
            }

            for (int d = lowest; d <= highest; d++)
            {
                ref var run = ref diagonals[d];
                if (run.Score > lowScore) lowScore = SaveBest(ref run, d, runs, ref low);
                run.Stop = -1;
                run.Saved = -1;
                run.Score = 0;
            }

            // spam() of the saved regions; vptr
            bool extend = _n0 < 50 || n1 < 50;
            Span<int> kept = stackalloc int[BestDiagonals];
            int saved = 0;
            for (int i = 0; i < BestDiagonals; i++)
            {
                if (runs[i].Score <= 0) continue;
                runs[i].Score = RescoreRun(subject, ref runs[i], noff, extend);
                if (runs[i].Score > 0) kept[saved++] = i;
            }

            if (saved <= 0) return result;

            int best = kept[0];
            for (int i = 1; i < saved; i++)
            {
                if (runs[kept[i]].Score > runs[best].Score) best = kept[i];
            }

            int init1 = runs[best].Score;
            int joinPenalty = -(_gapOpen + 2 * _gapExtend); // pgap
            int joined = init1 >= joinCut
                ? Join(runs, kept[..saved], joinCut, noff, joinPenalty, overlap: 0)
                : init1;
            result.Init1 = init1;
            result.Initn = Math.Max(joined, init1);
            result.Opt = result.Initn;
            result.Offset = noff - runs[best].Diagonal;
            if (result.Initn > optCut)
            {
                result.Opt = BandScore(subject, result.Offset, bandWidth);
                result.Optimized = true;
            }

            return result;
        }

        // The next hashed letter after position; FASTA steps over one letter before it tests.
        private static int NextHashed(ReadOnlySpan<byte> subject, int position)
        {
            position++;
            while (HashCode[At(subject, position)] >= NotHashed && position < subject.Length) position++;
            return position;
        }

        // savemax()
        internal static int SaveBest(ref Diagonal diagonal, int d, Span<Run> runs, ref int low)
        {
            int i;
            int k = diagonal.Saved;
            if (k >= 0 && runs[k].Diagonal == d && runs[k].Start == diagonal.Start)
            {
                runs[k].Stop = diagonal.Stop;
                if ((i = diagonal.Score) <= runs[k].Score) return runs[low].Score;
                runs[k].Score = i;
                if (k != low) return runs[low].Score;
            }
            else
            {
                i = runs[low].Score = diagonal.Score;
                runs[low].Diagonal = d;
                runs[low].Start = diagonal.Start;
                runs[low].Stop = diagonal.Stop;
                diagonal.Saved = low;
            }

            for (int m = 0; m < runs.Length; m++)
            {
                if (runs[m].Score < i)
                {
                    i = runs[m].Score;
                    low = m;
                }
            }

            return i;
        }

        // spam(): the best matrix-scored segment of a word run, extended for short sequences.
        private int RescoreRun(ReadOnlySpan<byte> subject, ref Run run, int noff, bool extend)
        {
            const int xdrop = 4; // -pam_l
            int shift = noff - run.Diagonal; // query position = library position + shift
            int position = run.Start, total = 0;
            int currentStart = position, currentStop = 0, currentScore = 0;
            int maxStart = 0, maxStop = 0, maxScore = 0;
            for (; position <= run.Stop; position++)
            {
                total += Pam(At(_query, position + shift), At(subject, position));
                if (total > currentScore)
                {
                    currentStop = position;
                    currentScore = total;
                }
                else if (total < 0)
                {
                    if (currentScore > maxScore) (maxStart, maxStop, maxScore) = (currentStart, currentStop, currentScore);
                    total = currentScore = 0;
                    currentStart = position + 1;
                    if (position >= run.Stop) break;
                }
            }

            if (currentScore > maxScore) (maxStart, maxStop, maxScore) = (currentStart, currentStop, currentScore);

            if (extend && maxScore > xdrop)
            {
                if (maxStop == run.Stop)
                {
                    total = maxScore;
                    int threshold = maxScore - xdrop;
                    position = run.Stop;
                    while (total > threshold)
                    {
                        ++position;
                        total += Pam(At(_query, position + shift), At(subject, position));
                        if (total > maxScore)
                        {
                            maxStart = position; // the start, not the stop, as in FASTA
                            maxScore = total;
                            threshold = total - xdrop;
                        }
                    }
                }

                if (maxStart == run.Start)
                {
                    total = maxScore;
                    int threshold = maxScore - xdrop;
                    position = run.Start;
                    while (total > threshold)
                    {
                        --position;
                        total += Pam(At(_query, position + shift), At(subject, position));
                        if (total > maxScore)
                        {
                            maxStart = position;
                            maxScore = total;
                            threshold = total - xdrop;
                        }
                    }
                }
            }

            run.Start = maxStart;
            run.Stop = maxStop;
            return maxScore;
        }

        // kpsort(): the saved regions by library start.
        internal static void SortByLibraryStart(ReadOnlySpan<Run> runs, Span<int> order)
        {
            ReadOnlySpan<int> gaps = [21, 7, 3, 1];
            foreach (int gap in gaps)
            {
                for (int i = gap; i < order.Length; i++)
                {
                    int item = order[i], j = i, start = runs[item].Start;
                    while (j >= gap && runs[order[j - gap]].Start > start)
                    {
                        order[j] = order[j - gap];
                        j -= gap;
                    }

                    order[j] = item;
                }
            }
        }

        // sconn(): initn, the best chain of compatible initial regions (kpsort by library start first).
        internal static int Join(
            ReadOnlySpan<Run> runs, Span<int> order, int joinCut, int noff, int joinPenalty, int overlap)
        {
            SortByLibraryStart(runs, order);

            Span<int> score = stackalloc int[BestDiagonals];
            Span<int> region = stackalloc int[BestDiagonals];
            Span<int> list = stackalloc int[BestDiagonals]; // entries by decreasing chain score
            int entries = 0, listed = 0;
            foreach (int r in order)
            {
                if (runs[r].Score < joinCut) continue;
                int start = runs[r].Start;
                int queryStart = start - runs[r].Diagonal + noff;
                int chain = runs[r].Score;
                for (int l = 0; l < listed; l++)
                {
                    var previous = runs[region[list[l]]];
                    if (previous.Stop < start + overlap && previous.Stop - previous.Diagonal + noff < queryStart + overlap)
                    {
                        chain = score[list[l]] + runs[r].Score + joinPenalty;
                        break;
                    }
                }

                score[entries] = chain;
                region[entries] = r;
                int at = 0;
                while (at < listed && chain <= score[list[at]]) at++;
                // As in FASTA, an entry that no listed chain is below is not linked into the list (only the first is).
                if (at < listed || listed == 0)
                {
                    for (int l = listed; l > at; l--) list[l] = list[l - 1];
                    list[at] = entries;
                    listed++;
                }

                entries++;
            }

            return listed > 0 ? score[list[0]] : 0;
        }

        // dmatch() + FLOCAL_ALIGN(): banded Smith-Waterman around the diagonal of the best initial region.
        private int BandScore(ReadOnlySpan<byte> subject, int offset, int width)
        {
            int n = subject.Length, m = _n0;
            int window = Math.Min(n, width);
            int low = -(window / 2) - offset;
            int up = low + window;
            low = Math.Max(-m, low);
            up = Math.Min(n, up);
            if (up - low + 1 < 1) return 0;

            int g = _gapOpen, h = _gapExtend, open = g + h;
            int band = up - low + 1;
            int left = BandStart(low, up);
            int right = band;
            int si = Math.Max(0, -up);
            int ei = Math.Min(m, n - low);
            int[] cc = _cc, dd = _dd; // index k of the C arrays is k + 1 here
            cc[left + 1] = 0;
            for (int j = left + 1; j <= right; j++)
            {
                cc[j + 1] = 0;
                dd[j + 1] = -g;
            }

            cc[right + 2] = Minimum;
            dd[right + 2] = Minimum;
            int best = 0;
            cc[left] = Minimum;
            dd[left + 1] = -g;

            for (int i = si + 1; i <= ei; i++)
            {
                if (i > n - up) right--;
                if (left > 1) left--;
                int row = _query[i - 1] * FastaDnaCodes;
                int c, d, e, ib;
                if ((c = cc[left + 2] - open) > (d = dd[left + 2] - h)) d = c;
                if ((ib = left + low - 1 + i) > 0) c = cc[left + 1] + FastaDnaPam[row + At(subject, ib - 1)];
                if (d > c) c = d;
                if (c < 0) c = 0;
                e = c - g;
                dd[left + 1] = d;
                cc[left + 1] = c;
                if (c > best) best = c;

                for (int k = left + 1; k <= right; k++)
                {
                    if ((c = c - open) > (e = e - h)) e = c;
                    if ((c = cc[k + 2] - open) > (d = dd[k + 2] - h)) d = c;
                    c = cc[k + 1] + FastaDnaPam[row + At(subject, k + low - 2 + i)];
                    if (e > c) c = e;
                    if (d > c) c = d;
                    if (c < 0) c = 0;
                    cc[k + 1] = c;
                    dd[k + 1] = d;
                    if (c > best) best = c;
                }
            }

            return best;
        }

        // First band column of the first row.
        private static int BandStart(int low, int up)
        {
            if (low > 0) return 1;
            return up < 0 ? up - low + 1 : 1 - low;
        }

        // bd_walign() + LOCAL_ALIGN(): the band's best local alignment; ends found forward, start by a backward pass,
        // the script by the global banded aligner between them.
        private void BandAlign(ReadOnlySpan<byte> subject, int offset, FastaDnaAlignment alignment)
        {
            int n = subject.Length, m = _n0;
            int window = Math.Min(n, AlignBandWidth);
            int low = -(window / 2) - offset;
            int up = low + window;
            int bandLow = low, bandUp = up;
            low = Math.Max(-m, low);
            up = Math.Min(n, up);
            int band = up - low + 1;
            if (band < 1) return;

            int g = _gapOpen, h = _gapExtend, open = g + h;
            int left = BandStart(low, up);
            int right = band;
            int si = Math.Max(0, -up);
            int ei = Math.Min(m, n - low);
            int[] cc = _cc, dd = _dd;
            cc[left + 1] = 0;
            for (int j = left + 1; j <= right; j++)
            {
                cc[j + 1] = 0;
                dd[j + 1] = -g;
            }

            cc[right + 2] = Minimum;
            dd[right + 2] = Minimum;
            int best = 0, endI = si, endJ = si + low;
            cc[left] = Minimum;
            dd[left + 1] = -g;
            int c, d, e, ib;
            for (int i = si + 1; i <= ei; i++)
            {
                if (i > n - up) right--;
                if (left > 1) left--;
                int row = _query[i - 1] * FastaDnaCodes;
                if ((c = cc[left + 2] - open) > (d = dd[left + 2] - h)) d = c;
                if ((ib = left + low - 1 + i) > 0) c = cc[left + 1] + FastaDnaPam[row + At(subject, ib - 1)];
                if (d > c) c = d;
                if (c < 0) c = 0;
                e = c - g;
                dd[left + 1] = d;
                cc[left + 1] = c;
                if (c > best) (best, endI, endJ) = (c, i, ib);

                for (int k = left + 1; k <= right; k++)
                {
                    if ((c = c - open) > (e = e - h)) e = c;
                    if ((c = cc[k + 2] - open) > (d = dd[k + 2] - h)) d = c;
                    c = cc[k + 1] + FastaDnaPam[row + At(subject, k + low - 2 + i)];
                    if (e > c) c = e;
                    if (d > c) c = d;
                    if (c < 0) c = 0;
                    cc[k + 1] = c;
                    dd[k + 1] = d;
                    if (c > best) (best, endI, endJ) = (c, i, k + low - 1 + i);
                }
            }

            if (best <= 0) return; // FASTA keeps an empty alignment

            left = Math.Max(1, -endI - low + 1);
            right = band - (up - (endJ - endI));
            cc[right + 1] = 0;
            int t = -g;
            for (int j = right - 1; j >= left; j--)
            {
                cc[j + 1] = t -= h;
                dd[j + 1] = t - g;
            }

            for (int j = right + 1; j <= band; ++j) cc[j + 1] = Minimum;
            cc[left] = dd[left] = Minimum;
            dd[right + 1] = -g;
            int startI = -1, startJ = -1;
            bool found = false;
            for (int i = endI; i >= 1 && !found; i--)
            {
                if (i + low <= 0) left++;
                if (right < band) right++;
                int row = _query[i - 1] * FastaDnaCodes;
                if ((c = cc[right] - open) > (d = dd[right] - h)) d = c;
                if ((ib = right + low - 1 + i) <= n) c = cc[right + 1] + FastaDnaPam[row + At(subject, ib - 1)];
                if (d > c) c = d;
                e = c - g;
                dd[right + 1] = d;
                cc[right + 1] = c;
                if (c == best)
                {
                    (startI, startJ, found) = (i, ib, true);
                    break;
                }

                for (int k = right - 1; k >= left; k--)
                {
                    if ((c = c - open) > (e = e - h)) e = c;
                    if ((c = cc[k] - open) > (d = dd[k] - h)) d = c;
                    c = cc[k + 1] + FastaDnaPam[row + At(subject, k + low - 2 + i)];
                    if (e > c) c = e;
                    if (d > c) c = d;
                    cc[k + 1] = c;
                    dd[k + 1] = d;
                    if (c == best)
                    {
                        (startI, startJ, found) = (i, k + low - 1 + i, true);
                        break;
                    }
                }
            }

            if (startI < 0 || startI > m || startJ < 0 || startJ > n)
                throw new InvalidOperationException("Banded local alignment: no start found.");

            alignment.QueryStart = startI - 1;
            alignment.SubjectStart = startJ - 1;
            alignment.QueryEnd = endI;
            alignment.SubjectEnd = endJ;

            // B_ALIGN
            var trace = new Trace(m + AlignBandWidth + 8);
            int width = endI - startI + 1, height = endJ - startJ + 1;
            int lower = bandLow - (startJ - startI), upper = bandUp - (startJ - startI);
            lower = Math.Min(Math.Max(-width, lower), Math.Min(height - width, 0));
            upper = Math.Max(Math.Min(height, upper), Math.Max(height - width, 0));
            if (height <= 0)
            {
                if (width > 0) trace.Delete(width);
            }
            else if (width <= 0)
            {
                trace.Insert(height);
            }
            else if (upper - lower + 1 <= 1)
            {
                for (int i = 1; i <= width; i++) trace.Replace();
            }
            else
            {
                Global(subject, startI - 1, startJ - 1, width, height, lower, upper, 0, 0, trace);
            }

            alignment.Script.AddRange(trace.Script);
        }

        // The script of B_ALIGN and the crossing-point arrays its recursion shares.
        private sealed class Trace(int size)
        {
            public readonly List<int> Script = [];
            public readonly int[][] Mp = [new int[size], new int[size], new int[size]];
            public readonly int[][] Mt = [new int[size], new int[size], new int[size]];
            public readonly int[] Fp = new int[size], Ft = new int[size];
            private int _last;

            public void Delete(int k)
            {
                if (_last < 0)
                {
                    _last -= k;
                    Script[^1] = _last;
                }
                else
                {
                    _last = -k;
                    Script.Add(_last);
                }
            }

            public void Insert(int k)
            {
                if (_last > 0)
                {
                    _last += k;
                    Script[^1] = _last;
                }
                else
                {
                    _last = k;
                    Script.Add(_last);
                }
            }

            public void Replace()
            {
                _last = 0;
                Script.Add(0);
            }
        }

        // bg_align(): Myers-Miller divide and conquer in a band over query[a ..] (M residues) and subject[b ..] (N).
        private void Global(ReadOnlySpan<byte> subject, int a, int b, int m, int n, int low, int up, int tb, int te,
            Trace trace)
        {
            int rmid, k, l, r, t1, t2, t3, kt;
            int g = _gapOpen, h = _gapExtend;
            {
                if (n <= 0)
                {
                    if (m > 0) trace.Delete(m);
                    return;
                }

                if (m <= 0)
                {
                    trace.Insert(n);
                    return;
                }

                int band = up - low + 1;
                if (band <= 1)
                {
                    for (int i = 1; i <= m; i++) trace.Replace();
                    return;
                }

                int open = g + h;
                int midd = band / 2 + 1;
                rmid = low + midd - 1;
                int left = 1 - low, right = up - low + 1;
                int[] cc = _cc, dd = _dd, cpa = _cp, dpa = _dp; // index k of the C arrays is k + 1 here
                var mp = trace.Mp;
                var mt = trace.Mt;
                int ip = 0, c = 0, d = 0, e = 0;
                if (left < midd)
                {
                    for (int j = 0; j < midd; j++) cpa[j + 1] = dpa[j + 1] = -1;
                    for (int j = midd; j <= right; j++) cpa[j + 1] = dpa[j + 1] = 0;
                    mp[0][0] = mp[1][0] = mp[2][0] = -1;
                    mt[0][0] = mt[1][0] = mt[2][0] = 0;
                }
                else if (left > midd)
                {
                    int fr = left - midd;
                    for (int j = 0; j <= midd; j++) cpa[j + 1] = dpa[j + 1] = fr;
                    for (int j = midd + 1; j <= right; j++) cpa[j + 1] = dpa[j + 1] = -1;
                    mp[0][fr] = mp[1][fr] = mp[2][fr] = -1;
                    mt[0][fr] = mt[1][fr] = mt[2][fr] = 0;
                }
                else
                {
                    for (int j = 0; j <= right; j++) cpa[j + 1] = dpa[j + 1] = 0;
                    mp[0][0] = mp[1][0] = mp[2][0] = -1;
                    mt[0][0] = mt[1][0] = mt[2][0] = 0;
                }

                cc[left + 1] = 0;
                int t = tb == 2 ? 0 : -g;
                for (int j = left + 1; j <= right; j++)
                {
                    cc[j + 1] = t -= h;
                    dd[j + 1] = t - g;
                }

                cc[right + 2] = Minimum;
                dd[right + 2] = Minimum;
                dd[left + 1] = tb == 1 ? 0 : -g;
                cc[left] = Minimum;
                for (int i = 1; i <= m; i++)
                {
                    if (i > n - up) right--;
                    if (left > 1) left--;
                    int row = At(_query, a + i - 1) * FastaDnaCodes;
                    int ib;
                    if ((c = cc[left + 2] - open) > (d = dd[left + 2] - h))
                    {
                        d = c;
                        dpa[left + 1] = cpa[left + 2];
                    }
                    else
                    {
                        dpa[left + 1] = dpa[left + 2];
                    }

                    if ((ib = left + low - 1 + i) > 0) c = cc[left + 1] + FastaDnaPam[row + At(subject, b + ib - 1)];
                    if (d > c || ib <= 0)
                    {
                        c = d;
                        cpa[left + 1] = dpa[left + 1];
                    }

                    e = c - g;
                    dd[left + 1] = d;
                    cc[left + 1] = c;
                    ip = cpa[left + 1];
                    if (left == midd) cpa[left + 1] = dpa[left + 1] = ip = i;
                    for (int cur = left + 1; cur <= right; cur++)
                    {
                        if (cur != midd)
                        {
                            if ((c = c - open) > (e = e - h))
                            {
                                e = c;
                                ip = cpa[cur];
                            }

                            if ((c = cc[cur + 2] - open) > (d = dd[cur + 2] - h))
                            {
                                d = c;
                                dpa[cur + 1] = cpa[cur + 2];
                            }
                            else
                            {
                                dpa[cur + 1] = dpa[cur + 2];
                            }

                            c = cc[cur + 1] + FastaDnaPam[row + At(subject, b + cur + low - 2 + i)];
                            if (c < d || c < e)
                            {
                                if (e > d)
                                {
                                    c = e;
                                    cpa[cur + 1] = ip;
                                }
                                else
                                {
                                    c = d;
                                    cpa[cur + 1] = dpa[cur + 1];
                                }
                            }

                            cc[cur + 1] = c;
                            dd[cur + 1] = d;
                        }
                        else
                        {
                            if ((c = c - open) > (e = e - h))
                            {
                                e = c;
                                mp[1][i] = cpa[cur];
                                mt[1][i] = 2;
                            }
                            else
                            {
                                mp[1][i] = ip;
                                mt[1][i] = 2;
                            }

                            if ((c = cc[cur + 2] - open) > (d = dd[cur + 2] - h))
                            {
                                d = c;
                                mp[2][i] = cpa[cur + 2];
                                mt[2][i] = 1;
                            }
                            else
                            {
                                mp[2][i] = dpa[cur + 2];
                                mt[2][i] = 1;
                            }

                            c = cc[cur + 1] + FastaDnaPam[row + At(subject, b + cur + low - 2 + i)];
                            if (c < d || c < e)
                            {
                                if (e > d)
                                {
                                    c = e;
                                    mp[0][i] = mp[1][i];
                                    mt[0][i] = 2;
                                }
                                else
                                {
                                    c = d;
                                    mp[0][i] = mp[2][i];
                                    mt[0][i] = 1;
                                }
                            }
                            else
                            {
                                mp[0][i] = i - 1;
                                mt[0][i] = 0;
                            }

                            if (c - g > e)
                            {
                                mp[1][i] = mp[0][i];
                                mt[1][i] = mt[0][i];
                            }

                            if (c - g > d)
                            {
                                mp[2][i] = mp[0][i];
                                mt[2][i] = mt[0][i];
                            }

                            cpa[cur + 1] = dpa[cur + 1] = ip = i;
                            cc[cur + 1] = c;
                            dd[cur + 1] = d;
                        }
                    }
                }

                if (te == 1 && d + g > c)
                {
                    k = dpa[right + 1];
                    l = 2;
                }
                else if (te == 2 && e + g > c)
                {
                    k = ip;
                    l = 1;
                }
                else
                {
                    k = cpa[right + 1];
                    l = 0;
                }

                if (rmid > n - m) l = 2;
                else if (rmid < n - m) l = 1;
            }

            var fp = trace.Fp;
            var ft = trace.Ft;
            for (r = -1; k > -1; r = k, k = trace.Mp[l][r], l = trace.Mt[l][r])
            {
                fp[k] = r;
                ft[k] = l;
            }

            if (r == -1)
            {
                if (rmid < 0) Global(subject, a, b, m, n, rmid + 1, up, tb, te, trace);
                else Global(subject, a, b, m, n, low, rmid - 1, tb, te, trace);
                return;
            }

            k = r;
            l = fp[k];
            kt = ft[k];

            if (rmid < 0)
            {
                Global(subject, a, b, r - 1, r + rmid, rmid + 1, Math.Min(up, r + rmid), tb, 1, trace);
                trace.Delete(1);
            }
            else if (rmid > 0)
            {
                Global(subject, a, b, r, r + rmid - 1, Math.Max(-r, low), rmid - 1, tb, 2, trace);
                trace.Insert(1);
            }

            t2 = up - rmid - 1;
            t3 = low - rmid + 1;
            for (; l > -1; k = l, l = fp[k], kt = ft[k])
            {
                if (kt == 0)
                {
                    trace.Replace();
                }
                else if (kt == 1)
                {
                    trace.Insert(1);
                    t1 = l - k - 1;
                    Global(subject, a + k, b + k + rmid + 1, t1, t1, 0, Math.Min(t1, t2), 2, 1, trace);
                    trace.Delete(1);
                }
                else
                {
                    trace.Delete(1);
                    t1 = l - k - 1;
                    Global(subject, a + k + 1, b + k + rmid, t1, t1, Math.Max(-t1, t3), 0, 1, 2, trace);
                    trace.Insert(1);
                }
            }

            if (n - m > rmid)
            {
                trace.Insert(1);
                t1 = k + rmid + 1;
                Global(subject, a + k, b + t1, m - k, n - t1, 0, Math.Min(n - t1, t2), 2, te, trace);
            }
            else if (n - m < rmid)
            {
                trace.Delete(1);
                t1 = m - (k + 1);
                Global(subject, a + k + 1, b + k + rmid, t1, n - (k + rmid), Math.Max(-t1, t3), 0, 1, te, trace);
            }
        }

        /// <summary>
        /// The alignments of a reported library sequence (<c>do_walign</c> + <c>bd_malign</c>): the best one and, left and
        /// right of it, further alignments whose <c>opt</c> score exceeds <paramref name="threshold"/>, merged by score.
        /// </summary>
        public List<FastaDnaAlignment> Align(ReadOnlySpan<byte> subject, int threshold) => Align(subject, threshold, true)!;

        private List<FastaDnaAlignment>? Align(ReadOnlySpan<byte> subject, int threshold, bool first)
        {
            // do_walign(): no statistical thresholds, cgap = optcut = 0, band 32.
            var scores = Compare(subject, 0, 0, AlignBandWidth, optimizedWithoutCut: true);
            var alignment = new FastaDnaAlignment();
            if (first || scores.Opt > threshold)
            {
                alignment.Opt = scores.Opt;
                // Without any initial region FASTA aligns around an uninitialized diagonal and gets an empty alignment.
                if (scores.Init1 > 0) BandAlign(subject, scores.Offset, alignment);
            }

            var chain = new List<FastaDnaAlignment> { alignment };
            if (alignment.Opt <= threshold) return chain;

            int minimum = Math.Min(MinLocalLength, _n0);
            List<FastaDnaAlignment>? leftChain = null, rightChain = null;
            int bestSide = -1;
            if (alignment.SubjectStart >= minimum)
            {
                leftChain = Align(subject[..alignment.SubjectStart], threshold, false)!;
                if (leftChain[0].Opt > threshold) bestSide = leftChain[0].Opt;
                else leftChain = null;
            }

            int offset = alignment.SubjectEnd;
            if (subject.Length - offset >= minimum)
            {
                rightChain = Align(subject[offset..], threshold, false)!;
                if (rightChain[0].Opt > threshold)
                {
                    foreach (var a in rightChain)
                    {
                        a.SubjectStart += offset;
                        a.SubjectEnd += offset;
                    }

                    bestSide = Math.Max(bestSide, rightChain[0].Opt);
                }
                else
                {
                    rightChain = null;
                }
            }

            if (bestSide <= threshold) return chain;
            return MergeFastaChains(MergeFastaChains(chain, leftChain, a => a.Opt), rightChain, a => a.Opt);
        }
    }

    // merge_ares_chains(): two chains of alignments of one library sequence, each headed by its best.
    // ELK_to_s(): the score whose expectation is e under the Karlin-Altschul parameters, with the length correction.
    private static int FastaScoreOfExpect(double e, int n0, int n1, double lambda, double k, double h)
    {
        double f = Math.Log(k * n0 * (double)n1) / h;
        double m = Math.Max(n0 - f, 1.0), n = Math.Max(n1 - f, 1.0);
        return (int)(Math.Log(k * m * n / e) / lambda);
    }

    // merge_ares_chains(): merge two score-ordered chains. Among equal scores the chain that supplied the previous
    // alignment goes on (the current one at the head).
    private static List<T> MergeFastaChains<T>(List<T> current, List<T>? other, Func<T, int> score)
    {
        if (other is null) return current;
        var (main, alternate) = score(current[0]) >= score(other[0]) ? (current, other) : (other, current);
        var merged = new List<T>(current.Count + other.Count);
        int i = 0, j = 0;
        while (i < main.Count && j < alternate.Count)
        {
            while (i < main.Count && score(main[i]) >= score(alternate[j])) merged.Add(main[i++]);
            if (i >= main.Count) break;
            (main, alternate, i, j) = (alternate, main, j, i);
        }

        for (; i < main.Count; i++) merged.Add(main[i]);
        for (; j < alternate.Count; j++) merged.Add(alternate[j]);
        return merged;
    }
}
