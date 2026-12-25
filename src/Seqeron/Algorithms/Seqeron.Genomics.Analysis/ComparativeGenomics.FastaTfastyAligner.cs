namespace Seqeron.Genomics.Analysis;

// The comparison of FASTA36's tfasty: a protein against one library DNA sequence translated in three frames of one strand,
// with frameshifts and substitutions inside codons - word heuristic, banded optimization, local alignment with linear-space
// traceback and the further non-overlapping alignments.
//
// Derived from FASTA 36.3.8i (github.com/wrpearson/fasta36, tag v36.3.8i_14-Nov-2020), files src/dropfz3.c (compiled with
// TFAST), src/faatran.c (translation) and src/compacc2e.c (merge_ares_chains). Copyright (c) 1996, 1997, 1998, 1999, 2002,
// 2014, 2015 by William R. Pearson and The Rector & Visitors of the University of Virginia; the frameshift alignment
// algorithms are by Zheng Zhang and W. R. Pearson. Licensed under the Apache License, Version 2.0
// (http://www.apache.org/licenses/LICENSE-2.0); distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY
// KIND. Changes from the original: rewritten in C#.
//
// Some buffers are deliberately kept between comparisons of one query, as in FASTA: the banded optimization reads a few
// codon numbers past the end of a library sequence, which are those left by earlier, longer ones.
public static partial class ComparativeGenomics
{
    private const int FastaTfastyGapOpen = 12, FastaTfastyGapExtend = 2; // -f -12 -g -2
    private const int FastaTfastyFrameShift = 20;                         // -h -20
    private const int FastaTfastySubstitution = 24;                       // -j: a nucleotide substituted in a codon, -24

    // faatran.c aacmap: the standard genetic code with the codons numbered in ACGT order.
    private const string FastaCodonTable = "KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF";

    /// <summary>One frameshift alignment: query residues [QueryStart, QueryEnd) and the library codons.</summary>
    internal sealed class FastaTfastyAlignment
    {
        /// <summary>Score of the comparison that found the alignment (FASTA's <c>opt</c>).</summary>
        public int Opt;

        public int QueryStart, QueryEnd;

        /// <summary>Nucleotide (of the strand read) at which the first codon starts, and FASTA's alignment bound
        /// <c>max1</c> (two past the start of the last codon).</summary>
        public int NucleotideStart, NucleotideEnd;

        /// <summary>Operations: 3 = residue against a codon, 2 / 4 = residue against 2 / 4 nucleotides (frameshift),
        /// 5 = codon against a gap, 0 = residue against a gap.</summary>
        public List<int> Operations = [];
    }

    /// <summary>The FASTA tfasty comparison of one query (FASTA's <c>f_struct</c> and <c>dropfz3.c</c> with TFAST).</summary>
    internal sealed class FastaTfastyAligner
    {
        private const int Shift = 5;                 // kshft for residue hash codes up to 21
        private const int NotHashed = 33;            // NMAP
        private const int BestDiagonals = 10;        // MAXSAV
        private const int MinLocalLength = 33;       // MIN_LOCAL_LEN
        private const int BandWidth = 16;            // optwid
        private const int AlignBandWidth = 32;       // optwid * 2 for the alignments
        private const int UnknownCodon = 106;        // codon number of a window with N (CGGG, which is read as AGGG)
        private const int Separator = -500000000;    // -BIGNUM: score against the end of a translated frame

        // upam.h h_NCBIstdaa: the hash value of each residue of -ABCDEFGHIKLMNPQRSTVWXYZU*OJ.
        private static readonly int[] ResidueHash =
        [
            NotHashed, 1, 13, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, NotHashed, 21, 5, 3,
            NotHashed, 10, 11,
        ];

        // upam.h hnt (codon numbering) and faatran.c snt (translation; 4 = unknown) over the codes of ACGTURYMWSKDHVBN.
        private static readonly int[] CodonBase = [NotHashed, 0, 1, 2, 3, 3, 0, 1, 0, 0, 1, 2, 0, 0, 0, 1, NotHashed];
        private static readonly int[] TranslationBase = [0, 0, 1, 2, 3, 3, 0, 1, 0, 0, 4, 4, 4, 4, 4, 4, 4];

        private const int Residues = 28;
        private static readonly int[][] Pam = BuildPam();
        private static readonly Weights CodonWeights = new(Pam);

        private readonly byte[] _query;
        private readonly int _n0;
        private readonly int _ktup, _hashMask;
        private readonly double _eJoin, _eOpt;       // E_join, E_band_opt
        private readonly int[] _head, _link;
        private readonly int[] _wordScore;           // pamh2: self score of the word times ktup
        private FastaDnaAligner.Diagonal[] _diagonals = [];

        // aa1x (translated frames) and aa1v (codon numbers), shifted by Margin.
        private const int Margin = 4;
        private readonly byte[] _translated, _codons;
        private readonly BandCell[] _band = new BandCell[AlignBandWidth + 7];
        private int[,]? _smallScore, _smallStep;
        private readonly int[] _smallInsert = new int[SmallDna + 8], _smallDelete = new int[SmallDna + 8];
        private const int SmallProtein = 100, SmallDna = 300; // SGW1, SGW2

        private struct BandCell
        {
            public int C1, C2, C3, I1, I2, I3;
        }

        private struct Cell
        {
            public int C, D, I;
        }

        /// <summary>Scores of one comparison of the search stage.</summary>
        public struct Scores
        {
            public int Opt;

            /// <summary>Whether a banded optimization was run (only these scores enter the statistics).</summary>
            public bool Optimized;

            /// <summary>Whether an initial region was found (only these comparisons are counted).</summary>
            public bool Compared;

            public int Diagonal;
        }

        public FastaTfastyAligner(byte[] query, int maxLibraryLength)
        {
            _query = query;
            _n0 = query.Length;
            _ktup = _n0 <= 40 ? 1 : 2;
            int ktupSquare = _ktup == 1 ? 2 : _ktup * _ktup;
            (_eJoin, _eOpt) = (0.5 * ktupSquare * 2.5, 0.1 * ktupSquare * 2.0);
            _translated = new byte[maxLibraryLength + 2 * Margin];
            _codons = new byte[maxLibraryLength + 2 * Margin];

            _head = new int[1 << (Shift * _ktup)];
            _hashMask = (_head.Length >> Shift) - 1;
            _link = new int[_n0];
            _wordScore = new int[_head.Length];
            Array.Fill(_head, -1);
            Array.Fill(_link, -1);

            int Self(int i) => Pam[query[i]][query[i]] * _ktup;
            int hv = 0, self = 0, lkt = _ktup - 1, i0;
            for (i0 = 0; i0 < Math.Min(_n0, lkt); i0++)
            {
                if (ResidueHash[query[i0]] >= NotHashed) { hv = self = 0; lkt = i0 + _ktup; continue; }
                hv = (hv << Shift) + ResidueHash[query[i0]];
                self += Self(i0);
            }

            while (i0 < _n0)
            {
                if (ResidueHash[query[i0]] >= NotHashed)
                {
                    hv = self = 0;
                    lkt = i0 + _ktup - 1;
                    while (i0 < _n0 && (i0 < lkt || ResidueHash[query[i0]] >= NotHashed))
                    {
                        if (ResidueHash[query[i0]] >= NotHashed)
                        {
                            hv = self = 0;
                            lkt = i0 + _ktup;
                        }
                        else
                        {
                            hv = (hv << Shift) + ResidueHash[query[i0]];
                            self += Self(i0);
                        }

                        i0++;
                    }
                }

                if (i0 >= _n0) break;
                hv = ((hv & _hashMask) << Shift) + ResidueHash[query[i0]];
                _link[i0] = _head[hv];
                _head[hv] = i0;
                _wordScore[hv] = self += Self(i0);
                if (ResidueHash[query[i0 - (_ktup - 1)]] < NotHashed) self -= Self(i0 - (_ktup - 1));
                i0++;
            }
        }

        // FASTA's protein matrix, whose row and column of the frame separator are -BIGNUM.
        private static int[][] BuildPam()
        {
            var pam = new int[Residues][];
            for (int i = 0; i < Residues; i++)
            {
                pam[i] = new int[Residues];
                for (int j = 0; j < Residues; j++)
                    pam[i][j] = i == 0 || j == 0 ? Separator : FastaBlosum50[i][j];
            }

            return pam;
        }

        /// <summary>
        /// init_weights(): for every residue and window of four nucleotides (the codon in the low six bits) the best score
        /// of a codon read from them - three nucleotides (Match), two plus one inserted (Short) or three of four (Long) -
        /// a changed nucleotide costing 24 and a frameshift 20, with the residue that gave it.
        /// </summary>
        private sealed class Weights
        {
            public readonly int[][] Long = new int[Residues][], Short = new int[Residues][], Match = new int[Residues][];
            public readonly byte[][] LongResidue = new byte[Residues][], ShortResidue = new byte[Residues][],
                MatchResidue = new byte[Residues][];
            public readonly byte[] CodonResidue;

            public Weights(int[][] pam)
            {
                var code = FastaCodonTable.Select(c => (byte)FastaProteinAlphabet.IndexOf(c)).ToArray();
                CodonResidue = code;
                var best = new int[64];
                var chosen = new int[64];
                for (int aa = 0; aa < Residues; aa++)
                {
                    for (int i = 0; i < 64; i++)
                    {
                        int x = -10000, y = i;
                        for (int j = 0; j < 64; j++)
                        {
                            int z = i ^ j, b = 0;
                            if (z % 4 != 0) b -= FastaTfastySubstitution;
                            if (z / 16 != 0) b -= FastaTfastySubstitution;
                            if (z / 4 % 4 != 0) b -= FastaTfastySubstitution;
                            b += pam[aa][code[j]];
                            if (b > x) (x, y) = (b, j);
                        }

                        best[i] = x;
                        chosen[i] = y;
                    }

                    var longer = Long[aa] = new int[256];
                    var shorter = Short[aa] = new int[256];
                    var match = Match[aa] = new int[256];
                    var longResidue = LongResidue[aa] = new byte[256];
                    var shortResidue = ShortResidue[aa] = new byte[256];
                    var matchResidue = MatchResidue[aa] = new byte[256];
                    for (int i = 0; i < 256; i++)
                    {
                        int x = -100;
                        for (int b = 0; b < 4; b++)
                        {
                            int z = (i / (1 << ((b + 1) * 2))) * (1 << (b * 2)) + i % (1 << (b * 2));
                            if (x < best[z]) (x, longResidue[i]) = (best[z], code[chosen[z]]);
                        }

                        longer[i] = x - FastaTfastyFrameShift;
                        match[i] = best[i % 64];
                        matchResidue[i] = code[chosen[i % 64]];
                        int two = i % 16, y = -100;
                        for (int b = 0; b < 3; b++)
                        {
                            int z = ((two >> (b * 2)) << (b * 2 + 2)) + two % (1 << (b * 2));
                            for (int a = 0; a < 4; a++)
                            {
                                int c = z + (a << (b * 2));
                                if (best[c] > y) (y, shortResidue[i]) = (best[c], code[chosen[c]]);
                            }
                        }

                        shorter[i] = y - FastaTfastyFrameShift;
                    }

                    byte unknown = (byte)FastaProteinAlphabet.IndexOf('X');
                    match[UnknownCodon] = pam[aa][23]; // FASTA's index 23 (Z), where it means X
                    longer[UnknownCodon] = shorter[UnknownCodon] = match[UnknownCodon] - FastaTfastyFrameShift;
                    longResidue[UnknownCodon] = shortResidue[UnknownCodon] = matchResidue[UnknownCodon] = unknown;
                }
            }
        }

        // ---- translation (faatran.c) and codon numbers -------------------------------------------------------------

        // pre_com() / pre_com_r(): codon p of the strand (the window of the nucleotide before it and its three).
        private void NumberCodons(ReadOnlySpan<byte> dna, bool reverse)
        {
            int n = dna.Length;
            if (n < 3) return;
            int window = reverse
                ? ((3 - CodonBase[dna[n - 1]]) << 2) + 3 - CodonBase[dna[n - 2]]
                : (CodonBase[dna[0]] << 2) + CodonBase[dna[1]];
            const byte unknown = 16;
            for (int i = 2, r = n - 3; i < n; i++, r--)
            {
                bool n3;
                if (reverse)
                {
                    window = ((window << 2) + 3 - CodonBase[dna[r]]) & 255;
                    n3 = dna[r] == unknown || dna[r + 1] == unknown || dna[r + 2] == unknown;
                }
                else
                {
                    window = ((window << 2) + CodonBase[dna[i]]) & 255;
                    n3 = dna[i] == unknown || dna[i - 1] == unknown || dna[i - 2] == unknown;
                }

                if (n3)
                {
                    _codons[Margin + i - 2] = UnknownCodon;
                }
                else
                {
                    if (window == UnknownCodon) window = 42; // AGGG: the same codon
                    _codons[Margin + i - 2] = (byte)window;
                }
            }
        }

        // saatran() of the three frames, each followed by the separator; returns the length without the last one.
        private int Translate(ReadOnlySpan<byte> dna, bool reverse)
        {
            int length = dna.Length, at = 0;
            byte unknown = (byte)FastaProteinAlphabet.IndexOf('X');
            for (int frame = 0; frame < 3; frame++)
            {
                int codons = (length - frame) / 3;
                if (codons <= 3) codons = 0;
                for (int c = 0; c < codons; c++)
                {
                    int index = 0;
                    bool bad = false;
                    for (int k = 0; k < 3; k++)
                    {
                        int position = frame + 3 * c + k;
                        int b = TranslationBase[dna[reverse ? length - 1 - position : position]];
                        if (b >= 4) bad = true;
                        else index = index * 4 + (reverse ? 3 - b : b);
                    }

                    _translated[Margin + at + c] = bad ? unknown : CodonWeights.CodonResidue[index];
                }

                _translated[Margin + at + codons] = 0;
                at += codons + 1;
            }

            return at - 1;
        }

        // ---- word heuristic (do_fastz) -----------------------------------------------------------------------------

        // ELK_to_s()
        private static int ScoreOfExpect(double e, int n0, int n1)
        {
            const double lambda = 0.20920753479003906, k = 0.10715408976257682, h = 0.33509303471399299;
            double f = Math.Log(k * n0 * (double)n1) / h;
            double m = Math.Max(n0 - f, 1.0), n = Math.Max(n1 - f, 1.0);
            return (int)(Math.Log(k * m * n / e) / lambda);
        }

        /// <summary>The search stage (<c>do_work</c>) of one frame / strand of a library sequence.</summary>
        public Scores Score(ReadOnlySpan<byte> dna, bool reverse)
        {
            if (dna.Length < _ktup) return default;
            NumberCodons(dna, reverse);
            return Compare(Translate(dna, reverse), statisticalCuts: true, BandWidth);
        }

        private Scores Compare(int n1, bool statisticalCuts, int bandWidth)
        {
            var result = new Scores();
            if (n1 < _ktup) return result;
            ReadOnlySpan<byte> subject = _translated.AsSpan(Margin, Math.Max(n1, 0));
            int joinCut = statisticalCuts ? ScoreOfExpect(_eJoin, _n0, n1) : 0;
            int optCut = statisticalCuts ? ScoreOfExpect(_eOpt, _n0, n1) : 0;

            int nd = _n0 + n1;
            if (_diagonals.Length < nd + 1) _diagonals = new FastaDnaAligner.Diagonal[nd + 1];
            var diagonals = _diagonals;
            for (int i = 0; i < nd; i++) diagonals[i] = new FastaDnaAligner.Diagonal { Stop = -1, Saved = -1 };

            Span<FastaDnaAligner.Run> runs = stackalloc FastaDnaAligner.Run[BestDiagonals];
            runs.Clear();
            int low = 0, lowScore = 0;

            static bool Unhashed(ReadOnlySpan<byte> s, int i) => i < s.Length && ResidueHash[s[i]] >= NotHashed;

            int hash = 0, lkt = _ktup - 1, position;
            for (position = 0; position < n1 && (position < lkt || Unhashed(subject, position)); position++)
            {
                if (Unhashed(subject, position))
                {
                    hash = 0;
                    lkt = position + _ktup;
                    continue;
                }

                hash = ((hash & _hashMask) << Shift) + ResidueHash[subject[position]];
            }

            int noff = _n0 - 1;
            int shift = noff + lkt - position; // diagonal of a hit = position + shift - query position
            position--;
            while (++position < n1) // the body skips unhashed residues, as FASTA's loop does
            {
                if (Unhashed(subject, position))
                {
                    position = NextHashed(subject, position);
                    if (position >= n1) break;
                    hash = 0;
                }

                int diagonal = position + shift;

                hash = ((hash & _hashMask) << Shift) + ResidueHash[subject[position]];
                for (int t = _head[hash]; t >= 0; t = _link[t])
                {
                    ref var run = ref diagonals[diagonal - t];
                    int score = run.Stop;
                    if (score >= 0)
                    {
                        score += _ktup;
                        if ((score -= position) <= 0)
                        {
                            int old = run.Score, word = _wordScore[hash];
                            if ((score += word) < 0 && lowScore < old)
                                lowScore = FastaDnaAligner.SaveBest(ref run, diagonal - t, runs, ref low);
                            if ((score += old) >= word)
                            {
                                run.Score = score;
                                run.Stop = position;
                            }
                            else
                            {
                                run.Score = word;
                                run.Stop = position;
                                run.Start = position - (_ktup - 1);
                            }
                        }
                        else
                        {
                            run.Score += Pam[_query[t]][_query[t]] * _ktup;
                            run.Stop = position;
                        }
                    }
                    else
                    {
                        run.Score = _wordScore[hash];
                        run.Stop = position;
                        run.Start = position - (_ktup - 1);
                    }
                }
            }

            for (int d = 0; d < nd; d++)
            {
                if (diagonals[d].Score > lowScore) FastaDnaAligner.SaveBest(ref diagonals[d], d, runs, ref low);
            }

            Span<int> kept = stackalloc int[BestDiagonals];
            int saved = 0;
            for (int i = 0; i < BestDiagonals; i++)
            {
                if (runs[i].Score <= 0) continue;
                runs[i].Score = RescoreRun(subject, ref runs[i], noff);
                kept[saved++] = i;
            }

            if (saved <= 0) return result;
            result.Compared = true;

            // The starts in the concatenated frames become positions within their frame.
            int second = (n1 - 2) / 3, third = second + 1 + (n1 - second - 1) / 2;
            for (int i = 0; i < saved; i++)
            {
                ref var run = ref runs[kept[i]];
                foreach (int offset in (ReadOnlySpan<int>)[third, second])
                {
                    if (run.Start < offset) continue;
                    run.Start -= offset;
                    run.Stop -= offset;
                    run.Diagonal -= offset;
                }
            }

            int joined = Join(runs, kept[..saved], joinCut, noff);
            int best = kept[0];
            for (int i = 1; i < saved; i++)
            {
                if (runs[kept[i]].Score > runs[best].Score) best = kept[i];
            }

            result.Opt = Math.Max(joined, runs[best].Score);
            result.Diagonal = runs[best].Diagonal - noff;
            if (result.Opt > optCut)
            {
                result.Optimized = true;
                result.Opt = BandScore(result.Diagonal - bandWidth / 2, bandWidth, n1 - 2);
            }

            return result;
        }

        // The next hashed residue after position; FASTA steps over one residue before it tests.
        private static int NextHashed(ReadOnlySpan<byte> subject, int position)
        {
            position++;
            while (position < subject.Length && ResidueHash[subject[position]] >= NotHashed) position++;
            return position;
        }

        // spam(): the best matrix-scored segment of a word run.
        private int RescoreRun(ReadOnlySpan<byte> subject, ref FastaDnaAligner.Run run, int noff)
        {
            int position = run.Start, shift = noff - run.Diagonal;
            int total = 0, currentStart = position, currentStop = 0, currentScore = 0;
            int maxStart = 0, maxStop = 0, maxScore = 0;
            for (; position <= run.Stop; position++)
            {
                total += Pam[_query[position + shift]][subject[position]];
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
                }
            }

            if (currentScore > maxScore) (maxStart, maxStop, maxScore) = (currentStart, currentStop, currentScore);
            run.Start = maxStart;
            run.Stop = maxStop;
            return maxScore;
        }

        // sconn(): initn, the best chain of compatible initial regions (XFACT 10: they may overlap a little).
        private static int Join(ReadOnlySpan<FastaDnaAligner.Run> runs, Span<int> order, int joinCut, int noff)
        {
            const int joinPenalty = -(FastaTfastyGapOpen + 2 * FastaTfastyGapExtend), overlap = 10;
            FastaDnaAligner.SortByLibraryStart(runs, order);

            Span<int> score = stackalloc int[BestDiagonals];
            Span<int> region = stackalloc int[BestDiagonals];
            Span<int> list = stackalloc int[BestDiagonals];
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

        // ---- banded optimization (lx_band) -------------------------------------------------------------------------

        // One lane of the three reading offsets: best score of the cell and the gap continued along the protein.
        private static void Cell3(ref int c, ref int insert, int previous, ref int delete, int score, ref int best,
            bool reset)
        {
            const int open = FastaTfastyGapOpen + FastaTfastyGapExtend;
            if (delete > score) score = delete;
            delete -= FastaTfastyGapExtend;
            if (previous > 0)
            {
                if (score < previous)
                {
                    c = previous;
                    insert = previous - FastaTfastyGapExtend;
                    return;
                }

                c = score;
                score -= open;
                if (score > 0)
                {
                    if (score > best) best = score;
                    if (delete < score) delete = score;
                    insert = Math.Max(previous - FastaTfastyGapExtend, score);
                }
                else if (reset)
                {
                    insert = previous - FastaTfastyGapExtend; // only the first lane does this in FASTA
                }
            }
            else if (score <= 0)
            {
                insert = c = 0;
            }
            else
            {
                c = score;
                score -= open;
                if (score > 0)
                {
                    if (score > best) best = score;
                    if (delete < score) delete = score;
                    insert = score;
                }
                else
                {
                    insert = 0;
                }
            }
        }

        private int BandScore(int startDiagonal, int width, int length)
        {
            var band = _band;
            Array.Clear(band);
            int x1 = startDiagonal, best = 0;
            int limit = (length + 2) / 3;
            int first = Math.Max(0, -width - startDiagonal);
            x1 += first;
            for (int i = first; i < _n0; i++, x1++)
            {
                int bd = Math.Min(x1 + width, limit);
                int bd1 = Math.Max(0, x1);
                int del = 1 - x1;
                bd += del;
                bd1 += del;
                if (bd1 >= bd) continue;

                int residue = _query[i];
                int[] longer = CodonWeights.Long[residue], shorter = CodonWeights.Short[residue],
                    match = CodonWeights.Match[residue];
                int e1 = band[bd1 - 1].C3, e2 = band[bd1].C1, e3;
                int cd1 = 0, cd2 = 0, cd3 = 0;
                int p = Margin + (bd1 - del) * 3;
                for (int a = bd1; a < bd; a++)
                {
                    ref var ap = ref band[a];
                    ref var aq = ref band[a + 1];
                    int w = _codons[p++];
                    e3 = ap.C2;
                    int sc = Math.Max(Math.Max(e1 + longer[w], e3 + shorter[w]), e2 + match[w]);
                    Cell3(ref ap.C1, ref ap.I1, aq.I1, ref cd1, sc, ref best, reset: true);
                    w = _codons[p++];
                    e1 = ap.C3;
                    sc = Math.Max(Math.Max(e2 + longer[w], e1 + shorter[w]), e3 + match[w]);
                    Cell3(ref ap.C2, ref ap.I2, aq.I2, ref cd2, sc, ref best, reset: false);
                    w = _codons[p++];
                    e2 = aq.C1;
                    sc = Math.Max(Math.Max(e3 + longer[w], e2 + shorter[w]), e1 + match[w]);
                    Cell3(ref ap.C3, ref ap.I3, aq.I3, ref cd3, sc, ref best, reset: false);
                }
            }

            return best + FastaTfastyGapOpen + FastaTfastyGapExtend;
        }

        // ---- alignments (fz_walign, fz_malign) ---------------------------------------------------------------------

        /// <summary>
        /// The alignments of one library sequence on one strand (<c>do_walign</c>): the best one, and left and right of it
        /// every further one whose score exceeds <paramref name="threshold"/>, in FASTA's order.
        /// </summary>
        public List<FastaTfastyAlignment> Align(ReadOnlySpan<byte> dna, bool reverse, int threshold)
        {
            var alignments = Align(dna, reverse, threshold, true)!;
            NumberCodons(dna, reverse); // pre_cons() of the whole sequence for the output
            return alignments;
        }

        private List<FastaTfastyAlignment>? Align(ReadOnlySpan<byte> dna, bool reverse, int threshold, bool first)
        {
            var alignment = AlignBest(dna, reverse, first ? 1 : threshold);
            if (alignment.Opt <= threshold) return first ? [alignment] : null;

            var chain = new List<FastaTfastyAlignment> { alignment };
            int n = dna.Length, minimum = Math.Min(_n0, MinLocalLength) * 3;
            List<FastaTfastyAlignment>? left = null, right = null;

            // In nucleotides of the strand read: [0, leftEnd) before the alignment, [rightStart, n) after it.
            int leftEnd = reverse ? n - alignment.NucleotideEnd : alignment.NucleotideStart - 1;
            if (leftEnd >= minimum)
            {
                left = Align(dna[..leftEnd], reverse, threshold, false);
                if (left != null && reverse)
                {
                    foreach (var a in left) Move(a, n - leftEnd);
                }
            }

            int rightStart = reverse ? n - alignment.NucleotideStart : alignment.NucleotideEnd + 1;
            if (n - rightStart >= minimum)
            {
                right = Align(dna[rightStart..], reverse, threshold, false);
                if (right != null && !reverse)
                {
                    foreach (var a in right) Move(a, rightStart);
                }
            }

            return MergeFastaChains(MergeFastaChains(chain, left, a => a.Opt), right, a => a.Opt);
        }

        private static void Move(FastaTfastyAlignment a, int offset)
        {
            a.NucleotideStart += offset;
            a.NucleotideEnd += offset;
        }

        // fz_walign(): the comparison again with a band of 32 and no statistical cuts, then the alignment of the region
        // around its best diagonal.
        private FastaTfastyAlignment AlignBest(ReadOnlySpan<byte> dna, bool reverse, int threshold)
        {
            int n1 = dna.Length;
            int translated = Translate(dna, reverse);
            NumberCodons(dna, reverse);
            var scores = Compare(translated, statisticalCuts: false, AlignBandWidth);
            var alignment = new FastaTfastyAlignment { Opt = scores.Opt };
            if (scores.Opt <= threshold) return alignment;

            int window = Math.Min(_n0, AlignBandWidth), min, max;
            if (!reverse)
            {
                min = Math.Max(0, (scores.Diagonal - window) * 3);
                max = Math.Min((scores.Diagonal + window + _n0) * 3, n1);
            }
            else
            {
                max = n1 - Math.Max(0, (scores.Diagonal - window) * 3);
                min = n1 - Math.Min((scores.Diagonal + window + _n0) * 3, n1);
            }

            var region = dna[min..Math.Max(min, max)];
            NumberCodons(region, reverse);
            AlignRegion(region.Length - 2, alignment);
            Move(alignment, reverse ? n1 - max : min);
            return alignment;
        }

        // ---- local alignment with frameshifts (pro_dna) ------------------------------------------------------------

        // Codon number p of the current series; FASTA also reads a few positions before and after it.
        private int Codon(int p) => _codons[Margin + p];

        private void AlignRegion(int codonCount, FastaTfastyAlignment alignment)
        {
            if (codonCount < 1) return;
            var (x, y, ex, ey) = LocalEnds(codonCount);
            alignment.QueryStart = x;
            alignment.NucleotideStart = y;
            alignment.QueryEnd = ex;
            alignment.NucleotideEnd = ey;
            var rows = new Rows
            {
                Up = new Cell[codonCount + 16],
                Down = new Cell[codonCount + 16],
                Spare = new Cell[codonCount + 16],
            };
            alignment.Operations = Global(x, y, ex, ey, rows, false, false);
        }

        private (int X, int Y, int Ex, int Ey) LocalEnds(int codonCount)
        {
            const int open = FastaTfastyGapOpen, extend = FastaTfastyGapExtend;
            int ld = codonCount + 2;
            var rowA = new Cell[ld + 8];
            var rowB = new Cell[ld + 8];
            var current = rowA;
            var last = rowB;
            var state = new (int I, int J)[ld + 1];
            var lastState = new (int I, int J)[ld + 1];
            var insertState = new (int I, int J)[ld + 1];
            var deleteLength = new int[ld + 8];
            int best = 0, x = 0, y = 0, ex = 0, ey = 0, e1 = 0, e2 = 0, e3 = 0;

            for (int i = 0; i < _n0; i++)
            {
                int residue = _query[i];
                int[] longer = CodonWeights.Long[residue], shorter = CodonWeights.Short[residue],
                    match = CodonWeights.Match[residue];
                e2 = 0;
                e1 = last[1].C; // the rows are used from index 1 (cur = up + 1)
                for (int j = 0; j < 2; j++) state[j] = (i + 1, j + 1);
                for (int j = 2; j < ld; j++)
                {
                    int w = Codon(j - 2);
                    int step = -1, sc;
                    if (j >= 3)
                    {
                        sc = 0;
                        e3 = e2;
                        e2 = e1;
                        e1 = last[j - 1].C;
                        int e;
                        if ((e = e2 + match[w]) > sc) { sc = e; step = 3; }
                        if ((e = e1 + shorter[w]) > sc) { sc = e; step = 2; }
                        if ((e = e3 + longer[w]) > sc) { sc = e; step = 4; }
                    }
                    else
                    {
                        sc = e2 = 0;
                        if (match[w] > 0) { sc = match[w]; step = 3; }
                    }

                    int ci = last[j + 1].I, cd = current[j + 1].D;
                    if (sc < ci) { sc = ci; step = 0; }
                    if (sc < cd) { sc = cd; step = 5; }
                    current[j + 1].C = sc;
                    int opened = sc - open;
                    if (opened > cd)
                    {
                        current[j + 4].D = opened - extend;
                        deleteLength[j + 3] = 3;
                    }
                    else
                    {
                        current[j + 4].D = cd - extend;
                        deleteLength[j + 3] = deleteLength[j] + 3;
                    }

                    switch (step)
                    {
                        case 5:
                            state[j] = state[j - deleteLength[j]];
                            break;
                        case 0:
                            state[j] = insertState[j];
                            break;
                        case -1:
                            state[j] = (i + 1, j + 1);
                            break;
                        default:
                            if (i != 0) state[j] = j - step >= 0 ? lastState[j - step] : (i, 0);
                            else state[j] = (0, Math.Max(0, j - step + 1));
                            break;
                    }

                    if (opened > ci)
                    {
                        current[j + 1].I = opened - extend;
                        insertState[j] = state[j];
                    }
                    else
                    {
                        current[j + 1].I = ci - extend;
                    }

                    if (sc > best)
                    {
                        (x, y) = state[j];
                        best = sc;
                        ex = i;
                        ey = j;
                    }
                }

                (last, current) = (current, last);
                (state, lastState) = (lastState, state);
            }

            return (x, y, ex, ey);
        }

        // Score rows of the linear-space global alignment (indices offset by 3).
        private sealed class Rows
        {
            public Cell[] Up = [], Down = [], Spare = [];
        }

        private const int RowOffset = 3;

        private void GlobalUp(Rows rows, int x, int y, int ex, int ey, bool gapped)
        {
            const int open = FastaTfastyGapOpen, extend = FastaTfastyGapExtend, o = RowOffset;
            var current = rows.Up;
            var last = rows.Spare;
            int sc = -open;
            for (int j = 0; j <= ey - y + 1; j++)
            {
                if (j % 3 == 0)
                {
                    last[o + j].C = sc;
                    sc -= extend;
                    last[o + j].I = sc - open;
                }
                else
                {
                    last[o + j].I = last[o + j].C = -10000;
                }
            }

            last[o].C = 0;
            for (int j = 0; j < 3; j++) current[o + j].D = last[o + j].D = -10000;
            if (gapped) last[o].I = -extend;
            for (int i = 1; i <= ex - x + 1; i++)
            {
                int residue = _query[i + x - 1];
                int[] longer = CodonWeights.Long[residue], shorter = CodonWeights.Short[residue],
                    match = CodonWeights.Match[residue];
                int e1 = -10000, e2 = last[o].C, e3;
                for (int j = 0; j <= ey - y + 1; j++)
                {
                    int t = j + y;
                    sc = -10000;
                    if (j < 4)
                    {
                        if (j == 3) sc = e2 + match[Codon(t - 3)];
                        else if (j == 2) sc = e2 + shorter[Codon(t - 3)];
                    }
                    else
                    {
                        int w = Codon(t - 3);
                        e3 = e2;
                        e2 = e1;
                        e1 = last[o + j - 2].C;
                        sc = Math.Max(e2 + match[w], Math.Max(e1 + shorter[w], e3 + longer[w]));
                    }

                    int ci = last[o + j].I, cd = current[o + j].D;
                    sc = Math.Max(sc, Math.Max(ci, cd));
                    current[o + j].C = sc;
                    current[o + j + 3].D = Math.Max(cd, sc - open) - extend;
                    current[o + j].I = Math.Max(ci, sc - open) - extend;
                }

                (last, current) = (current, last);
            }

            for (int i = 0; i <= ey - y + 1; i++) last[o + i].I = current[o + i].I;
            if (!ReferenceEquals(rows.Up, last)) (rows.Up, rows.Spare) = (rows.Spare, rows.Up);
        }

        private void GlobalDown(Rows rows, int x, int y, int ex, int ey, bool gapped)
        {
            const int open = FastaTfastyGapOpen, extend = FastaTfastyGapExtend, o = RowOffset;
            var current = rows.Down;
            var last = rows.Spare;
            int sc = -open, width = ey - y + 1;
            for (int j = width; j >= 0; j--)
            {
                if ((width - j) % 3 != 0)
                {
                    last[o + j].C = sc;
                    sc -= extend;
                    last[o + j].I = sc - open;
                }
                else
                {
                    last[o + j].I = last[o + j].C = -10000;
                }

                current[o + j].I = -10000;
            }

            last[o + width].C = 0;
            if (gapped) last[o + width].I = -extend;
            for (int j = 0; j < 3; j++) current[o + width - j].D = last[o + width - j].D = -10000;
            for (int i = ex - x; i >= 0; i--)
            {
                int residue = _query[i + x];
                int[] longer = CodonWeights.Long[residue], shorter = CodonWeights.Short[residue],
                    match = CodonWeights.Match[residue];
                int e2 = last[o + width].C, e1 = -10000, e3;
                int w3 = Codon(ey), w2 = Codon(ey - 1);
                for (int j = width; j >= 0; j--)
                {
                    int t = j + y;
                    int w1 = Codon(t - 1);
                    sc = -10000;
                    if (t + 3 > ey)
                    {
                        if (t + 2 == ey) sc = e2 + match[w2];
                        else if (t + 1 == ey) sc = e2 + shorter[w1];
                    }
                    else
                    {
                        e3 = e2;
                        e2 = e1;
                        e1 = last[o + j + 2].C;
                        sc = Math.Max(e2 + match[w2], Math.Max(e1 + shorter[w1], e3 + longer[w3]));
                    }

                    int cd = current[o + j].D, ci = last[o + j].I;
                    if (sc < cd)
                    {
                        sc = cd;
                        current[o + j - 3].D = cd - extend;
                    }
                    else
                    {
                        current[o + j - 3].D = Math.Max(cd, sc - open) - extend;
                    }

                    if (sc < ci)
                    {
                        sc = ci;
                        current[o + j].I = ci - extend;
                    }
                    else
                    {
                        current[o + j].I = Math.Max(sc - open, ci) - extend;
                    }

                    current[o + j].C = sc;
                    w3 = w2;
                    w2 = w1;
                }

                (last, current) = (current, last);
            }

            for (int i = 0; i <= width; i++) last[o + i].I = current[o + i].I;
            if (!ReferenceEquals(rows.Down, last)) (rows.Down, rows.Spare) = (rows.Spare, rows.Down);
        }

        private static List<int> Combine(List<int> first, List<int> second, bool merged)
        {
            if (first.Count == 0) return second;
            if (merged)
            {
                int at = second.FindIndex(op => op is 3 or 4);
                if (at >= 0) second[at]--;
            }

            first.AddRange(second);
            return first;
        }

        // global(): the operations of the alignment of query [x, ex] with the codons from y to ey, by divide and conquer.
        private List<int> Global(int x, int y, int ex, int ey, Rows rows, bool gappedStart, bool gappedEnd)
        {
            var operations = new List<int>();
            if (ex <= x)
            {
                for (int m = y + 3; m <= ey; m += 3) operations.Add(5);
                if (ex == x)
                {
                    if ((ey - y) % 3 != 0) operations.Add((ey - y) % 3 + 1);
                    else if (operations.Count > 0) operations[^1] = 4;
                }

                return operations;
            }

            if (ey <= y)
            {
                for (int m = x; m <= ex; m++) operations.Add(0);
                return operations;
            }

            if (ex - x < SmallProtein && ey - y < SmallDna) return SmallGlobal(x, y, ex, ey, gappedStart, gappedEnd);

            int middle = (x + ex) / 2;
            GlobalUp(rows, x, y, middle, ey, gappedStart);
            GlobalDown(rows, middle + 1, y, ex, ey, gappedEnd);

            // find_best(): where the best path crosses from the middle row to the next, matched or in a gap.
            int best = -1000, column = 0;
            bool matched = true;
            for (int i = 1; i < ey - y + 1; i++)
            {
                int through = rows.Up[RowOffset + i].C + rows.Down[RowOffset + i].C;
                int gap = rows.Up[RowOffset + i].I + rows.Down[RowOffset + i].I + FastaTfastyGapOpen;
                if (best < through) (best, column, matched) = (through, i, true);
                if (best < gap) (best, column, matched) = (gap, i, false);
            }

            int m1 = column - 1 + y, m2 = column + y;
            if (matched)
            {
                var head = Global(x, y, middle, m1, rows, gappedStart, false);
                var tail = Global(middle + 1, m2, ex, ey, rows, false, gappedEnd);
                return Combine(head, tail, m1 == m2);
            }
            else
            {
                var head = Global(x, y, middle - 1, m1, rows, gappedStart, true);
                var tail = Global(middle + 2, m2, ex, ey, rows, true, gappedEnd);
                List<int> gap = [0, 0];
                gap.AddRange(tail);
                return Combine(head, gap, false);
            }
        }

        private List<int> SmallGlobal(int x, int y, int ex, int ey, bool gappedStart, bool gappedEnd)
        {
            const int open = FastaTfastyGapOpen, extend = FastaTfastyGapExtend;
            var score = _smallScore ??= new int[SmallProtein + 1, SmallDna + 1];
            var steps = _smallStep ??= new int[SmallProtein + 1, SmallDna + 1];
            int[] insert = _smallInsert, delete = _smallDelete;
            int width = ey - y + 1;
            int sc = -open - extend;
            score[0, 0] = 0;
            insert[0] = gappedStart ? -extend : sc;
            for (int j = 1; j <= width; j++)
            {
                if (j % 3 == 0)
                {
                    score[0, j] = sc;
                    sc -= extend;
                    insert[j] = sc - open;
                }
                else
                {
                    insert[j] = score[0, j] = -10000;
                }

                steps[0, j] = 5;
            }

            delete[0] = delete[1] = delete[2] = -10000;
            int ci = 0;
            for (int i = 1; i <= ex - x + 1; i++)
            {
                int residue = _query[i + x - 1];
                int[] longer = CodonWeights.Long[residue], shorter = CodonWeights.Short[residue],
                    match = CodonWeights.Match[residue];
                for (int j = 0; j <= width; j++)
                {
                    ci = insert[j];
                    int cd = delete[j];
                    int step;
                    if (j >= 4)
                    {
                        int w = Codon(j + y - 3);
                        sc = score[i - 1, j - 3] + match[w];
                        int e2 = score[i - 1, j - 2] + shorter[w], e4 = score[i - 1, j - 4] + longer[w];
                        step = 3;
                        if (e2 > sc) { sc = e2; step = 2; }
                        if (e4 >= sc) { sc = e4; step = 4; }
                    }
                    else if (j == 3)
                    {
                        sc = score[i - 1, 0] + match[Codon(j + y - 3)];
                        step = 3;
                    }
                    else if (j == 2)
                    {
                        sc = score[i - 1, 0] + shorter[Codon(j + y - 3)];
                        step = 2;
                    }
                    else
                    {
                        sc = -10000;
                        step = 0;
                    }

                    if (sc < ci) { sc = ci; step = 0; }
                    if (sc <= cd) { sc = cd; step = 5; }
                    score[i, j] = sc;
                    sc -= open;
                    if (sc <= cd)
                    {
                        step += 10;
                        delete[j + 3] = cd - extend;
                    }
                    else
                    {
                        delete[j + 3] = sc - extend;
                    }

                    if (sc < ci)
                    {
                        step += 20;
                        insert[j] = ci - extend;
                    }
                    else
                    {
                        insert[j] = sc - extend;
                    }

                    steps[i, j] = step;
                }
            }

            if (gappedEnd && score[ex - x + 1, width] < ci + open) steps[ex - x + 1, width] = 0;

            var operations = new List<int>();
            int state = 1;
            int row = ex + 1, column = ey + 1;
            while (row > x || column > y)
            {
                int step = steps[row - x, Math.Max(0, column - y)];
                int k = step % 10;
                if (state == 5 && step / 10 % 2 == 1) k = 5;
                if (state == 0 && step / 20 == 1) k = 0;
                if (k == 5)
                {
                    column -= 3; // stays in the row
                    state = 5;
                }
                else
                {
                    column -= k;
                    row--;
                    state = k == 0 ? 0 : 1;
                }

                operations.Add(k);
            }

            operations.Reverse();
            return operations;
        }

        // ---- columns of the output (calc_cons_u, TFAST) ------------------------------------------------------------

        /// <summary>
        /// The <c>-m 8</c> counts of an alignment returned by the last <see cref="Align"/> (whose codon numbers are still
        /// in place), with the query residues it ends at and the start of its last codon.
        /// </summary>
        public (int Length, int Identical, int Mismatched, int Gaps, int QueryEnd, int LastCodon) Columns(FastaTfastyAlignment a)
        {
            int nucleotide = a.NucleotideStart - 3, residue = a.QueryStart;
            int columns = 0, identical = 0, mismatched = 0, gaps = 0, shifts = 0;
            foreach (int op in a.Operations)
            {
                if (op == 0)
                {
                    residue++;
                    columns++;
                    gaps++;
                    continue;
                }

                if (op == 5)
                {
                    nucleotide += 3;
                    columns++;
                    gaps++;
                    continue;
                }

                nucleotide += op;
                if (op != 3)
                {
                    shifts++;
                    columns++; // the frameshift has its own column
                }

                byte query = _query[residue++];
                int w = Codon(nucleotide);
                byte translated = op switch
                {
                    2 => CodonWeights.ShortResidue[query][w],
                    4 => CodonWeights.LongResidue[query][w],
                    _ => CodonWeights.MatchResidue[query][w],
                };
                if (IsFastaIdentity(translated, query)) identical++;
                else mismatched++;
                columns++;
            }

            return (columns - gaps, identical, mismatched, gaps + shifts, residue, nucleotide);
        }
    }
}
