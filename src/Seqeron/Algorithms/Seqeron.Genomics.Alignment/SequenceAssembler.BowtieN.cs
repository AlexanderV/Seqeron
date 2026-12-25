namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-SCAFFOLD-001 R31a (F2740): Bowtie 1.3.1's default -n alignment mode (unpaired, one alignment per read, no --best), which `abyss-pe aligner=bowtie`
// runs through abyss-bowtie (`abyss-tofastq -i READS | bowtie -S TARGET -`). Ported from the sources read as text: ebwt_search.cpp
// (seededQualSearchWorkerFull), search_seeded_phase1-4.c, ebwt_search_backtrack.h (GreedyDFSRangeSource), ebwt_search_util.h (PartialAlignmentManager),
// pat.cpp (genRandSeed), qual.cpp (Maq rounding), hit.h (NGoodHitSinkPerThread). The joined-reference index and the random generator are the Bowtie 2 ones
// (same layout: unambiguous stretches joined, end of text after every base). Verified against the real binary by tools/review/oracles/B10/abyss_bowtie_db_real_oracle.py.

/// <summary>The <c>bowtie</c> options of the <c>-n</c> mode; the defaults are those of the program, which <c>abyss-bowtie</c> does not change.</summary>
/// <param name="SeedMismatches"><c>-n</c> (0-3): mismatches allowed in the seed.</param>
/// <param name="SeedLength"><c>-l</c> (at least 5): the seed is the first bases of the read.</param>
/// <param name="MaxQualitySum"><c>-e</c>: the largest sum of the qualities of the mismatched bases over the whole read.</param>
/// <param name="MaqRound">Round each quality to the nearest 10, at most 30 (false = <c>--nomaqround</c>).</param>
/// <param name="MaxBacktracks"><c>--maxbts</c>: backtracks of the two-mismatch-in-seed search (125 without <c>--best</c>).</param>
/// <param name="Seed"><c>--seed</c> of the choice among equally good hits.</param>
public sealed record BowtieSeedOptions(int SeedMismatches = 2, int SeedLength = 28, int MaxQualitySum = 70, bool MaqRound = true, int MaxBacktracks = 125, uint Seed = 0);

public static partial class SequenceAssembler
{
    /// <summary>
    /// <c>bowtie -S TARGET -</c> (Bowtie 1.3.1, <c>-n</c> mode) of unpaired FASTQ reads against several sequences, as SAM lines (<c>@SQ</c> header lines, then
    /// <c>QNAME FLAG RNAME POS MAPQ CIGAR * 0 0 SEQ QUAL</c> without optional fields): the first alignment its backtracking search finds, ties chosen as it chooses them.
    /// </summary>
    /// <param name="reads">The header line of each read (name, then optionally a blank and a comment: the whole line seeds the choice among equal hits), bases and Phred+33 quality.</param>
    /// <param name="targetFasta">The sequences to align to.</param>
    /// <param name="options">The <c>bowtie</c> options; null = its defaults.</param>
    public static IReadOnlyList<string> AbyssBowtie(IReadOnlyList<(string Header, string Sequence, string Quality)> reads, string targetFasta, BowtieSeedOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentNullException.ThrowIfNull(targetFasta);
        if (reads.Any(r => string.IsNullOrEmpty(r.Header) || r.Sequence is null || r.Quality?.Length != r.Sequence.Length || r.Quality.Any(c => c < '!')))
            throw new ArgumentException("reads: every read needs a header, bases and one Phred+33 quality per base.", nameof(reads));
        options ??= new BowtieSeedOptions();
        if (options.SeedMismatches is < 0 or > 3) throw new ArgumentOutOfRangeException(nameof(options), "SeedMismatches must be between 0 and 3.");
        if (options.SeedLength < 5) throw new ArgumentOutOfRangeException(nameof(options), "SeedLength must be at least 5.");
        if (options.MaxQualitySum < 1 || options.MaxBacktracks < 0) throw new ArgumentOutOfRangeException(nameof(options), "MaxQualitySum must be positive and MaxBacktracks not negative.");

        var names = IndexAbyssFasta(targetFasta).Select(t => t.Id).ToList();
        var contigs = ReadAbyssFasta(targetFasta).Select(r => r.Sequence.ToUpperInvariant()).ToList();
        var aligner = new BowtieNAligner(contigs, options);
        var lines = names.Select((n, c) => $"@SQ\tSN:{n}\tLN:{contigs[c].Length}").ToList();
        foreach (var (header, sequence, quality) in reads)
        {
            int blank = header.IndexOfAny([' ', '\t']);
            string name = blank < 0 ? header : header[..blank];
            var codes = BowtieCodes(sequence);
            string bases = string.Create(codes.Length, codes, static (s, c) => { for (int i = 0; i < s.Length; i++) s[i] = "ACGTN"[c[i]]; });
            if (aligner.Align(header, codes, quality) is not { } hit)
                lines.Add($"{name}\t4\t*\t0\t0\t*\t*\t0\t0\t{bases}\t{quality}");
            else
                lines.Add($"{name}\t{(hit.Reverse ? 16 : 0)}\t{names[hit.Contig]}\t{hit.Position + 1}\t255\t{codes.Length}M\t*\t0\t0\t{(hit.Reverse ? DnaSequence.GetReverseComplementString(bases) : bases)}\t{(hit.Reverse ? new string(quality.Reverse().ToArray()) : quality)}");
        }

        return lines;
    }

    /// <summary><c>abyss-bowtie</c>: the reads of <c>abyss-tofastq -i</c> piped to <c>bowtie -S</c>, which reads standard input as FASTQ.</summary>
    private static IReadOnlyList<string> AbyssBowtieWrapper(IReadOnlyList<AbyssFastqRead> reads, string targetFasta)
    {
        if (reads.Any(r => r.Quality == null)) throw new InvalidOperationException("Error: reads file does not look like a FASTQ file (abyss-bowtie needs reads with qualities).");
        return AbyssBowtie(reads.Select(r => (string.IsNullOrEmpty(r.Comment) ? r.Name : r.Name + " " + r.Comment, r.Sequence, r.Quality!)).ToList(), targetFasta);
    }

    /// <summary>Bowtie's <c>asc2dna</c>: the letters of the read, A0 C1 G2 T3 and 4 for every other letter.</summary>
    private static byte[] BowtieCodes(string sequence) =>
        sequence.Select(c => SequenceCase.ToUpperAscii(c) switch { 'A' => (byte)0, 'C' => (byte)1, 'G' => (byte)2, 'T' => (byte)3, _ => (byte)4 }).ToArray();

    /// <summary>One Ebwt index: the backward-search ranges and the text offsets of the rows of a joined reference.</summary>
    private sealed class BowtieNIndex
    {
        private const int Block = 32;
        private readonly byte[] _bwt; // 4 = the '$' of the whole-text suffix
        private readonly int[][] _occ;
        private readonly int[] _first = new int[4];

        public BowtieNIndex(string text, int[] suffixArray)
        {
            int n = text.Length;
            _bwt = new byte[n + 1];
            Offsets = [.. suffixArray, n]; // the empty suffix orders after every base
            for (int row = 0; row <= n; row++)
                _bwt[row] = Offsets[row] == 0 ? (byte)4 : (byte)"ACGT".IndexOf(text[Offsets[row] - 1]);
            _occ = new int[(n + 1) / Block + 1][];
            var count = new int[5];
            for (int row = 0; row <= n + 1; row++)
            {
                if (row % Block == 0) _occ[row / Block] = [count[0], count[1], count[2], count[3]];
                if (row <= n) count[_bwt[row]]++;
            }

            for (int c = 1; c < 4; c++) _first[c] = _first[c - 1] + count[c - 1];
        }

        public int[] Offsets { get; }

        public int Rows => Offsets.Length;

        /// <summary>The range of the rows <paramref name="lo"/>..<paramref name="hi"/> extended to the left by the base <paramref name="c"/>.</summary>
        public (int Lo, int Hi) Extend(int lo, int hi, int c) => (_first[c] + Rank(lo, c), _first[c] + Rank(hi, c));

        private int Rank(int row, int c)
        {
            int count = _occ[row / Block][c];
            for (int i = row / Block * Block; i < row; i++)
                if (_bwt[i] == c) count++;
            return count;
        }
    }

    private readonly record struct BowtiePartial(int Pos0, int Char0, int Pos1, int Char1, int Pos2, int Char2);

    /// <summary><c>seededQualSearchWorkerFull</c> with a sink that takes the first reported alignment.</summary>
    private sealed class BowtieNAligner
    {
        private readonly BowtieSeedOptions _o;
        private readonly Bowtie2Index _reference;
        private readonly BowtieNIndex _fwIndex, _bwIndex;
        private readonly int[] _contigStart;
        private readonly int[] _fragmentStart, _fragmentEnd;

        public BowtieNAligner(IReadOnlyList<string> contigs, BowtieSeedOptions options)
        {
            _o = options;
            _contigStart = new int[contigs.Count];
            var joined = new System.Text.StringBuilder();
            for (int c = 0; c < contigs.Count; c++)
            {
                _contigStart[c] = joined.Length;
                joined.Append(contigs[c]).Append('N');
            }

            _reference = new Bowtie2Index(joined.ToString());
            _fwIndex = new BowtieNIndex(_reference.Text, _reference.Sa);
            // the mirror index holds each unambiguous stretch reversed in place (Ebwt::joinedToTextOff of the mirror)
            var mirror = _reference.Text.ToCharArray();
            _fragmentStart = new int[mirror.Length];
            _fragmentEnd = new int[mirror.Length];
            foreach (var (start, end) in _reference.Fragments)
            {
                Array.Reverse(mirror, start, end - start);
                Array.Fill(_fragmentStart, start, start, end - start);
                Array.Fill(_fragmentEnd, end, start, end - start);
            }

            var reversed = new string(mirror);
            _bwIndex = new BowtieNIndex(reversed, new Bowtie2Index(reversed).Sa);
        }

        /// <summary>One <c>GreedyDFSRangeSource</c> with its query.</summary>
        private sealed class Source
        {
            public required BowtieNIndex Index;
            public required bool Mirror;
            public required bool Reverse; // the query is the reverse complement
            public required byte[] Query;
            public required string Quals;
            public bool ConsiderQuals = true, HalfAndHalf, ReportExacts = true;
            public int ReportPartials;
            public int Length;
            public int Depth5, Depth3, UnrevOff, Rev1, Rev2, Rev3;
            public int Backtracks;
            public bool Bailed;
            public required Bowtie2RandomSource Rnd;
            public List<BowtiePartial> Partials = [];
            public (int Pos, byte Old, byte New)[]? Mutations;
            public int[] Mms = [];
            public int[] MmChars = [];
            public (int Contig, int Position, bool Reverse)? Hit;

            public Source Offs(int depth5, int depth3, int unrev, int rev1, int rev2, int rev3)
            {
                (Depth5, Depth3, UnrevOff, Rev1, Rev2, Rev3) = (depth5, depth3, unrev, rev1, rev2, rev3);
                return this;
            }
        }

        public (int Contig, int Position, bool Reverse)? Align(string header, byte[] fw, string qual)
        {
            int plen = fw.Length, s = _o.SeedLength, n = _o.SeedMismatches;
            if (plen < 4) return null;
            int ns = 0;
            for (int i = 0; i < Math.Min(plen, s); i++)
                if (fw[i] == 4 && ++ns > n) return null;

            uint seed = BowtieReadSeed(header, fw, qual, _o.Seed);
            var rc = fw.Reverse().Select(c => c == 4 ? (byte)4 : (byte)(3 - c)).ToArray();
            var fwRev = fw.Reverse().ToArray();
            var rcRev = rc.Reverse().ToArray();
            var qualRev = new string(qual.Reverse().ToArray());

            byte[][] queries = [fw, fwRev, rc, rcRev];
            int s3 = s >> 1, s5 = (s >> 1) + (s & 1);
            int qs = Math.Min(plen, s), qs3 = qs >> 1, qs5 = (qs >> 1) + (qs & 1);
            bool shortRead = qs < s;
            int full = shortRead ? qs : s, five = shortRead ? qs5 : s5, three = shortRead ? qs3 : s3;

            Source New(bool mirror, bool reverse) => new()
            {
                Index = mirror ? _bwIndex : _fwIndex,
                Mirror = mirror,
                Reverse = reverse,
                Query = (byte[])queries[(reverse ? 2 : 0) + (mirror ? 1 : 0)].Clone(),
                Quals = reverse == mirror ? qual : qualRev,
                Length = plen,
                Rnd = new Bowtie2RandomSource(seed),
                Mms = new int[plen],
                MmChars = new int[plen],
            };

            // phase 1: exact hits of the read, then the reverse complement with mismatches in one half of the seed
            var btf1 = New(false, false).Offs(0, plen, plen, plen, plen, plen);
            btf1.ConsiderQuals = false;
            if (Backtrack(btf1, 0)) return btf1.Hit;
            var bt1 = New(false, true).Offs(0, 0, n > 0 ? five : full, n > 1 ? five : full, n > 2 ? five : full, full);
            if (Backtrack(bt1, 0)) return bt1.Hit;

            // phase 2: the read with mismatches in one half of the seed; partial alignments of the reverse complement's seed
            var btf2 = New(true, false).Offs(0, 0, n > 0 ? five : full, n > 1 ? five : full, n > 2 ? five : full, full);
            btf2.ReportExacts = false;
            if (Backtrack(btf2, 0)) return btf2.Hit;
            if (n == 0) return null;
            var btr2 = New(true, true).Offs(0, 0, three, n > 1 ? three : full, n > 2 ? three : full, full);
            btr2.ReportExacts = false;
            btr2.ReportPartials = n;
            btr2.Length = Math.Min(plen, s);
            Backtrack(btr2, 0);

            // phase 3: extend those, then two mismatches split between the halves; partial alignments of the read's seed
            var btr3 = New(false, true).Offs(0, 0, full, full, full, full);
            foreach (var partial in btr2.Partials)
                if (Extend(btr3, partial)) return btr3.Hit;
            if (n >= 2)
            {
                var btr23 = New(false, true).Offs(five, full, 0, n <= 2 ? five : 0, n < 3 ? full : five, full);
                btr23.HalfAndHalf = true;
                if (Backtrack(btr23, 0)) return btr23.Hit;
            }

            var btf3 = New(false, false).Offs(0, 0, three, n > 1 ? three : full, n > 2 ? three : full, full);
            btf3.ReportPartials = n;
            btf3.Length = Math.Min(plen, s);
            Backtrack(btf3, 0);

            // phase 4: the same for the read
            var btf4 = New(true, false).Offs(0, 0, full, full, full, full);
            foreach (var partial in btf3.Partials)
                if (Extend(btf4, partial)) return btf4.Hit;
            if (n >= 2)
            {
                var btf24 = New(true, false).Offs(five, full, 0, n <= 2 ? five : 0, n < 3 ? full : five, full);
                btf24.HalfAndHalf = true;
                if (Backtrack(btf24, 0)) return btf24.Hit;
            }

            return null;
        }

        private int Penalty(int q) => _o.MaqRound ? 10 * Math.Min((q + 5) / 10, 3) : q;

        /// <summary><c>toMutsString</c>, <c>setMuts</c> and <c>backtrack</c> with the quality already spent in the partial alignment.</summary>
        private bool Extend(Source source, BowtiePartial partial)
        {
            var edits = new[] { (partial.Pos0, partial.Char0), (partial.Pos1, partial.Char1), (partial.Pos2, partial.Char2) };
            var muts = new List<(int Pos, byte Old, byte New)>(3);
            int spent = 0;
            foreach (var (pos, c) in edits)
            {
                if (pos < 0) break;
                int at = source.Query.Length - 1 - pos;
                muts.Add((at, source.Query[at], (byte)c));
                spent += Penalty(source.Quals[at] - '!');
            }

            foreach (var m in muts) source.Query[m.Pos] = m.New;
            source.Mutations = [.. muts];
            bool done = Backtrack(source, spent);
            foreach (var m in muts) source.Query[m.Pos] = m.Old;
            source.Mutations = null;
            return done;
        }

        /// <summary><c>backtrack(ham)</c>: the first ten characters are taken from the ftab when no mismatch may fall there.</summary>
        private bool Backtrack(Source b, int ham)
        {
            const int FtabChars = 10;
            int nsInSeed = 0;
            for (int i = 0; i < b.Rev3; i++)
            {
                if (b.Query[b.Length - i - 1] != 4) continue;
                nsInSeed++;
                int allowedFrom = nsInSeed switch { 1 => b.UnrevOff, 2 => b.Rev1, 3 => b.Rev2, _ => int.MaxValue };
                if (i < allowedFrom) return false;
            }

            bool nInFtab = false;
            for (int i = 0; i < FtabChars && i < b.Length; i++)
                if (b.Query[b.Length - i - 1] == 4) nInFtab = true;

            bool done;
            var (lo, hi) = (0, b.Index.Rows);
            if (!nInFtab && Math.Min(b.UnrevOff, b.Length) >= FtabChars)
            {
                for (int i = 0; i < FtabChars && lo < hi; i++) (lo, hi) = b.Index.Extend(lo, hi, b.Query[b.Length - 1 - i]);
                if (lo >= hi) done = false;
                else if (b.Length != FtabChars) done = Frame(b, 0, FtabChars, b.UnrevOff, b.Rev1, b.Rev2, b.Rev3, lo, hi, ham, false);
                else if (b.ReportPartials == 0) done = Report(b, 0, lo, hi);
                else done = Frame(b, 0, 0, b.UnrevOff, b.Rev1, b.Rev2, b.Rev3, 0, b.Index.Rows, ham, false);
            }
            else done = Frame(b, 0, 0, b.UnrevOff, b.Rev1, b.Rev2, b.Rev3, 0, b.Index.Rows, ham, nInFtab);

            b.Backtracks = 0;
            b.Bailed = false;
            return done;
        }

        /// <summary>The recursive <c>backtrack</c>: <paramref name="depth"/> counts from the 3' end of the query, <paramref name="top"/>..<paramref name="bot"/> is the range before it.</summary>
        private bool Frame(Source b, int stackDepth, int depth, int unrevOff, int oneRevOff, int twoRevOff, int threeRevOff, int top, int bot, int ham, bool disableFtab)
        {
            if (b.HalfAndHalf)
            {
                if (_o.MaxBacktracks > 0 && b.Backtracks == _o.MaxBacktracks)
                {
                    b.Bailed = true;
                    return false;
                }

                b.Backtracks++;
            }

            int qlen = b.Length;
            var pairLo = new int[qlen * 4];
            var pairHi = new int[qlen * 4];
            var elims = new int[qlen];
            int altNum = 0, eligibleNum = 0, eligibleSz = 0;
            int eli = 0, eltop = 0, elbot = 0, elham = ham, elcint = 0;
            bool elignore = true;
            int lowAltQual = 0xff;

            for (int d = depth, cur = qlen - depth - 1; cur >= 0; d++, cur--)
            {
                if (b.HalfAndHalf && !HalfAndHalfTop(b, stackDepth, d)) return false;
                bool curIsEligible = false, curOverridesEligible = false;
                int c = b.Query[cur];
                int q = b.Quals[cur] - '!';
                bool curIsAlternative = d >= unrevOff && (!b.ConsiderQuals || ham + Penalty(q) <= _o.MaxQualitySum);
                if (curIsAlternative)
                {
                    if (!b.ConsiderQuals) curIsEligible = true;
                    else if (q <= lowAltQual)
                    {
                        curIsEligible = true;
                        curOverridesEligible = q < lowAltQual;
                    }
                }

                if (curIsAlternative)
                {
                    for (int i = 0; i < 4; i++) (pairLo[d * 4 + i], pairHi[d * 4 + i]) = b.Index.Extend(top, bot, i);
                    (top, bot) = c < 4 ? (pairLo[d * 4 + c], pairHi[d * 4 + c]) : (0, 0);
                }
                else (top, bot) = c < 4 && top < bot ? b.Index.Extend(top, bot, c) : (0, 0);

                elims[d] = c < 4 ? 1 << c : 0;
                if (curIsAlternative)
                {
                    for (int i = 0; i < 4; i++)
                    {
                        if (i == c) continue;
                        int spread = pairHi[d * 4 + i] - pairLo[d * 4 + i];
                        if (spread == 0) { elims[d] |= 1 << i; continue; }
                        if (curIsEligible)
                        {
                            if (curOverridesEligible)
                            {
                                lowAltQual = q;
                                eligibleNum = eligibleSz = 0;
                                curOverridesEligible = false;
                                (eli, eltop, elbot, elham, elcint, elignore) = (d, pairLo[d * 4 + i], pairHi[d * 4 + i], Penalty(q), i, false);
                            }

                            eligibleSz += spread;
                            eligibleNum++;
                        }

                        altNum++;
                    }
                }

                bool backtrackDespiteMatch = false, reportedPartial = false;
                if (cur == 0 && top < bot && stackDepth < b.ReportPartials)
                {
                    if (altNum > 0) backtrackDespiteMatch = true;
                    if (stackDepth > 0)
                    {
                        ReportPartial(b, stackDepth);
                        reportedPartial = true;
                    }
                }

                bool invalidExact = false;
                if (cur == 0 && stackDepth == 0 && bot > top && !b.ReportExacts) invalidExact = backtrackDespiteMatch = true;
                bool mustBacktrack = false, invalidHalfAndHalf = false;
                if (b.HalfAndHalf)
                {
                    if (d == b.Depth5 - 1 && top < bot)
                    {
                        invalidHalfAndHalf = stackDepth == 0;
                        if (stackDepth == 0)
                        {
                            if (altNum == 0) return false;
                            backtrackDespiteMatch = mustBacktrack = true;
                        }
                    }
                    else if (d == b.Depth3 - 1 && top < bot)
                    {
                        int lo = 0, hi = 0;
                        for (int i = 0; i < stackDepth; i++)
                        {
                            int at = qlen - b.Mms[i] - 1;
                            if (at < b.Depth5) hi++; else if (at < b.Depth3) lo++;
                        }

                        invalidHalfAndHalf = lo == 0 || hi == 0;
                        if ((stackDepth < 2 || invalidHalfAndHalf) && altNum > 0) mustBacktrack = backtrackDespiteMatch = true;
                        else if (stackDepth < 2) return false;
                    }
                }

                if (cur == 0 && bot > top && !invalidHalfAndHalf && !invalidExact && !reportedPartial)
                {
                    if (Report(b, stackDepth, top, bot)) return true;
                    top = bot;
                }

                while ((top == bot || backtrackDespiteMatch) && altNum > 0)
                {
                    int i = d, j = 0, bttop = 0, btbot = 0, btham = ham;
                    if (eligibleNum > 1 || elignore)
                    {
                        for (; i >= depth; i--)
                        {
                            int qi = b.Quals[qlen - i - 1] - '!';
                            if ((qi != lowAltQual && b.ConsiderQuals) || elims[i] == 15) continue;
                            int posSize = 0;
                            for (j = 0; j < 4; j++)
                                if ((elims[i] & (1 << j)) == 0) posSize += pairHi[i * 4 + j] - pairLo[i * 4 + j];
                            uint r = b.Rnd.NextU32() % (uint)posSize;
                            for (j = 0; j < 4; j++)
                            {
                                if ((elims[i] & (1 << j)) != 0) continue;
                                uint spread = (uint)(pairHi[i * 4 + j] - pairLo[i * 4 + j]);
                                if (r < spread)
                                {
                                    (bttop, btbot) = (pairLo[i * 4 + j], pairHi[i * 4 + j]);
                                    btham += Penalty(qi);
                                    break;
                                }

                                r -= spread;
                            }

                            break;
                        }
                    }
                    else
                    {
                        (i, j, bttop, btbot) = (eli, elcint, eltop, elbot);
                        btham += elham;
                    }

                    int icur = qlen - i - 1;
                    var (btUnrev, btOne, btTwo) = (unrevOff, oneRevOff, twoRevOff);
                    if (i < oneRevOff) (btUnrev, btOne, btTwo) = (oneRevOff, twoRevOff, threeRevOff);
                    else if (i < twoRevOff) (btOne, btTwo) = (twoRevOff, threeRevOff);
                    else if (i < threeRevOff) btTwo = threeRevOff;
                    b.Mms[stackDepth] = icur;
                    b.MmChars[stackDepth] = j;

                    bool found;
                    if (i + 1 == qlen) found = Report(b, stackDepth + 1, bttop, btbot);
                    else if (b.HalfAndHalf && !disableFtab && b.Rev2 == b.Rev3 && i + 1 < 10 && 10 <= b.Depth5)
                    {
                        var (lo, hi) = (0, b.Index.Rows);
                        for (int p = qlen - 1; p >= qlen - 10 && lo < hi; p--) (lo, hi) = b.Index.Extend(lo, hi, p == icur ? j : b.Query[p]);
                        found = lo < hi && Frame(b, stackDepth + 1, 10, btUnrev, btOne, btTwo, threeRevOff, lo, hi, btham, false);
                    }
                    else found = Frame(b, stackDepth + 1, i + 1, btUnrev, btOne, btTwo, threeRevOff, bttop, btbot, btham, false);

                    if (found) return true;
                    if (b.Bailed || (b.HalfAndHalf && _o.MaxBacktracks > 0 && b.Backtracks >= _o.MaxBacktracks))
                    {
                        b.Bailed = true;
                        return false;
                    }


                    elims[i] |= 1 << j;
                    eligibleSz -= btbot - bttop;
                    eligibleNum--;
                    elignore = true;
                    if (--altNum == 0) return false;
                    if (eligibleNum == 0 && b.ConsiderQuals)
                    {
                        lowAltQual = 0xff;
                        for (int k = d; k >= depth && k >= unrevOff; k--)
                        {
                            int kq = b.Quals[qlen - k - 1] - '!';
                            if (ham + Penalty(kq) > _o.MaxQualitySum || kq > lowAltQual) continue;
                            bool overrides = kq < lowAltQual;
                            for (int l = 0; l < 4; l++)
                            {
                                if ((elims[k] & (1 << l)) != 0) continue;
                                if (overrides)
                                {
                                    lowAltQual = kq;
                                    overrides = false;
                                    eligibleNum = eligibleSz = 0;
                                    (eli, eltop, elbot, elham, elcint, elignore) = (k, pairLo[k * 4 + l], pairHi[k * 4 + l], Penalty(kq), l, false);
                                }

                                eligibleNum++;
                                eligibleSz += pairHi[k * 4 + l] - pairLo[k * 4 + l];
                            }
                        }
                    }
                }

                if (mustBacktrack || invalidHalfAndHalf || invalidExact) return false;
                if (top == bot && altNum == 0) return false;
            }

            return stackDepth >= b.ReportPartials && Report(b, stackDepth, top, bot);
        }

        private static bool HalfAndHalfTop(Source b, int stackDepth, int d)
        {
            if (d == b.Depth5) return stackDepth > 0;
            if (d != b.Depth3) return true;
            if (b.Rev3 == b.Rev2) return stackDepth >= 2;
            for (int i = 0; i < stackDepth; i++)
            {
                int at = b.Length - b.Mms[i] - 1;
                if (at >= b.Depth5 && at < b.Depth3) return true; // a mismatch in the low half
            }

            return false;
        }

        private static void ReportPartial(Source b, int stackDepth)
        {
            var mm = new[] { (-1, 0), (-1, 0), (-1, 0) };
            for (int i = 0; i < stackDepth; i++) mm[i] = (b.Mms[i], b.MmChars[i]);
            b.Partials.Add(new BowtiePartial(mm[0].Item1, mm[0].Item2, mm[1].Item1, mm[1].Item2, mm[2].Item1, mm[2].Item2));
        }

        /// <summary><c>reportAlignment</c> / <c>reportFullAlignment</c>: from a random row of the range, the first hit that does not straddle a stretch of the reference.</summary>
        private bool Report(Source b, int stackDepth, int top, int bot)
        {
            if (b.ReportPartials > 0)
            {
                if (stackDepth > 0) ReportPartial(b, stackDepth);
                return false;
            }

            if (stackDepth + (b.Mutations?.Length ?? 0) == 0 && !b.ReportExacts) return false;
            int spread = bot - top;
            int r = top + (int)(b.Rnd.NextU32() % (uint)spread);
            for (int i = 0; i < spread; i++)
            {
                int row = r + i >= bot ? r + i - spread : r + i;
                int offset = b.Index.Offsets[row];
                if (b.Mirror)
                {
                    if (offset + b.Length > _fragmentEnd[offset]) continue;
                    offset = _fragmentStart[offset] + _fragmentEnd[offset] - offset - b.Length;
                }

                int position = _reference.RefOffset(offset, b.Length, true, out _);
                if (position < 0) continue;
                int contig = Array.BinarySearch(_contigStart, position);
                if (contig < 0) contig = ~contig - 1;
                b.Hit = (contig, position - _contigStart[contig], b.Reverse);
                return true;
            }

            return false;
        }
    }
}
