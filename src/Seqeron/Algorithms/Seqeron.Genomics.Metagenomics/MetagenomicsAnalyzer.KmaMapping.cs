namespace Seqeron.Genomics.Metagenomics;

/// <summary>
/// KMA 1.4.14 (Clausen, Aarestrup &amp; Lund 2018, BMC Bioinformatics 19:307; Apache-2.0), k-mer stage: the template
/// index of <c>kma_index</c> and the <c>-1t1</c> read mapping of <c>savekmers.c</c> (<c>save_kmers</c>,
/// <c>get_kmers_for_pair</c>, <c>save_kmers_penaltyPair</c>) with the penalties of <c>-cge</c>.
/// </summary>
public static partial class MetagenomicsAnalyzer
{
    // kma_index default k-mer size.
    private const int KmaK = 16;

    // Penalties after "-cge"; kma.c overwrites the mismatch score with (transition + transversion - 1) / 2 = -2.
    private const int KmaMatch = 1;
    private const int KmaMismatch = -2;
    private const int KmaGapOpen = -5; // -cge; kma's default is -3
    private const int KmaGapExtend = -1;
    private const int KmaLocalOpen = -6;
    private const int KmaPairing = 17;

    private sealed record KmaTemplate(string Name, byte[] Sequence);

    // .length.b / .name / .seq.b and the k-mer → template list map of kma_index (templates are numbered from 1).
    private sealed class KmaIndex
    {
        public List<KmaTemplate> Templates { get; } = [new(string.Empty, [])];

        public Dictionary<uint, int[]> Kmers { get; } = new();

        public int Count => Templates.Count;

        public static KmaIndex Build(IEnumerable<(string Name, string Sequence)> references)
        {
            var index = new KmaIndex();
            var lists = new Dictionary<uint, List<int>>();
            foreach (var (name, sequence) in references)
            {
                byte[] encoded = KmaEncode(sequence);
                // compDNAref: leading and trailing N's are cut and the number of leading ones is added to the name.
                int bias = 0;
                while (bias < encoded.Length && encoded[bias] == 4)
                    bias++;
                int end = encoded.Length;
                while (end > bias && encoded[end - 1] == 4)
                    end--;
                byte[] trimmed = encoded[bias..end];
                if (trimmed.Length <= KmaK)
                    continue;

                int template = index.Templates.Count;
                uint kmer = 0;
                int valid = 0;
                for (int i = 0; i < trimmed.Length; i++)
                {
                    if (trimmed[i] == 4)
                    {
                        valid = 0;
                        continue;
                    }

                    kmer = (kmer << 2) | trimmed[i];
                    if (++valid < KmaK)
                        continue;
                    if (!lists.TryGetValue(kmer, out var list))
                        lists[kmer] = list = [];
                    if (list.Count == 0 || list[^1] != template)
                        list.Add(template);
                }

                // The stored sequence is two-bit: an N inside a template reads as A.
                for (int i = 0; i < trimmed.Length; i++)
                {
                    if (trimmed[i] == 4)
                        trimmed[i] = 0;
                }

                string header = bias > 0 ? $"{name.TrimEnd()} B{bias}" : name.TrimEnd();
                index.Templates.Add(new KmaTemplate(header, trimmed));
            }

            // kma_index stores every distinct template list once; save_kmers compares the lists by address.
            var shared = new Dictionary<string, int[]>(StringComparer.Ordinal);
            foreach (var (kmer, list) in lists)
            {
                string key = string.Join(',', list);
                if (!shared.TryGetValue(key, out var values))
                    shared[key] = values = [.. list];
                index.Kmers[kmer] = values;
            }

            return index;
        }
    }

    // The to2Bit table of kma.c: an IUPAC ambiguity code reads as one of its bases, N and X as "unknown" (4).
    private static byte[] KmaEncode(string sequence)
    {
        var encoded = new byte[sequence.Length];
        for (int i = 0; i < sequence.Length; i++)
        {
            encoded[i] = SequenceCase.ToUpperAscii(sequence[i]) switch
            {
                'A' or 'R' or 'M' or 'D' => 0,
                'C' or 'Y' or 'B' => 1,
                'G' or 'S' or 'K' or 'V' => 2,
                'T' or 'U' or 'W' or 'H' => 3,
                'N' or 'X' => 4,
                var c => throw new ArgumentException($"'{c}' is not a nucleotide code.", nameof(sequence)),
            };
        }

        return encoded;
    }

    private static byte[] KmaReverseComplement(byte[] sequence)
    {
        var result = new byte[sequence.Length];
        for (int i = 0; i < sequence.Length; i++)
        {
            byte b = sequence[sequence.Length - 1 - i];
            result[i] = b < 4 ? (byte)(3 - b) : b;
        }

        return result;
    }

    // The N positions of a compressed sequence followed by its length.
    private static List<int> KmaBreaks(byte[] sequence)
    {
        var breaks = new List<int>();
        for (int i = 0; i < sequence.Length; i++)
        {
            if (sequence[i] == 4)
                breaks.Add(i);
        }

        breaks.Add(sequence.Length);
        return breaks;
    }

    private static uint KmaKmerAt(byte[] sequence, int start, int length = KmaK)
    {
        uint kmer = 0;
        for (int i = 0; i < length; i++)
            kmer = (kmer << 2) | (start + i < sequence.Length ? sequence[start + i] : (uint)0);
        return kmer;
    }

    // A record of the mapping stage: a fragment (or the second mate of a pair) and its candidate templates; a negative
    // template number means the reverse complement.
    private sealed record KmaMapped(byte[] Sequence, int Score, int[] Templates, byte[]? Mate = null, int MateScore = 0);

    // A record of save_kmers_unionPair: a read (and, for a proper pair, its mate) as oriented for its templates, the k-mer
    // score and the SAM flag.
    private sealed record KmaUnionRecord(byte[] Sequence, int Score, int Flag, int[] Templates, byte[]? Mate = null,
        int MateScore = 0, int MateFlag = 0);

    private sealed class KmaMapper(KmaIndex index, KmaSettings settings)
    {
        private readonly int[] _score = new int[index.Count];
        private readonly int[] _scoreReverse = new int[index.Count];
        private readonly int[] _last = new int[index.Count];
        private readonly bool[] _included = new bool[index.Count];

        // Scores the templates along one strand. `gapBreaks`: the N list whose positions are counted as gap (save_kmers
        // uses the forward strand's on both strands). `addTo`: the array that receives the additions of an already listed
        // template (get_kmers_for_pair adds to the forward scores on both strands).
        private int ScanStrand(byte[] sequence, List<int> breaks, List<int> gapBreaks, int[] scores, int[] addTo, List<int> bests)
        {
            // Quick check of every k-th k-mer.
            bool hit = settings.Exhaustive; // -ex_mode: no quick check
            for (int i = 0, j = 0; i < breaks.Count && !hit; i++)
            {
                for (int end = breaks[i] - KmaK + 1; j < end && !hit; j += KmaK)
                    hit = index.Kmers.ContainsKey(KmaKmerAt(sequence, j));
                j = breaks[i] + 1;
            }

            if (!hit)
                return 0;

            const int M = KmaMatch, MM = KmaMismatch, U = KmaGapExtend;
            int W1 = settings.GapOpen;
            int hits = 0, gaps = 0, position = 0, ms = 0, mms = 0, us = 0, w1s = 0;
            int[]? last = null;
            int k = 0;
            int seqend = sequence.Length - KmaK + 1;
            for (int segment = 0; segment < breaks.Count && k < seqend; segment++)
            {
                uint kmer = KmaKmerAt(sequence, k, KmaK - 1);
                int end = breaks[segment];
                for (int u = k + KmaK - 1; u < end; u++)
                {
                    kmer = (kmer << 2) | sequence[u];
                    if (index.Kmers.TryGetValue(kmer, out var values))
                    {
                        if (ReferenceEquals(values, last))
                        {
                            if (gaps == 0)
                            {
                                ms++;
                            }
                            else if (gaps == KmaK)
                            {
                                ms += KmaK;
                                mms++;
                            }
                            else if (KmaK < gaps)
                            {
                                ms += KmaK;
                                gaps -= KmaK - 1;
                                var (mm, m) = SplitGap(gaps);
                                if (W1 + (gaps - 1) * U <= mm * MM + m * M)
                                {
                                    mms += mm;
                                    ms += m;
                                }
                                else
                                {
                                    w1s++;
                                    us += gaps - 1;
                                }
                            }
                            else
                            {
                                ms += gaps;
                                w1s++;
                                us += KmaK - gaps;
                            }

                            position = k;
                            gaps = 0;
                        }
                        else
                        {
                            if (last is not null)
                            {
                                int score = ms * M + mms * MM + us * U + w1s * W1;
                                foreach (int template in last)
                                {
                                    scores[template] += score;
                                    _last[template] = position;
                                }

                                position = k - 1;
                                last = values;
                                foreach (int template in values)
                                {
                                    if (_included[template])
                                    {
                                        int g = position - _last[template];
                                        int s;
                                        if (g == 0)
                                        {
                                            s = M;
                                        }
                                        else if (g == KmaK)
                                        {
                                            s = KmaK * M + MM;
                                        }
                                        else if (KmaK < g)
                                        {
                                            g -= KmaK - 1;
                                            var (mm, m) = SplitGap(g);
                                            s = W1 + (g - 1) * U <= mm * MM + m * M
                                                ? KmaK * M + (mm * MM + m * M)
                                                : KmaK * M + (W1 + (g - 1) * U);
                                        }
                                        else
                                        {
                                            s = g * M + (KmaK - g) * U + W1;
                                        }

                                        addTo[template] += s;
                                    }
                                    else
                                    {
                                        scores[template] = KmaK * M;
                                        _included[template] = true;
                                        bests.Add(template);
                                    }
                                }
                            }
                            else
                            {
                                last = values;
                                bests.Clear();
                                foreach (int template in values)
                                {
                                    scores[template] = KmaK * M;
                                    _included[template] = true;
                                    bests.Add(template);
                                }
                            }

                            position = k;
                            gaps = 0;
                            ms = 0;
                            mms = 0;
                            us = 0;
                            w1s = 0;
                        }

                        hits++;
                    }
                    else
                    {
                        gaps++;
                    }

                    k++;
                }

                gaps += gapBreaks[segment] + 1 - k;
                k = end + 1;
            }

            if (last is not null)
            {
                int score = ms * M + mms * MM + us * U + w1s * W1;
                foreach (int template in last)
                    scores[template] += score;
                foreach (int template in bests)
                {
                    _last[template] = 0;
                    _included[template] = false;
                    if (scores[template] < 0)
                        scores[template] = 0;
                }
            }

            return hits;
        }

        private static (int Mismatches, int Matches) SplitGap(int gaps)
        {
            if (gaps <= 2)
                return (gaps, 0);
            int mm = Math.Max(2, gaps / KmaK + (gaps % KmaK != 0 ? 1 : 0));
            return (mm, Math.Min(Math.Min(gaps - mm, KmaK), mm));
        }

        // getMatch: the templates of the best score (getBestMatch), or those within the proximity (getProxiMatch).
        private int BestMatch(List<int> bests, int[] scores)
        {
            int best = 0;
            foreach (int template in bests)
                best = Math.Max(best, scores[template]);
            int floor = settings.MinFraction < 1.0 ? (int)(settings.MinFraction * best) : best;
            int count = 0;
            for (int i = 0; i < bests.Count; i++)
            {
                int template = bests[i];
                if (floor <= scores[template])
                    bests[count++] = template;
                scores[template] = 0;
            }

            bests.RemoveRange(count, bests.Count - count);
            return best;
        }

        // save_kmers: one read against both strands; null when nothing scores at least k.
        public KmaMapped? MapSingle(byte[] read)
        {
            if (read.Length < KmaK)
                return null;

            byte[] reverse = KmaReverseComplement(read);
            var breaks = KmaBreaks(read);
            var reverseBreaks = KmaBreaks(reverse);
            var forwardList = new List<int>();
            var reverseList = new List<int>();

            int bestScore = Strand(read, breaks, _score, forwardList);
            int bestReverse = Strand(reverse, reverseBreaks, _scoreReverse, reverseList);

            int Strand(byte[] sequence, List<int> own, int[] scores, List<int> bests)
            {
                if (ScanStrand(sequence, own, breaks, scores, scores, bests) > 0)
                    return BestMatch(bests, scores);
                foreach (int template in bests)
                    scores[template] = 0;
                bests.Clear();
                return 0;
            }

            if (KmaK > bestScore && KmaK > bestReverse)
                return null;
            if (bestScore > bestReverse)
                return new KmaMapped(read, bestScore, [.. forwardList]);
            if (bestScore < bestReverse)
                return new KmaMapped(reverse, bestReverse, [.. reverseList]);
            return new KmaMapped(read, -bestScore, [.. forwardList, .. reverseList.Select(t => -t)]);
        }

        // get_kmers_for_pair: all templates of both strands of one mate, with their scores.
        private int PairScan(byte[] read, List<int> forward, List<int> reverseList)
        {
            if (read.Length < KmaK)
                return 0;

            byte[] reverse = KmaReverseComplement(read);
            var breaks = KmaBreaks(read);
            var reverseBreaks = KmaBreaks(reverse);
            int first = ScanStrand(read, breaks, breaks, _score, _score, forward);
            int second = ScanStrand(reverse, reverseBreaks, reverseBreaks, _scoreReverse, _score, reverseList);
            return Math.Max(first, second);
        }

        // save_kmers_penaltyPair: the records of one read pair.
        public IEnumerable<KmaMapped> MapPair(byte[] read, byte[] mate)
        {
            var forward = new List<int>();
            var reverse = new List<int>();
            var region = new List<(int Template, int Score)>();

            // getFirstPen
            int hits = PairScan(read, forward, reverse);
            int best = 0;
            if (hits > 0)
            {
                foreach (int t in forward)
                {
                    best = Math.Max(best, _score[t]);
                    region.Add((t, _score[t]));
                    _score[t] = 0;
                }

                foreach (int t in reverse)
                {
                    best = Math.Max(best, _scoreReverse[t]);
                    region.Add((-t, _scoreReverse[t]));
                    _scoreReverse[t] = 0;
                }
            }

            forward.Clear();
            reverse.Clear();
            int mateHits = PairScan(mate, forward, reverse);
            int mateBest = 0;
            var regionList = region.Select(r => r.Template).ToList();
            var mateList = new List<int>();
            bool paired = false;
            if (mateHits > 0 && best > 0)
            {
                (mateBest, paired) = SecondOfPair(region, forward, reverse, best, regionList, mateList);
            }
            else if (mateHits > 0)
            {
                // getF_Best / getF_Proxi
                var candidates = forward.Select(t => (Template: t, Score: _score[t]))
                    .Concat(reverse.Select(t => (Template: -t, Score: _scoreReverse[t]))).ToList();
                foreach (var (template, score) in candidates)
                {
                    mateBest = Math.Max(mateBest, score);
                    (template > 0 ? _score : _scoreReverse)[Math.Abs(template)] = 0;
                }

                int floor = settings.MinFraction < 1.0 ? (int)(settings.MinFraction * mateBest) : mateBest;
                regionList.Clear();
                regionList.AddRange(candidates.Where(c => floor <= c.Score).Select(c => c.Template));
            }

            byte[] readReverse = KmaReverseComplement(read);
            byte[] mateReverse = KmaReverseComplement(mate);
            var records = new List<KmaMapped>();
            if (best > 0 && mateBest > 0)
            {
                if (paired)
                {
                    int comp = Math.Min(hits + mateHits, best + mateBest);
                    if (Covered(read.Length + mate.Length, comp, 2 * KmaK))
                    {
                        if (regionList[0] > 0)
                        {
                            int sign = regionList[^1] < 0 ? -1 : 1;
                            records.Add(new KmaMapped(read, sign * best, [.. regionList], mateReverse, sign * mateBest));
                        }
                        else
                        {
                            records.Add(new KmaMapped(mate, mateBest, [.. regionList.Select(t => -t)], readReverse, best));
                        }
                    }
                }
                else
                {
                    if (Single(regionList, read, readReverse, Math.Min(hits, best), best) is { } a)
                        records.Add(a);
                    if (Single(mateList, mate, mateReverse, Math.Min(mateHits, mateBest), mateBest) is { } b)
                        records.Add(b);
                }
            }
            else if (best > 0 && Single(regionList, read, readReverse, Math.Min(hits, best), best) is { } a)
            {
                records.Add(a);
            }
            else if (mateBest > 0 && best <= 0 && Single(regionList, mate, mateReverse, Math.Min(mateHits, mateBest), mateBest) is { } b)
            {
                records.Add(b);
            }

            return records;

            static KmaMapped? Single(List<int> templates, byte[] sequence, byte[] reverseComplement, int counted, int score)
            {
                if (!Covered(sequence.Length, counted, KmaK) || templates.Count == 0)
                    return null;
                if (templates[0] > 0)
                    return new KmaMapped(sequence, templates[^1] < 0 ? -score : score, [.. templates]);
                return new KmaMapped(reverseComplement, score, [.. templates.Select(t => -t)]);
            }
        }

        // save_kmers_unionPair (-apm u, KMA's default): each mate is mapped on both strands, a pair is formed when a best
        // template of the first mate also scored for the second. Unmapped: bit 1 the first mate, bit 2 the second.
        public (List<KmaUnionRecord> Records, int Unmapped) MapUnionPair(byte[] read, byte[] mate)
        {
            var forward = new List<int>();
            var reverse = new List<int>();
            var region = new List<int>();
            bool paired = false;

            int best = 0;
            if (PairScan(read, forward, reverse) > 0)
            {
                best = FirstBest(forward, reverse, region);
                if (KmaK < best && (long)best * KmaK < read.Length - best)
                    best = 0;
            }

            forward.Clear();
            reverse.Clear();
            int mateBest = 0;
            if (PairScan(mate, forward, reverse) > 0)
            {
                if (best != 0)
                    (mateBest, paired) = SecondBest(forward, reverse, region);
                else
                    mateBest = FirstBest(forward, reverse, region);
                if (KmaK < mateBest && (long)mateBest * KmaK < mate.Length - mateBest)
                {
                    mateBest = 0;
                    paired = false;
                }
            }

            var records = new List<KmaUnionRecord>();
            // Template lists whose first entry is negative are negated; the mate then keeps the reverse complement.
            static int[] Negated(List<int> templates) => [.. templates.Select(t => -t)];

            if (best > 0 && mateBest > 0)
            {
                if (paired)
                {
                    if (region[0] > 0)
                    {
                        int sign = region[^1] < 0 ? -1 : 1;
                        records.Add(new KmaUnionRecord(read, sign * best, 65 | 2 | 32, [.. region],
                            KmaReverseComplement(mate), sign * mateBest, 129 | 2 | 16));
                    }
                    else
                    {
                        records.Add(new KmaUnionRecord(mate, mateBest, 129 | 2 | 32, Negated(region),
                            KmaReverseComplement(read), best, 65 | 2 | 16));
                    }
                }
                else
                {
                    int flag = 65, mateFlag = 129;
                    byte[] first = read, second = mate;
                    int score = best, mateScore = mateBest;
                    int[] templates, mateTemplates;
                    if (region[0] > 0)
                    {
                        templates = [.. region];
                        if (templates[^1] < 0)
                            score = -score;
                    }
                    else
                    {
                        flag |= 16;
                        mateFlag |= 32;
                        first = KmaReverseComplement(read);
                        templates = Negated(region);
                    }

                    if (forward[0] > 0)
                    {
                        mateTemplates = [.. forward];
                        if (mateTemplates[^1] < 0)
                            mateScore = -mateScore;
                    }
                    else
                    {
                        flag |= 32;
                        mateFlag |= 16;
                        second = KmaReverseComplement(mate);
                        mateTemplates = Negated(forward);
                    }

                    records.Add(new KmaUnionRecord(first, score, flag, templates));
                    records.Add(new KmaUnionRecord(second, mateScore, mateFlag, mateTemplates));
                }

                return (records, 0);
            }

            if (best != 0)
            {
                records.Add(Lone(read, best, 65 | 8 | 32));
                return (records, 2);
            }

            if (mateBest != 0)
            {
                records.Add(Lone(mate, mateBest, 129 | 8 | 32));
                return (records, 1);
            }

            return (records, 3);

            KmaUnionRecord Lone(byte[] sequence, int score, int flag)
            {
                if (region[0] > 0)
                    return new KmaUnionRecord(sequence, region[^1] < 0 ? -score : score, flag, [.. region]);
                return new KmaUnionRecord(KmaReverseComplement(sequence), score, flag | 16, Negated(region));
            }
        }

        // getF_Best: the templates of the best score of either strand (a negative number: the reverse complement).
        private int FirstBest(List<int> forward, List<int> reverse, List<int> region)
        {
            int best = 0;
            region.Clear();
            foreach (var (templates, scores, sign) in new[] { (forward, _score, 1), (reverse, _scoreReverse, -1) })
            {
                foreach (int t in templates)
                {
                    int score = scores[t];
                    if (best < score)
                    {
                        best = score;
                        region.Clear();
                        region.Add(sign * t);
                    }
                    else if (best == score)
                    {
                        region.Add(sign * t);
                    }

                    scores[t] = 0;
                }
            }

            return best;
        }

        // getR_Best: the second mate's best templates are returned in "forward"; those of "region" (the first mate's) that
        // the second mate scored on the other strand are swapped to its front and form the pair.
        private (int Best, bool Paired) SecondBest(List<int> forward, List<int> reverse, List<int> region)
        {
            int best = 0;
            var list = new List<int>();
            void Clear(int signed)
            {
                if (signed > 0)
                    _score[signed] = 0;
                else
                    _scoreReverse[-signed] = 0;
            }

            foreach (var (templates, scores, sign) in new[] { (forward, _score, 1), (reverse, _scoreReverse, -1) })
            {
                foreach (int t in templates)
                {
                    int score = scores[t];
                    if (best < score)
                    {
                        list.ForEach(Clear);
                        list.Clear();
                        best = score;
                        list.Add(sign * t);
                    }
                    else if (best == score)
                    {
                        list.Add(sign * t);
                    }
                    else
                    {
                        scores[t] = 0;
                    }
                }
            }

            int hits = 0;
            for (int i = 0; i < region.Count; i++)
            {
                int t = region[i];
                if ((t > 0 ? _scoreReverse[t] : _score[-t]) != 0)
                {
                    (region[hits], region[i]) = (region[i], region[hits]);
                    hits++;
                }
            }

            if (hits > 0)
                region.RemoveRange(hits, region.Count - hits);
            list.ForEach(Clear);
            forward.Clear();
            forward.AddRange(list);
            return (best, hits > 0);
        }

        // Enough of the sequence is covered by k-mer hits. CompDNA.seqlen is unsigned in the C code, so a negative left side
        // wraps to a huge number and the test fails.
        private static bool Covered(int length, int counted, int kmers)
            => KmaK <= counted || unchecked((uint)(length - counted - kmers)) < (uint)(counted * KmaK);

        // getSecondPen (getSecondBestPen / getSecondProxiPen).
        private (int Score, bool Paired) SecondOfPair(List<(int Template, int Score)> region, List<int> forward,
            List<int> reverse, int best, List<int> regionList, List<int> mateList)
        {
            int mateBest = 0;
            foreach (int t in forward)
                mateBest = Math.Max(mateBest, _score[t]);
            foreach (int t in reverse)
                mateBest = Math.Max(mateBest, _scoreReverse[t]);

            bool proxi = settings.MinFraction < 1.0;
            var union = new List<int>();
            if (mateBest > 0)
            {
                var sums = region
                    .Select(r => (r.Template, r.Score, Other: r.Template > 0 ? _scoreReverse[r.Template] : _score[-r.Template]))
                    .Where(r => r.Other > 0)
                    .Select(r => (r.Template, Sum: r.Score + r.Other))
                    .ToList();
                int unpaired = best + mateBest - KmaPairing;
                if (proxi)
                {
                    int comp = sums.Count == 0 ? 0 : sums.Max(u => u.Sum);
                    if (unpaired <= comp)
                    {
                        double floor = settings.MinFraction * comp;
                        union.AddRange(sums.Where(u => (int)floor <= u.Sum).Select(u => u.Template));
                    }
                }
                else
                {
                    int comp = Math.Max(0, unpaired);
                    foreach (var (template, sum) in sums)
                    {
                        if (comp < sum)
                        {
                            comp = sum;
                            union.Clear();
                            union.Add(template);
                        }
                        else if (comp == sum)
                        {
                            union.Add(template);
                        }
                    }
                }
            }

            regionList.Clear();
            if (union.Count > 0)
            {
                regionList.AddRange(union);
                foreach (int t in forward)
                    _score[t] = 0;
                foreach (int t in reverse)
                    _scoreReverse[t] = 0;
                return (mateBest, true);
            }

            // With proximity the floors are kept as integers (truncated), as the C code's "int proxiScore".
            int firstFloor = proxi ? (int)(settings.MinFraction * best) : best;
            regionList.AddRange(region.Where(r => proxi ? firstFloor <= r.Score : best == r.Score).Select(r => r.Template));
            int mateFloor = proxi ? (int)(settings.MinFraction * mateBest) : mateBest;
            foreach (int t in forward)
            {
                if (mateFloor <= _score[t])
                    mateList.Add(t);
                _score[t] = 0;
            }

            foreach (int t in reverse)
            {
                if (mateFloor <= _scoreReverse[t])
                    mateList.Add(-t);
                _scoreReverse[t] = 0;
            }

            return (mateBest, false);
        }
    }
}
