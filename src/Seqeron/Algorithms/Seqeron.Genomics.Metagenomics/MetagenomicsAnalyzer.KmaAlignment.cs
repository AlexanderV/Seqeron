namespace Seqeron.Genomics.Metagenomics;

/// <summary>
/// KMA 1.4.14 alignment stage: seeding on the template's k-mers (<c>anker_rc_comp</c>, <c>KMA_score</c>,
/// <c>KMA</c> of <c>align.c</c>), seed chaining (<c>chain.c</c> <c>chainSeeds</c>) and the affine-gap extension between
/// and around the seeds (<c>nw.c</c> <c>NW</c> / <c>NW_band</c>). KMA's tie-breaking and end-gap rules decide which
/// alignment is reported, so the library's general aligners cannot stand in for them.
/// </summary>
public static partial class MetagenomicsAnalyzer
{
    private const int KmaBandwidth = 64;

    // Gap column of an alignment.
    private const byte KmaGap = 5;

    private struct KmaSeed
    {
        public int QueryStart, QueryEnd, TemplateStart, TemplateEnd, Weight, Score, Next;
    }

    private struct KmaStat
    {
        public int Score, Length, Match, TemplateGaps, QueryGaps, Position;

        // Mapping quality of the chain and query index of the first aligned base (for SAM).
        public int MapQ, QueryStart;

        // The "no alignment" result of KMA / KMA_score.
        public static KmaStat None => new() { Length = 1 };
    }

    private readonly record struct KmaColumn(byte Template, byte Symbol, byte Query);

    // hashMapCCI: the k-mers of one template with their 1-based positions; the all-A k-mer is not stored.
    private sealed class KmaTemplateIndex
    {
        private readonly Dictionary<uint, List<int>> _positions = new();

        public byte[] Sequence { get; }

        public int Length => Sequence.Length;

        public KmaTemplateIndex(byte[] sequence)
        {
            Sequence = sequence;
            for (int i = 0; i + KmaK <= sequence.Length; i++)
            {
                uint kmer = KmaKmerAt(sequence, i);
                if (kmer == 0)
                    continue;
                if (!_positions.TryGetValue(kmer, out var list))
                    _positions[kmer] = list = [];
                list.Add(i + 1);
            }
        }

        public List<int>? Find(uint kmer) => _positions.GetValueOrDefault(kmer);
    }

    private enum KmaSeeding
    {
        Anchor,
        Score,
        Align,
    }

    // Maximal exact matches of the query segments between start and end (N's split the query). The three callers differ:
    // the anchor search extends a match only up to the last k-mer start and skips a base after it; the final alignment
    // needs a segment (or rest of one) longer than k. Returns the number of matched bases the anchor search scores.
    private static int KmaSeeds(KmaTemplateIndex template, byte[] query, int start, int end, KmaSeeding mode, List<KmaSeed> seeds)
    {
        int matched = 0;
        int i = start;
        while (i < end)
        {
            int segmentEnd = Array.IndexOf(query, (byte)4, i);
            if (segmentEnd < 0 || segmentEnd > end)
                segmentEnd = end;
            // Last k-mer start + 1. The anchor search extends a match no further than that; KMA() starts a segment, and
            // restarts after a match, only when more than a k-mer is left.
            int kmerEnd = segmentEnd - KmaK + 1;
            int extendTo = mode == KmaSeeding.Anchor ? kmerEnd : segmentEnd;
            bool restart = mode == KmaSeeding.Align;
            while (i < kmerEnd)
            {
                if (restart && i >= segmentEnd - KmaK)
                    break;
                restart = false;
                var found = template.Find(KmaKmerAt(query, i));
                if (found is null)
                {
                    i++;
                    continue;
                }

                restart = mode == KmaSeeding.Align;
                bool unique = found.Count == 1;
                int bias = i;
                foreach (int position in found)
                {
                    int value = position;
                    int previous = value - 2;
                    int back = i - 1;
                    while (back >= 0 && previous >= 0 && query[back] == template.Sequence[previous])
                    {
                        back--;
                        previous--;
                        if (unique)
                            matched++;
                    }

                    var seed = new KmaSeed { QueryStart = back + 1, TemplateStart = previous + 2 };
                    value += KmaK - 1;
                    int q = i + KmaK;
                    while (q < extendTo && value < template.Length && query[q] == template.Sequence[value])
                    {
                        q++;
                        value++;
                        if (unique)
                            matched++;
                    }

                    seed.QueryEnd = q;
                    seed.TemplateEnd = value + 1;
                    seed.Weight = seed.QueryEnd - seed.QueryStart;
                    seeds.Add(seed);
                    bias = Math.Max(bias, q);
                }

                if (unique)
                {
                    matched += KmaK;
                    i = mode == KmaSeeding.Anchor ? bias + 1 : bias;
                }
                else
                {
                    matched += KmaK + (bias - i);
                    i = bias + 1;
                }
            }

            i = segmentEnd + 1;
        }

        return matched;
    }

    // preseed: skip the forward strand when none of the query's k-mers at multiples of k is in the template.
    private static bool KmaPreseed(KmaTemplateIndex template, byte[] query)
    {
        for (int i = 0; i < query.Length; i += KmaK)
        {
            if (template.Find(KmaKmerAt(query, i)) is not null)
                return true;
        }

        return false;
    }

    // anker_rc_comp: which strand of the read matches the template better; its seeds are returned. 1: forward,
    // -1: reverse, 0: neither.
    // exhaustive (-ex_mode): no preseed. extend: anker_rc, which extends the matches to the end of the segment.
    private static int KmaAnchor(KmaTemplateIndex template, byte[] forward, byte[] reverse, List<KmaSeed> seeds,
        bool exhaustive = false, KmaSeeding mode = KmaSeeding.Anchor)
    {
        seeds.Clear();
        int score = 0;
        if (exhaustive || KmaPreseed(template, forward))
            score = KmaSeeds(template, forward, 0, forward.Length, mode, seeds);

        var reverseSeeds = new List<KmaSeed>();
        int reverseScore = KmaSeeds(template, reverse, 0, reverse.Length, mode, reverseSeeds);
        int best = Math.Max(score, reverseScore);

        // -1t1: a weak best anchor is no anchor.
        if (best < KmaK && best * KmaK < forward.Length - KmaK - best)
        {
            seeds.Clear();
            return 0;
        }

        if (best == score)
            return best > 0 ? 1 : 0;

        seeds.Clear();
        seeds.AddRange(reverseSeeds);
        return -1;
    }

    // chainSeeds: the best chain of seeds; returns its first seed (with its score).
    private static int KmaChain(Span<KmaSeed> seeds, int queryLength, int templateLength, int gapOpen, out int mapQ)
    {
        const int U = KmaGapExtend, M = KmaMatch, MM = KmaMismatch;
        int W1 = gapOpen;

        static int Unaligned(int length)
        {
            int matches, mismatches;
            if (length == 2)
            {
                mismatches = 2;
                matches = 0;
            }
            else
            {
                mismatches = Math.Max(2, length / KmaK + (length % KmaK != 0 ? 1 : 0));
                matches = Math.Min(Math.Min(length - mismatches, KmaK), mismatches);
            }

            return matches * M + mismatches * MM;
        }

        int count = seeds.Length;
        int bestPosition = count - 1;
        int bestScore = 0;
        int secondScore = 0;
        for (int i = count - 1; i >= 0; i--)
        {
            ref var seed = ref seeds[i];
            int weight = seed.Weight * M;
            seed.Next = 0;
            int tEnd = seed.TemplateEnd, qEnd = seed.QueryEnd;

            int gap = Math.Min(templateLength - tEnd, queryLength - qEnd);
            int tail = Unaligned(gap);
            gap--;
            if (gap != 0)
                gap = gap * U + W1;
            else
                gap = W1;
            int score = weight + (tail < gap ? gap : tail);

            int limit = Math.Min(count, i + 128);
            for (int j = i + 1; j < limit; j++)
            {
                ref var other = ref seeds[j];
                if (qEnd < other.QueryStart)
                {
                    if (tEnd < other.TemplateStart)
                    {
                        int tGap = other.TemplateStart - tEnd;
                        int qGap = other.QueryStart - qEnd;
                        int g = Math.Abs(tGap - qGap);
                        if (g != 0)
                            g = (g - 1) * U + W1;
                        g += weight + other.Score + Unaligned(Math.Min(tGap, qGap));
                        if (score <= g)
                        {
                            score = g;
                            seed.Next = j;
                        }
                    }
                    else if (KmaK <= other.TemplateEnd - tEnd)
                    {
                        int g = other.QueryStart - qEnd;
                        if (g != 0)
                            g = (g - 1) * U + W1;
                        g += weight + other.Score - (other.TemplateStart - tEnd) * M;
                        if (score < g)
                        {
                            score = g;
                            seed.Next = j;
                        }
                    }
                }
                else if (KmaK <= other.QueryEnd - qEnd)
                {
                    int tStart = other.TemplateStart + qEnd - other.QueryStart;
                    if (tEnd < tStart)
                    {
                        int g = tStart - tEnd;
                        if (g != 0)
                            g = (g - 1) * U + W1;
                        g += weight + other.Score - (tStart - tEnd) * M;
                        if (score < g)
                        {
                            score = g;
                            seed.Next = j;
                        }
                    }
                }
            }

            if (seed.Next != 0)
                seed.Weight += seeds[seed.Next].Weight - KmaK + 1;
            else
                seed.Weight -= KmaK - 1;
            seed.Score = score;

            int lead = Math.Min(seed.TemplateStart, seed.QueryStart);
            int head = Unaligned(lead);
            lead--;
            if (0 < lead)
                lead = lead * U + W1;
            else if (lead == 0)
                lead = W1;
            else
                lead = 0;
            score += head < lead ? lead : head;

            if (bestScore <= score)
            {
                if (seed.Next != bestPosition)
                    secondScore = bestScore;
                bestScore = score;
                bestPosition = i;
            }
            else if (secondScore <= score && seed.Next != bestPosition)
            {
                secondScore = bestScore;
            }
        }

        mapQ = bestScore > 0
            ? (int)Math.Ceiling(40 * (1 - 1.0 * secondScore / bestScore) * Math.Min(1, seeds[bestPosition].Weight / 10.0)
                * Math.Log(bestScore))
            : 0;
        seeds[bestPosition].Score = bestScore;
        return bestPosition;
    }

    // NW / NW_band of nw.c. k: -2 free template and query start, -1 free template start, 0 global, 1 free template end
    // within the window, 2 free template and query end. band 0: full matrix. columns receives the alignment.
    private static KmaStat KmaNw(byte[] template, byte[] query, int k, int tStart, int tEnd, int qStart, int qEnd, int band,
        List<KmaColumn>? columns, int gapOpen)
    {
        const int U = KmaGapExtend, MM = KmaMismatch;
        int W1 = gapOpen;
        int templateLength = template.Length;
        int tLen = tEnd - tStart, qLen = qEnd - qStart;
        if (tLen < 0)
            tLen += templateLength;
        var stat = new KmaStat();

        if (tLen == 0 || qLen == 0)
        {
            if (tLen == qLen)
                return stat;
            if (tLen == 0)
            {
                stat.Length = stat.TemplateGaps = qLen;
                stat.Score = W1 + (qLen - 1) * U;
                for (int i = 0; columns is not null && i < qLen; i++)
                    columns.Add(new KmaColumn(KmaGap, (byte)'_', query[qStart + i]));
                return stat;
            }

            stat.Length = stat.QueryGaps = tLen;
            stat.Score = W1 + (tLen - 1) * U;
            if (columns is not null)
            {
                int position = (tEnd != 0 ? tEnd : templateLength) - tLen;
                for (int i = 0; i < tLen; i++)
                    columns.Add(new KmaColumn(template[((position + i) % templateLength + templateLength) % templateLength], (byte)'_', KmaGap));
            }

            return stat;
        }

        bool banded = band != 0;
        if ((band & 1) != 0)
            band++;
        int halfBand = band >> 1;
        int width = (banded ? band + 1 : qLen) + 1;
        var dA = new int[width + 1];
        var dB = new int[width + 1];
        var pA = new int[width + 1];
        var pB = new int[width + 1];
        var e = new byte[(long)(tLen + 1) * width + 1];
        int[] dCurrent = dA, dPrevious = dB, pCurrent = pA, pPrevious = pB;

        int minimum = (tLen + qLen) * (MM + U + W1);
        stat.Score = minimum;
        int row = tLen * width;
        int bqLen = width - 1;
        int centre = (tLen + qLen) >> 1;
        int bestRow = 0, bestColumn = 0;
        int sn;

        if (!banded)
        {
            if (0 < k)
            {
                for (int m = 0; m < tLen; m++)
                    e[m * width + qLen] = 0;
                if (k == 1)
                {
                    for (int n = qLen - 1; n >= 0; n--)
                    {
                        dPrevious[n] = W1 + (qLen - 1 - n) * U;
                        pPrevious[n] = minimum;
                        e[row + n] = 3;
                    }

                    e[row + qLen - 1] = 18;
                    e[row + qLen] = 0;
                    dPrevious[qLen] = 0;
                    pPrevious[qLen] = 0;
                }
                else
                {
                    for (int n = qLen; n >= 0; n--)
                    {
                        dPrevious[n] = 0;
                        pPrevious[n] = minimum;
                        e[row + n] = 0;
                    }
                }
            }
            else
            {
                for (int m = 0; m < tLen; m++)
                    e[m * width + qLen] = 5;
                e[row - 1] = 36;
                for (int n = qLen - 1; n >= 0; n--)
                {
                    dPrevious[n] = W1 + (qLen - 1 - n) * U;
                    pPrevious[n] = minimum;
                    e[row + n] = 3;
                }

                e[row + qLen - 1] = 18;
                e[row + qLen] = 0;
                dPrevious[qLen] = 0;
                pPrevious[qLen] = 0;
            }
        }
        else
        {
            sn = qLen - 1 - (centre - halfBand);
            if (k != 2)
            {
                for (int n = sn - 1; n >= 0; n--)
                {
                    dPrevious[n] = W1 + (sn - n - 1) * U;
                    pPrevious[n] = minimum;
                    e[row + n] = 3;
                }

                e[row + sn - 1] = 18;
                e[row + sn] = 0;
                dPrevious[sn] = 0;
                pPrevious[sn] = 0;
            }
            else
            {
                for (int n = sn; n >= 0; n--)
                {
                    dPrevious[n] = 0;
                    pPrevious[n] = minimum;
                    e[row + n] = 0;
                }
            }
        }

        row -= width;
        int en = 0;
        int templatePosition = tEnd - 1;
        for (int m = tLen - 1; m >= 0; m--, templatePosition--, centre--)
        {
            if (templatePosition < 0)
                templatePosition = templateLength - 1;
            byte t = template[templatePosition];
            int q = minimum;
            int queryPosition = 0;
            int first, last;
            if (!banded)
            {
                dCurrent[qLen] = 0 < k ? 0 : W1 + (tLen - 1 - m) * U;
                first = qLen - 1;
                last = 0;
                queryPosition = qLen - 1;
            }
            else
            {
                int sq = centre + halfBand;
                int eq = centre - halfBand;
                if (eq < 0)
                {
                    eq = 0;
                    en++;
                }
                else
                {
                    en = 0;
                }

                if (sq < qLen - 1)
                {
                    sn = bqLen - 1;
                    dCurrent[bqLen] = minimum;
                    e[row + bqLen] = 37;
                }
                else
                {
                    sq = qLen - 1;
                    sn = en + (qLen - eq);
                    dCurrent[sn] = 0 < k ? 0 : W1 + (tLen - 1 - m) * U;
                    e[row + sn] = (byte)(0 < k ? 0 : 37);
                    sn--;
                }

                first = sn;
                last = en + 1;
                queryPosition = sq;
            }

            for (int n = first; n >= last; n--, queryPosition--)
            {
                // The banded matrix is indexed by diagonal: "above" and "diagonal" move one column.
                int above = banded ? n - 1 : n;
                int diagonal = banded ? n : n + 1;
                byte flags = 0, direction;
                int gapQuery = dCurrent[n + 1] + W1;
                pCurrent[n] = dPrevious[above] + W1;
                if (gapQuery < pCurrent[n])
                {
                    dCurrent[n] = pCurrent[n];
                    direction = 4;
                }
                else
                {
                    dCurrent[n] = gapQuery;
                    direction = 2;
                }

                int extension = q + U;
                if (gapQuery < extension)
                {
                    gapQuery = extension;
                    if (dCurrent[n] <= extension)
                    {
                        dCurrent[n] = extension;
                        direction = 3;
                    }
                }
                else
                {
                    flags |= 16;
                }

                extension = pPrevious[above] + U;
                if (pCurrent[n] < extension)
                {
                    pCurrent[n] = extension;
                    if (dCurrent[n] <= extension)
                    {
                        dCurrent[n] = extension;
                        direction = 5;
                    }
                }
                else
                {
                    flags |= 32;
                }

                int substitution = dPrevious[diagonal] + KmaSubstitution(t, query[qStart + queryPosition]);
                if (dCurrent[n] <= substitution)
                {
                    dCurrent[n] = substitution;
                    flags |= 1;
                }
                else
                {
                    flags |= direction;
                }

                e[row + n] = flags;
                q = gapQuery;
            }

            if (banded)
            {
                int n = last - 1;
                byte flags = 0, direction;
                int gapQuery = dCurrent[n + 1] + W1;
                int extension = q + U;
                if (gapQuery < extension)
                {
                    gapQuery = extension;
                    direction = 3;
                }
                else
                {
                    direction = 2;
                    flags |= 16;
                }

                pCurrent[n] = minimum;
                dCurrent[n] = dPrevious[n] + KmaSubstitution(t, query[qStart + queryPosition]);
                if (gapQuery <= dCurrent[n])
                {
                    flags |= 1;
                }
                else
                {
                    dCurrent[n] = gapQuery;
                    flags |= direction;
                }

                e[row + n] = flags;
                if (centre - halfBand <= 0 && k < 0 && stat.Score < dCurrent[n])
                {
                    stat.Score = dCurrent[n];
                    bestRow = m;
                    bestColumn = n;
                }
            }
            else if (k < 0 && stat.Score < dCurrent[0])
            {
                stat.Score = dCurrent[0];
                bestRow = m;
            }

            row -= width;
            (dCurrent, dPrevious) = (dPrevious, dCurrent);
            (pCurrent, pPrevious) = (pPrevious, pCurrent);
        }

        // Start of the alignment.
        int column = bestColumn;
        int qIndex = 0;
        if (!banded)
        {
            column = 0;
            if (k < 0)
            {
                if (k == -2)
                {
                    for (int n = 0; n < qLen; n++)
                    {
                        if (stat.Score <= dPrevious[n])
                        {
                            stat.Score = dPrevious[n];
                            bestRow = 0;
                            column = n;
                        }
                    }
                }
            }
            else
            {
                stat.Score = dPrevious[0];
                bestRow = 0;
            }

            qIndex = column;
        }
        else
        {
            if (bestRow == 0)
            {
                column = en;
                stat.Score = dPrevious[en];
            }

            if (k == -2)
            {
                for (int n = en; n < bqLen; n++)
                {
                    if (stat.Score <= dPrevious[n])
                    {
                        stat.Score = dPrevious[n];
                        bestRow = 0;
                        column = n;
                        qIndex = n - en;
                    }
                }
            }
        }

        // Traceback. In the full matrix the column is the query position; in the banded one it is the diagonal.
        row = bestRow * width;
        int position2 = bestRow + tStart;
        int step = banded ? -1 : 0;
        while (e[row + column] != 0)
        {
            if (position2 >= templateLength)
                position2 -= templateLength;
            int code = e[row + column] & 7;
            if (code == 1)
            {
                if (columns is not null)
                {
                    byte a = template[position2], b = query[qStart + qIndex];
                    columns.Add(new KmaColumn(a, (byte)(a == b ? '|' : '_'), b));
                }

                stat.Match++;
                position2++;
                row += width;
                if (!banded)
                    column++;
                qIndex++;
            }
            else if (code >= 4)
            {
                while ((e[row + column] >> 4) == 0)
                {
                    columns?.Add(new KmaColumn(template[position2 % templateLength], (byte)'_', KmaGap));
                    position2++;
                    row += width;
                    column += step;
                    stat.Length++;
                    stat.QueryGaps++;
                }

                columns?.Add(new KmaColumn(template[position2 % templateLength], (byte)'_', KmaGap));
                stat.QueryGaps++;
                position2++;
                row += width;
                column += step;
            }
            else
            {
                while ((e[row + column] >> 3) == 0)
                {
                    columns?.Add(new KmaColumn(KmaGap, (byte)'_', query[qStart + qIndex]));
                    column++;
                    qIndex++;
                    stat.Length++;
                    stat.TemplateGaps++;
                }

                columns?.Add(new KmaColumn(KmaGap, (byte)'_', query[qStart + qIndex]));
                stat.TemplateGaps++;
                column++;
                qIndex++;
            }

            stat.Length++;
        }

        return stat;
    }

    // The substitution matrix of kma.c: an N scores 0.
    private static int KmaSubstitution(byte template, byte query)
    {
        if (template == 4 || query == 4)
            return 0;
        return template == query ? KmaMatch : KmaMismatch;
    }

    private static KmaStat KmaNwWindow(byte[] template, byte[] query, int k, int tStart, int tEnd, int qStart, int qEnd,
        List<KmaColumn>? columns, int gapOpen)
    {
        int tLen = tEnd - tStart, qLen = qEnd - qStart;
        int band = Math.Abs(tLen - qLen) + KmaBandwidth;
        return KmaNw(template, query, k, tStart, tEnd, qStart, qEnd, qLen <= band || tLen <= band ? 0 : band, columns, gapOpen);
    }

    // KMA_score (columns null, seeds possibly given by the anchor search) and KMA (columns given): seed, chain, and join
    // the chain with leading, inner and trailing alignments.
    // trimSeeds (-ts): the front of every chained seed is cut; a chain starting at the read's first base keeps that one.
    private static void KmaTrimSeeds(KmaSeed[] seeds, int first, int trim)
    {
        int i = seeds[first].QueryStart != 0 ? first : seeds[first].Next;
        bool more = i == first || i != 0;
        while (more)
        {
            int length = seeds[i].QueryEnd - seeds[i].QueryStart;
            int cut = length < trim ? length - 1 : trim; // at least one base remains
            seeds[i].TemplateStart += cut;
            seeds[i].QueryStart += cut;
            i = seeds[i].Next;
            more = i != 0;
        }
    }

    private static KmaStat KmaAlign(KmaTemplateIndex template, byte[] query, List<KmaSeed> seedList, List<KmaColumn>? columns,
        int seedTrim = 0, int gapOpen = KmaGapOpen)
    {
        if (seedList.Count == 0)
            KmaSeeds(template, query, 0, query.Length, columns is null ? KmaSeeding.Score : KmaSeeding.Align, seedList);
        if (seedList.Count == 0)
            return KmaStat.None;

        var seeds = seedList.ToArray();
        seedList.Clear();
        int tLen = template.Length, qLen = query.Length;
        int current = KmaChain(seeds, qLen, tLen, gapOpen, out int mapQ);
        if (seeds[current].Score < KmaK)
            return KmaStat.None;
        if (seedTrim > 0)
            KmaTrimSeeds(seeds, current, seedTrim);

        // Leading tail.
        var stat = new KmaStat
        {
            Position = seeds[current].TemplateStart - 1,
            MapQ = mapQ,
            QueryStart = seeds[current].QueryStart,
        };
        int firstColumn = columns?.Count ?? 0;
        {
            int tEnd = seeds[current].TemplateStart - 1, qEnd = seeds[current].QueryStart;
            if (qEnd != 0)
            {
                int tStart = 0, qStart = 0;
                if ((qEnd << 1) < tEnd || qEnd + KmaBandwidth < tEnd)
                    tStart = tEnd - (qEnd + Math.Min(qEnd, KmaBandwidth));
                else if ((tEnd << 1) < qEnd || tEnd + KmaBandwidth < qEnd)
                    qStart = qEnd - (tEnd + Math.Min(tEnd, KmaBandwidth));
                if (tEnd - tStart > 0 && qEnd - qStart > 0)
                {
                    var lead = columns is null ? null : new List<KmaColumn>();
                    var nw = KmaNwWindow(template.Sequence, query, -1 - (tStart == 0 ? 1 : 0), tStart, tEnd, qStart, qEnd, lead, gapOpen);
                    if (lead is not null)
                    {
                        int bias = 0;
                        if (tStart == 0)
                        {
                            while (bias < nw.Length && (lead[bias].Template == KmaGap || lead[bias].Query == KmaGap))
                            {
                                if (lead[bias].Template == KmaGap)
                                    nw.TemplateGaps--;
                                else
                                    nw.QueryGaps--;
                                bias++;
                            }

                            nw.Length -= bias;
                        }

                        columns!.AddRange(lead.GetRange(bias, nw.Length));
                    }

                    stat.Position -= nw.Length - nw.TemplateGaps;
                    stat.Score = nw.Score;
                    stat.Length = nw.Length;
                    stat.Match = nw.Match;
                    stat.TemplateGaps = nw.TemplateGaps;
                    stat.QueryGaps = nw.QueryGaps;
                }
            }
        }

        // The bases of the read before the alignment (the leading soft clip).
        for (int i = firstColumn; columns is not null && i < columns.Count; i++)
        {
            if (columns[i].Query != KmaGap)
                stat.QueryStart--;
        }

        // The seeds and the gaps between them.
        while (true)
        {
            var seed = seeds[current];
            for (int i = seed.QueryStart; i < seed.QueryEnd; i++)
            {
                columns?.Add(new KmaColumn(query[i], (byte)'|', query[i]));
                stat.Score += KmaSubstitution(query[i], query[i]);
                stat.Length++;
                stat.Match++;
            }

            if (seed.Next == 0)
                break;

            int qStart = seed.QueryEnd, tStart = seed.TemplateEnd - 1;
            current = seed.Next;
            if (seeds[current].QueryStart < qStart)
            {
                seeds[current].TemplateStart += qStart - seeds[current].QueryStart;
                seeds[current].QueryStart = qStart;
            }

            int tEnd = seeds[current].TemplateStart - 1;
            int tGap;
            if (tEnd < tStart)
            {
                if (tStart <= seeds[current].TemplateEnd)
                {
                    seeds[current].QueryStart += tStart - tEnd;
                    tEnd = tStart;
                    tGap = 0;
                }
                else
                {
                    tGap = tLen - tStart + tEnd; // circular joining
                }
            }
            else
            {
                tGap = tEnd - tStart;
            }

            int qEnd = seeds[current].QueryStart;
            if (tGap > qLen || qEnd - qStart > (qLen >> 1))
                return KmaStat.None;

            if (tGap > 0 || qEnd - qStart > 0)
            {
                int band = Math.Abs(tGap - qEnd + qStart) + KmaBandwidth;
                var nw = KmaNw(template.Sequence, query, 0, tStart, tEnd, qStart, qEnd,
                    qEnd - qStart <= band || tGap <= band ? 0 : band, columns, gapOpen);
                stat.Score += nw.Score;
                stat.Length += nw.Length;
                stat.Match += nw.Match;
                stat.TemplateGaps += nw.TemplateGaps;
                stat.QueryGaps += nw.QueryGaps;
            }
        }

        // Trailing tail.
        {
            int tStart = seeds[current].TemplateEnd - 1, qStart = seeds[current].QueryEnd;
            int tEnd = tLen, qEnd = qLen;
            if (((qLen - qStart) << 1) < tLen - tStart || qLen - qStart + KmaBandwidth < tLen - tStart)
            {
                int rest = qLen - qStart;
                tEnd = tStart + (rest + Math.Min(rest, KmaBandwidth));
            }
            else if (((tLen - tStart) << 1) < qLen - qStart || tLen - tStart + KmaBandwidth < qLen - qStart)
            {
                int rest = tLen - tStart;
                qEnd = qStart + (rest + Math.Min(rest, KmaBandwidth));
            }

            if (tEnd - tStart > 0 && qEnd - qStart > 0)
            {
                var tail = columns is null ? null : new List<KmaColumn>();
                var nw = KmaNwWindow(template.Sequence, query, 1 + (tEnd == tLen ? 1 : 0), tStart, tEnd, qStart, qEnd, tail, gapOpen);
                if (tail is not null)
                {
                    if (tEnd == tLen)
                    {
                        int bias = nw.Length - 1;
                        while (bias > 0 && (tail[bias].Template == KmaGap || tail[bias].Query == KmaGap))
                        {
                            if (tail[bias].Template == KmaGap)
                                nw.TemplateGaps--;
                            else
                                nw.QueryGaps--;
                            bias--;
                        }

                        nw.Length = bias + 1;
                    }

                    columns!.AddRange(tail.GetRange(0, nw.Length));
                }

                stat.Score += nw.Score;
                stat.Length += nw.Length;
                stat.Match += nw.Match;
                stat.TemplateGaps += nw.TemplateGaps;
                stat.QueryGaps += nw.QueryGaps;
            }
        }

        return stat;
    }
}
