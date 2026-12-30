using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Annotation;

// EPIGEN-CHROM-001 (audit R2-A3.6) — signal-side building blocks of `macs3 hmmratac` (MACS3 3.1.0):
//   PETrackI (Signal/PairedEndTrack.py: finalize, filter_dup, exclude, count_fraglengths, sample_percent_copy, pileup_bdg),
//   PileupV2.py (_pileup_sorted_unit_as_list, pileup_from_LR_hmmratac, pileup_PV), HMMR_EM.py, HMMR_Signal_Processing.py,
//   BedGraph.py (bedGraphTrackI: summary, apply_func, call_peaks, refine_peaks, extract_value_hmmr, cutoff_analysis), Region.py, PeakIO.py.
// MACS3 keeps positions as int32 and values as float32; the same single precision is kept here wherever MACS3 stores or computes
// in C float, so that the results equal the oracle value for value.
public static partial class EpigeneticsAnalyzer
{
    private static readonly StringComparer ChromosomeOrder = StringComparer.Ordinal; // Python sorts chromosome names as bytes

    #region Fragment track (PETrackI)

    private sealed class FragmentTrack
    {
        // chromosome -> (left[], right[]) sorted by (left, right)
        public Dictionary<string, (int[] Left, int[] Right)> Locations { get; } = new(ChromosomeOrder);

        // FRAG input (PETrackII): per chromosome the count and barcode of every fragment, same order as Locations; null for BEDPE (PETrackI).
        public Dictionary<string, int[]>? Counts { get; set; }

        public Dictionary<string, string[]>? Barcodes { get; set; }

        public long Length { get; set; }

        public long Total { get; set; }

        public float AverageTemplateLength { get; set; }

        public IEnumerable<string> SortedChromosomes => Locations.Keys.Order(ChromosomeOrder);
    }

    private static FragmentTrack BuildFragmentTrack(IEnumerable<ReadInterval> fragments)
    {
        var grouped = new Dictionary<string, List<(int L, int R)>>(ChromosomeOrder);
        long length = 0;
        foreach (ReadInterval f in fragments)
        {
            if (!grouped.TryGetValue(f.Chromosome, out List<(int L, int R)>? list))
            {
                grouped[f.Chromosome] = list = [];
            }

            list.Add((f.Start, f.End));
            length += f.End - f.Start;
        }

        var track = new FragmentTrack { Length = length };
        foreach (string chrom in grouped.Keys.Order(ChromosomeOrder))
        {
            List<(int L, int R)> list = grouped[chrom];
            list.Sort();
            track.Locations[chrom] = (list.Select(x => x.L).ToArray(), list.Select(x => x.R).ToArray());
        }

        FinalizeTrack(track);
        return track;
    }

    // PETrackI.finalize: drop empty chromosomes, recount, average_template_length = float(length) / total in single precision.
    private static void FinalizeTrack(FragmentTrack track)
    {
        track.Total = 0;
        foreach (string chrom in track.Locations.Keys.ToList())
        {
            int n = track.Locations[chrom].Left.Length;
            if (n == 0)
            {
                track.Locations.Remove(chrom);
                track.Counts?.Remove(chrom);
                track.Barcodes?.Remove(chrom);
                continue;
            }

            track.Total += track.Counts is null ? n : track.Counts[chrom].Sum(c => (long)c);
        }

        track.AverageTemplateLength = (float)track.Length / (float)track.Total;
    }

    // PETrackI.filter_dup(maxnum): at most maxnum fragments with identical (left, right).
    private static void FilterDuplicateFragments(FragmentTrack track, int maxnum)
    {
        long removedLength = 0;
        long total = 0;
        foreach (string chrom in track.Locations.Keys.ToList())
        {
            (int[] left, int[] right) = track.Locations[chrom];
            if (left.Length > 1)
            {
                var keepLeft = new List<int>(left.Length);
                var keepRight = new List<int>(left.Length);
                int n = 1;
                keepLeft.Add(left[0]);
                keepRight.Add(right[0]);
                for (int i = 1; i < left.Length; i++)
                {
                    if (left[i] != left[i - 1] || right[i] != right[i - 1])
                    {
                        n = 1;
                    }
                    else
                    {
                        n++;
                        if (n > maxnum)
                        {
                            removedLength += right[i] - left[i];
                            continue;
                        }
                    }

                    keepLeft.Add(left[i]);
                    keepRight.Add(right[i]);
                }

                track.Locations[chrom] = (keepLeft.ToArray(), keepRight.ToArray());
            }

            total += track.Locations[chrom].Left.Length;
        }

        track.Length -= removedLength;
        track.Total = total;
        track.AverageTemplateLength = (float)((double)track.Length / total);
    }

    // PETrackI.exclude(regions): the same two-pointer walk as MACS3, including that its loop never examines the last fragment
    // of a chromosome that has more than one (n_rl1 reaches zero before it is taken).
    private static void ExcludeFragments(FragmentTrack track, SortedDictionary<string, List<(int Start, int End)>> regions)
    {
        if (track.Counts is not null)
        {
            ExcludeFrag(track, regions);
            return;
        }

        foreach (string chrom in track.Locations.Keys.ToList())
        {
            if (!regions.TryGetValue(chrom, out List<(int Start, int End)>? regionList) || regionList.Count == 0)
            {
                continue;
            }

            (int[] left, int[] right) = track.Locations[chrom];
            int size = left.Length;
            var selected = new bool[size];
            Array.Fill(selected, true);
            int i = 0;
            int remainingFragments = size - 1;
            int remainingRegions = regionList.Count - 1;
            int regionIndex = 0;
            while (true)
            {
                (int rs, int re) = regionList[regionIndex];
                if (rs < right[i] && left[i] < re)
                {
                    remainingFragments--;
                    track.Length -= right[i] - left[i];
                    selected[i] = false;
                    if (remainingFragments > 0)
                    {
                        i++;
                        continue;
                    }

                    break;
                }

                if (right[i] < re)
                {
                    remainingFragments--;
                    if (remainingFragments > 0)
                    {
                        i++;
                    }
                    else
                    {
                        break;
                    }
                }
                else if (remainingRegions > 0)
                {
                    regionIndex++;
                    remainingRegions--;
                }
                else
                {
                    break;
                }
            }

            var keepLeft = new List<int>();
            var keepRight = new List<int>();
            for (int k = 0; k < size; k++)
            {
                if (selected[k])
                {
                    keepLeft.Add(left[k]);
                    keepRight.Add(right[k]);
                }
            }

            track.Locations[chrom] = (keepLeft.ToArray(), keepRight.ToArray());
        }

        FinalizeTrack(track);
    }

    // PETrackII.exclude: the regions are merged first; a fragment goes when the first region ending after its start begins before its end.
    private static void ExcludeFrag(FragmentTrack track, SortedDictionary<string, List<(int Start, int End)>> regions)
    {
        var merged = new SortedDictionary<string, List<(int Start, int End)>>(ChromosomeOrder);
        foreach ((string chrom, List<(int Start, int End)> list) in regions)
        {
            merged[chrom] = list.ToList();
        }

        MergeRegions(merged);
        foreach (string chrom in track.Locations.Keys.ToList())
        {
            if (!merged.TryGetValue(chrom, out List<(int Start, int End)>? regionList) || regionList.Count == 0)
            {
                continue;
            }

            (int[] left, int[] right) = track.Locations[chrom];
            int[] counts = track.Counts![chrom];
            string[] barcodes = track.Barcodes![chrom];
            var keepLeft = new List<int>();
            var keepRight = new List<int>();
            var keepCounts = new List<int>();
            var keepBarcodes = new List<string>();
            for (int i = 0; i < left.Length; i++)
            {
                // np.searchsorted(region_ends, start, side='right')
                int lo = 0;
                int hi = regionList.Count;
                while (lo < hi)
                {
                    int mid = (lo + hi) / 2;
                    if (regionList[mid].End <= left[i])
                    {
                        lo = mid + 1;
                    }
                    else
                    {
                        hi = mid;
                    }
                }

                bool overlaps = lo < regionList.Count && regionList[lo].Start < right[i];
                if (overlaps)
                {
                    track.Length -= (long)(right[i] - left[i]) * counts[i];
                    continue;
                }

                keepLeft.Add(left[i]);
                keepRight.Add(right[i]);
                keepCounts.Add(counts[i]);
                keepBarcodes.Add(barcodes[i]);
            }

            track.Locations[chrom] = (keepLeft.ToArray(), keepRight.ToArray());
            track.Counts[chrom] = keepCounts.ToArray();
            track.Barcodes[chrom] = keepBarcodes.ToArray();
        }

        FinalizeTrack(track);
    }

    // PETrackI.count_fraglengths
    private static SortedDictionary<int, long> CountFragmentLengths(FragmentTrack track)
    {
        var counts = new SortedDictionary<int, long>();
        foreach ((string chrom, (int[] left, int[] right)) in track.Locations)
        {
            for (int i = 0; i < left.Length; i++)
            {
                int size = right[i] - left[i];
                counts[size] = counts.GetValueOrDefault(size) + (track.Counts is null ? 1 : track.Counts[chrom][i]);
            }
        }

        return counts;
    }

    #endregion

    #region Signal track (bedGraphTrackI)

    // Per chromosome: breakpoints P (the end of each segment; the first starts at 0) and the value V of every segment.
    private sealed class SignalTrack
    {
        public Dictionary<string, (int[] P, float[] V)> Data { get; } = new(ChromosomeOrder);

        public float MaxValue { get; set; } = -10000000f;

        public float MinValue { get; set; } = 10000000f;

        public IEnumerable<string> SortedChromosomes => Data.Keys.Order(ChromosomeOrder);

        public void Set(string chrom, int[] p, float[] v)
        {
            Data[chrom] = (p, v);
            if (v.Length > 0)
            {
                MaxValue = Math.Max(MaxValue, v.Max());
                MinValue = Math.Min(MinValue, v.Min());
            }
        }
    }

    // pileup_bdg(baseline_value = 0): the unit-weight pileup of every chromosome (_pileup_sorted_unit_as_list).
    private static SignalTrack PileupFragments(FragmentTrack track)
    {
        var bdg = new SignalTrack();
        foreach (string chrom in track.SortedChromosomes)
        {
            (int[] left, int[] right) = track.Locations[chrom];
            if (track.Counts is { } counts)
            {
                (int[] wp, float[] wv) = WeightedSweepPileup(left, right, counts[chrom]);
                bdg.Set(chrom, wp, wv);
                continue;
            }

            int[] starts = left.ToArray();
            int[] ends = right.ToArray();
            Array.Sort(starts);
            Array.Sort(ends);
            (int[] p, float[] v) = SweepUnitPileup(starts, ends);
            bdg.Set(chrom, p, v);
        }

        return bdg;
    }

    // _pileup_sorted_weighted_as_list (PETrackII.pileup_bdg): count-weighted sweep in single precision; a position is emitted whenever
    // it differs from the previous one, equal neighbouring values extend the last segment.
    private static (int[] P, float[] V) WeightedSweepPileup(int[] left, int[] right, int[] counts)
    {
        int[] starts = left.ToArray();
        float[] startWeights = counts.Select(c => (float)c).ToArray();
        int[] order = Enumerable.Range(0, right.Length).ToArray();
        Array.Sort(order, (a, b) => right[a] != right[b] ? right[a].CompareTo(right[b]) : a.CompareTo(b));
        int[] ends = order.Select(i => right[i]).ToArray();
        float[] endWeights = order.Select(i => (float)counts[i]).ToArray();
        int ls = starts.Length;
        int le = ends.Length;
        var p = new int[ls + le];
        var v = new float[ls + le];
        int c = 0;
        int previousPosition = 0;
        float z = 0f;
        float previousZ = -10000f;
        int iStart = 0;
        int iEnd = 0;
        while (iStart < ls || iEnd < le)
        {
            int position;
            if (iStart < ls && (iEnd >= le || starts[iStart] < ends[iEnd]))
            {
                position = starts[iStart];
            }
            else if (iEnd < le && (iStart >= ls || ends[iEnd] < starts[iStart]))
            {
                position = ends[iEnd];
            }
            else
            {
                position = starts[iStart];
            }

            if (position != previousPosition)
            {
                float scaled = Math.Max(z * 1.0f, 0f);
                if (scaled == previousZ)
                {
                    p[c - 1] = position;
                }
                else
                {
                    p[c] = position;
                    v[c] = scaled;
                    c++;
                    previousZ = scaled;
                }

                previousPosition = position;
            }

            while (iStart < ls && starts[iStart] == position)
            {
                z += startWeights[iStart];
                iStart++;
            }

            while (iEnd < le && ends[iEnd] == position)
            {
                z -= endWeights[iEnd];
                iEnd++;
            }
        }

        return (p.AsSpan(0, c).ToArray(), v.AsSpan(0, c).ToArray());
    }

    private static (int[] P, float[] V) SweepUnitPileup(int[] starts, int[] ends)
    {
        int ls = starts.Length;
        int le = ends.Length;
        if (ls == 0 || le == 0)
        {
            throw new InvalidOperationException("length is 0");
        }

        var p = new int[ls + le];
        var v = new float[ls + le];
        int count = 0;
        int pileup = 0;
        int iStart = 0;
        int iEnd = 0;
        int previous = starts[0] < ends[0] ? starts[0] : ends[0];
        if (previous != 0)
        {
            p[count] = previous;
            v[count] = 0f;
            count++;
        }

        while (iStart < ls && iEnd < le)
        {
            if (starts[iStart] < ends[iEnd])
            {
                int position = starts[iStart];
                if (position != previous)
                {
                    p[count] = position;
                    v[count] = pileup * 1.0f;
                    count++;
                    previous = position;
                }

                pileup++;
                iStart++;
            }
            else if (starts[iStart] > ends[iEnd])
            {
                int position = ends[iEnd];
                if (position != previous)
                {
                    p[count] = position;
                    v[count] = pileup * 1.0f;
                    count++;
                    previous = position;
                }

                pileup--;
                iEnd++;
            }
            else
            {
                iStart++;
                iEnd++;
            }
        }

        for (; iEnd < le; iEnd++)
        {
            int position = ends[iEnd];
            if (position != previous)
            {
                p[count] = position;
                v[count] = pileup * 1.0f;
                count++;
                previous = position;
            }

            pileup--;
        }

        return (p.AsSpan(0, count).ToArray(), v.AsSpan(0, count).ToArray());
    }

    // pileup_from_LR_hmmratac + pileup_PV: weighted pileup where fragment (l, r) weighs mapping[r - l]; ties at one position are
    // added in ascending value order (numpy sorts the structured array by p, then by v).
    private static (int[] P, float[] V) WeightedPileup(int[] left, int[] right, Dictionary<int, float> mapping)
    {
        int n = left.Length;
        var entries = new (int P, float V)[2 * n];
        for (int i = 0; i < n; i++)
        {
            float weight = mapping[right[i] - left[i]];
            entries[2 * i] = (left[i], weight);
            entries[(2 * i) + 1] = (right[i], -1f * weight);
        }

        Array.Sort(entries, (a, b) => a.P != b.P ? a.P.CompareTo(b.P) : a.V.CompareTo(b.V));
        var p = new List<int>(entries.Length);
        var v = new List<float>(entries.Length);
        float z = 0f;
        float previousZ = -10000f;
        int s = 0;
        foreach ((int e, float value) in entries)
        {
            if (e != s)
            {
                if (z == previousZ)
                {
                    p[^1] = e;
                }
                else
                {
                    p.Add(e);
                    v.Add(z);
                    previousZ = z;
                }
            }

            z += value;
            s = e;
        }

        return (p.ToArray(), v.ToArray());
    }

    // bedGraphTrackI.summary(): (sum, length, mean) with MACS3's C float accumulation (each addition is rounded to single precision).
    private static (float Sum, long Length, float Mean) Summarize(SignalTrack track)
    {
        float sum = 0f;
        long length = 0;
        foreach (string chrom in track.Data.Keys)
        {
            (int[] p, float[] v) = track.Data[chrom];
            int previous = 0;
            for (int i = 0; i < p.Length; i++)
            {
                int run = p[i] - previous;
                sum = (float)((double)sum + ((double)v[i] * run));
                length += run;
                previous = p[i];
            }
        }

        return (sum, length, sum / length);
    }

    // apply_func(lambda x: x / mean): Python float division, stored back as float32.
    private static void DivideTrack(SignalTrack track, float divisor)
    {
        foreach ((int[] _, float[] v) in track.Data.Values)
        {
            for (int i = 0; i < v.Length; i++)
            {
                v[i] = (float)((double)v[i] / divisor);
            }
        }

        track.MaxValue = (float)((double)track.MaxValue / divisor);
        track.MinValue = (float)((double)track.MinValue / divisor);
    }

    #endregion

    #region Peaks and regions (PeakIO, Regions)

    private readonly record struct PeakEntry(string Chromosome, int Start, int End, int Summit, float Score);

    // bedGraphTrackI.__close_peak: the summit is the middle of the highest segment (the middle one of equal maxima).
    private static void ClosePeak(List<(int Start, int End, float Value)> content, List<PeakEntry> peaks, int minLength, string chrom)
    {
        int length = content[^1].End - content[0].Start;
        if (length < minLength)
        {
            return;
        }

        var summits = new List<int>();
        float summitValue = 0f;
        foreach ((int start, int end, float value) in content)
        {
            if (summitValue == 0f || summitValue < value)
            {
                summits = [(int)((end + start) / 2.0)];
                summitValue = value;
            }
            else if (summitValue == value)
            {
                summits.Add((int)((end + start) / 2.0));
            }
        }

        int summit = summits[(int)((summits.Count + 1) / 2.0) - 1];
        peaks.Add(new PeakEntry(chrom, content[0].Start, content[^1].End, summit, summitValue));
    }

    // bedGraphTrackI.call_peaks: runs above the cut-off, joined across gaps of at most max_gap, kept when long enough.
    private static List<PeakEntry> CallSignalPeaks(SignalTrack track, float cutoff, int minLength, int maxGap)
    {
        var peaks = new List<PeakEntry>();
        foreach (string chrom in track.SortedChromosomes)
        {
            (int[] ps, float[] vs) = track.Data[chrom];
            List<(int Start, int End, float Value)>? content = null;
            int x = 0;
            int previous = 0;
            while (x < ps.Length)
            {
                int p = ps[x];
                float v = vs[x];
                x++;
                if (v >= cutoff)
                {
                    content = [(previous, p, v)];
                    previous = p;
                    break;
                }

                previous = p;
            }

            for (int i = x; i < ps.Length; i++)
            {
                int p = ps[i];
                float v = vs[i];
                if (v < cutoff)
                {
                    previous = p;
                    continue;
                }

                if (previous - content![^1].End <= maxGap)
                {
                    content.Add((previous, p, v));
                }
                else
                {
                    ClosePeak(content, peaks, minLength, chrom);
                    content = [(previous, p, v)];
                }

                previous = p;
            }

            if (content is null || content.Count == 0)
            {
                continue;
            }

            ClosePeak(content, peaks, minLength, chrom);
        }

        return peaks;
    }

    // bedGraphTrackI.refine_peaks: peak boundaries and summit from the signal segments overlapping each region.
    private static List<PeakEntry> RefineSignalPeaks(SignalTrack track, IReadOnlyList<PeakEntry> regions)
    {
        var refined = new List<PeakEntry>();
        foreach (string chrom in regions.Select(r => r.Chromosome).Distinct().Order(ChromosomeOrder))
        {
            if (!track.Data.TryGetValue(chrom, out (int[] P, float[] V) data))
            {
                continue;
            }

            PeakEntry[] chromPeaks = regions.Where(r => r.Chromosome == chrom).OrderBy(r => r.Start).ToArray();
            (int[] ps, float[] vs) = data;
            var content = new List<(int Start, int End, float Value)>();
            int previous = 0;
            int index = 0;
            int p = ps[0];
            float v = vs[0];
            int peakIndex = 0;
            int peakStart = chromPeaks[0].Start;
            int peakEnd = chromPeaks[0].End;
            while (true)
            {
                if (p > peakStart && peakEnd > previous)
                {
                    int[] four = [p, peakStart, peakEnd, previous];
                    Array.Sort(four);
                    content.Add((four[1], four[2], v));
                    previous = p;
                    index++;
                    if (index >= ps.Length)
                    {
                        break;
                    }

                    p = ps[index];
                    v = vs[index];
                }
                else if (previous >= peakEnd)
                {
                    if (content.Count > 0)
                    {
                        ClosePeak(content, refined, 0, chrom);
                    }

                    content = [];
                    peakIndex++;
                    if (peakIndex >= chromPeaks.Length)
                    {
                        break;
                    }

                    peakStart = chromPeaks[peakIndex].Start;
                    peakEnd = chromPeaks[peakIndex].End;
                }
                else if (peakStart >= p)
                {
                    previous = p;
                    index++;
                    if (index >= ps.Length)
                    {
                        break;
                    }

                    p = ps[index];
                    v = vs[index];
                }
                else
                {
                    throw new InvalidOperationException($"no way here! prev position:{previous}; position:{p}; value:{v}; peak start:{peakStart}; peak end:{peakEnd}");
                }
            }

            if (content.Count > 0)
            {
                ClosePeak(content, refined, 0, chrom);
            }
        }

        return refined;
    }

    // bedGraphTrackI.cutoff_analysis: the report of peak count and length over np.arange(min, max, (max - min) / steps) cut-offs.
    private static string SignalCutoffAnalysis(SignalTrack track, int maxGap, int minLength, int steps, float minScore, float maxScore)
    {
        double minValue = Math.Max(minScore, (double)track.MinValue);
        double maxValue = Math.Min((double)track.MaxValue, maxScore);
        float step = (float)((maxValue - minValue) / steps);
        var cutoffs = new List<float>();
        double stepD = step;
        if (stepD > 0)
        {
            int count = (int)Math.Ceiling((maxValue - minValue) / stepD);
            double next = minValue + stepD;
            double delta = next - minValue;
            for (int i = 0; i < count; i++)
            {
                double value = i < 2 ? minValue + (i * stepD) : minValue + (i * delta);
                cutoffs.Add((float)(Math.Round(value * 1000.0, MidpointRounding.ToEven) / 1000.0));
            }
        }
        else
        {
            throw new InvalidOperationException("The cutoff analysis needs a signal range larger than zero.");
        }

        var peakCount = new long[cutoffs.Count];
        var peakLength = new long[cutoffs.Count];
        foreach (string chrom in track.SortedChromosomes)
        {
            (int[] pos, float[] score) = track.Data[chrom];
            for (int n = 0; n < cutoffs.Count; n++)
            {
                float cutoff = cutoffs[n];
                long totalLength = 0;
                long totalPeaks = 0;
                var above = new List<int>();
                for (int i = 0; i < score.Length; i++)
                {
                    if (score[i] > cutoff)
                    {
                        above.Add(i);
                    }
                }

                if (above.Count == 0)
                {
                    continue;
                }

                // numpy: pos_array[above - 1] wraps to the last position for index 0
                int peakStart = pos[above[0] == 0 ? pos.Length - 1 : above[0] - 1];
                int peakEnd = pos[above[0]];
                int contentStart = peakStart;
                int contentEnd = peakEnd;
                int lastPosition = peakEnd;
                for (int k = 1; k < above.Count; k++)
                {
                    int ts = pos[above[k] == 0 ? pos.Length - 1 : above[k] - 1];
                    int te = pos[above[k]];
                    if (ts - lastPosition <= maxGap)
                    {
                        contentEnd = te;
                    }
                    else
                    {
                        int length = contentEnd - contentStart;
                        if (length >= minLength)
                        {
                            totalLength += length;
                            totalPeaks++;
                        }

                        contentStart = ts;
                        contentEnd = te;
                    }

                    lastPosition = te;
                }

                int lastLength = contentEnd - contentStart;
                if (lastLength >= minLength)
                {
                    totalLength += lastLength;
                    totalPeaks++;
                }

                peakLength[n] += totalLength;
                peakCount[n] += totalPeaks;
            }
        }

        var report = new StringBuilder("score\tnpeaks\tlpeaks\tavelpeak\n");
        for (int n = cutoffs.Count - 1; n >= 0; n--)
        {
            if (peakCount[n] > 0)
            {
                report.Append(CultureInfo.InvariantCulture, $"{PythonFixed(cutoffs[n], 2)}\t{peakCount[n]}\t{peakLength[n]}\t{PythonFixed((double)peakLength[n] / peakCount[n], 2)}\n");
            }
        }

        return report.ToString();
    }

    // Regions.init_from_PeakIO / expand / merge_overlap: sorted (start, end) pairs per chromosome.
    private static SortedDictionary<string, List<(int Start, int End)>> RegionsOf(IEnumerable<(string Chromosome, int Start, int End)> peaks)
    {
        var regions = new SortedDictionary<string, List<(int Start, int End)>>(ChromosomeOrder);
        foreach ((string chrom, int start, int end) in peaks)
        {
            if (!regions.TryGetValue(chrom, out List<(int Start, int End)>? list))
            {
                regions[chrom] = list = [];
            }

            list.Add((start, end));
        }

        foreach (List<(int Start, int End)> list in regions.Values)
        {
            list.Sort();
        }

        return regions;
    }

    private static void ExpandRegions(SortedDictionary<string, List<(int Start, int End)>> regions, int flanking)
    {
        foreach (List<(int Start, int End)> list in regions.Values)
        {
            for (int i = 0; i < list.Count; i++)
            {
                list[i] = (Math.Max(0, list[i].Start - flanking), list[i].End + flanking);
            }

            list.Sort();
        }
    }

    // Regions.merge_overlap: a region starting at or before the end of the previous one extends it to its own end (MACS3 does not take the maximum).
    private static void MergeRegions(SortedDictionary<string, List<(int Start, int End)>> regions)
    {
        foreach (string chrom in regions.Keys.ToList())
        {
            var merged = new List<(int Start, int End)>();
            (int Start, int End)? previous = null;
            foreach ((int Start, int End) region in regions[chrom])
            {
                if (previous is null)
                {
                    previous = region;
                    continue;
                }

                if (region.Start <= previous.Value.End)
                {
                    previous = (previous.Value.Start, region.End);
                }
                else
                {
                    merged.Add(previous.Value);
                    previous = region;
                }
            }

            if (previous is not null)
            {
                merged.Add(previous.Value);
            }

            regions[chrom] = merged;
        }
    }

    // Regions.pop(n): the first n regions in chromosome order.
    private static SortedDictionary<string, List<(int Start, int End)>> PopRegions(SortedDictionary<string, List<(int Start, int End)>> regions, int n)
    {
        var taken = new SortedDictionary<string, List<(int Start, int End)>>(ChromosomeOrder);
        int remaining = n;
        foreach (string chrom in regions.Keys.ToList())
        {
            List<(int Start, int End)> list = regions[chrom];
            int count = Math.Min(remaining, list.Count);
            taken[chrom] = list.GetRange(0, count);
            list.RemoveRange(0, count);
            if (list.Count == 0)
            {
                regions.Remove(chrom);
            }

            remaining -= count;
            if (remaining == 0)
            {
                break;
            }
        }

        return taken;
    }

    // Python's '%.Nf': the exact binary value rounded half-to-even (.NET 10 `F` does the same, F177; the helper does not depend on the runtime).
    private static string PythonFixed(double value, int decimals)
    {
        if (double.IsNaN(value) || double.IsInfinity(value))
        {
            return value.ToString(CultureInfo.InvariantCulture);
        }

        long bits = BitConverter.DoubleToInt64Bits(value);
        bool negative = bits < 0;
        int exponent = (int)((bits >> 52) & 0x7ff);
        long fraction = bits & 0xfffffffffffffL;
        if (exponent == 0)
        {
            exponent = 1;
        }
        else
        {
            fraction |= 1L << 52;
        }

        exponent -= 1075;
        System.Numerics.BigInteger numerator = fraction;
        System.Numerics.BigInteger denominator = System.Numerics.BigInteger.One;
        if (exponent >= 0)
        {
            numerator <<= exponent;
        }
        else
        {
            denominator <<= -exponent;
        }

        numerator *= System.Numerics.BigInteger.Pow(10, decimals);
        System.Numerics.BigInteger quotient = System.Numerics.BigInteger.DivRem(numerator, denominator, out System.Numerics.BigInteger remainder);
        int comparison = (remainder * 2).CompareTo(denominator);
        if (comparison > 0 || (comparison == 0 && !quotient.IsEven))
        {
            quotient += 1;
        }

        string digits = quotient.ToString(CultureInfo.InvariantCulture).PadLeft(decimals + 1, '0');
        string text = decimals == 0 ? digits : digits[..^decimals] + "." + digits[^decimals..];
        return negative ? "-" + text : text;
    }

    private static int CountRegions(SortedDictionary<string, List<(int Start, int End)>> regions) => regions.Values.Sum(list => list.Count);

    #endregion
}
