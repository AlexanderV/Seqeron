using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Annotation;

// EPIGEN-CHROM-001 — the remaining `macs3 callpeak` modes (MACS3 3.1.0): --call-summits (CallPeakUnit.__close_peak_with_subpeaks with
// SignalProcessing.maxima / enforce_peakyness), --broad (CallPeakUnit.call_broadpeaks, BroadPeakIO), --cutoff-analysis
// (CallPeakUnit.__pre_computes) and --down-sample --seed (FWTrack / PETrackI.sample_percent over numpy's RandomState).
public static partial class EpigeneticsAnalyzer
{
    // One above-cut-off segment of a region: [Start, End) with the treatment pileup, the lambda and its index in the track.
    private readonly record struct RegionSegment(int Start, int End, float Treat, float Lambda, int Index);

    #region Narrow regions and sub-peaks

    // __close_peak_region: the region of above-cut-off segments is one peak (summit at the lower middle of the maximum-pileup
    // segments) or, with --call-summits, one peak per sub-peak summit.
    private static void CloseNarrowRegion(
        List<CalledPeak> peaks, string chromosome, List<RegionSegment> content, float[] pScore, Dictionary<float, float> qTable,
        int minLength, bool callSummits)
    {
        int peakStart = content[0].Start;
        int peakEnd = content[^1].End;
        if (peakEnd - peakStart < minLength)
            return;

        CalledPeak Make(int summit, RegionSegment segment) => new(
            chromosome, peakStart, peakEnd, summit, segment.Treat,
            (float)((segment.Treat + 1.0) / (segment.Lambda + 1.0)),
            pScore[segment.Index], qTable[pScore[segment.Index]]);

        if (callSummits && SubpeakSummits(content, minLength) is { } summits)
        {
            foreach (var (position, segment) in summits)
                peaks.Add(Make(position, segment));
            return;
        }

        var tied = new List<RegionSegment>();
        float maximum = 0;
        foreach (var segment in content)
        {
            if (maximum == 0 || maximum < segment.Treat)
            {
                tied.Clear();
                tied.Add(segment);
                maximum = segment.Treat;
            }
            else if (maximum == segment.Treat)
            {
                tied.Add(segment);
            }
        }
        var summitSegment = tied[(tied.Count + 1) / 2 - 1];
        peaks.Add(Make((int)(((long)summitSegment.Start + summitSegment.End) / 2), summitSegment));
    }

    // PeakIO.write_to_narrowPeak numbering: consecutive peaks with one end are the sub-peaks of one region (letters a, b, …).
    private static List<CalledPeak> NumberNarrowPeaks(IEnumerable<CalledPeak> peaks)
    {
        var list = peaks.ToList();
        var numbered = new List<CalledPeak>(list.Count);
        int number = 0;
        for (int i = 0; i < list.Count;)
        {
            number++;
            int j = i + 1;
            while (j < list.Count && list[j].Chromosome == list[i].Chromosome && list[j].End == list[i].End)
                j++;
            for (int k = i; k < j; k++)
                numbered.Add(list[k] with { PeakNumber = number, SubpeakLetters = j - i > 1 ? SubpeakLetters(k - i) : "" });
            i = j;
        }
        return numbered;
    }

    // subpeak_letters: a, b, …, z, ba, bb, … (the recursion of PeakIO).
    private static string SubpeakLetters(int index) =>
        index < 26 ? ((char)('a' + index)).ToString() : SubpeakLetters(index / 26) + (char)('a' + index % 26);

    // __close_peak_with_subpeaks: the pileup of the region (zero in the gaps between its segments, 10 bp of padding each side) is
    // smoothed with a Savitzky-Golay filter of the minimum peak length; its maxima are the summits; "peaky" ones (a region of
    // >= 50 bp and >= 6 distinct values above the higher neighbouring minimum + its square root) are kept. null = MACS3's fall-back to
    // the single summit (no maximum survived).
    private static List<(int Position, RegionSegment Segment)>? SubpeakSummits(List<RegionSegment> content, int smoothLength)
    {
        int peakStart = content[0].Start;
        int peakEnd = content[^1].End;
        int peakLength = peakEnd - peakStart;
        int start = Math.Max(peakStart - 10, 0);
        int end = peakEnd + 10;
        int startBoundary = peakStart - start;

        var data = new float[end - start];
        var index = new int[end - start];
        Array.Fill(index, -1);
        for (int j = 0; j < content.Count; j++)
        {
            for (int x = content[j].Start - start; x < content[j].End - start; x++)
            {
                data[x] = content[j].Treat;
                index[x] = j;
            }
        }

        var offsets = SmoothedMaxima(data, smoothLength);
        if (offsets.Length == 0)
            return null;

        // remove the maxima that fall into the padding (np.searchsorted, side = left)
        int from = SortedSearch.LowerBound<int>(offsets, startBoundary);
        int to = SortedSearch.LowerBound<int>(offsets, peakLength + startBoundary);
        offsets = offsets[from..to];
        offsets = EnforcePeakiness(data, offsets);
        if (offsets.Length == 0)
            return null;

        // a smoothed maximum may fall into a below-cut-off gap: it has no segment and is dropped
        var result = new List<(int, RegionSegment)>(offsets.Length);
        foreach (int offset in offsets)
        {
            if (index[offset] >= 0)
                result.Add((start + offset, content[index[offset]]));
        }
        return result.Count == 0 ? null : result;
    }

    // SignalProcessing.maxima: first derivative of a 2nd-order Savitzky-Golay filter over a window of (size // 2 * 2 + 1) points,
    // rounded to 16 decimals; a maximum is every index after which the sign of the derivative drops (+ → 0, 0 → −, + → −).
    // The padded ends are mirrored in float32 (as numpy computes them); the convolution is double.
    private static int[] SmoothedMaxima(float[] signal, int windowSize)
    {
        windowSize = windowSize / 2 * 2 + 1;
        int half = (windowSize - 1) / 2;
        int n = signal.Length;
        if (n <= half)
            return Array.Empty<int>();

        var padded = new double[n + 2 * half];
        for (int i = 0; i < half; i++)
            padded[i] = signal[0] - MathF.Abs(signal[half - i] - signal[0]);
        for (int i = 0; i < n; i++)
            padded[half + i] = signal[i];
        for (int i = 0; i < half; i++)
            padded[half + n + i] = signal[n - 1] + MathF.Abs(signal[n - 2 - i] - signal[n - 1]);

        // First-derivative weights of the 2nd-order fit (numpy.linalg.pinv([[1, k, k^2]])[1] = k / Σ k²), from the canonical solver.
        double[] weight = StatisticsHelper.SavitzkyGolayWeights(half, half, 2, 1);

        var sign = new sbyte[n];
        for (int j = 0; j < n; j++)
        {
            double sum = 0;
            for (int i = 0; i < windowSize; i++)
                sum += weight[i] * padded[j + i];
            double rounded = Math.Round(sum * 1e16, MidpointRounding.ToEven) / 1e16;
            sign[j] = (sbyte)Math.Sign(rounded);
        }

        var maxima = new List<int>();
        for (int j = 0; j + 1 < n; j++)
        {
            if (sign[j + 1] - sign[j] <= -1)
                maxima.Add(j);
        }
        return maxima.ToArray();
    }

    // SignalProcessing.enforce_peakyness (+ internal_minima, is_valid_peak, hard_clip, too_flat), single precision as in MACS3.
    private static int[] EnforcePeakiness(float[] signal, int[] maxima)
    {
        int n = maxima.Length - 1;
        if (n < 1)
            return maxima;

        var minima = new int[n];
        for (int i = 0; i < n; i++)
        {
            int low = maxima[i];
            float minimum = signal[low];
            for (int x = maxima[i] + 1; x < maxima[i + 1]; x++)
            {
                if (signal[x] < minimum)
                {
                    minimum = signal[x];
                    low = x;
                }
            }
            minima[i] = low;
        }

        var kept = new List<int>();
        static float Threshold(float value) => value + (float)Math.Sqrt(value);

        float threshold = Threshold(signal[minima[0]]);
        if (IsValidPeak(Shifted(signal, 0, minima[0], threshold), maxima[0]))
            kept.Add(maxima[0]);
        for (int i = 0; i < n - 1; i++)
        {
            threshold = Threshold(Math.Max(signal[minima[i]], signal[minima[i + 1]]));
            if (IsValidPeak(Shifted(signal, minima[i], minima[i + 1], threshold), maxima[i + 1] - minima[i]))
                kept.Add(maxima[i + 1]);
        }
        threshold = Threshold(signal[minima[^1]]);
        if (IsValidPeak(Shifted(signal, minima[^1], signal.Length, threshold), maxima[^1] - minima[^1]))
            kept.Add(maxima[^1]);
        return kept.ToArray();
    }

    private static float[] Shifted(float[] signal, int from, int to, float threshold)
    {
        var result = new float[to - from];
        for (int i = 0; i < result.Length; i++)
            result[i] = signal[from + i] - threshold;
        return result;
    }

    // hard_clip (the non-negative stretch around the maximum) must be >= 50 long with >= 6 distinct values.
    private static bool IsValidPeak(float[] signal, int maximum)
    {
        int left = maximum, right = maximum + 1;
        while (left > 0 && signal[left - 1] >= 0)
            left--;
        while (right < signal.Length && signal[right] >= 0)
            right++;
        if (right - left < 50)
            return false;
        var distinct = new HashSet<float>();
        for (int i = left; i < right; i++)
            distinct.Add(signal[i]);
        return distinct.Count >= 6;
    }

    #endregion

    #region Broad regions

    // call_broadpeaks: strong (level 1, cut-off at the -q/-p value, gaps <= max-gap) and weak (level 2, --broad-cutoff, gaps <= 4 x
    // max-gap) regions are called by the same rule as narrow peaks; every weak region becomes one broad region whose gappedPeak blocks
    // are the strong regions inside it.
    private static List<BroadPeak> CallBroadRegions(
        List<(string Chromosome, int[] Ends, float[] Treat, float[] Lambda)> tracks, List<float[]> pScores, Dictionary<float, float> qTable,
        bool useP, float strongCutoff, float weakCutoff, int minLength, int maxGap, double foldEnrichmentCutoff)
    {
        var broad = new List<BroadPeak>();
        for (int c = 0; c < tracks.Count; c++)
        {
            var (chromosome, ends, treat, lambda) = tracks[c];
            var p = pScores[c];
            var score = new float[p.Length];
            for (int i = 0; i < score.Length; i++)
                score[i] = useP ? p[i] : qTable[p[i]];

            var strong = BroadLevel(chromosome, ends, treat, lambda, p, qTable, score, strongCutoff, maxGap, minLength);
            if (strong.Count == 0)
                continue;
            var weak = BroadLevel(chromosome, ends, treat, lambda, p, qTable, score, weakCutoff, maxGap * 4, minLength);

            // link: every weak region takes the strong regions inside it (a strong region outside every weak one stalls the walk, as in MACS3)
            int next = 0;
            var inside = new List<BroadRegion>();
            for (int w = 0; w < weak.Count; w++)
            {
                bool exhausted = false;
                while (true)
                {
                    var one = strong[next];
                    if (weak[w].Start <= one.Start && one.End <= weak[w].End)
                    {
                        inside.Add(one);
                        if (++next == strong.Count)
                        {
                            exhausted = true;
                            break;
                        }
                    }
                    else
                    {
                        broad.Add(ToBroadPeak(chromosome, weak[w], inside));
                        inside = new List<BroadRegion>();
                        break;
                    }
                }
                if (exhausted)
                {
                    broad.Add(ToBroadPeak(chromosome, weak[w], inside));
                    inside = new List<BroadRegion>();
                    for (int rest = w + 1; rest < weak.Count; rest++)
                        broad.Add(ToBroadPeak(chromosome, weak[rest], inside));
                    break;
                }
            }
        }

        // BroadPeakIO.filter_fc compares the float32 fold change with the cut-off as a double
        return broad
            .Where(b => b.FoldEnrichment >= foldEnrichmentCutoff)
            .Select((b, i) => b with { PeakNumber = i + 1 })
            .ToList();
    }

    // A level-1/level-2 region with the means of its segments, weighted by their length.
    private readonly record struct BroadRegion(int Start, int End, float Pileup, float PScore, float QScore, float FoldChange);

    // __chrom_call_broadpeak_using_certain_criteria for one cut-off.
    private static List<BroadRegion> BroadLevel(
        string chromosome, int[] ends, float[] treat, float[] lambda, float[] p, Dictionary<float, float> qTable, float[] score,
        float cutoff, int maxGap, int minLength)
    {
        _ = chromosome;
        var regions = new List<BroadRegion>();
        var content = new List<RegionSegment>();
        int last = 0;

        void Close()
        {
            if (content.Count == 0 || content[^1].End - content[0].Start < minLength)
                return;
            double pileup = 0, pScore = 0, qScore = 0, fold = 0;
            int length = 0;
            foreach (var segment in content)
            {
                int width = segment.End - segment.Start;
                float q = qTable[p[segment.Index]];
                float fc = (segment.Treat + 1f) / (segment.Lambda + 1f);
                pileup = (double)segment.Treat * width + pileup;
                pScore = (double)p[segment.Index] * width + pScore;
                qScore = (double)q * width + qScore;
                fold = (double)fc * width + fold;
                length += width;
            }
            regions.Add(new BroadRegion(
                content[0].Start, content[^1].End, (float)(pileup / length), (float)(pScore / length), (float)(qScore / length), (float)(fold / length)));
        }

        for (int i = 0; i < score.Length; i++)
        {
            if (!(score[i] > cutoff))
                continue;
            var segment = new RegionSegment(i > 0 ? ends[i - 1] : 0, ends[i], treat[i], lambda[i], i);
            if (content.Count > 0 && segment.Start - last > maxGap)
            {
                Close();
                content = new List<RegionSegment>();
            }
            content.Add(segment);
            last = segment.End;
        }
        Close();
        return regions;
    }

    // __add_broadpeak: the strong regions are the blocks; a 1-bp block anchors an end that the strong regions do not reach.
    private static BroadPeak ToBroadPeak(string chromosome, BroadRegion weak, List<BroadRegion> strong)
    {
        int start = weak.Start, end = weak.End;
        var sizes = new List<int>();
        var starts = new List<int>();
        int thickStart, thickEnd;
        if (strong.Count == 0)
        {
            thickStart = start;
            thickEnd = end;
            sizes.AddRange([1, 1]);
            starts.AddRange([0, end - start - 1]);
        }
        else
        {
            thickStart = strong[0].Start;
            thickEnd = strong[^1].End;
            foreach (var one in strong)
            {
                sizes.Add(one.End - one.Start);
                starts.Add(one.Start - start);
            }
            if (thickStart != start)
            {
                thickStart = start;
                sizes.Insert(0, 1);
                starts.Insert(0, 0);
            }
            if (thickEnd != end)
            {
                thickEnd = end;
                sizes.Add(1);
                starts.Add(end - start - 1);
            }
        }
        return new BroadPeak(chromosome, start, end, weak.Pileup, weak.FoldChange, weak.PScore, weak.QScore, thickStart, thickEnd, sizes, starts);
    }

    #endregion

    #region Cut-off analysis

    // __pre_computes: the −log10 p cut-offs 0.3, 0.6, … 9.9 (round(x, 5), float32), listed from the highest.
    private static readonly float[] CutoffAnalysisScores = Enumerable.Range(0, 33)
        .Select(i => (float)Math.Round(0.3 + i * 0.3, 5))
        .Reverse()
        .ToArray();

    // For every cut-off the regions that narrow-peak calling would report (p-score above it, gaps <= max-gap, length >= min-length),
    // summed over the chromosomes. MACS3 takes the start of a region at track index 0 from the last position (numpy index −1).
    private static CutoffAnalysisRow[] AnalyseCutoffs(
        List<int[]> ends, List<float[]> pScores, Dictionary<float, float> qTable, int maxGap, int minLength)
    {
        var rows = new List<CutoffAnalysisRow>();
        foreach (float cutoff in CutoffAnalysisScores)
        {
            long totalLength = 0, totalPeaks = 0;
            for (int c = 0; c < ends.Count; c++)
            {
                var e = ends[c];
                var p = pScores[c];
                int StartOf(int i) => i > 0 ? e[i - 1] : e[^1];

                bool open = false;
                int regionStart = 0, regionEnd = 0, last = 0;
                void Close()
                {
                    int length = regionEnd - regionStart;
                    if (length >= minLength)
                    {
                        totalLength += length;
                        totalPeaks++;
                    }
                }

                for (int i = 0; i < p.Length; i++)
                {
                    if (!(p[i] > cutoff))
                        continue;
                    int s = StartOf(i);
                    if (!open)
                    {
                        open = true;
                        regionStart = s;
                    }
                    else if (s - last > maxGap)
                    {
                        Close();
                        regionStart = s;
                    }
                    regionEnd = e[i];
                    last = e[i];
                }
                if (open)
                    Close();
            }

            if (totalPeaks > 0)
                rows.Add(new CutoffAnalysisRow(Math.Round(0.0 + cutoff, 5), qTable[cutoff], totalPeaks, totalLength, (double)totalLength / totalPeaks));
        }
        return rows.ToArray();
    }

    #endregion

    #region Down-sampling

    // callpeak --down-sample: with a control, the larger library is sampled down to the smaller one (PE: the control count is doubled
    // first, as MACS3 compares 2 x control fragments; a control that is sampled up gets zero-length fragments, as numpy resize pads).
    private static void DownSampleLibraries(
        Dictionary<string, TagSet> treat, Dictionary<string, TagSet> control, long treatTotal, long controlTotal, PeakCallingOptions o)
    {
        long controlReads = o.PairedEnd ? controlTotal * 2 : controlTotal;
        if (treatTotal > controlReads)
            SampleTags(treat, controlReads, treatTotal, o);
        else if (controlReads > treatTotal)
            SampleTags(control, treatTotal, controlTotal, o);
    }

    // FWTrack.sample_percent / PETrackI.sample_percent via sample_num: per chromosome (ordinal order) and strand, shuffle with numpy's
    // RandomState, keep int(round(n × percent, 5)) and restore the order. The single-end reference seeds np.random.seed(seed);
    // the paired-end one RandomState(MT19937(SeedSequence(seed))).
    private static void SampleTags(Dictionary<string, TagSet> tags, long sampleSize, long total, PeakCallingOptions o)
    {
        double percent = (float)sampleSize / (float)total;
        SampleTagsByFraction(tags, percent, o.Seed ?? Random.Shared.Next(), o.PairedEnd);
    }

    // sample_percent with the fraction already fixed (a float32 in MACS3): per chromosome (ordinal order), the single-end reference seeds
    // np.random.seed(seed), the paired-end one RandomState(MT19937(SeedSequence(seed))).
    private static void SampleTagsByFraction(Dictionary<string, TagSet> tags, double percent, int seed, bool pairedEnd)
    {
        var rng = pairedEnd
            ? NumPyRandom.RandomState(new NumPySeedSequence(seed))
            : NumPyRandom.RandomState((uint)seed);

        foreach (string chromosome in tags.Keys.Order(StringComparer.Ordinal).ToList())
        {
            var t = tags[chromosome];
            if (pairedEnd)
            {
                var pairs = t.Plus.Zip(t.Minus).ToArray();
                int keep = (int)StatisticsHelper.PythonRoundFiveDecimals(pairs.Length * percent);
                rng.Shuffle(pairs);
                Array.Resize(ref pairs, keep);
                Array.Sort(pairs);
                tags[chromosome] = new TagSet(pairs.Select(x => x.First).ToArray(), pairs.Select(x => x.Second).ToArray());
            }
            else
            {
                tags[chromosome] = new TagSet(SampleStrand(t.Plus, percent, rng), SampleStrand(t.Minus, percent, rng));
            }
        }
    }

    private static int[] SampleStrand(int[] positions, double percent, NumPyRandom rng)
    {
        var copy = (int[])positions.Clone();
        int keep = (int)StatisticsHelper.PythonRoundFiveDecimals(copy.Length * percent);
        rng.Shuffle(copy);
        Array.Resize(ref copy, keep);
        Array.Sort(copy);
        return copy;
    }

    #endregion
}
