namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    private sealed partial class MusketCorrector
    {
        /// <summary>
        /// Musket <c>isTrimmable</c> (voting.cpp): the longest run of consecutive trusted k-mers (first longest wins,
        /// run length compared in k-mers) of <paramref name="read"/>, extended by k to bases; returns true, with the kept
        /// <paramref name="start"/> and <paramref name="length"/>, when at most <paramref name="maxTrim"/> bases are removed.
        /// </summary>
        public bool TryTrim(string read, int maxTrim, out int start, out int length)
        {
            start = 0;
            length = read.Length;
            string seq = FoldToAcgt(read);
            int bestLeft = 0, bestRight = -1, left = -1, right = -1;
            bool inRun = false;
            for (int pos = 0; pos <= seq.Length - _k; pos++)
            {
                if (IsTrusted(seq.AsSpan(pos, _k)))
                {
                    if (!inRun)
                    {
                        inRun = true;
                        left = right = pos;
                    }
                    else
                    {
                        right++;
                    }
                }
                else
                {
                    if (left >= 0 && right - left > bestRight - bestLeft)
                    {
                        bestLeft = left;
                        bestRight = right;
                    }

                    left = right = -1;
                    inRun = false;
                }
            }

            if (inRun && left >= 0 && right - left > bestRight - bestLeft)
            {
                bestLeft = left;
                bestRight = right;
            }

            if (bestRight < bestLeft)
            {
                return false;
            }

            int end = bestRight + _k;
            if (seq.Length - (end - bestLeft) > maxTrim)
            {
                return false;
            }

            start = bestLeft;
            length = end - bestLeft;
            return true;
        }
    }

    /// <summary>
    /// Musket main loop with <c>-multik</c> and/or <c>-maxtrim</c> (main.cpp: per read, <c>ParaCorrect</c> for each k-mer size
    /// in turn until one reports the read error-free, then <c>isTrimmable</c> with the first size's spectrum when the read is
    /// not error-free and <c>maxTrim &gt; 0</c>).
    /// </summary>
    private static IReadOnlyList<string> ErrorCorrectMultiKTrim(
        IReadOnlyList<string> reads, int kmerSize, int? minKmerFrequency, ErrorCorrectionOptions options)
    {
        IReadOnlyList<int>? multi = options.MultiKmerSizes;
        List<int> sizes;
        if (multi is null)
        {
            sizes = [kmerSize];
        }
        else
        {
            if (multi.Count == 0)
            {
                throw new ArgumentException("MultiKmerSizes must not be empty.", nameof(options));
            }

            sizes = multi.Distinct().ToList();
            foreach (int k in sizes)
            {
                ArgumentOutOfRangeException.ThrowIfLessThan(k, 1);
            }
        }

        var correctors = new List<MusketCorrector>(sizes.Count);
        foreach (int k in sizes)
        {
            Dictionary<string, int> spectrum = BuildKmerSpectrum(reads, k, options.CountReverseComplement, options.VerbatimMusket11);
            // Musket multik mode: every watershed is -1 (estimated per k-mer size).
            int cutoff = multi is null && minKmerFrequency is { } explicitCutoff
                ? explicitCutoff
                : EstimateKmerCutoff(BuildMultiplicityHistogram(spectrum, options.CountReverseComplement));
            correctors.Add(new MusketCorrector(spectrum, k, cutoff, options, LongestRead(reads)));
        }

        var corrected = new string[reads.Count];
        for (int i = 0; i < reads.Count; i++)
        {
            string read = reads[i];
            if (options.VerbatimMusket11 && read.Length > MusketMaxReadLength)
            {
                corrected[i] = Infrastructure.SequenceCase.ToUpperAscii(read);
                continue;
            }

            bool errorFree = false;
            foreach (MusketCorrector corrector in correctors)
            {
                read = corrector.Correct(read, out errorFree);
                if (errorFree)
                {
                    break;
                }
            }

            if (!errorFree && options.MaxTrim > 0 && correctors[0].TryTrim(read, options.MaxTrim, out int start, out int length))
            {
                read = read.Substring(start, length);
            }

            corrected[i] = read;
        }

        return corrected;
    }
}
