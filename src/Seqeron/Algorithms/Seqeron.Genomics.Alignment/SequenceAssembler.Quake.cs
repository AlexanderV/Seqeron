using System.Globalization;

namespace Seqeron.Genomics.Alignment;

// ─────────────────────────────────────────────────────────────────────────────────────────────
// ASSEMBLY-CORRECT-001 — Quake q-mer error correction (Kelley, Schatz & Salzberg 2010, Genome Biology 11:R116).
// Port of github.com/davek44/Quake (src/count-qmers.cpp CountMers, bin/cov_model.py + bin/cov_model_qmer.r,
// src/correct.cpp, src/Read.cpp error_region / error_region_chop / correct_cc / check_trust, src/edit.cpp
// quick_trim, src/bithash.cpp tab_file_load), all read in full. Opt-in: ErrorCorrectReadsQuake.
// ─────────────────────────────────────────────────────────────────────────────────────────────
public static partial class SequenceAssembler
{
    /// <summary>Outcome class of one read after <see cref="ErrorCorrectReadsQuake"/> (Quake output header tags).</summary>
    public enum QuakeReadStatus
    {
        /// <summary>All k-mers trusted, nothing changed ("validated").</summary>
        Validated,
        /// <summary>At least one base substituted, not trimmed ("correct").</summary>
        Corrected,
        /// <summary>Trimmed only ("trim=n").</summary>
        Trimmed,
        /// <summary>Substituted and trimmed ("correct trim=n").</summary>
        CorrectedAndTrimmed,
        /// <summary>Corrected / trimmed length below <see cref="QuakeOptions.MinReadLength"/>: discarded (emitted unchanged only with <see cref="QuakeOptions.KeepUncorrected"/>, Quake <c>-u</c>).</summary>
        Removed,
    }

    /// <summary>One output read of <see cref="ErrorCorrectReadsQuake"/>.</summary>
    /// <param name="Index">Position of the read in the input list.</param>
    /// <param name="Sequence">Corrected / trimmed sequence (upper case); the unchanged input for <see cref="QuakeReadStatus.Removed"/>.</param>
    /// <param name="Quality">Quality string of the output; as Quake, each corrected base gets quality Phred 2 (<c>offset + 2</c>).</param>
    /// <param name="Status">Outcome class.</param>
    public readonly record struct QuakeRead(int Index, string Sequence, string Quality, QuakeReadStatus Status);

    /// <summary>Fitted Quake coverage model of <see cref="EstimateQuakeCutoff"/> (cov_model_qmer.r).</summary>
    /// <param name="Cutoff">Trusted / untrusted q-mer count cut-off (a real number, as Quake <c>cutoff.txt</c>).</param>
    /// <param name="ZetaP">Zeta copy-number parameter.</param>
    /// <param name="ErrorProbability">Mixture weight p.e of the error component.</param>
    /// <param name="ErrorShape">Gamma shape of the error component.</param>
    /// <param name="ErrorScale">Gamma scale of the error component.</param>
    /// <param name="Mean">Mean u.v of one-copy true q-mer counts.</param>
    /// <param name="Variance">Variance var.v of one-copy true q-mer counts.</param>
    /// <param name="NegativeLogLikelihood">Value of the minimised objective.</param>
    public sealed record QuakeCutoffModel(
        double Cutoff, double ZetaP, double ErrorProbability, double ErrorShape, double ErrorScale,
        double Mean, double Variance, double NegativeLogLikelihood);

    /// <summary>Options of <see cref="ErrorCorrectReadsQuake"/>; defaults are the Quake 0.3 command-line defaults.</summary>
    public sealed record QuakeOptions
    {
        /// <summary>ASCII offset of the quality strings (Quake <c>-q</c>: 33 or 64; any value in [33, 126]).</summary>
        public int PhredOffset { get; init; } = PhredAsciiOffset;

        /// <summary>Explicit trusted cut-off (Quake <c>-c</c>): q-mers with weighted count ≥ this are trusted. <c>null</c> = fit the Quake mixture model.</summary>
        public double? Cutoff { get; init; }

        /// <summary>Likelihood ratio of the model cut-off (<c>quake.py --ratio</c>, default 200).</summary>
        public int Ratio { get; init; } = 200;

        /// <summary>BWA trim parameter (<c>-t</c>, default 3).</summary>
        public int TrimQuality { get; init; } = 3;

        /// <summary>Minimum length of a returned read (<c>-l</c>, default 30); shorter reads are removed.</summary>
        public int MinReadLength { get; init; } = 30;

        /// <summary>Quake <c>-u</c>: also emit removed reads, unchanged (status <see cref="QuakeReadStatus.Removed"/>).</summary>
        public bool KeepUncorrected { get; init; }

        /// <summary>Learn the quality-dependent nt→nt error model from strictly filtered corrections (default, Quake). <c>false</c> = uniform 1/3 (Quake's TESTING mode).</summary>
        public bool LearnErrorModel { get; init; } = true;

        /// <summary>Number of q-mer counts given to the model (<c>cov_model.py</c> samples 30000).</summary>
        public int ModelSampleSize { get; init; } = 30000;

        /// <summary>Quake <c>--int</c>: count k-mers as integers without quality weights (<c>count-kmers</c>) and fit the <c>cov_model.r</c> histogram model (<see cref="EstimateQuakeCutoffInteger"/>).</summary>
        public bool IntegerCounts { get; init; }

        /// <summary>Quake <c>--gc</c>: a separate cut-off per AT count of the k-mer, fitted by <see cref="EstimateQuakeCutoffPerAt"/>. Not combinable with <see cref="IntegerCounts"/> (Quake's <c>--gc</c> reads a <c>cutoffs.gc.txt</c> that <c>--int</c> never writes).</summary>
        public bool PerAtCutoffs { get; init; }

        /// <summary>Explicit k+1 cut-offs indexed by AT count (the <c>correct -a</c> file, one per line); implies the per-AT mode without fitting.</summary>
        public IReadOnlyList<double>? AtCutoffs { get; init; }

        /// <summary>Counts per AT bin given to the model in the <see cref="PerAtCutoffs"/> mode (<c>quake.py</c> uses 15000).</summary>
        public int GcModelSampleSize { get; init; } = 15000;
    }

    /// <summary>Result of <see cref="ErrorCorrectReadsQuake"/>.</summary>
    /// <param name="Reads">Output reads in input order (removed reads only with <see cref="QuakeOptions.KeepUncorrected"/>).</param>
    /// <param name="Cutoff">The trusted cut-off used.</param>
    /// <param name="TrustedKmers">Number of distinct trusted canonical k-mers.</param>
    /// <param name="AtCutoffs">The k+1 cut-offs by AT count in the <c>--gc</c> mode (then <paramref name="Cutoff"/> is 0), else <c>null</c>.</param>
    public sealed record QuakeResult(IReadOnlyList<QuakeRead> Reads, double Cutoff, int TrustedKmers, IReadOnlyList<double>? AtCutoffs = null);

    // Read.h: max_qual, trust_spread_t, correct_min_t, learning_min_t are C++ `float` constants, widened to double on use.
    private const int QuakeMaxQuality = 60;
    private const double QuakeSpread = (double)0.1f;
    private const double QuakeMinLike = (double)0.000001f;
    private const double QuakeLearningMinLike = (double)0.00001f;
    private const int QuakeMaxQueue = 400000;
    private const int QuakeMaxCopy = 30;

    /// <summary>Quality-weighted base probability of Quake: <c>max(.25, 1 − 10^(−Q/10))</c> (count-qmers.cpp, Read.cpp).</summary>
    private static double QuakeBaseProbability(int phred) => Math.Max(.25, 1.0 - Math.Pow(10.0, -(phred / 10.0)));

    private static (string[] seqs, int[][] quals) QuakeDecode(IReadOnlyList<string> reads, IReadOnlyList<string> qualities, int phredOffset)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentNullException.ThrowIfNull(qualities);
        if (reads.Count != qualities.Count)
            throw new ArgumentException("reads and qualities must have the same number of entries.", nameof(qualities));
        var seqs = new string[reads.Count];
        var quals = new int[reads.Count][];
        for (int r = 0; r < reads.Count; r++)
        {
            string s = SequenceCase.ToUpperAscii(reads[r]);
            var decoded = new QualitySequence(s, qualities[r], phredOffset); // validates ACGTN, length, quality range
            seqs[r] = s;
            quals[r] = new int[s.Length];
            for (int i = 0; i < s.Length; i++) quals[r][i] = decoded.Qualities[i];
        }

        return (seqs, quals);
    }

    /// <summary>
    /// Quake q-mer counts (count-qmers.cpp <c>CountMers</c>): every k-mer occurrence contributes the product over its k bases
    /// of <c>max(.25, 1 − 10^(−Q/10))</c> (a perfect-quality occurrence counts 1); occurrences containing a non-ACGT base are
    /// skipped, as are those with weight ≤ 1e-4; k-mers and reverse complements share the lexicographically smaller key.
    /// Counts are rounded to six decimals as Quake's <c>%f</c> output file.
    /// </summary>
    /// <param name="reads">Reads (ACGTN).</param>
    /// <param name="qualities">FASTQ quality strings.</param>
    /// <param name="k">q-mer length (≥ 1).</param>
    /// <param name="phredOffset">ASCII offset of the qualities.</param>
    /// <returns>Canonical k-mer → weighted count.</returns>
    public static IReadOnlyDictionary<string, double> CountQmers(
        IReadOnlyList<string> reads, IReadOnlyList<string> qualities, int k, int phredOffset = PhredAsciiOffset)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(k, 1);
        var (seqs, quals) = QuakeDecode(reads, qualities, phredOffset);
        return QuakeCount(seqs, quals, k, integer: false);
    }

    /// <summary>
    /// Quake <c>--int</c> counting (<c>count-kmers.cpp</c> <c>CountMers</c>): every k-mer occurrence adds 1 (no quality weight);
    /// occurrences containing a non-ACGT base are skipped; a k-mer and its reverse complement share the lexicographically
    /// smaller key.
    /// </summary>
    /// <param name="reads">Reads (ACGTN, any case).</param>
    /// <param name="k">k-mer length (≥ 1).</param>
    /// <returns>Canonical k-mer → integer count.</returns>
    public static IReadOnlyDictionary<string, long> CountKmersQuake(IReadOnlyList<string> reads, int k)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(k, 1);
        ArgumentNullException.ThrowIfNull(reads);
        var q = reads.Select(r => new string('I', r?.Length ?? 0)).ToList();
        var (seqs, quals) = QuakeDecode(reads, q, PhredAsciiOffset);
        var d = QuakeCount(seqs, quals, k, integer: true);
        return d.ToDictionary(kv => kv.Key, kv => (long)kv.Value, StringComparer.Ordinal);
    }

    private static IReadOnlyDictionary<string, double> QuakeCount(string[] seqs, int[][] quals, int k, bool integer)
    {
        var table = new Dictionary<string, double>(StringComparer.Ordinal);
        for (int r = 0; r < seqs.Length; r++)
        {
            string s = seqs[r];
            int n = s.Length;
            if (n < k) continue;
            var p = new double[n];
            for (int i = 0; i < n; i++) p[i] = integer ? 1.0 : QuakeBaseProbability(quals[r][i]);
            double quality = 1.0;
            int nonAcgt = 0;
            for (int i = 0; i < k - 1; i++)
            {
                quality *= p[i];
                if (s[i] == 'N') nonAcgt = k; else if (nonAcgt > 0) nonAcgt--;
            }

            var windows = s.AsSpan().EnumerateKmers(k);
            while (windows.MoveNext())
            {
                int i = windows.Position + k - 1;
                if (i == k - 1) quality *= p[i]; else quality *= p[i] / p[i - k];
                if (s[i] == 'N') nonAcgt = k; else if (nonAcgt > 0) nonAcgt--;
                if (nonAcgt == 0 && quality > .0001)
                {
                    string key = CanonicalKmer(windows.Current, nonAcgtToN: true);
                    table[key] = table.GetValueOrDefault(key) + quality;
                }
            }
        }

        var result = new Dictionary<string, double>(table.Count, StringComparer.Ordinal);
        foreach (var (key, v) in table) result[key] = integer ? v : QuakeRound6(v);
        return result;
    }

    private static double QuakeRound6(double v) =>
        double.Parse(v.ToString("F6", CultureInfo.InvariantCulture), CultureInfo.InvariantCulture);

    // ───────────────────────── coverage model (cov_model_qmer.r) ─────────────────────────

    /// <summary>
    /// Quake's trusted / untrusted cut-off (<c>cov_model_qmer.r</c>): the q-mer counts are modelled as a mixture
    /// of (1) an error component, gamma(shape.e, scale.e) discretised on integer bins, with weight p.e and (2) true q-mers with
    /// a zeta(zp.copy) copy number c ∈ 1..30 and count ~ Normal(c·u.v, c·var.v); the six parameters are fitted by minimising
    /// the negative log-likelihood with R's <c>optim(method = "BFGS", maxit = 1000)</c> (a port of R's <c>vmmin</c> with its
    /// central finite-difference gradient, step 1e-3) starting at (2, .9, .8, .5, c0, 3·c0), c0 = <c>est.cov</c> (the highest
    /// histogram bin after the first valley). The cut-off is the count c ∈ [argmax gamma density, 25] on a .01 grid whose
    /// error / true likelihood ratio is closest to <paramref name="ratio"/>.
    /// </summary>
    /// <param name="counts">Q-mer counts (Quake samples 30000 of them: <paramref name="sampleSize"/>; a deterministic evenly spaced subsample replaces <c>random.sample</c>).</param>
    /// <param name="ratio">Likelihood ratio goal (default 200).</param>
    /// <param name="sampleSize">Maximum number of counts used.</param>
    /// <exception cref="ArgumentException">No counts, or a count that is negative, not finite or above 2^31 − 3 (a q-mer count is a sum of occurrence weights).</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="sampleSize"/> is below 1.</exception>
    /// <exception cref="InvalidOperationException">No reliable true-coverage peak (Quake <c>est.cov</c> stop), or the optimisation failed (non-finite likelihood).</exception>
    public static QuakeCutoffModel EstimateQuakeCutoff(IReadOnlyList<double> counts, int ratio = 200, int sampleSize = 30000)
    {
        ArgumentNullException.ThrowIfNull(counts);
        if (counts.Count == 0) throw new ArgumentException("No q-mer counts.", nameof(counts));
        ArgumentOutOfRangeException.ThrowIfLessThan(sampleSize, 1);
        foreach (double v in counts)
            if (!(v >= 0 && v <= int.MaxValue - 2))
                throw new ArgumentException($"Q-mer counts must be finite values in [0, 2^31 - 3]; got {v.ToString(CultureInfo.InvariantCulture)}.", nameof(counts));
        double[] d;
        if (counts.Count <= sampleSize) d = counts.ToArray();
        else
        {
            d = new double[sampleSize];
            for (int i = 0; i < sampleSize; i++) d[i] = counts[(int)((long)i * counts.Count / sampleSize)];
        }

        int covEst = QuakeEstCov(d);
        double limit = 1.25 * QuakeMaxCopy * covEst;
        var cov = d.Where(v => v < limit).Select(v => v == 0 ? 1e-12 : v).ToArray();
        if (cov.Length == 0) throw new InvalidOperationException("No q-mer counts below the model's upper limit.");
        // cov_model_qmer.r builds the error probabilities of all bins 1..ceiling(max); only the occupied ones are read
        var ceilCov = cov.Select(v => (int)Math.Ceiling(v)).ToArray();
        var usedBins = ceilCov.Distinct().ToArray();

        double Objective(double[] x)
        {
            double zp = x[0], pe = x[1], shapeE = x[2], scaleE = x[3], uv = x[4], varv = x[5];
            if (zp <= 0 || pe <= 0 || pe >= 1 || shapeE <= 0 || scaleE <= 0 || varv <= 0) return double.NegativeInfinity;
            var dcopy = QuakeDZeta(zp);
            var errBins = new Dictionary<int, double>(usedBins.Length);
            foreach (int i in usedBins)
                errBins[i] = QuakePGamma(i, shapeE, scaleE) - (i == 1 ? 0 : QuakePGamma(i - 1, shapeE, scaleE));

            double sum = 0;
            for (int j = 0; j < cov.Length; j++)
            {
                double row = pe * errBins[ceilCov[j]];
                for (int c = 1; c <= QuakeMaxCopy; c++)
                {
                    double sd2 = c * varv;
                    double z = cov[j] - c * uv;
                    double e = z * z / (2 * sd2);
                    if (e > 746) continue;
                    row += dcopy[c - 1] * (1 - pe) * (Math.Exp(-e) / Math.Sqrt(2 * Math.PI * sd2));
                }

                sum += Math.Log(row);
            }

            return -sum;
        }

        var best = QuakeVmmin(Objective, new[] { 2, .9, .8, .5, covEst, 3.0 * covEst }, 1000, out double fmin);
        double cutoff = QuakeFindCutoff(best, ratio);
        return new QuakeCutoffModel(cutoff, best[0], best[1], best[2], best[3], best[4], best[5], fmin);
    }

    /// <summary>
    /// Quake <c>--int</c> cut-off (<c>cov_model.py model_cutoff</c> + <c>cov_model.r</c>): the integer k-mer counts are binned in a
    /// histogram (only non-empty bins are kept, as <c>kmers.hist</c>), and a five-parameter mixture is fitted by R's BFGS
    /// (<c>maxit = 5000</c>, start (3, .9, 3, est.cov, 5·est.cov)): an error component with the Pareto (location 1) bin probability
    /// <c>ppareto(c+1) − ppareto(c)</c> and weight p.e, and true k-mers with a zeta(zp.copy) copy number c ∈ 1..30 and count
    /// ~ Normal(c·u.v, c·var.v); each histogram row weights its log-likelihood by its number of k-mers. The cut-off is the smallest
    /// integer c ∈ 1..40 whose error / true ratio is below <paramref name="ratio"/>. As in the R script, <c>est.cov</c> returns the
    /// row index of the histogram (not the count) and has no peak-height check.
    /// </summary>
    /// <param name="counts">Integer k-mer counts (each ≥ 1), one per distinct canonical k-mer.</param>
    /// <param name="ratio">Likelihood ratio goal (default 200).</param>
    /// <returns>The fitted model; <see cref="QuakeCutoffModel.ErrorShape"/> is the Pareto shape and <see cref="QuakeCutoffModel.ErrorScale"/> its location (1).</returns>
    /// <exception cref="ArgumentException">No counts, or a count that is not an integer ≥ 1.</exception>
    /// <exception cref="InvalidOperationException">R would fail: no valley followed by a bin, a non-finite likelihood, or no ratio below the goal / an undefined (NA) ratio among c = 1..40 (the cut-off line would be <c>NA</c> / <c>Inf</c>).</exception>
    public static QuakeCutoffModel EstimateQuakeCutoffInteger(IReadOnlyList<double> counts, int ratio = 200)
    {
        ArgumentNullException.ThrowIfNull(counts);
        if (counts.Count == 0) throw new ArgumentException("No k-mer counts.", nameof(counts));
        var hist = new SortedDictionary<long, long>();
        foreach (double v in counts)
        {
            if (v < 1 || v != Math.Floor(v) || v > int.MaxValue) throw new ArgumentException("Integer-mode counts must be integers >= 1.", nameof(counts));
            long c = (long)v;
            hist[c] = hist.GetValueOrDefault(c) + 1;
        }

        var cov = hist.Keys.Select(c => (double)c).ToArray();
        var num = hist.Values.Select(n => (double)n).ToArray();

        // est.cov on the non-empty rows
        int nrow = num.Length;
        double valley = num[0];
        int i = 1;
        while (i < nrow && num[i] < valley) { valley = num[i]; i++; }
        if (i >= nrow) throw new InvalidOperationException("est.cov: the histogram has no bin after the first valley (R: missing value where TRUE/FALSE needed).");
        double maxHist = num[i];
        int covEst = i + 1; // R row index
        for (; i < nrow; i++)
            if (num[i] > maxHist) { maxHist = num[i]; covEst = i + 1; }

        double limit = 1.25 * QuakeMaxCopy * covEst;
        var keep = Enumerable.Range(0, nrow).Where(r => cov[r] < limit).ToArray();
        if (keep.Length == 0) throw new InvalidOperationException("No histogram rows below the model's upper limit.");
        var kc = keep.Select(r => cov[r]).ToArray();
        var kn = keep.Select(r => num[r]).ToArray();
        int maxCov = (int)kc.Max();

        // pp = ppareto(1:(max.cov+1), 1, shape) = 1 - (1/q)^shape; derr[q] = pp[q+1] - pp[q] (computed per occupied bin)
        static double DErr(int q, double shape) =>
            (1.0 - Math.Pow(1.0 / (q + 1.0), shape)) - (1.0 - Math.Pow(1.0 / q, shape));

        double Objective(double[] x)
        {
            double zp = x[0], pe = x[1], shape = x[2], uv = x[3], varv = x[4];
            if (zp <= 0 || shape <= 0 || varv <= 0) return double.NegativeInfinity;
            var dcopy = QuakeDZeta(zp);
            double sum = 0;
            for (int j = 0; j < kc.Length; j++)
            {
                double row = pe * DErr((int)kc[j], shape);
                for (int c = 1; c <= QuakeMaxCopy; c++)
                {
                    double sd2 = c * varv;
                    double z = kc[j] - c * uv;
                    row += dcopy[c - 1] * (1 - pe) * (Math.Exp(-(z * z) / (2 * sd2)) / Math.Sqrt(2 * Math.PI * sd2));
                }

                sum += Math.Log(row) * kn[j];
            }

            return -sum;
        }

        var best = QuakeVmmin(Objective, new[] { 3.0, .9, 3.0, covEst, 5.0 * covEst }, 5000, out double fmin);
        {
            double zp = best[0], pe = best[1], shape = best[2], uv = best[3], varv = best[4];
            var dcopy = QuakeDZeta(zp);
            int cut = 0;
            for (int c = 1; c <= 40; c++)
            {
                if (c > maxCov) throw new InvalidOperationException("The histogram ends before coverage 40: the ratios are NA and Quake's cut-off line would be NA.");
                double error = pe * DErr(c, shape);
                double noError = 0;
                for (int copy = 1; copy <= QuakeMaxCopy; copy++)
                {
                    double sd2 = copy * varv, z = c - copy * uv;
                    noError += dcopy[copy - 1] * (1 - pe) * (Math.Exp(-(z * z) / (2 * sd2)) / Math.Sqrt(2 * Math.PI * sd2));
                }

                double r = error / noError;
                if (double.IsNaN(r)) throw new InvalidOperationException("Undefined error/true ratio (NA): Quake's cut-off line would be NA.");
                if (cut == 0 && r < ratio) cut = c;
            }

            if (cut == 0) throw new InvalidOperationException("No coverage in 1..40 has an error/true ratio below the goal (R min() of an empty set is Inf).");
            return new QuakeCutoffModel(cut, zp, pe, shape, 1.0, uv, varv, fmin);
        }
    }

    /// <summary>
    /// Quake <c>--gc</c> cut-offs (<c>cov_model.py model_q_gc_cutoffs</c>): the q-mer counts are split by the number of A/T in
    /// the (canonical) k-mer, the mixture model of <see cref="EstimateQuakeCutoff"/> is fitted separately for each AT count
    /// 1..k−1 (<paramref name="sampleSize"/> counts per bin, <c>quake.py</c> uses 15000), and the file <c>cutoffs.gc.txt</c> is
    /// returned: k+1 values indexed by AT count 0..k, where the extreme bins 1 and k−1 are also used for 0 and k. As the R
    /// script's <c>cat</c>, each cut-off is rounded to 7 significant digits.
    /// </summary>
    /// <param name="counts">Canonical k-mer → q-mer count.</param>
    /// <param name="k">k-mer size (≥ 3); every key must have this length.</param>
    /// <param name="ratio">Likelihood ratio goal (default 200).</param>
    /// <param name="sampleSize">Counts per AT bin given to the model (default 15000).</param>
    /// <returns>k+1 cut-offs; index = number of A/T bases of the k-mer.</returns>
    /// <exception cref="InvalidOperationException">An AT bin is empty or its model fails (Quake: "Optimization of distribution likelihood function ... failed", exit 1).</exception>
    public static double[] EstimateQuakeCutoffPerAt(IReadOnlyDictionary<string, double> counts, int k, int ratio = 200, int sampleSize = 15000)
    {
        ArgumentNullException.ThrowIfNull(counts);
        ArgumentOutOfRangeException.ThrowIfLessThan(k, 3);
        foreach (var kv in counts)
        {
            if (kv.Key.Length != k) throw new ArgumentException($"k-mer '{kv.Key}' does not have length {k}.", nameof(counts));
        }
        if (counts.Count == 0) // before the k + 1 bins are allocated: k is bounded by a real k-mer only when there is one
            throw new InvalidOperationException("No k-mers with 1 A/T bases: Quake's per-AT coverage model fails (empty sample).");
        var bins = new List<KeyValuePair<string, double>>[k + 1];
        for (int a = 0; a <= k; a++) bins[a] = [];
        foreach (var kv in counts)
            bins[QuakeAtCount(kv.Key)].Add(kv);

        var cutoffs = new List<double>();
        for (int at = 1; at < k; at++)
        {
            var ordered = bins[at].OrderBy(kv => kv.Key, StringComparer.Ordinal).Select(kv => kv.Value).ToList();
            if (ordered.Count == 0)
                throw new InvalidOperationException($"No k-mers with {at} A/T bases: Quake's per-AT coverage model fails (empty sample).");
            double cut = QuakeRPrint7(EstimateQuakeCutoff(ordered, ratio, sampleSize).Cutoff);
            cutoffs.Add(cut);
            if (at == 1 || at == k - 1) cutoffs.Add(cut);
        }

        return cutoffs.ToArray();
    }

    private static int QuakeAtCount(string kmer)
    {
        int a = 0;
        foreach (char ch in kmer) if (ch is 'A' or 'T') a++;
        return a;
    }

    /// <summary>R <c>cat(x)</c> of a double: at most 7 significant digits.</summary>
    private static double QuakeRPrint7(double x) => double.Parse(x.ToString("G7", CultureInfo.InvariantCulture), CultureInfo.InvariantCulture);

    /// <summary>R <c>est.cov</c>: histogram with unit bins (0,1],(1,2],… (first bin closed), first valley, highest later bin.</summary>
    private static int QuakeEstCov(double[] d)
    {
        // The unit-width histogram of the R script, kept sparse so that a single huge count does not allocate a bin per unit.
        int bins = (int)Math.Round(d.Max()) + 1;
        var hc = new Dictionary<int, double>();
        foreach (double v in d)
        {
            int bin = v <= 1 ? 0 : (int)Math.Ceiling(v) - 1;
            hc[bin] = hc.GetValueOrDefault(bin) + 1;
        }

        double valley = hc.GetValueOrDefault(0);
        int i = 1;
        while (i < bins && hc.GetValueOrDefault(i) < valley) { valley = hc.GetValueOrDefault(i); i++; }
        if (i >= bins) throw new InvalidOperationException("Cannot identify reliable trusted k-mer coverage peak.");
        double maxHist = hc.GetValueOrDefault(i);
        int maxCov = i + 1;
        foreach (var (bin, count) in hc.Where(kv => kv.Key > i).OrderBy(kv => kv.Key))
            if (count > maxHist) { maxHist = count; maxCov = bin + 1; }
        if (maxHist / valley < 1.5)
            throw new InvalidOperationException("Cannot identify reliable trusted k-mer coverage peak: the coverage is too low to correct these reads (or choose the cut-off explicitly).");
        return maxCov;
    }

    private static double QuakeFindCutoff(double[] p, int ratioGoal)
    {
        double zp = p[0], pe = p[1], shapeE = p[2], scaleE = p[3], uv = p[4], varv = p[5];
        var dcopy = QuakeDZeta(zp);
        double Ratio(double c)
        {
            double error = pe * QuakeDGamma(c, shapeE, scaleE);
            double noError = 0;
            for (int copy = 1; copy <= QuakeMaxCopy; copy++)
            {
                double sd2 = copy * varv, z = c - copy * uv;
                noError += dcopy[copy - 1] * (1 - pe) * (Math.Exp(-z * z / (2 * sd2)) / Math.Sqrt(2 * Math.PI * sd2));
            }

            return error / noError;
        }

        // error.max: first maximum of the gamma density on seq(0, 30, .01)
        double covMax = 0, densMax = 0;
        for (int i = 0; i <= 3000; i++)
        {
            double c = i * 0.01;
            double dens = QuakeDGamma(c, shapeE, scaleE);
            if (dens > densMax) { densMax = dens; covMax = c; }
        }

        double covBest = 0, ratioBest = Math.Abs(Ratio(0) - ratioGoal);
        int n = (int)((25 - covMax) / 0.01 + 1e-10);
        for (int i = 0; i <= n && covMax < 25; i++)
        {
            double c = Math.Min(covMax + i * 0.01, 25); // seq(): from + (0:n) * by, pmin(., to)
            double r = Math.Abs(Ratio(c) - ratioGoal);
            if (r < ratioBest) { ratioBest = r; covBest = c; }
        }

        return covBest;
    }

    /// <summary>VGAM <c>dzeta(1:30, p)</c>: x^−(p+1) / ζ(p+1).</summary>
    private static double[] QuakeDZeta(double p)
    {
        double s = p + 1, z = QuakeZeta(s);
        var r = new double[QuakeMaxCopy];
        for (int x = 1; x <= QuakeMaxCopy; x++) r[x - 1] = Math.Pow(x, -s) / z;
        return r;
    }

    /// <summary>Riemann ζ(s), s &gt; 1, by Euler–Maclaurin summation (N = 12, eight Bernoulli terms).</summary>
    private static double QuakeZeta(double s)
    {
        const int N = 12;
        double sum = 0;
        for (int n = 1; n < N; n++) sum += Math.Pow(n, -s);
        sum += Math.Pow(N, 1 - s) / (s - 1) + 0.5 * Math.Pow(N, -s);
        double[] b2j = { 1.0 / 6, -1.0 / 30, 1.0 / 42, -1.0 / 30, 5.0 / 66, -691.0 / 2730, 7.0 / 6, -3617.0 / 510 };
        double fact = 1, rising = s; // (2j)! and s(s+1)…(s+2j−2)
        double term = Math.Pow(N, -s - 1);
        for (int j = 1; j <= 8; j++)
        {
            fact *= (2 * j - 1) * (2 * j);
            if (j > 1) rising *= (s + 2 * j - 3) * (s + 2 * j - 2);
            sum += b2j[j - 1] / fact * rising * term;
            term /= (double)N * N;
        }

        return sum;
    }

    /// <summary>R <c>dgamma(x, shape, scale = scale)</c> through the canonical <see cref="StatisticsHelper.GammaDensity"/>.</summary>
    private static double QuakeDGamma(double x, double shape, double scale) => StatisticsHelper.GammaDensity(x, shape, scale);

    /// <summary>R <c>pgamma(x, shape, scale = scale)</c>: regularised lower incomplete gamma P(shape, x/scale) (<see cref="StatisticsHelper.RegularizedGammaP"/>).</summary>
    private static double QuakePGamma(double x, double shape, double scale) => StatisticsHelper.RegularizedGammaP(shape, x / scale);

    /// <summary>
    /// R's <c>optim(method = "BFGS")</c> (src/appl/optim.c <c>vmmin</c>, stepredn .2, acctol 1e-4, reltest 10, reltol √ε) with the
    /// central finite-difference gradient of <c>fmingr</c> (ndeps 1e-3).
    /// </summary>
    private static double[] QuakeVmmin(Func<double[], double> fn, double[] start, int maxit, out double fmin)
    {
        const double stepredn = 0.2, acctol = 1e-4, reltest = 10.0;
        double reltol = Math.Sqrt(2.220446049250313e-16);
        int n = start.Length;
        var b = (double[])start.Clone();

        double[] Grad(double[] x)
        {
            var g = new double[n];
            double At(int idx, double v)
            {
                var y = (double[])x.Clone();
                y[idx] = v;
                return fn(y);
            }

            for (int i = 0; i < n; i++)
            {
                const double eps = 1e-3;
                double v1 = At(i, x[i] + eps);
                double v2 = At(i, x[i] - eps);
                double gi = (v1 - v2) / (2 * eps);
                if (!double.IsFinite(gi)) throw new InvalidOperationException("Optimization of the distribution likelihood function failed (non-finite finite-difference value).");
                g[i] = gi;
            }

            return g;
        }

        double f = fn(b);
        if (!double.IsFinite(f)) throw new InvalidOperationException("Optimization of the distribution likelihood function failed (initial value is not finite).");
        fmin = f;
        int gradcount = 1, iter = 1, ilast = gradcount, count;
        var g0 = Grad(b);
        var t = new double[n]; var X = new double[n]; var c = new double[n];
        var B = new double[n][];
        for (int i = 0; i < n; i++) B[i] = new double[n];
        do
        {
            if (ilast == gradcount)
            {
                for (int i = 0; i < n; i++)
                {
                    for (int j = 0; j < i; j++) B[i][j] = 0;
                    B[i][i] = 1;
                }
            }

            for (int i = 0; i < n; i++) { X[i] = b[i]; c[i] = g0[i]; }
            double gradproj = 0;
            for (int i = 0; i < n; i++)
            {
                double s = 0;
                for (int j = 0; j <= i; j++) s -= B[i][j] * g0[j];
                for (int j = i + 1; j < n; j++) s -= B[j][i] * g0[j];
                t[i] = s;
                gradproj += s * g0[i];
            }

            if (gradproj < 0)
            {
                double steplength = 1.0;
                bool accpoint = false;
                do
                {
                    count = 0;
                    for (int i = 0; i < n; i++)
                    {
                        b[i] = X[i] + steplength * t[i];
                        if (reltest + X[i] == reltest + b[i]) count++;
                    }

                    if (count < n)
                    {
                        f = fn(b);
                        accpoint = double.IsFinite(f) && f <= fmin + gradproj * steplength * acctol;
                        if (!accpoint) steplength *= stepredn;
                    }
                } while (!(count == n || accpoint));

                bool enough = f > double.NegativeInfinity && Math.Abs(f - fmin) > reltol * (Math.Abs(fmin) + reltol);
                if (!enough) { count = n; fmin = f; }
                if (count < n)
                {
                    fmin = f;
                    g0 = Grad(b);
                    gradcount++; iter++;
                    double d1 = 0;
                    for (int i = 0; i < n; i++) { t[i] = steplength * t[i]; c[i] = g0[i] - c[i]; d1 += t[i] * c[i]; }
                    if (d1 > 0)
                    {
                        double d2 = 0;
                        for (int i = 0; i < n; i++)
                        {
                            double s = 0;
                            for (int j = 0; j <= i; j++) s += B[i][j] * c[j];
                            for (int j = i + 1; j < n; j++) s += B[j][i] * c[j];
                            X[i] = s; d2 += s * c[i];
                        }

                        d2 = 1.0 + d2 / d1;
                        for (int i = 0; i < n; i++)
                            for (int j = 0; j <= i; j++)
                                B[i][j] += (d2 * t[i] * t[j] - X[i] * t[j] - t[i] * X[j]) / d1;
                    }
                    else ilast = gradcount;
                }
                else if (ilast < gradcount) { count = 0; ilast = gradcount; }
            }
            else
            {
                count = 0;
                if (ilast == gradcount) count = n; else ilast = gradcount;
            }

            if (iter >= maxit) break;
            if (gradcount - ilast > 2 * n) ilast = gradcount;
        } while (count != n || ilast != gradcount);

        return b;
    }

    // ───────────────────────── correction (correct.cpp / Read.cpp) ─────────────────────────

    /// <summary>
    /// Quake q-mer error correction (Kelley, Schatz &amp; Salzberg 2010; github.com/davek44/Quake). Pipeline of <c>quake.py</c>:
    /// (1) <see cref="CountQmers"/>; (2) trusted cut-off = <see cref="QuakeOptions.Cutoff"/> or the mixture model
    /// (<see cref="EstimateQuakeCutoff"/>); the trusted set holds the canonical k-mers with count ≥ cut-off; (3) per read the
    /// 3' end is cut by the BWA rule (<c>-t</c>), the untrusted k-mers are grouped into overlapping components and, per component,
    /// substitutions in the error region (the intersection or union of the untrusted k-mers, chopped by the adjacent trusted
    /// k-mers, else the whole region) are enumerated best-first by likelihood
    /// ∏ (1 − p<sub>q</sub>)·P(obs | actual, q)·P(actual) / (p<sub>q</sub>·P(obs)) with the learned quality-dependent error
    /// model; the most likely set that makes every affected k-mer trusted is applied unless a second trusted set lies within
    /// likelihood ratio .1 (ambiguous) — then the read is trimmed before the region; reads shorter than
    /// <see cref="QuakeOptions.MinReadLength"/> afterwards are removed.
    /// </summary>
    /// <remarks>
    /// Deviations: counts come from <see cref="CountQmers"/> (count-qmers.cpp) not Jellyfish; the cut-off sample is a deterministic
    /// subsample (<c>random.sample</c> in <c>cov_model.py</c>); the error model is learned in one in-order pass (the OpenMP
    /// chunk schedule is thread-dependent) and a nucleotide never observed as a correction target keeps the uniform 1/3 (Quake
    /// divides 0/0); ties in the likelihood queue are broken first-in first-out (libstdc++ heap order is unspecified);
    /// reads of any length are accepted (Quake's bitset limits reads to 200 bp). Opt-in modes: <see cref="QuakeOptions.PerAtCutoffs"/>
    /// (<c>--gc</c>, per-AT-count cut-offs) and <see cref="QuakeOptions.IntegerCounts"/> (<c>--int</c>, integer counts and the
    /// <c>cov_model.r</c> model); a model cut-off is rounded to 7 significant digits like the <c>cutoff.txt</c> written by R's <c>cat</c>.
    /// </remarks>
    /// <param name="reads">Reads (ACGTN, any case).</param>
    /// <param name="qualities">FASTQ quality strings, one per read.</param>
    /// <param name="k">k-mer size (≥ 3 as Quake).</param>
    /// <param name="options">Options; <c>null</c> = Quake defaults.</param>
    /// <exception cref="ArgumentException">Length mismatch, non-ACGTN base or invalid quality character, or a quality ≥ 60 within a read to be corrected (Quake <c>max_qual</c>).</exception>
    /// <exception cref="InvalidOperationException">The coverage model failed (see <see cref="EstimateQuakeCutoff"/>).</exception>
    public static QuakeResult ErrorCorrectReadsQuake(
        IReadOnlyList<string> reads, IReadOnlyList<string> qualities, int k, QuakeOptions? options = null)
    {
        options ??= new QuakeOptions();
        ArgumentOutOfRangeException.ThrowIfLessThan(k, 3);
        ArgumentOutOfRangeException.ThrowIfLessThan(options.TrimQuality, 0);
        ArgumentOutOfRangeException.ThrowIfLessThan(options.MinReadLength, 1);
        var (seqs, quals) = QuakeDecode(reads, qualities, options.PhredOffset);

        bool perAt = options.PerAtCutoffs || options.AtCutoffs is not null;
        if (perAt && options.IntegerCounts)
            throw new ArgumentException("IntegerCounts cannot be combined with the per-AT cut-off mode (Quake --gc reads a cutoffs.gc.txt that --int does not write).", nameof(options));
        ArgumentOutOfRangeException.ThrowIfLessThan(options.GcModelSampleSize, 1);

        IReadOnlyDictionary<string, double> counts = options.IntegerCounts
            ? QuakeCount(seqs, quals, k, integer: true)
            : QuakeCount(seqs, quals, k, integer: false);
        double cutoff = 0;
        double[]? atCutoffs = null;
        if (perAt)
        {
            if (options.AtCutoffs is { } given)
            {
                if (given.Count != k + 1) throw new ArgumentException($"AtCutoffs must hold k+1 = {k + 1} cut-offs.", nameof(options));
                if (given.Any(v => v < 0 || double.IsNaN(v))) throw new ArgumentOutOfRangeException(nameof(options), "AtCutoffs must be >= 0.");
                atCutoffs = given.ToArray();
            }
            else atCutoffs = EstimateQuakeCutoffPerAt(counts, k, options.Ratio, options.GcModelSampleSize);
        }
        else if (options.Cutoff is double explicitCutoff)
        {
            if (explicitCutoff < 0 || double.IsNaN(explicitCutoff)) throw new ArgumentOutOfRangeException(nameof(options), "Cutoff must be >= 0.");
            cutoff = explicitCutoff;
        }
        else
        {
            var ordered = counts.OrderBy(kv => kv.Key, StringComparer.Ordinal).Select(kv => kv.Value).ToList();
            cutoff = options.IntegerCounts
                ? EstimateQuakeCutoffInteger(ordered, options.Ratio).Cutoff
                : QuakeRPrint7(EstimateQuakeCutoff(ordered, options.Ratio, options.ModelSampleSize).Cutoff);
        }

        var trusted = new HashSet<string>(StringComparer.Ordinal);
        long at = 0, gc = 0;
        foreach (var (kmer, count) in counts)
        {
            if (count < (atCutoffs is null ? cutoff : atCutoffs[QuakeAtCount(kmer)])) continue;
            trusted.Add(kmer);
            trusted.Add(QuakeReverseComplement(kmer));
            int a = QuakeAtCount(kmer);
            at += a; gc += k - a;
        }

        var prior = new double[4];
        prior[0] = at + gc == 0 ? 0.25 : (double)at / (at + gc) / 2.0;
        prior[1] = .5 - prior[0]; prior[2] = prior[1]; prior[3] = prior[0];

        var ntnt = new double[QuakeMaxQuality][][];
        for (int q = 0; q < QuakeMaxQuality; q++)
        {
            ntnt[q] = new double[4][];
            for (int i = 0; i < 4; i++)
            {
                ntnt[q][i] = new double[4];
                for (int j = 0; j < 4; j++) if (i != j) ntnt[q][i][j] = 1.0 / 3.0;
            }
        }

        var ctx = new QuakeContext(k, trusted, ntnt, prior, options);
        if (options.LearnErrorModel) QuakeLearn(seqs, quals, ctx);

        var output = new List<QuakeRead>();
        for (int r = 0; r < seqs.Length; r++)
        {
            string corseq = QuakeCorrectRead(seqs[r], quals[r], ctx, learning: false, out _);
            string original = seqs[r];
            if (corseq.Length >= options.MinReadLength)
            {
                var qual = qualities[r].ToCharArray();
                bool corrected = false;
                for (int i = 0; i < corseq.Length; i++)
                    if (corseq[i] != original[i]) { corrected = true; qual[i] = (char)(options.PhredOffset + 2); }
                int trim = original.Length - corseq.Length;
                QuakeReadStatus status;
                if (corrected) status = trim > 0 ? QuakeReadStatus.CorrectedAndTrimmed : QuakeReadStatus.Corrected;
                else status = trim > 0 ? QuakeReadStatus.Trimmed : QuakeReadStatus.Validated;
                output.Add(new QuakeRead(r, corseq, new string(qual, 0, corseq.Length), status));
            }
            else if (options.KeepUncorrected)
                output.Add(new QuakeRead(r, original, qualities[r], QuakeReadStatus.Removed));
        }

        return new QuakeResult(output, cutoff, CountCanonical(trusted), atCutoffs);
    }

    /// <summary>Quake's reverse complement: ACGT complemented, every other symbol N.</summary>
    private static string QuakeReverseComplement(string s) => SequenceExtensions.ReverseComplementAcgt(s, 'N');

    private static int CountCanonical(HashSet<string> both)
    {
        int n = 0;
        foreach (var s in both) if (string.CompareOrdinal(s, QuakeReverseComplement(s)) <= 0) n++;
        return n;
    }

    private sealed class QuakeContext(int k, HashSet<string> trusted, double[][][] ntnt, double[] prior, QuakeOptions options)
    {
        public int K = k;
        public HashSet<string> Trusted = trusted;
        public double[][][] Ntnt = ntnt;
        public double[] Prior = prior;
        public QuakeOptions Options = options;
    }

    /// <summary>learn_errors + regress_probs: count strictly filtered corrections per (quality, actual, observed), smooth over quality with a Gaussian kernel (σ = 2).</summary>
    private static void QuakeLearn(string[] seqs, int[][] quals, QuakeContext ctx)
    {
        var counts = new long[QuakeMaxQuality, 4, 4];
        long samples = 0;
        for (int r = 0; r < seqs.Length && samples <= 200000; r++)
        {
            string corseq = QuakeCorrectRead(seqs[r], quals[r], ctx, learning: true, out var corrections);
            if (corseq.Length < ctx.Options.MinReadLength || corrections is null) continue;
            foreach (var (index, to) in corrections)
            {
                int obs = "ACGT".IndexOf(seqs[r][index]);
                if (obs < 0) continue;
                counts[quals[r][index], to, obs]++;
                samples++;
            }
        }

        const double sigma2 = 4.0;
        var actual = new double[QuakeMaxQuality, 4];
        for (int q = 1; q < QuakeMaxQuality; q++)
            for (int i = 0; i < 4; i++)
                for (int j = 0; j < 4; j++) actual[q, i] += counts[q, i, j];
        for (int q = 1; q < QuakeMaxQuality; q++)
            for (int i = 0; i < 4; i++)
                for (int j = 0; j < 4; j++)
                {
                    double num = 0, den = 0;
                    for (int qr = 1; qr < QuakeMaxQuality; qr++)
                    {
                        double w = Math.Exp(-Math.Pow(qr - q, 2) / (2 * sigma2));
                        num += counts[qr, i, j] * w;
                        den += actual[qr, i] * w;
                    }

                    if (den > 0) ctx.Ntnt[q][i][j] = num / den; // den == 0: nothing observed for this target base, keep 1/3
                }
    }

    private static bool QuakeTrusted(int[] seq, int start, QuakeContext ctx)
    {
        var chars = new char[ctx.K];
        for (int i = 0; i < ctx.K; i++)
        {
            int v = seq[start + i];
            if (v >= 4) return false;
            chars[i] = "ACGT"[v];
        }

        return ctx.Trusted.Contains(new string(chars));
    }

    /// <summary>correct_reads inner loop for one read: untrusted k-mers, quick_trim, Read::correct. Returns the output sequence; <paramref name="corrections"/> = the final correction list (null when none).</summary>
    private static string QuakeCorrectRead(string ntseq, int[] qualInt, QuakeContext ctx, bool learning, out List<(int index, int to)>? corrections)
    {
        corrections = null;
        int k = ctx.K, n = ntseq.Length;
        var iseq = new int[n];
        for (int i = 0; i < n; i++) iseq[i] = "ACGTN".IndexOf(ntseq[i]);
        var untrusted = new List<int>();
        int trimLength;
        if (n < ctx.Options.MinReadLength) trimLength = 0;
        else
        {
            for (int i = 0; i + k <= n; i++)
                if (!QuakeTrusted(iseq, i, ctx)) untrusted.Add(i);
            // quick_trim (edit.cpp): BWA 3' trim on the raw quality
            long cur = 0, max = 0; // -t near int.MaxValue overflows an int sum
            trimLength = n;
            for (int i = n - 1; i >= 0; i--)
            {
                cur += ctx.Options.TrimQuality - qualInt[i];
                if (cur > max) { max = cur; trimLength = i; }
            }

            for (int i = untrusted.Count - 1; i >= 0; i--)
                if (untrusted[i] > trimLength - k) untrusted.RemoveAt(untrusted.Count - 1);
        }

        if (untrusted.Count == 0) return ntseq.Substring(0, trimLength);
        var read = new QuakeReadState(iseq, qualInt, untrusted, trimLength, ctx);
        string result = read.Correct(learning);
        corrections = read.FinalCorrections;
        return result;
    }

    private sealed class QuakeCorrected
    {
        public List<(int index, int to)> Corrections = new();
        public bool[] Untrusted = Array.Empty<bool>();
        public float Likelihood;
        public int RegionEdits;
        public long Order;
    }

    /// <summary>Quake <c>Read</c>: sequence, base probabilities and the connected-component corrector.</summary>
    private sealed class QuakeReadState
    {
        private readonly QuakeContext _ctx;
        private readonly int[] _seq;
        private readonly int[] _quals;
        private readonly float[] _prob;
        private readonly List<int> _untrusted;
        private readonly int _readLength;
        private readonly int _trimLength;
        private float _globalLike = 1.0f;
        private QuakeCorrected? _trustedRead;
        private const int ExpandRegion = 1;

        public List<(int index, int to)>? FinalCorrections => _trustedRead?.Corrections;

        public QuakeReadState(int[] iseq, int[] qualInt, List<int> untrusted, int readLength, QuakeContext ctx)
        {
            _ctx = ctx;
            _readLength = readLength;
            _trimLength = readLength;
            _seq = new int[readLength];
            _quals = new int[readLength];
            _prob = new float[readLength];
            _untrusted = untrusted;
            for (int i = 0; i < readLength; i++)
            {
                _seq[i] = iseq[i];
                _quals[i] = qualInt[i];
                if (_quals[i] >= QuakeMaxQuality)
                    throw new ArgumentException($"Quality value {_quals[i]} is not below the maximum {QuakeMaxQuality} supported by Quake.");
                _prob[i] = (float)QuakeBaseProbability(_quals[i]);
            }
        }

        private string PrintCorrected(List<(int index, int to)> cor, int printNt)
        {
            var sb = new System.Text.StringBuilder();
            for (int i = 0; i < printNt; i++)
            {
                int to = -1;
                foreach (var c in cor) if (c.index == i) to = c.to;
                sb.Append("ACGTN"[to != -1 ? to : _seq[i]]);
            }

            return sb.ToString();
        }

        public string Correct(bool learning)
        {
            int k = _ctx.K;
            var ccs = new List<List<int>> { new() { _untrusted[0] } };
            for (int i = 1; i < _untrusted.Count; i++)
            {
                if (_untrusted[i - 1] + k - 1 < _untrusted[i]) ccs.Add(new List<int>());
                ccs[^1].Add(_untrusted[i]);
            }

            var multi = new List<(int index, int to)>();
            foreach (var cc in ccs)
            {
                var chop = ErrorRegionChop(cc);
                int chopCode = CorrectCc(chop, cc, learning);
                if (chopCode > 0)
                {
                    var big = ErrorRegion(cc);
                    if (chop.Count == big.Count)
                        return PrintCorrected(multi, chopCode == 1 ? chop[0] : cc[0]);
                    int bigCode = CorrectCc(big, cc, learning);
                    if (bigCode == 1)
                        return PrintCorrected(multi, chopCode == 1 ? chop[0] : big[0]);
                    if (bigCode == 2 || bigCode == 3)
                        return PrintCorrected(multi, cc[0]);
                }

                _globalLike *= _trustedRead!.Likelihood;
                multi.AddRange(_trustedRead.Corrections);
            }

            _trustedRead = new QuakeCorrected { Corrections = multi, Untrusted = _trustedRead!.Untrusted, Likelihood = _globalLike };
            return PrintCorrected(multi, _trimLength);
        }

        private List<int> ErrorRegion(List<int> sub)
        {
            int k = _ctx.K;
            var region = new List<int>();
            if (!UntrustedIntersect(sub, region)) UntrustedUnion(sub, region);
            int f = region[0], b = region[^1];
            if (k - 1 >= f) for (int i = f - 1; i >= 0; i--) region.Add(i);
            if (_trimLength - k <= b) for (int i = b + 1; i < _trimLength; i++) region.Add(i);
            return region;
        }

        private List<int> ErrorRegionChop(List<int> sub)
        {
            int k = _ctx.K;
            var region = new List<int>();
            if (!UntrustedIntersect(sub, region)) UntrustedUnion(sub, region);

            int rightLeftKmer = sub[0] - 1;
            if (rightLeftKmer >= 0)
            {
                var chopped = region.Where(r => r > rightLeftKmer + k - 1).ToList();
                region = chopped;
                for (int er = 0; er < ExpandRegion; er++)
                {
                    int pre = region[0] - (er + 1); // region is never empty here for a non-chopped-away component (as Quake)
                    if (pre >= 0 && (_prob[pre] < .99 || _prob[pre] <= _prob[pre + 1])) region.Insert(0, pre);
                }
            }
            else
            {
                for (int i = region[0] - 1; i >= 0; i--) region.Add(i);
            }

            int leftRightKmer = sub[^1] + 1;
            if (leftRightKmer + k - 1 < _trimLength)
                region = region.Where(r => r < leftRightKmer).ToList();
            else
                for (int i = region[^1] + 1; i < _trimLength; i++) region.Add(i);
            return region;
        }

        private bool UntrustedIntersect(List<int> sub, List<int> region)
        {
            int k = _ctx.K, start = 0, end = _readLength - 1;
            foreach (int u in sub)
            {
                if (start <= u + k - 1 && u <= end) { start = Math.Max(start, u); end = Math.Min(end, u + k - 1); }
                else return false;
            }

            for (int i = start; i <= end; i++) region.Add(i);
            return true;
        }

        private void UntrustedUnion(List<int> sub, List<int> region)
        {
            var set = new SortedSet<int>();
            foreach (int u in sub) for (int i = u; i < u + _ctx.K; i++) set.Add(i);
            region.AddRange(set);
        }

        /// <summary>Quake <c>quality_quicksort</c> (Hoare partition, as written): lowest base probability first.</summary>
        private void QualitySort(List<int> idx, int left, int right)
        {
            int i = left, j = right;
            float pivot = _prob[idx[(left + right) / 2]];
            while (i <= j)
            {
                while (_prob[idx[i]] < pivot) i++;
                while (_prob[idx[j]] > pivot) j--;
                if (i <= j) { (idx[i], idx[j]) = (idx[j], idx[i]); i++; j--; }
            }

            if (left < j) QualitySort(idx, left, j);
            if (i < right) QualitySort(idx, i, right);
        }

        private float Like(float parentLike, bool first, int edit, int nt)
        {
            double prior = _ctx.Prior[nt];
            if (_seq[edit] < 4)
            {
                double p = _prob[edit];
                double core = (1.0 - p) * _ctx.Ntnt[_quals[edit]][nt][_seq[edit]] * prior / (p * _ctx.Prior[_seq[edit]]);
                return first ? (float)core : (float)(parentLike * (1.0 - p) * _ctx.Ntnt[_quals[edit]][nt][_seq[edit]] * prior / (p * _ctx.Prior[_seq[edit]]));
            }

            return first ? (float)(prior / (1.0 / 3.0)) : (float)(parentLike * prior / (1.0 / 3.0));
        }

        private bool CheckTrust(QuakeCorrected cr)
        {
            if (cr.Corrections.Count == 0) return false;
            var save = new List<int>();
            foreach (var c in cr.Corrections) { save.Add(_seq[c.index]); _seq[c.index] = c.to; }
            int k = _ctx.K;
            int edit = cr.Corrections[^1].index;
            int start = Math.Max(0, edit - k + 1), end = Math.Min(edit, _trimLength - k);
            for (int i = start; i <= end; i++) cr.Untrusted[i] = !QuakeTrusted(_seq, i, _ctx);
            for (int i = 0; i < cr.Corrections.Count; i++) _seq[cr.Corrections[i].index] = save[i];
            return !cr.Untrusted.Any(u => u);
        }

        /// <summary>Read::correct_cc. Returns 0 corrected, 1 ambiguous, 2 full queue / quit early, 3 empty queue or region.</summary>
        private int CorrectCc(List<int> regionIn, List<int> sub, bool learning)
        {
            int k = _ctx.K;
            var region = new List<int>(regionIn);
            if (region.Count > 0) QualitySort(region, 0, region.Count - 1); else return 3;

            int nt99 = 0, nonAcgt = 0;
            foreach (int r in region)
            {
                if (_prob[r] < .99) nt99++;
                if (_seq[r] >= 4) nonAcgt++;
            }

            double mylike = QuakeMinLike, myglobal = QuakeMinLike, myspread = QuakeSpread;
            if (learning)
            {
                if (nt99 >= 8 || nonAcgt > 1) return 2;
                mylike = QuakeLearningMinLike; myglobal = QuakeLearningMinLike; myspread = QuakeSpread / 2.0;
            }
            else if (nt99 >= 13 || nonAcgt > 2) return 2;
            else if (nt99 >= 11) mylike = .05;
            else if (nt99 >= 9) mylike = .001;

            var cpq = new PriorityQueue<QuakeCorrected, (float, int, long)>();
            long order = 0;
            void Push(QuakeCorrected c)
            {
                c.Order = order++;
                cpq.Enqueue(c, (-c.Likelihood, c.RegionEdits, c.Order));
            }

            var bit = new bool[_trimLength + 1];
            foreach (int u in sub) bit[u] = true;

            bool added = true;
            for (int re = 0; re < region.Count && added; re++)
            {
                int edit = region[re];
                added = false;
                for (int nt = 0; nt < 4; nt++)
                {
                    if (_seq[edit] == nt) continue;
                    var next = new QuakeCorrected { Untrusted = (bool[])bit.Clone(), Likelihood = Like(0, true, edit, nt), RegionEdits = re + 1 };
                    next.Corrections.Add((edit, nt));
                    Push(next);
                    added = true;
                }
            }

            _trustedRead = null;
            float trustedLikelihood = 0;
            bool ambiguous = false;
            while (cpq.Count > 0)
            {
                if (cpq.Count > QuakeMaxQueue) { _trustedRead = null; break; }
                var cr = cpq.Dequeue();
                if (_trustedRead != null)
                {
                    if (cr.Likelihood < trustedLikelihood * myspread) break;
                }
                else if (cr.Likelihood < mylike || _globalLike * cr.Likelihood < myglobal) break;

                int untrustedCount = cr.Untrusted.Count(u => u);
                if (CheckTrust(cr))
                {
                    if (_trustedRead == null) { _trustedRead = cr; trustedLikelihood = cr.Likelihood; }
                    else { ambiguous = true; _trustedRead = null; break; }
                }

                if ((cr.Untrusted.Count(u => u) - untrustedCount) * 3 < k)
                {
                    bool add = true;
                    for (int re = cr.RegionEdits; re < region.Count && add; re++)
                    {
                        int edit = region[re];
                        add = false;
                        for (int nt = 0; nt < 4; nt++)
                        {
                            if (_seq[edit] == nt) continue;
                            float like = Like(cr.Likelihood, false, edit, nt);
                            if (_trustedRead != null)
                            {
                                if (like < trustedLikelihood * myspread) continue;
                            }
                            else if (like < mylike * myspread || _globalLike * like < myglobal * myspread) continue;

                            var next = new QuakeCorrected { Untrusted = (bool[])cr.Untrusted.Clone(), Likelihood = like, RegionEdits = re + 1, Corrections = new List<(int, int)>(cr.Corrections) };
                            next.Corrections.Add((edit, nt));
                            Push(next);
                            add = true;
                        }
                    }
                }
            }

            if (_trustedRead != null) return 0;
            if (ambiguous) return 1;
            return cpq.Count > QuakeMaxQueue ? 2 : 3;
        }
    }
}
