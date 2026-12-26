using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>Switches of <c>sga preqc</c> with the defaults of SGA 0.10.15.</summary>
public sealed record SgaPreqcOptions
{
    /// <summary><c>--simple</c>: only the metrics that need no FM-index (<c>QualityScores</c>).</summary>
    public bool Simple { get; init; }

    /// <summary><c>--diploid-reference-mode</c>: the reads are a reference genome; only the branch classification.</summary>
    public bool DiploidReferenceMode { get; init; }

    /// <summary><c>--force-EM</c>: go on when the coverage mixture model does not converge.</summary>
    public bool ForceEm { get; init; }

    /// <summary><c>--max-contig-length</c> (50000): contig extension of the de Bruijn simulation stops here.</summary>
    public int MaxContigLength { get; init; } = 50000;

    /// <summary><c>--reference</c>: sequences for the reference GC proportions, or null.</summary>
    public IReadOnlyList<string>? Reference { get; init; }
}

public static partial class SequenceAssembler
{
    #region sga preqc (SGA/preqc.cpp, Util/{SGAStats,BloomFilter,KmerDistribution}.cpp, Thirdparty/MurmurHash3.cpp, rapidjson PrettyWriter)

    /// <summary>
    /// <c>sga preqc</c> (SGA 0.10.15): the JSON report of pre-assembly quality measures — quality scores, genome size, branch classification, simulated assembly, GC, fragment sizes, k-mer depth,
    /// first-error position, errors per base, unipath lengths and PCR duplicates. The program draws its samples with an unseeded <c>rand()</c> (glibc, seed 1) and one thread, so the text equals its standard output.
    /// Reads of pairs are adjacent (0/1, 2/3, ...), as the program assumes.
    /// </summary>
    /// <param name="reads">Reads in file order (A, C, G, T; with <see cref="SgaPreqcOptions.Simple"/> any sequence).</param>
    /// <param name="options">Switches (null = program defaults).</param>
    /// <exception cref="ArgumentException">A read is null, empty or (unless simple) not A, C, G, T; fewer than two reads.</exception>
    /// <exception cref="InvalidOperationException">The coverage model does not converge (the program exits) or an assertion of the program fails.</exception>
    public static string SgaPreqc(IReadOnlyList<SgaRead> reads, SgaPreqcOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(reads);
        var opt = options ?? new SgaPreqcOptions();
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(opt.MaxContigLength);
        for (int i = 0; i < reads.Count; i++)
            if (reads[i].Id is null || string.IsNullOrEmpty(reads[i].Sequence))
                throw new ArgumentException($"Read {i} is null or empty.", nameof(reads));

        string[] seqs = opt.Simple ? [] : SgaValidateReads(reads, nameof(reads));
        if (!opt.Simple && seqs.Length < 2)
            throw new ArgumentException("sga preqc needs at least two reads (the program divides by the number of pairs).", nameof(reads));

        var random = new Infrastructure.GlibcRandom(1);
        var json = new SgaJsonWriter();
        json.StartObject();
        SgaPreqcQuality(json, reads, random);
        if (!opt.Simple)
        {
            var run = new SgaPreqcRun(new ReadFmIndex(seqs), seqs, random, opt);
            if (!opt.DiploidReferenceMode)
            {
                var estimates = run.GenomeSize(json);
                run.BranchClassification(json, estimates);
                run.DeBruijnSimulation(json, estimates);
                run.GcDistribution(json);
                run.FragmentSizes(json);
                run.KmerCoverage(json);
                run.FirstErrorPosition(json);
                run.ErrorsPerBase(json);
                run.UnipathLength(json);
                run.DuplicationRate(json);
            }
            else
            {
                run.ReferenceBranchClassification(json);
            }
        }

        json.EndObject();
        return json.ToString();
    }

    /// <summary><c>rapidjson::PrettyWriter</c> (4-space indent, doubles as <c>%g</c>).</summary>
    private sealed class SgaJsonWriter
    {
        private readonly StringBuilder _sb = new();
        private readonly Stack<(bool Array, int Count)> _levels = new();

        private void Prefix()
        {
            if (_levels.Count == 0)
                return;
            var (array, count) = _levels.Pop();
            if (array)
            {
                if (count > 0)
                    _sb.Append(',');
                _sb.Append('\n').Append(' ', 4 * (_levels.Count + 1));
            }
            else
            {
                if (count > 0)
                    _sb.Append(count % 2 == 0 ? ",\n" : ": ");
                else
                    _sb.Append('\n');
                if (count % 2 == 0)
                    _sb.Append(' ', 4 * (_levels.Count + 1));
            }

            _levels.Push((array, count + 1));
        }

        private void Open(char c, bool array)
        {
            Prefix();
            _sb.Append(c);
            _levels.Push((array, 0));
        }

        private void Close(char c)
        {
            var (_, count) = _levels.Pop();
            if (count > 0)
                _sb.Append('\n').Append(' ', 4 * _levels.Count);
            _sb.Append(c);
        }

        public void StartObject() => Open('{', false);
        public void EndObject() => Close('}');
        public void StartArray() => Open('[', true);
        public void EndArray() => Close(']');

        public void Name(string s)
        {
            Prefix();
            _sb.Append('"').Append(s).Append('"');
        }

        public void Int(long v)
        {
            Prefix();
            _sb.Append(v.ToString(CultureInfo.InvariantCulture));
        }

        public void Double(double v)
        {
            Prefix();
            string text;
            if (double.IsNaN(v))
                text = BitConverter.DoubleToInt64Bits(v) < 0 ? "-nan" : "nan";
            else if (double.IsPositiveInfinity(v))
                text = "inf";
            else if (double.IsNegativeInfinity(v))
                text = "-inf";
            else
                text = CppDouble(v);
            _sb.Append(text);
        }

        public void IntArray(string name, IEnumerable<long> values)
        {
            Name(name);
            StartArray();
            foreach (long v in values)
                Int(v);
            EndArray();
        }

        public void DoubleArray(string name, IEnumerable<double> values)
        {
            Name(name);
            StartArray();
            foreach (double v in values)
                Double(v);
            EndArray();
        }

        public override string ToString() => _sb.ToString();
    }

    private static void SgaPreqcQuality(SgaJsonWriter json, IReadOnlyList<SgaRead> reads, Infrastructure.GlibcRandom random)
    {
        var checkedBases = new List<long>();
        var sum = new List<long>();
        var q30 = new List<long>();
        for (int n = 0; n < reads.Count && n < 10000000; n++)
        {
            var r = reads[n];
            string quality = r.Quality ?? string.Empty;
            if (!((double)random.Next() / int.MaxValue < 0.05) || quality.Length != r.Sequence.Length)
                continue;
            while (checkedBases.Count < quality.Length)
            {
                checkedBases.Add(0);
                sum.Add(0);
                q30.Add(0);
            }

            for (int i = 0; i < quality.Length; i++)
            {
                checkedBases[i]++;
                int q = quality[i] - 33;
                sum[i] += q;
                if (q >= 30)
                    q30[i]++;
            }
        }

        json.Name("QualityScores");
        json.StartObject();
        json.DoubleArray("mean_quality", checkedBases.Select((n, i) => (double)((float)sum[i] / n)));
        json.DoubleArray("fraction_q30", checkedBases.Select((n, i) => (double)((float)q30[i] / n)));
        json.EndObject();
    }

    private sealed record SgaModelParameters(int Mode, double[] Proportions, double[] Means, double[] RepeatNormalized);

    private sealed record SgaGenomeEstimates(double MeanReadStarts);

    private enum SgaBranchCall { NoCall, Error, Variant, Repeat }

    private readonly record struct SgaPosteriors(double Error, double Variant, double Repeat, SgaBranchCall Call);

    /// <summary>The metrics that sample the FM-index. Every sample's work depends only on the sampled read, so it is computed once per read and replayed in sample order.</summary>
    private sealed class SgaPreqcRun
    {
        private const int Mixtures = 10, MaxRepeatCopy = 9, DistributionSamples = 50000;
        private readonly ReadFmIndex _index;
        private readonly string[] _reads;
        private readonly Infrastructure.GlibcRandom _random;
        private readonly SgaPreqcOptions _opt;
        private readonly Dictionary<string, int> _counts = new(StringComparer.Ordinal);
        private readonly Dictionary<uint, double> _logFactorial = new();

        public SgaPreqcRun(ReadFmIndex index, string[] reads, Infrastructure.GlibcRandom random, SgaPreqcOptions opt)
        {
            _index = index;
            _reads = reads;
            _random = random;
            _opt = opt;
        }

        private int Sample() => _random.Next() % _reads.Length; // sampleRandomString: rand() % getNumStrings

        private int Single(string w) => _index.CountOccurrences(w);

        private int Both(string w)
        {
            if (!_counts.TryGetValue(w, out int n))
                _counts[w] = n = _index.CountOccurrencesBothStrands(w);
            return n;
        }

        // ------------------------------------------------------------ statistics (SGAStats)

        private double LogFactorial(uint k)
        {
            if (!_logFactorial.TryGetValue(k, out double v))
            {
                v = 0;
                for (uint i = k; i > 0; i--)
                    v += Math.Log(i);
                _logFactorial[k] = v;
            }

            return v;
        }

        private double LogPoisson(uint k, double m) => (double)k * Math.Log(m) - m - LogFactorial(k);

        private double LogBinomial(uint k, uint n, double p) => LogFactorial(n) - LogFactorial(k) - LogFactorial(n - k) + (k * Math.Log(p) + (n - k) * Math.Log(1 - p));

        private double LogBetaFunction(uint a, uint b) => LogFactorial(a - 1) + LogFactorial(b - 1) - LogFactorial(a + b - 1);

        private double LogBetaBinomial(uint k, uint n, uint a, uint b) =>
            LogFactorial(n) - LogFactorial(k) - LogFactorial(n - k) + LogBetaFunction(k + a, n - k + b) - LogBetaFunction(a, b);

        private static double AddLogs(double a, double b) => a > b ? a + Math.Log(1.0 + Math.Exp(b - a)) : b + Math.Log(1.0 + Math.Exp(a - b));

        // ------------------------------------------------------------ coverage model

        private int[] SampleDistribution(int k, out long sumReadLength)
        {
            var times = new int[_reads.Length];
            sumReadLength = 0;
            for (int i = 0; i < DistributionSamples; i++)
            {
                int r = Sample();
                sumReadLength += _reads[r].Length;
                times[r]++;
            }

            var histogram = new Dictionary<int, int>();
            for (int r = 0; r < _reads.Length; r++)
            {
                if (times[r] == 0)
                    continue;
                string s = _reads[r];
                for (int j = 0; j + k <= s.Length; j++)
                {
                    int c = Both(s.Substring(j, k));
                    histogram[c] = histogram.GetValueOrDefault(c) + times[r];
                }
            }

            var dense = new int[histogram.Count == 0 ? 0 : histogram.Keys.Max() + 1];
            foreach (var (c, n) in histogram)
                dense[c] = n;
            return dense;
        }

        private static int Count(int[] histogram, long c) => c < histogram.Length ? histogram[c] : 0;

        private SgaModelParameters Model(int[] histogram)
        {
            const int MaxCount = 10000;
            int localMin = 1;
            int localCount = Count(histogram, localMin);
            while (localMin < MaxCount)
            {
                int c = Count(histogram, localMin + 1);
                if (c > localCount)
                    break;
                localCount = c;
                localMin++;
            }

            int peak = 0, peakCount = 0;
            for (int i = localMin; i < MaxCount; i++)
                if (Count(histogram, i) > peakCount)
                {
                    peak = i;
                    peakCount = Count(histogram, i);
                }

            int mode = 0.5 * peakCount < Count(histogram, 2L * peak) ? 2 * peak : peak;

            var means = new double[Mixtures];
            var proportions = new double[Mixtures];
            means[0] = mode * 0.02;
            means[1] = mode / 2f;
            means[2] = mode;
            for (int i = 3; i < Mixtures; i++)
                means[i] = (double)(i - 1) * mode;
            Array.Fill(proportions, 1.0f / Mixtures);

            int max = mode * MaxRepeatCopy;
            var counts = new int[histogram.Length == 0 ? 0 : max + 1];
            for (int i = 0; i < counts.Length; i++)
                counts[i] = Count(histogram, i);

            var mixtureCounts = new double[Mixtures];
            var logP = new double[Mixtures];
            double errorSum = 0, errorN = 0;
            double previous = -double.MaxValue;
            int iteration = 0;
            while (iteration++ < 30)
            {
                Array.Clear(mixtureCounts);
                for (int c = 1; c < counts.Length; c++)
                {
                    int n = counts[c];
                    double total = 0;
                    for (int i = 0; i < Mixtures; i++)
                    {
                        logP[i] = LogPoisson((uint)c, means[i]) + Math.Log(1 / (1 - Math.Exp(-means[i]))) + Math.Log(proportions[i]);
                        total = i == 0 ? logP[i] : AddLogs(total, logP[i]);
                    }

                    for (int i = 0; i < Mixtures; i++)
                    {
                        logP[i] -= total;
                        mixtureCounts[i] += Math.Exp(logP[i]) * n;
                    }

                    errorSum += (double)c * n * Math.Exp(logP[0]);
                    errorN += n * Math.Exp(logP[0]);
                }

                double sum = 0;
                for (int i = 0; i < Mixtures; i++)
                    sum += mixtureCounts[i];
                for (int i = 0; i < Mixtures; i++)
                    proportions[i] = mixtureCounts[i] / sum;
                means[0] = errorSum / errorN;

                double sumLl = 0;
                for (int c = 1; c < counts.Length; c++)
                {
                    double partial = 0;
                    for (int i = 0; i < Mixtures; i++)
                    {
                        double ll = LogPoisson((uint)c, means[i]) + Math.Log(1 / (1 - Math.Exp(-means[i]))) + Math.Log(proportions[i]);
                        partial = i == 0 ? ll : AddLogs(partial, ll);
                    }

                    partial *= counts[c];
                    sumLl += partial;
                }

                double improvement = (sumLl - previous) / Math.Abs(sumLl);
                if (improvement < 0.00001)
                    break;
                previous = sumLl;
            }

            if (iteration == 30 && !_opt.ForceEm) // as written: a model that runs through all iterations is not reported
                throw new InvalidOperationException("sga preqc: the coverage model did not converge (--force-EM goes on).");

            double repeat = 0.0;
            for (int r = 3; r < Mixtures; r++)
                repeat += proportions[r];
            var normalized = new double[Mixtures];
            for (int r = 3; r < Mixtures; r++)
                normalized[r] = proportions[r] / repeat;
            return new SgaModelParameters(mode, proportions, means, normalized);
        }

        private double ProbabilityDiploidCopy(SgaModelParameters p, int c)
        {
            var logP = new double[Mixtures];
            double total = 0;
            for (int i = 0; i < Mixtures; i++)
            {
                logP[i] = LogPoisson((uint)c, p.Means[i]) + Math.Log(1 / (1 - Math.Exp(-p.Means[i]))) + Math.Log(p.Proportions[i]);
                total = i == 0 ? logP[i] : AddLogs(total, logP[i]);
            }

            return Math.Exp(logP[2] - total);
        }

        private double[] UniqueByCount(SgaModelParameters p)
        {
            var table = new double[3 * p.Mode];
            for (int c = 4; c < table.Length; c++)
                table[c] = ProbabilityDiploidCopy(p, c);
            return table;
        }

        // ------------------------------------------------------------ de Bruijn neighbourhood

        private sealed record Neighbors(int[] Total, int[] BothStrands, string Extensions);

        private Neighbors NeighborData(string kmer)
        {
            string forward = kmer[1..];
            string reverse = ReverseComplement(kmer)[..^1];
            var total = new int[5];
            var both = new int[5];
            var extensions = new StringBuilder(4);
            for (int b = 0; b < 4; b++)
            {
                int f = Single(forward + "ACGT"[b]);
                int r = Single("TGCA"[b] + reverse);
                total[b + 1] = f + r;
                if (f >= 1 && r >= 1)
                {
                    both[b + 1] = f + r;
                    extensions.Append("ACGT"[b]);
                }
            }

            return new Neighbors(total, both, extensions.ToString());
        }

        /// <summary><c>AlphaCount::getSorted</c>: <c>$ACGT</c> ranks by descending count (stable for five elements).</summary>
        private static int[] Sorted(int[] counts) => Enumerable.Range(0, 5).OrderByDescending(i => counts[i]).ToArray();

        private SgaPosteriors Classify(SgaModelParameters p, SgaGenomeEstimates genome, string kmer, Neighbors n, int[] sorted)
        {
            uint higher = (uint)n.BothStrands[sorted[0]], lower = (uint)n.BothStrands[sorted[1]];
            int delta = (int)(higher + lower) - Both(kmer + n.Extensions[0]) - Both(kmer + n.Extensions[1]);
            if (delta < 0)
                throw new InvalidOperationException("SGA assertion delta >= 0 failed.");

            uint total = higher + lower;
            double uniqueDelta = genome.MeanReadStarts + p.Means[0] * p.Proportions[0];
            double deltaError = LogPoisson((uint)delta, uniqueDelta);
            double balanceError = LogBetaBinomial(higher, total, 50, 1);
            double balanceVariant = LogBinomial(higher, total, 0.5);
            double deltaRepeat = 0.0;
            for (int r = 1; r < MaxRepeatCopy - 2; r++)
            {
                // as written: the normalised proportion itself is used as a log probability
                double copies = p.RepeatNormalized[r + 2] + LogPoisson((uint)delta, (double)r * p.Mode);
                deltaRepeat = r == 1 ? copies : AddLogs(deltaRepeat, copies);
            }

            double balanceRepeat = LogBetaBinomial(higher, total, 5, 1);
            double prior = Math.Log(1.0 / 3);
            double s1 = deltaError + balanceError + prior;
            double s2 = deltaError + balanceVariant + prior;
            double s3 = deltaRepeat + balanceRepeat + prior;
            double sum = AddLogs(AddLogs(s1, s2), s3);
            double error = Math.Exp(s1 - sum), variant = Math.Exp(s2 - sum), repeat = Math.Exp(s3 - sum);

            double max = 0;
            var call = SgaBranchCall.NoCall;
            if (error > max)
            {
                max = error;
                call = SgaBranchCall.Error;
            }

            if (variant > max)
            {
                max = variant;
                call = SgaBranchCall.Variant;
            }

            if (repeat > max)
                call = SgaBranchCall.Repeat;
            return new SgaPosteriors(error, variant, repeat, call);
        }

        // ------------------------------------------------------------ report sections

        public SgaGenomeEstimates GenomeSize(SgaJsonWriter json)
        {
            const int K = 31;
            int[] histogram = SampleDistribution(K, out long sumReadLength);
            var p = Model(histogram);
            double errorProportion = p.Proportions[0];
            ulong averageLength = (ulong)sumReadLength / DistributionSamples;
            double totalKmers = unchecked((ulong)_reads.Length * (averageLength - K + 1));
            double correctedMode = p.Mode / (1.0 - errorProportion);
            double quotient = totalKmers / correctedMode;
            ulong size = quotient >= 0 && quotient < 1.8e19 ? (ulong)quotient : 0x8000000000000000UL; // cvttsd2si of an out-of-range value
            json.Name("GenomeSize");
            json.StartObject();
            json.Name("k");
            json.Int(K);
            json.Name("size");
            json.Int(unchecked((long)size));
            json.EndObject();
            return new SgaGenomeEstimates((double)_reads.Length / size);
        }

        public void BranchClassification(SgaJsonWriter json, SgaGenomeEstimates genome)
        {
            json.Name("BranchClassification");
            json.StartArray();
            for (int k = 21; k <= 71; k += 5)
            {
                var p = Model(SampleDistribution(k, out _));
                if (p.Mode < 15)
                    continue;
                double[] unique = UniqueByCount(p);
                var perRead = new (double Single, SgaPosteriors Posterior)[]?[_reads.Length];
                double errors = 0, variants = 0, repeats = 0, kmers = 0;
                for (int i = 0; i < 1000000; i++)
                {
                    int r = Sample();
                    var steps = perRead[r] ??= BranchSteps(_reads[r], k, unique, p, genome);
                    foreach (var (single, posterior) in steps)
                    {
                        errors += single * posterior.Error;
                        variants += single * posterior.Variant;
                        repeats += single * posterior.Repeat;
                        kmers += single;
                    }
                }

                json.StartObject();
                json.Name("k");
                json.Int(k);
                json.Name("mode");
                json.Int(p.Mode);
                json.Name("num_kmers");
                json.Double(kmers);
                json.Name("num_error_branches");
                json.Double(errors);
                json.Name("num_variant_branches");
                json.Double(variants);
                json.Name("num_repeat_branches");
                json.Double(repeats);
                json.Name("variant_rate");
                json.Double(variants > 0 ? kmers / variants : kmers);
                json.Name("repeat_rate");
                json.Double(repeats > 0 ? kmers / repeats : 10e-9);
                json.EndObject();
            }

            json.EndArray();
        }

        private (double, SgaPosteriors)[] BranchSteps(string s, int k, double[] unique, SgaModelParameters p, SgaGenomeEstimates genome)
        {
            var steps = new List<(double, SgaPosteriors)>();
            for (int j = 0; j + k <= s.Length; j++)
            {
                string kmer = s.Substring(j, k);
                int count = Both(kmer);
                if (count >= unique.Length)
                    continue;
                double single = unique[count];
                if (single < 0.90)
                    continue;
                var n = NeighborData(kmer);
                var posterior = n.Extensions.Length > 1 ? Classify(p, genome, kmer, n, Sorted(n.BothStrands)) : default;
                steps.Add((single, posterior));
                if (posterior.Call is SgaBranchCall.Variant or SgaBranchCall.Repeat)
                    break;
            }

            return steps.ToArray();
        }

        public void DeBruijnSimulation(SgaJsonWriter json, SgaGenomeEstimates genome)
        {
            const int Samples = 20000;
            json.Name("SimulateAssembly");
            json.StartArray();
            for (int k = 21; k <= 91; k += 5)
            {
                var filter = new SgaBloomFilter(5UL * (ulong)_opt.MaxContigLength * Samples, 3, _random);
                var p = Model(SampleDistribution(k, out _));
                double[] unique = UniqueByCount(p);
                json.StartObject();
                json.Name("k");
                json.Int(k);
                json.Name("mode");
                json.Int(p.Mode);
                json.Name("walk_lengths");
                json.StartArray();
                var walks = new Dictionary<int, ulong[][]>();
                for (int i = 0; i < Samples; i++)
                {
                    int r = Sample();
                    string s = _reads[r];
                    if (s.Length < k)
                        continue;
                    string start = s[..k];
                    int count = Both(start);
                    if (count >= 3 * p.Mode || unique[count] < 0.50)
                        continue;
                    string rc = ReverseComplement(start);
                    if (filter.Test(filter.Hash(string.CompareOrdinal(start, rc) < 0 ? start : rc)))
                        continue;
                    if (!walks.TryGetValue(r, out var walk))
                        walks[r] = walk = SimulatedWalk(start, k, p, genome).Select(filter.Hash).ToArray();
                    int inFilter = 0;
                    foreach (var positions in walk)
                    {
                        if (filter.Test(positions))
                            inFilter++;
                        else
                            filter.Add(positions);
                    }

                    if ((double)inFilter / walk.Length < 0.2)
                        json.Int(walk.Length);
                }

                json.EndArray();
                json.EndObject();
            }

            json.EndArray();
        }

        /// <summary>The k-mers reached in both directions from <paramref name="start"/>, as the canonical keys in the order of the program's <c>std::set</c>.</summary>
        private string[] SimulatedWalk(string start, int k, SgaModelParameters p, SgaGenomeEstimates genome)
        {
            var set = new SortedSet<string>(StringComparer.Ordinal);
            for (int dir = 0; dir <= 1; dir++)
            {
                string current = dir == 0 ? start : ReverseComplement(start);
                set.Add(current);
                bool done = false;
                while (!done && set.Count < _opt.MaxContigLength)
                {
                    var n = NeighborData(current);
                    char extension = '\0';
                    if (n.Extensions.Length < 2)
                    {
                        int best = Sorted(n.Total)[0];
                        if (n.Total[best] > 0)
                            extension = "$ACGT"[best];
                    }
                    else
                    {
                        var sorted = Sorted(n.BothStrands);
                        if (Classify(p, genome, current, n, sorted).Call is SgaBranchCall.Error or SgaBranchCall.Variant)
                            extension = "$ACGT"[sorted[0]];
                    }

                    if (extension != '\0')
                    {
                        current = current[1..] + extension;
                        if (!set.Add(current))
                            done = true;
                    }
                    else
                    {
                        done = true;
                    }
                }
            }

            return set.Select(kmer =>
            {
                string rc = ReverseComplement(kmer);
                return string.CompareOrdinal(kmer, rc) < 0 ? kmer : rc;
            }).ToArray();
        }

        public void GcDistribution(SgaJsonWriter json)
        {
            const int K = 31;
            const double BinSize = 0.05;
            int bins = (int)(1.0f / BinSize) + 1;
            var readSum = new double[bins];
            var referenceSum = new double[bins];
            long readN = 0, referenceN = 0;
            var gc = new List<double>();
            var coverage = new List<double>();
            for (int i = 0; i < 100000; i++)
            {
                string s = _reads[Sample()];
                if (s.Length < K)
                    continue;
                int cov = Both(s[..K]);
                if (cov == 1)
                    continue;
                int g = 0;
                foreach (char c in s)
                    if (c is 'C' or 'G')
                        g++;
                double fraction = (double)g / s.Length;
                readSum[(int)(fraction / BinSize)] += fraction;
                readN++;
                gc.Add(fraction);
                coverage.Add(cov);
            }

            if (_opt.Reference != null)
            {
                foreach (string record in _opt.Reference)
                {
                    for (int i = 0; i < record.Length; i += 100)
                    {
                        double g = 0, at = 0;
                        for (int j = i; j < i + 100 && j < record.Length; j++)
                        {
                            char c = char.ToUpperInvariant(record[j]);
                            if (c is 'C' or 'G')
                                g++;
                            else if (c is 'A' or 'T')
                                at++;
                        }

                        double fraction = g / (g + at);
                        if (double.IsNaN(fraction))
                            throw new InvalidOperationException("sga preqc: a reference window without A, C, G, T (the program indexes out of range).");
                        referenceSum[(int)(fraction / BinSize)] += fraction;
                        referenceN++;
                    }
                }
            }

            json.Name("GCDistribution");
            json.StartObject();
            json.DoubleArray("gc_bins", Enumerable.Range(0, bins).Select(i => i * BinSize + BinSize / 2));
            json.DoubleArray("read_gc_prop", readSum.Select(v => v / readN));
            if (_opt.Reference != null)
                json.DoubleArray("ref_gc_prop", referenceSum.Select(v => v / referenceN));
            json.DoubleArray("gc_samples", gc);
            json.DoubleArray("cov_samples", coverage);
            json.EndObject();
        }

        public void FragmentSizes(SgaJsonWriter json)
        {
            const int K = 51, MaxInsert = 1500;
            int pairs = _reads.Length / 2;
            var cache = new Dictionary<int, int>();
            var sizes = new List<long>();
            for (int i = 0; i < 100000; i++)
            {
                int pair = _random.Next() % pairs;
                if (!cache.TryGetValue(pair, out int size))
                {
                    string first = _reads[2 * pair], second = _reads[2 * pair + 1];
                    string start = first[..Math.Min(K, first.Length)];
                    string end = ReverseComplement(second[..Math.Min(K, second.Length)]);
                    int steps = 0;
                    bool found = false;
                    while (!found && steps < MaxInsert)
                    {
                        string extensions = RatioNeighbors(start, 1.0f);
                        if (extensions.Length == 0)
                            break;
                        start = start[1..] + extensions[0];
                        found = start == end;
                        steps++;
                    }

                    cache[pair] = size = found ? steps + K : -1;
                }

                if (size >= 0)
                    sizes.Add(size);
            }

            json.Name("FragmentSize");
            json.StartObject();
            json.IntArray("sizes", sizes);
            json.EndObject();
        }

        /// <summary><c>get_valid_dbg_neighbors_ratio</c> with <c>calculateDeBruijnExtensionsSingleIndex</c> in the sense direction.</summary>
        private string RatioNeighbors(string kmer, double ratio)
        {
            string pmer = kmer[1..];
            string reverse = ReverseComplement(pmer);
            Span<long> counts = stackalloc long[4];
            for (int b = 0; b < 4; b++)
            {
                // right extensions of the (k-1)-mer on this strand, and left extensions of its reverse complement (the complement base on the other strand)
                counts[b] = Single(pmer + "ACGT"[b]) + Single("TGCA"[b] + reverse);
            }

            long max = Math.Max(Math.Max(counts[0], counts[1]), Math.Max(counts[2], counts[3]));
            var sb = new StringBuilder(4);
            for (int b = 0; b < 4; b++)
                if (counts[b] > 0 && (double)counts[b] / max >= ratio)
                    sb.Append("ACGT"[b]);
            return sb.ToString();
        }

        public void KmerCoverage(SgaJsonWriter json)
        {
            const int K = 51;
            var histogram = new int[1001];
            var times = new int[_reads.Length];
            for (int i = 0; i < 10000; i++)
                times[Sample()]++;
            long total = 0;
            for (int r = 0; r < _reads.Length; r++)
            {
                if (times[r] == 0)
                    continue;
                string s = _reads[r];
                for (int j = 0; j + K <= s.Length; j++)
                {
                    int c = Both(s.Substring(j, K));
                    if (c <= 1000)
                    {
                        histogram[c] += times[r];
                        total += times[r];
                    }
                }
            }

            // getCutoffForProportion(0.95f) over the counts up to 1000
            int max = 1000;
            double cumulative = 0;
            for (int i = 0; i <= 1000; i++)
            {
                cumulative += (double)histogram[i] / total;
                if (cumulative > 0.95f)
                {
                    max = i;
                    break;
                }
            }

            json.Name("KmerDistribution");
            json.StartObject();
            json.Name("k");
            json.Int(K);
            json.Name("distribution");
            json.StartArray();
            for (int i = 1; i <= max; i++)
            {
                json.StartObject();
                json.Name("kmer-depth");
                json.Int(i);
                json.Name("count");
                json.Int(total == 0 ? 0 : histogram[i]);
                json.EndObject();
            }

            json.EndArray();
            json.EndObject();
        }

        public void FirstErrorPosition(SgaJsonWriter json)
        {
            const int K = 41;
            var positions = new List<long>();
            var errors = new List<long>();
            var cache = new (int Last, bool Error)?[_reads.Length];
            for (int i = 0; i < 100000; i++)
            {
                int r = Sample();
                if (cache[r] is not { } v)
                {
                    string s = _reads[r];
                    int last = 0;
                    bool error = false;
                    if (s.Length >= K && Both(s[..K]) >= 10)
                        for (int j = 1; j + K <= s.Length && !error; j++)
                        {
                            last = j;
                            error = Both(s.Substring(j, K)) < 3;
                        }

                    cache[r] = v = (last, error);
                }

                if (v.Last == 0)
                    continue;
                while (positions.Count <= v.Last)
                {
                    positions.Add(0);
                    errors.Add(0);
                }

                for (int j = 1; j <= v.Last; j++)
                    positions[j]++;
                if (v.Error)
                    errors[v.Last]++;
            }

            json.Name("FirstErrorPosition");
            json.StartObject();
            json.IntArray("indices", Enumerable.Range(1, Math.Max(0, positions.Count - 1)).Select(i => (long)i));
            json.IntArray("base_count", positions.Skip(1));
            json.IntArray("error_count", errors.Skip(1));
            json.EndObject();
        }

        public void ErrorsPerBase(SgaJsonWriter json)
        {
            const int K = 31;
            var positions = new List<long>();
            var errors = new List<long>();
            var cache = new bool[]?[_reads.Length];
            for (int i = 0; i < 100000; i++)
            {
                int r = Sample();
                string s = _reads[r];
                if (s.Length < K)
                    continue;
                var flags = cache[r];
                if (flags == null)
                {
                    var matches = SgaRetrieveMatches(_index, _reads, s, K, 50, 0.95, 2);
                    if (matches.Count == 0)
                    {
                        flags = [];
                    }
                    else
                    {
                        var alignment = new SgaMultipleAlignment(s);
                        foreach (var (match, overlap) in matches)
                            alignment.Add(match, overlap);
                        flags = alignment.QueryErrors();
                    }

                    cache[r] = flags;
                }

                while (positions.Count < flags.Length)
                {
                    positions.Add(0);
                    errors.Add(0);
                }

                for (int j = 0; j < flags.Length; j++)
                {
                    positions[j]++;
                    if (flags[j])
                        errors[j]++;
                }
            }

            json.Name("ErrorsPerBase");
            json.StartObject();
            json.IntArray("base_count", positions);
            json.IntArray("error_count", errors);
            json.EndObject();
        }

        public void UnipathLength(SgaJsonWriter json)
        {
            json.Name("UnipathLength");
            json.StartArray();
            for (int k = 16; k < 96; k += 5)
            {
                json.StartObject();
                json.Name("k");
                json.Int(k);
                json.Name("walk_lengths");
                json.StartArray();
                var cache = new Dictionary<int, int>();
                for (int i = 0; i < 1000; i++)
                {
                    int r = Sample();
                    string s = _reads[r];
                    if (s.Length < k)
                        continue;
                    if (!cache.TryGetValue(r, out int length))
                    {
                        var seen = new HashSet<string>(StringComparer.Ordinal);
                        string current = s[..k];
                        bool done = false;
                        while (!done)
                        {
                            seen.Add(current);
                            string extensions = RatioNeighbors(current, 0.9);
                            if (extensions.Length == 1)
                            {
                                current = current[1..] + extensions[0];
                                if (!seen.Contains(current))
                                    length++;
                                else
                                    done = true;
                            }
                            else
                            {
                                done = true;
                            }
                        }

                        cache[r] = length;
                    }

                    json.Int(length);
                }

                json.EndArray();
                json.EndObject();
            }

            json.EndArray();
        }

        /// <summary>The reads that start with <paramref name="prefix"/> (<c>findInterval("$" + prefix)</c> and <c>lookupLexoRank</c>).</summary>
        private IEnumerable<int> ReadsStartingWith(string prefix)
        {
            var (lo, hi) = _index.FindInterval(prefix);
            if (hi < lo)
                yield break;
            int first = _index.Forward.Occ(0, lo - 1), end = _index.Forward.Occ(0, hi);
            for (int rank = first; rank < end; rank++)
                yield return _index.Forward.ReadOfRank(rank);
        }

        public void DuplicationRate(SgaJsonWriter json)
        {
            const int K = 50;
            int pairs = _reads.Length / 2;
            var cache = new Dictionary<int, bool>();
            long checkedPairs = 0, duplicates = 0;
            for (int i = 0; i < 10000; i++)
            {
                int pair = _random.Next() % pairs;
                if (!cache.TryGetValue(pair, out bool duplicate))
                {
                    string first = _reads[2 * pair], second = _reads[2 * pair + 1];
                    var ids = new List<int>();
                    ids.AddRange(ReadsStartingWith(first[..Math.Min(K, first.Length)]).Where(r => r % 2 == 0 && r / 2 != pair).Select(r => r / 2));
                    ids.AddRange(ReadsStartingWith(second[..Math.Min(K, second.Length)]).Where(r => r % 2 == 1 && (r - 1) / 2 != pair).Select(r => (r - 1) / 2));
                    cache[pair] = duplicate = ids.Distinct().Count() != ids.Count;
                }

                checkedPairs++;
                if (duplicate)
                    duplicates++;
            }

            json.Name("PCRDuplicates");
            json.StartObject();
            json.Name("num_duplicates");
            json.Int(duplicates);
            json.Name("num_pairs");
            json.Int(checkedPairs);
            json.EndObject();
        }

        /// <summary><c>sampleRandomSubstring(len)</c>: <c>rand()</c> rows of the BWT walked back for <paramref name="length"/> bases, up to 1000 tries.</summary>
        private string RandomSubstring(int length)
        {
            var bwt = _index.Forward;
            var chars = new char[length];
            for (int tries = 0; tries < 1000; tries++)
            {
                int row = _random.Next() % bwt.Length;
                int n = 0;
                while (n < length)
                {
                    int b = bwt.Char(row);
                    if (b == 0)
                        break;
                    chars[length - 1 - n++] = "$ACGT"[b];
                    row = bwt.Pc(b) + bwt.Occ(b, row - 1);
                }

                if (n == length)
                    return new string(chars);
            }

            return string.Empty;
        }

        public void ReferenceBranchClassification(SgaJsonWriter json)
        {
            json.Name("BranchClassification");
            json.StartArray();
            for (int k = 21; k <= 71; k += 5)
            {
                long variants = 0, repeats = 0, kmers = 0;
                for (int i = 0; i < 50000; i++)
                {
                    string s = RandomSubstring(100);
                    if (s.Length < k)
                        continue;
                    for (int j = 0; j + k <= s.Length; j++)
                    {
                        string kmer = s.Substring(j, k);
                        if (Both(kmer) != 2)
                            continue;
                        var n = NeighborData(kmer);
                        var call = SgaBranchCall.NoCall;
                        if (n.Total.Count(t => t > 0) == 2)
                        {
                            var sorted = Sorted(n.Total);
                            call = n.Total[sorted[0]] == 1 && n.Total[sorted[1]] == 1 ? SgaBranchCall.Variant : SgaBranchCall.Repeat;
                        }

                        if (call == SgaBranchCall.Variant)
                            variants++;
                        if (call == SgaBranchCall.Repeat)
                            repeats++;
                        kmers++;
                        // as written: "classification == 1 || classification == 2" (BC_ERROR or BC_VARIANT)
                        if (call == SgaBranchCall.Variant)
                            break;
                    }
                }

                json.StartObject();
                json.Name("k");
                json.Int(k);
                json.Name("mode");
                json.Int(2);
                json.Name("num_kmers");
                json.Int(kmers);
                json.Name("num_error_branches");
                json.Int(0);
                json.Name("num_variant_branches");
                json.Int(variants);
                json.Name("num_repeat_branches");
                json.Int(repeats);
                json.Name("variant_rate");
                json.Double(variants > 0 ? (double)kmers / variants : kmers);
                json.Name("repeat_rate");
                json.Double(repeats > 0 ? (double)kmers / repeats : kmers);
                json.EndObject();
            }

            json.EndArray();
        }
    }

    /// <summary>SGA <c>BloomFilter</c> (bit index = first word of <c>MurmurHash3_x64_128</c> modulo the width, seeds from <c>rand()</c>); only the set bits are stored.</summary>
    private sealed class SgaBloomFilter
    {
        private readonly ulong _width;
        private readonly uint[] _seeds;
        private readonly HashSet<ulong> _bits = new();

        public SgaBloomFilter(ulong width, int hashes, Infrastructure.GlibcRandom random)
        {
            _width = width;
            _seeds = new uint[hashes];
            for (int i = 0; i < hashes; i++)
                _seeds[i] = (uint)random.Next();
        }

        public ulong[] Hash(string key)
        {
            var data = Encoding.ASCII.GetBytes(key);
            var positions = new ulong[_seeds.Length];
            for (int i = 0; i < positions.Length; i++)
                positions[i] = MurmurHash3X64FirstWord(data, _seeds[i]) % _width;
            return positions;
        }

        public bool Test(ulong[] positions) => Array.TrueForAll(positions, _bits.Contains);

        public void Add(ulong[] positions)
        {
            foreach (ulong p in positions)
                _bits.Add(p);
        }
    }

    /// <summary>The first 64-bit word of <c>MurmurHash3_x64_128</c>.</summary>
    internal static ulong MurmurHash3X64FirstWord(ReadOnlySpan<byte> data, uint seed)
    {
        const ulong C1 = 0x87c37b91114253d5UL, C2 = 0x4cf5ad432745937fUL;
        static ulong Mix(ulong k)
        {
            k ^= k >> 33;
            k *= 0xff51afd7ed558ccdUL;
            k ^= k >> 33;
            k *= 0xc4ceb9fe1a85ec53UL;
            return k ^ (k >> 33);
        }

        ulong h1 = seed, h2 = seed;
        int blocks = data.Length / 16;
        for (int i = 0; i < blocks; i++)
        {
            ulong k1 = BitConverter.ToUInt64(data.Slice(i * 16, 8));
            ulong k2 = BitConverter.ToUInt64(data.Slice(i * 16 + 8, 8));
            k1 *= C1;
            k1 = ulong.RotateLeft(k1, 31);
            k1 *= C2;
            h1 ^= k1;
            h1 = ulong.RotateLeft(h1, 27);
            h1 += h2;
            h1 = h1 * 5 + 0x52dce729;
            k2 *= C2;
            k2 = ulong.RotateLeft(k2, 33);
            k2 *= C1;
            h2 ^= k2;
            h2 = ulong.RotateLeft(h2, 31);
            h2 += h1;
            h2 = h2 * 5 + 0x38495ab5;
        }

        var tail = data[(blocks * 16)..];
        ulong t1 = 0, t2 = 0;
        for (int i = tail.Length - 1; i >= 8; i--)
            t2 ^= (ulong)tail[i] << ((i - 8) * 8);
        if (tail.Length > 8)
        {
            t2 *= C2;
            t2 = ulong.RotateLeft(t2, 33);
            t2 *= C1;
            h2 ^= t2;
        }

        for (int i = Math.Min(tail.Length, 8) - 1; i >= 0; i--)
            t1 ^= (ulong)tail[i] << (i * 8);
        if (tail.Length > 0)
        {
            t1 *= C1;
            t1 = ulong.RotateLeft(t1, 31);
            t1 *= C2;
            h1 ^= t1;
        }

        h1 ^= (ulong)data.Length;
        h2 ^= (ulong)data.Length;
        h1 += h2;
        h2 += h1;
        h1 = Mix(h1);
        h2 = Mix(h2);
        return h1 + h2;
    }

    #endregion
}
