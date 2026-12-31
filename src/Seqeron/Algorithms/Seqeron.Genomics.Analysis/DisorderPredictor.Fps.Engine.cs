using System.Globalization;
using System.Text.RegularExpressions;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Analysis;

// Engine of the fLPS port (see DisorderPredictor.Fps.cs for the method and the reference). This file is a line-by-line translation of
// src/fLPS.c (Harrison 2017, BSD-3-clause; Resources/Flps/NOTICE.md): convert_sequence, calculate_threshold_table, logbinomial,
// outer_bias_filter, inner_bias_filter, merge and the core / context calculation of output(). The C globals that the algorithm threads
// between the functions (further_back_number_of_lps / previous_number_of_lps, rt, respos, ...) are instance fields of one run.
public static partial class DisorderPredictor
{
    private const int FlpsMaximumLength = 20000;
    private const int FlpsFixedMinWindow = 15;
    private const int FlpsFixedMaxWindow = 500;
    private const int FlpsAbsoluteMin = 5;
    private const int FlpsAbsoluteMax = 1000;
    private const int FlpsTableRows = 1001;
    private const double FlpsBaselineLogP = -3.0;
    private const int FlpsCoreWindow = 15;
    private const int FlpsCoreOffset = 7;
    private const int FlpsStepSize = 3;
    private const int FlpsAlphabetLength = 21;

    // fLPS.c: alphabet[] and the composition of the SCOP domain set (the default background, "-c domains").
    private const string FlpsAlphabet = "ACDEFGHIKLMNPQRSTVWXY";

    private static readonly double[] FlpsDomainComposition =
    [
        0.0784, 0.0160, 0.0556, 0.0650, 0.0391, 0.0663, 0.0218,
        0.0493, 0.0618, 0.0920, 0.0218, 0.0431, 0.0467, 0.0433,
        0.0479, 0.0721, 0.0620, 0.0649, 0.0149, 0.0005, 0.0377,
    ];

    private static readonly Lazy<FlpsTables> FlpsTablesLazy = new(LoadFlpsTables);

    private sealed record FlpsTables(double[] LogFactorial, int[][] DefaultThresholds, int[][] EqualThresholds);

    private static FlpsTables LoadFlpsTables()
    {
        using var reader = new StreamReader(EmbeddedResource.OpenBySuffix(typeof(DisorderPredictor), "tables.h"));
        string text = Regex.Replace(reader.ReadToEnd(), @"/\*.*?\*/", string.Empty, RegexOptions.Singleline);

        string[] Tokens(string name)
        {
            var m = Regex.Match(text, name + @"\s*\[[^=]*=\s*\{(.*?)\}\s*;", RegexOptions.Singleline);
            if (!m.Success) throw new InvalidDataException($"fLPS tables.h: array '{name}' not found");
            return Regex.Matches(m.Groups[1].Value, @"[-+0-9.eE]+").Select(t => t.Value).ToArray();
        }

        double[] logFactorial = Tokens("logfactorial").Select(t => double.Parse(t, CultureInfo.InvariantCulture)).ToArray();
        if (logFactorial.Length != FlpsMaximumLength + 1) throw new InvalidDataException("fLPS tables.h: logfactorial length");

        int[][] Table(string name)
        {
            // The C initialiser lists 1000 rows for a [1001][21] array; the remaining row (window size 1001) is zero-filled.
            var values = Tokens(name).Select(t => int.Parse(t, CultureInfo.InvariantCulture)).ToArray();
            if (values.Length != (FlpsTableRows - 1) * FlpsAlphabetLength) throw new InvalidDataException($"fLPS tables.h: {name} length");
            var rows = new int[FlpsTableRows][];
            for (int i = 0; i < FlpsTableRows; i++)
            {
                rows[i] = new int[FlpsAlphabetLength];
                if (i < FlpsTableRows - 1) Array.Copy(values, i * FlpsAlphabetLength, rows[i], 0, FlpsAlphabetLength);
            }
            return rows;
        }

        return new FlpsTables(logFactorial, Table("default_threshold_table"), Table("equal_threshold_table"));
    }

    /// <summary>One low-probability subsequence (fLPS <c>struct lps</c>).</summary>
    private sealed class FlpsLps
    {
        public int Start;
        public int End;
        public int Rescount;
        public int[] Restypes = new int[FlpsAlphabetLength];
        public int NumRestypes;
        public double Lp;
        public double SumLp;
        public bool Flag;

        public FlpsLps Clone()
        {
            var c = (FlpsLps)MemberwiseClone();
            c.Restypes = (int[])Restypes.Clone();
            return c;
        }
    }

    private struct FlpsWindowRegion
    {
        public int Start;
        public int End;
        public int Tally;
    }

    private struct FlpsSecond
    {
        public int Start;
        public int End;
        public int Rescount;
        public bool Flag;
    }

    /// <summary>The analysis of one sequence: the filtered, sorted single-residue list, the merged list and the sequence data the output needs.</summary>
    private sealed class FlpsAnalysis
    {
        public required string Clean { get; init; }
        public required List<FlpsLps> Singles { get; init; }
        public required List<FlpsLps> Merged { get; init; }
        public required int[] WholeCounts { get; init; }
        public required int[] Iseq { get; init; }
        public required double[] Freq { get; init; }
    }

    private sealed class FlpsEngine
    {
        private readonly FlpsTables _tables = FlpsTablesLazy.Value;
        private readonly int _minimumWindow;
        private readonly int _maximumWindow;
        private readonly double _logThreshold;
        private readonly bool _singleOnly;
        private readonly double[] _freq;
        private readonly int[][] _table;
        private readonly int _coreLength;

        private int[] _iseq = [];
        private int _sequenceLength;
        private int _rt;
        private int _numberOfLps;
        private int _furtherBackNumberOfLps;
        private int _previousNumberOfLps;
        private FlpsSecond[] _second = new FlpsSecond[1024];
        private int[] _respos = [];
        private readonly Dictionary<(int, int), int> _longThresholds = [];

        public FlpsEngine(FlpsOptions options)
        {
            _minimumWindow = options.MinimumWindow;
            _maximumWindow = options.MaximumWindow;
            // main(): out-of-range values are replaced by the defaults, never rejected.
            if (_minimumWindow > FlpsAbsoluteMax || _minimumWindow < FlpsAbsoluteMin) _minimumWindow = FlpsFixedMinWindow;
            if (_maximumWindow > FlpsAbsoluteMax || _maximumWindow < FlpsAbsoluteMin) _maximumWindow = FlpsFixedMaxWindow;
            if (_minimumWindow > _maximumWindow) { _minimumWindow = FlpsFixedMinWindow; _maximumWindow = FlpsFixedMaxWindow; }

            double threshold = Math.Log10(options.PValueThreshold);
            _logThreshold = threshold > FlpsBaselineLogP ? FlpsBaselineLogP : threshold;
            _singleOnly = options.SingleResidueOnly;
            _coreLength = _minimumWindow < FlpsCoreWindow ? _minimumWindow : FlpsCoreWindow;

            switch (options.Background)
            {
                case CompositionalBiasBackground.Equal:
                    _freq = Enumerable.Repeat(0.05, FlpsAlphabetLength).ToArray();
                    _table = _tables.EqualThresholds;
                    break;
                case CompositionalBiasBackground.User:
                    _freq = ApplyUserComposition(options.UserComposition);
                    _table = CalculateThresholdTable(_freq);
                    break;
                default:
                    _freq = (double[])FlpsDomainComposition.Clone();
                    _table = _tables.DefaultThresholds;
                    break;
            }
        }

        public double LogThreshold => _logThreshold;

        private static double[] ApplyUserComposition(IReadOnlyDictionary<char, double>? user)
        {
            // A user composition file overrides the residues it lists; the others keep the domain frequencies (composition[] is pre-filled).
            var f = (double[])FlpsDomainComposition.Clone();
            if (user is null) throw new ArgumentException("A user background requires UserComposition.", nameof(user));
            foreach (var (residue, value) in user)
            {
                int i = FlpsAlphabet.IndexOf(residue);
                if (i >= 0) f[i] = value;
            }
            return f;
        }

        private double LogBinomial(int n, int k, double expect)
            => _tables.LogFactorial[n] - _tables.LogFactorial[n - k] - _tables.LogFactorial[k] + k * Math.Log10(expect) + (n - k) * Math.Log10(1.0 - expect);

        // fLPS.c calculate_threshold_table(): the smallest count k whose binomial log10 P is below -3 (the first k where it starts to rise again is reported
        // when the P-value never drops below it), recomputed for rows 5..1001 of the table; rows 1..4 keep their initial zeros.
        private int[][] CalculateThresholdTable(double[] freq)
        {
            var table = new int[FlpsTableRows][];
            for (int i = 0; i < FlpsTableRows; i++) table[i] = new int[FlpsAlphabetLength];
            for (int j = FlpsAlphabetLength - 1; j >= 0; j--)
            {
                for (int i = FlpsTableRows; i != FlpsAbsoluteMin - 1; i--)
                {
                    double previous = -10000.0;
                    int k;
                    for (k = 1; k <= i; k++)
                    {
                        double current = LogBinomial(i, k, freq[j]);
                        if (current < FlpsBaselineLogP && current < previous) break;
                        previous = current;
                    }
                    table[i - 1][j] = k;
                }
            }
            return table;
        }

        // table[i-1][residue]. fLPS indexes its [1001][21] table with the size of the stored region, which can exceed 1000 for a long merged region
        // (C undefined behaviour: the 1001st row of the default / equal tables is zero-filled, rows beyond read the next array). Windows above 1000 residues
        // therefore get the threshold of calculate_threshold_table() for the active composition, computed on demand (identical to the C value for a user composition up to 1001).
        private int Threshold(int windowSize, int residue)
        {
            if (windowSize <= FlpsAbsoluteMax) return _table[windowSize - 1][residue];
            if (!_longThresholds.TryGetValue((windowSize, residue), out int k))
            {
                double previous = -10000.0;
                for (k = 1; k <= windowSize; k++)
                {
                    double current = LogBinomial(windowSize, k, _freq[residue]);
                    if (current < FlpsBaselineLogP && current < previous) break;
                    previous = current;
                }
                _longThresholds[(windowSize, residue)] = k;
            }
            return k;
        }

        /// <summary>fLPS main(): analyse one already curtailed raw sequence (letters of any case; every other character is dropped).</summary>
        public FlpsAnalysis Analyze(string raw)
        {
            // convert_sequence()
            var iseq = new List<int>(raw.Length);
            var clean = new char[raw.Length];
            var whole = new int[FlpsAlphabetLength];
            int a = 0;
            foreach (char ch in raw)
            {
                char aa = ch is >= 'a' and <= 'z' ? (char)(ch - 32) : ch;
                int idx = aa < 128 ? FlpsAlphabet.IndexOf(aa) : -1;
                if (idx < 0) continue;
                iseq.Add(idx);
                clean[a++] = aa;
                whole[idx]++;
            }
            _iseq = iseq.ToArray();
            _sequenceLength = a;
            _respos = new int[Math.Max(a, 1) + 2];

            var (singles, merged) = OuterBiasFilter();
            return new FlpsAnalysis
            {
                Clean = new string(clean, 0, a),
                Singles = singles,
                Merged = merged,
                WholeCounts = whole,
                Iseq = _iseq,
                Freq = _freq,
            };
        }

        private (List<FlpsLps> Singles, List<FlpsLps> Merged) OuterBiasFilter()
        {
            int tempMaximumWindow = _sequenceLength < _maximumWindow ? _sequenceLength : _maximumWindow;
            var stored = new List<FlpsWindowRegion>[FlpsAlphabetLength];
            for (int k = 0; k < FlpsAlphabetLength; k++) stored[k] = [];
            var tally = new int[FlpsAlphabetLength];

            // analyze sequence
            for (int ii = tempMaximumWindow - 1; ii >= _minimumWindow - 1; ii--)
            {
                Array.Clear(tally);
                for (int kk = 0; kk < ii + 1; kk++) tally[_iseq[kk]]++;
                for (int k = 0; k < FlpsAlphabetLength; k++)
                    if (tally[k] >= _table[ii][k])
                        stored[k].Add(new FlpsWindowRegion { Start = 0, End = ii, Tally = tally[k] });

                for (int jj = FlpsStepSize; jj < _sequenceLength - ii - 1; jj += FlpsStepSize)
                {
                    // SHIFT_BY_STEPSIZE
                    tally[_iseq[jj - 3]]--;
                    tally[_iseq[jj - 2]]--;
                    tally[_iseq[jj - 1]]--;
                    tally[_iseq[ii + jj]]++;
                    tally[_iseq[ii + jj - 1]]++;
                    tally[_iseq[ii + jj - 2]]++;

                    for (int k = 0; k < FlpsAlphabetLength; k++)
                    {
                        if (tally[k] < _table[ii][k]) continue;
                        bool within = false;
                        var list = stored[k];
                        for (int q = 0; q < list.Count; q++)
                        {
                            var region = list[q];
                            if (jj + ii <= region.End && jj >= region.Start)
                            {
                                within = true;
                                if (region.Tally == tally[k])
                                {
                                    region.Start = jj;
                                    region.End = jj + ii;
                                    list[q] = region;
                                }
                                break;
                            }
                        }
                        if (!within) list.Add(new FlpsWindowRegion { Start = jj, End = jj + ii, Tally = tally[k] });
                    }
                }
            }

            // merge any regions of the same bias that overlap
            const int Merged = 99999;
            for (int k = 0; k < FlpsAlphabetLength; k++)
            {
                var list = stored[k];
                for (int r = 0; r < list.Count; r++)
                {
                    var rr = list[r];
                    for (int q = 0; q < r; q++)
                    {
                        var qq = list[q];
                        if (qq.Tally != Merged
                            && ((rr.End >= qq.Start && rr.Start <= qq.Start) || (qq.End >= rr.Start && qq.Start <= rr.Start)))
                        {
                            qq.Tally = Merged;
                            list[q] = qq;
                            if (qq.Start < rr.Start) rr.Start = qq.Start;
                            if (qq.End > rr.End) rr.End = qq.End;
                            list[r] = rr;
                        }
                    }
                }
            }

            // inner filter processing
            _furtherBackNumberOfLps = _previousNumberOfLps = 0;
            var proteinStored = new List<FlpsLps>();
            for (_rt = 0; _rt < FlpsAlphabetLength; _rt++)
            {
                foreach (var kept in stored[_rt])
                {
                    if (kept.Tally == Merged) continue;
                    _numberOfLps = 0;
                    InnerBiasFilter(kept);

                    if (_numberOfLps == 0) continue;
                    if (_numberOfLps == 1)
                    {
                        CheckEnds(ref _second[1]);
                        proteinStored.Add(NewSingle(_second[1]));
                        continue;
                    }

                    var third = new List<FlpsLps>();
                    for (int i = 1; i <= _numberOfLps; i++)
                    {
                        if (_second[i].Flag) continue;
                        CheckEnds(ref _second[i]);
                        third.Add(NewSingle(_second[i]));
                    }

                    if (third.Count == 0) continue;
                    if (third.Count == 1)
                    {
                        proteinStored.Add(third[0]);
                        continue;
                    }

                    FlpsSort(third);
                    // reduce list for overlap
                    for (int i = 0; i < third.Count; i++)
                    {
                        if (third[i].Flag) continue;
                        for (int j = i + 1; j < third.Count; j++)
                        {
                            if (!third[j].Flag
                                && !(third[j].Start < third[i].Start && third[j].End < third[i].Start)
                                && !(third[i].Start < third[j].Start && third[i].End < third[j].Start))
                                third[j].Flag = true;
                        }
                    }
                    for (int i = 0; i < third.Count; i++)
                        if (!third[i].Flag) proteinStored.Add(third[i].Clone());
                }
            }

            if (proteinStored.Count > 1) FlpsSort(proteinStored);

            // the single-residue snapshot is what output(SINGLE) sees; merge() then edits the list in place
            var singles = proteinStored.Select(p => p.Clone()).ToList();
            if (!_singleOnly) Merge(proteinStored);
            return (singles, proteinStored);
        }

        private void CheckEnds(ref FlpsSecond s)
        {
            while (s.End < _sequenceLength - 1)
            {
                s.End++;
                if (_iseq[s.End] == _rt) s.Rescount++;
                else { s.End--; break; }
            }
            while (s.Start > 0)
            {
                s.Start--;
                if (_iseq[s.Start] == _rt) s.Rescount++;
                else { s.Start++; break; }
            }
        }

        private FlpsLps NewSingle(FlpsSecond s)
        {
            double lp = LogBinomial(s.End - s.Start + 1, s.Rescount, _freq[_rt]);
            var l = new FlpsLps { Start = s.Start, End = s.End, Rescount = s.Rescount, NumRestypes = 1, Lp = lp, SumLp = lp, Flag = false };
            l.Restypes[0] = _rt;
            return l;
        }

        private void SetSecond(int index, int start, int end, int rescount)
        {
            if (index >= _second.Length) Array.Resize(ref _second, Math.Max(index + 1, _second.Length * 2));
            _second[index] = new FlpsSecond { Start = start, End = end, Rescount = rescount, Flag = false };
        }

        private void InnerBiasFilter(FlpsWindowRegion kept)
        {
            int searchEnd = kept.End + FlpsStepSize;
            if (searchEnd > _sequenceLength - 1) searchEnd = _sequenceLength - 1;
            int searchStart = kept.Start - FlpsStepSize;
            if (searchStart < 0) searchStart = 0;

            int range = kept.End - kept.Start + 1;
            int tempMaximum = range > _sequenceLength ? _sequenceLength : range;
            if (tempMaximum > FlpsMaximumLength) tempMaximum = FlpsMaximumLength;

            int halfseq = (int)(_sequenceLength / 2.0) + 2;
            int previousFirstStored = 0;

            for (int i = tempMaximum; i >= _minimumWindow; i--)
            {
                int firstStored = 0;
                int currentCount = 0;
                int threshold = Threshold(i, _rt);
                for (int j = searchStart; j < searchStart + i; j++)
                    if (_iseq[j] == _rt) currentCount++;

                if (currentCount >= threshold)
                {
                    _numberOfLps++;
                    firstStored = 1;
                    SetSecond(_numberOfLps, searchStart, searchStart + i - 1, currentCount);
                }
                else
                {
                    for (int k = searchStart + 1; k <= searchEnd - i + 1; k++)
                    {
                        int removed = k - 1;
                        int tempEnd = k + i - 1;
                        if (_iseq[removed] == _rt) currentCount--;
                        if (_iseq[tempEnd] == _rt) currentCount++;
                        if (currentCount >= threshold)
                        {
                            firstStored = 1;
                            _numberOfLps++;
                            SetSecond(_numberOfLps, removed + 1, tempEnd, currentCount);
                            break;
                        }
                    }
                }

                if (firstStored == 1)
                {
                    for (int k = _second[_numberOfLps].Start + 1; k <= searchEnd - i + 1; k++)
                    {
                        int removed = k - 1;
                        int tempEnd = k + i - 1;
                        if (_iseq[removed] == _rt) currentCount--;
                        if (_iseq[tempEnd] == _rt) currentCount++;
                        if (currentCount > _second[_numberOfLps].Rescount)
                        {
                            if (removed >= _second[_numberOfLps].End) _numberOfLps++;
                            SetSecond(_numberOfLps, removed + 1, tempEnd, currentCount);
                        }
                    }

                    // compare to previous window length
                    if (previousFirstStored == 1)
                    {
                        for (int g = _numberOfLps; g > _previousNumberOfLps; g--)
                        {
                            double denomG = _second[g].End - _second[g].Start + 1;
                            double fractionG = _second[g].Rescount / denomG;
                            for (int h = _previousNumberOfLps; h > _furtherBackNumberOfLps; h--)
                            {
                                double denomH = _second[h].End - _second[h].Start + 1;
                                bool related = (denomG > halfseq && denomH > halfseq)
                                    || (_second[g].End >= _second[h].Start && _second[g].Start <= _second[h].Start)
                                    || (_second[g].End >= _second[h].End && _second[g].Start <= _second[h].End);
                                if (related && !_second[h].Flag)
                                {
                                    double fractionH = _second[h].Rescount / denomH;
                                    if (fractionH >= fractionG)
                                    {
                                        _second[g].Flag = true;
                                        break;
                                    }
                                    _second[h].Flag = true;
                                    _second[g].Flag = false;
                                }
                            }
                        }
                    }
                }

                _furtherBackNumberOfLps = _previousNumberOfLps;
                _previousNumberOfLps = _numberOfLps;
                previousFirstStored = firstStored;
            }
        }

        // fLPS.c merge(): overlapping single-residue LPSs of different residues are joined into multiple-residue LPSs when the joint binomial
        // P-value (best over a trim of the ends and an extension by the member residues) beats that of the first one.
        private void Merge(List<FlpsLps> psp)
        {
            var addRestypes = new int[FlpsAlphabetLength];
            for (int i = 0; i < psp.Count; i++)
            {
                if (psp[i].Flag) continue;
                for (int j = i + 1; j < psp.Count; j++)
                {
                    var pi = psp[i];
                    var pj = psp[j];
                    if (pj.Flag || (pj.Start < pi.Start && pj.End < pi.Start) || (pi.Start < pj.Start && pi.End < pj.Start)) continue;

                    int nterm = pi.Start < pj.Start ? pi.Start : pj.Start;
                    int cterm = pi.End > pj.End ? pi.End : pj.End;

                    // residue positions of the union of both signatures
                    int m = 0;
                    for (int l = nterm; l <= cterm; l++)
                    {
                        bool found = false;
                        for (int k = 0; k < pi.NumRestypes; k++)
                            if (_iseq[l] == pi.Restypes[k]) { _respos[m++] = l; found = true; break; }
                        if (!found)
                            for (int k = 0; k < pj.NumRestypes; k++)
                                if (_iseq[l] == pj.Restypes[k]) { _respos[m++] = l; break; }
                    }

                    double tempComposition = 0.0;
                    for (int k = 0; k < pi.NumRestypes; k++) tempComposition += _freq[pi.Restypes[k]];
                    int p = 0;
                    for (int k = 0; k < pj.NumRestypes; k++)
                    {
                        bool thereAlready = false;
                        for (int l = 0; l < pi.NumRestypes; l++)
                            if (pj.Restypes[k] == pi.Restypes[l]) { thereAlready = true; break; }
                        if (!thereAlready)
                        {
                            tempComposition += _freq[pj.Restypes[k]];
                            addRestypes[p++] = pj.Restypes[k];
                        }
                    }

                    double bestLp = LogBinomial(cterm - nterm + 1, m, tempComposition);
                    int bestStart = nterm;
                    int bestEnd = cterm;
                    int bestRescount = m;

                    // TRIM
                    int n = 1;
                    int c = m - 2;
                    while (c >= 0 && n < m && _respos[c] - _respos[n] + 1 >= FlpsFixedMinWindow)
                    {
                        double moveN = LogBinomial(_respos[c + 1] - _respos[n] + 1, c - n + 2, tempComposition);
                        double moveC = LogBinomial(_respos[c] - _respos[n - 1] + 1, c - n + 2, tempComposition);
                        double moveBoth = LogBinomial(_respos[c] - _respos[n] + 1, c - n + 1, tempComposition);

                        if (moveBoth < moveN && moveBoth < moveC)
                        {
                            if (moveBoth < bestLp) { bestLp = moveBoth; bestStart = _respos[n]; bestEnd = _respos[c]; bestRescount = c - n + 1; }
                        }
                        else if (moveN < moveBoth && moveN < moveC)
                        {
                            if (moveN < bestLp) { bestLp = moveN; bestStart = _respos[n]; bestEnd = _respos[c + 1]; bestRescount = c - n + 2; }
                        }
                        else if (moveC < bestLp)
                        {
                            bestLp = moveC; bestStart = _respos[n - 1]; bestEnd = _respos[c]; bestRescount = c - n + 2;
                        }
                        n++;
                        c--;
                    }

                    if (!(bestLp < pi.Lp)) continue;

                    pj.Flag = true; // de-select j
                    int testElimit = (int)(1.0 / tempComposition) + 1;
                    int addl = 0;

                    bool IsBiasResidue(int position)
                    {
                        for (int k = 0; k < pi.NumRestypes; k++) if (_iseq[position] == pi.Restypes[k]) return true;
                        return false;
                    }
                    bool IsAddedResidue(int position)
                    {
                        for (int k = 0; k < p; k++) if (_iseq[position] == addRestypes[k]) return true;
                        return false;
                    }

                    // check for extensions: N-terminal side
                    int testN = nterm;
                    int prevBiasResidue = testN;
                    while (testN >= 1)
                    {
                        testN--;
                        if (prevBiasResidue - testN > testElimit) break;
                        bool newBias = false;
                        if (IsBiasResidue(testN)) { addl++; prevBiasResidue = testN; newBias = true; }
                        if (IsAddedResidue(testN)) { addl++; prevBiasResidue = testN; newBias = true; }
                        if (newBias)
                        {
                            double current = LogBinomial(cterm - testN + 1, m + addl, tempComposition);
                            if (current < bestLp)
                            {
                                bestLp = current; bestStart = testN; bestEnd = cterm; bestRescount = m + addl;
                            }
                            else { addl--; break; }
                        }
                    }

                    // C-terminal side
                    int testC = cterm;
                    prevBiasResidue = testC;
                    while (testC < _sequenceLength - 1)
                    {
                        testC++;
                        if (testC - prevBiasResidue > testElimit) break;
                        bool newBias = false;
                        if (IsBiasResidue(testC)) { addl++; prevBiasResidue = testC; newBias = true; }
                        if (IsAddedResidue(testC)) { addl++; prevBiasResidue = testC; newBias = true; }
                        if (newBias)
                        {
                            if (bestStart > nterm)
                            {
                                double current = LogBinomial(testC - nterm + 1, m + addl, tempComposition);
                                if (current < bestLp)
                                {
                                    bestLp = current; bestStart = nterm; bestEnd = testC; bestRescount = m + addl;
                                }
                                else break;
                            }
                            else
                            {
                                double current = LogBinomial(testC - bestStart + 1, m + addl, tempComposition);
                                if (current < bestLp)
                                {
                                    bestLp = current; bestEnd = testC; bestRescount = m + addl;
                                }
                                else break;
                            }
                        }
                    }

                    // last end check
                    testN = bestStart;
                    addl = 0;
                    bool adjustN = false;
                    while (testN >= 1)
                    {
                        testN--;
                        bool newBias = false;
                        if (IsBiasResidue(testN)) { addl++; newBias = true; }
                        if (IsAddedResidue(testN)) { addl++; newBias = true; }
                        if (!newBias) { testN++; break; }
                    }
                    if (addl > 0) { bestStart = testN; bestRescount += addl; adjustN = true; }

                    testC = bestEnd;
                    addl = 0;
                    bool adjustC = false;
                    while (testC < _sequenceLength - 1)
                    {
                        testC++;
                        bool newBias = false;
                        if (IsBiasResidue(testC)) { addl++; newBias = true; }
                        if (IsAddedResidue(testC)) { addl++; newBias = true; }
                        if (!newBias) { testC--; break; }
                    }
                    if (addl > 0) { bestEnd = testC; bestRescount += addl; adjustC = true; }
                    if (adjustN || adjustC) bestLp = LogBinomial(bestEnd - bestStart + 1, bestRescount, tempComposition);

                    pi.Lp = bestLp;
                    pi.Start = bestStart;
                    pi.End = bestEnd;
                    Array.Copy(addRestypes, 0, pi.Restypes, pi.NumRestypes, p);
                    pi.NumRestypes += p;
                    pi.SumLp += pj.SumLp;
                    pi.Rescount = bestRescount;
                }
            }
        }

        // fLPS.c compare() + glibc qsort (a stable merge sort for these sizes): the comparator truncates 100000 x the difference of the log P-values.
        // The C cast of an infinite, NaN or out-of-range value (a zero background frequency gives log P = -infinity) is the x86-64 cvttsd2si result int.MinValue.
        private static int FlpsCompare(FlpsLps a, FlpsLps b)
        {
            double d = 100000.0 * (a.Lp - b.Lp);
            return double.IsNaN(d) || d >= 2147483648.0 || d <= -2147483649.0 ? int.MinValue : (int)d;
        }

        public static void FlpsSort(List<FlpsLps> list)
        {
            var tmp = new FlpsLps[list.Count];
            var arr = list.ToArray();
            MergeSort(arr, 0, arr.Length, tmp);
            for (int i = 0; i < arr.Length; i++) list[i] = arr[i];

            static void MergeSort(FlpsLps[] b, int lo, int n, FlpsLps[] t)
            {
                if (n <= 1) return;
                int n1 = n / 2;
                int n2 = n - n1;
                MergeSort(b, lo, n1, t);
                MergeSort(b, lo + n1, n2, t);
                int i1 = lo, i2 = lo + n1, o = 0;
                while (n1 > 0 && n2 > 0)
                {
                    if (FlpsCompare(b[i1], b[i2]) <= 0) { t[o++] = b[i1++]; n1--; }
                    else { t[o++] = b[i2++]; n2--; }
                }
                while (n1 > 0) { t[o++] = b[i1++]; n1--; }
                Array.Copy(t, 0, b, lo, o);
            }
        }

        /// <summary>The LPS of the output() calculation: core window and N-/C-terminal context of one region (long format).</summary>
        public (int CoreStart, string Core, string NTerm, string Lps, string CTerm) Context(FlpsLps lps, string clean)
        {
            int start = lps.Start;
            int end = lps.End;
            int bestCoreStart = start;
            if (end - start > _coreLength - 1)
            {
                var bin = new int[_sequenceLength];
                for (int j = start; j <= end; j++)
                {
                    bin[j] = 0;
                    for (int k = 0; k < lps.NumRestypes; k++)
                        if (lps.Restypes[k] == _iseq[j]) { bin[j] = 1; break; }
                }
                int centre = (end - start + 1) / 2;
                int bestTotal = 0;
                int centreDist = 0;
                for (int j = start; j < start + _coreLength; j++) bestTotal += bin[j];
                int currentTotal = bestTotal;
                for (int j = start + 1; j <= end - _coreLength + 1; j++)
                {
                    currentTotal += bin[j + _coreLength - 1] - bin[j - 1];
                    int currentCentreDist = Math.Abs(centre - j - FlpsCoreOffset);
                    if (currentTotal > bestTotal)
                    {
                        bestTotal = currentTotal;
                        bestCoreStart = j;
                        centreDist = Math.Abs(centre - j - FlpsCoreOffset);
                    }
                    else if (currentTotal == bestTotal && currentCentreDist < centreDist)
                    {
                        bestCoreStart = j;
                        centreDist = currentCentreDist;
                    }
                }
            }

            int nOffset = start < 10 ? start : 10;
            int cOffset = end > _sequenceLength - 10 ? _sequenceLength - end - 1 : 10;
            string Slice(int from, int count) => clean.Substring(Math.Max(from, 0), Math.Max(Math.Min(count, clean.Length - Math.Max(from, 0)), 0));
            return (bestCoreStart, Slice(bestCoreStart, _coreLength), Slice(start - nOffset, nOffset), Slice(start, end - start + 1), Slice(end + 1, cOffset));
        }
    }
}
