using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Annotation;

// Local alternative-splicing events of annotated transcripts and their differential test between conditions, by the
// definitions of SUPPA (Alamancos et al. 2015, RNA 21:1521) and SUPPA2 (Trincado et al. 2018, Genome Biology 19:40; the tool is
// MIT-licensed, see Data/TranscriptomeAnalyzer.LICENSE.md), with strict or variable boundaries.
public static partial class TranscriptomeAnalyzer
{
    private const int DefaultReplicateWindow = 1000; // SUPPA2 diffSplice --area
    private const int DefaultBoundaryTolerance = 10; // SUPPA generateEvents --threshold

    /// <summary>Which splice sites the two forms of an event must share (SUPPA <c>generateEvents --boundary</c>).</summary>
    public enum SplicingBoundary
    {
        /// <summary>Every splice site that flanks the variable part (SUPPA "S").</summary>
        Strict,

        /// <summary>The variable part itself is exact; the sites around it may differ by a tolerance (SUPPA "V").</summary>
        Variable
    }

    /// <summary>
    /// A local alternative-splicing event of a gene, defined once however many transcripts show it.
    /// </summary>
    /// <param name="EventId">SUPPA event identifier <c>gene;type:sequence:coordinates:strand</c>; the sequence part is left out
    /// when the isoforms carry no <see cref="TranscriptIsoform.SequenceName"/>.</param>
    /// <param name="GeneId">Gene identifier.</param>
    /// <param name="Type">Event class.</param>
    /// <param name="Strand">'+' or '-'.</param>
    /// <param name="Start">First base of the alternative exon(s): the skipped exon, the exon with the retained intron, the longer
    /// exon of an alternative splice site, or the leftmost of two alternative exons.</param>
    /// <param name="End">Last base of the alternative exon(s).</param>
    /// <param name="InclusionTranscripts">Transcripts of the form whose PSI is reported: exon included, intron retained, longer
    /// exon (shorter intron), or, of two alternative exons, the one with the smaller coordinates.</param>
    /// <param name="ExclusionTranscripts">Transcripts of the other form.</param>
    /// <param name="InclusionLevel">PSI: expression of the inclusion transcripts divided by that of both forms; NaN when neither
    /// form is expressed.</param>
    public readonly record struct AlternativeSplicingEvent(
        string EventId,
        string GeneId,
        SplicingEventType Type,
        char Strand,
        int Start,
        int End,
        IReadOnlyList<string> InclusionTranscripts,
        IReadOnlyList<string> ExclusionTranscripts,
        double InclusionLevel);

    /// <summary>
    /// Result of the differential splicing test of one event.
    /// </summary>
    /// <param name="EventId">Event identifier as given.</param>
    /// <param name="DeltaPSI">Mean PSI of condition 2 minus mean PSI of condition 1; NaN when a replicate has no PSI.</param>
    /// <param name="MeanLog10Expression">Mean of the two per-condition means of log10(expression); NaN when a replicate is not
    /// expressed.</param>
    /// <param name="PValue">Empirical one-tailed p-value (at most 0.5, or 1 below the ΔPSI cut-off); NaN when not testable.</param>
    /// <param name="AdjustedPValue">Benjamini-Hochberg adjusted p-value over all tested events.</param>
    public readonly record struct DifferentialSplicingResult(
        string EventId,
        double DeltaPSI,
        double MeanLog10Expression,
        double PValue,
        double AdjustedPValue);

    /// <summary>
    /// Finds the local alternative-splicing events of every gene from the exon structure of its isoforms, and the PSI of each
    /// event from the isoform expression.
    /// </summary>
    /// <param name="isoforms">Isoforms with inclusive exon coordinates (any order) on the forward axis of the sequence. Isoforms
    /// are compared within the same gene, sequence and strand. A null sequence is treated as empty.</param>
    /// <param name="boundary">Strict (default) or variable boundaries.</param>
    /// <param name="boundaryTolerance">Variable boundaries: largest distance, in bases, between flanking sites that count as the
    /// same.</param>
    /// <returns>The events, gene by gene, ordered by position.</returns>
    /// <remarks>
    /// <para>Definitions (SUPPA <c>generateEvents</c>). With strict boundaries, all splice sites that flank the variable part must be
    /// shared by the two forms:</para>
    /// <list type="bullet">
    /// <item>Skipped exon: three consecutive exons of one transcript, and an intron of another joining the outer two.</item>
    /// <item>Retained intron: an exon of one transcript runs from the start of an exon to the end of the next one of another.</item>
    /// <item>Alternative 5′/3′ splice site: two introns with one shared end; the other end of the longer intron lies inside the
    /// longer exon. The class depends on the strand.</item>
    /// <item>Mutually exclusive exons: different, non-overlapping middle exons between the same two splice sites.</item>
    /// <item>Alternative first/last exon: non-overlapping terminal exons spliced to the same site.</item>
    /// </list>
    /// <para>A different transcription start or polyadenylation site within one terminal exon is not a splicing event, and a
    /// skip of two or more consecutive exons matches none of the definitions.</para>
    /// <para>Variable boundaries relax this in two ways. An alternative splice site is defined by its two positions only, and a
    /// retained intron by the intron only: an exon of another transcript must contain it, wherever that exon starts and ends.
    /// Then each event also takes the transcripts of the other events whose flanking sites (second splice site of an alternative
    /// site, both sites of an intron, sites around a skipped or exclusive exon, outer ends and shared site of terminal exons) lie
    /// within the tolerance and whose remaining coordinates are equal. A transcript that so gets into both forms counts as
    /// inclusion. Events keep their own identifiers, so similar events appear side by side.</para>
    /// <para>Only direct neighbours are merged. SUPPA extends its lists while it walks through them, so its result can also hold
    /// transcripts of neighbours of neighbours, depending on the order of the transcripts.</para>
    /// </remarks>
    /// <exception cref="ArgumentOutOfRangeException">An expression value is negative, NaN or infinite, or the tolerance is
    /// negative.</exception>
    /// <exception cref="ArgumentException">A strand is not '+', '-' or '.', or an exon ends before it starts.</exception>
    public static IEnumerable<AlternativeSplicingEvent> FindAlternativeSplicingEvents(
        IEnumerable<TranscriptIsoform> isoforms,
        SplicingBoundary boundary = SplicingBoundary.Strict,
        int boundaryTolerance = DefaultBoundaryTolerance)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(boundaryTolerance);
        if (isoforms is null)
            yield break;

        foreach (var locus in isoforms.GroupBy(i => (i.GeneId, i.SequenceName, Strand: NormalizeStrand(i.Strand, nameof(isoforms)))))
        {
            var transcripts = locus.ToList();
            foreach (var isoform in transcripts)
                RequireNonNegativeFinite(isoform.Expression, nameof(isoforms));

            // An event needs two forms, hence two transcripts.
            if (transcripts.Count < 2)
                continue;

            var finder = new SplicingEventFinder(transcripts.ConvertAll(t => SortedExons(t, nameof(isoforms))), locus.Key.Strand,
                boundary == SplicingBoundary.Variable, boundaryTolerance);
            foreach (var found in finder.Find().OrderBy(e => e.Start).ThenBy(e => e.End).ThenBy(e => e.Type)
                         .ThenBy(e => e.Coordinates, StringComparer.Ordinal))
            {
                string sequence = string.IsNullOrEmpty(locus.Key.SequenceName) ? "" : locus.Key.SequenceName + ":";
                yield return new AlternativeSplicingEvent(
                    $"{locus.Key.GeneId};{EventCode(found.Type)}:{sequence}{found.Coordinates}:{locus.Key.Strand}",
                    locus.Key.GeneId,
                    found.Type,
                    locus.Key.Strand,
                    found.Start,
                    found.End,
                    found.Inclusion.Select(t => transcripts[t].TranscriptId).ToList(),
                    found.Exclusion.Select(t => transcripts[t].TranscriptId).ToList(),
                    CalculatePSI(
                        found.Inclusion.Sum(t => transcripts[t].Expression),
                        found.Exclusion.Sum(t => transcripts[t].Expression)));
            }
        }
    }

    /// <summary>
    /// PSI of an event in one sample from the expression of its transcripts (SUPPA <c>psiPerEvent</c>).
    /// </summary>
    /// <param name="splicingEvent">Event from <see cref="FindAlternativeSplicingEvents"/>.</param>
    /// <param name="expression">Expression (e.g. TPM) by transcript identifier.</param>
    /// <returns>PSI and the summed expression of both forms. The PSI is NaN when that sum is 0; both are NaN when a transcript
    /// of the event has no expression value.</returns>
    /// <exception cref="ArgumentOutOfRangeException">An expression value is negative, NaN or infinite.</exception>
    public static (double PSI, double TotalExpression) CalculateEventPSI(
        AlternativeSplicingEvent splicingEvent,
        IReadOnlyDictionary<string, double> expression)
    {
        ArgumentNullException.ThrowIfNull(expression);
        double inclusion = SumExpression(splicingEvent.InclusionTranscripts, expression);
        double exclusion = SumExpression(splicingEvent.ExclusionTranscripts, expression);
        return double.IsNaN(inclusion + exclusion)
            ? (double.NaN, double.NaN)
            : (CalculatePSI(inclusion, exclusion), inclusion + exclusion);
    }

    /// <summary>
    /// Tests events for differential splicing between two conditions with replicates (SUPPA2 <c>diffSplice</c>, empirical method).
    /// </summary>
    /// <param name="events">Per event, the PSI and the total expression of its transcripts in every replicate of the two
    /// conditions, e.g. from <see cref="CalculateEventPSI"/>.</param>
    /// <param name="minimumDeltaPsi">Events with |ΔPSI| below this value get p = 1.</param>
    /// <param name="window">Number of replicate differences of similar expression the observed ΔPSI is compared with.</param>
    /// <returns>One result per event, in input order.</returns>
    /// <remarks>
    /// The null distribution is the ΔPSI between all pairs of replicates of the same condition, over all testable events. An
    /// event is compared with the <paramref name="window"/> differences whose log10 expression is closest in rank to its own:
    /// p = (1 − ECDF(|ΔPSI|)) / 2. The test therefore needs many events and at least two replicates in one condition; without any
    /// replicate pair all p-values are NaN. An event is testable when every replicate has a PSI and a positive expression.
    /// When the distribution is shorter than the window, all of it is used.
    /// </remarks>
    /// <exception cref="ArgumentException">A condition has no replicate, or PSI and expression differ in number.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A PSI is outside [0, 1], an expression is negative or infinite, or an
    /// option is out of range.</exception>
    public static IReadOnlyList<DifferentialSplicingResult> TestDifferentialSplicing(
        IEnumerable<(string EventId,
            IReadOnlyList<double> Psi1, IReadOnlyList<double> Expression1,
            IReadOnlyList<double> Psi2, IReadOnlyList<double> Expression2)> events,
        double minimumDeltaPsi = 0,
        int window = DefaultReplicateWindow)
    {
        ArgumentNullException.ThrowIfNull(events);
        RequireNonNegativeFinite(minimumDeltaPsi, nameof(minimumDeltaPsi));
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(window);

        var tested = new List<(string EventId, double DeltaPsi, double LogExpression)>();
        var replicateDifferences = new List<(double DeltaPsi, double LogExpression)>();
        foreach (var (eventId, psi1, expression1, psi2, expression2) in events)
        {
            ValidateReplicates(eventId, psi1, expression1, nameof(events));
            ValidateReplicates(eventId, psi2, expression2, nameof(events));
            double delta = psi2.Average() - psi1.Average();
            double[] log1 = expression1.Select(Math.Log10).ToArray();
            double[] log2 = expression2.Select(Math.Log10).ToArray();
            double logExpression = 0.5 * (log1.Average() + log2.Average());
            if (!double.IsFinite(logExpression))
                logExpression = double.NaN;
            tested.Add((eventId, delta, logExpression));

            if (!double.IsNaN(delta) && !double.IsNaN(logExpression))
            {
                AddReplicateDifferences(psi1, log1, replicateDifferences);
                AddReplicateDifferences(psi2, log2, replicateDifferences);
            }
        }

        var background = replicateDifferences.OrderBy(d => d.LogExpression).ToList();
        double[] sortedLogs = background.Select(d => d.LogExpression).ToArray();
        double[] differences = background.Select(d => Math.Abs(d.DeltaPsi)).ToArray();

        double PValue((string EventId, double DeltaPsi, double LogExpression) e)
        {
            if (double.IsNaN(e.DeltaPsi) || double.IsNaN(e.LogExpression) || differences.Length == 0)
                return double.NaN;
            double magnitude = Math.Abs(e.DeltaPsi);
            return magnitude < minimumDeltaPsi
                ? 1.0
                : EmpiricalPValue(magnitude, e.LogExpression, sortedLogs, differences, window);
        }

        double[] pValues = tested.Select(PValue).ToArray();
        double[] adjusted = StatisticsHelper.BenjaminiHochbergAdjust(pValues, ignoreNaN: true);

        return tested.Select((e, i) => new DifferentialSplicingResult(
            e.EventId, e.DeltaPsi, e.LogExpression, pValues[i], adjusted[i])).ToList();
    }

    private static void ValidateReplicates(
        string eventId, IReadOnlyList<double> psi, IReadOnlyList<double> expression, string parameterName)
    {
        if (psi is null || expression is null || psi.Count == 0 || psi.Count != expression.Count)
            throw new ArgumentException(
                $"Event '{eventId}' needs one PSI and one expression value per replicate, and at least one replicate.", parameterName);
        foreach (double value in psi)
            RequirePsi(value, parameterName);
        foreach (double value in expression)
        {
            // NaN marks a sample without a value, as CalculateEventPSI returns it.
            if (!double.IsNaN(value))
                RequireNonNegativeFinite(value, parameterName);
        }
    }

    private static void AddReplicateDifferences(
        IReadOnlyList<double> psi, double[] logExpression, List<(double DeltaPsi, double LogExpression)> differences)
    {
        for (int a = 0; a < psi.Count; a++)
        {
            for (int b = a + 1; b < psi.Count; b++)
                differences.Add((psi[b] - psi[a], (logExpression[a] + logExpression[b]) * 0.5));
        }
    }

    private static double EmpiricalPValue(
        double absoluteDelta, double logExpression, double[] sortedLogs, double[] differences, int window)
    {
        int half = window / 2;
        int size = Math.Min(2 * half + 1, differences.Length);
        int start = Math.Clamp(ClosestIndex(sortedLogs, logExpression) - half, 0, differences.Length - size);

        int notLarger = 0;
        for (int i = start; i < start + size; i++)
        {
            if (differences[i] <= absoluteDelta)
                notLarger++;
        }

        return (1.0 - (double)notLarger / size) * 0.5;
    }

    /// <summary>Index of the first entry with the value closest to <paramref name="value"/>; the smaller value wins a tie.</summary>
    private static int ClosestIndex(double[] sorted, double value)
    {
        int next = LowerBound(sorted, value);
        if (next == 0)
            return 0;
        double closest = next < sorted.Length && sorted[next] - value < value - sorted[next - 1]
            ? sorted[next]
            : sorted[next - 1];
        return LowerBound(sorted, closest);
    }

    private static int LowerBound(double[] sorted, double value)
    {
        int low = 0, high = sorted.Length;
        while (low < high)
        {
            int middle = low + (high - low) / 2;
            if (sorted[middle] < value)
                low = middle + 1;
            else
                high = middle;
        }

        return low;
    }

    private static double SumExpression(IReadOnlyList<string> transcripts, IReadOnlyDictionary<string, double> expression)
    {
        double sum = 0;
        foreach (string transcript in transcripts)
        {
            if (!expression.TryGetValue(transcript, out double value))
                return double.NaN;
            RequireNonNegativeFinite(value, nameof(expression));
            sum += value;
        }

        return sum;
    }

    private static char NormalizeStrand(char strand, string parameterName) => strand switch
    {
        '-' => '-',
        '+' or '.' or '\0' => '+', // '\0': default(TranscriptIsoform)
        _ => throw new ArgumentException($"Unknown strand '{strand}'; expected '+', '-' or '.'.", parameterName)
    };

    private static List<(int Start, int End)> SortedExons(TranscriptIsoform isoform, string parameterName)
    {
        var exons = (isoform.Exons ?? []).Distinct().OrderBy(e => e.Start).ThenBy(e => e.End).ToList();
        foreach (var (start, end) in exons)
        {
            if (end < start)
                throw new ArgumentException(
                    $"Transcript '{isoform.TranscriptId}' has an exon that ends before it starts ({start}, {end}).", parameterName);
        }

        return exons;
    }

    private static string EventCode(SplicingEventType type) => type switch
    {
        SplicingEventType.SkippedExon => "SE",
        SplicingEventType.RetainedIntron => "RI",
        SplicingEventType.AlternativeFivePrimeSS => "A5",
        SplicingEventType.AlternativeThreePrimeSS => "A3",
        SplicingEventType.MutuallyExclusiveExons => "MX",
        SplicingEventType.AlternativeFirstExon => "AF",
        SplicingEventType.AlternativeLastExon => "AL",
        _ => throw new ArgumentOutOfRangeException(nameof(type), type, "Unknown event type.")
    };

    /// <summary>Event under construction; the transcripts are indices into the locus.</summary>
    private sealed class FoundSplicingEvent(SplicingEventType type, string coordinates, string core, int[] flanks)
    {
        public SplicingEventType Type { get; } = type;
        public string Coordinates { get; } = coordinates;

        /// <summary>The coordinates that must be equal for two events to be merged at variable boundaries.</summary>
        public string Core { get; } = core;

        /// <summary>The coordinates that may then differ.</summary>
        public int[] Flanks { get; } = flanks;
        public int Start { get; set; } = int.MaxValue;
        public int End { get; set; } = int.MinValue;
        public SortedSet<int> Inclusion { get; } = [];
        public SortedSet<int> Exclusion { get; } = [];
    }

    /// <summary>Finds the events of one locus. "Left" and "right" are along the forward axis, whatever the strand.</summary>
    private sealed class SplicingEventFinder
    {
        private readonly List<List<(int Start, int End)>> _transcripts;
        private readonly bool _reverse;
        private readonly bool _variable;
        private readonly int _tolerance;
        private readonly Dictionary<(SplicingEventType, string), FoundSplicingEvent> _events = [];

        // Transcripts by shared structure. An intron is (end of its left exon, start of its right exon).
        private readonly Dictionary<(int Start, int End), SortedSet<int>> _byExon = [];
        private readonly Dictionary<(int Left, int Right), SortedSet<int>> _byIntron = [];
        private readonly Dictionary<int, SortedSet<int>> _byLeftEnd = [];    // transcripts by exon end before an intron
        private readonly Dictionary<int, SortedSet<int>> _byRightStart = []; // transcripts by exon start after an intron
        private readonly Dictionary<int, SortedSet<int>> _leftEnds = [];     // left exon ends by right exon start
        private readonly Dictionary<int, SortedSet<int>> _rightStarts = [];  // right exon starts by left exon end
        private readonly Dictionary<(int Left, int Right), Dictionary<(int Start, int End), SortedSet<int>>> _middleExons = [];
        private readonly Dictionary<int, Dictionary<(int Start, int End), SortedSet<int>>> _leftTerminals = [];
        private readonly Dictionary<int, Dictionary<(int Start, int End), SortedSet<int>>> _rightTerminals = [];

        public SplicingEventFinder(
            List<List<(int Start, int End)>> transcripts, char strand, bool variable, int tolerance)
        {
            _transcripts = transcripts;
            _variable = variable;
            _tolerance = tolerance;
            _reverse = strand == '-';
            for (int t = 0; t < transcripts.Count; t++)
                Index(t, transcripts[t]);
        }

        public IEnumerable<FoundSplicingEvent> Find()
        {
            for (int t = 0; t < _transcripts.Count; t++)
            {
                var exons = _transcripts[t];
                if (_variable)
                    FindVariableBoundaryEvents(t, exons);
                for (int i = 0; i + 1 < exons.Count; i++)
                {
                    if (!_variable)
                    {
                        FindAlternativeSpliceSites(t, exons[i], exons[i + 1]);
                        FindRetainedIntron(t, exons[i], exons[i + 1]);
                    }

                    if (i + 2 < exons.Count)
                        FindSkippedExon(t, exons[i], exons[i + 1], exons[i + 2]);
                }
            }

            foreach (var ((left, right), exons) in _middleExons)
                FindAlternativeExons(SplicingEventType.MutuallyExclusiveExons, exons,
                    e => $"{left}-{e.Start}:{e.End}-{right}", (a, b) => ($"{a}{b}", [left, right]));
            foreach (var (right, exons) in _leftTerminals)
                FindAlternativeExons(
                    _reverse ? SplicingEventType.AlternativeLastExon : SplicingEventType.AlternativeFirstExon, exons,
                    e => $"{e.Start}:{e.End}-{right}", (a, b) => ($"{a.End}:{b.End}", [a.Start, right, b.Start]));
            foreach (var (left, exons) in _rightTerminals)
                FindAlternativeExons(
                    _reverse ? SplicingEventType.AlternativeFirstExon : SplicingEventType.AlternativeLastExon, exons,
                    e => $"{left}-{e.Start}:{e.End}", (a, b) => ($"{a.Start}:{b.Start}", [left, a.End, b.End]));
            if (_variable && _tolerance > 0)
                MergeSimilarEvents();
            return _events.Values;
        }

        private void FindVariableBoundaryEvents(int transcript, List<(int Start, int End)> exons)
        {
            for (int i = 0; i < exons.Count; i++)
            {
                var exon = exons[i];
                foreach (var ((left, right), splicing) in _byIntron)
                {
                    if (exon.Start < left && right < exon.End)
                        Add(SplicingEventType.RetainedIntron, $"{left}-{right}", exon, [transcript], splicing, "", left, right);
                }

                if (i + 1 < exons.Count)
                {
                    foreach (var (end, ending) in _byLeftEnd)
                    {
                        if (exon.Start < end && end < exon.End)
                            Add(_reverse ? SplicingEventType.AlternativeThreePrimeSS : SplicingEventType.AlternativeFivePrimeSS,
                                $"{exon.End}:{end}", exon, [transcript], ending, $"{exon.End}", end);
                    }
                }

                if (i > 0)
                {
                    foreach (var (start, starting) in _byRightStart)
                    {
                        if (exon.Start < start && start < exon.End)
                            Add(_reverse ? SplicingEventType.AlternativeFivePrimeSS : SplicingEventType.AlternativeThreePrimeSS,
                                $"{exon.Start}:{start}", exon, [transcript], starting, $"{exon.Start}", start);
                    }
                }
            }
        }

        /// <summary>Adds to every event the transcripts that the events next to it had before any merging.</summary>
        private void MergeSimilarEvents()
        {
            foreach (var group in _events.Values.GroupBy(e => (e.Type, e.Core)))
            {
                var members = group.Select(e => (Event: e, Inclusion: e.Inclusion.ToArray(), Exclusion: e.Exclusion.ToArray()))
                    .ToList();
                foreach (var (target, _, _) in members)
                {
                    foreach (var (other, inclusion, exclusion) in members)
                    {
                        if (target.Flanks.Zip(other.Flanks).All(f => Math.Abs(f.First - f.Second) <= _tolerance))
                        {
                            target.Inclusion.UnionWith(inclusion);
                            target.Exclusion.UnionWith(exclusion);
                        }
                    }

                    target.Exclusion.ExceptWith(target.Inclusion);
                }
            }
        }

        private void Index(int transcript, List<(int Start, int End)> exons)
        {
            for (int i = 0; i < exons.Count; i++)
            {
                GetOrAdd(_byExon, exons[i]).Add(transcript);
                if (i + 1 < exons.Count)
                {
                    int left = exons[i].End, right = exons[i + 1].Start;
                    GetOrAdd(_byIntron, (left, right)).Add(transcript);
                    GetOrAdd(_byLeftEnd, left).Add(transcript);
                    GetOrAdd(_byRightStart, right).Add(transcript);
                    GetOrAdd(_leftEnds, right).Add(left);
                    GetOrAdd(_rightStarts, left).Add(right);
                }

                if (i + 2 < exons.Count)
                    GetOrAdd(GetOrAdd(_middleExons, (exons[i].End, exons[i + 2].Start)), exons[i + 1]).Add(transcript);
            }

            if (exons.Count >= 2)
            {
                GetOrAdd(GetOrAdd(_leftTerminals, exons[1].Start), exons[0]).Add(transcript);
                GetOrAdd(GetOrAdd(_rightTerminals, exons[^2].End), exons[^1]).Add(transcript);
            }
        }

        private void FindAlternativeSpliceSites(int transcript, (int Start, int End) left, (int Start, int End) right)
        {
            // On '+', a left exon end is a donor (5′ splice site) and a right exon start an acceptor (3′); on '-' the reverse.
            foreach (int end in _leftEnds[right.Start])
            {
                if (left.Start < end && end < left.End)
                    Add(_reverse ? SplicingEventType.AlternativeThreePrimeSS : SplicingEventType.AlternativeFivePrimeSS,
                        $"{left.End}-{right.Start}:{end}-{right.Start}", left, [transcript], _byIntron[(end, right.Start)]);
            }

            foreach (int start in _rightStarts[left.End])
            {
                if (right.Start < start && start < right.End)
                    Add(_reverse ? SplicingEventType.AlternativeFivePrimeSS : SplicingEventType.AlternativeThreePrimeSS,
                        $"{left.End}-{right.Start}:{left.End}-{start}", right, [transcript], _byIntron[(left.End, start)]);
            }
        }

        private void FindRetainedIntron(int transcript, (int Start, int End) left, (int Start, int End) right)
        {
            var retaining = (left.Start, right.End);
            if (_byExon.TryGetValue(retaining, out var transcripts))
                Add(SplicingEventType.RetainedIntron, $"{left.Start}:{left.End}-{right.Start}:{right.End}",
                    retaining, transcripts, [transcript]);
        }

        private void FindSkippedExon(
            int transcript, (int Start, int End) left, (int Start, int End) middle, (int Start, int End) right)
        {
            if (_byIntron.TryGetValue((left.End, right.Start), out var skipping))
                Add(SplicingEventType.SkippedExon, $"{left.End}-{middle.Start}:{middle.End}-{right.Start}",
                    middle, [transcript], skipping, $"{middle}", left.End, right.Start);
        }

        /// <summary>Pairs the non-overlapping exons used in one position; the leftmost exon is the inclusion form.</summary>
        private void FindAlternativeExons(
            SplicingEventType type,
            Dictionary<(int Start, int End), SortedSet<int>> exons,
            Func<(int Start, int End), string> describe,
            Func<(int Start, int End), (int Start, int End), (string Core, int[] Flanks)> split)
        {
            foreach (var (first, including) in exons)
            {
                foreach (var (second, excluding) in exons)
                {
                    if (first.End < second.Start)
                    {
                        var (core, flanks) = split(first, second);
                        Add(type, $"{describe(first)}:{describe(second)}", (first.Start, second.End), including, excluding,
                            core, flanks);
                    }
                }
            }
        }

        private void Add(
            SplicingEventType type, string coordinates, (int Start, int End) span,
            IEnumerable<int> including, IEnumerable<int> excluding, string core = "", params int[] flanks)
        {
            if (!_events.TryGetValue((type, coordinates), out var found))
                _events[(type, coordinates)] = found = new FoundSplicingEvent(type, coordinates, core, flanks);
            found.Start = Math.Min(found.Start, span.Start);
            found.End = Math.Max(found.End, span.End);
            found.Inclusion.UnionWith(including);
            found.Exclusion.UnionWith(excluding);
        }

        private static TValue GetOrAdd<TKey, TValue>(Dictionary<TKey, TValue> map, TKey key)
            where TKey : notnull
            where TValue : new()
        {
            if (!map.TryGetValue(key, out var value))
                map[key] = value = new TValue();
            return value;
        }
    }
}
