using System.Numerics;
using System.Runtime.InteropServices;

namespace Seqeron.Genomics.Chromosome;

public static partial class ChromosomeAnalyzer
{
    #region Higher-order repeat annotation — records

    /// <summary>All higher-order repeats (HORs) of an alpha-satellite array.</summary>
    /// <param name="Monomers">Monomers of the array, 5'→3' on the strand of the majority.</param>
    /// <param name="MonomerTypes">Type of every monomer, numbered from 1 in the order of appearance. Near-identical monomers
    /// have the same type.</param>
    /// <param name="TypeSimilarityPercent">Similarity threshold (100·(1 − edit distance / longer length)) the types were
    /// formed with; NaN for an empty annotation.</param>
    /// <param name="Repeats">The HORs, best score first.</param>
    public sealed record HigherOrderRepeatAnnotation(
        IReadOnlyList<AlphaSatelliteMonomer> Monomers,
        IReadOnlyList<int> MonomerTypes,
        double TypeSimilarityPercent,
        IReadOnlyList<HigherOrderRepeat> Repeats);

    /// <summary>One HOR: a unit of monomer types and the regions in which it is repeated in tandem.</summary>
    /// <param name="Unit">Monomer types of the unit, starting where the list of numbers is smallest (…4,1,2,3,4,1… → 1,2,3,4).
    /// A tandem repeat inside the unit is written once.</param>
    /// <param name="RepeatCount">Number of units in all regions.</param>
    /// <param name="Coverage">Fraction of the monomers of the array that lie in the regions, nested repeats included.</param>
    /// <param name="Score"><paramref name="Coverage"/> × degree of local nesting = units × unit length / monomers of the array
    /// (Gao et al. 2023, eq. 2-4).</param>
    /// <param name="Regions">The regions, in array order.</param>
    /// <param name="CanonicalUnit">Most frequent copy written out in full: tandem repeats inside the unit are kept. When types
    /// recur in it the HOR is a cascading HOR (Glunčić et al. 2024).</param>
    public sealed record HigherOrderRepeat(
        IReadOnlyList<int> Unit,
        int RepeatCount,
        double Coverage,
        double Score,
        IReadOnlyList<HigherOrderRepeatRegion> Regions,
        IReadOnlyList<int> CanonicalUnit)
    {
        /// <summary>True when a monomer type occurs more than once in <see cref="CanonicalUnit"/>.</summary>
        public bool IsCascading => CanonicalUnit.Distinct().Count() < CanonicalUnit.Count;
    }

    /// <summary>A run of complete HOR units.</summary>
    /// <param name="FirstMonomer">Index of the first monomer in <see cref="HigherOrderRepeatAnnotation.Monomers"/>.</param>
    /// <param name="MonomerCount">Monomers in the region, nested repeats included.</param>
    /// <param name="RepeatCount">Units in the region.</param>
    public readonly record struct HigherOrderRepeatRegion(int FirstMonomer, int MonomerCount, int RepeatCount);

    /// <summary>One copy of a HOR unit in the array.</summary>
    /// <param name="FirstMonomer">Index of the first monomer in <see cref="HigherOrderRepeatAnnotation.Monomers"/>.</param>
    /// <param name="Start">0-based start in the sequence.</param>
    /// <param name="End">0-based end in the sequence, exclusive.</param>
    /// <param name="MonomerTypes">Types of its monomers.</param>
    /// <param name="UnitPositions">1-based position in the canonical unit that each monomer corresponds to; 0 for a monomer
    /// whose type does not occur in the unit. A skipped position is a deletion, a step back a tandem duplication.</param>
    /// <param name="IsCanonical">True when the copy has every monomer of the unit once and in order.</param>
    public readonly record struct HigherOrderRepeatCopy(
        int FirstMonomer,
        int Start,
        int End,
        IReadOnlyList<int> MonomerTypes,
        IReadOnlyList<int> UnitPositions,
        bool IsCanonical);

    #endregion

    #region Higher-order repeat annotation

    // Similarity thresholds and longest unit of Gao et al. 2023 ("Mining HORs").
    private const double LowestTypeSimilarityPercent = 94.0;
    private const double TypeSimilarityStepPercent = 0.5;
    private const int DefaultMaxUnitMonomers = 40;

    /// <summary>Bases of the D1 consensus around the position where the annotation cuts monomers: before the last
    /// <see cref="AnnotationStartLength"/> bases, where the alpha-satellite template published with HiCAT starts.</summary>
    private const string AnnotationCutSite = "TTTGAAACACTCTTTTTGTAGAATCTGCAAGTGGA";
    private const int AnnotationStartLength = 14;

    /// <summary>The default reference, every monomer rotated to start at <see cref="AnnotationCutSite"/>.</summary>
    private static readonly Lazy<IReadOnlyList<AlphaSatelliteReferenceMonomer>> AnnotationReference = new(() =>
        [.. LoadSuprachromosomalFamilyReference().Select(monomer =>
        {
            string bases = monomer.Sequence;
            var site = ApproximateMatcher.FindEditEndPositions(bases + bases, AnnotationCutSite, AnnotationCutSite.Length)
                .Where(match => match.EndPosition >= AnnotationCutSite.Length)
                .OrderBy(match => match.Distance).ThenByDescending(match => match.EndPosition)
                .First();
            int start = (site.EndPosition + 1 - AnnotationStartLength) % bases.Length;
            return monomer with { Sequence = bases[start..] + bases[..start] };
        })]);

    /// <summary>
    /// Finds every HOR of an alpha-satellite array, including HORs whose units contain tandem repeats themselves (local
    /// nesting) and minor HORs next to the dominant one. <see cref="DetectHigherOrderRepeat(string, int)"/> reports the
    /// dominant period only.
    /// </summary>
    /// <param name="sequence">Alpha-satellite array (case-insensitive, either strand).</param>
    /// <param name="typeSimilarityPercent">Two monomers are linked when they are more similar than this. Null (default) tries
    /// 94, 94.5, … 99.5 and keeps the threshold with the largest coverage by HORs.</param>
    /// <param name="maxUnitMonomers">Longest unit searched for, nested repeats counted once (default 40).</param>
    /// <param name="reference">Reference monomers for the decomposition; monomers are cut where these start. Defaults to
    /// <see cref="LoadSuprachromosomalFamilyReference"/>, cut at the position where the template of the published method starts
    /// (AATCTGCAAG…).</param>
    /// <returns>The annotation; without monomers when the sequence holds no alpha satellite.</returns>
    /// <remarks>
    /// <para>Hierarchical tandem repeat mining of Gao S, et al. (2023), "HiCAT: a tool for automatic annotation of centromere
    /// structure", Genome Biology 24:58, implemented from the description and pseudocode in the paper. The array is split
    /// into monomers (<see cref="DecomposeAlphaSatellite"/>); the graph of similar monomers is divided into types by the
    /// Louvain method (<see cref="LouvainCommunities"/>); tandem repeats of types are searched from unit length 1 upwards,
    /// each found repeat is compressed to one unit and the search starts again, so that a repeat inside a unit does not hide
    /// the longer repeat around it.</para>
    /// <para>Where monomers are cut matters: a hybrid of two monomer types (chromosomes 5 and 9) is similar enough to one of its parents to be
    /// merged with it when the cut leaves the exchanged part small. The blocks are therefore not those of
    /// <see cref="DecomposeAlphaSatellite"/>.</para>
    /// <para>Repeats of one unit in different places are one HOR. Time grows with the square of the number of different
    /// monomers.</para>
    /// </remarks>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="typeSimilarityPercent"/> is outside [50, 100), or
    /// <paramref name="maxUnitMonomers"/> &lt; 1.</exception>
    /// <exception cref="ArgumentException">The reference set is empty or holds an empty sequence.</exception>
    public static HigherOrderRepeatAnnotation AnnotateHigherOrderRepeats(
        string sequence,
        double? typeSimilarityPercent = null,
        int maxUnitMonomers = DefaultMaxUnitMonomers,
        IReadOnlyList<AlphaSatelliteReferenceMonomer>? reference = null)
    {
        if (typeSimilarityPercent is { } given && !(given is >= 50 and < 100))
            throw new ArgumentOutOfRangeException(nameof(typeSimilarityPercent), given, "The similarity must be in [50, 100).");
        ArgumentOutOfRangeException.ThrowIfLessThan(maxUnitMonomers, 1);
        var references = reference is null ? AnnotationReference.Value : ValidateReference(reference);

        string upper = SequenceCase.ToUpperAscii(sequence ?? "");
        var array = upper.Length == 0 ? [] : AlphaSatelliteArray(Decompose(upper, references));
        if (array.Count == 0)
            return new HigherOrderRepeatAnnotation([], [], double.NaN, []);

        var network = new MonomerNetwork(
            array.Select(m => Oriented(upper, m.Start, m.End, m.IsReverseStrand)).ToArray(),
            typeSimilarityPercent ?? LowestTypeSimilarityPercent);

        var thresholds = typeSimilarityPercent is { } single
            ? [single]
            : Enumerable.Range(0, (int)Math.Round((100 - LowestTypeSimilarityPercent) / TypeSimilarityStepPercent))
                .Select(i => LowestTypeSimilarityPercent + i * TypeSimilarityStepPercent);

        HigherOrderRepeatAnnotation? best = null;
        double bestCoverage = -1;
        foreach (double threshold in thresholds)
        {
            int[] types = network.TypesAt(threshold);
            var repeats = MineHigherOrderRepeats(types, maxUnitMonomers, out double coverage);
            if (coverage > bestCoverage)
            {
                bestCoverage = coverage;
                best = new HigherOrderRepeatAnnotation(array, types, threshold, repeats);
            }
        }

        return best!;
    }

    /// <summary>The different monomers of an array and the edit distances between the similar ones.</summary>
    private sealed class MonomerNetwork
    {
        private readonly int[] _node;
        private readonly List<(int A, int B, double Similarity)> _links = [];
        private readonly int _nodeCount;

        internal MonomerNetwork(string[] monomers, double lowestSimilarityPercent)
        {
            var numbers = new Dictionary<string, int>();
            foreach (string monomer in monomers)
                numbers.TryAdd(monomer, numbers.Count);
            _node = monomers.Select(m => numbers[m]).ToArray();
            _nodeCount = numbers.Count;

            string[] distinct = [.. numbers.OrderBy(n => n.Value).Select(n => n.Key)];
            var profiles = distinct.Select(KmerProfile).ToArray();
            for (int i = 0; i < distinct.Length; i++)
            {
                for (int j = i + 1; j < distinct.Length; j++)
                {
                    int longer = Math.Max(distinct[i].Length, distinct[j].Length);
                    int maxEdits = (int)Math.Floor(longer * (1 - lowestSimilarityPercent / 100) + 1e-9);

                    // q-gram lemma: strings within e edits share at least longer − q + 1 − q·e q-grams.
                    int required = longer - IdentityFilterKmer + 1 - IdentityFilterKmer * maxEdits;
                    if (profiles[i] is { } a && profiles[j] is { } b && SharedKmers(a, b) < required)
                        continue;
                    double similarity = 100 * (1 - ApproximateMatcher.EditDistance(distinct[i], distinct[j]) / (double)longer);
                    if (similarity > lowestSimilarityPercent)
                        _links.Add((i, j, similarity));
                }
            }
        }

        /// <summary>Communities of the graph that links monomers more similar than the threshold, numbered from 1.</summary>
        internal int[] TypesAt(double similarityPercent)
        {
            int[] community = LouvainCommunities.Find(
                _nodeCount, _links.Where(l => l.Similarity > similarityPercent).Select(l => (l.A, l.B)).ToList());
            return _node.Select(n => community[n] + 1).ToArray();
        }

        /// <summary>Counts of all 5-mers; null when the monomer has a symbol other than A, C, G, T.</summary>
        private static byte[]? KmerProfile(string monomer)
        {
            if (monomer.Length > byte.MaxValue || monomer.AsSpan().ContainsAnyExcept("ACGT"))
                return null;

            var profile = new byte[1 << (2 * IdentityFilterKmer)];
            if (monomer.Length < IdentityFilterKmer)
                return profile;
            foreach (var (kmer, count) in KmerAnalyzer.CountKmers(monomer, IdentityFilterKmer))
                profile[kmer.Aggregate(0, (index, c) => index * 4 + "ACGT".IndexOf(c))] = (byte)count;
            return profile;
        }

        private static int SharedKmers(byte[] a, byte[] b)
        {
            var va = MemoryMarshal.Cast<byte, Vector<byte>>(a);
            var vb = MemoryMarshal.Cast<byte, Vector<byte>>(b);
            int shared = 0;
            for (int i = 0; i < va.Length; i++)
                shared += Vector.Sum(Vector.Min(va[i], vb[i])); // fits a byte: a monomer has at most 255 k-mers
            return shared;
        }
    }

    /// <summary>
    /// One element of the compressed array. Elements tile the full array: this one stands for the monomers from
    /// <paramref name="Start"/> up to the start of the next element. <paramref name="Repeat"/> is the tandem repeat it is a
    /// unit of (−1: none).
    /// </summary>
    private readonly record struct ArrayElement(int Type, int Start, int Repeat);

    /// <summary>A tandem repeat of <paramref name="Unit"/>. ElementStarts holds the start (in the full array) of every element
    /// of every copy, and the end of the last one.</summary>
    private sealed record TandemRun(int[] Unit, int[] ElementStarts)
    {
        internal int Start => ElementStarts[0];
        internal int End => ElementStarts[^1];
        internal int Copies => (ElementStarts.Length - 1) / Unit.Length;
    }

    /// <summary>
    /// Hierarchical tandem repeat mining (Gao et al. 2023, Additional file 1, Algorithm 1). All: repeats of all rounds;
    /// Top: the outermost ones, which do not overlap.
    /// </summary>
    private static (List<TandemRun> All, List<TandemRun> Top) MineTandemRuns(int[] types, int maxUnitMonomers)
    {
        var all = new List<TandemRun>();
        var elements = types.Select((type, i) => new ArrayElement(type, i, -1)).ToList();
        for (int unit = 1; unit <= Math.Min(maxUnitMonomers, elements.Count / 2);)
        {
            var found = NewTandemRuns(elements, unit);
            if (found.Count == 0)
            {
                unit++;
                continue;
            }

            var compressed = new List<ArrayElement>();
            int next = 0;
            foreach (var (first, count) in found)
            {
                compressed.AddRange(elements[next..first]);
                next = first + count;
                int end = next < elements.Count ? elements[next].Start : types.Length;
                all.Add(new TandemRun(
                    elements.GetRange(first, unit).Select(e => e.Type).ToArray(),
                    [.. elements.GetRange(first, count).Select(e => e.Start), end]));
                compressed.AddRange(elements.GetRange(first, unit).Select(e => e with { Repeat = all.Count - 1 }));
            }

            compressed.AddRange(elements[next..]);
            elements = compressed;
            unit = 1;
        }

        return (all, elements.Where(e => e.Repeat >= 0).Select(e => e.Repeat).Distinct().Select(r => all[r]).ToList());
    }

    /// <summary>
    /// Element ranges of the tandem repeats with a given unit length that are not part of a known repeat. A repeat that ends
    /// inside a known one is cut back to its border.
    /// </summary>
    private static List<(int First, int Count)> NewTandemRuns(List<ArrayElement> elements, int unit)
    {
        var runs = new List<(int First, int Count)>();
        int free = 0, i = 0;
        while (i + unit < elements.Count)
        {
            int first = i;
            while (i + unit < elements.Count && elements[i].Type == elements[i + unit].Type)
                i++;
            int end = i++ + unit;

            first = Math.Max(first, free);
            while (first < end && SplitsRepeat(first))
                first++;
            int count = (end - first) / unit * unit;
            while (count >= 2 * unit && SplitsRepeat(first + count))
                count -= unit;

            bool isKnown = count > 0 && elements[first].Repeat >= 0
                && elements[first].Repeat == elements[first + count - 1].Repeat;
            if (count < 2 * unit || isKnown)
                continue;

            runs.Add((first, count));
            free = first + count;
        }

        return runs;

        // True when a border before element k would cut a known repeat in two.
        bool SplitsRepeat(int k) => k > 0 && k < elements.Count
            && elements[k].Repeat >= 0 && elements[k].Repeat == elements[k - 1].Repeat;
    }

    private static List<HigherOrderRepeat> MineHigherOrderRepeats(int[] types, int maxUnitMonomers, out double coverage)
    {
        var (all, top) = MineTandemRuns(types, maxUnitMonomers);
        coverage = top.Where(r => r.Unit.Length > 1).Sum(r => r.End - r.Start) / (double)types.Length;
        return all.Where(r => r.Unit.Length > 1)
            .GroupBy(r => string.Join(',', Rotate(r.Unit, SmallestRotation(r.Unit))))
            .Select(g => Merge([.. g], types))
            .OrderByDescending(h => h.Score)
            .ThenBy(h => h.Regions[0].FirstMonomer)
            .ToList();
    }

    private static HigherOrderRepeat Merge(List<TandemRun> runs, int[] types)
    {
        runs.Sort((a, b) => a.Start.CompareTo(b.Start));
        int[] unit = Rotate(runs[0].Unit, SmallestRotation(runs[0].Unit));

        int covered = 0, reached = 0;
        foreach (var run in runs)
        {
            covered += Math.Max(0, run.End - Math.Max(run.Start, reached));
            reached = Math.Max(reached, run.End);
        }

        int copies = runs.Sum(r => r.Copies);
        return new HigherOrderRepeat(
            unit, copies, covered / (double)types.Length, copies * unit.Length / (double)types.Length,
            runs.Select(r => new HigherOrderRepeatRegion(r.Start, r.End - r.Start, r.Copies)).ToList(),
            CanonicalUnit(runs, types));
    }

    /// <summary>The most frequent written-out copy (on a tie the shortest, then the first met), all copies cut at the start of the unit.</summary>
    private static int[] CanonicalUnit(List<TandemRun> runs, int[] types)
    {
        var counts = new Dictionary<string, (int Count, int Order, int[] Copy)>();
        foreach (var run in runs)
        {
            int length = run.Unit.Length;
            for (int i = SmallestRotation(run.Unit); i + length < run.ElementStarts.Length; i += length)
            {
                int[] copy = types[run.ElementStarts[i]..run.ElementStarts[i + length]];
                string key = string.Join(',', copy);
                counts[key] = counts.TryGetValue(key, out var seen)
                    ? seen with { Count = seen.Count + 1 }
                    : (1, counts.Count, copy);
            }
        }

        return counts.Values.OrderByDescending(c => c.Count).ThenBy(c => c.Copy.Length).ThenBy(c => c.Order).First().Copy;
    }

    private static int[] Rotate(int[] unit, int first) => [.. unit[first..], .. unit[..first]];

    /// <summary>Start of the lexicographically smallest rotation.</summary>
    private static int SmallestRotation(int[] unit)
    {
        int best = 0;
        for (int r = 1; r < unit.Length; r++)
        {
            int k = 0;
            while (k < unit.Length && unit[(r + k) % unit.Length] == unit[(best + k) % unit.Length])
                k++;
            if (k < unit.Length && unit[(r + k) % unit.Length] < unit[(best + k) % unit.Length])
                best = r;
        }

        return best;
    }

    /// <summary>
    /// Splits an array into the copies of one HOR and shows how each copy differs from the canonical unit: monomers deleted,
    /// duplicated in tandem, or foreign to the unit.
    /// </summary>
    /// <param name="annotation">Result of <see cref="AnnotateHigherOrderRepeats"/>.</param>
    /// <param name="repeat">The HOR, normally one of <see cref="HigherOrderRepeatAnnotation.Repeats"/>. Its
    /// <see cref="HigherOrderRepeat.CanonicalUnit"/> is used.</param>
    /// <returns>The copies in array order.</returns>
    /// <remarks>
    /// <para>"The most common HOR copy … is referred to as canonical. Copies in the same HOR array that contain inserts or
    /// deletions compared to the canonical HOR copy are known as variants" (Glunčić et al. 2024, doi:10.3390/ijms25084395).
    /// Every monomer is placed on a position of the unit with its type, with the fewest jumps, a step to the next position (or
    /// from the last to the first) not being a jump. A copy ends where the position returns to the first one, or where it
    /// goes back after the last one; any other step back stays in the copy as a duplication.</para>
    /// <para>The paper does not say how the first position of the unit is chosen. Here it is the one that gives the most canonical
    /// copies (the first of equal ones). When the same monomers are duplicated in several copies, this can make them the start of
    /// the unit: each extra duplicate is then a short copy of its own. Foreign monomers belong to the copy
    /// around them; a run of them as long as the unit separates two copies and is in none.</para>
    /// </remarks>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">The unit is empty.</exception>
    public static IReadOnlyList<HigherOrderRepeatCopy> FindHigherOrderRepeatCopies(
        HigherOrderRepeatAnnotation annotation, HigherOrderRepeat repeat)
    {
        ArgumentNullException.ThrowIfNull(annotation);
        ArgumentNullException.ThrowIfNull(repeat);
        int[] unit = [.. repeat.CanonicalUnit];
        if (unit.Length == 0)
            throw new ArgumentException("The unit has no monomers.", nameof(repeat));

        int[] positions = PlaceOnUnit(annotation.MonomerTypes, unit);
        var best = Enumerable.Range(0, unit.Length)
            .Select(phase => CutIntoCopies(positions, unit.Length, phase))
            .MaxBy(cut => cut.Copies.Count(c => IsCanonicalCopy(positions, c, unit.Length, cut.Phase)));

        return best.Copies.Select(copy =>
        {
            var monomers = Enumerable.Range(copy.First, copy.Count).ToList();
            return new HigherOrderRepeatCopy(
                copy.First,
                monomers.Min(i => annotation.Monomers[i].Start),
                monomers.Max(i => annotation.Monomers[i].End),
                monomers.Select(i => annotation.MonomerTypes[i]).ToArray(),
                monomers.Select(i => PositionInPhase(positions[i], unit.Length, best.Phase) + 1).ToArray(),
                IsCanonicalCopy(positions, copy, unit.Length, best.Phase));
        }).ToList();
    }

    /// <summary>Position (0-based, −1 for a type foreign to the unit) of every monomer on the cyclic unit with the fewest
    /// jumps. Among equally good placements the smaller positions win.</summary>
    private static int[] PlaceOnUnit(IReadOnlyList<int> types, int[] unit)
    {
        var known = Enumerable.Range(0, types.Count).Where(i => unit.Contains(types[i])).ToArray();
        var from = new int[known.Length, unit.Length];
        var cost = new int[unit.Length];
        for (int k = 0; k < known.Length; k++)
        {
            int cheapest = Array.IndexOf(cost, cost.Min());
            var next = new int[unit.Length];
            for (int p = 0; p < unit.Length; p++)
            {
                int previous = (p + unit.Length - 1) % unit.Length;
                from[k, p] = cost[previous] <= cost[cheapest] + 1 && cost[previous] != Unreachable ? previous : cheapest;
                next[p] = unit[p] == types[known[k]]
                    ? Math.Min(cost[previous], cost[cheapest] + 1)
                    : Unreachable;
            }

            cost = next;
        }

        var positions = new int[types.Count];
        Array.Fill(positions, -1);
        int position = Array.IndexOf(cost, cost.Min());
        for (int k = known.Length - 1; k >= 0; k--)
        {
            positions[known[k]] = position;
            position = from[k, position];
        }

        return positions;
    }

    private const int Unreachable = int.MaxValue / 2;

    private static int PositionInPhase(int position, int unitLength, int phase) =>
        position < 0 ? -1 : (position + unitLength - phase) % unitLength;

    private static (int Phase, List<(int First, int Count)> Copies) CutIntoCopies(int[] positions, int unitLength, int phase)
    {
        var copies = new List<(int First, int Count)>();
        int first = -1, last = -1;
        for (int i = 0; i < positions.Length; i++)
        {
            int position = PositionInPhase(positions[i], unitLength, phase);
            if (position < 0)
                continue;

            if (first >= 0)
            {
                int previous = PositionInPhase(positions[last], unitLength, phase);
                bool returns = position <= previous && (position == 0 || previous == unitLength - 1);
                bool interrupted = i - last - 1 >= unitLength;
                if (returns || interrupted)
                {
                    // Foreign monomers between two copies close the first one.
                    copies.Add((first, (interrupted ? last + 1 : i) - first));
                    first = -1;
                }
            }

            first = first < 0 ? i : first;
            last = i;
        }

        if (first >= 0)
            copies.Add((first, last + 1 - first));
        return (phase, copies);
    }

    private static bool IsCanonicalCopy(int[] positions, (int First, int Count) copy, int unitLength, int phase) =>
        copy.Count == unitLength
        && Enumerable.Range(0, unitLength).All(k => PositionInPhase(positions[copy.First + k], unitLength, phase) == k);

    #endregion
}
