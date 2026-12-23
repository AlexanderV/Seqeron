using System.Globalization;

namespace Seqeron.Genomics.Analysis;

public static partial class ProteinMotifFinder
{
    /// <summary>
    /// The <c>FTREP</c> post-processing of ps_scan (FTrep, L. Cerutti), a Fourier-transform test for tandem repeats:
    /// <c>PP /FTREP: PSnnnnn(maxScore|cutOff|size|gapFactor|filter);</c>.
    /// </summary>
    /// <remarks>
    /// Each match, extended to the full profile, is a pulse (raw score / maxScore)·sinc²(2π(x − centre)/length). Matches
    /// whose centres are at most gapFactor·size apart form a group. A group passes when the integral of the product of its
    /// summed pulses and the pulses shifted by one period (size) exceeds cutOff. Then every weak match of a passing group
    /// gets level 0 (<c>PROMOTED_FTREP</c>), every other weak match level -2 (<c>DEMOTED_FTREP</c>). With a filter value,
    /// no group passes unless the best normalized score reaches it. PROSITE release 2026_04 has no <c>FTREP</c> line; the
    /// rule serves older or user-made data files.
    /// </remarks>
    private static class FourierRepeats
    {
        /// <summary>The value of pi in ps_scan.</summary>
        private const double Pi = 3.14159265;

        private readonly record struct Pulse(int Start, int End, double Amplitude, double Centre, int Width)
        {
            /// <summary>Squared cardinal sine of the Fourier transform, ft() of ps_scan.</summary>
            public double At(double x)
            {
                if (Width < 1)
                    return 0;
                double t = 2 * Pi * (x - Centre) / Width;
                double sinc = t == 0 ? 1 : Math.Sin(t) / t;
                return Amplitude * (sinc * sinc);
            }
        }

        public static void Apply(ProfileEntryMatches target, string parameters)
        {
            string[] fields = parameters.TrimEnd('|').Split('|');
            double maxScore = Number(0), cutOff = Number(1), period = Number(2), gapFactor = Number(3);
            double? filter = fields.Length > 4 ? Number(4) : null;
            if (!(maxScore > 0))
                throw new FormatException($"PROSITE entry {target.Accession}: FTREP needs a positive maximal score: \"{parameters}\".");

            int length = target.Source.Profile.Length;
            List<Pulse> pulses = target.Hits.ConvertAll(hit =>
            {
                PrositeProfileMatch match = hit.Match;
                // 1-based positions of the match and of the region the whole profile would cover.
                int start = match.Start + 1, end = match.End + 1;
                int extendedStart = start - match.ProfileStart + 1;
                int width = 1 + end + (length - match.ProfileEnd) - extendedStart;
                return new Pulse(start, end, match.RawScore / maxScore, width / 2.0 + extendedStart, width);
            });

            var selected = new bool[pulses.Count];
            foreach (List<int> group in Group(pulses, gapFactor * period))
            {
                if (cutOff < Autocorrelation(pulses, group, period))
                    group.ForEach(i => selected[i] = true);
            }

            if (filter is { } minimum && target.Hits.Max(h => h.Score) < minimum)
                Array.Clear(selected);

            for (int i = 0; i < selected.Length; i++)
            {
                LeveledMatch hit = target.Hits[i];
                if (hit.Level >= 0)
                    continue;
                if (selected[i])
                    hit.Set(0, "PROMOTED_FTREP");
                else
                    hit.Set(-2, "DEMOTED_FTREP");
            }

            double Number(int field) => field < fields.Length
                && double.TryParse(fields[field], NumberStyles.Float, CultureInfo.InvariantCulture, out double value) ? value : 0;
        }

        /// <summary>Matches by start position (one per position, the last one), split where centres are too far apart.</summary>
        private static List<List<int>> Group(List<Pulse> pulses, double maximalDistance)
        {
            var byStart = new SortedDictionary<int, int>();
            for (int i = 0; i < pulses.Count; i++)
                byStart[pulses[i].Start] = i;

            var groups = new List<List<int>>();
            int previous = -1;
            foreach (int i in byStart.Values)
            {
                if (previous < 0 || pulses[i].Centre - pulses[previous].Centre > maximalDistance)
                    groups.Add([]);
                groups[^1].Add(i);
                previous = i;
            }

            return groups;
        }

        /// <summary>Trapezoidal integral over the group region of the pulses times the pulses one period further.</summary>
        private static double Autocorrelation(List<Pulse> pulses, List<int> group, double period)
        {
            if (group.Count < 2)
                return 0;

            int start = pulses[group[0]].Start, end = pulses[group[^1]].End;
            double integral = 0, previous = 0;
            for (int x = start; x <= end; x++)
            {
                double sum = 0, shifted = 0;
                for (int g = 0; g < group.Count; g++)
                {
                    // The first member looks one period ahead at its successor, the others back at their predecessor.
                    int direction = g == 0 ? 1 : -1;
                    sum += pulses[group[g]].At(x);
                    shifted += pulses[group[g + direction]].At(x + period * direction);
                }

                double product = sum * shifted;
                if (x > start)
                    integral += (product + previous) / 2;
                previous = product;
            }

            return integral;
        }
    }
}
