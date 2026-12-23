using System.Collections.Concurrent;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Analysis;

public static partial class ProteinMotifFinder
{
    /// <summary>
    /// The mini-profiles of the PROSITE file <c>evaluator.dat</c>, which rate pattern hits (<c>ps_scan.pl -b</c>).
    /// </summary>
    /// <remarks>
    /// <para>
    /// The pattern PSnnnnn is evaluated by the profile MPnnnnn. A hit gets the <see cref="MotifMatch.LevelTag"/> <c>(0)</c>
    /// when one match of that profile (level -1 or higher, or the <c>-l</c> level) covers it entirely, else <c>(-1)</c>.
    /// Hits of patterns without a mini-profile, and of patterns with <see cref="PrositeEntry.SkipFlag"/>, are not tagged.
    /// No hit is removed and no level changes. This follows <c>ps_scan.pl</c> 1.93; release 1.91 stopped looking at the
    /// first profile match that starts behind the hit, which matters only if matches are not in position order.
    /// </para>
    /// <para>
    /// <c>evaluator.dat</c> is not part of this library: like <c>prosite.dat</c> it is copyrighted by the SIB Swiss
    /// Institute of Bioinformatics and distributed under CC BY-NC-ND 4.0; download it from
    /// https://ftp.expasy.org/databases/prosite/evaluator.dat. Instances are thread-safe.
    /// </para>
    /// </remarks>
    public sealed partial class PrositeEvaluator
    {
        private readonly Dictionary<string, PrositeEntry> _entries = new(StringComparer.Ordinal);
        private readonly ConcurrentDictionary<string, PrositeProfile> _profiles = new(StringComparer.Ordinal);

        /// <summary>Creates an evaluator from the entries of <c>evaluator.dat</c>.</summary>
        /// <param name="entries">Entries from <see cref="ReadPrositeEntries"/>; only profile entries are used.</param>
        /// <exception cref="ArgumentException">There is no profile entry.</exception>
        public PrositeEvaluator(IEnumerable<PrositeEntry> entries)
        {
            ArgumentNullException.ThrowIfNull(entries);
            foreach (PrositeEntry entry in entries.Where(e => e.Type == PrositeEntryType.Profile))
                _entries.TryAdd(entry.Accession, entry);
            if (_entries.Count == 0)
                throw new ArgumentException("No mini-profile (MATRIX) entries.", nameof(entries));
        }

        /// <summary>Reads <c>evaluator.dat</c>.</summary>
        /// <param name="reader">Text of the file; not disposed.</param>
        public static PrositeEvaluator Load(TextReader reader) => new(ReadPrositeEntries(reader));

        /// <summary>Number of mini-profiles.</summary>
        public int Count => _entries.Count;

        [GeneratedRegex(@"PS(\d{5})")]
        private static partial Regex PatternAccession();

        /// <summary>Tags the hits of one pattern entry.</summary>
        internal IEnumerable<MotifMatch> Evaluate(
            PrositeEntry pattern, string sequence, IEnumerable<MotifMatch> hits, int level)
        {
            Match accession = PatternAccession().Match(pattern.Accession);
            if (pattern.SkipFlag || !accession.Success
                || !_entries.TryGetValue("MP" + accession.Groups[1].Value, out PrositeEntry? entry))
                return hits;

            return Tag(entry);

            IEnumerable<MotifMatch> Tag(PrositeEntry miniProfile)
            {
                var found = hits.ToList();
                if (found.Count == 0)
                    yield break;

                // As for profile scans, level 0 also accepts the weak matches (ps_scan).
                var matches = Profile(miniProfile).FindMatches(sequence, new PrositeProfileScanOptions(Level: level == 0 ? -1 : level));
                foreach (MotifMatch hit in found)
                {
                    bool covered = matches.Any(m => m.Start <= hit.Start && m.End >= hit.End);
                    yield return hit with { LevelTag = covered ? "(0)" : "(-1)" };
                }
            }
        }

        private PrositeProfile Profile(PrositeEntry entry) => _profiles.GetOrAdd(entry.Accession, _ =>
        {
            try
            {
                return PrositeProfile.Parse(entry.Matrix);
            }
            catch (FormatException e)
            {
                throw new FormatException($"PROSITE entry {entry.Accession}: {e.Message}", e);
            }
        });
    }
}
