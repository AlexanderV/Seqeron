using System.Globalization;

namespace Seqeron.Genomics.Analysis;

public static partial class ProteinMotifFinder
{
    /// <summary>A profile entry of a PROSITE data file with its parsed profile, ready for repeated scans.</summary>
    public sealed record PrositeProfileEntry(PrositeEntry Entry, PrositeProfile Profile);

    /// <summary>Options of a scan against PROSITE profiles. The default instance is <c>ps_scan.pl -m -d prosite.dat</c>.</summary>
    /// <param name="Level"><c>-l</c>: lowest cut-off level to report. 0 = the matches PROSITE counts as hits; -1 adds the
    /// weak ones.</param>
    /// <param name="PostProcess">
    /// Apply the post-processing of ps_scan (false = <c>--nopp</c>). Weak matches (level -1) are then searched too, and
    /// levels are raised or lowered: weak matches of repeat profiles (cut-off texts <c>R?</c>, <c>RR</c>) count when the
    /// protein has a strong one or their scores add up; the <c>PP</c> lines <c>PROMOTED_BY</c>, <c>DEMOTED_BY</c>,
    /// <c>COMPETES_HIT_WITH</c> and <c>COMPETES_SEQ_WITH</c> relate matches of different entries, as far as both are scanned.
    /// </param>
    /// <param name="SkipFrequentMotifs"><c>-s</c>: leave out entries with <see cref="PrositeEntry.SkipFlag"/>.</param>
    /// <param name="Accessions"><c>-p PSnnnnn</c>: scan only these entries. <c>null</c> or empty = all.</param>
    public sealed record PrositeProfileDatabaseScanOptions(
        int Level = 0,
        bool PostProcess = true,
        bool SkipFrequentMotifs = false,
        IReadOnlyCollection<string>? Accessions = null);

    /// <summary>A match of a PROSITE profile entry.</summary>
    /// <param name="Accession">Accession of the entry, e.g. <c>PS50002</c>.</param>
    /// <param name="Id">Identifier of the entry, e.g. <c>SH3</c>.</param>
    /// <param name="Level">Cut-off level after post-processing; the level by score alone is in <paramref name="Match"/>.</param>
    /// <param name="LevelTag">Why post-processing changed the level, in the words of ps_scan (e.g. <c>R</c>,
    /// <c>PROMOTED_BY_PS50404</c>, <c>OUTCOMPETED_HIT_BY_PS50011</c>); empty when it did not.</param>
    /// <param name="Match">Position, scores and alignment.</param>
    public sealed record PrositeProfileHit(string Accession, string Id, int Level, string LevelTag, PrositeProfileMatch Match);

    /// <summary>
    /// Selects the profile entries of a PROSITE data file and parses their profiles.
    /// </summary>
    /// <param name="entries">Entries from <see cref="ReadPrositeEntries"/>.</param>
    /// <param name="accessions">Only these entries; null or empty = all.</param>
    /// <param name="skipFrequentMotifs">Leave out entries with <see cref="PrositeEntry.SkipFlag"/>.</param>
    /// <exception cref="ArgumentException">A requested accession is not among <paramref name="entries"/> or is not a
    /// profile entry.</exception>
    /// <exception cref="FormatException">The profile of a selected entry is malformed.</exception>
    public static IReadOnlyList<PrositeProfileEntry> LoadPrositeProfiles(
        IEnumerable<PrositeEntry> entries, IReadOnlyCollection<string>? accessions = null, bool skipFrequentMotifs = false)
    {
        return SelectPrositeEntries(entries, PrositeEntryType.Profile, accessions, skipFrequentMotifs, nameof(accessions))
            .ConvertAll(Load);

        static PrositeProfileEntry Load(PrositeEntry entry)
        {
            try
            {
                return new PrositeProfileEntry(entry, PrositeProfile.Parse(entry.Matrix));
            }
            catch (FormatException e)
            {
                throw new FormatException($"PROSITE entry {entry.Accession}: {e.Message}", e);
            }
        }
    }

    /// <summary>
    /// Scans a protein against the profiles of a PROSITE data file, as <c>ps_scan.pl -m -d prosite.dat</c> does: each
    /// profile with <see cref="PrositeProfile.FindMatches"/> (pfscan), then the post-processing of ps_scan.
    /// </summary>
    /// <remarks>
    /// Profiles are parsed on every call; for many proteins pass the result of <see cref="LoadPrositeProfiles"/>. ps_scan
    /// applies the rules between entries in the unspecified order of a Perl hash, here they are applied in entry order.
    /// </remarks>
    /// <param name="proteinSequence">Protein sequence, any case; null/empty gives no matches.</param>
    /// <param name="entries">Entries from <see cref="ReadPrositeEntries"/>.</param>
    /// <param name="options">Entry selection, level and post-processing; null = defaults.</param>
    /// <returns>Matches by entry in file order, then by position.</returns>
    /// <exception cref="ArgumentException">See <see cref="LoadPrositeProfiles"/>.</exception>
    /// <exception cref="FormatException">See <see cref="LoadPrositeProfiles"/>.</exception>
    public static IReadOnlyList<PrositeProfileHit> FindPrositeProfileMatches(
        string proteinSequence, IEnumerable<PrositeEntry> entries, PrositeProfileDatabaseScanOptions? options = null)
    {
        options ??= new PrositeProfileDatabaseScanOptions();
        return FindPrositeProfileMatches(
            proteinSequence, LoadPrositeProfiles(entries, options.Accessions, options.SkipFrequentMotifs), options.Level, options.PostProcess);
    }

    /// <summary>Scans a protein against loaded profiles.</summary>
    /// <inheritdoc cref="FindPrositeProfileMatches(string, IEnumerable{PrositeEntry}, PrositeProfileDatabaseScanOptions)"/>
    /// <param name="proteinSequence">Protein sequence, any case; null/empty gives no matches.</param>
    /// <param name="profiles">Profiles from <see cref="LoadPrositeProfiles"/>.</param>
    /// <param name="level">See <see cref="PrositeProfileDatabaseScanOptions"/>.</param>
    /// <param name="postProcess">See <see cref="PrositeProfileDatabaseScanOptions"/>.</param>
    public static IReadOnlyList<PrositeProfileHit> FindPrositeProfileMatches(
        string proteinSequence, IReadOnlyList<PrositeProfileEntry> profiles, int level = 0, bool postProcess = true)
    {
        ArgumentNullException.ThrowIfNull(profiles);

        // A scan at level 0 also looks for weak matches, which post-processing may promote (ps_scan).
        var search = new PrositeProfileScanOptions(Level: level == 0 ? -1 : level);
        var matches = new List<ProfileEntryMatches>();
        foreach (PrositeProfileEntry profile in profiles)
        {
            var found = profile.Profile.FindMatches(proteinSequence, search);
            if (found.Count > 0)
                matches.Add(new ProfileEntryMatches(profile, found));
        }

        if (postProcess)
            PrositePostProcessing.Apply(matches);

        return matches
            .SelectMany(m => m.Hits, (m, hit) => new PrositeProfileHit(m.Accession, m.Source.Entry.Id, hit.Level, hit.Tag, hit.Match))
            .Where(hit => hit.Level >= level)
            .ToList();
    }

    /// <summary>A match with its current level.</summary>
    private sealed class LeveledMatch(PrositeProfileMatch match)
    {
        /// <summary>Level of a match that reaches no cut-off (rounding at the lowest one); as in ps_scan.</summary>
        private const int BelowAllLevels = -1;

        public PrositeProfileMatch Match { get; } = match;

        /// <summary>Normalized score as printed by pfscan, which is what ps_scan compares.</summary>
        public double Score { get; } = Math.Round(match.NormalizedScore ?? 0, 3);

        public int Level { get; private set; } = match.Level ?? BelowAllLevels;

        public string Tag { get; private set; } = "";

        public void Shift(int levels, string tag)
        {
            Level += levels;
            Tag = tag;
        }
    }

    private sealed class ProfileEntryMatches(PrositeProfileEntry source, IEnumerable<PrositeProfileMatch> matches)
    {
        public PrositeProfileEntry Source { get; } = source;

        public string Accession => Source.Entry.Accession;

        public List<LeveledMatch> Hits { get; } = matches.Select(m => new LeveledMatch(m)).ToList();

        public bool ReachesLevel(int level) => Hits.Exists(h => h.Level >= level);

        public void Promote(string tag) => Hits.FindAll(h => h.Level < 0).ForEach(h => h.Shift(1, tag));

        public void Demote(string tag) => Hits.FindAll(h => h.Level >= 0).ForEach(h => h.Shift(-1, tag));
    }

    /// <summary>
    /// Post-processing of profile matches: the repeat rules implied by the cut-off texts, then the rules of the <c>PP</c> lines
    /// (behaviour of <c>ps_scan.pl</c> 1.91).
    /// </summary>
    private static class PrositePostProcessing
    {
        public static void Apply(List<ProfileEntryMatches> matches)
        {
            foreach (ProfileEntryMatches entry in matches)
                ApplyRepeatRules(entry);

            Dictionary<string, ProfileEntryMatches> byAccession = matches.DistinctBy(m => m.Accession).ToDictionary(m => m.Accession);
            var competitions = new HashSet<(string Rule, string Accession, string Competitor)>();
            foreach (ProfileEntryMatches target in matches)
            {
                foreach ((string rule, string accession, int value) in ParseRules(target.Source.Entry.PostProcessing))
                {
                    if (accession == target.Accession || !byAccession.TryGetValue(accession, out ProfileEntryMatches? effector))
                        continue;

                    // Competing entries usually name each other; the competition takes place once.
                    if (rule != "PROMOTED_BY")
                    {
                        if (competitions.Contains((rule, target.Accession, accession)))
                            continue;
                        competitions.Add((rule, accession, target.Accession));
                    }

                    ApplyRule(rule, target, effector, value);
                }
            }
        }

        /// <summary><c>R?</c>: weak matches count beside a strong one. <c>RR</c>: also when all scores add up to the sum of the
        /// cut-offs.</summary>
        private static void ApplyRepeatRules(ProfileEntryMatches entry)
        {
            double cutOffSum = 0;
            foreach (PrositeProfileCutOff cutOff in entry.Source.Profile.CutOffs)
            {
                if (cutOff.Level >= -1)
                    cutOffSum += cutOff.NormalizedScores.Values.FirstOrDefault();
                if (cutOff.Text is not ("R?" or "RR"))
                    continue;

                if (entry.ReachesLevel(0))
                    entry.Promote("R");
                else if (cutOff.Text == "RR" && entry.Hits.Sum(h => h.Score) >= cutOffSum)
                    entry.Promote("r");
            }
        }

        private static void ApplyRule(string rule, ProfileEntryMatches target, ProfileEntryMatches effector, int value)
        {
            switch (rule)
            {
                case "PROMOTED_BY" when effector.ReachesLevel(value):
                    target.Promote($"PROMOTED_BY_{effector.Accession}");
                    break;
                case "DEMOTED_BY" when effector.ReachesLevel(value):
                    target.Demote("DEMOTED");
                    break;
                case "COMPETES_HIT_WITH":
                    CompeteByHit(target, effector, value);
                    break;
                case "COMPETES_SEQ_WITH":
                    CompeteBySequence(target, effector);
                    break;
            }
        }

        /// <summary>Of two matches that overlap by more than the allowed number of residues at each end, the one with the
        /// lower score loses a level.</summary>
        private static void CompeteByHit(ProfileEntryMatches a, ProfileEntryMatches b, int allowedOverlap)
        {
            foreach (LeveledMatch hitA in a.Hits)
            {
                int start = hitA.Match.Start + allowedOverlap;
                int end = hitA.Match.End - allowedOverlap;
                foreach (LeveledMatch hitB in b.Hits.Where(h => start <= end && start <= h.Match.End && h.Match.Start <= end))
                {
                    if (hitB.Score < hitA.Score)
                        hitB.Shift(-1, $"OUTCOMPETED_HIT_BY_{a.Accession}");
                    else if (hitA.Score < hitB.Score)
                        hitA.Shift(-1, $"OUTCOMPETED_HIT_BY_{b.Accession}");
                }
            }
        }

        /// <summary>All matches of the entry with the lower best score lose a level.</summary>
        private static void CompeteBySequence(ProfileEntryMatches a, ProfileEntryMatches b)
        {
            (ProfileEntryMatches winner, ProfileEntryMatches loser) = a.Hits.Max(h => h.Score) > b.Hits.Max(h => h.Score) ? (a, b) : (b, a);
            loser.Hits.ForEach(h => h.Shift(-1, $"OUTCOMPETED_SEQ_BY_{winner.Accession}"));
        }

        /// <summary>Reads lines like <c>/COMPETES_HIT_WITH: PS51294(4); PS51293;</c>. Unknown rules have no effect.</summary>
        private static IEnumerable<(string Rule, string Accession, int Value)> ParseRules(string lines)
        {
            foreach (string line in lines.Split('\n', StringSplitOptions.RemoveEmptyEntries))
            {
                int colon = line.IndexOf(':');
                if (colon < 0)
                    continue;

                string rule = line[..colon].TrimStart('/');
                foreach (string item in line[(colon + 1)..].Split(';', StringSplitOptions.TrimEntries | StringSplitOptions.RemoveEmptyEntries))
                {
                    int open = item.IndexOf('(');
                    string accession = open < 0 ? item : item[..open];
                    int value = open >= 0 && int.TryParse(
                        item.AsSpan(open + 1).TrimEnd(')'), NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out int number) ? number : 0;
                    yield return (rule, accession, value);
                }
            }
        }
    }
}
