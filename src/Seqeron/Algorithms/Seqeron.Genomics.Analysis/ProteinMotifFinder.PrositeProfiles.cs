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
        IReadOnlyCollection<string>? Accessions = null)
    {
        /// <summary><c>-a</c> (undocumented in ps_scan's help): apply the repeat rules of <c>RR</c> also to profiles whose
        /// cut-off text is <c>!</c>: weak matches count beside a strong one (tag <c>?R</c>) or when the scores of all
        /// matches reach the strong cut-off (<c>?r</c>). No effect without <paramref name="PostProcess"/>.</summary>
        public bool RepeatRulesForAllProfiles { get; init; }

        /// <summary><c>-f PSnnnnn</c>: scan these profiles together with every entry linked to them by <c>PP</c> lines
        /// (<see cref="FindPrositePostProcessingGroup"/>), so that their levels are those of a scan of all entries, and
        /// report the matches of these (and of <paramref name="Accessions"/>) only.</summary>
        public IReadOnlyCollection<string>? PostProcessingAccessions { get; init; }
    }

    /// <summary>A match of a PROSITE profile entry.</summary>
    /// <param name="Accession">Accession of the entry, e.g. <c>PS50002</c>.</param>
    /// <param name="Id">Identifier of the entry, e.g. <c>SH3</c>.</param>
    /// <param name="Level">Cut-off level after post-processing; the level by score alone is in <paramref name="Match"/>.</param>
    /// <param name="LevelTag">Why post-processing changed the level, in the words of ps_scan (e.g. <c>R</c>,
    /// <c>PROMOTED_BY_PS50404</c>, <c>OUTCOMPETED_HIT_BY_PS50011</c>, <c>PROMOTED_FTREP</c>); empty when it did not.</param>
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
    /// Reads one generalized profile given as the text of its entry (a <c>.prf</c> file of the pftools, or a <c>MATRIX</c>
    /// entry copied from <c>prosite.dat</c>), as the profile file of <c>pfsearch</c>.
    /// </summary>
    /// <remarks>
    /// Only the <c>MA</c> lines are needed; <c>ID</c>, <c>AC</c>, <c>DE</c> and <c>PP</c> lines are read when present
    /// (missing <c>ID</c>/<c>AC</c> give empty strings), as is the closing <c>//</c>. Comment blocks without <c>MA</c> lines
    /// before the entry are skipped.
    /// </remarks>
    /// <param name="entryText">Text of one entry, line codes in columns 1-2 and content from column 6.</param>
    /// <exception cref="ArgumentNullException"><paramref name="entryText"/> is null.</exception>
    /// <exception cref="FormatException">No profile entry, more than one, or a malformed profile.</exception>
    public static PrositeProfileEntry ReadPrositeProfile(string entryText)
    {
        ArgumentNullException.ThrowIfNull(entryText);
        PrositeEntry? entry = null;
        var builder = new PrositeEntryBuilder();
        using var reader = new StringReader(entryText);
        string? line;
        do
        {
            line = reader.ReadLine();
            if (line is not null && !line.StartsWith("//", StringComparison.Ordinal))
            {
                builder.Add(line);
                continue;
            }

            if (builder.BuildProfile() is { } built)
                entry = entry is null ? built : throw new FormatException("More than one PROSITE profile entry; give one.");
            builder = new PrositeEntryBuilder();
        }
        while (line is not null);

        if (entry is null)
            throw new FormatException("No PROSITE profile entry: no MA line (content from column 6).");

        try
        {
            return new PrositeProfileEntry(entry, PrositeProfile.Parse(entry.Matrix));
        }
        catch (FormatException e) when (entry.Accession.Length > 0)
        {
            throw new FormatException($"PROSITE entry {entry.Accession}: {e.Message}", e);
        }
    }

    /// <summary>
    /// Scans a protein against the profiles of a PROSITE data file, as <c>ps_scan.pl -m -d prosite.dat</c> does: each
    /// profile with <see cref="PrositeProfile.FindMatches"/> (pfscan), then the post-processing of ps_scan.
    /// </summary>
    /// <remarks>
    /// Profiles are parsed on every call; for many proteins pass the result of <see cref="LoadPrositeProfiles"/>. As in
    /// ps_scan the rules are applied first within each entry (repeats, <c>PP</c> lines naming the entry itself, such as
    /// <c>FTREP</c>), then between entries, both times from the last entry to the first.
    /// </remarks>
    /// <param name="proteinSequence">Protein sequence, any case; null/empty gives no matches.</param>
    /// <param name="entries">Entries from <see cref="ReadPrositeEntries"/>.</param>
    /// <param name="options">Entry selection, level and post-processing; null = defaults.</param>
    /// <returns>Matches by entry in file order, then by position.</returns>
    /// <exception cref="ArgumentException">See <see cref="LoadPrositeProfiles"/>.</exception>
    /// <exception cref="FormatException">See <see cref="LoadPrositeProfiles"/>; also an <c>FTREP</c> rule without a
    /// positive maximal score.</exception>
    public static IReadOnlyList<PrositeProfileHit> FindPrositeProfileMatches(
        string proteinSequence, IEnumerable<PrositeEntry> entries, PrositeProfileDatabaseScanOptions? options = null)
    {
        options ??= new PrositeProfileDatabaseScanOptions();
        IReadOnlyCollection<string>? accessions = options.Accessions;
        if (options.PostProcessingAccessions is { Count: > 0 } followed)
        {
            ArgumentNullException.ThrowIfNull(entries);
            var all = entries.ToList();
            (entries, accessions) = NarrowToRelated(
                all, PrositeEntryType.Profile, accessions, FindPrositePostProcessingGroup(all, followed), nameof(options));
            if (accessions.Count == 0)
                return [];
        }

        return FindPrositeProfileMatches(
            proteinSequence, LoadPrositeProfiles(entries, accessions, options.SkipFrequentMotifs), options);
    }

    /// <summary>
    /// Scans a protein against loaded profiles with <paramref name="options"/>. All given profiles are scanned (the entry
    /// selection of the options was made when they were loaded); with
    /// <see cref="PrositeProfileDatabaseScanOptions.PostProcessingAccessions"/> only the matches of those and of
    /// <see cref="PrositeProfileDatabaseScanOptions.Accessions"/> are reported.
    /// </summary>
    /// <param name="proteinSequence">Protein sequence, any case; null/empty gives no matches.</param>
    /// <param name="profiles">Profiles from <see cref="LoadPrositeProfiles"/>.</param>
    /// <param name="options">Level, post-processing and reported entries.</param>
    public static IReadOnlyList<PrositeProfileHit> FindPrositeProfileMatches(
        string proteinSequence, IReadOnlyList<PrositeProfileEntry> profiles, PrositeProfileDatabaseScanOptions options)
    {
        ArgumentNullException.ThrowIfNull(profiles);
        ArgumentNullException.ThrowIfNull(options);
        IReadOnlyList<PrositeProfileHit> hits =
            ScanPrositeProfiles(proteinSequence, profiles, options.Level, options.PostProcess, options.RepeatRulesForAllProfiles);
        if (options.PostProcessingAccessions is not { Count: > 0 } followed)
            return hits;

        var reported = new HashSet<string>(followed, StringComparer.Ordinal);
        reported.UnionWith(options.Accessions ?? []);
        return hits.Where(h => reported.Contains(h.Accession)).ToList();
    }

    /// <summary>Scans a protein against loaded profiles.</summary>
    /// <param name="proteinSequence">Protein sequence, any case; null/empty gives no matches.</param>
    /// <param name="profiles">Profiles from <see cref="LoadPrositeProfiles"/>.</param>
    /// <param name="level">See <see cref="PrositeProfileDatabaseScanOptions"/>.</param>
    /// <param name="postProcess">See <see cref="PrositeProfileDatabaseScanOptions"/>.</param>
    public static IReadOnlyList<PrositeProfileHit> FindPrositeProfileMatches(
        string proteinSequence, IReadOnlyList<PrositeProfileEntry> profiles, int level = 0, bool postProcess = true)
    {
        ArgumentNullException.ThrowIfNull(profiles);
        return ScanPrositeProfiles(proteinSequence, profiles, level, postProcess, repeatRulesForAll: false);
    }

    private static List<PrositeProfileHit> ScanPrositeProfiles(
        string proteinSequence, IReadOnlyList<PrositeProfileEntry> profiles, int level, bool postProcess, bool repeatRulesForAll)
    {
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
            PrositePostProcessing.Apply(matches, repeatRulesForAll);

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

        public void Set(int level, string tag)
        {
            Level = level;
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
    /// (behaviour of <c>ps_scan.pl</c> 1.93).
    /// </summary>
    private static class PrositePostProcessing
    {
        public static void Apply(List<ProfileEntryMatches> matches, bool repeatRulesForAll)
        {
            Dictionary<string, ProfileEntryMatches> byAccession = matches.DistinctBy(m => m.Accession).ToDictionary(m => m.Accession);

            // ps_scan ranks the entries by their position in the file and starts with the last one.
            List<ProfileEntryMatches> targets = Enumerable.Reverse(matches).ToList();

            // Within an entry first.
            foreach (ProfileEntryMatches target in targets)
            {
                ApplyRepeatRules(target, repeatRulesForAll);
                foreach ((string rule, string accession, string value) in ParseRules(target.Source.Entry.PostProcessing))
                {
                    if (accession == target.Accession)
                        ApplyRule(rule, target, target, value);
                }
            }

            var competitions = new HashSet<(string Rule, string Accession, string Competitor)>();
            foreach (ProfileEntryMatches target in targets)
            {
                foreach ((string rule, string accession, string value) in ParseRules(target.Source.Entry.PostProcessing))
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
        /// cut-offs. With <paramref name="all"/> (<c>-a</c>) profiles with cut-off text <c>!</c> follow <c>RR</c> too.</summary>
        private static void ApplyRepeatRules(ProfileEntryMatches entry, bool all)
        {
            double cutOffSum = 0;
            double? generalThreshold = null;
            foreach (PrositeProfileCutOff cutOff in entry.Source.Profile.CutOffs)
            {
                if (cutOff.Level >= -1)
                    cutOffSum += cutOff.NormalizedScores.Values.FirstOrDefault();

                if (cutOff.Text == "R?" && entry.ReachesLevel(0))
                    entry.Promote("R");
                else if (cutOff.Text == "RR")
                    PromoteRepeats(entry, cutOffSum, "R", "r");
                else if (all && cutOff.Text == "!")
                    generalThreshold = cutOffSum; // ps_scan applies this rule once, with the sum at the last such cut-off
            }

            if (generalThreshold is { } threshold)
                PromoteRepeats(entry, threshold, "?R", "?r");
        }

        private static void PromoteRepeats(ProfileEntryMatches entry, double threshold, string beside, string bySum)
        {
            // ps_scan does nothing for a threshold of zero.
            if (threshold == 0)
                return;

            if (entry.ReachesLevel(0))
                entry.Promote(beside);
            else if (entry.Hits.Sum(h => h.Score) >= threshold)
                entry.Promote(bySum);
        }

        private static void ApplyRule(string rule, ProfileEntryMatches target, ProfileEntryMatches effector, string value)
        {
            _ = int.TryParse(value, NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out int number);
            switch (rule)
            {
                case "PROMOTED_BY" when effector.ReachesLevel(number):
                    target.Promote($"PROMOTED_BY_{effector.Accession}");
                    break;
                case "DEMOTED_BY" when effector.ReachesLevel(number):
                    target.Demote("DEMOTED");
                    break;
                case "COMPETES_HIT_WITH":
                    CompeteByHit(target, effector, Math.Max(number, 0));
                    break;
                case "COMPETES_SEQ_WITH":
                    CompeteBySequence(target, effector);
                    break;
                case "FTREP":
                    FourierRepeats.Apply(target, value);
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
            // ps_scan takes the best score as at least 0.
            (ProfileEntryMatches winner, ProfileEntryMatches loser) = Best(a) > Best(b) ? (a, b) : (b, a);
            loser.Hits.ForEach(h => h.Shift(-1, $"OUTCOMPETED_SEQ_BY_{winner.Accession}"));
        }

        private static double Best(ProfileEntryMatches entry) => Math.Max(0, entry.Hits.Max(h => h.Score));

        /// <summary>Reads lines like <c>/COMPETES_HIT_WITH: PS51294(4); PS51293;</c>. Unknown rules have no effect.</summary>
        public static IEnumerable<(string Rule, string Accession, string Value)> ParseRules(string lines)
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
                    yield return open < 0 ? (rule, item, "") : (rule, item[..open], item[(open + 1)..].TrimEnd(')'));
                }
            }
        }
    }
}
