using Seqeron.Genomics.Tests.Helpers;
using static Seqeron.Genomics.Analysis.ProteinMotifFinder;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// PROTMOTIF-PROSITE-001 — fuzzing of the <c>prosite.dat</c> reader, the pattern database scan and the generalized-profile
/// parser and scan. Malformed text must give the documented <see cref="FormatException"/> / <see cref="ArgumentException"/>,
/// never another exception, and every reported match must lie inside the sequence.
/// </summary>
[TestFixture]
[Category("Fuzzing")]
[Category("Analysis")]
public class ProteinPrositeDatabaseFuzzTests
{
    private const string AminoAcids = "ACDEFGHIKLMNPQRSTVWYBXZ";

    private static string Database => OracleData.ReadAllText("prosite_excerpt.dat").ReplaceLineEndings("\n");

    private static string Profiles => OracleData.ReadAllText("prosite_profile_synthetic.dat").ReplaceLineEndings("\n");

    private static string Random(Random random, int length) =>
        new(Enumerable.Range(0, length).Select(_ => AminoAcids[random.Next(AminoAcids.Length)]).ToArray());

    private static string Mutate(Random random, string text)
    {
        const string noise = "0123456789=;:'/-,. ABCDEFGHIMNPSTXx*<>()[]{}\n\t";
        var chars = new System.Text.StringBuilder(text);
        for (int edit = random.Next(1, 6); edit > 0 && chars.Length > 0; edit--)
        {
            int at = random.Next(chars.Length);
            switch (random.Next(4))
            {
                case 0: chars[at] = noise[random.Next(noise.Length)]; break;
                case 1: chars.Remove(at, Math.Min(random.Next(1, 30), chars.Length - at)); break;
                case 2: chars.Insert(at, noise[random.Next(noise.Length)]); break;
                default: chars.Insert(at, random.Next(2) == 0 ? "2147483647" : "-2147483648"); break;
            }
        }

        return chars.ToString();
    }

    private static void AssertDocumented(Action act, string input)
    {
        try
        {
            act();
        }
        catch (Exception e) when (e is FormatException or ArgumentException)
        {
            // documented
        }
        catch (Exception e)
        {
            Assert.Fail($"{e.GetType().Name}: {e.Message}\n{input}");
        }
    }

    [Test]
    public void ReadAndScan_MutatedDatabase_OnlyDocumentedExceptions()
    {
        var random = new Random(1421);
        string database = Database;
        string sequence = "MNGTACDEFRGDKLCPICGKSFSQSSSLERHIRTH";
        for (int n = 0; n < 600; n++)
        {
            string text = Mutate(random, database);
            AssertDocumented(() => _ = FindPrositeEntryMatches(sequence, ReadPrositeEntries(new StringReader(text)).ToList()).ToList(), text);
        }
    }

    [Test]
    public void ReadPrositeEntries_EveryTruncatedLine_EntriesOrFormatException()
    {
        string[] lines = Database.Split('\n');
        for (int count = 0; count <= lines.Length; count++)
        {
            string text = string.Join('\n', lines.Take(count));
            AssertDocumented(() => _ = ReadPrositeEntries(new StringReader(text)).ToList(), text);
        }
    }

    [Test]
    public void ReadPrositeEntries_ExceptionsAreRaisedWhereDocumented()
    {
        Assert.Throws<ArgumentNullException>(() => ReadPrositeEntries(null!)); // at call time
        var entries = ReadPrositeEntries(new StringReader("ID   X; PATTERN.\n")); // lazy: nothing is read yet
        Assert.Throws<FormatException>(() => _ = entries.ToList());

        var bad = new PrositeEntry("PS99999", "BAD", PrositeEntryType.Pattern, "", "[ST", "", false, "");
        Assert.Throws<FormatException>(() => FindPrositeEntryMatches("MKVLAA", [bad]), "a malformed pattern throws at call time");
    }

    [Test]
    public void FindPrositeEntryMatches_RandomSequences_EqualsPerPatternScans()
    {
        var entries = ReadPrositeEntries(new StringReader(Database)).ToList();
        var patterns = SelectPrositePatterns(entries);
        var random = new Random(1422);
        Assert.That(patterns, Is.Not.Empty);
        for (int n = 0; n < 150; n++)
        {
            string sequence = Random(random, random.Next(0, 120));
            var all = FindPrositeEntryMatches(sequence, entries).Select(m => (m.Pattern, m.Start, m.End)).ToList();
            var single = patterns
                .SelectMany(p => FindMotifByProsite(sequence, p.Pattern, new PrositeScanOptions(), p.Id).Select(m => (Pattern: p.Accession, m.Start, m.End)))
                .ToList();
            var specific = FindPrositeEntryMatches(sequence, entries, new PrositeDatabaseScanOptions(SkipFrequentMotifs: true))
                .Select(m => (m.Pattern, m.Start, m.End)).ToList();

            Assert.That(specific, Is.SubsetOf(all));
            Assert.That(all.All(m => m.Start >= 0 && m.Start <= m.End && m.End < sequence.Length), Is.True);
            if (!sequence.Contains('X')) // ps_scan without -x treats sequence X differently from the single-pattern -x 0 default
                Assert.That(FindPrositeEntryMatches(sequence, entries, new PrositeDatabaseScanOptions(MaxUnknownResidues: 0))
                    .Select(m => (m.Pattern, m.Start, m.End)), Is.EqualTo(all));
            Assert.That(single.Select(m => m.Pattern).Distinct(), Is.SubsetOf(patterns.Select(p => p.Accession)));
        }

        Assert.Throws<ArgumentException>(() => SelectPrositePatterns(entries, new PrositeDatabaseScanOptions(Accessions: ["PS00000"])));
    }

    [Test]
    public void ProfileParser_MutatedMatrix_OnlyDocumentedExceptions()
    {
        var random = new Random(1423);
        string entry = Profiles[Profiles.IndexOf("ID   ", StringComparison.Ordinal)..];
        entry = entry[..(entry.IndexOf("\n//", StringComparison.Ordinal) + 4)];
        string sequence = "VTDVEEEGVKTAMCVTDVEEEGVKTAMC";
        for (int n = 0; n < 3000; n++)
        {
            string text = Mutate(random, entry);
            AssertDocumented(() =>
            {
                var profile = ReadPrositeProfile(text).Profile;
                foreach (var match in profile.FindMatches(sequence, new(Level: -1)))
                    Assert.That(match.Start >= 0 && match.End < sequence.Length && match.Start <= match.End, Is.True, text);
                profile.FindBestMatch(sequence);
            }, text);
        }
    }

    [Test]
    public void ProfileScan_RandomSequences_MatchesAreConsistentWithTheirAlignment()
    {
        var profiles = LoadPrositeProfiles(ReadPrositeEntries(new StringReader(Profiles)));
        var random = new Random(1424);
        var sequences = OracleData.ReadAllText("prosite_profile_sequences.fa").ReplaceLineEndings("\n")
            .Split('>', StringSplitOptions.RemoveEmptyEntries).Select(r => string.Concat(r.Split('\n').Skip(1)))
            .Take(15).Concat(Enumerable.Range(0, 15).Select(_ => Random(random, random.Next(0, 90)))).ToList();
        int total = 0;
        foreach (var loaded in profiles)
        {
            var profile = loaded.Profile;
            foreach (string sequence in sequences)
            {
                var weak = profile.FindMatches(sequence, new(Level: -1));
                var best = profile.FindBestMatch(sequence);
                Assert.That(profile.FindMatches(sequence.ToLowerInvariant(), new(Level: -1)), Is.EqualTo(weak));
                total += weak.Count;
                foreach (var m in weak)
                {
                    Assert.That(m.Start, Is.InRange(0, sequence.Length - 1));
                    Assert.That(m.End, Is.InRange(m.Start, sequence.Length - 1));
                    Assert.That(m.Level, Is.Not.Null);
                    if (!profile.IsCircular)
                    {
                        Assert.That(m.Alignment.Count(c => c != '-'), Is.EqualTo(m.End - m.Start + 1), m.Alignment);
                        Assert.That(m.Alignment.Count(c => !char.IsLower(c)), Is.EqualTo(profile.Length), m.Alignment);
                        Assert.That(best!.RawScore, Is.GreaterThanOrEqualTo(m.RawScore), "the best match has the optimal score");
                    }
                }
            }
        }

        Assert.That(total, Is.GreaterThan(0));
    }

    [Test]
    public void ProfileDatabaseScan_HitsAreInsideTheSequence_AndLevelsRespected()
    {
        var profiles = LoadPrositeProfiles(ReadPrositeEntries(new StringReader(Profiles)));
        var sequences = OracleData.ReadAllText("prosite_profile_sequences.fa").ReplaceLineEndings("\n")
            .Split('>', StringSplitOptions.RemoveEmptyEntries).Select(r => string.Concat(r.Split('\n').Skip(1))).Take(20);
        foreach (string sequence in sequences)
        {
            var strong = FindPrositeProfileMatches(sequence, profiles, level: 0, postProcess: false);
            var weak = FindPrositeProfileMatches(sequence, profiles, level: -1, postProcess: false);
            Assert.That(strong.All(h => h.Level >= 0), Is.True);
            Assert.That(weak.All(h => h.Level >= -1 && h.Match.End < sequence.Length), Is.True);
            Assert.That(FindPrositeProfileMatches(sequence, profiles).All(h => h.Level >= 0), Is.True);
        }

        Assert.That(FindPrositeProfileMatches("", profiles), Is.Empty);
    }

    [TestCase(1)]
    [TestCase(1000)]
    [TestCase(int.MaxValue)]
    public void ExpectedRandomMatches_HugeResidueCountAndRepeats_IsFiniteNonNegativeOrDocumentedLimit(int residues)
    {
        foreach (string pattern in new[] { "A", "x(2147483647)", "A-x(0,2147483647)-C", "<x*>", "{C}*-A", "C-x(2,4)-C" })
        {
            // Every gap combination is counted (documented upper bound), so the value may exceed the residue count.
            bool overLimit = residues > MaxExpectedMatchRepeat && pattern == "A-x(0,2147483647)-C";
            // The documented cost is linear in the longest possible match: an open repeat over two billion residues is skipped.
            if (overLimit || (residues == int.MaxValue && (pattern.Contains('*') || pattern == "x(2147483647)")))
                continue;
            double expected = ExpectedRandomMatches(pattern, residues);
            Assert.That(double.IsFinite(expected) && expected >= 0, Is.True, $"{pattern}: {expected}");
        }

        if (residues > MaxExpectedMatchRepeat)
            Assert.Throws<ArgumentOutOfRangeException>(() => ExpectedRandomMatches("A-x(0,2147483647)-C", residues));
        Assert.That(ExpectedRandomMatches("C-x(2)-C", 0), Is.Zero);
        Assert.Throws<ArgumentOutOfRangeException>(() => ExpectedRandomMatches("A", -1));
    }
}
