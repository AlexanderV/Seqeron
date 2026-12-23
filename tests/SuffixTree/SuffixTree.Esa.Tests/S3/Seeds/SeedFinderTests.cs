using SuffixTree.Esa.Tests.S3.Ms;
using SuffixTree.Esa.Tests.S3.Strands;

namespace SuffixTree.Esa.Tests.S3.Seeds;

/// <summary>The comparisons of the rows R2 and R3 of work package S3.5 (shared by the default stage and the Exhaustive fixture).</summary>
internal static class SeedChecks
{
    /// <summary>One case on the forward strand with the default options but the minimum length: the three definitions of the oracle of S3.1 agree with each other and with the product on the intervals, the counts and the positions.</summary>
    internal static void Definitions(Tally tally, QueryCase c, EsaSuffixTree tree, bool withVariants, string where)
    {
        var options = new SeedOptions(c.MinLength);
        List<Seed> seeds = SeedRun.Find(tree, c.Query, options);
        List<QueryInterval> found = [.. seeds.Select(s => new QueryInterval((int)s.QueryStart, (int)s.Length))];
        MsResult ms = MatchingStatisticsByDefinition.Compute(c.Text, c.Query, false);
        IReadOnlyList<QueryInterval> rule = SmemByDefinition.ByRuleOnMs(ms.Lengths, c.MinLength);
        IReadOnlyList<QueryInterval> mem = SmemByDefinition.ByMemContainment(c.Text, c.Query, c.MinLength);
        IReadOnlyList<QueryInterval> li = c.Query.Length <= 200 ? SmemByDefinition.ByLiDefinition(c.Text, c.Query, c.MinLength) : rule;
        tally.Count(1, 1, found.Count + li.Count + rule.Count + mem.Count);
        if (!found.SequenceEqual(li)) tally.Differ($"{where} {c}: the seeds [{SeedRun.Show(seeds)}] against Li's definition [{string.Join(' ', li)}]");
        if (!found.SequenceEqual(rule)) tally.Differ($"{where} {c}: the seeds [{SeedRun.Show(seeds)}] against the rule on ms [{string.Join(' ', rule)}]");
        if (!found.SequenceEqual(mem)) tally.Differ($"{where} {c}: the seeds [{SeedRun.Show(seeds)}] against the MEM containment [{string.Join(' ', mem)}]");
        foreach (Seed seed in seeds)
        {
            string word = c.Query.Substring((int)seed.QueryStart, (int)seed.Length);
            var positions = new long[seed.Count + 1];
            int written = MatchingStatistics.Locate(tree, seed.Lo, seed.Hi, 0, positions);
            long[] expected = [.. Occurrences(c.Text, word).Select(p => (long)p)];
            Array.Sort(positions, 0, written);
            if (seed.IsReseed || seed.Strand != Strand.Forward || !seed.HasPositions || seed.Count != expected.Length || written != expected.Length || !positions.AsSpan(0, written).SequenceEqual(expected))
                tally.Differ($"{where} {c}: the seed {seed} holds {written} positions, the text holds {expected.Length} of '{S3Cases.Short(word)}'");
        }

        if (!withVariants) return;
        if (MsNavigators.UsesNarrow(tree.Index) && !SeedRun.Find(tree, c.Query, options, MsVariant.Narrow).SequenceEqual(seeds)) tally.Differ($"{where} {c}: the 32-bit instantiation differs from the public call");
        if (!SeedRun.Find(tree, c.Query, options, MsVariant.Long).SequenceEqual(seeds)) tally.Differ($"{where} {c}: the long instantiation differs from the public call");
    }

    private static IEnumerable<int> Occurrences(string text, string word)
    {
        for (int p = text.IndexOf(word, StringComparison.Ordinal); p >= 0; p = text.IndexOf(word, p + 1, StringComparison.Ordinal)) yield return p;
    }

    /// <summary>One case against the brute force of the seeds (<see cref="SeedByDefinition"/>) with <paramref name="options"/>.</summary>
    internal static int Brute(Tally tally, string text, string query, SeedOptions options, EsaSuffixTree tree, MsVariant variant, string name)
    {
        List<OracleSeed> expected = SeedByDefinition.Find(text, query, (int)options.MinLength, (int)Math.Min(int.MaxValue, options.MinOccurrences), options.ReseedFactor);
        List<Seed> actual = SeedRun.Find(tree, query, options, variant);
        tally.Count(1, 1, expected.Count);
        string? diff = SeedRun.Diff(expected, actual, tree, options);
        if (diff is not null) tally.Differ($"{name} text='{S3Cases.Short(text)}' query='{S3Cases.Short(query)}' {options} ({variant}): {diff}");
        return expected.Count(e => e.IsReseed);
    }

    /// <summary>The strand case on every mode: the forward seeds against the brute force over the query, the reverse seeds against the brute force over <c>rc(query)</c>, <c>Both</c> the forward ones then the reverse ones; a refusal by name.</summary>
    internal static void Strand(Tally tally, StrandCase c, EsaSuffixTree tree, SeedOptions options, ref long reseeds)
    {
        StrandAlphabet alphabet = StrandSupport.AlphabetOf(c.Alphabet);
        string query = c.Query;
        int bad = StrandSupport.FirstRefused(c.Alphabet, query);
        if (bad >= 0)
        {
            foreach (StrandMode mode in new[] { StrandMode.Reverse, StrandMode.Both })
            {
                var sink = new SeedListSink([]);
                var error = Assert.Throws<ArgumentException>(() => SeedFinder.Find(tree, query, options, mode, alphabet, ref sink));
                if (!StrandSupport.NamesTheLetter(error!.Message, query, bad) || sink.List.Count != 0) tally.Differ($"{c} {mode}: refused without the letter's name, or after {sink.List.Count} seeds: {error.Message}");
                tally.Count(1, 1, 1);
            }

            // the forward strand needs no complement: the letter is searched as it is
            List<OracleSeed> asItIs = SeedByDefinition.Find(c.Text, query, (int)options.MinLength, (int)options.MinOccurrences, options.ReseedFactor);
            string? refused = SeedRun.Diff(asItIs, SeedRun.Strands(tree, query, options, StrandMode.Forward, alphabet), tree, options);
            if (refused is not null) tally.Differ($"{c} forward: {refused}");
            return;
        }

        string rc = StrandsByDefinition.ReverseComplement(query, c.Alphabet);
        List<OracleSeed> forward = SeedByDefinition.Find(c.Text, query, (int)options.MinLength, (int)options.MinOccurrences, options.ReseedFactor);
        List<OracleSeed> reverse = SeedByDefinition.Find(c.Text, rc, (int)options.MinLength, (int)options.MinOccurrences, options.ReseedFactor);
        reseeds += forward.Count(e => e.IsReseed) + reverse.Count(e => e.IsReseed);
        List<Seed> f = SeedRun.Strands(tree, query, options, StrandMode.Forward, alphabet);
        List<Seed> r = SeedRun.Strands(tree, query, options, StrandMode.Reverse, alphabet);
        List<Seed> both = SeedRun.Strands(tree, query, options, StrandMode.Both, alphabet);
        tally.Count(1, 1, forward.Count + reverse.Count);
        string? diff = SeedRun.Diff(forward, f, tree, options) ?? SeedRun.Diff(reverse, r, tree, options, SuffixTree.Esa.Strand.Reverse);
        if (diff is not null) tally.Differ($"{c} {options}: {diff}");
        if (!both.SequenceEqual(f.Concat(r))) tally.Differ($"{c}: Both is not the forward seeds then the reverse ones: [{SeedRun.Show(both)}]");
        foreach (Seed s in both)
        {
            long expectedForward = s.Strand == SuffixTree.Esa.Strand.Forward ? s.QueryStart : query.Length - (s.QueryStart + s.Length);
            if (s.ForwardQueryStart(query.Length) != expectedForward) tally.Differ($"{c}: {s} has the forward start {s.ForwardQueryStart(query.Length)}, expected {expectedForward}");
        }
    }
}

/// <summary>
/// S3.5, the rows R2, R3, R6 and R17: the seeds of the product against the three definitions of SMEM of S3.1, the options against a brute force from the definitions (<see cref="SeedByDefinition"/>, which also states the source of the
/// re-seeding rule), the adversarial texts, the strands, and the production MEM and anchors by their pinned hashes.
/// </summary>
[TestFixture]
public class SeedFinderTests
{
    /// <summary>R2 and R3 ask for at least 6,000 cases per definition in the default stage.</summary>
    private const int Cases = S3Cases.DefaultCases;

    [Test]
    public void Seeds_EqualLiDefinition_RuleOnMs_AndMemContainment()
    {
        var memory = new Tally();
        var container = new Tally();
        int index = 0;
        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Default, Cases))
        {
            using (EsaSuffixTree tree = MsRun.Memory(c.Text)) SeedChecks.Definitions(memory, c, tree, true, "memory");
            if (index++ % SeedRun.ContainerStride != 0) continue;
            using EsaSuffixTree? mapped = MsRun.Container(c.Text);
            if (mapped is not null) SeedChecks.Definitions(container, c, mapped, true, "container");
        }

        var enumerated = new Tally();
        foreach (QueryCase c in S3Cases.Enumerated(2, 5, 5))
        {
            using EsaSuffixTree tree = MsRun.Memory(c.Text);
            SeedChecks.Definitions(enumerated, c, tree, false, "enumerated");
        }

        var larger = new Tally();
        foreach (QueryCase c in S3Cases.LargerCases(S3Seeds.Default, 24))
        {
            using EsaSuffixTree tree = MsRun.Memory(c.Text);
            SeedChecks.Definitions(larger, c, tree, true, "larger");
        }

        var strands = new Tally();
        long reseeds = 0;
        foreach (bool rna in new[] { false, true })
        {
            foreach (StrandCase c in StrandSupport.Cases(rna, S3Seeds.Default, Cases / 2))
            {
                using EsaSuffixTree tree = MsRun.Memory(c.Text);
                SeedChecks.Strand(strands, c, tree, new SeedOptions(c.MinLength), ref reseeds);
            }
        }

        SeedRun.Report("smem-definitions", "default", "memory", memory);
        SeedRun.Report("smem-definitions", "default", "container", container);
        SeedRun.Report("smem-enumerated", "default", "memory", enumerated);
        SeedRun.Report("smem-larger", "default", "memory", larger);
        SeedRun.Report("smem-strands", "default", "memory", strands);
        Assert.That(memory.Differences + container.Differences + enumerated.Differences + larger.Differences + strands.Differences, Is.Zero, memory.First ?? container.First ?? enumerated.First ?? larger.First ?? strands.First);
        Assert.That(memory.Cases, Is.GreaterThanOrEqualTo(6000));
        Assert.That(container.Cases, Is.GreaterThan(300), "the stated subset over containers");
        Assert.That(strands.Cases, Is.GreaterThanOrEqualTo(6000));
    }

    [Test]
    public void MinOccurrences_EqualsTheBruteForce()
    {
        long[] values = [2, 3, 4, 6, 11];
        var tally = new Tally();
        var container = new Tally();
        int index = 0;
        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Default, Cases))
        {
            var options = new SeedOptions(1 + (c.MinLength / 3)) { MinOccurrences = values[index % values.Length] };
            using (EsaSuffixTree tree = MsRun.Memory(c.Text)) SeedChecks.Brute(tally, c.Text, c.Query, options, tree, index % 2 == 0 ? MsVariant.Public : MsVariant.Long, c.ToString());
            if (index % SeedRun.ContainerStride == 0)
            {
                using EsaSuffixTree? mapped = MsRun.Container(c.Text);
                if (mapped is not null) SeedChecks.Brute(container, c.Text, c.Query, options, mapped, MsVariant.Public, c.ToString());
            }

            index++;
        }

        SeedRun.Report("min-occurrences", "default", "memory", tally);
        SeedRun.Report("min-occurrences", "default", "container", container);
        Assert.That(tally.Differences + container.Differences, Is.Zero, tally.First ?? container.First);
        Assert.That(tally.Cases, Is.GreaterThanOrEqualTo(6000));
        Assert.That(tally.Positions, Is.GreaterThan(5000), "the comparison is not of empty lists");
    }

    [Test]
    public void MaxOccurrences_ReportsTheCountWithoutPositions()
    {
        long[] values = [0, 1, 2, 3, 5];
        var tally = new Tally();
        long withheld = 0, listed = 0;
        int index = 0;
        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Default, Cases))
        {
            var options = new SeedOptions(1 + (c.MinLength / 4)) { MaxOccurrences = values[index % values.Length] };
            using EsaSuffixTree tree = MsRun.Memory(c.Text);
            SeedChecks.Brute(tally, c.Text, c.Query, options, tree, MsVariant.Public, c.ToString());
            foreach (Seed s in SeedRun.Find(tree, c.Query, options))
            {
                if (s.HasPositions) listed++; else withheld++;
            }

            index++;
        }

        SeedRun.Report("max-occurrences", "default", "memory", tally);
        TestContext.Out.WriteLine($"S35-REPORT definition=max-occurrences-split stage=default withheld={withheld} listed={listed}");
        Assert.That(tally.Differences, Is.Zero, tally.First);
        Assert.That(tally.Cases, Is.GreaterThanOrEqualTo(6000));
        Assert.That(withheld, Is.GreaterThan(1000), "seeds above the bound occur");
        Assert.That(listed, Is.GreaterThan(1000), "seeds at or below the bound occur");
    }

    [Test]
    public void ReseedRule_EqualsTheBruteForce()
    {
        double[] factors = [1.5, 1.5, 0.5, 1.0, 2.0, 3.0];
        var tally = new Tally();
        var container = new Tally();
        long reseeds = 0;
        int index = 0;
        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Default, Cases, maxText: 100, maxQuery: 80))
        {
            var options = new SeedOptions(c.MinLength) { ReseedFactor = factors[index % factors.Length], MinOccurrences = index % 11 == 0 ? 2 : 1, MaxOccurrences = index % 7 == 0 ? 2 : long.MaxValue };
            using (EsaSuffixTree tree = MsRun.Memory(c.Text)) reseeds += SeedChecks.Brute(tally, c.Text, c.Query, options, tree, index % 2 == 0 ? MsVariant.Public : MsVariant.Long, c.ToString());
            if (index % SeedRun.ContainerStride == 0)
            {
                using EsaSuffixTree? mapped = MsRun.Container(c.Text);
                if (mapped is not null) SeedChecks.Brute(container, c.Text, c.Query, options, mapped, MsVariant.Public, c.ToString());
            }

            index++;
        }

        var strands = new Tally();
        long strandReseeds = 0;
        foreach (bool rna in new[] { false, true })
        {
            int k = 0;
            foreach (StrandCase c in StrandSupport.Cases(rna, S3Seeds.Default, Cases / 2))
            {
                using EsaSuffixTree tree = MsRun.Memory(c.Text);
                SeedChecks.Strand(strands, c, tree, new SeedOptions(1 + (c.MinLength / 2)) { ReseedFactor = factors[k++ % factors.Length] }, ref strandReseeds);
            }
        }

        SeedRun.Report("reseed", "default", "memory", tally);
        SeedRun.Report("reseed", "default", "container", container);
        SeedRun.Report("reseed-strands", "default", "memory", strands);
        TestContext.Out.WriteLine($"S35-REPORT definition=reseed-count stage=default reseeds={reseeds} strandReseeds={strandReseeds}");
        Assert.That(tally.Differences + container.Differences + strands.Differences, Is.Zero, tally.First ?? container.First ?? strands.First);
        Assert.That(tally.Cases, Is.GreaterThanOrEqualTo(6000));
        Assert.That(strands.Cases, Is.GreaterThanOrEqualTo(6000));
        Assert.That(reseeds, Is.GreaterThan(2000), "re-seeds occur");
        Assert.That(strandReseeds, Is.GreaterThan(1000), "re-seeds occur on the strands");
    }

    [Test]
    public void Adversarial_NineFamilies()
    {
        var tallies = new SortedDictionary<string, Tally>(StringComparer.Ordinal);
        long reseeds = 0;
        foreach (TextFamily family in Enum.GetValues<TextFamily>())
        {
            Tally tally = tallies[family.ToString()] = new Tally();
            var rng = S3Random.For(S3Seeds.Default, 35, (ulong)family, 1);
            foreach (int length in new[] { 1, 2, 7, 16, 33, 64, 101, 150 })
            {
                string text = TextGenerator.Make(family, rng, length);
                using EsaSuffixTree tree = MsRun.Memory(text);
                var queries = new List<string> { text, text + text, new string([.. text.Reverse()]), text + "z" + text, string.Concat(Enumerable.Repeat(text[..Math.Min(3, text.Length)], 20)) };
                foreach (QueryKind kind in Enum.GetValues<QueryKind>()) queries.Add(QueryGenerator.Make(kind, text, rng, 120));
                foreach (string q in queries.Select(q => q.Length > 160 ? q[..160] : q))
                {
                    foreach (SeedOptions options in new[]
                    {
                        new SeedOptions(1), new SeedOptions(3), new SeedOptions(1) { MinOccurrences = 2 }, new SeedOptions(2) { MaxOccurrences = 3 },
                        new SeedOptions(1) { ReseedFactor = 1.5 }, new SeedOptions(4) { ReseedFactor = 1.5 }, new SeedOptions(2) { ReseedFactor = 2.0, MinOccurrences = 3 },
                    })
                    {
                        reseeds += SeedChecks.Brute(tally, text, q, options, tree, MsVariant.Public, $"{family} n={length}");
                    }
                }
            }
        }

        foreach ((string family, Tally tally) in tallies) SeedRun.Report("adversarial-" + family, "default", "memory", tally);
        TestContext.Out.WriteLine($"S35-REPORT definition=adversarial-reseeds stage=default reseeds={reseeds}");
        Tally? bad = tallies.Values.FirstOrDefault(t => t.Differences > 0);
        Assert.That(bad?.First, Is.Null);
        Assert.That(tallies.Values.Sum(t => t.Cases), Is.GreaterThanOrEqualTo(4000));
        Assert.That(reseeds, Is.GreaterThan(1000));
    }

    [Test]
    public void Strands_ReverseSeedsEqualTheOracleOverTheReverseComplement()
    {
        var tally = new Tally();
        var container = new Tally();
        long reseeds = 0;
        foreach (bool rna in new[] { false, true })
        {
            int index = 0;
            foreach (StrandCase c in StrandSupport.Cases(rna, S3Seeds.Default, Cases / 2))
            {
                SeedOptions options = SeedRun.OptionsOf(index, 1 + (c.MinLength / 2));
                using (EsaSuffixTree tree = MsRun.Memory(c.Text)) SeedChecks.Strand(tally, c, tree, options, ref reseeds);
                if (index++ % SeedRun.ContainerStride != 0) continue;
                using EsaSuffixTree? mapped = MsRun.Container(c.Text);
                if (mapped is not null) SeedChecks.Strand(container, c, mapped, options, ref reseeds);
            }
        }

        SeedRun.Report("strands", "default", "memory", tally);
        SeedRun.Report("strands", "default", "container", container);
        Assert.That(tally.Differences + container.Differences, Is.Zero, tally.First ?? container.First);
        Assert.That(tally.Cases, Is.GreaterThanOrEqualTo(6000));
        Assert.That(reseeds, Is.GreaterThan(100), "re-seeds occur on the strands");
    }

    /// <summary>R6 (G4 of the plan): the production MEM and anchors give what they gave on the head that the package started from.</summary>
    [TestCase(TextFamily.Random2, "25011FCB662DD20516002E8914BE40C08AA5C5782040A902CAA1320B3679B78C")]
    [TestCase(TextFamily.Random4, "4EBCA4D1C5D73CB52E7377BA94F83A65914FD98E794313141675AB55A21CE70B")]
    [TestCase(TextFamily.Random20, "6E55ED02CE553174EBE55667DFF3B976995232BF18649EB6CE4F4DA9B374F612")]
    [TestCase(TextFamily.AllSame, "420855F5A9AD6A63B16BB4661B626D46FBDC80F3429A97DA78C92DA036DADD10")]
    [TestCase(TextFamily.Alternating, "4A228322F85D812B18D5219A477B2983FD8D71594760A39D11BF81A50A772C25")]
    [TestCase(TextFamily.Fibonacci, "0F50F5458BE8661C5A1835FA5E479040F65C009A1CA601B45C89F435E3CA4DF7")]
    [TestCase(TextFamily.ThueMorse, "7B0BBC26FC3A36CBBC3CDB463599C6BA37F90DBC8733144AEED2FB260AF79955")]
    [TestCase(TextFamily.DeBruijn, "55977B1E456DE5E605E88251656F6714DCC59DA369CAD4C8D31B8A7D8E13881E")]
    [TestCase(TextFamily.RepeatRich, "3F721B13E5F574D1D245795C0089C4709AB8CB8C0D15C5B5BF96F22931C4BD34")]
    public void ProductionMemAndAnchors_AreUnchanged(TextFamily family, string expected)
        => Assert.That(ProductionHashes.Of(family), Is.EqualTo(expected));
}
