using FsCheck;
using Seqeron.Genomics.Tests.TestData.Transcriptome;
using static Seqeron.Genomics.Annotation.TranscriptomeAnalyzer;

namespace Seqeron.Genomics.Tests.Properties;

/// <summary>
/// Property-based tests for splicing events, their differential tests and isoform switches. The oracles evaluate the published
/// definitions directly, without the data structures of the implementation.
///
/// Test Unit: TRANS-SPLICE-001
/// </summary>
[TestFixture]
[Category("Property")]
[Category("Transcriptome")]
public class TranscriptomeSplicingProperties
{
    #region Events

    /// <summary>
    /// The events of a gene are those of the SUPPA definitions (Alamancos et al. 2015): for every pair of transcripts and every
    /// pair of forms with shared flanking splice sites one event, with all transcripts that show either form.
    /// </summary>
    [FsCheck.NUnit.Property(MaxTest = 200)]
    public Property Events_AreThoseOfTheDefinitions() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        char strand = "+-"[random.Next(2)];
        var isoforms = SyntheticIsoforms.Gene(random, strand);

        var events = FindAlternativeSplicingEvents(isoforms).ToList();

        Assert.That(
            events.Select(e => $"{e.EventId} {string.Join(',', e.InclusionTranscripts.Order())} {string.Join(',', e.ExclusionTranscripts.Order())}"),
            Is.EquivalentTo(DefinedEvents(isoforms, strand)));

        var expression = isoforms.ToDictionary(i => i.TranscriptId, i => i.Expression);
        foreach (var e in events)
        {
            double inclusion = e.InclusionTranscripts.Sum(t => expression[t]), exclusion = e.ExclusionTranscripts.Sum(t => expression[t]);
            Assert.That(e.InclusionLevel, Is.EqualTo(inclusion / (inclusion + exclusion)).Within(1e-12)); // NaN when 0/0
            Assert.That(CalculateEventPSI(e, expression).PSI, Is.EqualTo(e.InclusionLevel).Within(1e-12));
            Assert.That(e.InclusionTranscripts.Intersect(e.ExclusionTranscripts), Is.Empty);
        }

        Assert.That(DetectAlternativeSplicing(isoforms).Select(e => (e.EventType, e.Start, e.End)),
            Is.EqualTo(events.Select(e => (e.Type.ToString(), e.Start, e.End))));
    });

    private static IEnumerable<string> DefinedEvents(List<TranscriptIsoform> isoforms, char strand)
    {
        var transcripts = isoforms.Select(i => (Id: i.TranscriptId, Exons: i.Exons.OrderBy(e => e.Start).ToList())).ToList();
        var forms = new Dictionary<string, (SortedSet<string> Inclusion, SortedSet<string> Exclusion)>();
        foreach (var (a, x) in transcripts)
        {
            foreach (var (b, y) in transcripts)
            {
                var intronsX = Introns(x);
                var intronsY = Introns(y);

                for (int i = 1; i + 1 < x.Count; i++)
                {
                    if (intronsY.Contains((x[i - 1].End, x[i + 1].Start)))
                        Add("SE", $"{x[i - 1].End}-{x[i].Start}:{x[i].End}-{x[i + 1].Start}", a, b);
                    for (int j = 1; j + 1 < y.Count; j++)
                    {
                        if (x[i].End < y[j].Start && x[i - 1].End == y[j - 1].End && x[i + 1].Start == y[j + 1].Start)
                            Add("MX", $"{x[i - 1].End}-{x[i].Start}:{x[i].End}-{x[i + 1].Start}:{y[j - 1].End}-{y[j].Start}:{y[j].End}-{y[j + 1].Start}", a, b);
                    }
                }

                for (int j = 1; j < y.Count; j++)
                {
                    if (x.Contains((y[j - 1].Start, y[j].End)))
                        Add("RI", $"{y[j - 1].Start}:{y[j - 1].End}-{y[j].Start}:{y[j].End}", a, b);
                }

                for (int i = 1; i < x.Count; i++)
                {
                    foreach (var (donor, acceptor) in intronsY)
                    {
                        // The exon of x beside the shorter intron holds the other splice site of the longer one.
                        if (donor == x[i - 1].End && acceptor > x[i].Start && acceptor <= x[i].End)
                            Add(strand == '+' ? "A3" : "A5", $"{donor}-{x[i].Start}:{donor}-{acceptor}", a, b);
                        if (acceptor == x[i].Start && donor < x[i - 1].End && donor >= x[i - 1].Start)
                            Add(strand == '+' ? "A5" : "A3", $"{x[i - 1].End}-{acceptor}:{donor}-{acceptor}", a, b);
                    }
                }

                if (x.Count > 1 && y.Count > 1)
                {
                    if (x[1].Start == y[1].Start && x[0].End < y[0].Start)
                        Add(strand == '+' ? "AF" : "AL", $"{x[0].Start}:{x[0].End}-{x[1].Start}:{y[0].Start}:{y[0].End}-{y[1].Start}", a, b);
                    if (x[^2].End == y[^2].End && x[^1].End < y[^1].Start)
                        Add(strand == '+' ? "AL" : "AF", $"{x[^2].End}-{x[^1].Start}:{x[^1].End}:{y[^2].End}-{y[^1].Start}:{y[^1].End}", a, b);
                }
            }
        }

        return forms.Select(f => $"{f.Key} {string.Join(',', f.Value.Inclusion)} {string.Join(',', f.Value.Exclusion)}");

        void Add(string type, string coordinates, string inclusion, string exclusion)
        {
            string id = $"G;{type}:c:{coordinates}:{strand}";
            if (!forms.TryGetValue(id, out var form))
                forms[id] = form = ([], []);
            form.Inclusion.Add(inclusion);
            form.Exclusion.Add(exclusion);
        }

        static HashSet<(int, int)> Introns(List<(int Start, int End)> exons) => exons.Zip(exons.Skip(1), (l, r) => (l.End, r.Start)).ToHashSet();
    }

    /// <summary>
    /// Variable boundaries relax the strict ones: no event with an exact variable part is lost, and none loses a transcript;
    /// a higher tolerance keeps the transcripts of a lower one.
    /// </summary>
    [FsCheck.NUnit.Property(MaxTest = 100)]
    public Property Events_VariableBoundaries_OnlyAddTranscripts() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        var isoforms = SyntheticIsoforms.Gene(random, "+-"[random.Next(2)]);
        SplicingEventType[] sameDefinition =
        [
            SplicingEventType.SkippedExon, SplicingEventType.MutuallyExclusiveExons,
            SplicingEventType.AlternativeFirstExon, SplicingEventType.AlternativeLastExon
        ];
        var before = FindAlternativeSplicingEvents(isoforms).Where(e => sameDefinition.Contains(e.Type)).ToList();

        foreach (int tolerance in new[] { 0, 10, 60, 80, 500 })
        {
            var events = FindAlternativeSplicingEvents(isoforms, SplicingBoundary.Variable, tolerance).ToList();
            var byId = events.ToDictionary(e => e.EventId);
            foreach (var e in before)
            {
                Assert.That(byId, Contains.Key(e.EventId));
                Assert.That(e.InclusionTranscripts, Is.SubsetOf(byId[e.EventId].InclusionTranscripts));
                Assert.That(e.InclusionTranscripts.Concat(e.ExclusionTranscripts),
                    Is.SubsetOf(byId[e.EventId].InclusionTranscripts.Concat(byId[e.EventId].ExclusionTranscripts)));
            }

            before = events;
        }
    });

    #endregion

    #region Differential tests

    /// <summary>
    /// With fewer replicate differences than the window, p is half the share of all of them that exceed |ΔPSI| (SUPPA2), and 1
    /// below the smallest ΔPSI asked for.
    /// </summary>
    [FsCheck.NUnit.Property(MaxTest = 50)]
    public Property EmpiricalTest_IsHalfTheShareOfLargerReplicateDifferences() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        var events = SyntheticIsoforms.Events(random, random.Next(1, 40), random.Next(2, 5), random.Next(1, 5));
        double minimum = random.Next(2) * 0.2 * random.NextDouble();
        double[] background = events.SelectMany(e => Differences(e.Psi1).Concat(Differences(e.Psi2))).ToArray();

        var results = TestDifferentialSplicing(events, minimum, window: 100_000);

        foreach (var (result, e) in results.Zip(events))
        {
            double delta = e.Psi2.Average() - e.Psi1.Average();
            Assert.That(result.DeltaPSI, Is.EqualTo(delta).Within(1e-12));
            Assert.That(result.PValue, Is.EqualTo(Math.Abs(delta) < minimum
                ? 1
                : 0.5 * background.Count(d => d > Math.Abs(delta)) / background.Length).Within(1e-12));
        }

        static IEnumerable<double> Differences(IReadOnlyList<double> psi) =>
            from a in Enumerable.Range(0, psi.Count) from b in Enumerable.Range(a + 1, psi.Count - a - 1) select Math.Abs(psi[b] - psi[a]);
    });

    /// <summary>
    /// Few replicates without ties: the exact p-value is the share of all assignments of the values to the conditions (paired: of
    /// all signs of the differences) whose rank sum is as far from its mean as the observed one.
    /// </summary>
    [FsCheck.NUnit.Property(MaxTest = 50)]
    public Property RankTest_IsThePermutationTestOfTheRanks() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        bool paired = random.Next(2) == 0;
        int n1 = random.Next(1, 7), n2 = paired ? n1 : random.Next(1, 7);
        double[] psi1 = Enumerable.Range(0, n1).Select(_ => random.NextDouble()).ToArray(), psi2 = Enumerable.Range(0, n2).Select(_ => random.NextDouble()).ToArray();

        var result = TestDifferentialSplicingByRank([("e", psi1, psi2)], paired).Single();

        double[] values = paired ? psi1.Zip(psi2, (a, b) => Math.Abs(b - a)).ToArray() : [.. psi1, .. psi2];
        int[] ranks = values.Select(v => values.Count(w => w <= v)).ToArray();
        int observed = paired
            ? ranks.Where((_, i) => psi2[i] > psi1[i]).Sum()
            : ranks.Skip(n1).Sum();
        var sums = Enumerable.Range(0, 1 << values.Length)
            .Where(set => paired || System.Numerics.BitOperations.PopCount((uint)set) == n2)
            .Select(set => ranks.Where((_, i) => (set >> i & 1) == 1).Sum()).ToList();
        double tail = Math.Min(sums.Count(s => s <= observed), sums.Count(s => s >= observed)) / (double)sums.Count;

        Assert.That(result.PValue, Is.EqualTo(Math.Min(1, 2 * tail)).Within(1e-12));
        Assert.That(result.DeltaPSI, Is.EqualTo(psi2.Average() - psi1.Average()).Within(1e-12));
    });

    /// <summary>
    /// One replicate each and threshold 0: the likelihood ratio of two binomial proportions, whose estimates are the PSI values
    /// corrected for the lengths of the two forms (Shen et al. 2014).
    /// </summary>
    [FsCheck.NUnit.Property(MaxTest = 200)]
    public Property LikelihoodRatioTest_OneReplicate_IsTheBinomialOne() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        int i1 = random.Next(1, 500), s1 = random.Next(1, 500), i2 = random.Next(1, 500), s2 = random.Next(1, 500);
        double inclusionLength = random.Next(1, 300), skippingLength = random.Next(1, 300);

        var result = TestDifferentialSplicingByLikelihoodRatio(
            [new SplicingReadCounts("e", [i1], [s1], [i2], [s2], inclusionLength, skippingLength)], threshold: 0).Single();

        double statistic = 2 * (LogLikelihood(i1, s1, i1, s1) + LogLikelihood(i2, s2, i2, s2)
            - LogLikelihood(i1, s1, i1 + i2, s1 + s2) - LogLikelihood(i2, s2, i1 + i2, s1 + s2));
        Assert.That(result.LikelihoodRatio, Is.EqualTo(statistic).Within(1e-6 * (1 + statistic)));
        Assert.That(result.PValue, Is.EqualTo(2 * StatisticsHelper.NormalUpperTail(Math.Sqrt(result.LikelihoodRatio))).Within(1e-9));
        Assert.That(result.PSI1, Is.EqualTo(CalculatePSI(i1, s1, inclusionLength, skippingLength)).Within(1e-6));
        Assert.That(result.PSI2, Is.EqualTo(CalculatePSI(i2, s2, inclusionLength, skippingLength)).Within(1e-6));

        static double LogLikelihood(int inclusion, int skipping, double i, double s) =>
            inclusion * Math.Log(i / (i + s)) + skipping * Math.Log(s / (i + s));
    });

    /// <summary>
    /// With replicates the statistic is not negative and cannot rise with the threshold, because the null hypotheses are nested;
    /// a difference within the threshold is no evidence against it.
    /// </summary>
    [FsCheck.NUnit.Property(MaxTest = 8)]
    public Property LikelihoodRatioTest_FallsWithTheThreshold() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        int replicates = random.Next(2, 5);
        bool paired = random.Next(2) == 0;
        double psi = 0.1 + 0.8 * random.NextDouble();
        int[] Counts(double share) => Enumerable.Range(0, replicates).Select(_ => (int)(share * random.Next(20, 200))).ToArray();
        var counts = new SplicingReadCounts("e", Counts(psi), Counts(1 - psi), Counts(1 - psi), Counts(psi), 2, 1);

        double previous = double.PositiveInfinity;
        foreach (double threshold in new[] { 0, 0.05, 0.2, 0.5 })
        {
            var result = TestDifferentialSplicingByLikelihoodRatio([counts], threshold, paired).Single();
            Assert.That(result.LikelihoodRatio, Is.InRange(0, previous + 1e-4));
            Assert.That(result.PSI1, Is.InRange(0, 1));
            Assert.That(result.PSI2, Is.InRange(0, 1));
            if (Math.Abs(result.DeltaPSI) <= threshold)
                Assert.That(result.PValue, Is.EqualTo(1));
            previous = result.LikelihoodRatio;
        }
    });

    #endregion

    #region Isoform switches

    /// <summary>
    /// A switch is a fall and a rise of two isoform fractions by more than the threshold; its p-values are those of the
    /// differential test applied to the fractions of all isoforms with the expression of their genes (SUPPA2, differential
    /// transcript usage).
    /// </summary>
    [FsCheck.NUnit.Property(MaxTest = 50)]
    public Property IsoformSwitches_AreOppositeChangesOfTheIsoformFractions() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        int replicates1 = random.Next(2, 4), replicates2 = random.Next(1, 4);
        double threshold = 0.3 * random.NextDouble();
        var genes = Enumerable.Range(0, 20).Select(g => Enumerable.Range(0, random.Next(1, 5)).Select(t => (
            Isoform: SyntheticIsoforms.Isoform($"g{g}t{t}", 0, '+', [(1, 10)], "g" + g),
            Expression1: (IReadOnlyList<double>)Expression(replicates1), Expression2: (IReadOnlyList<double>)Expression(replicates2))).ToList()).ToList();
        double[] Expression(int n) => Enumerable.Range(0, n).Select(_ => 0.1 + 100 * random.NextDouble()).ToArray();

        var usage = genes.SelectMany(gene =>
        {
            double[] total1 = Total(gene.Select(i => i.Expression1)), total2 = Total(gene.Select(i => i.Expression2));
            return gene.Select(i => (i.Isoform.TranscriptId, (IReadOnlyList<double>)i.Expression1.Zip(total1, (e, t) => e / t).ToArray(), (IReadOnlyList<double>)total1,
                (IReadOnlyList<double>)i.Expression2.Zip(total2, (e, t) => e / t).ToArray(), (IReadOnlyList<double>)total2));
        }).ToList();
        var tests = TestDifferentialSplicing(usage).ToDictionary(t => t.EventId);
        var expected = genes.Select(gene => gene.Select(i => tests[i.Isoform.TranscriptId]).OrderBy(t => t.DeltaPSI).ToList())
            .Where(t => t[0].DeltaPSI < -threshold && t[^1].DeltaPSI > threshold)
            .Select(t => (t[0].EventId, t[^1].EventId)).ToList();

        var switches = TestIsoformSwitching(genes.SelectMany(g => g), threshold);

        Assert.That(switches.Select(s => (s.DecreasedTranscript, s.IncreasedTranscript)), Is.EqualTo(expected));
        foreach (var s in switches)
        {
            Assert.That(s.DecreasedPValue, Is.EqualTo(tests[s.DecreasedTranscript].PValue).Within(1e-12));
            Assert.That(s.IncreasedPValue, Is.EqualTo(tests[s.IncreasedTranscript].PValue).Within(1e-12));
            Assert.That(s.IncreasedAdjustedPValue, Is.EqualTo(tests[s.IncreasedTranscript].AdjustedPValue).Within(1e-12));
            Assert.That(s.SwitchScore, Is.EqualTo(tests[s.IncreasedTranscript].DeltaPSI - tests[s.DecreasedTranscript].DeltaPSI).Within(1e-12));
        }

        static double[] Total(IEnumerable<IReadOnlyList<double>> expression) => expression.Aggregate((a, b) => a.Zip(b, (x, y) => x + y).ToArray()).ToArray();
    });

    #endregion
}
