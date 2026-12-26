using Gene = Seqeron.Genomics.Analysis.ComparativeGenomics.Gene;

namespace Seqeron.Genomics.Tests.Metamorphic;

/// <summary>
/// Metamorphic and invariant tests (seeded random genomes) for the genome-rearrangement methods of
/// <see cref="ComparativeGenomics"/>: DCJ and DCJ-indel distance / sorting (Bergeron, Mixtacki &amp; Stoye 2006;
/// Braga, Willing &amp; Stoye 2011), signed / unsigned reversal distance / sorting (Hannenhalli &amp; Pevzner 1999),
/// and unshared gene segments.
/// Relations (from the definitions): d(A,A)=0; d(A,B)=d(B,A); invariance under gene renaming, chromosome order,
/// reading a linear chromosome from the other end and rotating a circle; scenario length = distance and the
/// scenario ends in genome B; DCJ triangle inequality; DCJ ≤ reversal distance (a reversal is a DCJ);
/// DCJ-indel = DCJ for equal gene content.
/// </summary>
[TestFixture]
[Category("Metamorphic")]
public class ComparativeGenomeSortingMetamorphicTests
{
    private sealed record Chromosome(List<(int Family, bool Forward)> Genes, bool Circular);

    private static List<Chromosome> RandomGenome(Random random, IEnumerable<int> families)
    {
        var order = families.OrderBy(_ => random.Next()).ToList();
        var genome = new List<Chromosome>();
        for (int at = 0; at < order.Count;)
        {
            int take = 1 + random.Next(order.Count - at);
            genome.Add(new Chromosome(
                order.Skip(at).Take(take).Select(f => (f, random.Next(2) == 0)).ToList(), random.Next(4) == 0));
            at += take;
        }

        return genome;
    }

    private static (List<Gene> Genes, List<string> Circular) Flatten(List<Chromosome> genome, string side)
    {
        var genes = new List<Gene>();
        var circular = new List<string>();
        for (int c = 0; c < genome.Count; c++)
        {
            string name = $"{side}chr{c}";
            if (genome[c].Circular)
                circular.Add(name);
            int position = 0;
            foreach (var (family, forward) in genome[c].Genes)
            {
                genes.Add(new Gene($"{side}{family}", name, position, position + 9, forward ? '+' : '-'));
                position += 10;
            }
        }

        return (genes, circular);
    }

    private sealed record Instance(List<Gene> A, List<Gene> B, Dictionary<string, string> Map, List<string> Circular);

    private static Instance Build(List<Chromosome> a, List<Chromosome> b)
    {
        var (genes1, circular1) = Flatten(a, "g");
        var (genes2, circular2) = Flatten(b, "h");
        var ids2 = genes2.Select(g => g.Id).ToHashSet();
        var map = genes1.Where(g => ids2.Contains("h" + g.Id[1..])).ToDictionary(g => g.Id, g => "h" + g.Id[1..]);
        return new Instance(genes1, genes2, map, circular1.Concat(circular2).ToList());
    }

    private static int Dcj(Instance x) => ComparativeGenomics.CalculateDcjDistance(x.A, x.B, x.Map, x.Circular);

    private static int Indel(Instance x) => ComparativeGenomics.CalculateDcjIndelDistance(x.A, x.B, x.Map, x.Circular);

    // The same genome written differently: chromosomes in another order, linear ones possibly read from the other
    // end, circles rotated.
    private static List<Chromosome> Rewrite(Random random, List<Chromosome> genome) => genome
        .OrderBy(_ => random.Next())
        .Select(c =>
        {
            var genes = c.Genes.ToList();
            if (c.Circular)
            {
                int cut = random.Next(genes.Count);
                genes = genes.Skip(cut).Concat(genes.Take(cut)).ToList();
            }

            if (random.Next(2) == 0)
                genes = genes.AsEnumerable().Reverse().Select(g => (g.Family, !g.Forward)).ToList();
            return new Chromosome(genes, c.Circular);
        })
        .ToList();

    // Canonical text of a genome: independent of chromosome order and reading.
    private static string Canonical(IEnumerable<(IReadOnlyList<(string Id, bool Forward)> Genes, bool Circular)> genome)
    {
        static string Text(IEnumerable<(string Id, bool Forward)> genes) =>
            string.Join(",", genes.Select(g => (g.Forward ? "+" : "-") + g.Id));

        var chromosomes = genome.Select(c =>
        {
            var forward = c.Genes.ToList();
            var backward = forward.AsEnumerable().Reverse().Select(g => (g.Id, !g.Forward)).ToList();
            var readings = new[] { forward, backward }.SelectMany(r => c.Circular
                ? Enumerable.Range(0, r.Count).Select(i => Text(r.Skip(i).Concat(r.Take(i))))
                : [Text(r)]);
            return (c.Circular ? "O:" : "L:") + readings.Min(StringComparer.Ordinal);
        });
        return string.Join(" | ", chromosomes.OrderBy(c => c, StringComparer.Ordinal));
    }

    private static string Canonical(IReadOnlyList<ComparativeGenomics.DcjChromosome> genome) => Canonical(genome.Select(
        c => ((IReadOnlyList<(string, bool)>)c.Genes.Select(g => (g.GeneId, g.Strand == '+')).ToList(), c.IsCircular)));

    private static string Canonical(List<Chromosome> genome, Func<int, bool> kept) => Canonical(genome
        .Select(c => ((IReadOnlyList<(string, bool)>)c.Genes.Where(g => kept(g.Family))
            .Select(g => ($"h{g.Family}", g.Forward)).ToList(), c.Circular))
        .Where(c => c.Item1.Count > 0));

    private static Dictionary<string, string> Inverse(Dictionary<string, string> map) =>
        map.ToDictionary(p => p.Value, p => p.Key);

    [Test]
    public void Dcj_EqualContent_IsAMetricInvariantUnderRewriting_AndScenarioReachesTarget()
    {
        var random = new Random(1801);
        for (int trial = 0; trial < 250; trial++)
        {
            var families = Enumerable.Range(0, 1 + random.Next(9)).ToList();
            var a = RandomGenome(random, families);
            var b = RandomGenome(random, families);
            var c = RandomGenome(random, families);
            var ab = Build(a, b);
            int d = Dcj(ab);

            Dcj(Build(a, Rewrite(random, a))).Should().Be(0, "the same genome written differently");
            Dcj(Build(b, a)).Should().Be(d, "symmetry");
            Dcj(Build(Rewrite(random, a), Rewrite(random, b))).Should().Be(d, "representation invariance");
            Indel(ab).Should().Be(d, "equal gene content: DCJ-indel = DCJ");
            d.Should().BeInRange(0, 2 * families.Count);
            d.Should().BeLessThanOrEqualTo(Dcj(Build(a, c)) + Dcj(Build(c, b)), "triangle inequality");

            var scenario = ComparativeGenomics.SortByDcj(ab.A, ab.B, ab.Map, ab.Circular).ToList();
            scenario.Should().HaveCount(d);
            if (d > 0)
                Canonical(scenario[^1].Genome).Should().Be(Canonical(b, _ => true), $"trial {trial}");
        }
    }

    [Test]
    public void DcjIndel_UnequalContent_IsSymmetric_AndScenarioReachesTarget()
    {
        var random = new Random(1802);
        for (int trial = 0; trial < 250; trial++)
        {
            int n = 1 + random.Next(9);
            var inA = Enumerable.Range(0, n).Where(_ => random.Next(4) > 0).ToList();
            var inB = Enumerable.Range(0, n).Where(_ => random.Next(4) > 0).ToList();
            var a = RandomGenome(random, inA);
            var b = RandomGenome(random, inB);
            var ab = Build(a, b);
            int d = Indel(ab);

            var ba = Build(b, a);
            Indel(ba).Should().Be(d, $"symmetry, trial {trial}");
            Indel(Build(Rewrite(random, a), Rewrite(random, b))).Should().Be(d, $"rewriting, trial {trial}");
            d.Should().BeGreaterThanOrEqualTo(Dcj(ab), "indels only add to the DCJ distance on the common genes");

            var scenario = ComparativeGenomics.SortByDcjIndel(ab.A, ab.B, ab.Map, ab.Circular);
            scenario.Should().HaveCount(d, $"trial {trial}");
            if (d > 0)
            {
                // Genes are named by genome-2 ids if common or unique to genome 2.
                Canonical(scenario[^1].Genome).Should().Be(Canonical(b, _ => true), $"trial {trial}");
            }

            var segments = ComparativeGenomics.FindUnsharedGeneSegments(ab.A, ab.B, ab.Map, ab.Circular).ToList();
            var mirrored = ComparativeGenomics.FindUnsharedGeneSegments(ba.A, ba.B, ba.Map, ba.Circular).ToList();
            bool sameContent = inA.ToHashSet().SetEquals(inB);
            (segments.Count == 0).Should().Be(sameContent);
            segments.Sum(e => e.Length).Should().Be(inA.Except(inB).Count() + inB.Except(inA).Count());
            mirrored.Count(e => e.Type == ComparativeGenomics.RearrangementType.Deletion).Should().Be(
                segments.Count(e => e.Type == ComparativeGenomics.RearrangementType.Insertion), "swapping the genomes");
        }
    }

    [Test]
    public void Dcj_GeneRenaming_DoesNotChangeDistances()
    {
        var random = new Random(1803);
        for (int trial = 0; trial < 60; trial++)
        {
            var x = Build(
                RandomGenome(random, Enumerable.Range(0, 8).Where(_ => random.Next(5) > 0).ToList()),
                RandomGenome(random, Enumerable.Range(0, 8).Where(_ => random.Next(5) > 0).ToList()));
            var renamed = new Instance(
                x.A.Select(g => g with { Id = "x_" + (100 - int.Parse(g.Id[1..])) }).ToList(),
                x.B.Select(g => g with { Id = "y_" + g.Id }).ToList(),
                x.Map.ToDictionary(p => "x_" + (100 - int.Parse(p.Key[1..])), p => "y_" + p.Value),
                x.Circular);

            Dcj(renamed).Should().Be(Dcj(x));
            Indel(renamed).Should().Be(Indel(x));
        }
    }

    private static int[] RandomSigned(Random random, int n) => Enumerable.Range(1, n)
        .OrderBy(_ => random.Next()).Select(g => random.Next(2) == 0 ? g : -g).ToArray();

    private static int[] Apply(int[] genome, int start, int end, bool signed)
    {
        int n = genome.Length;
        int length = ((end - start + n) % n) + 1;
        var result = (int[])genome.Clone();
        for (int i = 0; i < length; i++)
        {
            int gene = genome[(start + length - 1 - i) % n];
            result[(start + i) % n] = signed ? -gene : gene;
        }

        return result;
    }

    // Circle equality up to rotation and reflection (reflection flips the strands).
    private static bool SameCircle(IReadOnlyList<int> a, IReadOnlyList<int> b, bool signed)
    {
        var reflected = b.Reverse().Select(g => signed ? -g : g).ToList();
        return Enumerable.Range(0, a.Count).Any(i =>
        {
            var rotated = a.Skip(i).Concat(a.Take(i)).ToList();
            return rotated.SequenceEqual(b) || rotated.SequenceEqual(reflected);
        });
    }

    [TestCase(false)]
    [TestCase(true)]
    public void SignedReversals_Symmetric_RelabelInvariant_AndScenarioIsValid(bool circular)
    {
        var random = new Random(1804);
        for (int trial = 0; trial < 200; trial++)
        {
            int n = 1 + random.Next(12);
            var a = RandomSigned(random, n);
            var b = RandomSigned(random, n);
            int d = ComparativeGenomics.CalculateSignedReversalDistance(a, b, circular);

            ComparativeGenomics.CalculateSignedReversalDistance(a, a, circular).Should().Be(0);
            ComparativeGenomics.CalculateSignedReversalDistance(b, a, circular).Should().Be(d, "symmetry");
            int[] Relabel(int[] p) => p.Select(g => Math.Sign(g) * (50 - Math.Abs(g))).ToArray();
            ComparativeGenomics.CalculateSignedReversalDistance(Relabel(a), Relabel(b), circular).Should().Be(d);
            d.Should().BeInRange(0, n + 1);

            var scenario = ComparativeGenomics.SortBySignedReversals(a, b, circular).ToList();
            scenario.Should().HaveCount(d);
            var current = a;
            foreach (var step in scenario)
            {
                current = Apply(current, step.Start, step.End, signed: true);
                step.Genome.Should().Equal(current, "each step is the reported reversal");
            }

            (circular ? SameCircle(current, b, signed: true) : current.SequenceEqual(b))
                .Should().BeTrue($"the scenario ends in the target (trial {trial})");

            // A reversal is one DCJ, so the DCJ distance cannot exceed the reversal distance.
            List<Gene> Genes(int[] p, string side) => p.Select((g, i) =>
                new Gene($"{side}{Math.Abs(g)}", side + "c", i, i, g > 0 ? '+' : '-')).ToList();
            var map = Enumerable.Range(1, n).ToDictionary(i => $"g{i}", i => $"h{i}");
            ComparativeGenomics.CalculateDcjDistance(Genes(a, "g"), Genes(b, "h"), map, circular ? ["gc", "hc"] : null)
                .Should().BeLessThanOrEqualTo(d);
        }
    }

    [TestCase(false)]
    [TestCase(true)]
    public void UnsignedReversals_Symmetric_Bounded_AndScenarioIsValid(bool circular)
    {
        var random = new Random(1805);
        for (int trial = 0; trial < 120; trial++)
        {
            int n = 1 + random.Next(9);
            var signedA = RandomSigned(random, n);
            var signedB = RandomSigned(random, n);
            var a = signedA.Select(Math.Abs).ToArray();
            var b = signedB.Select(Math.Abs).ToArray();
            int d = ComparativeGenomics.CalculateReversalDistance(a, b, circular);

            ComparativeGenomics.CalculateReversalDistance(b, a, circular).Should().Be(d, "symmetry");
            d.Should().BeLessThanOrEqualTo(
                ComparativeGenomics.CalculateSignedReversalDistance(signedA, signedB, circular),
                "forgetting strands cannot make sorting harder");
            var bounds = ComparativeGenomics.CalculateReversalDistanceBounds(a, b, maxSearchNodes: 0, circular: circular);
            d.Should().BeInRange(bounds.LowerBound, bounds.UpperBound);
            ComparativeGenomics.CalculateReversalDistanceLowerBound(a, b, circular).Should().BeLessThanOrEqualTo(d);

            var scenario = ComparativeGenomics.SortByReversals(a, b, circular);
            scenario.Should().HaveCount(d);
            var current = a;
            foreach (var step in scenario)
            {
                current = Apply(current, step.Start, step.End, signed: false);
                step.Genome.Should().Equal(current);
            }

            (circular ? SameCircle(current, b, signed: false) : current.SequenceEqual(b))
                .Should().BeTrue($"the scenario ends in the target (trial {trial})");
        }
    }
}
