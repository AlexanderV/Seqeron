// COMPGEN-REARR-001 — Genome Rearrangement Detection by Breakpoints
// Evidence: docs/Evidence/COMPGEN-REARR-001-Evidence.md
// TestSpec: tests/TestSpecs/COMPGEN-REARR-001.md
// Source: Bafna V, Pevzner PA (1998). Sorting by Transpositions. SIAM J. Discrete Math. 11(2):224-240.
//         Tannier E, Zheng C, Sankoff D (2009) BMC Bioinformatics 10:120 (d = n - a - e/2).
//         Hunter College CompBio Lecture 16 (worked example b(alpha)=6; criterion y != x+1).

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class ComparativeGenomics_DetectRearrangements_Tests
{
    #region Helpers

    // Genome-1 gene gi with the given strand.
    private static ComparativeGenomics.Gene G1(int idx, char strand)
        => new($"g{idx}", "genome1", idx * 100, idx * 100 + 50, strand);

    // Genome-2 reference gene hi (all forward strand unless overridden).
    private static ComparativeGenomics.Gene H(int idx, char strand = '+')
        => new($"h{idx}", "genome2", idx * 100, idx * 100 + 50, strand);

    // Build the genome-2 reference as h0..h(n-1), all '+'.
    private static List<ComparativeGenomics.Gene> Genome2Ref(int n)
        => Enumerable.Range(0, n).Select(i => H(i)).ToList();

    #endregion

    #region DetectRearrangements — MUST Tests

    // M1 — Hunter worked example: signed permutation (-2,-3,+1,+6,-5,-4) has exactly 6 breakpoints.
    // Source: Hunter Lecture 16 lines 287-289 (b(alpha)=6).
    [Test]
    public void DetectRearrangements_HunterWorkedExample_ReturnsSixBreakpoints()
    {
        // Arrange: genome2 = h0..h5 all '+'. Map gi to ranks {2,3,1,6,5,4} with signs {-,-,+,+,-,-}.
        // sign = (g1.Strand == h.Strand) ? + : -, and all h are '+', so a '-' g1 yields a negative value.
        var genome2 = Genome2Ref(6);
        var genome1 = new List<ComparativeGenomics.Gene>
        {
            G1(0, '-'), // -> h1 (rank 2), opposite strand => -2
            G1(1, '-'), // -> h2 (rank 3) => -3
            G1(2, '+'), // -> h0 (rank 1) => +1
            G1(3, '+'), // -> h5 (rank 6) => +6
            G1(4, '-'), // -> h4 (rank 5) => -5
            G1(5, '-'), // -> h3 (rank 4) => -4
        };
        var map = new Dictionary<string, string>
        {
            ["g0"] = "h1", ["g1"] = "h2", ["g2"] = "h0",
            ["g3"] = "h5", ["g4"] = "h4", ["g5"] = "h3",
        };

        // Act
        var events = ComparativeGenomics.DetectRearrangements(genome1, genome2, map).ToList();

        // Assert: exactly 6 breakpoints, matching the published count for this permutation.
        Assert.That(events, Has.Count.EqualTo(6),
            "permutation (-2,-3,+1,+6,-5,-4) has exactly 6 breakpoints (Hunter Lecture 16)");
    }

    // M2 — Identity / collinear order yields 0 breakpoints. Source: b_beta(beta)=0 (Hunter).
    [Test]
    public void DetectRearrangements_IdenticalOrder_ReturnsNoEvents()
    {
        var genome2 = Genome2Ref(5);
        var genome1 = Enumerable.Range(0, 5).Select(i => G1(i, '+')).ToList();
        var map = Enumerable.Range(0, 5).ToDictionary(i => $"g{i}", i => $"h{i}");

        var events = ComparativeGenomics.DetectRearrangements(genome1, genome2, map).ToList();

        Assert.That(events, Is.Empty, "identical signed gene order has b(beta)=0, no breakpoints");
    }

    // M3 — Single reversed block (+1,-4,-3,-2,+5) has exactly 2 breakpoints.
    // Source: reversal negates signs (Hunter line 256) + breakpoint criterion y != x+1.
    [Test]
    public void DetectRearrangements_SingleReversedBlock_ReturnsTwoBreakpoints()
    {
        // Arrange: ranks {1,4,3,2,5}; signs {+,-,-,-,+} => (+1,-4,-3,-2,+5).
        var genome2 = Genome2Ref(5);
        var genome1 = new List<ComparativeGenomics.Gene>
        {
            G1(0, '+'), // -> h0 (rank 1) => +1
            G1(1, '-'), // -> h3 (rank 4) => -4
            G1(2, '-'), // -> h2 (rank 3) => -3
            G1(3, '-'), // -> h1 (rank 2) => -2
            G1(4, '+'), // -> h4 (rank 5) => +5
        };
        var map = new Dictionary<string, string>
        {
            ["g0"] = "h0", ["g1"] = "h3", ["g2"] = "h2", ["g3"] = "h1", ["g4"] = "h4",
        };

        // Act
        var events = ComparativeGenomics.DetectRearrangements(genome1, genome2, map).ToList();

        // Assert: only the two boundaries of the reversed block (+1,-4) and (-2,+5) are breakpoints.
        Assert.That(events, Has.Count.EqualTo(2),
            "one reversed block (+1,-4,-3,-2,+5) produces exactly 2 breakpoints");
    }

    // M4 — A sign-consecutive descending pair (-(k+1),-k) is NOT a breakpoint.
    // Source: Hunter "(-5,-4) is not a breakpoint since (4,5) appears in beta".
    [Test]
    public void DetectRearrangements_SignConsecutiveDescendingPair_NotCountedAsBreakpoint()
    {
        // Arrange: permutation (-2,-1,+3,+4,+5). Pair (-2,-1) satisfies y = x+1 (-1 = -2+1) => not a BP.
        // The only breakpoints are (0,-2) and (-1,+3). Internal (-2,-1) must be excluded.
        var genome2 = Genome2Ref(5);
        var genome1 = new List<ComparativeGenomics.Gene>
        {
            G1(0, '-'), // -> h1 (rank 2) => -2
            G1(1, '-'), // -> h0 (rank 1) => -1
            G1(2, '+'), // -> h2 (rank 3) => +3
            G1(3, '+'), // -> h3 (rank 4) => +4
            G1(4, '+'), // -> h4 (rank 5) => +5
        };
        var map = new Dictionary<string, string>
        {
            ["g0"] = "h1", ["g1"] = "h0", ["g2"] = "h2", ["g3"] = "h3", ["g4"] = "h4",
        };

        // Act
        var events = ComparativeGenomics.DetectRearrangements(genome1, genome2, map).ToList();

        // Assert: exactly 2 breakpoints; the sign-consecutive (-2,-1) is excluded by the y=x+1 rule.
        Assert.That(events, Has.Count.EqualTo(2),
            "(-2,-1) satisfies y=x+1 and is NOT a breakpoint; only (0,-2) and (-1,+3) are");
    }

    // M5 — ClassifyRearrangement returns Inversion for a sign-flipped boundary.
    // Source: a reversal negates signs (Hunter line 256).
    [Test]
    public void ClassifyRearrangement_SignFlippedBoundary_ReturnsInversion()
    {
        // Arrange: detect on the single reversed block; every breakpoint there involves a negative
        // value (the reversed block is negative), so each classifies as an Inversion.
        var genome2 = Genome2Ref(5);
        var genome1 = new List<ComparativeGenomics.Gene>
        {
            G1(0, '+'), G1(1, '-'), G1(2, '-'), G1(3, '-'), G1(4, '+'),
        };
        var map = new Dictionary<string, string>
        {
            ["g0"] = "h0", ["g1"] = "h3", ["g2"] = "h2", ["g3"] = "h1", ["g4"] = "h4",
        };
        var events = ComparativeGenomics.DetectRearrangements(genome1, genome2, map).ToList();

        // Act
        var types = events.Select(ComparativeGenomics.ClassifyRearrangement).ToList();

        // Assert: a reversal boundary (sign change / negative value) is classified Inversion.
        Assert.That(types, Is.All.EqualTo(ComparativeGenomics.RearrangementType.Inversion),
            "boundaries of a sign-negating reversed block classify as Inversion");
    }

    // M6 — ClassifyRearrangement returns Transposition for an orientation-preserving relocation.
    // Source: a transposition moves a block preserving orientation (Bafna & Pevzner 1998).
    [Test]
    public void ClassifyRearrangement_OrientationPreservingRelocation_ReturnsTransposition()
    {
        // Arrange: all-positive permutation (+1,+2,+4,+5,+3) — block {4,5} moved before 3,
        // no sign change. The breakpoints are positive-to-positive discontinuities.
        var genome2 = Genome2Ref(5);
        var genome1 = new List<ComparativeGenomics.Gene>
        {
            G1(0, '+'), // +1
            G1(1, '+'), // +2
            G1(2, '+'), // +4
            G1(3, '+'), // +5
            G1(4, '+'), // +3
        };
        var map = new Dictionary<string, string>
        {
            ["g0"] = "h0", ["g1"] = "h1", ["g2"] = "h3", ["g3"] = "h4", ["g4"] = "h2",
        };
        var events = ComparativeGenomics.DetectRearrangements(genome1, genome2, map).ToList();

        // Act
        var types = events.Select(ComparativeGenomics.ClassifyRearrangement).ToList();

        // Assert: all boundaries are orientation-preserving (positive) => Transposition.
        Assert.Multiple(() =>
        {
            Assert.That(events, Is.Not.Empty, "an all-positive relocation produces breakpoints");
            Assert.That(types, Is.All.EqualTo(ComparativeGenomics.RearrangementType.Transposition),
                "orientation-preserving positive discontinuities classify as Transposition");
        });
    }

    // M7 — Fewer than 2 mappable orthologs => no events (no internal adjacency).
    [Test]
    public void DetectRearrangements_FewerThanTwoOrthologs_ReturnsNoEvents()
    {
        var genome2 = Genome2Ref(3);
        var genome1 = new List<ComparativeGenomics.Gene> { G1(0, '+'), G1(1, '+') };
        var map = new Dictionary<string, string> { ["g0"] = "h0" }; // only one anchor resolves

        var events = ComparativeGenomics.DetectRearrangements(genome1, genome2, map).ToList();

        Assert.That(events, Is.Empty, "a permutation of <2 markers has no internal adjacency, no breakpoints");
    }

    // M8 — Null genome1 => ArgumentNullException (eager validation).
    [Test]
    public void DetectRearrangements_NullGenome1_Throws()
    {
        var genome2 = Genome2Ref(3);
        var map = new Dictionary<string, string>();

        Assert.Throws<ArgumentNullException>(
            () => ComparativeGenomics.DetectRearrangements(null!, genome2, map),
            "null genome1 must throw ArgumentNullException before iteration");
    }

    // M9 — Null ortholog map => ArgumentNullException (eager validation).
    [Test]
    public void DetectRearrangements_NullOrthologMap_Throws()
    {
        var genome1 = new List<ComparativeGenomics.Gene> { G1(0, '+'), G1(1, '+') };
        var genome2 = Genome2Ref(3);

        Assert.Throws<ArgumentNullException>(
            () => ComparativeGenomics.DetectRearrangements(genome1, genome2, null!),
            "null orthologMap must throw ArgumentNullException before iteration");
    }

    // M9b — Null genome2 => ArgumentNullException (eager validation; contract §3.3: any null arg throws).
    [Test]
    public void DetectRearrangements_NullGenome2_Throws()
    {
        var genome1 = new List<ComparativeGenomics.Gene> { G1(0, '+'), G1(1, '+') };
        var map = new Dictionary<string, string>();

        Assert.Throws<ArgumentNullException>(
            () => ComparativeGenomics.DetectRearrangements(genome1, null!, map),
            "null genome2 must throw ArgumentNullException before iteration");
    }

    // M10 — ClassifyRearrangement falls back to the stored Type when TargetPosition is absent/unparsable.
    // Source: documented fallback (ComparativeGenomics.cs ClassifyRearrangement: "otherwise trust the stored Type").
    [Test]
    public void ClassifyRearrangement_NoParsableTargetPosition_ReturnsStoredType()
    {
        Assert.Multiple(() =>
        {
            // No TargetPosition => the stored Type is returned verbatim.
            var noTarget = new ComparativeGenomics.RearrangementEvent(
                Type: ComparativeGenomics.RearrangementType.Transposition,
                GenomeId: "g", Position: 10, Length: 1, TargetPosition: null);
            Assert.That(ComparativeGenomics.ClassifyRearrangement(noTarget),
                Is.EqualTo(ComparativeGenomics.RearrangementType.Transposition),
                "null TargetPosition => return the stored Type");

            // Malformed TargetPosition (no signed pair) => still the stored Type.
            var malformed = new ComparativeGenomics.RearrangementEvent(
                Type: ComparativeGenomics.RearrangementType.Inversion,
                GenomeId: "g", Position: 10, Length: 1, TargetPosition: "not-a-pair");
            Assert.That(ComparativeGenomics.ClassifyRearrangement(malformed),
                Is.EqualTo(ComparativeGenomics.RearrangementType.Inversion),
                "unparsable TargetPosition => return the stored Type");
        });
    }

    #endregion

    #region DetectRearrangements — SHOULD Tests

    // S1 — An ortholog whose target gene is absent in genome2 is skipped; remaining anchors evaluated.
    [Test]
    public void DetectRearrangements_DanglingOrtholog_SkippedAndRemainingEvaluated()
    {
        // Arrange: identity order for g0..g4 plus a dangling g5 -> hX. The dangling anchor is dropped,
        // leaving the identity permutation => 0 breakpoints.
        var genome2 = Genome2Ref(5);
        var genome1 = Enumerable.Range(0, 6).Select(i => G1(i, '+')).ToList();
        var map = Enumerable.Range(0, 5).ToDictionary(i => $"g{i}", i => $"h{i}");
        map["g5"] = "hDoesNotExist";

        // Act
        var events = ComparativeGenomics.DetectRearrangements(genome1, genome2, map).ToList();

        // Assert: dangling anchor ignored; remaining 5 anchors are identity => no breakpoints.
        Assert.That(events, Is.Empty, "dangling ortholog skipped; remaining identity order has no breakpoints");
    }

    // S2 — Event count equals the breakpoint distance d_BP = n - (common adjacencies). Source: Tannier (PMC3887456).
    [Test]
    public void DetectRearrangements_EventCount_EqualsBreakpointDistance()
    {
        // Arrange: permutation (+1,-4,-3,-2,+5) (single reversed block). n=5.
        // Common adjacencies of the extended permutation = pairs with y=x+1:
        //   (0,+1),(-4,-3),(-3,-2),(-2... no),(+5,+6) -> conserved are (0,1),(-4,-3),(-3,-2),(5,6) = 4.
        // Total internal pairs = n+1 = 6; breakpoints = 6 - 4 = 2 = d_BP.
        var genome2 = Genome2Ref(5);
        var genome1 = new List<ComparativeGenomics.Gene>
        {
            G1(0, '+'), G1(1, '-'), G1(2, '-'), G1(3, '-'), G1(4, '+'),
        };
        var map = new Dictionary<string, string>
        {
            ["g0"] = "h0", ["g1"] = "h3", ["g2"] = "h2", ["g3"] = "h1", ["g4"] = "h4",
        };

        // Act
        var events = ComparativeGenomics.DetectRearrangements(genome1, genome2, map).ToList();

        // Assert: 2 breakpoints == d_BP for this permutation (n+1 internal pairs minus 4 conserved).
        Assert.That(events, Has.Count.EqualTo(2),
            "breakpoint event count equals d_BP = (n+1 internal pairs) - (conserved adjacencies)");
    }

    // S3 — Empty genomes => no events, no exception.
    [Test]
    public void DetectRearrangements_EmptyGenomes_ReturnsNoEvents()
    {
        var genome1 = new List<ComparativeGenomics.Gene>();
        var genome2 = new List<ComparativeGenomics.Gene>();
        var map = new Dictionary<string, string>();

        var events = ComparativeGenomics.DetectRearrangements(genome1, genome2, map).ToList();

        Assert.That(events, Is.Empty, "no markers => no breakpoints, no exception");
    }

    #endregion

    #region DetectRearrangements — COULD Tests (properties)

    // C1 — Property: breakpoint event count is always in [0, n+1] for n markers.
    // Source: the extended permutation of n markers has n+1 internal pairs (INV-04).
    [Test]
    public void DetectRearrangements_AnyPermutation_EventCountWithinZeroToNPlusOne()
    {
        // Deterministic fixed permutations of varying size and shape.
        var cases = new[]
        {
            new[] { 0, 1, 2, 3 },       // identity (4)
            new[] { 3, 2, 1, 0 },       // full reverse (4)
            new[] { 1, 0, 3, 2 },       // adjacent swaps (4)
            new[] { 2, 0, 1, 4, 3 },    // mixed (5)
        };

        Assert.Multiple(() =>
        {
            foreach (var targetRanks in cases)
            {
                int n = targetRanks.Length;
                var genome2 = Genome2Ref(n);
                var genome1 = Enumerable.Range(0, n).Select(i => G1(i, '+')).ToList();
                var map = new Dictionary<string, string>();
                for (int i = 0; i < n; i++) map[$"g{i}"] = $"h{targetRanks[i]}";

                int count = ComparativeGenomics.DetectRearrangements(genome1, genome2, map).Count();

                Assert.That(count, Is.InRange(0, n + 1),
                    $"INV-04: breakpoint count must lie in [0, n+1] for n={n}");
            }
        });
    }

    // C2 — Property: identical inputs always give 0 breakpoints regardless of size (INV-01).
    [Test]
    public void DetectRearrangements_IdenticalInputs_AlwaysZeroAcrossSizes()
    {
        Assert.Multiple(() =>
        {
            foreach (int n in new[] { 2, 3, 5, 8 })
            {
                var genome2 = Genome2Ref(n);
                var genome1 = Enumerable.Range(0, n).Select(i => G1(i, '+')).ToList();
                var map = Enumerable.Range(0, n).ToDictionary(i => $"g{i}", i => $"h{i}");

                int count = ComparativeGenomics.DetectRearrangements(genome1, genome2, map).Count();

                Assert.That(count, Is.Zero, $"INV-01: identity order has 0 breakpoints for n={n}");
            }
        });
    }

    #endregion
    #region Multichromosomal / circular genomes (Tannier, Zheng & Sankoff 2009)

    // "chromosome:genes" notation, '-' marks a reverse gene: "a:1 -3 -2 4;b:5".
    private static List<ComparativeGenomics.Gene> Karyotype(string prefix, string text)
        => text.Split(';')
            .SelectMany(c => c.Split(':')[1].Split(' ')
                .Select(t => (Chromosome: c.Split(':')[0], Token: t)))
            .Select((x, i) => new ComparativeGenomics.Gene(
                prefix + x.Token.TrimStart('-'), x.Chromosome, i * 100, i * 100 + 50,
                x.Token.StartsWith('-') ? '-' : '+'))
            .ToList();

    private static (double Distance, List<ComparativeGenomics.RearrangementEvent> Events) Compare(
        string genome1, string genome2, params string[] circular)
    {
        var g1 = Karyotype("g", genome1);
        var g2 = Karyotype("h", genome2);
        var map = g1.ToDictionary(g => g.Id, g => "h" + g.Id[1..]);
        return (ComparativeGenomics.CalculateBreakpointDistance(g1, g2, map, circular),
            ComparativeGenomics.DetectRearrangements(g1, g2, map, circular).ToList());
    }

    // Published example (BMC Bioinformatics 10:120, "The breakpoint distance"): (1 2 3 4 5) against
    // five one-gene linear chromosomes has distance n - a - e/2 = 5 - 0 - 2/2 = 4.
    [Test]
    public void CalculateBreakpointDistance_TannierPublishedExample_IsFour()
    {
        var (distance, events) = Compare("x:1 2 3 4 5", "a:1;b:2;c:3;d:4;e:5");

        Assert.Multiple(() =>
        {
            Assert.That(distance, Is.EqualTo(4.0));
            Assert.That(events, Has.Count.EqualTo(4));
            // Four chromosome cuts: each adjacency becomes two telomeres of two chromosomes.
            Assert.That(events.Select(e => e.Type),
                Is.All.EqualTo(ComparativeGenomics.RearrangementType.Fission));
        });
    }

    // Hunter permutation under n - a - e/2: only {4,5} is a common adjacency, no common telomere
    // => 6 - 1 - 0 = 5 (the fixed-end permutation count b is 6).
    [Test]
    public void CalculateBreakpointDistance_HunterPermutation_IsFive()
    {
        var (distance, events) = Compare("x:-2 -3 1 6 -5 -4", "y:1 2 3 4 5 6");

        Assert.Multiple(() =>
        {
            Assert.That(distance, Is.EqualTo(5.0));
            Assert.That(events, Has.Count.EqualTo(6));
        });
    }

    // Chromosomes are unordered and unoriented: listing them in another order or reading one from
    // the other end changes nothing.
    [Test]
    public void DetectRearrangements_SameKaryotypeOtherChromosomeOrderAndReading_NoEvents()
    {
        var (distance, events) = Compare("b:3 4 5;a:-2 -1", "a:1 2;b:3 4 5");

        Assert.Multiple(() =>
        {
            Assert.That(events, Is.Empty);
            Assert.That(distance, Is.Zero);
        });
    }

    [Test]
    public void DetectRearrangements_ReciprocalTranslocation_TwoTranslocationBreakpoints()
    {
        var (distance, events) = Compare("a:1 4;b:3 2", "a:1 2;b:3 4");

        Assert.Multiple(() =>
        {
            Assert.That(distance, Is.EqualTo(2.0));
            Assert.That(events.Select(e => e.TargetPosition), Is.EqualTo(new[] { "h1_h|h4_t", "h3_h|h2_t" }));
            Assert.That(events.Select(e => e.Type),
                Is.All.EqualTo(ComparativeGenomics.RearrangementType.Translocation));
            Assert.That(events.Select(e => e.GenomeId), Is.EqualTo(new[] { "a", "b" }));
            Assert.That(events.Select(e => e.Position), Is.EqualTo(new[] { 100, 300 }));
            Assert.That(events.Select(ComparativeGenomics.ClassifyRearrangement),
                Is.EqualTo(events.Select(e => e.Type)));
        });
    }

    // Fusion/fission count as one breakpoint (g = psi = 0 in the paper), in either direction. DCJ on telomeres
    // (Bergeron, Mixtacki & Stoye): two telomeres -> adjacency is a fusion, its inverse a fission.
    [TestCase("x:1 2 3 4", "a:1 2;b:3 4", 1, ComparativeGenomics.RearrangementType.Fission)]
    [TestCase("a:1 2;b:3 4", "x:1 2 3 4", 2, ComparativeGenomics.RearrangementType.Fusion)]
    [TestCase("x:1 2 3 4", "a:1 2;b:-4 -3", 1, ComparativeGenomics.RearrangementType.Fission)]
    [TestCase("a:1 2;b:3 4", "x:1 2 -4 -3", 2, ComparativeGenomics.RearrangementType.Fusion)]
    [TestCase("a:1;b:2", "x:-2 1", 2, ComparativeGenomics.RearrangementType.Fusion)]
    public void DetectRearrangements_FusionFission_DistanceOne(
        string genome1, string genome2, int expectedEvents, ComparativeGenomics.RearrangementType expected)
    {
        var (distance, events) = Compare(genome1, genome2);

        Assert.Multiple(() =>
        {
            Assert.That(distance, Is.EqualTo(1.0));
            Assert.That(events, Has.Count.EqualTo(expectedEvents));
            Assert.That(events.Select(e => e.Type), Is.All.EqualTo(expected));
            Assert.That(events.Select(ComparativeGenomics.ClassifyRearrangement), Is.All.EqualTo(expected));
        });
    }

    // Circularization and linearization are not fusions/fissions: both telomeres lie on one chromosome.
    [Test]
    public void DetectRearrangements_Circularization_IsNotFusionOrFission()
    {
        var circularized = Compare("x:1 2 3", "y:1 2 3", "y");
        var linearized = Compare("x:1 2 3", "y:1 2 3", "x");

        Assert.Multiple(() =>
        {
            Assert.That(circularized.Distance, Is.EqualTo(1.0));
            Assert.That(linearized.Distance, Is.EqualTo(1.0));
            Assert.That(circularized.Events.Concat(linearized.Events).Select(e => e.Type),
                Has.None.EqualTo(ComparativeGenomics.RearrangementType.Fusion)
                    .And.None.EqualTo(ComparativeGenomics.RearrangementType.Fission));
        });
    }

    // Inversion of a chromosome end: one adjacency (weight 1) and one telomere (weight 1/2) change.
    [Test]
    public void DetectRearrangements_TerminalInversionInMultichromosomalGenome_Inversion()
    {
        var (distance, events) = Compare("a:-2 -1 3 4;b:5", "a:1 2 3 4;b:5");

        Assert.Multiple(() =>
        {
            Assert.That(distance, Is.EqualTo(1.5));
            Assert.That(events.Select(e => e.TargetPosition), Is.EqualTo(new[] { "h2_h|telomere", "h1_t|h3_t" }));
            Assert.That(events.Select(e => e.Type),
                Is.All.EqualTo(ComparativeGenomics.RearrangementType.Inversion));
        });
    }

    // A circular chromosome has no start: a rotation is the same genome; linear framing reports 3.
    [Test]
    public void DetectRearrangements_CircularRotation_NoBreakpoints()
    {
        var circular = Compare("x:3 4 5 1 2", "y:1 2 3 4 5", "x", "y");
        var linear = Compare("x:3 4 5 1 2", "y:1 2 3 4 5");

        Assert.Multiple(() =>
        {
            Assert.That(circular.Events, Is.Empty);
            Assert.That(circular.Distance, Is.Zero);
            Assert.That(linear.Events, Has.Count.EqualTo(3));
        });
    }

    [Test]
    public void DetectRearrangements_CircularInversion_TwoInversionBreakpoints()
    {
        var (distance, events) = Compare("x:1 -3 -2 4", "y:1 2 3 4", "x", "y");

        Assert.Multiple(() =>
        {
            Assert.That(distance, Is.EqualTo(2.0));
            Assert.That(events, Has.Count.EqualTo(2));
            Assert.That(events.Select(e => e.Type),
                Is.All.EqualTo(ComparativeGenomics.RearrangementType.Inversion));
        });
    }

    #endregion

    #region Unshared gene segments (Braga, Willing & Stoye 2010: labels of the G-adjacencies)

    // Markers 1..9 are common; letters occur in one genome only.
    private static List<ComparativeGenomics.RearrangementEvent> Segments(
        string genome1, string genome2, params string[] circular)
    {
        var g1 = Karyotype("g", genome1);
        var g2 = Karyotype("h", genome2);
        var ids2 = g2.Select(g => g.Id).ToHashSet();
        var map = g1.Where(g => ids2.Contains("h" + g.Id[1..])).ToDictionary(g => g.Id, g => "h" + g.Id[1..]);
        return ComparativeGenomics.FindUnsharedGeneSegments(g1, g2, map, circular).ToList();
    }

    // Braga et al. Fig. 1 / text: genome A = {oaexco, odybo, ozwo}, common set {a..e} = {1..5}. Its labelled
    // G-adjacencies are e(x)c, d(y)b and the whole chromosome o(zw)o; A holds x, y, z, w only.
    [Test]
    public void FindUnsharedGeneSegments_BragaFigureGenome_ThreeDeletions()
    {
        var events = Segments("p:1 5 x 3;q:4 y 2;r:z w", "s:1 2 3 4 5");

        Assert.Multiple(() =>
        {
            Assert.That(events.Select(e => e.Type), Is.All.EqualTo(ComparativeGenomics.RearrangementType.Deletion));
            Assert.That(events.Select(e => (e.GenomeId, e.Position, e.Length)),
                Is.EqualTo(new[] { ("p", 200, 1), ("q", 500, 1), ("r", 700, 2) }));
            Assert.That(events.Select(e => e.TargetPosition),
                Is.EqualTo(new[] { "h5_h|h3_t", "h4_h|h2_t", "telomere|telomere" }));
        });
    }

    [Test]
    public void FindUnsharedGeneSegments_RunsAtChromosomeEndsAndInsertions()
    {
        var events = Segments("x:a b 1 2 c", "y:1 d e -2 f");

        Assert.Multiple(() =>
        {
            Assert.That(events.Select(e => (e.Type, e.GenomeId, e.Position, e.Length, e.TargetPosition)), Is.EqualTo(new[]
            {
                (ComparativeGenomics.RearrangementType.Deletion, "x", 0, 2, "telomere|h1_t"),
                (ComparativeGenomics.RearrangementType.Deletion, "x", 400, 1, "h2_h|telomere"),
                (ComparativeGenomics.RearrangementType.Insertion, "y", 100, 2, "h1_h|h2_h"),
                (ComparativeGenomics.RearrangementType.Insertion, "y", 400, 1, "h2_t|telomere"),
            }));
        });
    }

    // On a circle the run continues from the last gene to the first; a circle without markers is one segment.
    [Test]
    public void FindUnsharedGeneSegments_CircularChromosome_RunWrapsAround()
    {
        var events = Segments("x:a 1 2 b c;z:d e", "y:1 2", "x", "z");

        Assert.Multiple(() =>
        {
            Assert.That(events.Select(e => (e.Position, e.Length, e.TargetPosition)),
                Is.EqualTo(new (int, int, string?)[] { (300, 3, "h2_h|h1_t"), (500, 2, null) }));
        });
    }

    [Test]
    public void FindUnsharedGeneSegments_SameGeneContent_NoEvents()
        => Assert.That(Segments("x:1 2 3", "y:-3 1;z:2"), Is.Empty);

    [Test]
    public void FindUnsharedGeneSegments_InvalidInput_Throws()
    {
        var genome = new List<ComparativeGenomics.Gene> { G1(0, '+'), G1(1, '+') };
        var manyToOne = new Dictionary<string, string> { ["g0"] = "h0", ["g1"] = "h0" };

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(
                () => ComparativeGenomics.FindUnsharedGeneSegments(null!, genome, manyToOne));
            Assert.Throws<ArgumentException>(
                () => ComparativeGenomics.FindUnsharedGeneSegments(genome, Genome2Ref(1), manyToOne).ToList());
        });
    }

    #endregion

    #region Permutation model preconditions

    // Permutation model: every marker is present exactly once in each genome.
    [Test]
    public void DetectRearrangements_ManyToOneAnchors_Throws()
    {
        var genome1 = new List<ComparativeGenomics.Gene> { G1(0, '+'), G1(1, '+'), G1(2, '+') };
        var genome2 = Genome2Ref(2);
        var map = new Dictionary<string, string> { ["g0"] = "h0", ["g1"] = "h0", ["g2"] = "h1" };

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(
                () => ComparativeGenomics.DetectRearrangements(genome1, genome2, map).ToList());
            Assert.Throws<ArgumentException>(
                () => ComparativeGenomics.CalculateBreakpointDistance(genome1, genome2, map));
        });
    }

    #endregion
}
