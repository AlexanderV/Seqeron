namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for the Comparative-Genomics area — Average Nucleotide Identity
/// (COMPGEN-ANI-001), the ANIb genome-to-genome relatedness estimator.
///
/// ───────────────────────────────────────────────────────────────────────────
/// What fuzzing verifies
/// ───────────────────────────────────────────────────────────────────────────
/// Fuzzing feeds degenerate, boundary and out-of-domain inputs to a unit and
/// asserts that the code NEVER fails in an undisciplined way: no hang or infinite
/// loop, no state corruption, no nonsense output (NaN / ±Infinity / a value outside
/// the documented range), and no *unhandled* runtime exception
/// (DivideByZeroException on zero fragments, IndexOutOfRangeException when the
/// sequence is shorter than a fragment, OverflowException). Every input must resolve
/// to EITHER a well-defined, theory-correct result, OR a *documented, intentional*
/// validation exception (ArgumentOutOfRangeException). A raw runtime exception, a
/// hang, a NaN, or an ANI outside [0, 1] is a bug, not a passing test.
/// — docs/ADVANCED_TESTING_CHECKLIST.md §8 "Fuzzing".
///
/// ───────────────────────────────────────────────────────────────────────────
/// Unit: COMPGEN-ANI-001 — Average Nucleotide Identity (ANIb)
/// Checklist: docs/checklists/03_FUZZING.md, row 131.
/// Fuzz strategy exercised for THIS unit:
///   • BE = Boundary Exploitation — the degenerate genome boundaries called out in
///          the checklist row: identical genomes, no shared k-mers (no conserved
///          fragment), the empty genome, and the single-base genome.
/// — docs/checklists/03_FUZZING.md §Description (strategy codes).
///
/// ───────────────────────────────────────────────────────────────────────────
/// The ANI contract under test
/// ───────────────────────────────────────────────────────────────────────────
/// ANI (Goris et al. 2007, ANIb) measures whole-genome relatedness as the mean
/// nucleotide identity of the conserved (alignable) fragments. The query genome is
/// cut into consecutive fragments of length L (default 1020; the trailing remainder is
/// its own fragment); each fragment is searched against the reference with BLASTN
/// (both strands, 11-mer seeds, E ≤ 1e-15). A match qualifies iff
/// identities / fragment length &gt; minIdentity (0.30) AND (columns − gaps) / fragment
/// length ≥ minAlignableFraction (0.70); ANI is the mean of identities / columns over
/// the qualifying matches (pyani <c>anib.py</c>).
///
/// Documented validation contract (Average_Nucleotide_Identity.md §3.3):
///   • Null or empty query/reference → returns 0 (NOT an exception), even when
///     fragmentLength is itself degenerate.
///   • fragmentLength ≤ 0 → ArgumentOutOfRangeException.
///   • sequences too short to give a significant hit → 0.
/// Input is case-insensitive.
///
/// The four BE checklist targets map to these documented behaviours:
///   • identical genomes → ANI = 1.0 exactly.
///   • no shared k-mers  → ANI = 0: no seed, no hit.
///   • empty genome      → 0 (the IsNullOrEmpty guard; no DivideByZero on zero fragments).
///   • single base       → 0 (too short to seed at any fragment length).
/// </summary>
[TestFixture]
[Category("Fuzzing")]
public class ComparativeAniFuzzTests
{
    #region Helpers

    /// <summary>Deterministic RNG — seed fixed locally so generated fuzz inputs are reproducible.</summary>
    private static string RandomDna(int length, int seed)
    {
        const string bases = "ACGT";
        var rng = new Random(seed);
        var chars = new char[length];
        for (int i = 0; i < length; i++)
            chars[i] = bases[rng.Next(bases.Length)];
        return new string(chars);
    }

    /// <summary>
    /// A well-formed ANI result is a finite number inside the documented closed range
    /// [0, 1] (Average_Nucleotide_Identity.md §2.4 INV-01, §3.2). NaN, ±Infinity, a
    /// negative value or a value above 1 is undisciplined output, not a passing test.
    /// </summary>
    private static void AssertWellFormedAni(double ani)
    {
        double.IsNaN(ani).Should().BeFalse("ANI must never be NaN (no 0/0 division of an empty fragment set)");
        double.IsInfinity(ani).Should().BeFalse("ANI must never be ±Infinity (ANIb has no log/division transform that can diverge)");
        ani.Should().BeInRange(0.0, 1.0, "ANI is a mean of per-fragment identities, each in [0,1], so the mean stays in [0,1] (INV-01)");
    }

    #endregion

    // ═══════════════════════════════════════════════════════════════════
    //  COMPGEN-ANI-001 — Average Nucleotide Identity : fuzz targets
    // ═══════════════════════════════════════════════════════════════════

    #region COMPGEN-ANI-001 — Average Nucleotide Identity

    #region BE — Boundary: identical genomes (self-identity ceiling)

    /// <summary>
    /// BE: identical genomes are the upper boundary — the canonical self-identity. Every
    /// query fragment is a perfect substring of the reference, so id(fᵢ) = 1 for each and
    /// the mean is exactly 1.0 (INV-02, Average_Nucleotide_Identity.md §2.4). We pin
    /// EXACT equality (not merely ≈ 1): the ceiling must not drift to 0.999 or saturate
    /// above 1.
    /// </summary>
    [Test]
    [CancelAfter(20000)]
    public void CalculateANI_IdenticalGenomes_IsExactlyOne()
    {
        string genome = RandomDna(600, seed: 1311);

        double ani = ComparativeGenomics.CalculateANI(genome, genome, fragmentLength: 100);

        AssertWellFormedAni(ani);
        ani.Should().Be(1.0, "every fragment of a genome is a perfect substring of itself, so each id = 1 and the mean is exactly 1 (INV-02)");
    }

    /// <summary>
    /// BE: identical genomes self-identity must hold at the off-by-one fragmentation edge
    /// where the genome length is an exact multiple of L (no trailing partial) AND where
    /// it is not (the trailing partial fragment is searched as its own fragment). In both cases
    /// every fragment is perfect, so ANI = 1.0.
    /// </summary>
    [Test]
    [CancelAfter(20000)]
    public void CalculateANI_IdenticalGenomes_OneRegardlessOfTrailingPartialFragment()
    {
        // Length 200 = exact 2 × 100 fragments (no tail).
        string exact = RandomDna(200, seed: 4242);
        ComparativeGenomics.CalculateANI(exact, exact, fragmentLength: 100)
            .Should().Be(1.0, "two full perfect fragments → mean 1.0");

        // Length 250 = 2 × 100 full fragments + a 50-base tail fragment.
        string withTail = RandomDna(250, seed: 4243);
        ComparativeGenomics.CalculateANI(withTail, withTail, fragmentLength: 100)
            .Should().Be(1.0, "the two full fragments and the tail are all perfect → 1.0");
    }

    #endregion

    #region BE — Boundary: no shared k-mers (no conserved fragment → ANI floor)

    /// <summary>
    /// BE: two genomes with NO conserved fragment are the lower boundary. We build a
    /// poly-A query and a poly-C reference: every position mismatches, so each fragment's
    /// best identity is 0 &lt; minIdentity (0.30), no fragment qualifies, the qualifying set
    /// is empty, and ANI is reported as 0 (INV-05). The hazard this target probes is the
    /// empty-average DivideByZero — averaging an empty list would be 0/0 = NaN; the
    /// `Count > 0 ? Average() : 0` guard (ComparativeGenomics.cs line 1096) returns a
    /// clean 0 instead. ANIb has NO log transform, so there is no log(0) = −∞ hazard
    /// here. We pin exactly 0 and a finite, in-range result.
    /// </summary>
    [Test]
    [CancelAfter(20000)]
    public void CalculateANI_NoSharedKmers_IsZeroNoDivideByZeroNoNaN()
    {
        string query = new string('A', 500);
        string reference = new string('C', 500);

        double ani = ComparativeGenomics.CalculateANI(query, reference, fragmentLength: 100);

        AssertWellFormedAni(ani);
        ani.Should().Be(0.0, "every fragment mismatches at every base → id = 0 < 0.30 → no qualifying fragment → mean-over-empty-set reported as 0 (INV-05); the Count>0 guard prevents the 0/0 NaN");
    }

    /// <summary>
    /// BE: low-complexity sequence with a quarter of matching positions produces no 11-mer seed, so no
    /// fragment has a hit and ANI = 0.
    /// </summary>
    [Test]
    [CancelAfter(20000)]
    public void CalculateANI_NoSeedableSimilarity_IsZero()
    {
        string reference = new string('A', 400);
        string query = string.Concat(System.Linq.Enumerable.Repeat("ACCC", 100)); // 400 bases

        double ani = ComparativeGenomics.CalculateANI(query, reference, fragmentLength: 100);

        AssertWellFormedAni(ani);
        ani.Should().Be(0.0, "no shared 11-mer → no BLASTN hit");
    }

    #endregion

    #region BE — Boundary: empty genome (validation guard, zero-fragment safety)

    /// <summary>
    /// BE: the empty genome is the degenerate floor of the size axis. The
    /// `string.IsNullOrEmpty` guard (ComparativeGenomics.cs lines 1076–1077) runs FIRST
    /// and returns 0 — there is nothing to fragment, so there can be no DivideByZero on a
    /// zero-fragment average and no out-of-range span. We probe empty/null on EITHER side
    /// and the empty-vs-empty pair, all of which must short-circuit to 0 (INV-05, §6.1).
    /// </summary>
    [Test]
    public void CalculateANI_EmptyOrNullGenome_IsZeroNoThrow()
    {
        string real = RandomDna(200, seed: 99);

        FluentActions.Invoking(() => ComparativeGenomics.CalculateANI("", real, fragmentLength: 100))
            .Should().NotThrow("an empty query short-circuits to 0 before any fragmentation");
        ComparativeGenomics.CalculateANI("", real, fragmentLength: 100)
            .Should().Be(0.0, "empty query → nothing to fragment → 0 (§6.1)");

        ComparativeGenomics.CalculateANI(real, "", fragmentLength: 100)
            .Should().Be(0.0, "empty reference → no fragment can align → 0 (§6.1)");

        ComparativeGenomics.CalculateANI(null!, real, fragmentLength: 100)
            .Should().Be(0.0, "null query is handled by the IsNullOrEmpty guard, not an NRE (§6.1)");
        ComparativeGenomics.CalculateANI(real, null!, fragmentLength: 100)
            .Should().Be(0.0, "null reference is handled by the IsNullOrEmpty guard, not an NRE (§6.1)");

        ComparativeGenomics.CalculateANI("", "", fragmentLength: 100)
            .Should().Be(0.0, "empty vs empty → 0, never a 0/0 NaN");
    }

    /// <summary>
    /// BE: a degenerate fragmentLength ≤ 0 is the boundary of the fragment-size axis and
    /// is the ONE input the contract rejects with an exception (§3.3,
    /// ComparativeGenomics.cs lines 1078–1079) — a non-positive fragment length is
    /// meaningless. We pin that it throws ArgumentOutOfRangeException carrying the
    /// documented "fragmentLength" parameter name, for both 0 and a negative value, so the
    /// floor cannot drift into defining a zero/negative-length fragment (which would make
    /// the loop bound `start + 0 <= length` run forever — a hang).
    /// </summary>
    [Test]
    public void CalculateANI_NonPositiveFragmentLength_ThrowsArgumentOutOfRange()
    {
        string real = RandomDna(50, seed: 7);

        FluentActions.Invoking(() => ComparativeGenomics.CalculateANI(real, real, fragmentLength: 0))
            .Should().Throw<ArgumentOutOfRangeException>("a fragment length of 0 is meaningless and would make the fragmentation loop never advance")
            .Which.ParamName.Should().Be("fragmentLength");

        FluentActions.Invoking(() => ComparativeGenomics.CalculateANI(real, real, fragmentLength: -10))
            .Should().Throw<ArgumentOutOfRangeException>("a negative fragment length is nonsensical; the contract rejects all fragmentLength <= 0")
            .Which.ParamName.Should().Be("fragmentLength");
    }

    /// <summary>
    /// BE: the empty/null short-circuit must WIN over a degenerate fragmentLength. The
    /// IsNullOrEmpty guard runs before the fragmentLength validation (ComparativeGenomics.cs
    /// lines 1076 then 1078), so an empty genome returns 0 even when paired with a
    /// non-positive fragmentLength — it does NOT throw. This pins the documented guard
    /// ORDER so the two boundary cases cannot be reordered into a spurious throw.
    /// </summary>
    [Test]
    public void CalculateANI_EmptyGenome_WinsOverDegenerateFragmentLength()
    {
        ComparativeGenomics.CalculateANI("", "", fragmentLength: 0)
            .Should().Be(0.0, "the empty short-circuit precedes fragmentLength validation, so this returns 0, not a throw");
        ComparativeGenomics.CalculateANI("", "ACGT", fragmentLength: -5)
            .Should().Be(0.0, "empty query wins over the negative fragmentLength (guard order, §3.3)");
    }

    #endregion

    #region BE — Boundary: single base (sequence shorter than the fragment)

    /// <summary>
    /// BE: a single-base genome is the smallest non-empty input and the classic
    /// shorter-than-fragment boundary. With the default fragment length (1020) no
    /// length-1020 window fits a 1-base query, so the fragmentation loop never runs and
    /// ANI = 0 (no qualifying fragment, INV-05; §6.1 "query shorter than fragmentLength →
    /// 0"). The hazard this probes is an IndexOutOfRange / negative-length span on
    /// `query.AsSpan(start, fragmentLength)` — pinning 0 confirms the loop bound
    /// `start + fragmentLength <= query.Length` excludes the window so no over-long span
    /// is ever taken.
    /// </summary>
    [Test]
    public void CalculateANI_SingleBaseGenome_ShorterThanFragment_IsZeroNoIndexOutOfRange()
    {
        FluentActions.Invoking(() => ComparativeGenomics.CalculateANI("A", "ACGTACGT"))
            .Should().NotThrow("a 1-base query shorter than the default 1020 fragment must not take an over-long span");

        double ani = ComparativeGenomics.CalculateANI("A", "ACGTACGT");
        AssertWellFormedAni(ani);
        ani.Should().Be(0.0, "no length-1020 window fits a 1-base query → no fragment → 0 (§6.1)");

        // Single base on BOTH sides, default fragment length → still no fitting window.
        ComparativeGenomics.CalculateANI("A", "A").Should().Be(0.0, "both 1-base, far shorter than the default fragment → 0");
    }

    /// <summary>
    /// BE: at fragmentLength = 1 every base is a fragment. No single base can seed an 11-mer or reach
    /// E ≤ 1e-15, so the result is 0; the minimal span must not fail.
    /// </summary>
    [Test]
    public void CalculateANI_SingleBase_FragmentLengthOne_IsWellFormed()
    {
        foreach (var (query, reference) in new[] { ("A", "A"), ("A", "C"), ("G", "ACGT") })
        {
            double ani = ComparativeGenomics.CalculateANI(query, reference, fragmentLength: 1);
            AssertWellFormedAni(ani);
            ani.Should().Be(0.0, "a 1-base fragment cannot give a significant hit");
        }
    }

    #endregion

    #region Positive sanity — the documented metric on hand-built examples

    /// <summary>
    /// Positive sanity: pins the exact averaging. Four 100-nt fragments; one substitution in the middle
    /// of the last fragment → (1 + 1 + 1 + 0.99) / 4.
    /// </summary>
    [Test]
    public void CalculateANI_WorkedExample_MatchesDocumentedValuesExactly()
    {
        string genome = RandomDna(400, seed: 71);
        char[] changed = genome.ToCharArray();
        changed[350] = changed[350] == 'A' ? 'C' : 'A';

        double identical = ComparativeGenomics.CalculateANI(genome, genome, fragmentLength: 100);
        AssertWellFormedAni(identical);
        identical.Should().Be(1.0, "four perfect fragments → mean identity 1.0");

        double oneSubstitution = ComparativeGenomics.CalculateANI(new string(changed), genome, fragmentLength: 100);
        AssertWellFormedAni(oneSubstitution);
        oneSubstitution.Should().BeApproximately(0.9975, 1e-12, "(1 + 1 + 1 + 99/100) / 4");
    }

    /// <summary>
    /// Positive sanity — the documented similarity gradient. A closely-related genome
    /// (a few scattered substitutions) yields a HIGH ANI strictly below 1.0; an unrelated
    /// genome (no conserved fragment) yields 0; the identical genome yields exactly 1.0.
    /// This pins that ANI orders by divergence as the theory requires (more mutations →
    /// lower ANI), the core business meaning of the metric.
    /// </summary>
    [Test]
    [CancelAfter(20000)]
    public void CalculateANI_OrdersByDivergence_HighForRelatedZeroForUnrelated()
    {
        string reference = RandomDna(400, seed: 20260620);
        char[] mutated = reference.ToCharArray();
        // Introduce a handful of substitutions (~3 %) spread across the genome.
        var rng = new Random(555);
        for (int i = 0; i < 12; i++)
        {
            int pos = rng.Next(reference.Length);
            char cur = mutated[pos];
            char repl = cur == 'A' ? 'C' : 'A';
            mutated[pos] = repl;
        }
        string related = new string(mutated);

        double aniIdentical = ComparativeGenomics.CalculateANI(reference, reference, fragmentLength: 100);
        double aniRelated = ComparativeGenomics.CalculateANI(related, reference, fragmentLength: 100);
        double aniUnrelated = ComparativeGenomics.CalculateANI(new string('A', 400), new string('C', 400), fragmentLength: 100);

        AssertWellFormedAni(aniIdentical);
        AssertWellFormedAni(aniRelated);
        AssertWellFormedAni(aniUnrelated);

        aniIdentical.Should().Be(1.0, "identical → exactly 1.0 (INV-02)");
        aniRelated.Should().BeGreaterThan(0.90, "a genome with only ~3 % divergence is highly related → high ANI");
        aniRelated.Should().BeLessThan(1.0, "a divergent genome is NOT identical → ANI strictly below 1.0");
        aniUnrelated.Should().Be(0.0, "no conserved fragment → 0 (INV-05)");
        aniRelated.Should().BeGreaterThan(aniUnrelated, "more conserved sequence must yield a higher ANI than no conservation");
    }

    /// <summary>
    /// Positive sanity — case-insensitivity (§3.3). Lowercase input is uppercased before
    /// comparison, so a lowercase genome compared against its uppercase twin is still a
    /// perfect self-identity (ANI 1.0). Pinning this guards the documented ToUpperInvariant
    /// normalization from silently treating case as divergence.
    /// </summary>
    [Test]
    public void CalculateANI_LowercaseInput_IsUppercasedBeforeComparison()
    {
        string genome = RandomDna(200, seed: 31337);

        double ani = ComparativeGenomics.CalculateANI(genome.ToLowerInvariant(), genome, fragmentLength: 50);

        AssertWellFormedAni(ani);
        ani.Should().Be(1.0, "case is normalized via ToUpperInvariant, so a lowercase genome is identical to its uppercase twin (§3.3)");
    }

    /// <summary>
    /// Fuzz sweep — across many random genomes, fragment lengths and divergence levels,
    /// CalculateANI must ALWAYS return a finite, in-range [0,1] value and never throw.
    /// This is the broad undisciplined-failure net behind the targeted boundary tests.
    /// </summary>
    [Test]
    [CancelAfter(60000)]
    public void CalculateANI_RandomGenomes_AlwaysFiniteAndInRange()
    {
        for (int seed = 0; seed < 40; seed++)
        {
            var rng = new Random(seed);
            int len = rng.Next(1, 300);
            string query = RandomDna(len, seed * 7 + 1);
            string reference = RandomDna(rng.Next(1, 300), seed * 7 + 2);
            int fragLen = rng.Next(1, 60);

            double ani = 0;
            FluentActions.Invoking(() => ani = ComparativeGenomics.CalculateANI(query, reference, fragmentLength: fragLen))
                .Should().NotThrow($"random genomes must never crash ANI (seed {seed}, fragLen {fragLen})");

            AssertWellFormedAni(ani);
        }
    }

    #endregion

    #endregion
}
