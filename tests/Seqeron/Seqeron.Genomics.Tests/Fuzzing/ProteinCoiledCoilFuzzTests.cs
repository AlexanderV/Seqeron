using static Seqeron.Genomics.Analysis.ProteinMotifFinder;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for PROTMOTIF-CC-001, coiled-coil prediction with COILS (<see cref="PredictCoiledCoils(string, int, double)"/>
/// and <see cref="PredictCoiledCoilProfile"/>). Checklist: docs/checklists/03_FUZZING.md, row 163.
/// Strategies: BE (empty, one residue, one residue short of a window, unsupported windows) and MC (letters outside the
/// 20 amino acids, random text). Contract: docs/algorithms/ProteinMotif/Coiled_Coil_Prediction.md §2.4 and §6.1.
/// </summary>
[TestFixture]
[Category("Fuzzing")]
public class ProteinCoiledCoilFuzzTests
{
    private const string StandardAminoAcids = "ACDEFGHIKLMNPQRSTVWY";

    private static readonly int[] Windows = [14, 21, 28];

    private static string RandomText(string alphabet, int length, int seed)
    {
        var rng = new Random(seed);
        return string.Create(length, rng, (span, r) =>
        {
            for (int i = 0; i < span.Length; i++)
                span[i] = alphabet[r.Next(alphabet.Length)];
        });
    }

    private static IEnumerable<CoiledCoilOptions> AllSettings() =>
        from matrix in Enum.GetValues<CoiledCoilMatrix>()
        from window in Windows
        from weighted in new[] { false, true }
        from allRegisters in new[] { false, true }
        select new CoiledCoilOptions
        {
            Matrix = matrix, WindowSize = window, WeightCorePositions = weighted, ScoreAllRegisters = allRegisters,
        };

    /// <summary>Profile values in range, only standard residues scored, regions = maximal runs of scored residues with P ≥ threshold.</summary>
    private static void AssertContract(string sequence, CoiledCoilOptions options)
    {
        var profile = PredictCoiledCoilProfile(sequence, options);
        var regions = PredictCoiledCoils(sequence, options).ToList();

        profile.Should().HaveCount(sequence.Length);
        bool[] coil = new bool[sequence.Length];
        for (int i = 0; i < sequence.Length; i++)
        {
            var residue = profile[i];
            residue.Position.Should().Be(i);
            residue.Probability.Should().BeInRange(0, 1);
            double.IsFinite(residue.Score).Should().BeTrue();

            bool scored = sequence.Length >= options.WindowSize
                && StandardAminoAcids.Contains(char.ToUpperInvariant(sequence[i]));
            (residue.Score > 0).Should().Be(scored);
            (residue.HeptadPosition is >= 'a' and <= 'g').Should().Be(scored);
            coil[i] = scored && residue.Probability >= options.Threshold;
        }

        bool[] covered = new bool[sequence.Length];
        int previousEnd = -2;
        foreach (var (start, end, score) in regions)
        {
            start.Should().BeGreaterThan(previousEnd + 1, "runs are maximal, so regions neither overlap nor touch");
            end.Should().BeInRange(start, sequence.Length - 1);
            score.Should().Be(profile.Skip(start).Take(end - start + 1).Max(r => r.Probability));
            Array.Fill(covered, true, start, end - start + 1);
            previousEnd = end;
        }

        covered.Should().Equal(coil);
    }

    [Test]
    public void PredictCoiledCoils_EmptyOrNullSequence_NoRegionsNoThrow()
    {
        foreach (string? sequence in new[] { "", null })
        foreach (int window in Windows)
        {
            PredictCoiledCoils(sequence!, window, 0.0).Should().BeEmpty();
            PredictCoiledCoilProfile(sequence!, new CoiledCoilOptions { WindowSize = window }).Should().BeEmpty();
        }
    }

    [Test]
    public void PredictCoiledCoils_SingleOrSubWindowLength_NoRegionsNoCrash()
    {
        foreach (int window in Windows)
        for (int length = 1; length < window; length++)
            PredictCoiledCoils(new string('E', length), window, 0.0).Should().BeEmpty("there is no complete window");
    }

    [Test]
    public void PredictCoiledCoils_UnsupportedWindow_ThrowsDocumentedException()
    {
        foreach (int window in new[] { int.MinValue, -1, 0, 1, 7, 13, 15, 27, 29, 56, int.MaxValue })
        foreach (string sequence in new[] { "", "MK", new string('E', 60) })
        {
            var act = () => PredictCoiledCoils(sequence, window);
            act.Should().Throw<ArgumentOutOfRangeException>();
        }
    }

    [Test]
    [CancelAfter(30000)]
    public void PredictCoiledCoils_NonAminoAcidChars_NoFalseRegionNoCrash(CancellationToken token)
    {
        string[] junk =
        [
            new string('1', 40),
            "!@#$%^&*()!@#$%^&*()!@#$%^&*()!@#$%^&*()",
            new string(' ', 20) + new string('\t', 10) + new string('\n', 10),
            string.Concat(Enumerable.Repeat("BZJOU", 8)),
            new string('X', 40),
            new string('\u0130', 40),
        ];

        foreach (string sequence in junk)
        foreach (var options in AllSettings())
        {
            PredictCoiledCoils(sequence, options with { Threshold = 0 }).Should().BeEmpty("no residue has a score");
            AssertContract(sequence, options);
            token.ThrowIfCancellationRequested();
        }
    }

    [Test]
    [CancelAfter(60000)]
    public void PredictCoiledCoils_RandomSequences_KeepTheContractInEverySetting(CancellationToken token)
    {
        const string mixed = StandardAminoAcids + "acdefghiklmnpqrstvwyXBZUOJ*-. 1";
        foreach (int seed in new[] { 11, 53, 211, 2026 })
        foreach (int length in new[] { 1, 13, 14, 27, 28, 60, 250 })
        foreach (string alphabet in new[] { StandardAminoAcids, mixed, "LEKAQ", "LEKAQX" })
        {
            string sequence = RandomText(alphabet, length, seed);
            foreach (var options in AllSettings())
                AssertContract(sequence, options);
            token.ThrowIfCancellationRequested();
        }
    }

    [Test]
    public void PredictCoiledCoils_MixedCaseInput_RecognisedIdenticallyToUppercase()
    {
        const string zipper = "RMKQLEDKVEELLSKNYHLENEVARLKKLVGER";
        string mixed = string.Concat(zipper.Select((c, i) => i % 2 == 0 ? char.ToLowerInvariant(c) : c));

        PredictCoiledCoils(zipper).Should().ContainSingle();
        PredictCoiledCoils(mixed).Should().Equal(PredictCoiledCoils(zipper));
    }

    [Test]
    [CancelAfter(30000)]
    public void PredictCoiledCoils_TitinLengthSequence_Terminates(CancellationToken token)
    {
        string sequence = RandomText(StandardAminoAcids, 35_000, 7);
        PredictCoiledCoilProfile(sequence, new CoiledCoilOptions { ScoreAllRegisters = true }).Should().HaveCount(35_000);
        token.ThrowIfCancellationRequested();
    }
}
