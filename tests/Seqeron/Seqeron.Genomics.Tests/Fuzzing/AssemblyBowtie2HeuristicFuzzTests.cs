using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for the Bowtie 2 heuristic read search and paired-end layer (ASSEMBLY-COVER-001, R4-WP10): degenerate references and reads
/// (poly-A, reads longer than the reference, one-base reads, IUPAC and lower-case characters, N runs) must resolve to a well-formed alignment
/// (CIGAR consumes the read and the reference span, score within [min score, 0], MAPQ in [0, 42], inside the reference) or to null / a
/// documented argument exception, never to a raw exception or a hang.
/// </summary>
[TestFixture]
public class AssemblyBowtie2HeuristicFuzzTests
{
    private static readonly SequenceAssembler.ReadPlacementOptions Heuristic = new() { Heuristic = new SequenceAssembler.Bowtie2SearchOptions() };
    private static readonly Regex CigarOp = new(@"(\d+)([MID])", RegexOptions.Compiled);

    private static string Random(Random rng, int n, string alphabet) => new(Enumerable.Range(0, n).Select(_ => alphabet[rng.Next(alphabet.Length)]).ToArray());

    private static void AssertWellFormed(SequenceAssembler.ReadAlignment a, int readLength, int referenceLength)
    {
        int readCols = 0, refCols = 0;
        foreach (Match m in CigarOp.Matches(a.Cigar))
        {
            int n = int.Parse(m.Groups[1].Value);
            if (m.Groups[2].Value is "M" or "I") readCols += n;
            if (m.Groups[2].Value is "M" or "D") refCols += n;
        }

        Assert.That(readCols, Is.EqualTo(readLength), a.Cigar);
        Assert.That(a.ReferenceEnd - a.Position, Is.EqualTo(refCols), a.Cigar);
        Assert.That(a.Position, Is.GreaterThanOrEqualTo(0));
        Assert.That(a.ReferenceEnd, Is.LessThanOrEqualTo(referenceLength));
        Assert.That(a.Score, Is.InRange(SequenceAssembler.BowtieMinScore(readLength), 0));
        Assert.That(a.Mapq, Is.InRange(0, 42));
    }

    [Test]
    public void AlignRead_Heuristic_RandomAndDegenerateInputs_AreWellFormed()
    {
        var rng = new Random(2026);
        for (int i = 0; i < 400; i++)
        {
            string alphabet = rng.Next(5) switch { 0 => "A", 1 => "AC", 2 => "ACGT", 3 => "ACGTN", _ => "ACGTacgtRYN" };
            string reference = Random(rng, rng.Next(1, 400), alphabet);
            int readLength = rng.Next(1, 90);
            string read = rng.Next(3) == 0 && reference.Length >= readLength
                ? reference.Substring(rng.Next(reference.Length - readLength + 1), readLength)
                : Random(rng, readLength, alphabet);
            SequenceAssembler.ReadAlignment? a = null;
            Assert.DoesNotThrow(() => a = SequenceAssembler.AlignRead(reference, read, Heuristic, rng.Next(2) == 0, null, 33, "fz" + i), $"case {i}");
            if (a is { } x) AssertWellFormed(x, readLength, reference.Length);
        }
    }

    [Test]
    public void AlignReadPair_Heuristic_RandomAndDegenerateInputs_AreWellFormed()
    {
        var rng = new Random(77);
        for (int i = 0; i < 150; i++)
        {
            string reference = Random(rng, rng.Next(20, 1200), rng.Next(4) == 0 ? "AC" : "ACGT");
            string r1 = Random(rng, rng.Next(1, 70), "ACGTN"), r2 = Random(rng, rng.Next(1, 70), "ACGT");
            if (rng.Next(2) == 0 && reference.Length > 200)
            {
                int s = rng.Next(reference.Length - 150);
                r1 = reference.Substring(s, 40);
                r2 = new string(reference.Substring(s + 100, 40).Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => 'N' }).ToArray());
            }

            SequenceAssembler.PairAlignment? p = null;
            Assert.DoesNotThrow(() => p = SequenceAssembler.AlignReadPair(reference, r1, r2, Heuristic, null, "q" + i + "/1", "q" + i + "/2"), $"case {i}");
            if (p is null) continue;
            foreach (var (m, len) in new[] { (p.Mate1, r1.Length), (p.Mate2, r2.Length) })
            {
                if (m is not { } mm) continue;
                Assert.That(mm.Position, Is.GreaterThanOrEqualTo(0));
                Assert.That(mm.ReferenceEnd, Is.LessThanOrEqualTo(reference.Length));
                Assert.That(mm.Mapq, Is.InRange(0, 42));
                Assert.That(mm.Score, Is.LessThanOrEqualTo(0));
                Assert.That(len, Is.GreaterThan(0));
            }

            if (p.Kind == SequenceAssembler.PairAlignmentKind.Concordant)
                Assert.That(p.Mate1!.Value.TemplateLength, Is.EqualTo(-p.Mate2!.Value.TemplateLength).Or.EqualTo(p.Mate2.Value.TemplateLength));
        }
    }

    [Test]
    public void Heuristic_ExtremeOptions_ResolveWithoutHang()
    {
        var rng = new Random(5);
        string reference = Random(rng, 600, "ACGT") + new string('A', 200);
        string read = reference.Substring(100, 50);
        foreach (var o in new[]
        {
            new SequenceAssembler.Bowtie2SearchOptions { FailStreak = 1, Rounds = 1, MaxAlignments = 1 },
            new SequenceAssembler.Bowtie2SearchOptions { SeedLength = 1, MaxIterations = 3, MaxDynamicPrograms = 1 },
            new SequenceAssembler.Bowtie2SearchOptions { SeedLength = 32, MaxHalf = 0, Tighten = 0 },
            new SequenceAssembler.Bowtie2SearchOptions { Rounds = 5, SeedBoostThreshold = 0, Tighten = 1 },
        })
            Assert.DoesNotThrow(() => SequenceAssembler.AlignRead(reference, read, new SequenceAssembler.ReadPlacementOptions { Heuristic = o }, true, null, 33, "e"));
        Assert.DoesNotThrow(() => SequenceAssembler.AlignRead(reference, new string('A', 80), Heuristic, true, null, 33, "polyA"));
    }
}
