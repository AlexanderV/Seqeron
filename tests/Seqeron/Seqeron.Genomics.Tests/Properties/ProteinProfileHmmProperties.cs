using System.Globalization;
using Seqeron.Genomics.Tests.Helpers;
using HMM = Seqeron.Genomics.Analysis.Plan7ProfileHmm;

namespace Seqeron.Genomics.Tests.Properties;

/// <summary>
/// PROTMOTIF-HMM-001 — structural invariants of <see cref="HMM.AlignSequence"/> (HMMER <c>hmmalign</c>),
/// <see cref="HMM.FindDomainHits"/> / <see cref="HMM.SearchSequence"/> and the bundled-profile (hmmscan-like) facade,
/// on seeded random sequences with planted bundled domains. The numbers themselves are locked against HMMER 3.4 in the
/// unit tests; these invariants follow from the definitions of the trace and of the domain envelope.
/// </summary>
[TestFixture]
[Category("Property")]
[Category("Analysis")]
public class ProteinProfileHmmProperties
{
    private const string AminoAcids = "ACDEFGHIKLMNPQRSTVWY";

    // Human SRC (P12931) SH3 and a PDZ-bearing sequence from the hmmalign unit oracle.
    private const string Sh3 = "GVTTFVALYDYESRTETDLSFKKGERLQIVNNTEGDWWLAHSLSTGQTGYIPSNYVAPS";
    private const string Pdz = "NNYRFWSWFEVSLEKTGRRDLGFSLKGGSDCIDKWIFVSPGFLIEVVPGGIAWAGGLKAHDPILERLVTFEAVQWAPGSKF";

    private static readonly string[] Accessions = ["PF00018", "PF00595", "PF00400"];

    private static HMM Profile(string accession) => ProteinMotifFinder.GetBundledDomainProfile(accession);

    private static string Random(Random random, int length) =>
        new(Enumerable.Range(0, length).Select(_ => AminoAcids[random.Next(AminoAcids.Length)]).ToArray());

    /// <summary>Random flanks around zero to two (mutated, possibly truncated) domain copies.</summary>
    internal static IEnumerable<string> PlantedSequences(int seed, int count)
    {
        var random = new Random(seed);
        for (int n = 0; n < count; n++)
        {
            var text = new System.Text.StringBuilder(Random(random, random.Next(0, 40)));
            for (int copy = random.Next(0, 3); copy > 0; copy--)
            {
                string domain = random.Next(2) == 0 ? Sh3 : Pdz;
                int from = random.Next(0, 10), to = domain.Length - random.Next(0, 10);
                foreach (char c in domain[from..to])
                    text.Append(random.Next(12) == 0 ? AminoAcids[random.Next(20)] : c);
                text.Append(Random(random, random.Next(0, 30)));
            }

            yield return text.Length == 0 ? "M" : text.ToString();
        }
    }

    private static void AssertPath(
        string sequence, int alignmentStart, int alignmentEnd, int hmmFrom, int hmmTo, string states, string target, int length)
    {
        Assert.That(states, Does.Match("^M(.*M)?$"), "first and last column are match states");
        Assert.That(target, Has.Length.EqualTo(states.Length));
        Assert.That(states.Count(c => c != 'D'), Is.EqualTo(alignmentEnd - alignmentStart + 1), "M+I = residues");
        Assert.That(states.Count(c => c != 'I'), Is.EqualTo(hmmTo - hmmFrom + 1), "M+D = model positions");
        Assert.That(hmmFrom, Is.InRange(1, length));
        Assert.That(hmmTo, Is.InRange(hmmFrom, length));
        Assert.That(string.Concat(target.Where(c => c != '-')).ToUpperInvariant(),
            Is.EqualTo(sequence[(alignmentStart - 1)..alignmentEnd].ToUpperInvariant()));
        for (int i = 0; i < states.Length; i++)
        {
            Assert.That(states[i] switch
            {
                'M' => char.IsUpper(target[i]),
                'I' => char.IsLower(target[i]) || target[i] == '*',
                _ => target[i] == '-',
            }, Is.True, $"column {i}");
        }
    }

    [TestCaseSource(nameof(Accessions))]
    public void AlignSequence_RandomSequences_TraceIsConsistent(string accession)
    {
        HMM hmm = Profile(accession);
        foreach (string sequence in PlantedSequences(1401, 40))
        {
            var a = hmm.AlignSequence(sequence)!;
            Assert.That(a, Is.Not.Null, sequence);
            AssertPath(sequence, a.AlignmentStart, a.AlignmentEnd, a.HmmFrom, a.HmmTo, a.StatePath, a.AlignedTarget, hmm.Length);
            Assert.That(a.PosteriorProbabilities, Has.Length.EqualTo(a.StatePath.Length));
            Assert.That(a.PosteriorProbabilities, Does.Match("^[0-9*.]+$"));
            Assert.That(a.PosteriorProbabilities.Select(c => c == '.'), Is.EqualTo(a.StatePath.Select(c => c == 'D')));

            // MatchColumns: the M residues at their model positions, gaps everywhere else.
            var expected = Enumerable.Repeat('-', hmm.Length).ToArray();
            for (int i = 0, k = a.HmmFrom; i < a.StatePath.Length; i++)
            {
                if (a.StatePath[i] == 'M') expected[k - 1] = a.AlignedTarget[i];
                if (a.StatePath[i] != 'I') k++;
            }

            Assert.That(a.MatchColumns, Is.EqualTo(new string(expected)));
            Assert.That(hmm.AlignSequence(sequence.ToLowerInvariant()), Is.EqualTo(a), "case-insensitive");
        }
    }

    [Test]
    public void AlignSequence_HostileInput_NeverThrowsAndNullOnlyWithoutAPath()
    {
        HMM hmm = Profile("PF00018");
        var random = new Random(1402);
        const string alphabet = "ACDEFGHIKLMNPQRSTVWYBJZXOUbjzxou*-. 1é\0";

        Assert.That(hmm.AlignSequence(""), Is.Null);
        Assert.That(hmm.AlignSequence("*"), Is.Null);
        Assert.That(hmm.AlignSequence("******"), Is.Null);
        Assert.Throws<ArgumentNullException>(() => hmm.AlignSequence(null!));
        for (int n = 0; n < 200; n++)
        {
            string sequence = new(Enumerable.Range(0, random.Next(1, 80)).Select(_ => alphabet[random.Next(alphabet.Length)]).ToArray());
            var a = hmm.AlignSequence(sequence);
            if (a is null) continue;
            Assert.That(a.MatchColumns, Has.Length.EqualTo(hmm.Length));
            Assert.That(a.AlignmentStart, Is.InRange(1, sequence.Length));
            Assert.That(a.AlignmentEnd, Is.InRange(a.AlignmentStart, sequence.Length));
        }
    }

    [TestCaseSource(nameof(Accessions))]
    public void SearchSequence_DomainsLieInTheirEnvelopes_AndEqualFindDomains(string accession)
    {
        HMM hmm = Profile(accession);
        foreach (string sequence in PlantedSequences(1403, 40))
        {
            var envelopes = hmm.FindDomains(sequence);
            var hits = hmm.FindDomainHits(sequence);
            Assert.That(hits.Select(h => h.Envelope), Is.EqualTo(envelopes), "documented: envelopes, scores and E-values are those of FindDomains");

            var sequenceHit = hmm.SearchSequence(sequence);
            Assert.That(sequenceHit is null, Is.EqualTo(envelopes.Count == 0), "null exactly when no domain is defined");
            foreach (var h in hits)
            {
                var e = h.Envelope;
                Assert.That(e.EnvelopeStart, Is.InRange(1, sequence.Length));
                Assert.That(e.EnvelopeEnd, Is.InRange(e.EnvelopeStart, sequence.Length));
                Assert.That(h.AlignmentStart, Is.InRange(e.EnvelopeStart, e.EnvelopeEnd));
                Assert.That(h.AlignmentEnd, Is.InRange(h.AlignmentStart, e.EnvelopeEnd));
                AssertPath(sequence, h.AlignmentStart, h.AlignmentEnd, h.HmmFrom, h.HmmTo, h.StatePath, h.AlignedTarget, hmm.Length);
            }
        }
    }

    [Test]
    public void FindDomainHitsByHmm_ThresholdAndDatabaseSize_Invariants()
    {
        foreach (string sequence in PlantedSequences(1404, 20))
        {
            var one = ProteinMotifFinder.FindDomainHitsByHmm(sequence).ToList();
            var thousand = ProteinMotifFinder.FindDomainHitsByHmm(sequence, 1000).ToList();
            // --cut_ga reports by score: Z only rescales the E-values.
            Assert.That(thousand.Select(h => (h.Accession, h.Start, h.End, h.Score)), Is.EqualTo(one.Select(h => (h.Accession, h.Start, h.End, h.Score))));
            for (int i = 0; i < one.Count; i++)
                Assert.That(thousand[i].EValue, Is.EqualTo(1000 * one[i].EValue).Within(1e-9).Percent);

            var low = ProteinMotifFinder.FindDomainHitsByHmm(sequence, 1, 0.0).ToList();
            var high = ProteinMotifFinder.FindDomainHitsByHmm(sequence, 1, 30.0).ToList();
            Assert.That(high, Is.SubsetOf(low));
            Assert.That(high.All(h => h.Score >= 30.0f), Is.True);
            foreach (var h in low)
            {
                Assert.That(h.Start, Is.InRange(0, sequence.Length - 1));
                Assert.That(h.End, Is.InRange(h.Start, sequence.Length - 1));
            }
        }
    }

    [TestCase(double.NaN)]
    [TestCase(-1.0)]
    [TestCase(double.NegativeInfinity)]
    public void DomainFacade_InvalidDatabaseSize_ThrowsAtCallTime(double z)
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => ProteinMotifFinder.FindDomainHitsByHmm(Sh3, z));
        Assert.Throws<ArgumentOutOfRangeException>(() => ProteinMotifFinder.FindDomainHitsByHmm(Sh3, z, 10));
        Assert.Throws<ArgumentOutOfRangeException>(() => ProteinMotifFinder.ScoreDomainHmmEValue(Sh3, "PF00018", z));
        Assert.Throws<ArgumentOutOfRangeException>(() => HMM.EValue(0.5, z));
    }

    [Test]
    public void DomainFacade_NaNThresholds_ThrowAtCallTime()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => ProteinMotifFinder.FindDomainsByHmm(Sh3, double.NaN));
        Assert.Throws<ArgumentOutOfRangeException>(() => ProteinMotifFinder.FindDomainHitsByHmm(Sh3, 1, double.NaN));
        Assert.Throws<ArgumentOutOfRangeException>(() => ProteinMotifFinder.FindDomainEnvelopes(Sh3, double.NaN));
    }
}
