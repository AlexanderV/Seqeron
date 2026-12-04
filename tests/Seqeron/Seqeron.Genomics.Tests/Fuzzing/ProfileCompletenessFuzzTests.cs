using NUnit.Framework;
using Seqeron.Genomics.Analysis;
using Seqeron.Genomics.Chromosome;
using Seqeron.Genomics.Core;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>Fuzz tests for the profile-HMM completeness (ASSEMBLY-COMPLETE-001, A11-1).</summary>
[TestFixture]
public class ProfileCompletenessFuzzTests
{
    [Test]
    public void FindOrfSegments_RandomDna_CoordinatesAlwaysTranslateToSegment()
    {
        var rng = new Random(2204);
        for (int t = 0; t < 60; t++)
        {
            string dna = new(Enumerable.Range(0, rng.Next(0, 400)).Select(_ => "ACGTN"[rng.Next(t % 3 == 0 ? 5 : 4)]).ToArray());
            foreach (var s in GenomeAssemblyAnalyzer.FindOrfSegments([("s", dna)]))
            {
                string nt = dna.Substring(s.Start - 1, s.End - s.Start + 1);
                if (s.Strand == '-') nt = DnaSequence.GetReverseComplementString(nt);
                Assert.That((s.End - s.Start + 1), Is.EqualTo(3 * s.Protein.Length));
                Assert.That(Translator.TranslateSixFrames(nt)[1].Sequence, Is.EqualTo(s.Protein));
            }
        }
    }

    [Test]
    public void AssessProfileCompleteness_RandomAssemblies_CountsConsistent()
    {
        var asm = typeof(Plan7ProfileHmm).Assembly;
        using var st = asm.GetManifestResourceStream("Seqeron.Genomics.Analysis.Resources.PF00018_SH3_1.hmm")!;
        var hmm = Plan7ProfileHmm.Parse(new StreamReader(st).ReadToEnd());
        var profiles = new List<GenomeAssemblyAnalyzer.BuscoProfile>
        {
            new("a", hmm, new(15, 48, 4)), new("b", hmm, new(15, 30, 2)),
        };
        var rng = new Random(2205);
        for (int t = 0; t < 12; t++)
        {
            string dna = new(Enumerable.Range(0, rng.Next(0, 500)).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
            var r = GenomeAssemblyAnalyzer.AssessProfileCompleteness([("c", dna)], profiles).Summary;
            Assert.That(r.CompleteSingleCopy + r.CompleteDuplicated + r.Fragmented + r.Missing, Is.EqualTo(2));
            Assert.That(r.Complete, Is.EqualTo(r.CompleteSingleCopy + r.CompleteDuplicated));
        }
    }
}
