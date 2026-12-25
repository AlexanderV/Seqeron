// ASSEMBLY-DBG-001 R32a (F2800-F2801) - BayesHammer against the real spades-hammer: k-mer numbering of the perfect-hash index and Read::trimLeftRight.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R32a); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: ablab/spades tag v3.15.5 assembler/src/projects/hammer/{kmer_data.cpp,hamcluster.cpp}, common/utils/kmer_mph/{kmer_index.hpp,kmer_index_builder.hpp,kmer_buckets.hpp},
//         common/io/reads/read.hpp, configs/hammer/config.info (read as text).
// Oracle: tools/review/oracles/B10/spades_r32a_hammer_reads_real.py (installed spades 3.15.5, --only-error-correction -t 1).

using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_BayesHammerR32a_Tests
{
    private static List<string> Strings(JsonElement row, string name) => row.GetProperty(name).EnumerateArray().Select(x => x.GetString()!).ToList();

    private static BayesHammerResult Run(JsonElement row, BayesHammerKmerOrder order)
        => CorrectReadsBayesHammer(Strings(row, "left"), Strings(row, "lq"), Strings(row, "right"), Strings(row, "rq"), Strings(row, "single"), Strings(row, "sq"),
            new BayesHammerOptions { QualityOffset = 33, KmerOrder = order });

    private static bool EqualsReal(JsonElement row, BayesHammerResult result)
        => result.PaddedLeftReads.SequenceEqual(Strings(row, "cor_left")) && result.PaddedRightReads.SequenceEqual(Strings(row, "cor_right"))
           && result.PaddedSingleReads.SequenceEqual(Strings(row, "cor_single"));

    [Test]
    public void CorrectedReads_RealBinaryRows_AreIdentical_AndTheAscendingOrderDiffers()
    {
        var rows = OracleData.ReadRows("spades_r32a_hammer_reads_real.jsonl");
        Assert.That(rows, Has.Count.EqualTo(12));
        foreach (var row in rows)
        {
            Assert.That(EqualsReal(row, Run(row, BayesHammerKmerOrder.SpadesIndex)), Is.True, $"seed {row.GetProperty("seed")}");
        }

        Assert.That(rows.Count(row => !EqualsReal(row, Run(row, BayesHammerKmerOrder.Ascending))), Is.GreaterThanOrEqualTo(8), "corpus guard: rows that the order decides");
    }

    // trimLeftRight erases the left end first and then tests the right index of the untrimmed read against the shortened length:
    // n = 40, one bad leading base (L = 1): a bad tail of 1 or 2 bases (<= 2L) is kept, 3 bases are trimmed; without a left trim one bad tail base is trimmed.
    [TestCase(1, 1, 0)]
    [TestCase(1, 2, 0)]
    [TestCase(1, 3, 3)]
    [TestCase(0, 1, 1)]
    [TestCase(2, 4, 0)]
    [TestCase(2, 5, 5)]
    public void Trim_KeepsABadRightTailOfAtMostTwiceTheLeftTrim(int badLeft, int badRight, int trimmedRight)
    {
        const string genome = "ACGTTGCAAGGCTTAACCGGATATCGCGATTAGCAGCAGG";
        string quality = new string('#', badLeft) + new string('I', genome.Length - badLeft - badRight) + new string('#', badRight);
        var reads = Enumerable.Repeat(genome, 13).ToList();
        var quals = Enumerable.Repeat(new string('I', genome.Length), 12).Append(quality).ToList();
        var result = CorrectReadsBayesHammer(reads, quals, new BayesHammerOptions { QualityOffset = 33 });

        Assert.That(result.SingleReads, Has.Count.EqualTo(13));
        Assert.That(result.SingleReads[12], Is.EqualTo(genome.Substring(badLeft, genome.Length - badLeft - trimmedRight)));
        Assert.That(result.PaddedSingleReads[12], Is.EqualTo(new string('N', badLeft) + result.SingleReads[12] + new string('N', trimmedRight)));
    }

    // real `spades.py --only-error-correction --phred-offset 33|64` (spades_r32a_hammer_reads_real.py rows with "offset"): sequence and quality lines of the corrected FASTQ files
    [Test]
    public void CorrectedFastq_RealBinaryRows_ReadsAndQualitiesAreIdentical()
    {
        var rows = OracleData.ReadRows("spades_r32a_hammer_fastq_real.jsonl");
        Assert.That(rows.Select(r => r.GetProperty("offset").GetInt32()).Distinct().Order(), Is.EqualTo(new[] { 33, 64 }));
        foreach (var row in rows)
        {
            var result = CorrectReadsBayesHammer(Strings(row, "left"), Strings(row, "lq"), Strings(row, "right"), Strings(row, "rq"), Strings(row, "single"), Strings(row, "sq"),
                new BayesHammerOptions { QualityOffset = row.GetProperty("offset").GetInt32() });
            string id = $"seed {row.GetProperty("seed")} offset {row.GetProperty("offset")}";
            Assert.That(result.PaddedLeftReads, Is.EqualTo(Strings(row, "cor_left")), id);
            Assert.That(result.PaddedLeftQualities, Is.EqualTo(Strings(row, "cor_left_q")), id);
            Assert.That(result.PaddedRightReads, Is.EqualTo(Strings(row, "cor_right")), id);
            Assert.That(result.PaddedRightQualities, Is.EqualTo(Strings(row, "cor_right_q")), id);
            Assert.That(result.PaddedSingleReads, Is.EqualTo(Strings(row, "cor_single")), id);
            Assert.That(result.PaddedSingleQualities, Is.EqualTo(Strings(row, "cor_single_q")), id);
        }
    }

    [Test]
    public void UnknownKmerOrder_Throws()
        => Assert.Throws<ArgumentOutOfRangeException>(() => CorrectReadsBayesHammer(new[] { "ACGT" }, options: new BayesHammerOptions { KmerOrder = (BayesHammerKmerOrder)2 }));
}
