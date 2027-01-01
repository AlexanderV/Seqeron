// A22b-1 / A22b-4 / A22b-5 (B10 P31). Expected values are the output of the real tools:
//  - bowtie2 2.5.2 -p 1 with unnamed reads (-r input) and --show-rand-seed: pat.cpp names an unnamed read by its 0-based ordinal before genRandSeed (both mates of pair i get i);
//  - sga 0.10.15 sga index + sga filter --no-kmer-check on a mixed FASTQ / FASTA file.

using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_UnnamedReadSeed_Tests
{
    // A 60-base unit repeated four times between unique flanks: every read below has four equal-score loci, so the reported one depends on the read seed.
    private const string Reference =
        "CAGAGTATGTATACCACTGGGTAGGATACGGCGGAGGGCACGTCAATACGGTTCAATGCCCTACTGCATGCTCTTGTGGTTCATCTGCATGGAGAGGGTGGGATCACAGTCTACACTGCTCACTCCAACCCCGGCCCCTGAGTCCGAGGAGAGGGTGCTTGGCATGGGTGGGGGTGCTGGCCCGTGATCTGGACCTCCCATCCACAGCTCATTGTACCGAGTGTAGAGAGGGGCTTGTCCTTCCAGATAGCGTTTCTGTTGGATCACAGTCTACACTGCTCACTCCAACCCCGGCCCCTGAGTCCGAGGAGAGGGTGCTTTCGGTGTAGGTGCTAATCGACTATGCTACTGCGGTTAACGGGGATGGCAAGTACATTTTTTCGTAGATGTGCCTTGCTAACGAAAGTATTAAACACGTCCGGATCACAGTCTACACTGCTCACTCCAACCCCGGCCCCTGAGTCCGAGGAGAGGGTGCTTCTCACAATAGAATCATAGTTGGACGCGCGACGGCCGTTCCAGAAAATCTTTGAATACTCAATCCTGCGGGTTCGGTGACCTAAAACCCATTGATTGTGTTGGATCACAGTCTACACTGCTCACTCCAACCCCGGCCCCTGAGTCCGAGGAGAGGGTGCTTACCCAGTTCGAGCGCATAGGGAATTCAGGTCCACACATGGCTGGATCCCCATGATATTCAAGAACTATACATTAAGTTGAACCTCCAGAACACATGTTTC";

    private static readonly string[] Reads =
    [
        "GGATCACAGTCTACACTGCTCACTCCAACCCCGGCCCCTG",
        "ACAGTCTACACTGCTCACTCCAACCCCGGCCCCTGAGTCCGAGGA",
        "CTACACTGCTCACTCCAACCCCGGCCCCTGAGTCCGAGGAGAGGG",
    ];

    // bowtie2 POS - 1 and ZS:i of the three reads
    private static readonly int[] Positions = [420, 585, 110];
    private static readonly uint[] Seeds = [867272792u, 1271241935u, 3217657243u];

    [Test]
    public void AlignReads_Unnamed_AreSeededByOrdinal_AsBowtie2()
    {
        var index = new Bowtie2ReferenceIndex(Reference);
        var got = index.AlignReads(Reads, ReadPlacementOptions.EndToEnd);
        Assert.That(got.Select(a => a!.Value.Position), Is.EqualTo(Positions));
        Assert.That(got.Select(a => a!.Value.Mapq), Is.All.EqualTo(1));
        // an empty name is the same as no name; AlignRead of one read is read 0
        Assert.That(index.AlignReads(Reads, ReadPlacementOptions.EndToEnd, readNames: ["", "", ""]).Select(a => a!.Value.Position), Is.EqualTo(Positions));
        Assert.That(AlignRead(Reference, Reads[0], ReadPlacementOptions.EndToEnd)!.Value.Position, Is.EqualTo(Positions[0]));
        Assert.That(AlignRead(Reference, Reads[1], ReadPlacementOptions.EndToEnd, readName: "1")!.Value.Position, Is.EqualTo(Positions[1]));
    }

    [Test]
    public void AlignReadMulti_Unnamed_UsesNameZero()
    {
        var primary = AlignReadMulti(Reference, Reads[0], ReadPlacementOptions.EndToEnd)[0];
        Assert.Multiple(() =>
        {
            Assert.That(primary.Position, Is.EqualTo(Positions[0]));
            Assert.That(primary.ReadSeed, Is.EqualTo(Seeds[0]));
        });
    }

    [Test]
    public void CalculateCoverage_Unnamed_PlacesRepeatReadsWhereBowtie2Does()
    {
        var expected = new int[Reference.Length];
        for (int r = 0; r < Reads.Length; r++)
            for (int j = 0; j < Reads[r].Length; j++)
                expected[Positions[r] + j]++;

        Assert.That(CalculateCoverage(Reference, Reads), Is.EqualTo(expected));
    }

    [Test]
    public void PlaceReadPairs_MateOneOfPairI_IsNamedI()
    {
        string anchor = Reference[..40]; // unique flank
        var placed = PlaceReadPairs([Reference], Reads.Select(r => (r, anchor)).ToList(), uniqueOnly: false);
        Assert.That(placed.Select(p => p.Start1), Is.EqualTo(Positions));
    }

    [Test]
    public void AlignReadPair_Unnamed_BothMatesCarryThePairOrdinal()
    {
        // bowtie2 -r -1 -2 on a three-copy pair reference: ZS:i of pair 0 = 3133784339 (mate 1) and 1203078137 (mate 2) for these mates
        string mate1 = "GGATCACAGTCTACACTGCTCACTCCAACCCCGGCCCCTGAGTCCGAGGA";
        string mate2 = SeqRc("AGTCACGTAGTGCCATCATCGATCACGGAATGTAGCATCAATGATCGAGC");
        Assert.Multiple(() =>
        {
            Assert.That(Bowtie2ReadSeed("0", mate1), Is.EqualTo(3133784339u));
            Assert.That(Bowtie2ReadSeed("0", mate2), Is.EqualTo(1203078137u));
        });
        var records = AlignReadPairMulti(mate1 + new string('T', 90) + "AGTCACGTAGTGCCATCATCGATCACGGAATGTAGCATCAATGATCGAGC", mate1, mate2, ReadPlacementOptions.EndToEnd);
        Assert.That(records.Select(r => r.ReadSeed), Is.EqualTo(new[] { 3133784339u, 1203078137u }));
    }

    // tools/review/oracles/B10/unnamed_read_seed_real_oracle.py: 40 repeat-rich references, 480 unnamed single reads and 240 unnamed pairs through bowtie2 2.5.2
    [Test]
    public void UnnamedReadsAndPairs_MatchRealBowtie2_Corpus()
    {
        int reads = 0, mates = 0;
        foreach (var c in SequenceAssembler_IdbaContigGraph_Tests.ResourceRows("unnamed_read_seed_real_oracle.jsonl"))
        {
            string reference = c.GetProperty("reference").GetString()!;
            var index = new Bowtie2ReferenceIndex(reference);
            var input = c.GetProperty("reads").EnumerateArray().Select(r => r.GetString()!).ToList();
            var single = c.GetProperty("single").EnumerateArray().ToList();
            var got = index.AlignReads(input, ReadPlacementOptions.EndToEnd);
            for (int i = 0; i < input.Count; i++)
            {
                var e = single[i].EnumerateArray().Select(x => x.GetInt64()).ToArray();
                var a = got[i]!.Value;
                Assert.That(new long[] { a.Position, a.Mapq, a.Reverse ? 1 : 0 }, Is.EqualTo(e[..3]), $"seed {c.GetProperty("seed")} read {i}");
                reads++;
            }

            var pairs = c.GetProperty("pairs").EnumerateArray().ToList();
            var paired = c.GetProperty("paired").EnumerateArray().ToList();
            for (int i = 0; i < pairs.Count; i++)
            {
                string name = i.ToString(System.Globalization.CultureInfo.InvariantCulture);
                var records = index.AlignReadPairMulti(pairs[i][0].GetString()!, pairs[i][1].GetString()!, ReadPlacementOptions.EndToEnd, name1: i == 0 ? "" : name, name2: i == 0 ? "" : name);
                for (int m = 0; m < 2; m++)
                {
                    var e = paired[2 * i + m].EnumerateArray().Select(x => x.GetInt64()).ToArray();
                    var a = records.Single(r => r.Mate == m + 1);
                    Assert.That(new long[] { a.Position, a.Mapq, a.Reverse ? 1 : 0, a.ReadSeed }, Is.EqualTo(e), $"seed {c.GetProperty("seed")} pair {i} mate {m + 1}");
                    mates++;
                }
            }
        }

        Assert.That((reads, mates), Is.EqualTo((480, 480)));
    }

    private static string SeqRc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

    [Test]
    public void SgaFilterReads_FastqInput_WritesFastqWithQualities_AsSga()
    {
        SgaFilterInput[] reads =
        [
            new("r1", "acgtacgtaggctagctagcatcgatcgatgcatgctagcatgc", "IIIIIHHHHHGGGGGFFFFFEEEEEDDDDDCCCCCBBBBB!#5?"),
            new("r2", "TTGCATGCATGCAAGCATCGATCGGATCGATCGTAGC"),
            new("r3", "ACGTACGTAGGCTAGCTAGCATCGATCGATGCATGCTAGCATGC", "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!"),
            new("r4", "GCTAGCTAGCATCGATCGATG", "@@@@@IIIIIIIIIIIIIIII"),
        ];
        var r = SgaFilterReads(reads, new SgaFilterOptions(CheckKmer: false));
        Assert.Multiple(() =>
        {
            Assert.That(r.PassFasta, Is.EqualTo(
                "@r1\nACGTACGTAGGCTAGCTAGCATCGATCGATGCATGCTAGCATGC\n+\nIIIIIHHHHHGGGGGFFFFFEEEEEDDDDDCCCCCBBBBB!#5?\n" +
                ">r2\nTTGCATGCATGCAAGCATCGATCGGATCGATCGTAGC\n"));
            Assert.That(r.DiscardFasta, Is.EqualTo(
                "@r3,seqrank=2\nACGTACGTAGGCTAGCTAGCATCGATCGATGCATGCTAGCATGC\n+\n!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n" +
                "@r4,seqrank=3\nGCTAGCTAGCATCGATCGATG\n+\n@@@@@IIIIIIIIIIIIIIII\n"));
        });
    }

    [Test]
    public void EstimateQuakeCutoff_RejectsImpossibleInputs()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => EstimateQuakeCutoff([1.0, 2.0], sampleSize: 0));
            Assert.Throws<ArgumentException>(() => EstimateQuakeCutoff([-1.0]));
            Assert.Throws<ArgumentException>(() => EstimateQuakeCutoff([double.NaN]));
            Assert.Throws<ArgumentException>(() => EstimateQuakeCutoff([double.PositiveInfinity]));
        });
    }

    [Test, CancelAfter(60_000)]
    public void EstimateQuakeCutoff_HugeOutlierCount_DoesNotChangeTheFit()
    {
        // counts above 1.25 * 30 * est.cov are dropped before the fit (cov_model_qmer.r), so one enormous count must be harmless
        var counts = new List<double>();
        for (int c = 1; c <= 60; c++)
        {
            int n = (int)Math.Round(3000 * Math.Exp(-1.6 * c) + 400 * Math.Exp(-(c - 25.0) * (c - 25.0) / 50));
            counts.AddRange(Enumerable.Repeat((double)c, n));
        }

        var plain = EstimateQuakeCutoff(counts);
        Assert.That(EstimateQuakeCutoff([.. counts, 1e9]), Is.EqualTo(plain));
        Assert.That(EstimateQuakeCutoffInteger([.. counts, 1e9]), Is.EqualTo(EstimateQuakeCutoffInteger(counts)));
    }
}
