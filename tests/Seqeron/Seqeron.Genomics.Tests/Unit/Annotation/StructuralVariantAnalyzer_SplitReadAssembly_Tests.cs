using NUnit.Framework;
using Seqeron.Genomics.Annotation;
using Seqeron.Genomics.Core;
using Seqeron.Genomics.IO;
using static Seqeron.Genomics.Annotation.StructuralVariantAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

/// <summary>
/// DELLY consensus assembly and re-alignment (SV-BREAKPOINT-001). Expected values are the INFO / REF / ALT fields
/// written by the DELLY 2.8.5 binary (built from the v2.8.5 sources, <c>delly sr</c>) for the same reference and
/// records (plus concordant read pairs for its library statistics, which produce no calls).
/// </summary>
[TestFixture]
public class StructuralVariantAnalyzer_SplitReadAssembly_Tests
{
    public sealed record Expected(
        string Name, string Chromosome1, int Position1, char Strand1, string Chromosome2, int Position2, char Strand2,
        int Support, int MedianMapq, int InsertionLength, int HomologyLength, int Interval, double Identity,
        int ConsensusBreakpoint, string? ReferenceAllele, string? AlternateAllele, string Consensus)
    {
        public override string ToString() => Name;
    }

    private static readonly Expected[] DellyCalls =
    {
        new Expected("del", "chr1", 1999, '+', "chr1", 2400, '-', Support: 5, MedianMapq: 40,
            InsertionLength: 0, HomologyLength: 8, Interval: 8, Identity: 1, ConsensusBreakpoint: 89,
            ReferenceAllele: "ACTCGCAGCCTACTGTGATAATCCACGTCGGAGTTATTTATCTTAACAAGGACCCAACATACAACAATTTGCTTACAACGGAGATCAGGGTCAAAGCACGTATGGCACGAGCCAGAATGTTACCGTCCGTGCTAAGTCGACAAGCAGCCTAATTCACGTGTCTGTGACTCGATAAAGGTGCAAAGTTCGCGTCGAGGGTAGTAAGAATTTTACAAATATACAGTAGGTCTGTACAGGAGACAAGCGTTTCGGCGAATAAAATTCAATGCTCTATCCACCGGATTTCGGTGGGGAAGTAACCTGTTCGATTGATACGTAGCATACAAATCCTGGTTAAGTTGGTGTATTCGTGCGGTGCTTCTACGGGTAGCTCTTGGGGTACCCTCCGTACTAGTTTGCTG",
            AlternateAllele: "A",
            Consensus: "CATCAGCTACCACCCGCGTACAGACCGGTTTCGGTCGTATATAGACTTATGAGTCAGGGACCAAGCGTCTAACATCGTCGTGTGCGCGACTCGCAGTATCCTCCGGAGACTGGGCACCGCATAACAATTTTGTGCGGTTGCCTAGTCTGCCATAGGTTCGGACCAATCGGGGCGTGCCTAAAACGAATAA"),
        new Expected("delL", "chr1", 2000, '+', "chr1", 3501, '-', Support: 5, MedianMapq: 40,
            InsertionLength: 0, HomologyLength: 1, Interval: 2, Identity: 1, ConsensusBreakpoint: 90,
            ReferenceAllele: null,
            AlternateAllele: null,
            Consensus: "CATCAGCTACCACCCGCGTACAGACCGGTTTCGGTCGTATATAGACTTATGAGTCAGGGACCAAGCGTCTAACATCGTCGTGTGCGCGACATGGCAGACATCTCGGTGGTTAACGCAAATTTCGCGGTACGTTCCTATGGAATATGACGACCCTTCCGAGGAGGCTGTAAGTTTACGCCCTCTCAAGGCA"),
        new Expected("dup", "chr1", 2201, '-', "chr1", 2600, '+', Support: 5, MedianMapq: 40,
            InsertionLength: 0, HomologyLength: 1, Interval: 2, Identity: 1, ConsensusBreakpoint: 90,
            ReferenceAllele: null,
            AlternateAllele: null,
            Consensus: "TACTCCGATTTAATCTGGTCCTCTTTTTCCGTACCCCGAATTCGCGGGTACAGAAAGGTCTTAGTCAGCCGCTACTAGCTCAATGTGCAGAAGAATTTTACAAATATACAGTAGGTCTGTACAGGAGACAAGCGTTTCGGCGAATAAAATTCAATGCTCTATCCACCGGATTTCGGTGGGGAAGTAACCT"),
        new Expected("inv", "chr1", 2000, '+', "chr1", 2500, '+', Support: 5, MedianMapq: 40,
            InsertionLength: 0, HomologyLength: 1, Interval: 2, Identity: 1, ConsensusBreakpoint: 90,
            ReferenceAllele: null,
            AlternateAllele: null,
            Consensus: "CATCAGCTACCACCCGCGTACAGACCGGTTTCGGTCGTATATAGACTTATGAGTCAGGGACCAAGCGTCTAACATCGTCGTGTGCGCGACTTATTCGTTTTAGGCACGCCCCGATTGGTCCGAACCTATGGCAGACTAGGCAACCGCACAAAATTGTTATGCGGTGCCCAGTCTCCGGAGGATAACAATC"),
        new Expected("ins", "chr1", 2000, '+', "chr1", 2001, '-', Support: 2, MedianMapq: 40,
            InsertionLength: 40, HomologyLength: 4, Interval: 3, Identity: 1, ConsensusBreakpoint: 55,
            ReferenceAllele: "C",
            AlternateAllele: "CTTCAGACTATCGCCCAAATATAAAAGACCATCGGTGTCTA",
            Consensus: "CGTATATAGACTTATGAGTCAGGGACCAAGCGTCTAACATCGTCGTGTGCGCGACTTCAGACTATCGCCCAAATATAAAAGACCATCGGTGTCTATCGCAGCCTACTGTGATAATCCACGTCGGAGTTATTTATC"),
        new Expected("tra", "chr2", 1496, '+', "chr1", 2997, '-', Support: 5, MedianMapq: 40,
            InsertionLength: 0, HomologyLength: 8, Interval: 9, Identity: 1, ConsensusBreakpoint: 86,
            ReferenceAllele: null,
            AlternateAllele: null,
            Consensus: "TACGGCACAGCCCGCCGCTCTGGGCACGGAAGATGACTCCCTAACTGCTGAGCTTTCGATATATGAGTCCAGCAATGGTTAGAGACGCACTCTCACATCGGAGTAATTGTTGGTACCCACCGGTGTTGTCTTGGAATGAGCATGGTGGACCCACTCGCACTGCAGGGACATTCCTAAGCGGTGATCTACT"),
    };

    private static readonly string[] Order = { "chr1", "chr2" };

    /// <summary>Pseudo-random bases of a linear congruential generator.</summary>
    private static char[] Lcg(long seed, int length)
    {
        var bases = new char[length];
        for (int i = 0; i < length; i++)
        {
            seed = (seed * 1103515245 + 12345) % (1L << 31);
            bases[i] = "ACGT"[(int)((seed >> 16) & 3)];
        }

        return bases;
    }

    private sealed record Segment(string Chromosome, int From, int To, bool Reverse);

    /// <summary>A junction between two reference segments and 150 bp reads across it (primary + supplementary).</summary>
    internal static (Dictionary<string, string> Reference, List<SequenceIO.SamRecord> Records) Scenario(string name)
    {
        var chr1 = Lcg(1, 8000);
        var chr2 = Lcg(2, 4000);
        string insert = "";
        Segment a, b;
        switch (name)
        {
            case "del":
                Array.Copy(chr1, 2000, chr1, 2400, 6); // 6 bp microhomology
                (a, b) = (new("chr1", 1400, 2000, false), new("chr1", 2400, 3000, false));
                break;
            case "delL":
                (a, b) = (new("chr1", 1400, 2000, false), new("chr1", 3500, 4100, false));
                break;
            case "dup":
                (a, b) = (new("chr1", 2000, 2600, false), new("chr1", 2200, 2800, false));
                break;
            case "inv":
                (a, b) = (new("chr1", 1400, 2000, false), new("chr1", 1900, 2500, true));
                break;
            case "ins":
                (a, b) = (new("chr1", 1400, 2000, false), new("chr1", 2000, 2600, false));
                insert = new string(Lcg(3, 40));
                break;
            default:
                (a, b) = (new("chr2", 900, 1500, false), new("chr1", 3000, 3600, false));
                break;
        }

        var reference = new Dictionary<string, string> { ["chr1"] = new(chr1), ["chr2"] = new(chr2) };
        string Slice(Segment s)
        {
            string text = reference[s.Chromosome][s.From..s.To];
            return s.Reverse ? DnaSequence.GetReverseComplementString(text) : text;
        }

        string donor = Slice(a) + insert + Slice(b);
        int junction = a.To - a.From, junction2 = junction + insert.Length;
        const int length = 150;
        int[] leftBases = name == "ins" ? new[] { 95, 70, 55 } : new[] { 110, 90, 70, 50, 40 };

        var records = new List<SequenceIO.SamRecord>();
        for (int i = 0; i < leftBases.Length; i++)
        {
            int start = junction - leftBases[i];
            string read = donor.Substring(start, length);
            if (name == "del" && i == 1) // one sequencing error, outvoted in the consensus
                read = read[..20] + (read[20] != 'A' ? 'A' : 'C') + read[21..];

            var pieces = new List<(Segment Segment, int From, int To, int Position)>();
            foreach (var (segment, low, high) in new[] { (a, 0, junction), (b, junction2, donor.Length) })
            {
                int from = Math.Max(low, start) - start, to = Math.Min(high, start + length) - start;
                if (to - from < 20)
                    continue;
                int offsetFrom = from + start - low, offsetTo = to + start - low;
                pieces.Add((segment, from, to, segment.Reverse ? segment.To - offsetTo : segment.From + offsetFrom));
            }

            var ordered = pieces.OrderByDescending(p => p.To - p.From).ToList();
            for (int k = 0; k < ordered.Count; k++)
            {
                var (segment, from, to, position) = ordered[k];
                string sequence = read;
                int leftClip = from, rightClip = length - to;
                if (segment.Reverse)
                {
                    sequence = DnaSequence.GetReverseComplementString(read);
                    (leftClip, rightClip) = (rightClip, leftClip);
                }

                char clip = k == 0 ? 'S' : 'H';
                string cigar = (leftClip > 0 ? $"{leftClip}{clip}" : "") + $"{to - from}M" +
                               (rightClip > 0 ? $"{rightClip}{clip}" : "");
                if (k > 0)
                    sequence = sequence[leftClip..(sequence.Length - rightClip)];
                int flag = (segment.Reverse ? 16 : 0) | (k > 0 ? 2048 : 0);
                records.Add(new SequenceIO.SamRecord(
                    $"r{i}", flag, segment.Chromosome, position + 1, 30 + i * 5, cigar, sequence, "*"));
            }
        }

        return (reference, records);
    }

    private static IReadOnlyList<AssembledBreakpoint> Assemble(string name)
    {
        var (reference, records) = Scenario(name);
        return AssembleSplitReadBreakpoints(records, reference, chromosomeOrder: Order);
    }

    [TestCaseSource(nameof(DellyCalls))]
    public void AssembleSplitReadBreakpoints_MatchesDellyBinary(Expected expected)
    {
        var call = Assemble(expected.Name).Single();
        var b = call.Breakpoint;

        Assert.Multiple(() =>
        {
            Assert.That((b.Chromosome1, b.Position1, b.Strand1), Is.EqualTo((expected.Chromosome1, expected.Position1, expected.Strand1)));
            Assert.That((b.Chromosome2, b.Position2, b.Strand2), Is.EqualTo((expected.Chromosome2, expected.Position2, expected.Strand2)));
            Assert.That(b.SupportingReads, Is.EqualTo(expected.Support));
            Assert.That(b.Quality, Is.EqualTo(expected.MedianMapq));
            Assert.That(call.InsertionLength, Is.EqualTo(expected.InsertionLength));
            Assert.That(call.HomologyLength, Is.EqualTo(expected.HomologyLength));
            Assert.That(call.ConfidenceInterval, Is.EqualTo(expected.Interval));
            Assert.That(call.AlignmentQuality, Is.EqualTo(expected.Identity).Within(1e-5));
            Assert.That(call.ConsensusBreakpoint, Is.EqualTo(expected.ConsensusBreakpoint));
            Assert.That(call.ReferenceAllele, Is.EqualTo(expected.ReferenceAllele));
            Assert.That(call.AlternateAllele, Is.EqualTo(expected.AlternateAllele));
            Assert.That(call.Consensus, Is.EqualTo(expected.Consensus));
        });
    }

    [Test]
    public void AssembleSplitReadBreakpoints_SmallDeletion_AllelesAreTheDeletion()
    {
        var (reference, _) = Scenario("del");
        var call = Assemble("del").Single();
        string refAllele = call.ReferenceAllele!;

        // REF = anchor base plus the deleted bases taken from the reference, ALT = the anchor.
        Assert.Multiple(() =>
        {
            Assert.That(refAllele, Is.EqualTo(reference["chr1"].Substring(call.Breakpoint.Position1 - 1, refAllele.Length)));
            Assert.That(call.AlternateAllele, Is.EqualTo(refAllele[..1]));
            Assert.That(refAllele.Length - 1, Is.EqualTo(400));
        });
    }

    [Test]
    public void AssembleSplitReadBreakpoints_SingleDistinctSequence_IsNotCalled()
    {
        // Two templates with the same SEQ: the cluster has support 2 but only one sequence to assemble.
        var (reference, records) = Scenario("del");
        var first = records.Where(r => r.ReadName == "r0").ToList();
        var copies = first.Concat(first.Select(r => r with { ReadName = "copy" })).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(FindSplitReadBreakpoints(copies), Has.Count.EqualTo(1));
            Assert.That(AssembleSplitReadBreakpoints(copies, reference), Is.Empty);
        });
    }

    [Test]
    public void AssembleSplitReadBreakpoints_FlanksThatDoNotMatchTheReference_AreNotCalled()
    {
        // Every twelfth reference base differs from the reads: flank identity about 11/12 < 0.95 (DELLY flankQuality).
        var (reference, records) = Scenario("del");
        var chr1 = reference["chr1"].ToCharArray();
        for (int i = 6; i < chr1.Length; i += 12)
            chr1[i] = chr1[i] == 'A' ? 'C' : 'A';
        reference["chr1"] = new string(chr1);

        Assert.That(AssembleSplitReadBreakpoints(records, reference), Is.Empty);
    }

    [Test]
    public void AssembleSplitReadBreakpoints_WithoutSequences_ReportsNothing()
    {
        var (reference, records) = Scenario("del");

        Assert.That(AssembleSplitReadBreakpoints(records.Select(r => r with { Sequence = "*" }), reference), Is.Empty);
    }

    [Test]
    public void AssembleSplitReadBreakpoints_InvalidArguments_Throw()
    {
        var (reference, records) = Scenario("del");

        Assert.Multiple(() =>
        {
            Assert.That(() => AssembleSplitReadBreakpoints(null!, reference), NUnit.Framework.Throws.ArgumentNullException);
            Assert.That(() => AssembleSplitReadBreakpoints(records, null!), NUnit.Framework.Throws.ArgumentNullException);
            Assert.That(() => AssembleSplitReadBreakpoints(records, new Dictionary<string, string>()), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => AssembleSplitReadBreakpoints(records, new Dictionary<string, string> { ["chr1"] = "ACGT" }),
                NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => AssembleSplitReadBreakpoints(records, reference, maxReadsPerBreakpoint: 0),
                NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
        });
    }
}
