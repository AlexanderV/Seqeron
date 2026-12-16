// ASSEMBLY-STRINGGRAPH-001 R10 (F817) — `sga filter` (Simpson & Durbin 2012 "Read filtering": reads with unique/rare k-mers, duplicates and substrings are removed before assembly).
// Source: jts/sga master src/SGA/filter.cpp (defaults k = 27, x = 3, outputs), src/Algorithm/QCProcess.cpp + QCProcess.h (performDuplicateCheck, performKmerCheck, performHomopolymerCheck,
//         performDegenerateCheck, QCPostProcess), src/SuffixTools/BWTAlgorithms.cpp (findIntervalPair, countSequenceOccurrences = both strands), src/Util/Util.h (SeqItem::write), read as text;
//         identical in tag v0.10.15.
// Oracle: tools/review/oracles/B10/sga_filter_oracle.py — scans all reads instead of using the FM-index and transcribes the k-mer window literally; sga_filter_oracle.jsonl: 60 read sets
//         (4257 reads; k 9-27, threshold 1-3, every combination of the switches; 2131 kept, 1502 failed k-mer, 583 duplicate / substring, 28 homopolymer, 13 low-complexity).

using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SgaFilter_Tests
{
    private static SgaFilterRead[] Run(string[] reads, SgaFilterOptions? o = null) =>
        SgaFilterReads(reads.Select((r, i) => new SgaFilterInput("r" + i, r)).ToList(), o).Reads.ToArray();

    private static string Genome(int seed, int n) { var rng = new Random(seed); return new string(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray()); }

    [Test]
    public void SgaFilterReads_MatchesOracle_60ReadSets()
    {
        int cases = 0, reads = 0, kmer = 0, dup = 0, hp = 0, degen = 0, kept = 0;
        foreach (var c in SequenceAssembler_IdbaContigGraph_Tests.ResourceRows("sga_filter_oracle.jsonl"))
        {
            var o = c.GetProperty("opt");
            var input = c.GetProperty("reads").EnumerateArray().Select(r => new SgaFilterInput(r[0].GetString()!, r[1].GetString()!)).ToList();
            var got = SgaFilterReads(input, new SgaFilterOptions(o.GetProperty("k").GetInt32(), o.GetProperty("x").GetInt32(), o.GetProperty("kmer").GetBoolean(), o.GetProperty("both").GetBoolean(),
                o.GetProperty("dup").GetBoolean(), o.GetProperty("substr").GetBoolean(), o.GetProperty("hp").GetBoolean(), o.GetProperty("degen").GetBoolean()));
            var exp = c.GetProperty("exp");
            var ef = exp.GetProperty("fail").EnumerateArray().Select(v => v.GetString()!).ToArray();
            string Name(SgaFilterFailure f) => f switch { SgaFilterFailure.None => "none", SgaFilterFailure.Kmer => "kmer", SgaFilterFailure.Duplicate => "dup", SgaFilterFailure.Homopolymer => "hp", _ => "degen" };
            Assert.That(got.Reads.Select(r => Name(r.Failure)).ToArray(), Is.EqualTo(ef), $"case {cases} verdicts");
            Assert.That(got.PassFasta, Is.EqualTo(exp.GetProperty("pass_fasta").GetString()), $"case {cases} pass fasta");
            Assert.That(got.DiscardFasta, Is.EqualTo(exp.GetProperty("discard_fasta").GetString()), $"case {cases} discard fasta");
            var cnt = exp.GetProperty("counts");
            Assert.That((got.FailedKmer, got.FailedDuplicate, got.FailedHomopolymer, got.FailedLowComplexity), Is.EqualTo(
                (cnt.GetProperty("kmer").GetInt32(), cnt.GetProperty("dup").GetInt32(), cnt.GetProperty("hp").GetInt32(), cnt.GetProperty("degen").GetInt32())), $"case {cases} counts");
            Assert.That(got.Kept, Is.EqualTo(exp.GetProperty("kept").GetInt32()));
            reads += input.Count; kept += got.Kept; kmer += got.FailedKmer; dup += got.FailedDuplicate; hp += got.FailedHomopolymer; degen += got.FailedLowComplexity;
            cases++;
        }

        Assert.That(cases, Is.EqualTo(60));
        Assert.That(reads, Is.GreaterThan(4000));
        Assert.That(kept, Is.GreaterThan(1500));
        Assert.That(kmer, Is.GreaterThan(1000));
        Assert.That(dup, Is.GreaterThan(400));
        Assert.That(hp, Is.GreaterThan(15));
        Assert.That(degen, Is.GreaterThan(5));
    }

    [Test]
    public void KmerCheck_NeedsMoreThanThresholdOccurrences_AsTheSourceTests_CountLessOrEqualThreshold()
    {
        // filter.cpp: -x 3 "Require at least N kmer coverage", QCProcess::performKmerCheck: `if (count <= threshold) -> not solid`: a k-mer seen exactly 3 times fails, 4 times passes.
        string read = Genome(1, 40);
        var o = new SgaFilterOptions(KmerLength: 21, KmerThreshold: 3, CheckDuplicates: false);
        Assert.That(Run(Enumerable.Repeat(read, 3).ToArray(), o).All(r => !r.Passed), Is.True, "3 copies: each k-mer seen 3 times");
        Assert.That(Run(Enumerable.Repeat(read, 4).ToArray(), o).All(r => r.Passed), Is.True, "4 copies");
    }

    [Test]
    public void KmerCheck_CountsBothStrands_SumByDefault_MinimumWithKmerBothStrand()
    {
        string read = Genome(2, 40);
        string rc = SequenceExtensions_Rc(read);
        var reads = new[] { read, read, rc, rc };
        var sum = new SgaFilterOptions(KmerLength: 21, KmerThreshold: 3, CheckDuplicates: false);
        Assert.That(Run(reads, sum).All(r => r.Passed), Is.True, "2 forward + 2 reverse-complement occurrences = 4 > 3");
        Assert.That(Run(reads, sum with { KmerBothStrand = true }).All(r => !r.Passed), Is.True, "min(2, 2) = 2 <= 3");
    }

    [Test]
    public void KmerCheck_ReadShorterThanKFails_EvenWithAmpleCoverage()
    {
        var reads = Enumerable.Repeat("ACGTACGTAC", 10).ToArray();
        var res = Run(reads, new SgaFilterOptions(KmerLength: 27, KmerThreshold: 1, CheckDuplicates: false));
        Assert.That(res.All(r => r.Failure == SgaFilterFailure.Kmer), Is.True);
    }

    [Test]
    public void DuplicateCheck_KeepsTheFirstOfEachGroup_AlsoReverseComplements()
    {
        string a = Genome(3, 35), b = Genome(4, 35);
        var res = Run(new[] { a, b, SequenceExtensions_Rc(a), a, b }, new SgaFilterOptions(CheckKmer: false));
        Assert.That(res.Select(r => r.Passed).ToArray(), Is.EqualTo(new[] { true, true, false, false, false }));
        Assert.That(res.Skip(2).All(r => r.Failure == SgaFilterFailure.Duplicate), Is.True);
    }

    [Test]
    public void DuplicateCheck_SubstringsAreRemoved_FullLengthDuplicatesKeptWithSubstringOnly()
    {
        string a = Genome(5, 50);
        string inner = a.Substring(5, 30), prefix = a[..25], suffixRc = SequenceExtensions_Rc(a[20..]);
        var reads = new[] { a, inner, prefix, suffixRc, a };
        var all = Run(reads, new SgaFilterOptions(CheckKmer: false));
        Assert.That(all.Select(r => r.Passed).ToArray(), Is.EqualTo(new[] { true, false, false, false, false }), "inner, prefix and reverse-complement suffix are substrings; the second copy is a duplicate");
        var subOnly = Run(reads, new SgaFilterOptions(CheckKmer: false, SubstringOnly: true));
        Assert.That(subOnly.Select(r => r.Passed).ToArray(), Is.EqualTo(new[] { true, false, false, false, true }), "--substring-only keeps the full-length duplicate");
    }

    [Test]
    public void DuplicateCheck_ClaimsTheGroupEvenWhenTheReadLaterFailsTheKmerCheck()
    {
        // the duplicate check runs first and sets the shared bit for the read that reaches it first: the later copy is a duplicate (reported as such), not a k-mer failure
        string a = Genome(6, 40);
        var res = Run(new[] { a, a }, new SgaFilterOptions(KmerLength: 21, KmerThreshold: 3));
        Assert.That(res[0].Failure, Is.EqualTo(SgaFilterFailure.Kmer), "2 copies: every 21-mer seen twice <= 3");
        Assert.That(res[1].Failure, Is.EqualTo(SgaFilterFailure.Duplicate));
    }

    [Test]
    public void LowComplexityCheck_MoreThanNinetyPercentOfOneBase_NotExactlyNinety()
    {
        var o = new SgaFilterOptions(CheckKmer: false, CheckDuplicates: false, CheckLowComplexity: true);
        var res = Run(new[] { new string('A', 18) + "CG", new string('A', 19) + "C", new string('C', 20) }, o);
        Assert.That(res.Select(r => r.Passed).ToArray(), Is.EqualTo(new[] { true, false, false }), "18/20 = 0.9 is kept (the test is prop > 0.90)");
        Assert.That(res[1].Failure, Is.EqualTo(SgaFilterFailure.LowComplexity));
    }

    [Test]
    public void HomopolymerCheck_RemovesARunLengthSeenRarelyAgainstTheDominantLength()
    {
        string left = Genome(7, 30), right = Genome(8, 30);
        var reads = new List<string>();
        for (int i = 0; i < 20; i++) reads.Add(left + new string('A', 8) + right);
        reads.Add(left + new string('A', 9) + right); // a one-base homopolymer length error
        var o = new SgaFilterOptions(CheckKmer: false, CheckDuplicates: false, CheckHomopolymer: true);
        var res = Run(reads.ToArray(), o);
        Assert.That(res[^1].Failure, Is.EqualTo(SgaFilterFailure.Homopolymer));
        Assert.That(res.Take(20).All(r => r.Passed), Is.True);
        Assert.That(Run(reads.ToArray(), o with { CheckHomopolymer = false })[^1].Passed, Is.True, "the check is off by default");
    }

    [Test]
    public void Output_PassFastaAndDiscardFastaWithSeqrank()
    {
        string a = Genome(9, 30);
        var res = SgaFilterReads(new[] { new SgaFilterInput("x", a.ToLowerInvariant()), new SgaFilterInput("y", a) }, new SgaFilterOptions(CheckKmer: false));
        Assert.That(res.PassFasta, Is.EqualTo(">x\n" + a + "\n"), "SeqItem::write, upper-cased");
        Assert.That(res.DiscardFasta, Is.EqualTo(">y,seqrank=1\n" + a + "\n"));
        Assert.That((res.Kept, res.Discarded, res.FailedDuplicate), Is.EqualTo((1, 1, 1)));
    }

    [Test]
    public void SgaFilterReads_ValidatesInput()
    {
        Assert.Throws<ArgumentNullException>(() => SgaFilterReads(null!));
        Assert.Throws<ArgumentException>(() => SgaFilterReads(new[] { new SgaFilterInput("a", "ACGN") }));
        Assert.Throws<ArgumentException>(() => SgaFilterReads(new[] { new SgaFilterInput("a", "") }));
        Assert.Throws<ArgumentOutOfRangeException>(() => SgaFilterReads(new[] { new SgaFilterInput("a", "ACGT") }, new SgaFilterOptions(KmerLength: 0)));
        Assert.Throws<ArgumentOutOfRangeException>(() => SgaFilterReads(new[] { new SgaFilterInput("a", "ACGT") }, new SgaFilterOptions(KmerThreshold: 0)));
        Assert.That(SgaFilterReads(Array.Empty<SgaFilterInput>()).Kept, Is.EqualTo(0));
    }

    [Test]
    public void SgaFilterReads_Defaults_AreFilterCppDefaults()
    {
        var d = new SgaFilterOptions();
        Assert.That((d.KmerLength, d.KmerThreshold, d.CheckKmer, d.KmerBothStrand, d.CheckDuplicates, d.SubstringOnly, d.CheckHomopolymer, d.CheckLowComplexity),
            Is.EqualTo((27, 3, true, false, true, false, false, false)));
    }

    private static string SequenceExtensions_Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
}
