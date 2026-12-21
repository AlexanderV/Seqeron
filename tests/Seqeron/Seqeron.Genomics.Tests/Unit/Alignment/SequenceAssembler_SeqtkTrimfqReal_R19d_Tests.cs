// ASSEMBLY-TRIM-001 (B10 R19d, F1700-F1709): SequenceAssembler.TrimFastqPhred / PhredTrimIndex against the REAL `seqtk trimfq` 1.4 (apt seqtk).
// Oracle: tools/review/oracles/B10/seqtk_trimfq_oracle.py; frozen corpus TestData/Assembly/seqtk_trimfq_real.jsonl.gz (45 option sets x 100 reads: -q, -l, -b, -e, -L, combinations, FASTA input).
// Evidence: docs/Evidence/ASSEMBLY-TRIM-001-Evidence.md (R19d addendum); TestSpec: tests/TestSpecs/ASSEMBLY-TRIM-001.md

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SeqtkTrimfqReal_R19d_Tests
{
    private static SequenceAssembler.SeqtkTrimOptions OptionsOf(string[] a)
    {
        var o = new SequenceAssembler.SeqtkTrimOptions();
        for (int i = 0; i < a.Length; i += 2)
        {
            switch (a[i])
            {
                case "-q": o = o with { ErrorRate = double.Parse(a[i + 1], System.Globalization.CultureInfo.InvariantCulture) }; break;
                case "-l": o = o with { MinLength = int.Parse(a[i + 1]) }; break;
                case "-b": o = o with { Left = int.Parse(a[i + 1]) }; break;
                case "-e": o = o with { Right = int.Parse(a[i + 1]) }; break;
                case "-L": o = o with { RetainLength = int.Parse(a[i + 1]) }; break;
                default: throw new InvalidOperationException(a[i]);
            }
        }

        return o;
    }

    [Test]
    public void TrimFastqPhred_EqualsRealSeqtkTrimfq_OnAllOptionSets()
    {
        var rows = OracleData.ReadRows("seqtk_trimfq_real.jsonl");
        Assert.That(rows, Has.Count.EqualTo(45));
        int compared = 0, changed = 0;
        var mismatches = new List<string>();
        foreach (var row in rows)
        {
            var args = row.GetProperty("args").EnumerateArray().Select(a => a.GetString()!).ToArray();
            var reads = row.GetProperty("reads").EnumerateArray().Select(r => (r[1].GetString()!, r[2].GetString())).ToList();
            var want = row.GetProperty("out").EnumerateArray().Select(r => (r[0].GetString()!, r[1].GetString()!)).ToList();
            var got = SequenceAssembler.TrimFastqPhred(reads, OptionsOf(args));
            Assert.That(got, Has.Count.EqualTo(want.Count));
            for (int i = 0; i < want.Count; i++)
            {
                compared++;
                if (want[i].Item1.Length != reads[i].Item1.Length) changed++;
                if (got[i].Sequence != want[i].Item1 || got[i].Quality != want[i].Item2)
                    mismatches.Add($"{string.Join(' ', args)} read {i}: {reads[i].Item1}/{reads[i].Item2} -> {got[i].Sequence} vs {want[i].Item1}");
            }
        }

        TestContext.Out.WriteLine($"compared {compared} reads, {changed} trimmed, {mismatches.Count} mismatches\n" + string.Join("\n", mismatches.Take(20)));
        Assert.That(compared, Is.GreaterThanOrEqualTo(4000));
        Assert.That(changed, Is.GreaterThan(1500));
        Assert.That(mismatches, Is.Empty);
    }

    /// <summary>The documented running-sum rule on a hand-checked read: s += 0.05 - 10^(-Q/10); Q is clamped to at least 3.</summary>
    [Test]
    public void PhredTrimIndex_MaximumScoringSegment_WithQ3Floor()
    {
        // Q: 2 2 40 40 40 2 40 -> scores -0.4512 -0.4512 +0.0499 x3 -0.4512 +0.0499: best segment = the three Q40 bases (the later Q40 cannot pay for the Q2)
        string q = "##III#I";
        Assert.That(SequenceAssembler.PhredTrimIndex(q, 0.05, 0), Is.EqualTo((2, 5)));
        // shorter than -l: a read not longer than -l is kept whole, an empty segment gives the first -l bases
        Assert.That(SequenceAssembler.PhredTrimIndex(q, 0.05, 30), Is.EqualTo((0, 7)));
        Assert.That(SequenceAssembler.PhredTrimIndex("!!!!!!!!", 0.05, 3), Is.EqualTo((0, 3)));
        // segment shorter than -l: the window of exactly -l bases with the largest quality sum
        Assert.That(SequenceAssembler.PhredTrimIndex("5I5!!!!!!!", 0.05, 4), Is.EqualTo((0, 4)));
    }

    [Test]
    public void TrimFastqPhred_FixedTrimming_AndErrors()
    {
        var r = new[] { ("ACGTACGT", (string?)"IIIIIIII") };
        Assert.That(SequenceAssembler.TrimFastqPhred(r, new(Left: 2, Right: 3, RetainLength: 2))[0].Sequence, Is.EqualTo("GT"));
        Assert.That(SequenceAssembler.TrimFastqPhred(r, new(Left: 9))[0].Sequence, Is.Empty);
        Assert.That(SequenceAssembler.TrimFastqPhred(new[] { ("ACGT", (string?)null) })[0], Is.EqualTo(new SequenceAssembler.TrimmedRead("ACGT", string.Empty)));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.TrimFastqPhred(new[] { ("ACGT", (string?)"II") }));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.PhredTrimIndex("I I", 0.05, 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.TrimFastqPhred(r, new(Left: -1)));
    }

    /// <summary>Fuzz: the result is a contiguous part of the read, quality and sequence stay aligned, and the quality rule keeps at least min(-l, length) bases.</summary>
    [Test]
    public void TrimFastqPhred_RandomReads_KeepSegmentsOfAtLeastMinLength()
    {
        var rng = new Random(1904);
        for (int t = 0; t < 400; t++)
        {
            int n = rng.Next(0, 90);
            string seq = new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
            string qual = new(Enumerable.Range(0, n).Select(_ => (char)(33 + rng.Next(0, 42))).ToArray());
            int l = rng.Next(0, 40);
            var res = SequenceAssembler.TrimFastqPhred(new[] { (seq, (string?)qual) }, new(ErrorRate: rng.NextDouble() * 0.5, MinLength: l))[0];
            Assert.That(res.Sequence.Length, Is.EqualTo(res.Quality.Length));
            Assert.That(res.Sequence.Length, Is.GreaterThanOrEqualTo(Math.Min(l, n)));
            Assert.That(seq, Does.Contain(res.Sequence));
            if (res.Sequence.Length > 0) Assert.That(qual, Does.Contain(res.Quality));
        }
    }
}
