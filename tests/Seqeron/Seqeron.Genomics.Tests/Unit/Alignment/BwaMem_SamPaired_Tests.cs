// ASSEMBLY-DBG-001 R25c (F2370-F2389) - BWA-MEM SAM output (single end) and paired-end `bwa mem` (mem_pestat, mem_matesw, mem_pair, mem_sam_pe) with the -x read types.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R25c addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: lh3/bwa tag v0.7.17 (bwamem.c, bwamem_pair.c, bwamem_extra.c, bwa.c, ksw.c, fastmap.c), read as text.
// Oracle: the real `bwa index` + `bwa mem -t 1` (0.7.17-r1188; tools/review/oracles/B10/bwa_mem_sam_real_oracle.py). Every SAM record line is compared unchanged (all fields and tags).

using System.Globalization;
using System.Text.Json;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class BwaMem_SamPaired_Tests
{
    private static (BwaMemOptions Options, BwaMemSamOptions Sam) Parse(IReadOnlyList<string> args)
    {
        var opt = BwaMemOptions.Default;
        var sam = new BwaMemSamOptions();
        int x = args.ToList().IndexOf("-x");
        if (x >= 0) opt = BwaMemOptions.ForReadType(args[x + 1]);
        int scale = args.ToList().IndexOf("-A");
        if (scale >= 0) opt = opt.WithMatchScore(int.Parse(args[scale + 1], CultureInfo.InvariantCulture));
        var queue = new Queue<string>(args);
        int Int() => int.Parse(queue.Dequeue(), CultureInfo.InvariantCulture);
        while (queue.Count > 0)
        {
            string arg = queue.Dequeue();
            switch (arg)
            {
                case "-x" or "-A": queue.Dequeue(); break;
                case "-a": sam = sam with { AllAlignments = true }; break;
                case "-Y": sam = sam with { SoftClipSupplementary = true }; break;
                case "-M": sam = sam with { MarkSplitAsSecondary = true }; break;
                case "-5": sam = sam with { PrimaryIsLeftmost = true }; break;
                case "-q": sam = sam with { KeepSupplementaryMapq = true }; break;
                case "-P": sam = sam with { NoPairing = true }; break;
                case "-S": sam = sam with { NoRescue = true }; break;
                case "-C": sam = sam with { AppendComment = true }; break;
                case "-R": sam = sam with { ReadGroupLine = queue.Dequeue() }; break;
                case "-K": sam = sam with { BatchBases = Int() }; break;
                case "-I":
                    var v = queue.Dequeue().Split(',').Select(s => double.Parse(s, CultureInfo.InvariantCulture)).ToArray();
                    sam = sam with { InsertSize = new BwaMemInsertSize(v[0], v.Length > 1 ? v[1] : null, v.Length > 2 ? (int)v[2] : null, v.Length > 3 ? (int)v[3] : null) };
                    break;
                case "-h": opt = opt with { MaxXaHits = Int() }; break;
                case "-T": opt = opt with { MinOutputScore = Int() }; break;
                case "-U": opt = opt with { UnpairedPenalty = Int() }; break;
                case "-m": opt = opt with { MaxMateRescues = Int() }; break;
                case "-y": opt = opt with { MaxMemIntv = Int() }; break;
                case "-k": opt = opt with { MinSeedLength = Int() }; break;
                case "-w": opt = opt with { BandWidth = Int() }; break;
                case "-d": opt = opt with { ZDrop = Int() }; break;
                case "-c": opt = opt with { MaxOcc = Int() }; break;
                default: throw new InvalidOperationException("Unknown bwa option " + arg);
            }
        }

        return (opt, sam);
    }

    private static BwaMemRead Read(JsonElement r)
        => new(r[0].GetString()!, r[1].GetString()!, r[2].GetString(), r.GetArrayLength() > 3 ? r[3].GetString() : null);

    private sealed record Totals(int Units, int Records, int DifferentRecords, List<string> Examples, Dictionary<string, int> Features);

    private static Totals Run(string corpus, bool paired)
    {
        int units = 0, records = 0, different = 0;
        var examples = new List<string>();
        var features = new Dictionary<string, int>(StringComparer.Ordinal);
        void Count(string key) => features[key] = features.GetValueOrDefault(key) + 1;
        foreach (var row in OracleData.ReadRows(corpus))
        {
            var names = row.GetProperty("refs").EnumerateArray().Select(r => r[0].GetString()!).ToList();
            var index = new BwaMemIndex(names, row.GetProperty("refs").EnumerateArray().Select(r => r[1].GetString()!).ToList());
            var (opt, sam) = Parse(row.GetProperty("args").EnumerateArray().Select(a => a.GetString()!).ToList());
            var want = row.GetProperty("sam").EnumerateArray().Select(l => l.GetString()!).ToList();
            IEnumerable<BwaMemSamRecord> got;
            var readRows = row.GetProperty("reads").EnumerateArray().ToList();
            units += readRows.Count;
            if (paired)
            {
                var result = index.AlignPairedEnd(readRows.Select(p => (Read(p[0]), Read(p[1]))).ToList(), opt, sam);
                got = result.Pairs.SelectMany(p => p.First.Concat(p.Second));
                if (result.BatchStatistics.Count > 1) Count("batches");
            }
            else
            {
                got = index.AlignSingleEnd(readRows.Select(Read).ToList(), opt, sam).SelectMany(r => r);
            }

            var list = got.ToList();
            records += want.Count;
            for (int i = 0; i < Math.Max(list.Count, want.Count); i++)
            {
                string g = i < list.Count ? list[i].ToSamLine() : "<none>";
                string w = i < want.Count ? want[i] : "<none>";
                if (g == w) continue;
                different++;
                if (examples.Count < 6) examples.Add($"row {row.GetProperty("id").GetInt32()} {row.GetProperty("args")}\n  want {w}\n  got  {g}");
            }

            foreach (var rec in list)
            {
                if ((rec.Flag & 0x800) != 0) Count("supplementary");
                if ((rec.Flag & 0x100) != 0) Count("secondary");
                if ((rec.Flag & 0x2) != 0) Count("proper");
                if ((rec.Flag & 0x4) != 0) Count("unmapped");
                if (rec.Tag("XA") != null) Count("XA");
                if (rec.Tag("SA") != null) Count("SA");
                if (rec.Cigar.Contains('H')) Count("hardclip");
                if (rec.Cigar.Contains('D')) Count("deletion");
                if (rec.Cigar.Contains('I')) Count("insertion");
            }
        }

        return new Totals(units, records, different, examples, features);
    }

    private static void AssertEqual(Totals t, params string[] features)
    {
        Assert.Multiple(() =>
        {
            Assert.That(t.DifferentRecords, Is.Zero, () => string.Join("\n", t.Examples));
            foreach (string f in features) Assert.That(t.Features.GetValueOrDefault(f), Is.GreaterThan(0), f);
        });
    }

    [Test]
    public void SingleEnd_AllSamFields_MatchRealBwaMem()
    {
        var t = Run("bwa_mem_sam_r25c_se.jsonl", paired: false);
        Assert.That(t.Units, Is.GreaterThanOrEqualTo(10000));
        AssertEqual(t, "supplementary", "secondary", "unmapped", "XA", "SA", "hardclip", "deletion", "insertion");
    }

    [Test]
    public void SingleEnd_ReadTypes_LongReads_MatchRealBwaMem()
    {
        var t = Run("bwa_mem_sam_r25c_selong.jsonl", paired: false);
        Assert.That(t.Units, Is.GreaterThanOrEqualTo(300));
        AssertEqual(t, "SA", "deletion", "insertion");
    }

    [Test]
    public void PairedEnd_AllSamFields_MatchRealBwaMem()
    {
        var t = Run("bwa_mem_sam_r25c_pe.jsonl", paired: true);
        Assert.That(t.Units, Is.GreaterThanOrEqualTo(3000));
        AssertEqual(t, "supplementary", "secondary", "proper", "unmapped", "XA", "SA", "batches", "deletion", "insertion");
    }

    [Test]
    public void PairedEnd_MateRescue_IsExercised_AndSwitchingItOffChangesRecords()
    {
        int rowsWithRescue = 0, changed = 0;
        foreach (var row in OracleData.ReadRows("bwa_mem_sam_r25c_pe.jsonl"))
        {
            var (opt, sam) = Parse(row.GetProperty("args").EnumerateArray().Select(a => a.GetString()!).ToList());
            if (sam.NoRescue) continue;
            var names = row.GetProperty("refs").EnumerateArray().Select(r => r[0].GetString()!).ToList();
            var index = new BwaMemIndex(names, row.GetProperty("refs").EnumerateArray().Select(r => r[1].GetString()!).ToList());
            var pairs = row.GetProperty("reads").EnumerateArray().Select(p => (Read(p[0]), Read(p[1]))).ToList();
            var want = row.GetProperty("sam").EnumerateArray().Select(l => l.GetString()!).ToHashSet(StringComparer.Ordinal);
            var without = index.AlignPairedEnd(pairs, opt, sam with { NoRescue = true }).Pairs.SelectMany(p => p.First.Concat(p.Second)).ToList();
            int missing = without.Count(r => !want.Contains(r.ToSamLine()));
            changed += missing;
            if (missing > 0) rowsWithRescue++;
        }

        Assert.Multiple(() =>
        {
            Assert.That(rowsWithRescue, Is.GreaterThan(20));
            Assert.That(changed, Is.GreaterThan(100));
        });
    }

    [Test]
    public void PairedEnd_InsertSizeStatistics_OfAnExactLibrary()
    {
        // 30 FR pairs with fragments 290..319. mem_infer_dir measures between the two 5' ends, so the insert values are 289..318: percentiles sorted[(int)(.25 n + .499)] = 296, .75 -> 311,
        // proper-pair bounds p25 - 3 IQR = 251 and p75 + 3 IQR = 356 (wider than mean +- 4 std), mean 303.5, std sqrt((30^2 - 1) / 12); no pair in the other orientations.
        var random = new Random(5);
        string genome = new(Enumerable.Range(0, 5000).Select(_ => "ACGT"[random.Next(4)]).ToArray());
        var index = new BwaMemIndex(new[] { "g" }, new[] { genome });
        var pairs = new List<(BwaMemRead, BwaMemRead)>();
        for (int i = 0; i < 30; i++)
        {
            int start = 100 + i * 150, insert = 290 + i;
            string fragment = genome.Substring(start, insert);
            string second = new(fragment[^100..].Reverse().Select(c => "TGCA"["ACGT".IndexOf(c)]).ToArray());
            pairs.Add((new BwaMemRead($"p{i}/1", fragment[..100]), new BwaMemRead($"p{i}/2", second)));
        }

        var result = index.AlignPairedEnd(pairs);
        var stats = result.BatchStatistics.Single();

        Assert.Multiple(() =>
        {
            Assert.That(stats.Where(s => !s.Failed).Select(s => s.Orientation), Is.EqualTo(new[] { "FR" }));
            var fr = stats[1];
            Assert.That(fr.Mean, Is.EqualTo(303.5).Within(1e-9));
            Assert.That(fr.StandardDeviation, Is.EqualTo(Math.Sqrt((30.0 * 30 - 1) / 12)).Within(1e-9));
            Assert.That((fr.Low, fr.High), Is.EqualTo((251, 356)));
            var first = result.Pairs[0];
            Assert.That(first.First.Single().ToSamLine().Split('\t')[..9], Is.EqualTo(new[] { "p0", "99", "g", "101", "60", "100M", "=", "291", "290" }));
            Assert.That(first.Second.Single().Flag, Is.EqualTo(147));
            Assert.That(first.Second.Single().TemplateLength, Is.EqualTo(-290));
            Assert.That(first.First.Single().Tag("MC"), Is.EqualTo("100M"));
        });
    }

    [Test]
    public void ReadTypes_MatchScoreScaling_AndInputChecks()
    {
        var index = new BwaMemIndex(new[] { "r" }, new[] { "ACGTTGCAGGATCCAGTACGATTTACGCAGGACTAGCATCAG" });
        Assert.Multiple(() =>
        {
            Assert.That(BwaMemOptions.ForReadType(null), Is.EqualTo(BwaMemOptions.Default));
            Assert.That(BwaMemOptions.ForReadType("pbref"), Is.EqualTo(BwaMemOptions.PacBio));
            Assert.That((BwaMemOptions.PacBio.MinSeedLength, BwaMemOptions.PacBio.MinChainWeight, BwaMemOptions.Ont2D.MinSeedLength, BwaMemOptions.Ont2D.MinChainWeight), Is.EqualTo((17, 40, 14, 20)));
            Assert.That((BwaMemOptions.IntraContig.MismatchPenalty, BwaMemOptions.IntraContig.GapOpenDeletion, BwaMemOptions.IntraContig.ClipPenalty5), Is.EqualTo((9, 16, 5)));
            var scaled = BwaMemOptions.Default.WithMatchScore(2);
            Assert.That((scaled.MismatchPenalty, scaled.MinOutputScore, scaled.GapOpenInsertion, scaled.ZDrop, scaled.UnpairedPenalty), Is.EqualTo((8, 60, 12, 200, 34)));
            Assert.Throws<ArgumentException>(() => BwaMemOptions.ForReadType("illumina"));
            Assert.Throws<ArgumentException>(() => index.AlignPairedEnd(new[] { (new BwaMemRead("a", "ACGT"), new BwaMemRead("b", "ACGT")) }));
            Assert.Throws<ArgumentException>(() => index.AlignSingleEnd(new[] { new BwaMemRead("a", "ACGT", "II") }));
            Assert.Throws<ArgumentException>(() => index.AlignSingleEnd(new[] { new BwaMemRead("a", "ACGT") }, samOptions: new BwaMemSamOptions { ReadGroupLine = "@RG\\tSM:x" }));
            Assert.That(index.SamHeader(new BwaMemSamOptions { ReadGroupLine = "@RG\\tID:x" }), Is.EqualTo(new[] { "@SQ\tSN:r\tLN:42", "@RG\tID:x", "@PG\tID:bwa\tPN:bwa\tVN:0.7.17-r1188" }));
            var unmapped = index.AlignSingleEnd(new[] { new BwaMemRead("u/1", "acgtacgtnn", "ABCDEFGHIJ") })[0].Single();
            Assert.That(unmapped.ToSamLine(), Is.EqualTo("u\t4\t*\t0\t0\t*\t*\t0\t0\tACGTACGTNN\tABCDEFGHIJ\tAS:i:0\tXS:i:0"));
        });
    }
}
