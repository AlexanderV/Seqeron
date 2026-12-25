// ASSEMBLY-TRIM-001 B10 F2840-F2842 - the one cutadapt kernel (Infrastructure/CutadaptAlignment.cs) under the adapter cutter:
// huge error counts, empty k-mers of error counts >= 1 (cutadapt 4.4 vs 5.x), rightmost adapters, expected errors.
// Corpora: TestData/Assembly/cutadapt44_kernel_real.jsonl.gz (tools/review/oracles/B10/cutadapt44_kernel_real_oracle.py, REAL cutadapt 4.4)
//          and cutadapt_kmer_filter.tsv.gz (cutadapt_kmer_filter_oracle.py: real 4.4 KmerFinder; transcribed 5.2 _kmer_finder.pyx).
// Evidence: docs/Evidence/ASSEMBLY-TRIM-001-Evidence.md; TestSpec: tests/TestSpecs/ASSEMBLY-TRIM-001.md

using System.Globalization;
using System.Text.Json;
using Seqeron.Genomics.Infrastructure;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_CutadaptKernel_R32b_Tests
{
    private static string Trim(string read, string adapter, double errorRate, int minOverlap = 3, bool cutadapt44 = false,
        AdapterOption option = AdapterOption.Back)
        => TrimAdapters([read], ParseAdapters(adapter, option), errorRate, minOverlap, cutadapt44Scoring: cutadapt44)[0].Sequence;

    // F2840: the error count no longer sizes a loop (1e9 took about 10 s per adapter); the result is that of any count above the length.
    [TestCase(7.0)]
    [TestCase(1e9)]
    [TestCase(1e18)]
    [TestCase(double.PositiveInfinity)]
    [MaxTime(5000)]
    public void TrimAdapters_HugeErrorCount_IsFastAndMatchesTheAdapterLength(double errors)
    {
        // real cutadapt 4.4 `-a AGATCGG -e 7` and `-e 5000`: the whole read is removed
        Assert.That(Trim("ACGTACGTAGATC", "AGATCGG", errors), Is.EqualTo(""));
    }

    // A count above the adapter length is NOT capped for the aligner: an anchored / non-internal 5' adapter reads min(n, m + k) bases.
    // Real cutadapt 4.4 `-g ^A -e 1` and `-e 5` on CCACACCCG keep "CACACCCG" and "CACCCG".
    [Test]
    public void TrimAdapters_ErrorCountAboveTheLength_StillWidensTheQueryWindow()
    {
        Assert.Multiple(() =>
        {
            Assert.That(Trim("CCACACCCG", "^A", 1, cutadapt44: true, option: AdapterOption.Front), Is.EqualTo("CACACCCG"));
            Assert.That(Trim("CCACACCCG", "^A", 5, cutadapt44: true, option: AdapterOption.Front), Is.EqualTo("CACCCG"));
        });
    }

    [Test]
    public void RunCutadaptPipeline_UnreportableErrorCount_Throws()
    {
        var reads = new[] { new SequencingRead("r", "ACGTACGTAGATC") };
        var options = new CutadaptPipelineOptions { Adapters1 = ParseAdapters("AGATCGG", AdapterOption.Back), ErrorRate = 1e9 };
        Assert.That(() => RunCutadaptPipeline(reads, null, options), NUnit.Framework.Throws.ArgumentException.With.Message.Contains("too large for the report"));
    }

    // F2841: with error counts >= 1 the k-mer chunks include the empty string. cutadapt 4.4 (real, apt) finds it in every window and
    // empties the read; 5.x (shift-and) does not and keeps it.
    [TestCase("GTN", "AC", 2.0, 8)]
    [TestCase("T", "AC", 2.0, 8)]
    [TestCase("T", "A", 1.0, 5)]
    public void TrimAdapters_EmptyKmers_FollowTheSelectedCutadaptVersion(string read, string adapter, double errors, int minOverlap)
    {
        Assert.Multiple(() =>
        {
            Assert.That(Trim(read, adapter, errors, minOverlap), Is.EqualTo(read), "5.x (default)");
            Assert.That(Trim(read, adapter, errors, minOverlap, cutadapt44: true), Is.EqualTo(""), "4.4");
            var found = FindAdapterMatch(read, ParseAdapters(adapter, AdapterOption.Back), errors, minOverlap, cutadapt44Scoring: true);
            Assert.That(found, Is.Not.Null);
        });
    }

    [Test]
    public void KmerFilter_MatchesBothCutadaptVersions()
    {
        int rows = 0, different = 0;
        var failures = new List<string>();
        foreach (var line in ReadLines("cutadapt_kmer_filter.tsv"))
        {
            var p = line.Split('\t');
            bool Present(bool cutadapt44) => CutadaptKmerFilter.Create(p[0], int.Parse(p[1], CultureInfo.InvariantCulture),
                double.Parse(p[2], CultureInfo.InvariantCulture), p[3] == "1", p[4] == "1", p[5] == "1", false, false, cutadapt44)!.KmersPresent(p[6]);
            rows++;
            if (p[7] != p[8]) different++;
            if (Present(true) != (p[7] == "1") || Present(false) != (p[8] == "1")) failures.Add(line);
        }

        Assert.That(rows, Is.EqualTo(3000));
        Assert.That(different, Is.GreaterThan(200), "rows on which the two versions disagree");
        Assert.That(failures, Is.Empty, string.Join('\n', failures.Take(10)));
    }

    // F2842: RightmostFrontAdapter builds its k-mer finder as a BACK adapter on the reversed strings. Real cutadapt 4.4 empties "gaaa".
    [Test]
    public void TrimAdapters_RightmostFront_PartialAtTheStart()
        => Assert.That(Trim("gaaa", "ATGAAA;rightmost", 0, 4, option: AdapterOption.Front), Is.EqualTo(""));

    // cutadapt 5.x only: the rightmost 3' adapter is the mirror image of the regular 5' adapter (RightmostBackAdapter).
    [Test]
    public void TrimAdapters_RightmostBack_IsTheMirrorOfTheFrontAdapter()
    {
        var rng = new Random(2842);
        string Dna(int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        static string Mirror(string s) => string.Concat(s.Reverse());
        for (int c = 0; c < 500; c++)
        {
            string adapter = Dna(1 + rng.Next(9));
            double errors = new[] { 0, 0.2, 0.34, 1, 2 }[rng.Next(5)];
            int overlap = 1 + rng.Next(5);
            string read = (rng.Next(2) == 0 ? Dna(rng.Next(10)) + adapter + Dna(rng.Next(6)) : Dna(rng.Next(10)) + adapter[..rng.Next(adapter.Length + 1)]);
            string back = Trim(read, adapter + ";rightmost", errors, overlap);
            string front = Trim(Mirror(read), Mirror(adapter), errors, overlap, option: AdapterOption.Front);
            Assert.That(back, Is.EqualTo(Mirror(front)), $"{read} -a {adapter};rightmost -e {errors} -O {overlap}");
        }
    }

    [Test]
    public void TrimAdapters_Cutadapt44Mode_MatchesRealCutadapt44()
    {
        var rows = OracleData.ReadRows("cutadapt44_kernel_real.jsonl");
        Assert.That(rows.Count, Is.EqualTo(1500));
        var failures = new List<string>();
        int refused = 0;
        foreach (var row in rows)
        {
            var args = row.GetProperty("args").EnumerateArray().Select(a => a.GetString()!).ToList();
            string Value(string flag) => args[args.IndexOf(flag) + 1];
            var specs = ParseAdapters(args[1], args[0] switch { "-a" => AdapterOption.Back, "-g" => AdapterOption.Front, _ => AdapterOption.Anywhere });
            var reads = row.GetProperty("reads").EnumerateArray().Select(r => r.GetString()!).ToList();
            IReadOnlyList<AdapterTrimmedRead> Run() => TrimAdapters(reads, specs, double.Parse(Value("-e"), CultureInfo.InvariantCulture),
                int.Parse(Value("-O"), CultureInfo.InvariantCulture), int.Parse(Value("-n"), CultureInfo.InvariantCulture),
                indels: !args.Contains("--no-indels"), cutadapt44Index: true, cutadapt44Scoring: true);
            if (row.GetProperty("out").ValueKind == JsonValueKind.Null)
            {
                refused++;
                Assert.That(() => Run(), NUnit.Framework.Throws.ArgumentException, string.Join(' ', args));
                continue;
            }

            var got = Run();
            var want = row.GetProperty("out").EnumerateArray().Select(r => r.GetString()!).ToList();
            for (int i = 0; i < reads.Count; i++)
                if (got[i].Sequence != want[i])
                    failures.Add($"{string.Join(' ', args)} | {reads[i]}: got {got[i].Sequence}, cutadapt {want[i]}");
        }

        Assert.That(refused, Is.GreaterThan(10), "option sets cutadapt refuses");
        Assert.That(failures, Is.Empty, $"{failures.Count} reads differ:\n{string.Join('\n', failures.Take(15))}");
    }

    // cutadapt expected_errors.h SCORE_TO_ERROR_RATE (q = 0..93) is bit for bit the Core conversion the pipeline now sums.
    [Test]
    public void PhredToErrorProbability_EqualsCutadaptsTable()
    {
        const string table =
            "1.0 0.7943282347242815 0.6309573444801932 0.5011872336272722 0.3981071705534972 0.31622776601683794 0.251188643150958 0.19952623149688797 " +
            "0.15848931924611134 0.12589254117941673 0.1 0.07943282347242814 0.06309573444801933 0.05011872336272722 0.039810717055349734 " +
            "0.03162277660168379 0.025118864315095794 0.0199526231496888 0.015848931924611134 0.012589254117941675 0.01 0.007943282347242814 " +
            "0.00630957344480193 0.005011872336272725 0.003981071705534973 0.0031622776601683794 0.0025118864315095794 0.001995262314968879 " +
            "0.001584893192461114 0.0012589254117941675 0.001 0.0007943282347242813 0.000630957344480193 0.0005011872336272725 " +
            "0.00039810717055349735 0.00031622776601683794 0.00025118864315095795 0.00019952623149688788 0.00015848931924611142 " +
            "0.00012589254117941674 0.0001 7.943282347242822E-05 6.309573444801929E-05 5.011872336272725E-05 3.9810717055349695E-05 " +
            "3.1622776601683795E-05 2.5118864315095822E-05 1.9952623149688786E-05 1.584893192461114E-05 1.2589254117941661E-05 1E-05 " +
            "7.943282347242822E-06 6.30957344480193E-06 5.011872336272725E-06 3.981071705534969E-06 3.162277660168379E-06 2.5118864315095823E-06 " +
            "1.9952623149688787E-06 1.584893192461114E-06 1.2589254117941661E-06 1E-06 7.943282347242822E-07 6.30957344480193E-07 " +
            "5.011872336272725E-07 3.981071705534969E-07 3.162277660168379E-07 2.5118864315095823E-07 1.9952623149688787E-07 1.584893192461114E-07 " +
            "1.2589254117941662E-07 1E-07 7.943282347242822E-08 6.30957344480193E-08 5.011872336272725E-08 3.981071705534969E-08 " +
            "3.162277660168379E-08 2.511886431509582E-08 1.9952623149688786E-08 1.5848931924611143E-08 1.2589254117941661E-08 1E-08 " +
            "7.943282347242822E-09 6.309573444801943E-09 5.011872336272715E-09 3.981071705534969E-09 3.1622776601683795E-09 2.511886431509582E-09 " +
            "1.9952623149688828E-09 1.584893192461111E-09 1.2589254117941663E-09 1E-09 7.943282347242822E-10 6.309573444801942E-10 5.011872336272714E-10";
        var expected = table.Split(' ').Select(s => BitConverter.DoubleToInt64Bits(double.Parse(s, CultureInfo.InvariantCulture))).ToArray();
        var actual = Enumerable.Range(0, 94).Select(q => BitConverter.DoubleToInt64Bits(Seqeron.Genomics.Core.QualitySequence.PhredToErrorProbability((byte)q))).ToArray();
        Assert.That(actual, Is.EqualTo(expected));
    }

    private static IEnumerable<string> ReadLines(string name)
    {
        var assembly = typeof(SequenceAssembler_CutadaptKernel_R32b_Tests).Assembly;
        string resource = assembly.GetManifestResourceNames().Single(n => n.EndsWith(name + ".gz", StringComparison.Ordinal));
        using var reader = new StreamReader(new System.IO.Compression.GZipStream(assembly.GetManifestResourceStream(resource)!, System.IO.Compression.CompressionMode.Decompress));
        while (reader.ReadLine() is { } line)
            yield return line;
    }
}
