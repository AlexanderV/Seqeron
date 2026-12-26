// ASSEMBLY-DBG-001 R26c (F2480-F2499) - the rest of `bwa mem`: ALT contigs (.alt, -j, pa tag, XA with ALT hits), -p smart pairing, -H, -V (XR), and reading the files of `bwa index`.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R26c addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: lh3/bwa tag v0.7.17 (bwamem.c, bwamem_pair.c, bwamem_extra.c, bwa.c, bntseq.c, bwt.c, fastmap.c), read as text.
// Oracle: the real `bwa index` + `bwa mem -t 1` (0.7.17-r1188; tools/review/oracles/B10/bwa_mem_r26c_oracle.py). Every SAM record line and every header line except @PG is compared unchanged.

using System.Globalization;
using System.Text.Json;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class BwaMem_AltIndex_Tests
{
    private static readonly string[] IndexExtensions = { "amb", "ann", "bwt", "pac", "sa" };

    private sealed record Arguments(BwaMemOptions Options, BwaMemSamOptions Sam, bool IgnoreAlt, bool Smart);

    private static Arguments Parse(JsonElement row)
    {
        var args = row.GetProperty("args").EnumerateArray().Select(a => a.GetString()!).ToList();
        var opt = BwaMemOptions.Default;
        var sam = new BwaMemSamOptions();
        var header = new List<string>();
        bool ignoreAlt = false, smart = false;
        int scale = args.IndexOf("-A");
        if (scale >= 0) opt = opt.WithMatchScore(int.Parse(args[scale + 1], CultureInfo.InvariantCulture));
        var queue = new Queue<string>(args);
        int Int() => int.Parse(queue.Dequeue(), CultureInfo.InvariantCulture);
        while (queue.Count > 0)
        {
            string arg = queue.Dequeue();
            switch (arg)
            {
                case "-A": queue.Dequeue(); break;
                case "-j": ignoreAlt = true; break;
                case "-p": smart = true; break;
                case "-a": sam = sam with { AllAlignments = true }; break;
                case "-Y": sam = sam with { SoftClipSupplementary = true }; break;
                case "-M": sam = sam with { MarkSplitAsSecondary = true }; break;
                case "-5": sam = sam with { PrimaryIsLeftmost = true }; break;
                case "-q": sam = sam with { KeepSupplementaryMapq = true }; break;
                case "-P": sam = sam with { NoPairing = true }; break;
                case "-S": sam = sam with { NoRescue = true }; break;
                case "-C": sam = sam with { AppendComment = true }; break;
                case "-V": sam = sam with { ReferenceCommentTag = true }; break;
                case "-H": header.Add(queue.Dequeue()); break;
                case "-R": sam = sam with { ReadGroupLine = queue.Dequeue() }; break;
                case "-K": sam = sam with { BatchBases = Int() }; break;
                case "-I":
                    var v = queue.Dequeue().Split(',').Select(s => double.Parse(s, CultureInfo.InvariantCulture)).ToArray();
                    sam = sam with { InsertSize = new BwaMemInsertSize(v[0], v[1]) };
                    break;
                case "-h":
                    var h = queue.Dequeue().Split(',').Select(s => int.Parse(s, CultureInfo.InvariantCulture)).ToArray();
                    opt = opt with { MaxXaHits = h[0], MaxXaHitsAlt = h.Length > 1 ? h[1] : h[0] };
                    break;
                case "-T": opt = opt with { MinOutputScore = Int() }; break;
                case "-U": opt = opt with { UnpairedPenalty = Int() }; break;
                case "-m": opt = opt with { MaxMateRescues = Int() }; break;
                case "-k": opt = opt with { MinSeedLength = Int() }; break;
                default: throw new InvalidOperationException("Unknown bwa option " + arg);
            }
        }

        header.AddRange(row.GetProperty("hdrfiles").EnumerateArray().SelectMany(f => f.GetString()!.Split('\n', StringSplitOptions.RemoveEmptyEntries)));
        if (header.Count != 0) sam = sam with { HeaderLines = header };
        return new Arguments(opt, sam, ignoreAlt, smart);
    }

    private static BwaMemRead Read(JsonElement r)
        => new(r[0].GetString()!, r[1].GetString()!, r[2].GetString(), r.GetArrayLength() > 3 ? r[3].GetString() : null);

    private static (List<string> Records, bool[] Paired) Align(BwaMemIndex index, JsonElement row, Arguments a)
    {
        var reads = row.GetProperty("reads").EnumerateArray().ToList();
        string mode = row.GetProperty("mode").GetString()!;
        if (mode == "pe")
        {
            var pe = index.AlignPairedEnd(reads.Select(p => (Read(p[0]), Read(p[1]))).ToList(), a.Options, a.Sam);
            return (pe.Pairs.SelectMany(p => p.First.Concat(p.Second)).Select(r => r.ToSamLine()).ToList(), Array.Empty<bool>());
        }

        if (a.Smart)
        {
            var smart = index.AlignSmartPairing(reads.Select(Read).ToList(), a.Options, a.Sam);
            return (smart.Reads.SelectMany(r => r).Select(r => r.ToSamLine()).ToList(), smart.Paired.ToArray());
        }

        return (index.AlignSingleEnd(reads.Select(Read).ToList(), a.Options, a.Sam).SelectMany(r => r).Select(r => r.ToSamLine()).ToList(), Array.Empty<bool>());
    }

    private static string WriteIndexFiles(JsonElement row, string directory)
    {
        string prefix = Path.Combine(directory, "ref.fa");
        foreach (string ext in IndexExtensions)
            File.WriteAllBytes($"{prefix}.{ext}", Convert.FromBase64String(row.GetProperty("files").GetProperty(ext).GetString()!));
        string alt = $"{prefix}.alt";
        if (row.GetProperty("alt").ValueKind == JsonValueKind.String) File.WriteAllText(alt, row.GetProperty("alt").GetString());
        else File.Delete(alt);
        return prefix;
    }

    private static BwaMemIndex BuildInMemory(JsonElement row, bool ignoreAlt)
    {
        var refs = row.GetProperty("refs").EnumerateArray().ToList();
        var alt = !ignoreAlt && row.GetProperty("alt").ValueKind == JsonValueKind.String ? BwaMemIndex.ParseAltFile(row.GetProperty("alt").GetString()!) : null;
        return new BwaMemIndex(refs.Select(r => r[0].GetString()!).ToList(), refs.Select(r => r[1].GetString()!).ToList(), refs.Select(r => r[2].GetString()).ToList(), alt);
    }

    private static Dictionary<string, int> Run(string corpus)
    {
        var features = new Dictionary<string, int>(StringComparer.Ordinal);
        void Count(string key, int by = 1) => features[key] = features.GetValueOrDefault(key) + by;
        var examples = new List<string>();
        int different = 0;
        string directory = Directory.CreateTempSubdirectory("bwa-r26c-").FullName;
        try
        {
            foreach (var row in OracleData.ReadRows(corpus))
            {
                var a = Parse(row);
                var want = row.GetProperty("sam").EnumerateArray().Select(l => l.GetString()!).ToList();
                var header = row.GetProperty("header").EnumerateArray().Select(l => l.GetString()!).ToList();
                header.Add("@PG\tID:bwa\tPN:bwa\tVN:0.7.17-r1188"); // the corpus keeps every header line of bwa but @PG, whose CL holds temporary paths
                var loaded = BwaMemIndex.Load(WriteIndexFiles(row, directory), a.IgnoreAlt);
                foreach (var (index, source) in new[] { (loaded, "disk"), (BuildInMemory(row, a.IgnoreAlt), "memory") })
                {
                    var (got, paired) = Align(index, row, a);
                    var gotHeader = index.SamHeader(a.Sam).SelectMany(l => l.Split('\n')).Where(l => l.Length != 0).ToList();
                    if (!gotHeader.SequenceEqual(header, StringComparer.Ordinal))
                    {
                        different++;
                        if (examples.Count < 6) examples.Add($"row {row.GetProperty("id")} {source} header {row.GetProperty("args")}\n  want {string.Join(" | ", header)}\n  got  {string.Join(" | ", gotHeader)}");
                    }

                    for (int i = 0; i < Math.Max(got.Count, want.Count); i++)
                    {
                        string g = i < got.Count ? got[i] : "<none>";
                        string w = i < want.Count ? want[i] : "<none>";
                        if (g == w) continue;
                        different++;
                        if (examples.Count < 6) examples.Add($"row {row.GetProperty("id")} {source} {row.GetProperty("args")}\n  want {w}\n  got  {g}");
                    }

                    if (source != "disk") continue;
                    Count("rows");
                    Count("records", want.Count);
                    Count("pairedReads", paired.Count(p => p));
                    Count("singleReadsInSmart", paired.Count(p => !p));
                    if (header.Exists(l => l.EndsWith("\tAH:*", StringComparison.Ordinal))) Count("AH");
                    foreach (string line in got)
                    {
                        if (line.Contains("\tpa:f:", StringComparison.Ordinal)) Count("pa");
                        if (line.Contains("\tXA:Z:", StringComparison.Ordinal)) Count("XA");
                        if (line.Contains("\tSA:Z:", StringComparison.Ordinal)) Count("SA");
                        if (line.Contains("\tXR:Z:", StringComparison.Ordinal)) Count("XR");
                        int flag = int.Parse(line.Split('\t')[1], CultureInfo.InvariantCulture);
                        if ((flag & 0x800) != 0 && !a.Sam.AllAlignments && line.Contains("_alt", StringComparison.Ordinal)) Count("supplementaryAlt");
                        if ((flag & 0x2) != 0) Count("proper");
                    }
                }
            }
        }
        finally
        {
            Directory.Delete(directory, recursive: true);
        }

        Assert.That(different, Is.Zero, () => string.Join("\n", examples));
        return features;
    }

    [Test]
    public void AltContigs_EveryHeaderAndRecordLine_MatchesRealBwaMem()
    {
        var f = Run("bwa_mem_r26c_alt.jsonl");
        Assert.Multiple(() =>
        {
            foreach (string key in new[] { "pa", "XA", "SA", "AH", "supplementaryAlt", "proper", "pairedReads" })
                Assert.That(f.GetValueOrDefault(key), Is.GreaterThan(0), key);
        });
    }

    [Test]
    public void SmartPairing_EveryRecordLine_MatchesRealBwaMem()
    {
        var f = Run("bwa_mem_r26c_smart.jsonl");
        Assert.Multiple(() =>
        {
            foreach (string key in new[] { "pairedReads", "singleReadsInSmart", "proper", "SA" })
                Assert.That(f.GetValueOrDefault(key), Is.GreaterThan(0), key);
        });
    }

    [Test]
    public void HeaderCommentAndIndexVariants_MatchRealBwaMem()
    {
        var f = Run("bwa_mem_r26c_hdr.jsonl");
        Assert.That(f.GetValueOrDefault("XR"), Is.GreaterThan(0));
    }

    [Test]
    public void ParseAltFile_ReadsTheFirstFieldAsBwaDoes()
    {
        // bns_restore: a field is taken at a tab / line break, the rest of the line is skipped, lines starting with '@' are ignored and a last field without a terminator is never looked up.
        Assert.That(BwaMemIndex.ParseAltFile("@HD\tVN:1.0\r\na\t0\tchr1\n\nb\r\nc x\t1\nd"), Is.EqualTo(new[] { "a", "b", "c x" }));
    }

    [Test]
    public void ApiAndLoadErrors()
    {
        var row = OracleData.ReadRows("bwa_mem_r26c_hdr.jsonl").First(r => r.GetProperty("alt").ValueKind == JsonValueKind.Null);
        string directory = Directory.CreateTempSubdirectory("bwa-r26c-").FullName;
        try
        {
            string prefix = WriteIndexFiles(row, directory);
            var index = BwaMemIndex.Load(prefix);
            var refs = row.GetProperty("refs").EnumerateArray().ToList();
            Assert.That(Enumerable.Range(0, index.ReferenceCount).Select(index.ReferenceName), Is.EqualTo(refs.Select(r => r[0].GetString())));
            Assert.That(Enumerable.Range(0, index.ReferenceCount).Select(index.ReferenceLength), Is.EqualTo(refs.Select(r => r[1].GetString()!.Length)));
            Assert.That(index.IsAltContig(0), Is.False);
            Assert.That(new BwaMemIndex(new[] { "a", "b" }, new[] { "ACGT", "ACGT" }, new[] { "(null)", "c d" }, new[] { "b", "z" }) is var m
                        && m.ReferenceComment(0).Length == 0 && m.ReferenceComment(1) == "c d" && !m.IsAltContig(0) && m.IsAltContig(1), Is.True);
            var bwt = File.ReadAllBytes(prefix + ".bwt");
            bwt[^8] ^= 1;
            File.WriteAllBytes(prefix + ".bwt", bwt);
            Assert.Throws<InvalidDataException>(() => BwaMemIndex.Load(prefix));
            File.Delete(prefix + ".sa");
            File.Delete(prefix + ".bwt");
            Assert.Throws<FileNotFoundException>(() => BwaMemIndex.Load(prefix));
            Assert.Throws<ArgumentException>(() => BwaMemIndex.Load(""));
        }
        finally
        {
            Directory.Delete(directory, recursive: true);
        }
    }
}
