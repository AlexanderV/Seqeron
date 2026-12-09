using System.IO.Compression;
using System.Security.Cryptography;
using System.Text;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ALIGN-MULTI-001 (audit R15-8, B09 F399): the index file of minimap2 2.26 (<c>-d</c>, <c>mm_idx_dump</c> / <c>mm_idx_load</c>: the <c>.mmi</c> bytes, the index in parts of <c>-I</c>, the bucket table in the slot order of khash 0.2.8, the packed sequence) and the
/// <c>[M::...]</c> progress log of <see cref="Minimap2Program"/> against the installed program, 990 command lines in three groups of 330 (TestData/Alignment/minimap2_index_oracle.jsonl.gz, scripts/alignment/generate_minimap2_index_oracle.py; every command line was run twice by
/// the generator and the two results compared byte for byte). <c>idx_dump</c>: the size and SHA-256 of every index file written (and the bytes themselves where small); <c>idx_load</c>: an index (truncated, extended with junk, joined from several runs, given with options that the
/// index overrides) read by the program, its standard output and log, and where the generator found it, the mapping from the index equal to the mapping from the FASTA; <c>log_lines</c>: the whole standard error with <see cref="Minimap2Log.Normalize"/> (times and memory
/// replaced, the occurrence limit of an index without minimizers replaced) and the exit status.
/// </summary>
[TestFixture]
public class Minimap2Index_Tests
{
    private static readonly Lazy<List<JsonElement>> Rows = new(Load);

    private static List<JsonElement> Load()
    {
        string name = "Seqeron.Genomics.Tests.TestData.Alignment.minimap2_index_oracle.jsonl.gz";
        using var stream = typeof(Minimap2Index_Tests).Assembly.GetManifestResourceStream(name) ?? throw new InvalidOperationException($"Embedded oracle '{name}' not found.");
        using var gz = new GZipStream(stream, CompressionMode.Decompress);
        using var reader = new StreamReader(gz);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0)
                rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static string Sha(byte[] b) => Convert.ToHexString(SHA256.HashData(b)).ToLowerInvariant();

    private static string[] Strings(JsonElement e) => [.. e.EnumerateArray().Select(x => x.GetString()!)];

    private static string Short(string s)
    {
        string t = s.Replace("\n", " || ");
        return t.Length > 600 ? t[..600] + "..." : t;
    }

    private static string? Problem(JsonElement r)
    {
        var text = new Dictionary<string, string>();
        var bin = new Dictionary<string, byte[]>();
        foreach (var f in r.GetProperty("files").EnumerateObject())
            if (f.Value.ValueKind == JsonValueKind.String)
                text[f.Name] = f.Value.GetString()!;
        var args = Strings(r.GetProperty("args"));
        string set = r.GetProperty("set").GetString()!;
        if (set == "idx_load")
        {
            // the input index: made by the port from the recorded command line, then altered as the generator altered the real one
            var data = Minimap2Program.Run(Strings(r.GetProperty("pre")), text, bin).BinaryFiles["i.mmi"];
            foreach (var m in r.GetProperty("mods").EnumerateArray())
            {
                string op = m.GetProperty("op").GetString()!;
                if (op == "truncate")
                    data = data[..m.GetProperty("n").GetInt32()];
                else if (op == "append")
                    data = [.. data, .. Convert.FromHexString(m.GetProperty("hex").GetString()!)];
                else
                    data = [.. data, .. Minimap2Program.Run(Strings(m.GetProperty("args")), text, bin).BinaryFiles["o.mmi"]];
            }

            if (Sha(data) != r.GetProperty("mmi_in").GetProperty("sha256").GetString())
                return "the input index differs from the program's";
            bin["i.mmi"] = data;
        }

        var res = Minimap2Program.Run(args, text, bin);
        if (res.StdOut != r.GetProperty("stdout").GetString())
            return $"stdout\n   expected {Short(r.GetProperty("stdout").GetString()!)}\n   actual   {Short(res.StdOut)}";
        if (res.ExitCode != r.GetProperty("exit").GetInt32())
            return $"exit {res.ExitCode}, expected {r.GetProperty("exit").GetInt32()}";
        string err = Minimap2Log.Normalize(res.StdErr);
        if (err != r.GetProperty("stderr").GetString())
            return $"stderr\n   expected {Short(r.GetProperty("stderr").GetString()!)}\n   actual   {Short(err)}";
        foreach (var o in r.GetProperty("outfiles").EnumerateObject())
            if (!res.Files.TryGetValue(o.Name, out var t) || t != o.Value.GetString())
                return $"file {o.Name} differs";
        var expected = r.GetProperty("mmi").EnumerateObject().ToList();
        if (res.BinaryFiles.Count != expected.Count)
            return $"{res.BinaryFiles.Count} index files, expected {expected.Count}";
        foreach (var o in expected)
        {
            if (!res.BinaryFiles.TryGetValue(o.Name, out var b))
                return $"index file {o.Name} missing";
            if (b.Length != o.Value.GetProperty("size").GetInt32() || Sha(b) != o.Value.GetProperty("sha256").GetString())
                return $"index file {o.Name} differs ({b.Length} bytes, expected {o.Value.GetProperty("size").GetInt32()})";
            if (o.Value.TryGetProperty("gz", out var gz))
            {
                using var ms = new MemoryStream(Convert.FromBase64String(gz.GetString()!));
                using var z = new GZipStream(ms, CompressionMode.Decompress);
                using var plain = new MemoryStream();
                z.CopyTo(plain);
                if (!plain.ToArray().AsSpan().SequenceEqual(b))
                    return $"index file {o.Name}: stored bytes differ";
            }
        }

        if (r.TryGetProperty("eq_fasta", out var eq) && eq.ValueKind == JsonValueKind.True)
        {
            var fromFasta = Minimap2Program.Run(Strings(r.GetProperty("fasta_args")), text, new Dictionary<string, byte[]>());
            if (fromFasta.StdOut != res.StdOut)
                return "the mapping from the index differs from the mapping from the FASTA";
        }

        return null;
    }

    private static void Check(string set, int cases)
    {
        var all = Rows.Value.Where(r => r.GetProperty("set").GetString() == set).ToList();
        Assert.That(all, Has.Count.EqualTo(cases), set);
        var failures = new List<string>();
        foreach (var r in all)
        {
            string? problem;
            try
            {
                problem = Problem(r);
            }
            catch (Exception ex) when (ex is not OperationCanceledException)
            {
                problem = $"{ex.GetType().Name}: {ex.Message}";
            }

            if (problem is not null)
                failures.Add($"{string.Join(' ', Strings(r.GetProperty("args")))}: {problem}");
        }

        Assert.That(failures, Is.Empty, $"{failures.Count} of {all.Count}:\n" + string.Join("\n", failures.Take(3)));
    }

    [Test] public void IndexDump_BytesOfEveryIndexFile_EqualMinimap2() => Check("idx_dump", 330);
    [Test] public void IndexLoad_ReadingAndMapping_EqualMinimap2() => Check("idx_load", 330);
    [Test] public void LogLines_NormalisedStandardError_EqualMinimap2() => Check("log_lines", 330);

    [Test]
    public void Oracle_RecordsIndexFilesOfSeveralParts()
    {
        // at least one command line of the oracle writes more than one index part (-I), so the multi-part layout is compared, not only a single part
        int multi = Rows.Value.Count(r => r.GetProperty("set").GetString() == "idx_dump" && r.GetProperty("args").EnumerateArray().Any(a => a.GetString() == "-I"));
        Assert.That(multi, Is.GreaterThan(20));
    }

    // ---- the pieces of the port ----

    private const string Reference = ">a\nGAGCCAAGGCGACATCCATCCGGGAGCCAAGGGCAGTAACCTCAATACTGAGCGGGCGATCTACAAGTTTCTAGC\n>b\nTTATCTAGAGAGTCACGGACCAGAGTGTCCCCCAGTATCTAGGATAGACGGGAGAGAAAGGTATGTTCTGCTCGAT\n";

    private static byte[] Dump(params string[] extra)
    {
        var files = new Dictionary<string, string> { ["r.fa"] = Reference };
        var res = Minimap2Program.Run([.. extra, "-d", "i.mmi", "r.fa"], files);
        return res.BinaryFiles["i.mmi"];
    }

    [Test]
    public void Dump_Header_HasMagicAndFiveWords()
    {
        var data = Dump("-k", "11", "-w", "5");
        Assert.That(Encoding.ASCII.GetString(data, 0, 3), Is.EqualTo("MMI"));
        Assert.That(data[3], Is.EqualTo(2));
        Assert.That(BitConverter.ToUInt32(data, 4), Is.EqualTo(5u), "w");
        Assert.That(BitConverter.ToUInt32(data, 8), Is.EqualTo(11u), "k");
        Assert.That(BitConverter.ToUInt32(data, 16), Is.EqualTo(2u), "number of sequences");
    }

    [Test]
    public void Dump_BucketBitsAboveTwiceK_AreClamped()
    {
        // mm_idx_gen: "if (k*2 < b) b = k*2"
        var data = Dump("-k", "4", "--bucket-bits", "14");
        Assert.That(BitConverter.ToUInt32(data, 12), Is.EqualTo(8u));
    }

    [Test]
    public void Dump_TwiceTheSameCommand_GivesTheSameBytes()
    {
        var first = Dump();
        Assert.That(Dump(), Is.EqualTo(first));
    }

    [Test]
    public void Load_TruncatedIndex_DoesNotThrowAndReportsNoMapping()
    {
        var data = Dump();
        var files = new Dictionary<string, string> { ["q.fa"] = ">q\nGAGCCAAGGCGACATCCATCCGGGAGCC\n" };
        foreach (int cut in new[] { 0, 3, 4, 10, 23, 24, 30, data.Length / 2, data.Length - 1 })
        {
            var res = Minimap2Program.Run(["i.mmi", "q.fa"], files, new Dictionary<string, byte[]> { ["i.mmi"] = data[..cut] });
            Assert.That(res.ExitCode, Is.AnyOf(0, 1), $"cut {cut}");
        }
    }

    [Test]
    public void Load_IndexEqualsFasta_SameMapping()
    {
        var files = new Dictionary<string, string> { ["r.fa"] = Reference, ["q.fa"] = ">q\nGAGCCAAGGCGACATCCATCCGGGAGCCAAGGGCAGTAACCTCAATACTGAGCGGGCGA\n" };
        var fromFasta = Minimap2Program.Run(["-c", "r.fa", "q.fa"], files);
        var fromIndex = Minimap2Program.Run(["-c", "i.mmi", "q.fa"], files, new Dictionary<string, byte[]> { ["i.mmi"] = Minimap2Program.Run(["-d", "i.mmi", "r.fa"], files).BinaryFiles["i.mmi"] });
        Assert.That(fromFasta.StdOut, Is.Not.Empty);
        Assert.That(fromIndex.StdOut, Is.EqualTo(fromFasta.StdOut));
    }

    [Test]
    public void Load_IndexWithoutSequences_RefusesBaseLevelAlignment()
    {
        var files = new Dictionary<string, string> { ["r.fa"] = Reference, ["q.fa"] = ">q\nGAGCCAAGGCGACATCCATCCGGGAGCC\n" };
        var noSeq = Minimap2Program.Run(["--idx-no-seq", "-d", "i.mmi", "r.fa"], files).BinaryFiles["i.mmi"];
        var res = Minimap2Program.Run(["-c", "i.mmi", "q.fa"], files, new Dictionary<string, byte[]> { ["i.mmi"] = noSeq });
        Assert.That(res.ExitCode, Is.Not.Zero);
        Assert.That(res.StdErr, Does.Contain("[ERROR] the prebuilt index doesn't contain sequences."));
    }

    [Test]
    public void Normalize_ReplacesStampsFooterAndEmptyIndexOccurrenceLimit()
    {
        string log = "[M::mm_idx_gen::0.002*2.33] collected minimizers\n[M::mm_mapopt_update::0.004*1.50] mid_occ = 1000000\n"
            + "[M::mm_idx_stat::0.003*1.90] distinct minimizers: 0 (-nan% are singletons); average occurrences: -nan; average spacing: inf; total length: 14\n[M::main] Real time: 0.123 sec; CPU: 0.456 sec; Peak RSS: 0.012 GB\n";
        string n = Minimap2Log.Normalize(log);
        Assert.That(n, Does.Contain("[M::mm_idx_gen::T*C] collected minimizers"));
        Assert.That(n, Does.Contain("[M::mm_mapopt_update::T*C] mid_occ = H"));
        Assert.That(n, Does.Contain("Real time: T sec; CPU: T sec; Peak RSS: M GB"));
        Assert.That(Minimap2Log.Normalize(log.Replace("1000000", "10")), Is.EqualTo(n), "the occurrence limit of an index without minimizers is not compared");
    }

    [Test]
    public void Normalize_KeepsOccurrenceLimitOfIndexWithMinimizers()
    {
        string log = "[M::mm_mapopt_update::0.004*1.50] mid_occ = 7\n[M::mm_idx_stat::0.003*1.90] distinct minimizers: 12 (50.00% are singletons); average occurrences: 1.5; average spacing: 5.0; total length: 90\n";
        Assert.That(Minimap2Log.Normalize(log), Does.Contain("mid_occ = 7"));
    }

    [Test]
    public void Normalize_NullLog_Throws() => Assert.Throws<ArgumentNullException>(() => Minimap2Log.Normalize(null!));

    [Test]
    public void IdxHash_PutGet_FindsEveryKeyAfterRehashes()
    {
        var h = new MinimapIdxHash();
        h.Resize(1);
        var rng = new Random(7);
        var keys = new List<ulong>();
        for (int i = 0; i < 5000; i++)
        {
            ulong key = (ulong)rng.NextInt64() << 1;
            uint slot = h.Put(key, out bool absent);
            if (absent)
            {
                keys.Add(key);
                h.SetKey(slot, key);
                h.SetValue(slot, key ^ 5);
            }
        }

        Assert.That(h.Size, Is.EqualTo((uint)keys.Count));
        foreach (ulong key in keys)
        {
            uint slot = h.Get(key);
            Assert.That(slot, Is.LessThan(h.End));
            Assert.That(h.ValueAt(slot), Is.EqualTo(key ^ 5));
        }

    }

    [Test]
    public void IdxHash_KeysEqualAboveBitZero_ShareASlot()
    {
        var h = new MinimapIdxHash();
        h.Resize(4);
        uint a = h.Put(10UL, out bool first);
        uint b = h.Put(11UL, out bool second);
        Assert.That(first, Is.True);
        Assert.That(second, Is.False, "idx_eq compares the keys above bit 0 only");
        Assert.That(b, Is.EqualTo(a));
    }

    [Test]
    public void IdxHash_EmptyTable_GetsNothing()
    {
        var h = new MinimapIdxHash();
        Assert.That(h.Get(42UL), Is.EqualTo(0u));
        Assert.That(h.Size, Is.EqualTo(0u));
    }

    [Test]
    public void IndexPart_LoadBadMagicOrShortHeader_ReturnsNull()
    {
        int pos = 0;
        Assert.That(MinimapIndexPart.Load([], ref pos), Is.Null);
        Assert.That(MinimapIndexPart.Load(Encoding.ASCII.GetBytes("MMI\u0001" + new string('\0', 40)), ref pos), Is.Null);
        Assert.That(MinimapIndexPart.Load([.. "MMI\u0002"u8.ToArray(), 1, 2, 3], ref pos), Is.Null);
        Assert.That(pos, Is.Zero);
    }

    [Test]
    public void IndexPart_DumpThenLoad_RoundTripsBytesTargetsAndNames()
    {
        var data = Dump("-k", "13", "-w", "6");
        int pos = 0;
        var part = MinimapIndexPart.Load(data, ref pos);
        Assert.That(part, Is.Not.Null);
        Assert.That(pos, Is.EqualTo(data.Length));
        Assert.That(part!.Dump(), Is.EqualTo(data));
        Assert.That(part.Names(), Is.EqualTo(new[] { "a", "b" }));
        Assert.That(part.Targets()[0], Is.EqualTo(Reference.Split('\n')[1]));
        Assert.That(part.K, Is.EqualTo(13));
        Assert.That(part.W, Is.EqualTo(6));
        var (distinct, singletons, occurrences, total) = part.Stat();
        Assert.That(distinct, Is.GreaterThan(0));
        Assert.That(singletons, Is.LessThanOrEqualTo(distinct));
        Assert.That(occurrences, Is.GreaterThanOrEqualTo((ulong)distinct));
        Assert.That(total, Is.EqualTo(Reference.Split('\n').Where(l => l.Length > 0 && l[0] != '>').Sum(l => l.Length)));
    }

    [Test]
    public void IndexPart_TrailingJunkAfterPart_IsLeftForTheNextPart()
    {
        var data = Dump();
        int pos = 0;
        var part = MinimapIndexPart.Load([.. data, 1, 2, 3], ref pos);
        Assert.That(part, Is.Not.Null);
        Assert.That(pos, Is.EqualTo(data.Length));
        Assert.That(MinimapIndexPart.Load([.. data, 1, 2, 3], ref pos), Is.Null);
    }
}
