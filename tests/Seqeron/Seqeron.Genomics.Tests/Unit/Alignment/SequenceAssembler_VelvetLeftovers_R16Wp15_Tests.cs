// B10 R16-WP15 (F1480-F1484): the Velvet leftovers of R15b against the REAL velveth / velvetg 1.2.10 (apt package velvet 1.2.10+dfsg1-8) and the real glibc qsort.
//  F1480 strand-specific graphs whose reads start with A^k: the node k-mer table (kmerOccurenceTable.c: stable sort, run offsets, binary search) finds the FIRST of two nodes that spell a k-mer (F1255 closed);
//  F1482 fixed buffers of readSAMFile / readBAMFile (opt-in emulatePackagedFixedBuffers);
//  F1483 read files: -fasta/-fastq/-raw (.gz), -fmtAuto, -separate, -interleaved, the Sequences file (importReadSet);
//  F1484 glibc qsort order of the strand-specific reference-coordinate table (compareRefCoords is not a strict weak order).
// Oracles: tools/review/oracles/B10/velvet_strand_polya_real_oracle.py, velvet_sam_limits_real_oracle.py, velvet_read_formats_real_oracle.py, velvet_sam_strand_refs_real_oracle.py, glibc_qsort_oracle.py.

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_VelvetLeftovers_R16Wp15_Tests
{
    private static string Rc(string s) => string.Concat(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => c }));

    private static List<string> CanonSorted(IEnumerable<string> contigs) => contigs.Select(c => { string r = Rc(c); return string.CompareOrdinal(c, r) <= 0 ? c : r; }).OrderBy(x => x, StringComparer.Ordinal).ToList();

    private static List<string> Strings(JsonElement e) => e.EnumerateArray().Select(x => x.GetString()!).ToList();

    // ------------------------------------------------------------------ F1480

    private static List<JsonElement> PolyARows() => OracleData.ReadRows("velvet_strand_polya_real_oracle.jsonl");

    private static (List<PebbleLibrary> Libraries, double? Cutoff, bool Auto) Setup(JsonElement r, int readCount)
    {
        var libs = r.GetProperty("paired").GetBoolean()
            ? [new PebbleLibrary(Enumerable.Range(0, readCount / 2).Select(i => (2 * i, 2 * i + 1)).ToList(), r.GetProperty("ins").GetInt32(), r.GetProperty("sd").GetInt32())]
            : new List<PebbleLibrary>();
        string cut = r.GetProperty("cut").GetString()!;
        return (libs, cut == "auto" ? null : double.Parse(cut), cut == "auto");
    }

    /// <summary>Rows where two nodes of the pre-graph spell the same k-mer (A^k beside its twin T^k): the case that made 3 of 6 rows of F1255 differ.</summary>
    private static bool HasDuplicateKmer(JsonElement r)
    {
        int k = r.GetProperty("k").GetInt32();
        var seen = new Dictionary<string, int>(StringComparer.Ordinal);
        string[] lines = r.GetProperty("pregraph").GetString()!.Split('\n');
        for (int i = 1; i + 1 < lines.Length; i++)
        {
            if (!lines[i].StartsWith("NODE", StringComparison.Ordinal))
                continue;
            int node = int.Parse(lines[i].Split('\t')[1]);
            string s = lines[i + 1];
            for (int j = 0; j + k <= s.Length; j++)
                if (seen.TryGetValue(s.Substring(j, k), out int other) && other != node)
                    return true;
                else
                    seen.TryAdd(s.Substring(j, k), node);
        }

        return false;
    }

    [Test]
    public void StrandPolyACorpus_HasTheDocumentedShape()
    {
        var rows = PolyARows();
        Assert.Multiple(() =>
        {
            Assert.That(rows, Has.Count.EqualTo(60));
            Assert.That(rows.Count(r => r.GetProperty("paired").GetBoolean()), Is.GreaterThanOrEqualTo(45));
            Assert.That(rows.Count(HasDuplicateKmer), Is.GreaterThanOrEqualTo(20), "rows on which the first-of-group lookup decides");
            Assert.That(rows.All(r => r.GetProperty("contigs").GetArrayLength() > 0), Is.True);
        });
    }

    /// <summary>F1480: Roadmaps and PreGraph of the strand-specific A^k / T^k rows equal the real files (they already did in F1250).</summary>
    [Test]
    public void StrandPolyA_RoadmapsAndPreGraph_EqualRealVelvet()
    {
        foreach (var r in PolyARows())
        {
            var reads = Strings(r.GetProperty("reads"));
            var (libs, _, _) = Setup(r, reads.Count);
            var options = SequenceAssembler.MakeVelvetReadOptions(libs, null, null, true, 0, int.MaxValue, reads.Count);
            var (roadmaps, preGraph) = SequenceAssembler.VelvetReferenceStages(reads, r.GetProperty("k").GetInt32(), 0, true, options);
            string name = r.GetProperty("name").GetString()!;
            Assert.That(roadmaps, Is.EqualTo(r.GetProperty("roadmaps").GetString()), name + " Roadmaps");
            Assert.That(preGraph, Is.EqualTo(r.GetProperty("pregraph").GetString()), name + " PreGraph");
        }
    }

    /// <summary>F1480 (F1255 closed): the contigs of every row equal the real velvetg's, with the published text (default) and with the packaged-binary emulation of F1190 alike (these rows do not reach the unguarded read).</summary>
    [TestCase(false)]
    [TestCase(true)]
    public void StrandPolyA_Contigs_EqualRealVelvetg(bool emulateUnguardedRead)
    {
        foreach (var r in PolyARows())
        {
            var reads = Strings(r.GetProperty("reads"));
            var (libs, cut, auto) = Setup(r, reads.Count);
            var contigs = SequenceAssembler.ResolveRepeatsWithLibraries(reads, libs, r.GetProperty("k").GetInt32(), null, coverageCutoff: cut, autoCoverageCutoff: auto, coverageMask: 0,
                strandSpecific: true, emulatePackagedVelvetgUnguardedRead: emulateUnguardedRead);
            Assert.That(CanonSorted(contigs), Is.EqualTo(CanonSorted(Strings(r.GetProperty("contigs")))), r.GetProperty("name").GetString());
        }
    }

    /// <summary>F1480: the minimal case found by delta-debugging the first differing row of F1255 (4 pairs, 8 reads, k = 17): the real velvetg keeps one contig of 80 bp, the old last-recorded lookup gave an extra 92-bp contig.</summary>
    [Test]
    public void StrandPolyA_MinimalReproduction_GivesTheRealContig()
    {
        string[] reads =
        [
            "AACTTGAAGCACCCGGTTGCTAAAGAAGGTATGATGCGTTGTCAACTGCTAAGGCAACTATCTTGGAAGGCGACG",
            "AAAAAAAAAAAAAAAAATGTGATCCTTTGGTCCTCGTTGTTTCTGGAGATAGCTACCATACCAAATTCTGCCAGTGATTTCCCGGAACCCTA",
            "CCTACGCAAATAGTAAACCGCTTACGTCTGCAACAATAGGGTATGCGCAACTCACGCGGATTACATAGGATTGGT",
            "CAGTTGACAACGCATCATACCTTCTTTAGCAACCGGGTGCTTCAAGTTGCATTTGGTTTTTGCCAGAGCCGTGGT",
            "AAAAAAAAAAAAAAAAATCTTAGTAAGAATAACGTCCAGTCGAAGGTAATGACTCTACGAGCAAGGAATTCGAAACCTACGCAAATAGTAAA",
            "ACCTTCTTTAGCAACCGGGTGCTTCAAGTTGCATTTGGTTTTTGCCAGAGCCGTGGTCATTTTAGTGAATCGATA",
            "AAATGACCACGGCTCTGGCAAAAACCAAATGCAACTTGAAGCACCCGGTTGCTAAAGAAGGTATGATGCGTTGTC",
            "AAAAAAAAAAAAAAAAAGCAGATGTGATCCTTTGGTCCTCGTTGTTTCTGGAGATAGCTACCATACCAAATTCTGCCAGTGATTTCCCGGAA",
        ];
        var libs = new List<PebbleLibrary> { new(Enumerable.Range(0, 4).Select(i => (2 * i, 2 * i + 1)).ToList(), 200, 20) };
        var contigs = SequenceAssembler.ResolveRepeatsWithLibraries(reads, libs, 17, null, autoCoverageCutoff: true, strandSpecific: true);
        Assert.That(contigs, Has.Count.EqualTo(1));
        Assert.That(CanonSorted(contigs)[0], Has.Length.EqualTo(80));
    }

    /// <summary>
    /// A23-16 (expected-difference rows): on the 51 frozen real assemblies of F1190 the published, guarded text of cleanUpRedundancy differs from the packaged velvetg on exactly 41 rows (the undefined unguarded
    /// read of the binary), so those rows are frozen as differences with their F-number - a change of the default flips this test deliberately; the opt-in emulation equals the binary on all 51.
    /// </summary>
    [Test]
    public void PublishedText_DiffersFromTheRealBinary_OnTheFrozenF1190Rows()
    {
        var rows = OracleData.ReadRows("velvet_polyA_loop_real_oracle.jsonl");
        int differing = 0;
        foreach (var r in rows)
        {
            var reads = Strings(r.GetProperty("reads"));
            int k = r.GetProperty("k").GetInt32();
            var real = CanonSorted(Strings(r.GetProperty("contigs")));
            var emulated = SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], k, null, coverageCutoff: 0, autoCoverageCutoff: false, minContigLength: 0, coverageMask: 0, emulatePackagedVelvetgUnguardedRead: true);
            var published = SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], k, null, coverageCutoff: 0, autoCoverageCutoff: false, minContigLength: 0, coverageMask: 0, emulatePackagedVelvetgUnguardedRead: false);
            Assert.That(CanonSorted(emulated), Is.EqualTo(real), "F1190 emulation, " + r.GetProperty("name").GetString());
            if (!CanonSorted(published).SequenceEqual(real))
                differing++;
        }

        Assert.That(differing, Is.EqualTo(41), "F1190: rows where the published guarded text differs from the packaged velvetg (explicit published-text mode; the default is the packaged binary since R24a)");
    }

    // ------------------------------------------------------------------ F1482

    private static List<JsonElement> LimitRows() => OracleData.ReadRows("velvet_sam_limits_real_oracle.jsonl");

    private static VelvetAlignmentReads ReadLimitRow(JsonElement r, bool emulate)
    {
        var headers = Strings(r.GetProperty("refheaders"));
        bool paired = r.GetProperty("paired").GetBoolean();
        if (r.GetProperty("kind").GetString() == "sam")
            return VelvetAlignmentReader.ReadSam(Strings(r.GetProperty("sam")), headers, paired, false, true, emulate);
        using var ms = new MemoryStream(Convert.FromBase64String(r.GetProperty("bam").GetString()!));
        return VelvetAlignmentReader.ReadBam(ms, headers, paired, false, true, emulate);
    }

    [Test]
    public void SamLimitsCorpus_HasTheDocumentedShape()
    {
        var rows = LimitRows();
        Assert.Multiple(() =>
        {
            Assert.That(rows.Count(r => r.GetProperty("exit").GetInt32() == -11), Is.GreaterThanOrEqualTo(6), "SAM lines the real velveth dies on (SIGSEGV)");
            Assert.That(rows.Count(r => r.GetProperty("exit").GetInt32() == -6), Is.GreaterThanOrEqualTo(8), "BAM records the real velveth aborts on (SIGABRT)");
            Assert.That(rows.Count(r => r.GetProperty("exit").GetInt32() == 0 && r.GetProperty("what").GetString() == "cigar"), Is.GreaterThanOrEqualTo(4));
        });
    }

    /// <summary>F1482: with emulatePackagedFixedBuffers the reader throws on exactly the inputs the real velveth dies on (SAM line of 4999 or more characters; BAM read or CIGAR text of 5000 or more) and reads the others as the real Sequences file.</summary>
    [Test]
    public void FixedBuffers_Emulation_MatchesTheRealOutcome()
    {
        foreach (var r in LimitRows())
        {
            string label = $"{r.GetProperty("kind").GetString()} {r.GetProperty("what").GetString()} {r.GetProperty("size").GetInt32()}";
            if (r.GetProperty("exit").GetInt32() != 0)
            {
                Assert.Throws<InvalidOperationException>(() => ReadLimitRow(r, true), label);
                continue;
            }

            var got = ReadLimitRow(r, true);
            var rows = r.GetProperty("seqs").EnumerateArray().ToList();
            Assert.That(got.Sequences, Has.Count.EqualTo(rows.Count), label);
            for (int i = 0; i < rows.Count; i++)
            {
                Assert.That(got.Names[i], Is.EqualTo(rows[i][0].GetString()), label);
                Assert.That(got.Categories[i], Is.EqualTo(rows[i][1].GetInt32()), label);
                Assert.That(got.Sequences[i], Is.EqualTo(rows[i][2].GetString()), label);
                Assert.That(got.Mappings[i].Select(m => (m.ReferenceId, m.Position)).ToList(), Is.EqualTo(rows[i][3].EnumerateArray().Select(m => (m[0].GetInt32(), (long)m[1].GetInt32())).ToList()), label);
            }
        }
    }

    /// <summary>F1482: the default has no limit on the line / read length (the packaged binary's crash is an explicit opt-in): the rows the real velveth dies on read to their full reads.</summary>
    [Test]
    public void FixedBuffers_Default_ReadsTheLongRecords()
    {
        int checkedRows = 0;
        foreach (var r in LimitRows().Where(r => r.GetProperty("exit").GetInt32() != 0))
        {
            var got = ReadLimitRow(r, false);
            Assert.That(got.Sequences.Max(s => s.Length), Is.GreaterThanOrEqualTo(r.GetProperty("what").GetString() == "cigar" ? 1000 : 2000));
            checkedRows++;
        }

        Assert.That(checkedRows, Is.GreaterThan(10));
    }

    [Test]
    public void FixedBuffers_SamContinuationPiece_IsAHeaderWhenItStartsWithAt_AndACrashOtherwise()
    {
        // 4998-character line + newline = 4999 characters: one fgets piece, accepted; 4999 characters: the "\n" alone is the second piece (strtok gives one token: sscanf(NULL) crash)
        string Line(int chars)
        {
            string seq = new('A', 40);
            string head = $"x\t0\tchr1\t1\t60\t40M\t*\t0\t0\t{seq}\t";
            return head + new string('I', chars - head.Length);
        }

        Assert.That(VelvetAlignmentReader.ReadSam([Line(4998)], ["chr1"], emulatePackagedFixedBuffers: true).Sequences, Has.Count.EqualTo(1));
        Assert.Throws<InvalidOperationException>(() => VelvetAlignmentReader.ReadSam([Line(4999)], ["chr1"], emulatePackagedFixedBuffers: true));
        // a quality string starting with '@' continues as a header line and is skipped: the continuation piece of a 7000-character quality is not a record
        string head2 = $"x\t0\tchr1\t1\t60\t40M\t*\t0\t0\t{new string('A', 40)}\t";
        string longLine = head2 + new string('I', 4999 - head2.Length) + "@" + new string('I', 1900);
        Assert.That(VelvetAlignmentReader.ReadSam([longLine], ["chr1"], emulatePackagedFixedBuffers: true).Sequences, Has.Count.EqualTo(1));
    }

    // ------------------------------------------------------------------ F1484

    [Test]
    public void GlibcMergeSort_EqualsTheRealGlibcQsort_OnInconsistentComparators()
    {
        var rows = OracleData.ReadRows("glibc_qsort_oracle.jsonl");
        Assert.That(rows, Has.Count.EqualTo(120));
        int refcoords = 0, nonStable = 0;
        foreach (var r in rows)
        {
            string name = r.GetProperty("name").GetString()!;
            var expected = r.GetProperty("order").EnumerateArray().Select(x => x.GetInt32()).ToList();
            var items = r.GetProperty("items").EnumerateArray().ToList();
            int[] indexes = Enumerable.Range(0, items.Count).ToArray();
            if (r.GetProperty("kind").GetString() == "ints")
            {
                GlibcMergeSort.Sort(indexes, (a, b) => items[a].GetInt32().CompareTo(items[b].GetInt32()));
            }
            else
            {
                refcoords++;
                GlibcMergeSort.Sort(indexes, (a, b) => CompareRefCoords(items[a], items[b]));
                var linq = Enumerable.Range(0, items.Count).OrderBy(i => i, Comparer<int>.Create((a, b) => CompareRefCoords(items[a], items[b]))).ToList();
                if (!linq.SequenceEqual(expected))
                    nonStable++;
            }

            Assert.That(indexes, Is.EqualTo(expected), name);
        }

        Assert.That(refcoords, Is.GreaterThan(80));
        Assert.That(nonStable, Is.GreaterThan(0), "LINQ OrderBy gives another order on at least one inconsistent input");
    }

    private static int CompareRefCoords(JsonElement a, JsonElement b)
    {
        int comp = string.CompareOrdinal(a[0].GetString(), b[0].GetString());
        if (comp != 0)
            return comp;
        long aStart = a[1].GetInt64(), aFinish = a[2].GetInt64(), bStart = b[1].GetInt64(), bFinish = b[2].GetInt64();
        int aPositive = a[3].GetInt32(), bPositive = b[3].GetInt32();
        if (aPositive != bPositive)
            return aPositive > bPositive ? 1 : 0;
        if (aFinish > -1 && aFinish < bStart)
            return -1;
        if (bFinish > -1 && aStart > bFinish)
            return 1;
        return 0;
    }

    /// <summary>F1484: the Sequences file of a real -strand_specific -sam run (M lines: signed reference id and position) equals the port's for headers of mixed strands; rows with overlapping coordinates are refused by both.</summary>
    [Test]
    public void StrandSpecificReferenceTable_EqualsTheRealSequencesFile()
    {
        var rows = OracleData.ReadRows("velvet_sam_strand_refs_real_oracle.jsonl");
        int compared = 0, refused = 0, mapped = 0;
        foreach (var r in rows)
        {
            var sam = Strings(r.GetProperty("sam"));
            var headers = Strings(r.GetProperty("refheaders"));
            string name = r.GetProperty("name").GetString()!;
            if (r.GetProperty("exit").GetInt32() != 0)
            {
                Assert.Throws<ArgumentException>(() => VelvetAlignmentReader.ReadSam(sam, headers, false, true, true), name);
                refused++;
                continue;
            }

            var got = VelvetAlignmentReader.ReadSam(sam, headers, false, true, true);
            var expected = r.GetProperty("seqs").EnumerateArray().ToList();
            Assert.That(got.Sequences, Has.Count.EqualTo(expected.Count), name);
            for (int i = 0; i < expected.Count; i++)
            {
                Assert.That(got.Sequences[i], Is.EqualTo(expected[i][2].GetString()), name);
                var maps = expected[i][3].EnumerateArray().Select(m => (m[0].GetInt32(), (long)m[1].GetInt32())).ToList();
                Assert.That(got.Mappings[i].Select(m => (m.ReferenceId, m.Position)).ToList(), Is.EqualTo(maps), $"{name} read {i}");
                mapped += maps.Count;
            }

            compared++;
        }

        Assert.Multiple(() =>
        {
            Assert.That(compared, Is.GreaterThanOrEqualTo(12));
            Assert.That(refused, Is.GreaterThanOrEqualTo(10));
            Assert.That(mapped, Is.GreaterThan(200));
        });
    }

    // ------------------------------------------------------------------ F1483

    private static List<VelvetReadFile> FilesOf(JsonElement row) => row.GetProperty("files").EnumerateArray().Select(f => new VelvetReadFile(
        Convert.FromBase64String(f.GetProperty("content").GetString()!),
        f.GetProperty("fmt").GetString() switch { "fasta" => VelvetReadFormat.Fasta, "fastq" => VelvetReadFormat.Fastq, "raw" => VelvetReadFormat.Raw, "rawgz" => VelvetReadFormat.RawGz, _ => VelvetReadFormat.Auto },
        f.GetProperty("cat").GetInt32(),
        f.GetProperty("mate").ValueKind == JsonValueKind.Null ? null : Convert.FromBase64String(f.GetProperty("mate").GetString()!))).ToList();

    [Test]
    public void ReadFormatsCorpus_HasTheDocumentedShape()
    {
        var rows = OracleData.ReadRows("velvet_read_formats_real_oracle.jsonl");
        Assert.Multiple(() =>
        {
            Assert.That(rows, Has.Count.EqualTo(72));
            Assert.That(rows.Count(r => r.GetProperty("exit").GetInt32() == 0), Is.GreaterThanOrEqualTo(55));
            Assert.That(rows.Count(r => r.GetProperty("exit").GetInt32() == 1), Is.GreaterThanOrEqualTo(8), "inputs velveth refuses");
            Assert.That(rows.Count(r => r.GetProperty("cmd").GetString()!.Contains("-separate")), Is.GreaterThanOrEqualTo(12));
            Assert.That(rows.Count(r => r.GetProperty("cmd").GetString()!.Contains("-fmtAuto")), Is.GreaterThanOrEqualTo(6));
            Assert.That(rows.Count(r => r.GetProperty("cmd").GetString()!.Contains("-raw.gz")), Is.GreaterThanOrEqualTo(6));
        });
    }

    /// <summary>F1483: the Sequences file of every accepted call equals the real one byte for byte (names, categories, 60-column lines, the empty line after a multiple of 60, upper case, N for everything else); refused inputs throw; the Roadmaps of single-category rows equal the real file.</summary>
    [Test]
    public void ReadFiles_SequencesFile_EqualsRealVelveth()
    {
        int accepted = 0, refused = 0, roadmaps = 0;
        foreach (var r in OracleData.ReadRows("velvet_read_formats_real_oracle.jsonl"))
        {
            string name = r.GetProperty("name").GetString()!;
            int exit = r.GetProperty("exit").GetInt32();
            var files = FilesOf(r);
            if (exit < 0)
                continue;   // an empty first read: the real velveth dies in the hashing stage (SIGSEGV) with its buffered Sequences file lost
            if (exit == 1)
            {
                Assert.Throws(Is.InstanceOf<FormatException>().Or.InstanceOf<NotSupportedException>(), () => VelvetReadFiles.Read(files), name);
                refused++;
                continue;
            }

            var set = VelvetReadFiles.Read(files);
            Assert.That(set.SequencesFileText(), Is.EqualTo(r.GetProperty("seqs").GetString()), name);
            accepted++;
            if (set.Categories.All(c => c <= 1) && r.GetProperty("roadmaps").ValueKind != JsonValueKind.Null)
            {
                var (roadmapText, _) = SequenceAssembler.VelvetReferenceStages(set.Sequences, 21, 0);
                Assert.That(roadmapText, Is.EqualTo(r.GetProperty("roadmaps").GetString()), name + " Roadmaps");
                roadmaps++;
            }
        }

        Assert.Multiple(() =>
        {
            Assert.That(accepted, Is.GreaterThanOrEqualTo(55));
            Assert.That(refused, Is.GreaterThanOrEqualTo(8));
            Assert.That(roadmaps, Is.GreaterThanOrEqualTo(40));
        });
    }

    /// <summary>F1483 (<c>importReadSet</c>, <c>-reuse_Sequences</c>): reading the written Sequences text back gives the reads, categories and pairs of the set.</summary>
    [Test]
    public void SequencesFileText_RoundTrips_ThroughImportReadSet()
    {
        int rows = 0;
        foreach (var r in OracleData.ReadRows("velvet_read_formats_real_oracle.jsonl").Where(r => r.GetProperty("exit").GetInt32() == 0))
        {
            var set = VelvetReadFiles.Read(FilesOf(r));
            var (sequences, categories, pairs) = VelvetReadFiles.ReadSequencesFileText(r.GetProperty("seqs").GetString()!);
            Assert.That(sequences, Is.EqualTo(set.Sequences), r.GetProperty("name").GetString());
            Assert.That(categories, Is.EqualTo(set.Categories));
            Assert.That(pairs, Is.EqualTo(set.Pairs));
            rows++;
        }

        Assert.That(rows, Is.GreaterThan(50));
    }

    [Test]
    public void ReadSequencesFileText_IncludesTheHeaderInTheLengthLimit_AsTheCountingPassDoes()
    {
        // 32760 bases pass alone; with a header of 10+ characters the counting pass of importReadSet (which also adds the header line) passes 32767 and velvetg refuses the read
        string Text(int bases, string header) => ">" + header + "\t1\t0\n" + string.Concat(Enumerable.Range(0, bases / 60 + 1).Select(i => new string('A', Math.Min(60, Math.Max(0, bases - 60 * i))) + "\n"));
        Assert.That(VelvetReadFiles.ReadSequencesFileText(Text(32700, "r")).Sequences[0], Has.Length.EqualTo(32700));
        Assert.Throws<InvalidOperationException>(() => VelvetReadFiles.ReadSequencesFileText(Text(32760, new string('x', 12))));
    }

    [Test]
    public void ReadFiles_RawSeparate_AndATruncatedBzip2Auto_AreRefused()
    {
        byte[] raw = "ACGT\nACGT\n"u8.ToArray();
        Assert.Throws<NotSupportedException>(() => VelvetReadFiles.Read([new VelvetReadFile(raw, VelvetReadFormat.Raw, 1, raw)]));
        // F1650: bzip2 -fmtAuto files are decoded now (VelvetBzip2); a truncated stream is a corrupt file as for bunzip2
        Assert.Throws<FormatException>(() => VelvetReadFiles.Read([new VelvetReadFile("BZh91AY&SY"u8.ToArray(), VelvetReadFormat.Auto)]));
        Assert.Throws<FormatException>(() => VelvetReadFiles.Read([new VelvetReadFile(new byte[5000].Select(_ => (byte)'A').Append((byte)'\n').ToArray(), VelvetReadFormat.Raw)]));
        Assert.Throws<ArgumentException>(() => VelvetReadFiles.Read([new VelvetReadFile(raw, VelvetReadFormat.Fasta, 0, raw)]));
    }

    [Test]
    public void ReadFiles_InterleavedAndSeparatePairs_GiveTheSameReadOrderOfPairs()
    {
        byte[] left = ">a1\nACGTACGTAC\n>a2\nCCGTACGTAA\n"u8.ToArray(), right = ">b1\nGGGTACGTAC\n>b2\nTTGTACGTAA\n"u8.ToArray();
        byte[] interleaved = ">a1\nACGTACGTAC\n>b1\nGGGTACGTAC\n>a2\nCCGTACGTAA\n>b2\nTTGTACGTAA\n"u8.ToArray();
        var separate = VelvetReadFiles.Read([new VelvetReadFile(left, VelvetReadFormat.Fasta, 1, right)]);
        var inter = VelvetReadFiles.Read([new VelvetReadFile(interleaved, VelvetReadFormat.Fasta, 1)]);
        Assert.That(separate.Sequences, Is.EqualTo(inter.Sequences));
        Assert.That(separate.Pairs, Is.EqualTo(new[] { (0, 1), (2, 3) }));
        Assert.That(inter.Pairs, Is.EqualTo(separate.Pairs));
        Assert.Throws<FormatException>(() => VelvetReadFiles.Read([new VelvetReadFile(left, VelvetReadFormat.Fasta, 1, ">b1\nGGGTACGTAC\n"u8.ToArray())]), "right file too few");
        Assert.Throws<FormatException>(() => VelvetReadFiles.Read([new VelvetReadFile(">a1\nACGT\n"u8.ToArray(), VelvetReadFormat.Fasta, 1, right)]), "right file too many");
    }
}
