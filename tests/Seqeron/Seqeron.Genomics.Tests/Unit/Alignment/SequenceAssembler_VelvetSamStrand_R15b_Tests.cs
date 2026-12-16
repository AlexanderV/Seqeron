// B10 R15b (F1250-F1251): velveth -strand_specific (splayTable.c: no canonical k-mers, the second read of a pair hashed as its reverse complement under the negated id; velvetg's node k-mer table
// in graphReConstruction.c) and velveth -sam / -bam (readSet.c readSAMFile / readBAMFile: reference-coordinate table, CIGAR walk, pairing by name, "M" lines; splayTable.c getMostAppropriateHit with mapCount > 0)
// against the REAL velveth / velvetg 1.2.10 (apt package velvet 1.2.10+dfsg1-8). Oracle: tools/review/oracles/B10/velvet_sam_strand_real_oracle.py (the BAM files are made by samtools from the same SAM text).
// Frozen rows velvet_sam_strand_real_oracle.jsonl: strand = -strand_specific runs (one orientation, both, pairs, with / without a reference); sam = -sam and -bam runs (Sequences file, Roadmaps, PreGraph, contigs).

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_VelvetSamStrand_R15b_Tests
{
    private static string Rc(string s) => string.Concat(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => c }));

    private static List<string> CanonSorted(IEnumerable<string> contigs) => contigs.Select(c => { string r = Rc(c); return string.CompareOrdinal(c, r) <= 0 ? c : r; }).OrderBy(x => x, StringComparer.Ordinal).ToList();

    private static List<JsonElement> Rows(string kind) => OracleData.ReadRows("velvet_sam_strand_real_oracle.jsonl").Where(r => r.GetProperty("kind").GetString() == kind).ToList();

    private static List<string> Strings(JsonElement e) => e.EnumerateArray().Select(x => x.GetString()!).ToList();

    private static List<PebbleLibrary> Libraries(IReadOnlyList<(int, int)> pairs, JsonElement r) =>
        pairs.Count == 0 ? [] : [new PebbleLibrary(pairs, r.GetProperty("ins").GetInt32(), r.GetProperty("sd").GetInt32())];

    private static List<(int, int)> InterleavedPairs(int readCount) => Enumerable.Range(0, readCount / 2).Select(i => (2 * i, 2 * i + 1)).ToList();

    private static (double Cutoff, bool Auto) Cut(JsonElement r)
    {
        string cut = r.GetProperty("cut").GetString()!;
        return cut == "auto" ? (0, true) : (double.Parse(cut), false);
    }

    [Test]
    public void Corpus_HasTheDocumentedShape()
    {
        Assert.Multiple(() =>
        {
            Assert.That(Rows("strand"), Has.Count.EqualTo(32));
            Assert.That(Rows("sam"), Has.Count.EqualTo(32));
            Assert.That(Rows("strand").Count(r => r.GetProperty("paired").GetBoolean()), Is.GreaterThanOrEqualTo(12));
            Assert.That(Rows("strand").Count(r => r.GetProperty("refs").GetArrayLength() > 0), Is.GreaterThanOrEqualTo(8));
            Assert.That(Rows("sam").Sum(r => r.GetProperty("sam").EnumerateArray().Count(l => !l.GetString()!.StartsWith('@') && l.GetString()!.Split('\t')[5].Any(c => c is 'D' or 'I'))), Is.GreaterThan(200));
            Assert.That(Rows("sam").All(r => r.GetProperty("seqs").EnumerateArray().All(s => s[3].GetArrayLength() <= 1)), Is.True, "the packaged velveth keeps one M line per read");
        });
    }

    /// <summary>F1250: the Roadmaps file (header double_strand 0, annotations of first / second reads and of the reference k-mer table) and the PreGraph file equal the real programs' files byte for byte.</summary>
    [Test]
    public void StrandSpecific_RoadmapsAndPreGraph_EqualRealVelvet()
    {
        foreach (var r in Rows("strand"))
        {
            var refs = Strings(r.GetProperty("refs"));
            var reads = Strings(r.GetProperty("reads"));
            var libs = Libraries(r.GetProperty("paired").GetBoolean() ? InterleavedPairs(reads.Count) : [], r);
            var options = SequenceAssembler.MakeVelvetReadOptions(libs, null, null, true, refs.Count, int.MaxValue, refs.Count + reads.Count);
            var (roadmaps, preGraph) = SequenceAssembler.VelvetReferenceStages(refs.Concat(reads).ToList(), r.GetProperty("k").GetInt32(), refs.Count, true, options);
            string name = r.GetProperty("name").GetString()!;
            Assert.That(roadmaps, Is.EqualTo(r.GetProperty("roadmaps").GetString()), name + " Roadmaps");
            Assert.That(preGraph, Is.EqualTo(r.GetProperty("pregraph").GetString()), name + " PreGraph");
        }
    }

    /// <summary>F1250: the contigs of the whole run (graph threading with the strand-as-written node k-mer table, Tour Bus, Pebble) equal the real velvetg's.</summary>
    [Test]
    public void StrandSpecific_Contigs_EqualRealVelvet()
    {
        int refRows = 0;
        foreach (var r in Rows("strand"))
        {
            var refs = Strings(r.GetProperty("refs"));
            var reads = Strings(r.GetProperty("reads"));
            var libs = Libraries(r.GetProperty("paired").GetBoolean() ? InterleavedPairs(reads.Count) : [], r);
            var (cut, auto) = Cut(r);
            var contigs = SequenceAssembler.ResolveRepeatsWithLibraries(reads, libs, r.GetProperty("k").GetInt32(), null, cleanGraph: true, coverageCutoff: cut, autoCoverageCutoff: auto,
                references: refs.Count > 0 ? refs : null, strandSpecific: true, emulatePackagedVelvetgUnguardedRead: true);
            // Reads that start with an A^k stretch run into the unguarded read of the packaged velvetg (F1190, undefined behaviour); on a non-canonical graph the garbage it reads is not reproduced (3 of 6 such rows differ), so they are compared at the Roadmaps / PreGraph level only.
            if (r.GetProperty("polya").GetBoolean())
                continue;
            Assert.That(CanonSorted(contigs), Is.EqualTo(CanonSorted(Strings(r.GetProperty("contigs")))), r.GetProperty("name").GetString());
            refRows += refs.Count > 0 ? 1 : 0;
        }

        Assert.That(refRows, Is.GreaterThan(5));
    }

    /// <summary>F1250 control: without the flag the same reads give another hashing (the rows are not trivially equal to the double-strand run).</summary>
    [Test]
    public void StrandSpecific_DiffersFromDoubleStrandRoadmaps_OnPairedReads()
    {
        var r = Rows("strand").First(x => x.GetProperty("paired").GetBoolean() && x.GetProperty("refs").GetArrayLength() == 0);
        var reads = Strings(r.GetProperty("reads"));
        var (roadmaps, _) = SequenceAssembler.VelvetReferenceStages(reads, r.GetProperty("k").GetInt32(), 0);
        Assert.That(roadmaps, Is.Not.EqualTo(r.GetProperty("roadmaps").GetString()));
    }

    private static VelvetAlignmentReads ReadSam(JsonElement r) =>
        VelvetAlignmentReader.ReadSam(Strings(r.GetProperty("sam")), Strings(r.GetProperty("refheaders")), r.GetProperty("paired").GetBoolean(), r.GetProperty("strand").GetBoolean(), emulatePackagedMappingOverlap: true);

    private static VelvetAlignmentReads ReadBam(JsonElement r)
    {
        using var ms = new MemoryStream(Convert.FromBase64String(r.GetProperty("bam").GetString()!));
        return VelvetAlignmentReader.ReadBam(ms, Strings(r.GetProperty("refheaders")), r.GetProperty("paired").GetBoolean(), r.GetProperty("strand").GetBoolean(), emulatePackagedMappingOverlap: true);
    }

    private static void AssertSequencesFile(VelvetAlignmentReads reads, JsonElement expected, string name)
    {
        var rows = expected.EnumerateArray().ToList();
        Assert.That(reads.Sequences, Has.Count.EqualTo(rows.Count), name + " read count");
        for (int i = 0; i < rows.Count; i++)
        {
            Assert.That(reads.Names[i], Is.EqualTo(rows[i][0].GetString()), $"{name} read {i} name");
            Assert.That(reads.Categories[i], Is.EqualTo(rows[i][1].GetInt32()), $"{name} read {i} category");
            Assert.That(reads.Sequences[i], Is.EqualTo(rows[i][2].GetString()), $"{name} read {i} sequence");
            var maps = rows[i][3].EnumerateArray().Select(m => (m[0].GetInt32(), (long)m[1].GetInt32())).ToList();
            Assert.That(reads.Mappings[i].Select(m => (m.ReferenceId, m.Position)).ToList(), Is.EqualTo(maps), $"{name} read {i} M lines");
        }
    }

    /// <summary>F1251 (<c>readSAMFile</c>): names, categories (a paired read without its mate is demoted), sequences (reverse-complemented for flag 0x10, upper case, N) and the M lines (CIGAR walk) equal the real Sequences file.</summary>
    [Test]
    public void SamReader_EqualsTheRealSequencesFile()
    {
        int multi = 0, demoted = 0, reverse = 0;
        foreach (var r in Rows("sam"))
        {
            var reads = ReadSam(r);
            AssertSequencesFile(reads, r.GetProperty("seqs"), r.GetProperty("name").GetString()!);
            multi += VelvetAlignmentReader.ReadSam(Strings(r.GetProperty("sam")), Strings(r.GetProperty("refheaders")), r.GetProperty("paired").GetBoolean(), r.GetProperty("strand").GetBoolean()).Mappings.Count(m => m.Count > 1);
            demoted += r.GetProperty("paired").GetBoolean() ? reads.Categories.Count(c => c == 0) : 0;
            reverse += r.GetProperty("sam").EnumerateArray().Count(l => l.GetString()!.Split('\t') is { Length: > 3 } f && !l.GetString()!.StartsWith('@') && (int.Parse(f[1]) & 0x10) != 0);
        }

        Assert.Multiple(() =>
        {
            Assert.That(multi, Is.GreaterThan(10), "reads with several M lines under the published text");
            Assert.That(demoted, Is.GreaterThan(0), "singletons of paired files");
            Assert.That(reverse, Is.GreaterThan(100), "reverse-strand records");
        });
    }

    /// <summary>F1251 (<c>readBAMFile</c>): the same file as BAM (made by samtools) is read to the same Sequences file as velveth -bam writes.</summary>
    [Test]
    public void BamReader_EqualsTheRealSequencesFile_AndTheSamReader()
    {
        foreach (var r in Rows("sam"))
        {
            var bam = ReadBam(r);
            string name = r.GetProperty("name").GetString()!;
            AssertSequencesFile(bam, r.GetProperty("bam_seqs"), name + " bam");
            var sam = ReadSam(r);
            Assert.That(bam.Sequences, Is.EqualTo(sam.Sequences), name);
            Assert.That(bam.Pairs, Is.EqualTo(sam.Pairs), name);
        }
    }

    private static (IReadOnlyList<string> Reads, IReadOnlyList<PebbleLibrary> Libraries, List<string> Refs, VelvetAlignmentReads Parsed) Setup(JsonElement r, bool bam)
    {
        var parsed = bam ? ReadBam(r) : ReadSam(r);
        return (parsed.Sequences, Libraries(parsed.Pairs, r), Strings(r.GetProperty("refs")), parsed);
    }

    /// <summary>F1251: Roadmaps (the reference k-mer table consulted with the M lines of the read, the last read of the set without) and PreGraph equal the real files byte for byte, for -sam and -bam.</summary>
    [TestCase(false)]
    [TestCase(true)]
    public void SamBam_RoadmapsAndPreGraph_EqualRealVelvet(bool bam)
    {
        foreach (var r in Rows("sam"))
        {
            var (reads, libs, refs, parsed) = Setup(r, bam);
            var options = SequenceAssembler.MakeVelvetReadOptions(libs, null, parsed.Mappings.Select(m => (IReadOnlyList<(int, long)>?)m).ToList(), r.GetProperty("strand").GetBoolean(), refs.Count, int.MaxValue, refs.Count + reads.Count);
            var (roadmaps, preGraph) = SequenceAssembler.VelvetReferenceStages(refs.Concat(reads).ToList(), r.GetProperty("k").GetInt32(), refs.Count, true, options);
            string name = r.GetProperty("name").GetString()! + (bam ? " bam" : " sam");
            Assert.That(roadmaps, Is.EqualTo(r.GetProperty(bam ? "bam_roadmaps" : "roadmaps").GetString()), name + " Roadmaps");
            if (!bam)
                Assert.That(preGraph, Is.EqualTo(r.GetProperty("pregraph").GetString()), name + " PreGraph");
        }
    }

    /// <summary>F1251: the contigs of the whole run on SAM / BAM input equal the real velvetg's.</summary>
    [TestCase(false)]
    [TestCase(true)]
    public void SamBam_Contigs_EqualRealVelvet(bool bam)
    {
        foreach (var r in Rows("sam"))
        {
            var (reads, libs, refs, parsed) = Setup(r, bam);
            var (cut, auto) = Cut(r);
            var contigs = SequenceAssembler.ResolveRepeatsWithLibraries(reads, libs, r.GetProperty("k").GetInt32(), null, cleanGraph: true, coverageCutoff: cut, autoCoverageCutoff: auto,
                references: refs, strandSpecific: r.GetProperty("strand").GetBoolean(), readMappings: parsed.Mappings.Select(m => (IReadOnlyList<(int, long)>?)m).ToList(), emulatePackagedVelvetgUnguardedRead: true);
            Assert.That(CanonSorted(contigs), Is.EqualTo(CanonSorted(Strings(r.GetProperty(bam ? "contigs_bam" : "contigs")))), r.GetProperty("name").GetString());
        }
    }

    /// <summary>F1251: the mapping information matters - dropping the M lines changes the Roadmaps of at least one real row (a multi-hit k-mer of the reference is then ambiguous).</summary>
    [Test]
    public void SamMappings_AreNeeded_ByAtLeastOneRow()
    {
        int differing = 0;
        foreach (var r in Rows("sam"))
        {
            var (reads, libs, refs, parsed) = Setup(r, false);
            var options = SequenceAssembler.MakeVelvetReadOptions(libs, null, null, r.GetProperty("strand").GetBoolean(), refs.Count, int.MaxValue, refs.Count + reads.Count);
            var (roadmaps, _) = SequenceAssembler.VelvetReferenceStages(refs.Concat(reads).ToList(), r.GetProperty("k").GetInt32(), refs.Count, true, options);
            if (roadmaps != r.GetProperty("roadmaps").GetString())
                differing++;
        }

        Assert.That(differing, Is.GreaterThan(0));
    }
}
