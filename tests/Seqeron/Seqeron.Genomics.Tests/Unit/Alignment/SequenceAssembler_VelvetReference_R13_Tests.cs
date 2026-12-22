// B10 R13 (F1040-F1069): Velvet's -reference (velveth splayTable.c, velvetg preGraphConstruction.c / concatenatedPreGraph.c / preGraph.c / graphReConstruction.c / correctedGraph.c /
// graphStats.c / run2.c), -longPaired (scaffold.c projectFromLongRead pair branch, -ins_length_long), -max_coverage and -conserveLong against the REAL velveth / velvetg 1.2.10
// (apt package velvet 1.2.10+dfsg1-8). Oracle: tools/review/oracles/B10/velvet_reference_real_oracle.py. Frozen rows velvet_reference_real_oracle.jsonl:
//   ref = 112 assemblies of references + short reads (single / paired; exact, reverse-complement, diverged, partial, repeat, N run, two / three references, shorter than k, palindrome, tandem,
//         poly-A, identical copies, strains) with -exp_cov auto|N, -cov_cutoff 0|auto|1|2, -coverage_mask 0|1|2, -min_contig_lgth;
//   reflong = 12 assemblies with references, short reads and -long reads; longpaired = 14 assemblies with -longPaired reads (-ins_length_long given or estimated), some with a reference;
//   options = 22 assemblies with -max_coverage and/or -conserveLong (with and without references / long reads).
// Each row keeps the real Roadmaps file (velveth) and PreGraph file (velvetg), compared byte for byte, and the contigs (letter case included).

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_VelvetReference_R13_Tests
{
    private static string Rc(string s) => string.Concat(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', 'a' => 't', 'c' => 'g', 'g' => 'c', 't' => 'a', _ => c }));

    /// <summary>Strand-canonical form by the upper-case letters; the case mask travels with its positions.</summary>
    private static string Canon(string s) { string r = Rc(s); return string.CompareOrdinal(s.ToUpperInvariant(), r.ToUpperInvariant()) <= 0 ? s : r; }

    private static List<string> CanonSorted(IEnumerable<string> contigs) => contigs.Select(Canon).OrderBy(x => x, StringComparer.Ordinal).ToList();

    private static List<JsonElement> Rows(string kind) => OracleData.ReadRows("velvet_reference_real_oracle.jsonl").Where(r => r.GetProperty("kind").GetString() == kind).ToList();

    private static List<string> Strings(JsonElement e) => e.EnumerateArray().Select(x => x.GetString()!).ToList();

    private static List<string> Longs(JsonElement r) => r.TryGetProperty("longs", out var l) ? Strings(l) : [];

    private static bool Conserve(JsonElement r) => r.TryGetProperty("conserve", out var c) && c.GetBoolean();

    /// <summary>The assembly of a corpus row through the public API, with the options the row's velvetg command line carried.</summary>
    private static IReadOnlyList<string> Run(JsonElement r)
    {
        string kind = r.GetProperty("kind").GetString()!;
        var refs = Strings(r.GetProperty("refs"));
        var reads = Strings(r.GetProperty("reads"));
        var longs = Longs(r);
        int k = r.GetProperty("k").GetInt32();
        string cut = r.GetProperty("cut").GetString()!;
        bool paired = kind != "options" && r.GetProperty("paired").GetBoolean();
        var libs = new List<PebbleLibrary>();
        if (paired)
            libs.Add(new PebbleLibrary(Enumerable.Range(0, reads.Count / 2).Select(i => (2 * i, 2 * i + 1)).ToList(), r.GetProperty("ins").GetInt32(), r.GetProperty("sd").GetInt32()));
        string exp = kind == "ref" ? r.GetProperty("expcov").GetString()! : "auto";
        int mask = kind switch { "ref" => r.GetProperty("mask").GetInt32(), "reflong" => 1, _ => 0 };
        PebbleLongReadLibrary? longLibrary = null;
        if (kind == "longpaired")
        {
            bool given = r.GetProperty("given").GetBoolean();
            longLibrary = new PebbleLongReadLibrary(Enumerable.Range(0, longs.Count / 2).Select(i => (2 * i, 2 * i + 1)).ToList(),
                given ? r.GetProperty("lins").GetInt32() : null, given ? r.GetProperty("lsd").GetInt32() : null);
        }

        double lcut = kind == "reflong" && r.GetProperty("lcut").ValueKind == JsonValueKind.Number ? r.GetProperty("lcut").GetDouble() : -1;
        return SequenceAssembler.ResolveRepeatsWithLibraries(reads, libs, k, exp == "auto" ? null : double.Parse(exp), cleanGraph: true,
            coverageCutoff: cut is "auto" or "0" ? 0 : double.Parse(cut), autoCoverageCutoff: cut == "auto", minContigLength: kind == "ref" ? r.GetProperty("minlen").GetInt32() : 0,
            coverageMask: mask, longReads: longs.Count > 0 ? longs : null, longMultCutoff: r.TryGetProperty("mult", out var m) ? m.GetInt32() : 2, longCoverageCutoff: lcut,
            references: refs.Count > 0 ? refs : null, longReadLibrary: longLibrary,
            maxCoverage: kind == "options" && r.GetProperty("maxcov").ValueKind == JsonValueKind.Number ? r.GetProperty("maxcov").GetDouble() : null, conserveLong: Conserve(r));
    }

    [Test]
    public void Corpus_HasTheDocumentedShape()
    {
        Assert.Multiple(() =>
        {
            Assert.That(Rows("ref"), Has.Count.EqualTo(112));
            Assert.That(Rows("reflong"), Has.Count.EqualTo(12));
            Assert.That(Rows("longpaired"), Has.Count.EqualTo(14));
            Assert.That(Rows("options"), Has.Count.EqualTo(22));
        });
    }

    /// <summary>F1040-F1042: the Roadmaps file (printAnnotations with the reference k-mer table, computeClearHSPs, N masks) and the PreGraph file (reference pre-markers, their concatenation, clipTips_pg) equal the real programs' files byte for byte.</summary>
    [TestCase("ref")]
    [TestCase("reflong")]
    [TestCase("longpaired")]
    [TestCase("options")]
    public void RoadmapsAndPreGraph_EqualRealVelvet_ByteForByte(string kind)
    {
        foreach (var r in Rows(kind))
        {
            var refs = Strings(r.GetProperty("refs"));
            var all = refs.Concat(Strings(r.GetProperty("reads"))).Concat(Longs(r)).ToList();
            var (roadmaps, preGraph) = SequenceAssembler.VelvetReferenceStages(all, r.GetProperty("k").GetInt32(), refs.Count, clipTips: !Conserve(r));
            string name = r.GetProperty("name").GetString()!;
            Assert.That(roadmaps, Is.EqualTo(r.GetProperty("roadmaps").GetString()), $"{name} Roadmaps");
            Assert.That(preGraph, Is.EqualTo(r.GetProperty("pregraph").GetString()), $"{name} PreGraph");
        }
    }

    /// <summary>F1043-F1049: the contigs, with Velvet's letter case, equal the real velvetg's for references (node masks, reference mappings and markers, cut-offs that spare reference nodes, removeLowArcs, removeLowCoverageReferenceNodes, parallel-path guard of the Tour Bus).</summary>
    [TestCase("ref")]
    [TestCase("reflong")]
    public void Contigs_WithReferences_EqualRealVelvetg_LetterCaseIncluded(string kind)
    {
        int lower = 0;
        foreach (var r in Rows(kind))
        {
            var real = Strings(r.GetProperty("contigs"));
            lower += real.Count(c => c.Any(char.IsLower));
            Assert.That(CanonSorted(Run(r)), Is.EqualTo(CanonSorted(real)), r.GetProperty("name").GetString());
        }

        Assert.That(lower, Is.GreaterThan(0), "the corpus contains masked (zero-coverage reference) regions");
    }

    /// <summary>F1060-F1064: -longPaired (the pair branch of projectFromLongRead, library slot CATEGORIES, one more Pebble round, -ins_length_long given or estimated).</summary>
    [Test]
    public void Contigs_WithPairedLongReads_EqualRealVelvetg()
    {
        var rows = Rows("longpaired");
        Assert.That(rows.Count(r => !r.GetProperty("given").GetBoolean()), Is.GreaterThan(0), "estimated -ins_length_long is covered");
        foreach (var r in rows)
            Assert.That(CanonSorted(Run(r)), Is.EqualTo(CanonSorted(Strings(r.GetProperty("contigs")))), r.GetProperty("name").GetString());
    }

    /// <summary>F1065-F1067: -max_coverage (removeHighCoverageNodes) and -conserveLong (clipTips_pg skipped, clipTipsHard keeps nodes with markers).</summary>
    [Test]
    public void Contigs_WithMaxCoverageAndConserveLong_EqualRealVelvetg()
    {
        var rows = Rows("options");
        Assert.That(rows.Count(Conserve), Is.GreaterThan(0));
        Assert.That(rows.Count(r => r.GetProperty("maxcov").ValueKind == JsonValueKind.Number), Is.GreaterThan(0));
        foreach (var r in rows)
            Assert.That(CanonSorted(Run(r)), Is.EqualTo(CanonSorted(Strings(r.GetProperty("contigs")))), r.GetProperty("name").GetString());
    }

    // ---- small real cases (velveth / velvetg 1.2.10 run on exactly these inputs) ----

    /// <summary>
    /// F1041: the reference table has one slot per reference k-mer, masked ones included; a never-recorded slot keeps the all-A k-mer with node id 0, so a read k-mer of poly-A hits "reference 0"
    /// and printAnnotations stops the read ("Forbidden k-mer"): the read after the N-run reference gets no annotation and no pre-node exists (real PreGraph: 0 nodes).
    /// </summary>
    [Test]
    public void ReferenceWithNRun_PolyAReadHitsTheNeverRecordedSlots_AsRealVelveth()
    {
        string[] refs = ["TCGCTGCTGTCGGACTCCTAGTTACGTGGCGTTGCTCCACAGGTAGCCTGCCGTCGTGGTCCGCAACACTNNNNNNNNNNCGCACGCTGTTTCAGGGCGATCCTCCGGATAACACCACCTCCACAAACGAAGACAACCCTCTGGTTCTTT"];
        string[] reads = ["AAAAAAAAAAAAAAAAAACCCGTCCGTAAGACTACTTATGAGGCCATA", "CCAGGGTCGTTTGCAAAGTCAATAGCAGCCATAGTCCAAC"];
        var (roadmaps, preGraph) = SequenceAssembler.VelvetReferenceStages(refs.Concat(reads).ToList(), 15, 1);
        Assert.That(roadmaps, Is.EqualTo("3\t1\t15\t1\nROADMAP 1\nROADMAP 2\nROADMAP 3\n"));
        Assert.That(preGraph, Is.EqualTo("0\t3\t15\t1\nSEQ\t1\n"));
        Assert.That(SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], 15, null, references: refs, cleanGraph: true), Is.Empty);
    }

    /// <summary>
    /// F1040: a palindromic reference (every k-mer twice, as itself and as its reverse complement): sortKmerOccurenceTable computes the run offsets one element behind, so the last element of the table
    /// never gets its offset and the last pair of equal k-mers looks unique to the reads; the Roadmaps and the pre-nodes of the real programs follow only with that quirk.
    /// </summary>
    [Test]
    public void PalindromicReference_LastGroupOfTheKmerTable_IsAsRealVelveth()
    {
        string[] refs = ["GGCCCAGTCCAGATCCTCGGAAGTCCCAACTAACGAATAAGTAGATCCTTCTAAATAGTATACTATTTAGAAGGATCTACTTATTCGTTAGTTGGGACTTCCGAGGATCTGGACTGGGCC"];
        string[] reads = ["GGCCCAGTCCAGATCCTCGGAAGTCCCAAC", "AGTCCAGATCCTCGGAAGTCCCAACTAACG", "AGATCCTCGGAAGTCCCAACTAACGAATAA", "CTCGGAAGTCCCAACTAACGAATAAGTAGA", "AAGTCCCAACTAACGAATAAGTAGATCCTT", "CCAACTAACGAATAAGTAGATCCTTCTAAA", "GTATACGAATGTAATCAACATATTACCGCA"];
        var (roadmaps, preGraph) = SequenceAssembler.VelvetReferenceStages(refs.Concat(reads).ToList(), 15, 1);
        Assert.That(roadmaps, Is.EqualTo("8\t1\t15\t1\nROADMAP 1\nROADMAP 2\n-1\t1\t104\t91\nROADMAP 3\n-1\t1\t99\t91\n2\t1\t1\t3\nROADMAP 4\n-1\t1\t94\t91\n2\t1\t1\t3\n3\t1\t1\t6\nROADMAP 5\n2\t0\t2\t3\n3\t0\t1\t6\n4\t0\t1\t6\nROADMAP 6\n3\t0\t5\t6\n4\t0\t1\t6\n5\t0\t0\t5\nROADMAP 7\n4\t0\t5\t6\n5\t0\t0\t5\n6\t0\t0\t5\nROADMAP 8\n"));
        Assert.That(preGraph, Is.EqualTo("2\t8\t15\t1\nNODE\t1\t92\nGGCCCAGTCCAGATCCTCGGAAGTCCCAACTAACGAATAAGTAGATCCTTCTAAATAGTATACTATTTAGAAGGATCTACTTATTCGTTAGTTGGGACTTCCGAGG\nNODE\t2\t36\nAAGGATCTACTTATTCGTTAGTTGGGACTTCCGAGGATCTGGACTGGGCC\nSEQ\t1\n1\t0\t0\t92\n2\t22\t92\t13\n"));
        Assert.That(CanonSorted(SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], 15, null, references: refs, cleanGraph: true, coverageMask: 0)),
            Is.EqualTo(CanonSorted(["GGCCCAGTCCAGATCCTCGGAAGTCCCAACTAACGAATAAGTAGATCCTTCTAAATAGTATACTATTTAGAAGGATCTACTTATTCGTTAGTTGGGACTTCCGAGG", "AAGGATCTACTTATTCGTTAGTTGGGACTTCCGAGGATCTGGACTGGGCC"])));
    }

    /// <summary>
    /// F1043-F1044: a reference (300 bp) that the reads (36 bp, over the first half) cover only in part: the real velvetg's contig, case included (the stretch of the contig that no read position covers
    /// is lower case with <c>-coverage_mask 1</c>); the pre-nodes of a reference exist only where reads annotate it, so the uncovered tail of the reference is not in the graph.
    /// </summary>
    [Test]
    public void PartlyCoveredReference_ContigWithMaskedEnd_IsTheRealVelvetgs()
    {
        string[] refs = ["TTTCCGGGTATTGGCCGCTTGGCTAGTCGTCGGCACTGGCTGCTGATACATGCAGAGCTCCTGATAAGCTACCCGCTACGTGGCAGTCGCGCCTCCCCGAATTATCGGTGGTTAGCTTGTGCAGCCTTGACATAGAATTCCGGTGACTCGGGGACGGGCAGAGGCCGTACATGTATCCCGATGTCAGTGATTCCATTTTTCATAGAGGAGTTGTTGAACTCCCAAGAAGCCCGACAGGAGCAGGATTCACGGATCGTACCGAATAACAACTCCCTTATTGCCGCCTACGTCTTCTTTAGG"];
        string[] reads = ["TTTCCGGGTATTGGCCGCTTGGCTAGTCGTCGGCAC", "CCGGGTATTGGCCGCTTGGCTAGTCGTCGGCACTGG", "GGTATTGGCCGCTTGGCTAGTCGTCGGCACTGGCTG", "ATTGGCCGCTTGGCTAGTCGTCGGCACTGGCTGCTG", "GGCCGCTTGGCTAGTCGTCGGCACTGGCTGCTGATA", "CGCTTGGCTAGTCGTCGGCACTGGCTGCTGATACAT", "TTGGCTAGTCGTCGGCACTGGCTGCTGATACATGCA", "GCTAGTCGTCGGCACTGGCTGCTGATACATGCAGAG", "AGTCGTCGGCACTGGCTGCTGATACATGCAGAGCTC", "CGTCGGCACTGGCTGCTGATACATGCAGAGCTCCTG", "CGGCACTGGCTGCTGATACATGCAGAGCTCCTGATA", "CACTGGCTGCTGATACATGCAGAGCTCCTGATAAGC", "TGGCTGCTGATACATGCAGAGCTCCTGATAAGCTAC", "CTGCTGATACATGCAGAGCTCCTGATAAGCTACCCG", "CTGATACATGCAGAGCTCCTGATAAGCTACCCGCTA", "ATACATGCAGAGCTCCTGATAAGCTACCCGCTACGT", "CATGCAGAGCTCCTGATAAGCTACCCGCTACGTGGC", "GCAGAGCTCCTGATAAGCTACCCGCTACGTGGCAGT", "GAGCTCCTGATAAGCTACCCGCTACGTGGCAGTCGC", "CTCCTGATAAGCTACCCGCTACGTGGCAGTCGCGCC", "CTGATAAGCTACCCGCTACGTGGCAGTCGCGCCTCC", "ATAAGCTACCCGCTACGTGGCAGTCGCGCCTCCCCG", "AGCTACCCGCTACGTGGCAGTCGCGCCTCCCCGAAT", "TACCCGCTACGTGGCAGTCGCGCCTCCCCGAATTAT", "CCGCTACGTGGCAGTCGCGCCTCCCCGAATTATCGG", "CTACGTGGCAGTCGCGCCTCCCCGAATTATCGGTGG", "CGTGGCAGTCGCGCCTCCCCGAATTATCGGTGGTTA", "GGCAGTCGCGCCTCCCCGAATTATCGGTGGTTAGCT", "AGTCGCGCCTCCCCGAATTATCGGTGGTTAGCTTGT", "CGCGCCTCCCCGAATTATCGGTGGTTAGCTTGTGCA", "GCCTCCCCGAATTATCGGTGGTTAGCTTGTGCAGCC", "TCCCCGAATTATCGGTGGTTAGCTTGTGCAGCCTTG", "CCGAATTATCGGTGGTTAGCTTGTGCAGCCTTGACA", "AATTATCGGTGGTTAGCTTGTGCAGCCTTGACATAG", "TATCGGTGGTTAGCTTGTGCAGCCTTGACATAGAAT", "CGGTGGTTAGCTTGTGCAGCCTTGACATAGAATTCC", "TGGTTAGCTTGTGCAGCCTTGACATAGAATTCCGGT", "TTAGCTTGTGCAGCCTTGACATAGAATTCCGGTGAC", "GCTTGTGCAGCCTTGACATAGAATTCCGGTGACTCG", "TGTGCAGCCTTGACATAGAATTCCGGTGACTCGGGG", "GCAGCCTTGACATAGAATTCCGGTGACTCGGGGACG", "GCCTTGACATAGAATTCCGGTGACTCGGGGACGGGC", "TTGACATAGAATTCCGGTGACTCGGGGACGGGCAGA", "ACATAGAATTCCGGTGACTCGGGGACGGGCAGAGGC", "TAGAATTCCGGTGACTCGGGGACGGGCAGAGGCCGT", "AATTCCGGTGACTCGGGGACGGGCAGAGGCCGTACA", "TCCGGTGACTCGGGGACGGGCAGAGGCCGTACATGT", "GGTGACTCGGGGACGGGCAGAGGCCGTACATGTATC", "GACTCGGGGACGGGCAGAGGCCGTACATGTATCCCG", "TCGGGGACGGGCAGAGGCCGTACATGTATCCCGATG", "AGTGCCGACGACTAGCCAAGCGGCCAATACCCGGAA", "AGCCAGTGCCGACGACTAGCCAAGCGGCCAATACCC", "CAGCAGCCAGTGCCGACGACTAGCCAAGCGGCCAAT", "GTATCAGCAGCCAGTGCCGACGACTAGCCAAGCGGC", "GCATGTATCAGCAGCCAGTGCCGACGACTAGCCAAG", "CTCTGCATGTATCAGCAGCCAGTGCCGACGACTAGC", "GGAGCTCTGCATGTATCAGCAGCCAGTGCCGACGAC", "ATCAGGAGCTCTGCATGTATCAGCAGCCAGTGCCGA", "GCTTATCAGGAGCTCTGCATGTATCAGCAGCCAGTG", "GGTAGCTTATCAGGAGCTCTGCATGTATCAGCAGCC", "AGCGGGTAGCTTATCAGGAGCTCTGCATGTATCAGC", "ACGTAGCGGGTAGCTTATCAGGAGCTCTGCATGTAT", "TGCCACGTAGCGGGTAGCTTATCAGGAGCTCTGCAT", "CGACTGCCACGTAGCGGGTAGCTTATCAGGAGCTCT", "GGCGCGACTGCCACGTAGCGGGTAGCTTATCAGGAG", "GGGAGGCGCGACTGCCACGTAGCGGGTAGCTTATCA", "TTCGGGGAGGCGCGACTGCCACGTAGCGGGTAGCTT", "ATAATTCGGGGAGGCGCGACTGCCACGTAGCGGGTA", "ACCGATAATTCGGGGAGGCGCGACTGCCACGTAGCG", "AACCACCGATAATTCGGGGAGGCGCGACTGCCACGT", "AGCTAACCACCGATAATTCGGGGAGGCGCGACTGCC", "CACAAGCTAACCACCGATAATTCGGGGAGGCGCGAC", "GCTGCACAAGCTAACCACCGATAATTCGGGGAGGCG", "CAAGGCTGCACAAGCTAACCACCGATAATTCGGGGA", "ATGTCAAGGCTGCACAAGCTAACCACCGATAATTCG", "TTCTATGTCAAGGCTGCACAAGCTAACCACCGATAA", "GGAATTCTATGTCAAGGCTGCACAAGCTAACCACCG", "CACCGGAATTCTATGTCAAGGCTGCACAAGCTAACC", "GAGTCACCGGAATTCTATGTCAAGGCTGCACAAGCT", "CCCCGAGTCACCGGAATTCTATGTCAAGGCTGCACA", "CCGTCCCCGAGTCACCGGAATTCTATGTCAAGGCTG", "CTGCCCGTCCCCGAGTCACCGGAATTCTATGTCAAG", "GCCTCTGCCCGTCCCCGAGTCACCGGAATTCTATGT", "TACGGCCTCTGCCCGTCCCCGAGTCACCGGAATTCT", "CATGTACGGCCTCTGCCCGTCCCCGAGTCACCGGAA", "GATACATGTACGGCCTCTGCCCGTCCCCGAGTCACC", "TCGGGATACATGTACGGCCTCTGCCCGTCCCCGAGT", "GACATCGGGATACATGTACGGCCTCTGCCCGTCCCC"];
        var got = SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], 17, null, references: refs, cleanGraph: true, coverageMask: 1);
        Assert.That(CanonSorted(got), Is.EqualTo(CanonSorted(["TTTCCGGGTATTGGCCGCTTGGCTAGTCGTCGGCACTGGCTGCTGATACATGCAGAGCTCCTGATAAGCTACCCGCTACGTGGCAGTCGCGCCTCCCCGAATTATCGGTGGTTAGCTTGTGCAGCCTTGACATAGAATTCCGGTGACTCGGGGACGGGCAGAGGCCGTACATGTATCCCGATgtc"])));
        Assert.That(got.Any(c => c.Any(char.IsLower)), Is.True);
        Assert.That(got.All(c => c.Any(char.IsUpper)), Is.True);
    }

    // ---- argument contract ----

    [Test]
    public void References_EmptyList_IsTheSameAsNone()
    {
        var r = Rows("ref").First(x => !x.GetProperty("paired").GetBoolean() && Strings(x.GetProperty("refs")).Count == 1);
        var reads = Strings(r.GetProperty("reads"));
        int k = r.GetProperty("k").GetInt32();
        Assert.That(SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], k, null, cleanGraph: true, references: []),
            Is.EqualTo(SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], k, null, cleanGraph: true)));
    }

    [Test]
    public void References_OnTheRetiredStringModel_Throw_AndEvenKNeedsTheHashLengthRule()
    {
        string[] reads = { new string('A', 40) };
        Assert.Throws<ArgumentException>(() => SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], 15, 5.0, velvetGraph: false, references: ["ACGTACGTACGTACGTACGT"]));
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], 16, 5.0, velvethHashLength: false, references: ["ACGTACGTACGTACGTACGT"]), "an even k without velveth's decrement has no node graph");
        Assert.DoesNotThrow(() => SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], 16, 5.0, references: ["ACGTACGTACGTACGTACGT"]), "velveth uses k - 1 (R21a default)");
        Assert.Throws<ArgumentException>(() => SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], 15, 5.0, velvetGraph: false, maxCoverage: 10));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], 15, 5.0, velvetGraph: false, conserveLong: true));
    }

    [Test]
    public void LongReadLibrary_Validation()
    {
        string[] reads = { new string('A', 40) };
        string[] longs = { "ACGTTGCAAGCTTGCAAGGCTTAGCATCGGATCCGATTACGATCGGCTAGCTAGGATCCGATCGATCGGCTA", "TTGACCGATCGGATTACGCGATCGATTAGCGCGATATAGCGCATCGAGCGAGCGGCGAATCCGATCCTA" };
        var ok = new PebbleLongReadLibrary([(0, 1)], 500, 50);
        Assert.DoesNotThrow(() => SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], 15, 5.0, longReads: longs, longReadLibrary: ok));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], 15, 5.0, longReadLibrary: ok), "pairs of long reads need long reads");
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], 15, 5.0, longReads: longs, longReadLibrary: new PebbleLongReadLibrary([(0, 2)], 500, 50)));
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], 15, 5.0, longReads: longs, longReadLibrary: new PebbleLongReadLibrary([(1, 1)], 500, 50)));
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], 15, 5.0, longReads: longs, longReadLibrary: new PebbleLongReadLibrary([(0, 1)], 0, 50)));
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], 15, 5.0, longReads: longs, longReadLibrary: new PebbleLongReadLibrary([(0, 1)], 5, null)), "insert / 10 would be 0");
        Assert.Throws<ArgumentException>(() => SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], 15, 5.0, velvetGraph: false, longReads: longs, longReadLibrary: ok));
    }

    [Test]
    public void MaxCoverage_Negative_Throws_AndZeroKeepsOnlyUncoveredNodes()
    {
        string[] reads = Enumerable.Range(0, 30).Select(i => "ACGTTGCAAGCTTGCAAGGCTTAGCATCGGATCCGATTACGATCGGCTAGCTAGGATCCGATCGATCGGCTA".Substring(i, 40)).ToArray();
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], 15, 5.0, maxCoverage: -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], 15, 5.0, maxCoverage: double.NaN));
        // every node of covered reads has an integer coverage per k-mer of at least 1, so a cut-off of 0 removes them all
        Assert.That(SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], 15, 5.0, cleanGraph: true, maxCoverage: 0), Is.Empty);
        Assert.That(SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], 15, 5.0, cleanGraph: true, maxCoverage: 1000), Is.Not.Empty);
    }
}
