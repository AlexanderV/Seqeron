// B10 R10-WP8..WP11 (F870-F899): the assembler ports against the REAL binaries (apt packages velvet 1.2.10, idba 1.1.3, sga 0.10.15, spades 3.15.5, mummer 3.23).
// Oracle: tools/review/oracles/B10/assemblers_real_oracle.py. Frozen rows: assemblers_real_oracle.jsonl = 16 Velvet assemblies (odd k 15-31, no cut-off /
// -cov_cutoff 2 / auto, repeats, a diverged repeat copy, 0-2 % substitution errors, both read strands), 4 IDBA-UD (contig-<maxk>.fa >= 200), 4 SGA
// (preprocess -p 0, index ropebwt, overlap -m 45, assemble -m 45), 4 SPAdes --only-assembler (before_rr.fasta = assembly-graph contigs; contigs.fasta after
// repeat resolution is open, A22-4) and 8 nucmer default delta files (nucmer 3.23 vs the MUMmer 4.0.1 port).

using System.Reflection;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_AssemblersRealBinary_R10WP8_Tests
{
    private static string Rc(string s) => string.Concat(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }));

    private static string Canon(string s) { string r = Rc(s); return string.CompareOrdinal(s, r) <= 0 ? s : r; }

    private static List<string> CanonSorted(IEnumerable<string> contigs) => contigs.Select(Canon).OrderBy(x => x, StringComparer.Ordinal).ToList();

    private static List<JsonElement> Rows(string tool)
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(asm.GetManifestResourceNames().Single(n => n.EndsWith("assemblers_real_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            var doc = JsonDocument.Parse(line);
            if (doc.RootElement.GetProperty("tool").GetString() == tool) rows.Add(doc.RootElement.Clone());
        }

        return rows;
    }

    private static List<string> Strings(JsonElement e) => e.EnumerateArray().Select(x => x.GetString()!).ToList();

    /// <summary>F880: velvetg 1.2.10 contigs (the node graph, k-mer stretches seen once at a read end are not nodes) equal AssembleDeBruijn's, 16/16 (54 of 90 before the fix).</summary>
    [Test]
    public void Velvet_Contigs_EqualRealVelvetg()
    {
        var rows = Rows("velvet");
        Assert.That(rows, Has.Count.EqualTo(16));
        foreach (var r in rows)
        {
            string mode = r.GetProperty("mode").GetString()!;
            var got = SequenceAssembler.AssembleDeBruijn(Strings(r.GetProperty("reads")), new SequenceAssembler.AssemblyParameters(KmerSize: r.GetProperty("k").GetInt32()), true,
                coverageCutoff: mode == "cut2" ? 2 : 0, autoCoverageCutoff: mode == "auto");
            Assert.That(CanonSorted(got.Contigs), Is.EqualTo(CanonSorted(Strings(r.GetProperty("contigs")))), $"{r.GetProperty("name").GetString()} k={r.GetProperty("k").GetInt32()} {mode}");
        }
    }

    /// <summary>The unique 3' tail of the last read is not in Velvet's graph (F711/F880): 18 error-free 36-base reads of a 200-base genome (starts 0, 10, ..., 160, 164) give one contig that ends where the second-to-last read ends (196), as real velvetg.</summary>
    [Test]
    public void Velvet_UniqueReadEndStretch_IsNotAContig()
    {
        var rng = new Random(2026);
        string g = string.Concat(Enumerable.Range(0, 200).Select(_ => "ACGT"[rng.Next(4)]));
        int[] starts = [0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 110, 120, 130, 140, 150, 160, 164];
        var reads = starts.Select(s => g.Substring(s, 36)).ToList();
        var asm = SequenceAssembler.AssembleDeBruijn(reads, new SequenceAssembler.AssemblyParameters(KmerSize: 21), true);
        Assert.That(asm.Contigs, Has.Count.EqualTo(1));
        Assert.That(asm.Contigs[0], Is.EqualTo(g.Substring(0, 196)).Or.EqualTo(Rc(g.Substring(0, 196))));
    }

    [Test]
    public void IdbaUd_Contigs_EqualRealIdbaUd()
    {
        var rows = Rows("idba_ud");
        Assert.That(rows, Has.Count.EqualTo(4));
        foreach (var r in rows)
        {
            var got = SequenceAssembler.AssembleIdbaUd(Strings(r.GetProperty("reads")), r.GetProperty("ks").EnumerateArray().Select(x => x.GetInt32()).ToList(), scaffold: null);
            Assert.That(CanonSorted(got.Assembly.Contigs), Is.EqualTo(CanonSorted(Strings(r.GetProperty("contigs")))), r.GetProperty("name").GetString());
        }
    }

    [Test]
    public void StringGraph_Contigs_EqualRealSgaAssemble()
    {
        var rows = Rows("sga");
        Assert.That(rows, Has.Count.EqualTo(4));
        foreach (var r in rows)
        {
            var got = SequenceAssembler.AssembleStringGraph(Strings(r.GetProperty("reads")));
            Assert.That(CanonSorted(got.Contigs), Is.EqualTo(CanonSorted(Strings(r.GetProperty("contigs")))), r.GetProperty("name").GetString());
        }
    }

    /// <summary>The assembly-graph contigs of SPAdes (before_rr.fasta) equal AssembleDeBruijnSpades; where the real final contigs equal them (no repeat to resolve) the two agree there as well.</summary>
    [Test]
    public void Spades_AssemblyGraphContigs_EqualRealBeforeRr()
    {
        var rows = Rows("spades");
        Assert.That(rows, Has.Count.EqualTo(4));
        int resolved = 0;
        foreach (var r in rows)
        {
            var got = SequenceAssembler.AssembleDeBruijnSpades(Strings(r.GetProperty("reads")), r.GetProperty("ks").EnumerateArray().Select(x => x.GetInt32()).ToList());
            var before = CanonSorted(Strings(r.GetProperty("contigs")));
            Assert.That(CanonSorted(got.Contigs), Is.EqualTo(before), r.GetProperty("name").GetString());
            if (!CanonSorted(Strings(r.GetProperty("final_contigs"))).SequenceEqual(before)) resolved++;
        }

        Assert.That(resolved, Is.GreaterThanOrEqualTo(1), "the corpus contains repeats that the real repeat resolution (PathExtend) merges - open, A22-4");
    }

    /// <summary>Alignment blocks (header line + delta lines up to the closing 0) of a delta body without the first two lines.</summary>
    private static List<string> DeltaBlocks(string body)
    {
        var blocks = new List<string>();
        var cur = new List<string>();
        foreach (var line in body.Split('\n').Skip(2))
        {
            if (line.Length == 0) continue;
            cur.Add(line);
            if (line == "0") { blocks.Add(string.Join("\n", cur)); cur.Clear(); }
        }

        return blocks;
    }

    /// <summary>
    /// F903: nucmer 3.23 delta files. 7 of 8 cases are byte-identical. In the 8th (a translocation) the port (MUMmer 4.0.1 `isShadowedCluster`, whose loop never visits
    /// alignment index 0, see the code comment) reports the first alignment twice (the second copy with a different delta list); 3.23 does not, and the port equals 3.23 on all 8 once that loop visits index 0
    /// (checked on a private copy, 8/8 + 14/14 exploratory cases). The test pins the 7 identical cases and that the differing case differs only by that duplicate block.
    /// </summary>
    [Test]
    public void Nucmer_DeltaFile_EqualsRealNucmer()
    {
        var rows = Rows("nucmer");
        Assert.That(rows, Has.Count.EqualTo(8));
        int identical = 0;
        foreach (var r in rows)
        {
            var al = GenomeAssemblyAnalyzer.NucmerAlign([("ref", r.GetProperty("ref").GetString()!)], [("qry", r.GetProperty("qry").GetString()!)]);
            string delta = GenomeAssemblyAnalyzer.FormatDelta(al, "ref.fa", "qry.fa");
            string body = string.Join("\n", delta.Split('\n').Skip(1)).TrimEnd('\n');
            string real = r.GetProperty("delta").GetString()!.TrimEnd('\n');
            if (body == real) { identical++; continue; }
            // the real delta (from line 2 on) starts with "NUCMER" and the sequence-name line like the port's
            var gotBlocks = DeltaBlocks(body);
            var realBlocks = DeltaBlocks(real);
            Assert.That(gotBlocks, Has.Count.EqualTo(realBlocks.Count + 1), r.GetProperty("name").GetString());
            // the port's extra block repeats the header (coordinates, errors) of an earlier block; dropping it gives the real blocks
            var seenHeaders = new HashSet<string>();
            var withoutRepeat = gotBlocks.Where(b => seenHeaders.Add(b.Split('\n')[0])).ToList();
            Assert.That(withoutRepeat, Is.EqualTo(realBlocks), r.GetProperty("name").GetString());
        }

        Assert.That(identical, Is.EqualTo(7));
    }

    /// <summary>
    /// F903 follow-up (R10-WP18): <see cref="GenomeAssemblyAnalyzer.NucmerOptions.ShadowScanIncludesFirstAlignment"/> = true is MUMmer 3.23 `isShadowedCluster`
    /// (`Aip >= Alignments.begin()`, opened in the 3.23 source; 4.0.1 uses `Aip != Alignments.cbegin()`): the delta file is byte-equal to real nucmer 3.23 on 8/8 cases.
    /// </summary>
    [Test]
    public void Nucmer_DeltaFile_Mummer323ShadowScan_EqualsRealNucmerOnAllCases()
    {
        var rows = Rows("nucmer");
        var opts = new GenomeAssemblyAnalyzer.NucmerOptions { ShadowScanIncludesFirstAlignment = true };
        foreach (var r in rows)
        {
            var al = GenomeAssemblyAnalyzer.NucmerAlign([("ref", r.GetProperty("ref").GetString()!)], [("qry", r.GetProperty("qry").GetString()!)], opts);
            string delta = GenomeAssemblyAnalyzer.FormatDelta(al, "ref.fa", "qry.fa");
            string body = string.Join("\n", delta.Split('\n').Skip(1)).TrimEnd('\n');
            Assert.That(body, Is.EqualTo(r.GetProperty("delta").GetString()!.TrimEnd('\n')), r.GetProperty("name").GetString());
        }
    }

    /// <summary>F902: `bwa aln -q Q` + `samse` (trimmed length = aligned length of an exact-copy read) equals QualityTrimReads with BWA's 35-base floor, 900/900 (300 reads x Q 10, 20, 30).</summary>
    [Test]
    public void BwaTrim_TrimmedLengths_EqualRealBwaAln()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(asm.GetManifestResourceNames().Single(n => n.EndsWith("bwa_trim_real_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        int n = 0, trimmed = 0;
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            using var doc = JsonDocument.Parse(line);
            var r = doc.RootElement;
            string seq = r.GetProperty("seq").GetString()!, qual = r.GetProperty("qual").GetString()!;
            foreach (var q in new[] { 10, 20, 30 })
            {
                var t = SequenceAssembler.QualityTrimReads([(seq, qual)], 0, q, 0, 33, SequenceAssembler.BwaMinReadLength);
                Assert.That(t, Has.Count.EqualTo(1));
                int expected = r.GetProperty("trimmed").GetProperty(q.ToString()).GetInt32();
                Assert.That(t[0].Length, Is.EqualTo(expected), $"{r.GetProperty("name").GetString()} Q={q}");
                if (expected < seq.Length) trimmed++;
            }

            n++;
        }

        Assert.That(n, Is.EqualTo(300));
        Assert.That(trimmed, Is.GreaterThan(200));
    }
}
