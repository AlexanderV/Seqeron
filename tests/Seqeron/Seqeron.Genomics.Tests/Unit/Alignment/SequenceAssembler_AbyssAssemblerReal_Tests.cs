// ASSEMBLY-DBG-001 R19e (F1740-F1779) — ABySS 2.3.7 `ABYSS` k-mer assembler as a second de Bruijn oracle.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R19e); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Oracle: tools/review/oracles/B10/abyss_assembler_real_oracle.py (apt abyss 2.3.7; TestData/Assembly/abyss_assembler_real_oracle.jsonl.gz).

using System.Text.Json;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_AbyssAssemblerReal_Tests
{
    private static string Rc(string s) => string.Create(s.Length, s, (span, src) =>
    {
        for (int i = 0; i < src.Length; i++)
            span[src.Length - 1 - i] = src[i] switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', var c => c };
    });

    private static string Canon(string s) { string r = Rc(s); return string.CompareOrdinal(s, r) <= 0 ? s : r; }

    private static int? OptInt(JsonElement row, string name) =>
        row.GetProperty(name).ValueKind == JsonValueKind.Null ? null : int.Parse(row.GetProperty(name).GetString()!, System.Globalization.CultureInfo.InvariantCulture);

    private static List<(string Seq, long Cov)> Real(JsonElement arr) =>
        arr.EnumerateArray().Select(x => (x[0].GetString()!, x[1].ValueKind == JsonValueKind.Null ? -1L : x[1].GetInt64())).ToList();

    /// <summary>Equal sets of contigs (modulo strand unless strand-specific); returns false and the difference otherwise.</summary>
    private static bool SameContigs(List<(string Seq, long Cov)> real, IReadOnlyList<AbyssContig> port, bool strandSpecific, out bool tie)
    {
        Func<string, string> key = strandSpecific ? (s => s) : Canon;
        var r = real.Select(c => (Key: key(c.Seq), c.Cov)).OrderBy(c => c.Key, StringComparer.Ordinal).ToList();
        var p = port.Select(c => (Key: key(c.Sequence), Cov: c.KmerCoverage)).OrderBy(c => c.Key, StringComparer.Ordinal).ToList();
        tie = false;
        if (r.SequenceEqual(p)) return true;
        // Bubble branches of equal summed multiplicity: the binary's choice follows its hash iteration order. Same multiset of (length, coverage) and
        // every differing contig pair has the same length and coverage.
        var onlyReal = r.Except(p).ToList();
        var onlyPort = p.Except(r).ToList();
        var sigR = onlyReal.Select(c => (c.Key.Length, c.Cov)).OrderBy(x => x).ToList();
        var sigP = onlyPort.Select(c => (c.Key.Length, c.Cov)).OrderBy(x => x).ToList();
        tie = sigR.Count > 0 && sigR.SequenceEqual(sigP);
        return false;
    }

    [Test]
    public void AssembleAbyss_MatchesRealAbyss_GeneratedReadSets_AllOptionCombinations()
    {
        var rows = OracleData.ReadRows("abyss_assembler_real_oracle.jsonl").Where(r => r.GetProperty("kind").GetString() == "abyss").ToList();
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(100));
        var mismatches = new List<string>();
        int exact = 0, ties = 0, empty = 0, withBubbles = 0, withTips = 0, withErosion = 0;
        foreach (var row in rows)
        {
            int k = row.GetProperty("k").GetInt32();
            bool ss = row.GetProperty("mode").GetString() == "ss";
            var reads = row.GetProperty("reads").EnumerateArray().Select(x => x.GetString()!).ToList();
            var ids = ss ? row.GetProperty("ids").EnumerateArray().Select(x => x.GetString()!).ToList() : null;
            double? c = row.GetProperty("c").ValueKind == JsonValueKind.Null ? null : double.Parse(row.GetProperty("c").GetString()!, System.Globalization.CultureInfo.InvariantCulture);
            var opt = new AbyssAssemblyOptions(OptInt(row, "e"), OptInt(row, "E"), OptInt(row, "t"), c, row.GetProperty("kc").GetInt32(), OptInt(row, "b"), ss);
            var got = AssembleAbyss(reads, k, opt, ids);
            var real = Real(row.GetProperty("contigs"));
            if (real.Count == 0) empty++;
            if (row.GetProperty("bubbles").GetInt32() > 0) withBubbles++;
            if (row.GetProperty("tips").GetInt32() > 0) withTips++;
            if (row.GetProperty("eroded").GetInt32() > 0) withErosion++;
            if (SameContigs(real, got.Contigs, ss, out bool tie)) exact++;
            else if (tie) ties++;
            else mismatches.Add($"case {row.GetProperty("case")} {row.GetProperty("mode")} k={k}: real {real.Count} contigs, port {got.Contigs.Count}");
        }
        Assert.That(mismatches, Is.Empty, string.Join("\n", mismatches.Take(8)));
        Assert.That(ties, Is.LessThanOrEqualTo(rows.Count / 20), "equal-coverage bubble branches (hash-order dependent in the binary)");
        Assert.That(exact + ties, Is.EqualTo(rows.Count));
        // the corpus must exercise the cleaning stages
        Assert.That(withBubbles, Is.GreaterThanOrEqualTo(15));
        Assert.That(withTips, Is.GreaterThanOrEqualTo(15));
        Assert.That(withErosion, Is.GreaterThanOrEqualTo(50));
        Assert.That(empty, Is.LessThan(rows.Count / 3));
    }

    [Test]
    public void AssembleAbyss_MatchesRealAbysspe_Stage1Contigs_OnSingleEndAndPairedLibraries()
    {
        var rows = OracleData.ReadRows("abyss_assembler_real_oracle.jsonl").Where(r => r.GetProperty("kind").GetString() == "pe").ToList();
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(30));
        var mismatches = new List<string>();
        int unitigsEqualStage1 = 0, scaffoldedLibraries = 0, paired = 0;
        foreach (var row in rows)
        {
            int k = row.GetProperty("k").GetInt32();
            var readsEl = row.GetProperty("reads");
            bool isPaired = row.GetProperty("paired").GetBoolean();
            var reads = isPaired
                ? readsEl.EnumerateObject().SelectMany(p => p.Value.EnumerateArray().Select(x => x.GetString()!)).ToList()
                : readsEl.EnumerateArray().Select(x => x.GetString()!).ToList();
            var got = AssembleAbyss(reads, k);
            var stage1 = Real(row.GetProperty("stage1"));
            if (!SameContigs(stage1, got.Contigs, false, out bool tie) && !tie)
                mismatches.Add($"pe case {row.GetProperty("case")} k={k} paired={isPaired}: stage1 {stage1.Count}, port {got.Contigs.Count}");
            var unitigs = Real(row.GetProperty("unitigs"));
            if (unitigs.Select(c => Canon(c.Seq)).OrderBy(s => s, StringComparer.Ordinal).SequenceEqual(stage1.Select(c => Canon(c.Seq)).OrderBy(s => s, StringComparer.Ordinal)))
                unitigsEqualStage1++;
            if (isPaired) { paired++; if (row.GetProperty("scaffolds").GetArrayLength() > 0) scaffoldedLibraries++; }
        }
        Assert.That(mismatches, Is.Empty, string.Join("\n", mismatches.Take(8)));
        Assert.That(paired, Is.GreaterThanOrEqualTo(10));
        Assert.That(scaffoldedLibraries, Is.EqualTo(paired), "every paired library produced scaffolds in the real pipeline");
        Assert.That(unitigsEqualStage1, Is.GreaterThan(0));
    }

    [Test]
    public void AssembleAbyss_ErrorFreeUnitigs_EqualAssembleDeBruijnTextbookGraph()
    {
        // With cleaning off the ABySS unitigs are the maximal non-branching paths of the (k-1)-overlap graph = AssembleDeBruijn(arcsFromReadAdjacencyOnly:false, no cleaning).
        string genome = "ACGTTGCAAGGCTTAACCGGTATCGATCGGCTAAGCTTGCATGCCGATAGGCTAACGTTAGCCTAGGATCCGATTAGC";
        var reads = new List<string>();
        for (int i = 0; i + 40 <= genome.Length; i += 3) reads.Add(genome.Substring(i, 40));
        const int k = 21;
        var abyss = AssembleAbyss(reads, k, new AbyssAssemblyOptions(Erode: 0, ErodeStrand: 0, TrimLength: 0, Coverage: 0, BubbleLength: 0));
        var dbg = AssembleDeBruijn(reads, new AssemblyParameters(KmerSize: k, MinContigLength: k), true, clipTips: false, removeBubbles: false, arcsFromReadAdjacencyOnly: false, velvetNodeContigs: false);
        Assert.That(abyss.Contigs.Select(c => Canon(c.Sequence)).OrderBy(s => s, StringComparer.Ordinal),
            Is.EqualTo(dbg.Contigs.Select(Canon).OrderBy(s => s, StringComparer.Ordinal)));
    }

    [Test]
    public void AssembleAbyss_SmallExample_EqualsRealBinaryOutput()
    {
        // Real `ABYSS -k21 -e0 -E0 -t0 -c0 -b0` on these 13 reads: one contig `>0 76 260` (76 bases, summed k-mer multiplicity 260).
        const string genome = "ACGTTGCAAGGCTTAACCGGTATCGATCGGCTAAGCTTGCATGCCGATAGGCTAACGTTAGCCTAGGATCCGATTAGC";
        var reads = new List<string>();
        for (int i = 0; i + 40 <= genome.Length; i += 3) reads.Add(genome.Substring(i, 40));
        var got = AssembleAbyss(reads, 21, new AbyssAssemblyOptions(Erode: 0, ErodeStrand: 0, TrimLength: 0, Coverage: 0, BubbleLength: 0));
        Assert.That(got.Contigs, Has.Count.EqualTo(1));
        Assert.That(Canon(got.Contigs[0].Sequence), Is.EqualTo(Canon(genome[..76])));
        Assert.That(got.Contigs[0].KmerCoverage, Is.EqualTo(260));
        Assert.That(got.LoadedKmers, Is.EqualTo(56));
    }

    [Test]
    public void AssembleAbyss_ArgumentValidation()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleAbyss(new[] { "ACGTACGT" }, 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleAbyss(new[] { "ACGTACGTAC" }, 5, new AbyssAssemblyOptions(BubbleLength: 5)));
        Assert.That(AssembleAbyss(Array.Empty<string>(), 5).Contigs, Is.Empty);
    }
}
