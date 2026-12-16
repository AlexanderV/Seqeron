// B10 R10-WP18 (F970-F989): reference quirks as explicit, documented modes (A22-12).
// Sources opened as text: loneknightpy/idba master src/release/idba_ud.cpp (AddPairs), src/assembly/assembly_utility.cpp (EstimateDistance, ReadHashAlignerRecords),
// src/basic/math.cpp (NormalCDF). Real binary: idba 1.1.3-8 (apt) idba_ud.

using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_ReferenceQuirks_R10WP18_Tests
{
    private static string Rc(string s) =>
        new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

    /// <summary>Two contigs of one genome bridged by error-free pairs of ONE insert size (sd = 0), the shape for which real idba_ud 1.1.3 segfaults in scaffolding.</summary>
    private static (string[] Contigs, List<string> Reads) FixedInsertPairs(int pairsPerStep = 7)
    {
        var rnd = new Random(5);
        var g = new string(Enumerable.Range(0, 4000).Select(_ => "ACGT"[rnd.Next(4)]).ToArray());
        const int L = 60, Ins = 400, GapFrom = 1900, GapTo = 2100;
        var reads = new List<string>();
        for (int st = 0; st + Ins <= g.Length; st += pairsPerStep)
        {
            bool inGap1 = st < GapTo && st + L > GapFrom, inGap2 = st + Ins - L < GapTo && st + Ins > GapFrom;
            if (inGap1 || inGap2) continue;
            reads.Add(g.Substring(st, L));
            reads.Add(Rc(g.Substring(st + Ins - L, L)));
        }

        return (new[] { g.Substring(0, GapFrom), g.Substring(GapTo) }, reads);
    }

    /// <summary>Reference: sd = 0 makes <c>right / sd</c> infinite, <c>int(x * 1000 + 0.5)</c> is INT_MIN on x86 and <c>normal_cdf_table[INT_MIN]</c> crashes (idba_ud 1.1.3: SIGSEGV after "expected coverage"). Default = the limit value; the strict mode throws.</summary>
    [Test]
    public void ScaffoldIdba_ZeroInsertSd_DefaultLimit_StrictThrows()
    {
        var (contigs, reads) = FixedInsertPairs();
        var lib = new[] { (IReadOnlyList<string>)reads };
        var res = ScaffoldIdba(contigs, 40, lib);
        Assert.That(res.Levels[0].Library!.StdDev, Is.EqualTo(0.0));
        Assert.That(res.Levels[0].Library!.Mean, Is.EqualTo(400.0));
        Assert.Throws<InvalidOperationException>(() => ScaffoldIdba(contigs, 40, lib, new IdbaScaffoldOptions(ThrowOnReferenceUndefinedNormalCdf: true)));
    }

    [Test]
    public void IdbaNormalCdf_Strict_ThrowsOnNaNInfAndHuge_FiniteValuesUnchanged()
    {
        foreach (var x in new[] { double.NaN, double.PositiveInfinity, double.NegativeInfinity, 3e6, -3e6 })
            Assert.Throws<InvalidOperationException>(() => IdbaNormalCdf(x, true), $"x = {x}");
        // x = 2e6 -> index 2 000 000 000 < INT_MAX: the reference returns 1 (index >= 5000), as does the default
        Assert.That(IdbaNormalCdf(2e6, true), Is.EqualTo(1.0));
        Assert.That(IdbaNormalCdf(-1.234, true), Is.EqualTo(IdbaNormalCdf(-1.234)));
        Assert.That(IdbaNormalCdf(double.PositiveInfinity), Is.EqualTo(1.0));
        Assert.That(IdbaNormalCdf(double.NegativeInfinity), Is.EqualTo(0.0));
    }

    /// <summary>The trailing odd read of a library is ignored (reference: <c>records2</c> is a fresh deque per iteration of AddPairs and the read past EOF leaves it empty): the scaffold result is identical with and without it.</summary>
    [Test]
    public void ScaffoldIdba_TrailingOddRead_IsIgnored()
    {
        var (contigs, reads) = FixedInsertPairs(3);
        // noisy insert sizes so that sd > 0 and an edge exists
        var even = new[] { (IReadOnlyList<string>)reads };
        var odd = new[] { (IReadOnlyList<string>)reads.Concat(new[] { reads[^2] }).ToList() };
        var a = ScaffoldIdba(contigs, 40, even);
        var b = ScaffoldIdba(contigs, 40, odd);
        Assert.That(b.Levels[0].Scaffolds, Is.EqualTo(a.Levels[0].Scaffolds));
        Assert.That(b.Levels[0].Edges, Is.EqualTo(a.Levels[0].Edges));
        Assert.That(b.Levels[0].Library, Is.EqualTo(a.Levels[0].Library));
    }

    private static List<System.Text.Json.JsonElement> RealRows()
    {
        var asm = System.Reflection.Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(asm.GetManifestResourceNames().Single(n => n.EndsWith("idba_scaffold_real_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var rows = new List<System.Text.Json.JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0) rows.Add(System.Text.Json.JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static string RcN(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => c }).ToArray());

    private static string Canon(string s) { var r = RcN(s); return string.CompareOrdinal(s, r) <= 0 ? s : r; }

    /// <summary>Real idba_ud 1.1.3 with jittered insert sizes (sd &gt; 0): the scaffolds (scaffold.fa) equal AssembleIdbaUd's, up to strand and order, on 3/3 cases.</summary>
    [Test]
    public void AssembleIdbaUd_Scaffolds_EqualRealIdbaUd_JitteredInserts()
    {
        var rows = RealRows().Where(r => r.GetProperty("kind").GetString() == "jitter").ToList();
        Assert.That(rows, Has.Count.EqualTo(3));
        foreach (var r in rows)
        {
            var reads = r.GetProperty("reads").EnumerateArray().Select(x => x.GetString()!).ToArray();
            var ks = r.GetProperty("ks").EnumerateArray().Select(x => x.GetInt32()).ToList();
            var got = AssembleIdbaUd(reads, ks, scaffold: new IdbaScaffoldOptions());
            var real = r.GetProperty("scaffolds").EnumerateArray().Select(x => Canon(x.GetString()!)).OrderBy(x => x, StringComparer.Ordinal).ToList();
            Assert.That(got.Scaffolds!.Scaffolds.Select(Canon).OrderBy(x => x, StringComparer.Ordinal).ToList(), Is.EqualTo(real), r.GetProperty("name").GetString());
        }
    }

    /// <summary>Real idba_ud 1.1.3 with ONE insert size (sd = 0) segfaults in the scaffolder (exit -11 after "expected coverage"); the port returns the limit-value scaffolds by default and throws in the strict mode.</summary>
    [Test]
    public void AssembleIdbaUd_ZeroSd_RealBinaryCrashes_StrictModeThrows()
    {
        var rows = RealRows().Where(r => r.GetProperty("kind").GetString() == "fixed").ToList();
        Assert.That(rows, Has.Count.EqualTo(2));
        foreach (var r in rows)
        {
            Assert.That(r.GetProperty("exit").GetInt32(), Is.EqualTo(-11), "real idba_ud: SIGSEGV");
            Assert.That(r.GetProperty("log_tail").EnumerateArray().Last().GetString(), Does.StartWith("expected coverage"));
            var reads = r.GetProperty("reads").EnumerateArray().Select(x => x.GetString()!).ToArray();
            var ks = r.GetProperty("ks").EnumerateArray().Select(x => x.GetInt32()).ToList();
            Assert.That(AssembleIdbaUd(reads, ks, scaffold: new IdbaScaffoldOptions()).Scaffolds!.Scaffolds, Is.Not.Empty);
            Assert.Throws<InvalidOperationException>(() => AssembleIdbaUd(reads, ks, scaffold: new IdbaScaffoldOptions(ThrowOnReferenceUndefinedNormalCdf: true)), r.GetProperty("name").GetString()!);
        }
    }
}
