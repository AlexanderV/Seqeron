using System.Reflection;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Chromosome;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;
using NucmerOptions = Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer.NucmerOptions;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-COMPARE-001 R4-WP11a (A21-39): nucmer <c>--maxmatch</c> and the <c>--sam-short</c> / <c>--sam-long</c> writer.
/// Sources (read as text): mummer4 include/mummer/sparseSA.hpp (findMEM_each, findMAM_each, findMUM_each), src/umd/nucmer.cc and
/// nucmer_cmdline.yaggo (match types), include/mummer/postnuc.hh (printSAMAlignments, error_iterator_type) and src/tigr/postnuc.cc
/// (createCIGAR, createMD). Oracles: tools/review/oracles/B10/nucmer_anchor_oracle.py (120 cases x 3 match types, brute-force definitions)
/// and nucmer_sam_oracle.py (70 SAM documents, 235 alignments built from known edit scripts).
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_NucmerMaxMatchSam_Tests
{
    private static List<JsonElement> Rows(string name)
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith(name, StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0) rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static List<(string, string)> Pairs(JsonElement e) => e.EnumerateArray().Select(x => (x[0].GetString()!, x[1].GetString()!)).ToList();

    // ---- anchors ---------------------------------------------------------------------------------------------------------

    [Test]
    public void FindNucmerAnchors_AllMatchTypes_MatchBruteForceOracle_120Cases()
    {
        var rows = Rows("nucmer_anchor_oracle.jsonl");
        Assert.That(rows, Has.Count.EqualTo(120));
        int compared = 0, memExtra = 0;
        foreach (var (c, i) in rows.Select((c, i) => (c, i)))
        {
            var refs = Pairs(c.GetProperty("refs"));
            var qrys = Pairs(c.GetProperty("qrys"));
            int l = c.GetProperty("minMatch").GetInt32();
            bool fo = c.GetProperty("forwardOnly").GetBoolean(), ro = c.GetProperty("reverseOnly").GetBoolean();
            foreach (var (mode, o) in new[]
            {
                ("maxmatch", new NucmerOptions { MinMatch = l, MaxMatch = true, ForwardOnly = fo, ReverseOnly = ro }),
                ("mumreference", new NucmerOptions { MinMatch = l, ForwardOnly = fo, ReverseOnly = ro }),
                ("mum", new NucmerOptions { MinMatch = l, UniqueInBoth = true, ForwardOnly = fo, ReverseOnly = ro }),
            })
            {
                var got = FindNucmerAnchors(refs, qrys, o)
                    .Select(a => (Array.FindIndex(refs.ToArray(), r => r.Item1 == a.Reference), Array.FindIndex(qrys.ToArray(), q => q.Item1 == a.Query),
                        a.ReferenceStart, a.QueryStart, a.Length, a.Reverse ? 1 : 0))
                    .OrderBy(t => t).ToList();
                var expected = c.GetProperty("expected").GetProperty(mode).EnumerateArray()
                    .Select(r => (r[0].GetInt32(), r[1].GetInt32(), r[2].GetInt32(), r[3].GetInt32(), r[4].GetInt32(), r[5].GetInt32()))
                    .OrderBy(t => t).ToList();
                Assert.That(got, Is.EqualTo(expected), $"case {i} {mode}");
                compared++;
            }

            int nMem = c.GetProperty("expected").GetProperty("maxmatch").GetArrayLength();
            int nMam = c.GetProperty("expected").GetProperty("mumreference").GetArrayLength();
            if (nMem > nMam) memExtra++;
        }

        Assert.That(compared, Is.EqualTo(360));
        Assert.That(memExtra, Is.GreaterThan(30), "the corpus has repeats: --maxmatch finds more than --mumreference");
    }

    [Test]
    public void FindNucmerAnchors_MatchTypesAreNested()
    {
        var refs = new List<(string, string)> { ("r", "ACGTACGTTTGACCAGTAGGACCATTGACGTACGTTTGACCAGT") };
        var qry = new List<(string, string)> { ("q", "TTGACCAGTAGGACCATTGACGTACGTTTGACCAGTAA") };
        var mem = FindNucmerAnchors(refs, qry, new NucmerOptions { MinMatch = 8, MaxMatch = true }).Select(a => (a.ReferenceStart, a.QueryStart, a.Length, a.Reverse)).ToHashSet();
        var mam = FindNucmerAnchors(refs, qry, new NucmerOptions { MinMatch = 8 }).Select(a => (a.ReferenceStart, a.QueryStart, a.Length, a.Reverse)).ToHashSet();
        var mum = FindNucmerAnchors(refs, qry, new NucmerOptions { MinMatch = 8, UniqueInBoth = true }).Select(a => (a.ReferenceStart, a.QueryStart, a.Length, a.Reverse)).ToHashSet();
        Assert.That(mam.IsSubsetOf(mem), Is.True);
        Assert.That(mum.IsSubsetOf(mam), Is.True);
        Assert.That(mem.Count, Is.GreaterThan(mam.Count), "the repeated 'TTGACCAGT' is not unique in the reference");
    }

    [Test]
    public void NucmerAlign_MaxMatch_AlignsBothCopiesOfARepeat_DefaultDoesNot()
    {
        var rng = new Random(11);
        string Rand(int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string unit = Rand(300);
        // the unit is flanked by G..A in the reference and C..C in the query: the maximal match is exactly the unit, which occurs twice
        string reference = Rand(200) + "G" + unit + "A" + Rand(250) + "G" + unit + "A" + Rand(200);
        string query = Rand(60) + "C" + unit + "C" + Rand(60);
        var refs = new[] { ("R", reference) };
        var qry = new[] { ("Q", query) };
        var def = NucmerAlign(refs, qry);
        var max = NucmerAlign(refs, qry, new NucmerOptions { MaxMatch = true });
        Assert.That(def.Where(a => a.ReferenceEnd - a.ReferenceStart > 200), Is.Empty, "the repeat is not unique in the reference: no anchor (mumreference)");
        var big = max.Where(a => a.ReferenceEnd - a.ReferenceStart >= 290).ToList();
        Assert.That(big.Select(a => a.ReferenceStart).Distinct().Count(), Is.EqualTo(2), "both copies are aligned (maxmatch)");
        Assert.That(big.All(a => a.Errors == 0), Is.True);
    }

    [Test]
    public void NucmerOptions_MaxMatchAndMum_Conflict()
    {
        var refs = new[] { ("R", "ACGTACGTACGTAGCTAGCTAGCTAGGATCC") };
        var o = new NucmerOptions { MaxMatch = true, UniqueInBoth = true };
        Assert.Throws<ArgumentException>(() => NucmerAlign(refs, refs, o));
        Assert.Throws<ArgumentException>(() => FindNucmerAnchors(refs, refs, o));
        Assert.Throws<ArgumentException>(() => NucmerAlignSam(refs, refs, o));
    }

    // ---- SAM ---------------------------------------------------------------------------------------------------------------

    [Test]
    public void FormatNucmerSam_MatchesOracle_70Documents()
    {
        var rows = Rows("nucmer_sam_oracle.jsonl");
        Assert.That(rows, Has.Count.EqualTo(70));
        int alignments = 0, longDocs = 0, hardClipped = 0, reverse = 0;
        foreach (var (c, i) in rows.Select((c, i) => (c, i)))
        {
            var refs = Pairs(c.GetProperty("refs"));
            var qrys = Pairs(c.GetProperty("qrys"));
            var aligns = c.GetProperty("aligns").EnumerateArray().Select(a =>
            {
                string rid = a.GetProperty("ref").GetString()!, qid = a.GetProperty("qry").GetString()!;
                return new NucmerAlignment(rid, qid, refs.Single(r => r.Item1 == rid).Item2.Length, qrys.Single(q => q.Item1 == qid).Item2.Length,
                    a.GetProperty("sA").GetInt32(), a.GetProperty("eA").GetInt32(), a.GetProperty("sBpub").GetInt32(), a.GetProperty("eBpub").GetInt32(),
                    a.GetProperty("errors").GetInt32(), a.GetProperty("simErrors").GetInt32(), a.GetProperty("nonAlphas").GetInt32(),
                    a.GetProperty("delta").EnumerateArray().Select(d => d.GetInt32()).ToArray());
            }).ToList();
            bool isLong = c.GetProperty("long").GetBoolean();
            string text = FormatNucmerSam(aligns, refs, qrys, isLong, c.GetProperty("minLen").GetInt32(), c.GetProperty("version").GetString()!, c.GetProperty("cmdline").GetString()!);
            Assert.That(text, Is.EqualTo(c.GetProperty("sam").GetString()), $"document {i}");
            alignments += aligns.Count;
            if (isLong) longDocs++;
            hardClipped += text.Split('\n').Count(l => l.Split('\t').Length > 2 && int.TryParse(l.Split('\t')[1], out int f) && (f & 0x800) != 0);
            reverse += aligns.Count(a => a.IsReverse);
        }

        Assert.That(alignments, Is.GreaterThanOrEqualTo(200));
        Assert.That(longDocs, Is.GreaterThan(20));
        Assert.That(hardClipped, Is.GreaterThan(20), "secondary (hard-clipped) alignments are exercised");
        Assert.That(reverse, Is.GreaterThan(40), "reverse-strand alignments (flag 0x10) are exercised");
    }

    [Test]
    public void NucmerAlignSam_EndToEnd_CigarAndTagsAreConsistentWithTheAlignment()
    {
        var rng = new Random(23);
        string Rand(int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string reference = Rand(600);
        // query = a mutated copy of reference[100..500) with one deletion and one insertion, plus flanks; second query = reverse complement
        string part = reference.Substring(100, 400);
        part = part.Remove(150, 3).Insert(300, "GTA");
        char[] pc = part.ToCharArray();
        pc[50] = pc[50] == 'A' ? 'C' : 'A';
        part = new string(pc);
        string query = Rand(30) + part + Rand(20);
        string rc = new(query.Reverse().Select(b => b switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
        var refs = new[] { ("chr", reference) };
        var qrys = new[] { ("fwd", query), ("rev", rc) };
        string sam = NucmerAlignSam(refs, qrys, new NucmerOptions { MinMatch = 15, MinCluster = 40 }, longFormat: true, commandLine: "nucmer --sam-long R Q");
        string[] lines = sam.TrimEnd('\n').Split('\n');
        Assert.That(lines[0], Is.EqualTo("@HD\tVN:1.4\tSO:unsorted"));
        Assert.That(lines[1], Is.EqualTo("@SQ\tSN:chr\tLN:600"));
        Assert.That(lines[2], Does.StartWith("@PG\tID:nucmer\tPN:nucmer\tVN:4.0.0\tCL:\"nucmer --sam-long R Q\""));
        var records = lines.Skip(3).Select(l => l.Split('\t')).ToList();
        Assert.That(records.Select(r => r[0]).Distinct().Order(), Is.EqualTo(new[] { "fwd", "rev" }));
        foreach (var r in records.Where(r => (int.Parse(r[1]) & 0x800) == 0))
        {
            Assert.That(r[2], Is.EqualTo("chr"));
            string cigar = r[5];
            var ops = System.Text.RegularExpressions.Regex.Matches(cigar, @"(\d+)([MIDSH])").Select(m => (int.Parse(m.Groups[1].Value), m.Groups[2].Value[0])).ToList();
            Assert.That(ops.Where(o => o.Item2 is 'M' or 'I' or 'S').Sum(o => o.Item1), Is.EqualTo(query.Length), $"{r[0]}: query length from CIGAR");
            int refSpan = ops.Where(o => o.Item2 is 'M' or 'D').Sum(o => o.Item1);
            Assert.That(refSpan, Is.GreaterThan(380).And.LessThan(420));
            Assert.That(r[9], Has.Length.EqualTo(query.Length), "long format: full lower-case query");
            Assert.That(r[9], Is.EqualTo(r[9].ToLowerInvariant()));
            Assert.That(r[11], Does.StartWith("NM:i:"));
            Assert.That(int.Parse(r[11][5..]), Is.GreaterThanOrEqualTo(5), "1 substitution + 3 deleted + 3 inserted bases");
            Assert.That(r[12], Does.StartWith("MD:Z:"));
            Assert.That(r[1] == "16", Is.EqualTo(r[0] == "rev"), "flag 0x10 exactly for the reverse-complemented query");
            Assert.That(r[4], Is.EqualTo("30"));
        }

        string shortSam = NucmerAlignSam(refs, qrys, new NucmerOptions { MinMatch = 15, MinCluster = 40 });
        var shortRecs = shortSam.TrimEnd('\n').Split('\n').Skip(3).Select(l => l.Split('\t')).ToList();
        Assert.That(shortRecs.All(r => r[9] == "*" && r.Length == 12), Is.True, "short format: SEQ '*' and no MD tag");
    }

    [Test]
    public void FormatNucmerSam_Arguments()
    {
        Assert.Throws<ArgumentNullException>(() => FormatNucmerSam(null!, [], []));
        Assert.Throws<ArgumentOutOfRangeException>(() => FormatNucmerSam([], [], [], minAlignment: -1));
        string empty = FormatNucmerSam([], [("a", "ACGT")], []);
        Assert.That(empty, Is.EqualTo("@HD\tVN:1.4\tSO:unsorted\n@SQ\tSN:a\tLN:4\n@PG\tID:nucmer\tPN:nucmer\tVN:4.0.0\tCL:\"nucmer\"\n"));
    }
}
