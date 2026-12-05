using System.Reflection;
using System.Text.Json;
using Seqeron.Genomics.Chromosome;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;
using NucmerOptions = Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer.NucmerOptions;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-COMPARE-001 (B10 R1-WP24, A13-3 / A13-4): MUMmer 4 nucmer anchor extension (postnuc / sw_align) and
/// delta-filter. Oracle rows: tools/review/oracles/B10/nucmer_extend_oracle.py (independent transcription of
/// sw_align.cc / postnuc.cc / delta.cc; engine scores cross-checked with Biopython PairwiseAligner; rand() from libc).
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_NucmerExtension_Tests
{
    private static IEnumerable<JsonElement> Rows(string name)
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith(name, StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0)
                rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static string Random(Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    private static string ReverseComplement(string s)
        => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => 'N' }).ToArray());

    /// <summary>Independent recount of the errors from the delta encoding and the sequences.</summary>
    private static (int Errors, int AlignedRef) Recount(NucmerAlignment a, string reference, string query)
    {
        string q = a.IsReverse ? ReverseComplement(query) : query;
        int qs = a.IsReverse ? query.Length - a.QueryStart + 1 : a.QueryStart;
        int i = a.ReferenceStart, j = qs, errors = 0;
        foreach (int d in a.Delta)
        {
            for (int k = 1; k < Math.Abs(d); k++, i++, j++)
                if (char.ToUpperInvariant(reference[i - 1]) != char.ToUpperInvariant(q[j - 1]))
                    errors++;
            errors++;
            if (d > 0)
                i++;
            else
                j++;
        }
        for (; i <= a.ReferenceEnd; i++, j++)
            if (char.ToUpperInvariant(reference[i - 1]) != char.ToUpperInvariant(q[j - 1]))
                errors++;
        return (errors, j - 1);
    }

    [Test]
    public void NucmerAlign_OracleRows_MatchTranscribedExtension()
    {
        int cases = 0;
        foreach (var c in Rows("nucmer_extend_oracle.jsonl"))
        {
            string r = c.GetProperty("reference").GetString()!, q = c.GetProperty("query").GetString()!;
            var al = NucmerAlign(new[] { ("r", r) }, new[] { ("q", q) }, new NucmerOptions { UniqueInBoth = true });
            Assert.That(al, Has.Count.EqualTo(1), $"case {cases}");
            var a = al[0];
            Assert.That((a.ReferenceStart, a.ReferenceEnd, a.QueryStart, a.QueryEnd),
                Is.EqualTo((c.GetProperty("sA").GetInt32(), c.GetProperty("eA").GetInt32(), c.GetProperty("sB").GetInt32(), c.GetProperty("eB").GetInt32())), $"case {cases} coords");
            Assert.That(a.Errors, Is.EqualTo(c.GetProperty("errors").GetInt32()), $"case {cases} errors");
            Assert.That(a.SimilarityErrors, Is.EqualTo(c.GetProperty("sim").GetInt32()), $"case {cases} sim");
            Assert.That(a.NonAlphas, Is.EqualTo(c.GetProperty("nonalpha").GetInt32()), $"case {cases} nonalpha");
            Assert.That(a.Delta, Is.EqualTo(c.GetProperty("delta").EnumerateArray().Select(x => x.GetInt32()).ToArray()), $"case {cases} delta");
            Assert.That(a.AlignmentLength, Is.EqualTo(c.GetProperty("total").GetInt32()), $"case {cases} total");
            cases++;
        }
        Assert.That(cases, Is.GreaterThanOrEqualTo(10));
    }

    private static void AssertRecord(NucmerAlignment a, JsonElement rec, string what)
    {
        Assert.That((a.ReferenceStart, a.ReferenceEnd, a.QueryStart, a.QueryEnd),
            Is.EqualTo((rec.GetProperty("sA").GetInt32(), rec.GetProperty("eA").GetInt32(), rec.GetProperty("sB").GetInt32(), rec.GetProperty("eB").GetInt32())), $"{what} coords");
        Assert.That(a.Errors, Is.EqualTo(rec.GetProperty("errors").GetInt32()), $"{what} errors");
        Assert.That(a.SimilarityErrors, Is.EqualTo(rec.GetProperty("sim").GetInt32()), $"{what} sim");
        Assert.That(a.Delta, Is.EqualTo(rec.GetProperty("delta").EnumerateArray().Select(x => x.GetInt32()).ToArray()), $"{what} delta");
    }

    /// <summary>
    /// nucmer <c>-f</c> / <c>-r</c> (nucmer.cc <c>options.orientation &amp; FORWARD / REVERSE</c>): oracle nucmer_strand_oracle.py — the single-cluster
    /// extension transcription applied to the query (-f) and to its reverse complement (-r); a query = forward part + reverse-complemented part.
    /// </summary>
    [Test]
    public void NucmerAlign_ForwardOnly_ReverseOnly_MatchTheStrandOracle()
    {
        int cases = 0;
        foreach (var c in Rows("nucmer_strand_oracle.jsonl"))
        {
            string r = c.GetProperty("reference").GetString()!, q = c.GetProperty("query").GetString()!;
            var fwd = NucmerAlign(new[] { ("r", r) }, new[] { ("q", q) }, new NucmerOptions { UniqueInBoth = true, ForwardOnly = true });
            var rev = NucmerAlign(new[] { ("r", r) }, new[] { ("q", q) }, new NucmerOptions { UniqueInBoth = true, ReverseOnly = true });
            Assert.That(fwd, Has.Count.EqualTo(1), $"case {cases} -f");
            Assert.That(rev, Has.Count.EqualTo(1), $"case {cases} -r");
            Assert.That(fwd[0].IsReverse, Is.False);
            Assert.That(rev[0].IsReverse, Is.True);
            AssertRecord(fwd[0], c.GetProperty("fwd"), $"case {cases} -f");
            AssertRecord(rev[0], c.GetProperty("rev"), $"case {cases} -r");
            cases++;
        }
        Assert.That(cases, Is.GreaterThanOrEqualTo(10));
    }

    [Test]
    public void NucmerAlign_DefaultStrands_ReportBothStrandsOfTheQuery()
    {
        var c = Rows("nucmer_strand_oracle.jsonl").First();
        string r = c.GetProperty("reference").GetString()!, q = c.GetProperty("query").GetString()!;
        var both = NucmerAlign(new[] { ("r", r) }, new[] { ("q", q) }, new NucmerOptions { UniqueInBoth = true });
        Assert.That(both.Select(a => a.IsReverse).Distinct().Count(), Is.EqualTo(2));
        Assert.That(both.Count(a => !a.IsReverse), Is.EqualTo(1));
        Assert.That(both.Count(a => a.IsReverse), Is.EqualTo(1));
    }

    [Test]
    public void NucmerAlign_ForwardAndReverseConflict_Throws()
    {
        var s = new[] { ("s", "ACGTACGTAC") };
        Assert.Throws<ArgumentException>(() => NucmerAlign(s, s, new NucmerOptions { ForwardOnly = true, ReverseOnly = true }));
    }

    [Test]
    public void NucmerAlign_IdenticalSequences_OneFullLengthAlignment_Identity100()
    {
        string r = Random(new Random(1), 500);
        var al = NucmerAlign(new[] { ("r", r) }, new[] { ("q", r) });
        Assert.That(al, Has.Count.EqualTo(1));
        Assert.That((al[0].ReferenceStart, al[0].ReferenceEnd, al[0].QueryStart, al[0].QueryEnd), Is.EqualTo((1, 500, 1, 500)));
        Assert.That(al[0].Errors, Is.EqualTo(0));
        Assert.That(al[0].Identity, Is.EqualTo(100.0));
        Assert.That(al[0].Delta, Is.Empty);
    }

    [Test]
    public void NucmerAlign_SingleSubstitutionBetweenAnchors_IdentityFromRealBlock()
    {
        // 600 bp, one substitution at position 300 (1-based): two anchors, joined by the aligner: 1 error / 600.
        string r = Random(new Random(2), 600);
        string q = r.Substring(0, 299) + (r[299] == 'A' ? 'C' : 'A') + r.Substring(300);
        var al = NucmerAlign(new[] { ("r", r) }, new[] { ("q", q) });
        Assert.That(al, Has.Count.EqualTo(1));
        Assert.That(al[0].Errors, Is.EqualTo(1));
        Assert.That(al[0].Delta, Is.Empty);
        Assert.That(al[0].Identity, Is.EqualTo((600 - 1) / 600.0 * 100.0).Within(1e-4));
        Assert.That((al[0].ReferenceStart, al[0].ReferenceEnd), Is.EqualTo((1, 600)));
    }

    [Test]
    public void NucmerAlign_DeletionInQuery_ProducesIndelDelta()
    {
        string r = Random(new Random(3), 600);
        string q = r.Remove(300, 3); // 3 bp deleted from the query = 3 extra reference bases (positive deltas)
        var al = NucmerAlign(new[] { ("r", r) }, new[] { ("q", q) });
        Assert.That(al, Has.Count.EqualTo(1));
        Assert.That(al[0].Delta.Count, Is.EqualTo(3));
        Assert.That(al[0].Delta.All(d => d > 0));
        Assert.That(al[0].Errors, Is.EqualTo(3));
        var (errors, _) = Recount(al[0], r, q);
        Assert.That(errors, Is.EqualTo(al[0].Errors));
    }

    [Test]
    public void NucmerAlign_ReverseComplementQuery_ReverseAlignment()
    {
        string r = Random(new Random(4), 400);
        string q = ReverseComplement(r);
        var al = NucmerAlign(new[] { ("r", r) }, new[] { ("q", q) });
        Assert.That(al, Has.Count.EqualTo(1));
        Assert.That(al[0].IsReverse);
        Assert.That((al[0].ReferenceStart, al[0].ReferenceEnd, al[0].QueryStart, al[0].QueryEnd), Is.EqualTo((1, 400, 400, 1)));
        Assert.That(al[0].Identity, Is.EqualTo(100.0));
    }

    [Test]
    public void NucmerAlign_ExtensionReachesPastMums_NoExtend_StopsAtAnchors()
    {
        string r = Random(new Random(5), 800);
        // Mutate every 25th base: no 20-mer survives except in the windows; the extension still recovers most of the block.
        var chars = r.ToCharArray();
        for (int i = 12; i < chars.Length; i += 40)
            chars[i] = chars[i] == 'A' ? 'C' : 'A';
        string q = new(chars);
        var ext = NucmerAlign(new[] { ("r", r) }, new[] { ("q", q) }, new NucmerOptions { MinCluster = 40 });
        var noExt = NucmerAlign(new[] { ("r", r) }, new[] { ("q", q) }, new NucmerOptions { MinCluster = 40, Extend = false });
        Assert.That(ext.Sum(a => a.AlignmentLength), Is.GreaterThanOrEqualTo(noExt.Sum(a => a.AlignmentLength)));
        Assert.That(ext[0].ReferenceStart, Is.LessThanOrEqualTo(noExt[0].ReferenceStart));
        Assert.That(ext[0].Identity, Is.EqualTo(100.0 * (ext[0].AlignmentLength - ext[0].Errors) / ext[0].AlignmentLength).Within(1e-3));
    }

    [Test]
    public void NucmerAlign_InvalidOptions_Throw()
    {
        var s = new[] { ("a", "ACGT") };
        Assert.Throws<ArgumentOutOfRangeException>(() => NucmerAlign(s, s, new NucmerOptions { BreakLength = 0 }));
        Assert.Throws<ArgumentOutOfRangeException>(() => NucmerAlign(s, s, new NucmerOptions { BreakLength = 10001 }));
        Assert.Throws<ArgumentOutOfRangeException>(() => NucmerAlign(s, s, new NucmerOptions { MinCluster = 0 }));
        Assert.Throws<ArgumentNullException>(() => NucmerAlign(null!, s));
    }

    [Test]
    public void NucmerAlign_Fuzz_RecountedErrorsMatchReported_AndBoundsHold()
    {
        var rng = new Random(77);
        int total = 0;
        for (int t = 0; t < 40; t++)
        {
            string r = Random(rng, rng.Next(200, 700));
            var q = new System.Text.StringBuilder();
            foreach (char ch in r)
            {
                double x = rng.NextDouble();
                if (x < 0.04)
                    q.Append("ACGT"[rng.Next(4)]);
                else if (x >= 0.05 && x < 0.06)
                    q.Append(ch).Append("ACGT"[rng.Next(4)]);
                else if (x >= 0.06)
                    q.Append(ch);
            }
            string query = rng.Next(2) == 0 ? q.ToString() : ReverseComplement(q.ToString());
            foreach (var a in NucmerAlign(new[] { ("r", r) }, new[] { ("q", query) }))
            {
                Assert.That(a.ReferenceStart, Is.InRange(1, r.Length));
                Assert.That(a.ReferenceEnd, Is.InRange(a.ReferenceStart, r.Length));
                Assert.That(Math.Min(a.QueryStart, a.QueryEnd), Is.GreaterThanOrEqualTo(1));
                Assert.That(Math.Max(a.QueryStart, a.QueryEnd), Is.LessThanOrEqualTo(query.Length));
                var (errors, endQ) = Recount(a, r, query);
                Assert.That(errors, Is.EqualTo(a.Errors), $"trial {t}");
                int expectedEndQ = a.IsReverse ? query.Length - a.QueryEnd + 1 : a.QueryEnd;
                Assert.That(endQ, Is.EqualTo(expectedEndQ), $"trial {t} query end");
                Assert.That(a.Identity, Is.InRange(0.0, 100.0));
                total++;
            }
        }
        Assert.That(total, Is.GreaterThan(20));
    }

    // ---------------------------------------------------------------------------------- delta-filter

    private static NucmerAlignment Aln(JsonElement a) => new(
        a.GetProperty("ref").GetString()!, a.GetProperty("qry").GetString()!,
        a.GetProperty("lenR").GetInt32(), a.GetProperty("lenQ").GetInt32(),
        a.GetProperty("sR").GetInt32(), a.GetProperty("eR").GetInt32(), a.GetProperty("sQ").GetInt32(), a.GetProperty("eQ").GetInt32(),
        a.GetProperty("errors").GetInt32(), a.GetProperty("errors").GetInt32(), 0, Array.Empty<int>());

    [Test]
    public void DeltaFilter_OracleRows_MatchTranscribedFilter()
    {
        int cases = 0;
        foreach (var c in Rows("delta_filter_oracle.jsonl"))
        {
            var input = c.GetProperty("alignments").EnumerateArray().Select(Aln).ToList();
            var o = c.GetProperty("options");
            double Get(string n, double d) => o.TryGetProperty(n, out var v) ? v.GetDouble() : d;
            bool Flag(string n) => o.TryGetProperty(n, out var v) && v.GetBoolean();
            var opts = new DeltaFilterOptions
            {
                MinIdentity = Get("i", 0), MinLength = (int)Get("l", 0), MinUnique = Get("u", 0),
                QueryLis = Flag("q"), ReferenceLis = Flag("r"), MaxOverlap = Get("o", 100), Epsilon = Get("eps", -1),
            };
            var kept = DeltaFilter(input, opts);
            var expected = c.GetProperty("keep").EnumerateArray().Select(k => input[k.GetInt32()]).ToList();
            Assert.That(kept, Is.EqualTo(expected), $"case {cases} options {o}");
            cases++;
        }
        Assert.That(cases, Is.GreaterThanOrEqualTo(20));
    }

    [Test]
    public void DeltaFilter_MinIdentityAndLength_AreFilters()
    {
        var hi = new NucmerAlignment("r", "q", 1000, 1000, 1, 200, 1, 200, 2, 2, 0, Array.Empty<int>());   // 99 %
        var lo = new NucmerAlignment("r", "q", 1000, 1000, 301, 500, 301, 500, 40, 40, 0, Array.Empty<int>()); // 80 %
        var kept = DeltaFilter(new[] { hi, lo }, new DeltaFilterOptions { MinIdentity = 95 });
        Assert.That(kept, Is.EqualTo(new[] { hi }));
        kept = DeltaFilter(new[] { hi, lo }, new DeltaFilterOptions { MinLength = 201 });
        Assert.That(kept, Is.Empty);
        Assert.That(DeltaFilter(new[] { hi, lo }), Is.EqualTo(new[] { hi, lo }));
    }

    [Test]
    public void DeltaFilter_QueryLis_KeepsBestHitOfOverlappingQueryRegion()
    {
        // Two alignments cover the same query region; -q keeps the higher identity*length one.
        var good = new NucmerAlignment("r1", "q", 1000, 500, 1, 400, 1, 400, 0, 0, 0, Array.Empty<int>());
        var worse = new NucmerAlignment("r2", "q", 1000, 500, 11, 410, 1, 400, 60, 60, 0, Array.Empty<int>());
        var kept = DeltaFilter(new[] { good, worse }, new DeltaFilterOptions { QueryLis = true });
        Assert.That(kept, Is.EqualTo(new[] { good }));
        // -m = union of -r and -q: `worse` is the only (hence best) hit of its reference positions on r2, so it is kept;
        // -1 = intersection: it is not the best hit of its query positions, so it is dropped.
        Assert.That(DeltaFilter(new[] { good, worse }, new DeltaFilterOptions { ManyToMany = true }), Is.EquivalentTo(new[] { good, worse }));
        Assert.That(DeltaFilter(new[] { good, worse }, new DeltaFilterOptions { OneToOne = true }), Is.EqualTo(new[] { good }));
    }

    [Test]
    public void DeltaFilter_GlobalLis_DropsTranslocatedAlignment()
    {
        var a1 = new NucmerAlignment("r", "q", 3000, 3000, 1, 500, 1, 500, 0, 0, 0, Array.Empty<int>());
        var a2 = new NucmerAlignment("r", "q", 3000, 3000, 1001, 1500, 1001, 1500, 0, 0, 0, Array.Empty<int>());
        var a3 = new NucmerAlignment("r", "q", 3000, 3000, 2001, 2300, 1501, 1800, 0, 0, 0, Array.Empty<int>());
        var cross = new NucmerAlignment("r", "q", 3000, 3000, 1601, 1700, 2501, 2600, 0, 0, 0, Array.Empty<int>());
        var kept = DeltaFilter(new[] { a1, a2, a3, cross }, new DeltaFilterOptions { GlobalLis = true });
        Assert.That(kept, Does.Not.Contain(cross));
        Assert.That(kept, Is.EquivalentTo(new[] { a1, a2, a3 }));
    }

    [Test]
    public void DeltaFilter_Unique_DropsRepeatCoveredAlignments()
    {
        var a = new NucmerAlignment("r", "q1", 1000, 500, 1, 300, 1, 300, 0, 0, 0, Array.Empty<int>());
        var b = new NucmerAlignment("r", "q2", 1000, 500, 1, 300, 1, 300, 0, 0, 0, Array.Empty<int>()); // same reference span
        Assert.That(DeltaFilter(new[] { a, b }, new DeltaFilterOptions { MinUnique = 50 }), Is.Empty);
        Assert.That(DeltaFilter(new[] { a }, new DeltaFilterOptions { MinUnique = 50 }), Is.EqualTo(new[] { a }));
    }

    [Test]
    public void DeltaFilter_InvalidOptions_Throw()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => DeltaFilter([], new DeltaFilterOptions { MinIdentity = 101 }));
        Assert.Throws<ArgumentOutOfRangeException>(() => DeltaFilter([], new DeltaFilterOptions { MinLength = -1 }));
        Assert.Throws<ArgumentOutOfRangeException>(() => DeltaFilter([], new DeltaFilterOptions { MaxOverlap = 101 }));
        Assert.Throws<ArgumentNullException>(() => DeltaFilter(null!));
    }

    // ---------------------------------------------------------------------------------- QUAST wiring

    [Test]
    public void FindReferenceAlignments_DefaultExtendsWithRealIdentity_NoExtendKeeps100()
    {
        string r = Random(new Random(9), 1500);
        var chars = r.ToCharArray();
        for (int i = 25; i < chars.Length; i += 20)
            chars[i] = chars[i] == 'A' ? 'C' : 'A'; // 5 % substitutions: short anchors, real identity < 100
        string q = new(chars);

        var plain = FindReferenceAlignments(new[] { ("r", r) }, new[] { ("q", q) }, 30, 12, extend: false);
        var extended = FindReferenceAlignments(new[] { ("r", r) }, new[] { ("q", q) }, 30, 12, extend: true);
        var byDefault = FindReferenceAlignments(new[] { ("r", r) }, new[] { ("q", q) }, 30, 12);
        Assert.That(plain.All(a => a.Identity == 100.0));
        // A20-4: the default is QUAST's (nucmer WITH extension) = the explicit extend:true result.
        Assert.That(byDefault, Is.EqualTo(extended));
        Assert.That(extended, Is.Not.Empty);
        Assert.That(extended.All(a => a.Identity < 100.0 && a.Identity > 90.0), string.Join(";", extended.Select(a => a.Identity)));
    }

    [Test]
    public void AnalyzeAssemblyAgainstReference_Extend_MinIdentityRejectsLowIdentityBlocks()
    {
        string r = Random(new Random(10), 2000);
        var chars = r.ToCharArray();
        for (int i = 40; i < chars.Length - 12; i += 52)
            foreach (int off in new[] { 0, 4, 8 })
                chars[i + off] = chars[i + off] == 'G' ? 'T' : 'G'; // 3 substitutions per 52 bp: ~94 % identity, 40-bp anchors
        string q = new(chars);
        var refs = new[] { ("r", r) };
        var asm = new[] { ("c", q) };

        var strict = AnalyzeAssemblyAgainstReference(refs, asm, new QuastOptions { MinIdentity = 95 }, extend: true);
        var lenient = AnalyzeAssemblyAgainstReference(refs, asm, new QuastOptions { MinIdentity = 80 }, extend: true);
        Assert.That(strict.GenomeFraction, Is.LessThan(lenient.GenomeFraction));
        Assert.That(lenient.GenomeFraction, Is.GreaterThan(50));
        // A20-4: the default is QUAST's nucmer-with-extension, so --min-identity 95 is effective by default ...
        var def = AnalyzeAssemblyAgainstReference(refs, asm, new QuastOptions { MinIdentity = 95 });
        Assert.That(def.GenomeFraction, Is.EqualTo(strict.GenomeFraction));
        Assert.That(def.AlignedBlockLengths, Is.EqualTo(strict.AlignedBlockLengths));
        // ... while the explicit no-extension mode keeps identity-100 blocks that pass any MinIdentity.
        var noExt = AnalyzeAssemblyAgainstReference(refs, asm, new QuastOptions { MinIdentity = 95 }, extend: false);
        Assert.That(noExt.GenomeFraction, Is.GreaterThan(strict.GenomeFraction));
    }
}
