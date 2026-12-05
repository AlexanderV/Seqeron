using System.Reflection;
using System.Text.Json;
using NUnit.Framework;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-COMPARE-001 R4-WP11a (A21-39, promer stage 1): <c>FormatPromerPrepro</c> = mummer4 <c>prepro</c> (six-frame translation of
/// translate.cc / translate.hh, bookend masking and output layout of prepro.cc). Oracle tools/review/oracles/B10/promer_prepro_oracle.py
/// (130 documents; its frame translation equals Biopython on 200 random sequences, the 64 unambiguous codons of <c>universal[]</c> equal
/// Biopython's standard table).
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_PromerPrepro_Tests
{
    private static List<JsonElement> Rows()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith("promer_prepro_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0) rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    [Test]
    public void FormatPromerPrepro_MatchesOracle_130Documents()
    {
        var rows = Rows();
        Assert.That(rows, Has.Count.EqualTo(130));
        int refs = 0, queries = 0;
        foreach (var (c, i) in rows.Select((c, i) => (c, i)))
        {
            var recs = c.GetProperty("records").EnumerateArray().Select(r => (r[0].GetString()!, r[1].GetString()!)).ToList();
            bool isRef = c.GetProperty("reference").GetBoolean();
            string text = FormatPromerPrepro(recs, isRef, c.GetProperty("maskLength").GetInt32(), c.GetProperty("fileName").GetString()!);
            Assert.That(text, Is.EqualTo(c.GetProperty("text").GetString()), $"document {i}");
            if (isRef) refs++; else queries++;
        }

        Assert.That(refs, Is.GreaterThan(40));
        Assert.That(queries, Is.GreaterThan(40));
    }

    [Test]
    public void PromerTranslate_HandWorked_AllSixFrames()
    {
        // ATGGCC: frame 1 ATG GCC = MA; frame 2 TGG = W; frame 3 GGC = G; reverse complement GGCCAT: frame 4 GGC CAT = GH, frame 5 GCC = A, frame 6 CCA = P
        Assert.That(Enumerable.Range(1, 6).Select(f => PromerTranslate("atggcc", f)), Is.EqualTo(new[] { "MA", "W", "G", "GH", "A", "P" }));
        // stop codons, ambiguity (N inside a four-fold degenerate codon keeps the amino acid), unrecognised letters become N
        Assert.That(PromerTranslate("taatgagga", 1), Is.EqualTo("**G"));
        Assert.That(PromerTranslate("ggn", 1), Is.EqualTo("G"));
        Assert.That(PromerTranslate("atn", 1), Is.EqualTo("X"));
        Assert.That(PromerTranslate("ate", 1), Is.EqualTo("X"), "an unrecognised letter is forced to N");
        Assert.That(PromerTranslate("gge", 1), Is.EqualTo("G"));
        Assert.That(PromerTranslate("atg", 4), Is.EqualTo("H"));
        Assert.That(PromerTranslate("at", 1), Is.Empty);
    }

    [Test]
    public void PromerMaskFrame_FollowsPreproMasking()
    {
        // "A*AAAAA*A", -m 5: the stop becomes J; the stretches between stops (start and terminator count as stops) of <= 5 residues are masked
        Assert.That(PromerMaskFrame("A*AAAAA*A", true, 5), Is.EqualTo("XJXXXXXJXX"));
        Assert.That(PromerMaskFrame("A*AAAAA*A", true, 4), Is.EqualTo("XJAAAAAJXX"));
        Assert.That(PromerMaskFrame("A*AAAAA*A", false, 4), Is.EqualTo("OJAAAAAJOO"));
        // a query turns translated X into O
        Assert.That(PromerMaskFrame("AXAAAAAAAAAAAA", false, 0), Is.EqualTo("AOAAAAAAAAAAAAO"));
        Assert.That(PromerMaskFrame("AXAAAAAAAAAAAA", true, 0), Is.EqualTo("AXAAAAAAAAAAAAX"));
    }

    [Test]
    public void FormatPromerPrepro_Layout_AndValidation()
    {
        string dna = new string('a', 300);
        string q = FormatPromerPrepro([("s", dna)], false, 0);
        Assert.That(q, Does.StartWith(">s.1\nKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKKK\n"));
        Assert.That(q.Split('\n').Count(l => l.StartsWith(">s.", StringComparison.Ordinal)), Is.EqualTo(6));
        string r = FormatPromerPrepro([("s", dna)], true, 0, "ref.fa");
        Assert.That(r, Does.StartWith(">allcontigs ref.fa\n"));
        Assert.That(r.Split('\n').Count(l => l.StartsWith('>')), Is.EqualTo(1), "a reference keeps only the first header");
        Assert.That(r.Split('\n').Where(l => !l.StartsWith('>') && l.Length > 0).All(l => l.Length <= 60), Is.True);
        Assert.Throws<ArgumentOutOfRangeException>(() => PromerTranslate("acg", 7));
        Assert.Throws<ArgumentOutOfRangeException>(() => PromerMaskFrame("A", true, -1));
        Assert.Throws<ArgumentNullException>(() => FormatPromerPrepro(null!, true));
    }
}
