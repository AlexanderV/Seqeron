using System.Reflection;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Chromosome;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-COMPLETE-001 (A11-3b): spliced protein-to-genome alignment (miniprot model). Expected values come from
/// tools/review/oracles/B10/spliced_protein_oracle.py: an independent Python implementation of the miniprot DP recurrences
/// (nasw-sse.c: affine protein gaps, codon deletions, phase-0/1/2 introns with GT-AG / GC-AG / AT-AC donor/acceptor
/// penalties, frameshifts; Biopython BLOSUM62) on genes planted with introns of every phase on both strands.
/// See docs/Evidence/ASSEMBLY-COMPLETE-001-Evidence.md.
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_SplicedProtein_Tests
{
    private sealed record Case(
        int Index, string Marker, string Gene, string Contig, char Strand, string[] Signals,
        int Score, (int NucStart, int NucEnd, int ResStart, int ResEnd)[] Exons, string[] Introns, int Identities, int Frameshifts);

    private static IReadOnlyList<Case> Load()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith("spliced_protein_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var list = new List<Case>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            using var doc = JsonDocument.Parse(line);
            var r = doc.RootElement;
            var dp = r.GetProperty("dp");
            list.Add(new Case(
                list.Count, r.GetProperty("marker").GetString()!, r.GetProperty("gene").GetString()!, r.GetProperty("contig").GetString()!,
                r.GetProperty("strand").GetString()![0], r.GetProperty("signals").EnumerateArray().Select(x => x.GetString()!).ToArray(),
                dp.GetProperty("score").GetInt32(),
                dp.GetProperty("exons").EnumerateArray().Select(e => (e[0].GetInt32(), e[1].GetInt32(), e[2].GetInt32(), e[3].GetInt32())).ToArray(),
                dp.GetProperty("introns").EnumerateArray().Select(x => x.GetString()!).ToArray(),
                dp.GetProperty("identities").GetInt32(), dp.GetProperty("frameshifts").GetInt32()));
        }
        return list;
    }

    private static readonly IReadOnlyList<Case> Cases = Load();

    public static IEnumerable<int> CaseIndices() => Enumerable.Range(0, Cases.Count);

    [TestCaseSource(nameof(CaseIndices))]
    public void AlignProteinToWindow_EqualsPythonOracle(int index)
    {
        var c = Cases[index];
        var a = AlignProteinToWindow(c.Marker, c.Gene, DefaultSplicedMinIntron);
        Assert.That(a, Is.Not.Null);
        Assert.Multiple(() =>
        {
            Assert.That(a!.Score, Is.EqualTo(c.Score), "score");
            Assert.That(a.Exons, Is.EqualTo(c.Exons), "exons");
            Assert.That(a.Introns.Select(i => string.Concat(c.Gene.AsSpan(i.Start, 2), "-", c.Gene.AsSpan(i.End - 1, 2))), Is.EqualTo(c.Introns), "introns");
            Assert.That(a.Identities, Is.EqualTo(c.Identities), "identities");
            Assert.That(a.Frameshifts, Is.EqualTo(c.Frameshifts), "frameshifts");
        });
    }

    [TestCaseSource(nameof(CaseIndices))]
    public void FindSplicedProteinHits_RecoversPlantedGeneOnBothStrands(int index)
    {
        var c = Cases[index];
        var hits = FindSplicedProteinHits(c.Marker, [("ctg", c.Contig)]);
        Assert.That(hits, Has.Count.EqualTo(1));
        var h = hits[0];
        int len = c.Contig.Length;
        // oracle exons are in coding-strand (gene) coordinates; on the minus strand the contig is the reverse complement
        var expected = c.Exons.Select(e => c.Strand == '+'
            ? new SplicedExon(e.NucStart, e.NucEnd, e.ResStart, e.ResEnd)
            : new SplicedExon(len - 1 - e.NucEnd, len - 1 - e.NucStart, e.ResStart, e.ResEnd)).ToList();
        Assert.Multiple(() =>
        {
            Assert.That(h.Hit.Strand, Is.EqualTo(c.Strand));
            Assert.That(h.Exons, Is.EqualTo(expected));
            Assert.That(h.Introns, Is.EqualTo(c.Introns));
            Assert.That(h.Score, Is.EqualTo(c.Score));
            Assert.That(h.Hit.Coverage, Is.GreaterThan(0.95));
        });
    }

    [Test]
    public void AssessSplicedProteinCompleteness_ClassifiesSplicedGenesComplete_WhereTblastnStyleFragments()
    {
        int splicedComplete = 0, plainComplete = 0, withIntrons = 0;
        foreach (var c in Cases)
        {
            var asm = new[] { ("ctg", c.Contig) };
            var markers = new[] { ("g", c.Marker) };
            var spliced = AssessSplicedProteinCompleteness(asm, markers);
            var plain = AssessProteinCompleteness(asm, markers);
            splicedComplete += spliced.Complete;
            plainComplete += plain.Complete;
            if (c.Introns.Length > 0 && plain.Complete == 0)
                withIntrons++;
            Assert.That(spliced.Complete, Is.EqualTo(1), $"case {c.Index}");
        }
        Assert.That(splicedComplete, Is.EqualTo(Cases.Count));
        Assert.That(plainComplete, Is.LessThan(splicedComplete));
        Assert.That(withIntrons, Is.GreaterThan(0));
    }

    [Test]
    public void AssessSplicedProteinCompleteness_TwoGeneCopiesAreDuplicated_AndAbsentGeneIsMissing()
    {
        var c = Cases.First(x => x.Introns.Length >= 2);
        var spacer = new string('A', 200);
        var asm = new[] { ("c1", c.Contig), ("c2", spacer + c.Contig) };
        var dup = AssessSplicedProteinCompleteness(asm, [("g", c.Marker)]);
        Assert.That((dup.CompleteDuplicated, dup.Complete), Is.EqualTo((1, 1)));

        var other = Cases.First(x => x.Index != c.Index && x.Marker != c.Marker);
        var absent = AssessSplicedProteinCompleteness([("noise", new string('C', 3000))], [("g", other.Marker)]);
        Assert.That(absent.Missing, Is.EqualTo(1));
    }

    [Test]
    public void InvalidArguments_Throw()
    {
        var c = Cases[0];
        Assert.Throws<ArgumentNullException>(() => FindSplicedProteinHits(null!, [("a", "ACGT")]));
        Assert.Throws<ArgumentNullException>(() => FindSplicedProteinHits("MK", null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindSplicedProteinHits(c.Marker, [("a", c.Contig)], minIntron: 3));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindSplicedProteinHits(c.Marker, [("a", c.Contig)], minIntron: 30, maxIntron: 10));
        Assert.Throws<ArgumentException>(() => FindSplicedProteinHits("", [("a", "ACGT")]));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssessSplicedProteinCompleteness([("a", "ACGT")], [("g", c.Marker)], identityThreshold: 2));
    }
}
