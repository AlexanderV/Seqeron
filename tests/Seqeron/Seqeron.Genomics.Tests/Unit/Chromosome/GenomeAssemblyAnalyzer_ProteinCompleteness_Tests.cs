using System.Reflection;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Chromosome;
using Seqeron.Genomics.Core;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-COMPLETE-001 (A11-2): translated protein marker search. Expected values come from
/// tools/review/oracles/B10/tblastn_protein_oracle.py: real NCBI BLAST+ 2.12.0 <c>tblastn -comp_based_stats 0 -seg no</c>
/// (raw score, 1-based coordinates, E-value) and Biopython 1.88 <c>PairwiseAligner</c> (BLOSUM62, gap 11 + k) over the six
/// frames; see docs/Evidence/ASSEMBLY-COMPLETE-001-Evidence.md.
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_ProteinCompleteness_Tests
{
    private static readonly BlastStatistics.Parameters P = BlastStatistics.GetBlosum62GappedParameters(11, 1);

    private sealed record Case(string Marker, (string Id, string Seq)[] Contigs, JsonElement Best, int BiopythonBest);

    private static IEnumerable<Case> Cases()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith("tblastn_protein_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            using var doc = JsonDocument.Parse(line);
            var r = doc.RootElement;
            yield return new Case(
                r.GetProperty("marker").GetString()!,
                r.GetProperty("contigs").EnumerateArray().Select(c => (c[0].GetString()!, c[1].GetString()!)).ToArray(),
                r.GetProperty("best").Clone(),
                r.GetProperty("biopython_best_score").GetInt32());
        }
    }

    private static int RawScore(MarkerHit h) => (int)Math.Round((h.BitScore * Math.Log(2) + Math.Log(P.K)) / P.Lambda);

    [Test]
    public void ProteinAligner_SixFrameBestScore_MatchesBiopythonAndTblastn_OnAllOracleCases()
    {
        int n = 0;
        foreach (var c in Cases())
        {
            int best = 0;
            foreach (var (_, seq) in c.Contigs)
                foreach (var protein in Translator.TranslateSixFrames(seq).Values)
                    best = Math.Max(best, ProteinAligner.LocalAlignAffine(c.Marker, protein.Sequence).Score);
            Assert.That(best, Is.EqualTo(c.BiopythonBest), $"case {n} biopython");
            Assert.That(best, Is.EqualTo(c.Best.GetProperty("score").GetInt32()), $"case {n} tblastn");
            n++;
        }
        Assert.That(n, Is.GreaterThanOrEqualTo(100));
    }

    [Test]
    public void FindProteinMarkerHits_BestHit_MatchesTblastnScoreCoordinatesAndEValue()
    {
        int n = 0;
        foreach (var c in Cases())
        {
            var hits = FindProteinMarkerHits(c.Marker, c.Contigs, maxEValue: 10, sumStatistics: false, extension: ProteinExtension.Exhaustive);
            Assert.That(hits, Is.Not.Empty, $"case {n}");
            var top = hits.OrderByDescending(h => h.BitScore).First();
            var b = c.Best;
            Assert.That(RawScore(top), Is.EqualTo(b.GetProperty("score").GetInt32()), $"case {n} score");
            Assert.That(top.SequenceId, Is.EqualTo(b.GetProperty("sseqid").GetString()), $"case {n} contig");
            int sstart = b.GetProperty("sstart").GetInt32(), send = b.GetProperty("send").GetInt32();
            Assert.That(top.Strand, Is.EqualTo(sstart <= send ? '+' : '-'), $"case {n} strand");
            Assert.That(top.Start + 1, Is.EqualTo(Math.Min(sstart, send)), $"case {n} start");
            Assert.That(top.End + 1, Is.EqualTo(Math.Max(sstart, send)), $"case {n} end");
            Assert.That(top.MarkerStart + 1, Is.EqualTo(b.GetProperty("qstart").GetInt32()), $"case {n} qstart");
            Assert.That(top.MarkerEnd + 1, Is.EqualTo(b.GetProperty("qend").GetInt32()), $"case {n} qend");
            double expectedE = b.GetProperty("evalue").GetDouble();
            if (expectedE == 0) // tblastn prints 0.0 below ~1e-180
                Assert.That(top.EValue, Is.LessThan(1e-150), $"case {n} evalue");
            else
                Assert.That(top.EValue, Is.EqualTo(expectedE).Within(5).Percent, $"case {n} evalue");
            Assert.That(top.BitScore, Is.EqualTo(b.GetProperty("bitscore").GetDouble()).Within(1.0), $"case {n} bits"); // tblastn prints bit scores >= 100 truncated to integers
            double identity = b.GetProperty("nident").GetInt32() / (double)b.GetProperty("length").GetInt32();
            Assert.That(top.Identity, Is.EqualTo(identity).Within(1e-12), $"case {n} identity");
            n++;
        }
        Assert.That(n, Is.GreaterThanOrEqualTo(100));
    }

    private static string BackTranslate(string protein)
    {
        var codon = new Dictionary<char, string>
        {
            ['A'] = "GCT", ['C'] = "TGT", ['D'] = "GAT", ['E'] = "GAA", ['F'] = "TTT", ['G'] = "GGT", ['H'] = "CAT",
            ['I'] = "ATT", ['K'] = "AAA", ['L'] = "CTG", ['M'] = "ATG", ['N'] = "AAT", ['P'] = "CCT", ['Q'] = "CAG",
            ['R'] = "CGT", ['S'] = "TCT", ['T'] = "ACT", ['V'] = "GTT", ['W'] = "TGG", ['Y'] = "TAT",
        };
        return string.Concat(protein.Select(a => codon[a]));
    }

    private const string Protein = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWERVMGDGERQFSTLKSTVEAIWAGIKATEAAVSEEFGLAPFLPDQIHFVHSQELLSRYPDLDAKGRERAIAKDLGAVFLVGIGGKLSDGHRHDVRAPDYDDWSTPSELGHAGLNGDILVWNPVLEDAFELSSMGIRVDADTLKHQLALTGDEDRLELEWHQALLRGEMPQTIGGGIGQSRLTMLLLQLPHIGQVQAGVWPAAVRESVAGLL";

    [Test]
    public void FindProteinMarkerHits_PlantedForwardCopy_IsExactAndFullLength()
    {
        string dna = "ACGTTGCA" + BackTranslate(Protein) + "TTGACCAG";
        var hits = FindProteinMarkerHits(Protein, [("c1", dna)], extension: ProteinExtension.Exhaustive);
        Assert.That(hits, Has.Count.EqualTo(1));
        var h = hits[0];
        Assert.That(h.Strand, Is.EqualTo('+'));
        Assert.That((h.Start, h.End), Is.EqualTo((8, 8 + 3 * Protein.Length - 1)));
        Assert.That((h.MarkerStart, h.MarkerEnd), Is.EqualTo((0, Protein.Length - 1)));
        Assert.That(h.Identity, Is.EqualTo(1.0));
        Assert.That(h.Coverage, Is.EqualTo(1.0));
    }

    [Test]
    public void FindProteinMarkerHits_PlantedReverseCopy_ReportsMinusStrandForwardCoordinates()
    {
        string dna = "ACGTTGCA" + DnaSequence.GetReverseComplementString(BackTranslate(Protein)) + "TTGACCAG";
        var h = FindProteinMarkerHits(Protein, [("c1", dna)], extension: ProteinExtension.Exhaustive).Single();
        Assert.That(h.Strand, Is.EqualTo('-'));
        Assert.That((h.Start, h.End), Is.EqualTo((8, 8 + 3 * Protein.Length - 1)));
        Assert.That(h.Identity, Is.EqualTo(1.0));
    }

    [Test]
    public void FindProteinMarkerHits_NoSimilarity_GivesNoHit()
    {
        Assert.That(FindProteinMarkerHits(Protein, [("c1", new string('A', 600))], extension: ProteinExtension.Exhaustive), Is.Empty);
    }

    [Test]
    public void FindProteinMarkerHits_MaxEValue_DiscardsWeakHits()
    {
        string dna = BackTranslate(Protein[..40]);
        Assert.That(FindProteinMarkerHits(Protein[..40], [("c1", dna)], maxEValue: 1e-3, extension: ProteinExtension.Exhaustive), Has.Count.EqualTo(1));
        Assert.That(FindProteinMarkerHits(Protein[..40], [("c1", dna)], maxEValue: 1e-300, extension: ProteinExtension.Exhaustive), Is.Empty);
    }

    [Test]
    public void FindProteinMarkerHits_OneHitSeeding_FindsAtLeastTheTwoHitResult()
    {
        string dna = BackTranslate(Protein);
        var two = FindProteinMarkerHits(Protein, [("c1", dna)], extension: ProteinExtension.Exhaustive);
        var one = FindProteinMarkerHits(Protein, [("c1", dna)], twoHitWindow: 0, extension: ProteinExtension.Exhaustive);
        Assert.That(one.Select(h => h.BitScore), Is.SupersetOf(two.Select(h => h.BitScore)));
    }

    [Test]
    public void AssessProteinCompleteness_ClassifiesSingleDuplicatedFragmentedMissing()
    {
        var rng = new Random(77);
        string Rand(int n) => new string(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string protA = Protein[..120], protB = Protein[120..240], protC = Protein[240..], protD = "WWCCHHMMWWCCHHMMWWCCHHMMWWCCHH";
        string fragC = protC[..(protC.Length / 2)];
        var assembly = new List<(string, string)>
        {
            ("c1", Rand(50) + BackTranslate(protA) + Rand(50) + BackTranslate(protB) + Rand(50)),
            ("c2", Rand(50) + BackTranslate(protB) + Rand(50) + BackTranslate(fragC) + Rand(50)),
        };
        var r = AssessProteinCompleteness(assembly, [("A", protA), ("B", protB), ("C", protC), ("D", protD)], extension: ProteinExtension.Exhaustive);
        Assert.That((r.TotalGenes, r.CompleteSingleCopy, r.CompleteDuplicated, r.Fragmented, r.Missing), Is.EqualTo((4, 1, 1, 1, 1)));
        Assert.That(r.BuscoNotation, Is.EqualTo("C:50.0%[S:25.0%,D:25.0%],F:25.0%,M:25.0%,n:4"));
    }

    [Test]
    public void AssessProteinCompleteness_NoMarkers_IsAllZero()
        => Assert.That(AssessProteinCompleteness([("c", "ACGT")], [], extension: ProteinExtension.Exhaustive).TotalGenes, Is.EqualTo(0));

    [Test]
    public void ProteinSearch_InvalidInputs_Throw()
    {
        var asm = new[] { ("c", "ACGTACGTACGT") };
        Assert.Throws<ArgumentNullException>(() => FindProteinMarkerHits(null!, asm, extension: ProteinExtension.Exhaustive));
        Assert.Throws<ArgumentException>(() => FindProteinMarkerHits("", asm, extension: ProteinExtension.Exhaustive));
        Assert.Throws<ArgumentException>(() => FindProteinMarkerHits("MK1", asm, extension: ProteinExtension.Exhaustive));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindProteinMarkerHits("MKT", asm, neighborhoodThreshold: 0, extension: ProteinExtension.Exhaustive));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindProteinMarkerHits("MKT", asm, twoHitWindow: -1, extension: ProteinExtension.Exhaustive));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindProteinMarkerHits("MKT", asm, maxEValue: 0, extension: ProteinExtension.Exhaustive));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssessProteinCompleteness(asm, [("m", "MKT")], identityThreshold: 1.5, extension: ProteinExtension.Exhaustive));
    }

    [Test]
    public void ProteinAligner_KnownValues()
    {
        // BLOSUM62 diagonal W-W 11, C-C 9; one gap residue costs 11 + 1 = 12.
        Assert.That(ProteinAligner.Score('W', 'W'), Is.EqualTo(11));
        Assert.That(ProteinAligner.Score('C', 'C'), Is.EqualTo(9));
        Assert.That(ProteinAligner.Score('A', 'R'), Is.EqualTo(-1));
        Assert.That(ProteinAligner.LocalAlignAffine("WWWW", "WWWW").Score, Is.EqualTo(44));
        var gapped = ProteinAligner.LocalAlignAffine("WWWWWACWWWWW", "WWWWWCWWWWW");
        Assert.That(gapped.Score, Is.EqualTo(107)); // Biopython PairwiseAligner BLOSUM62, open -12, extend -1: 10·11 + 9 − 12
        Assert.That(ProteinAligner.LocalAlignAffine("", "AAA").Score, Is.EqualTo(0));
        Assert.That(ProteinAligner.LocalAlignAffine("WWW", "GGG").Score, Is.EqualTo(0));
    }

    [Test]
    public void BlastStatistics_Blosum62_GapElevenOne_IsNcbiRow()
    {
        Assert.That((P.Lambda, P.K, P.H, P.Alpha, P.Beta), Is.EqualTo((0.267, 0.041, 0.14, 1.9, -30.0)));
        var ungapped = BlastStatistics.Blosum62Ungapped;
        Assert.That((ungapped.Lambda, ungapped.K, ungapped.H, ungapped.Alpha, ungapped.Beta), Is.EqualTo((0.3176, 0.134, 0.4012, 0.7916, -3.2)));
        var ten2 = BlastStatistics.GetBlosum62GappedParameters(10, 2);
        Assert.That((ten2.Lambda, ten2.K), Is.EqualTo((0.291, 0.075)));
        Assert.Throws<ArgumentException>(() => BlastStatistics.GetBlosum62GappedParameters(5, 5));
    }
}
