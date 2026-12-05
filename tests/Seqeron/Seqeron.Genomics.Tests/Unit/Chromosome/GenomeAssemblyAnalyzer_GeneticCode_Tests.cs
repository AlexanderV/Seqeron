using System.Reflection;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Chromosome;
using Seqeron.Genomics.Core;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-COMPLETE-001 (R2-WP5, A19-17): the genetic code of the protein-marker / spliced / profile-ORF searches.
/// Expected values: tools/review/oracles/B10/protein_gencode_oracle.py — Biopython 1.88 CodonTable ids 1, 2, 4, 11 (NCBI gc.prt),
/// real NCBI BLAST+ <c>tblastn -db_gencode N</c> (score, coordinates) and Biopython PairwiseAligner over the six-frame
/// translation of the table; planted genes (table codons forced: TGA = W in tables 2 and 4, ATA = M in table 2).
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_GeneticCode_Tests
{
    private static readonly BlastStatistics.Parameters P = BlastStatistics.GetBlosum62GappedParameters(11, 1);

    private static List<JsonElement> Load(string kind)
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith("protein_gencode_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var list = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            var e = JsonDocument.Parse(line).RootElement.Clone();
            if (e.GetProperty("kind").GetString() == kind) list.Add(e);
        }
        return list;
    }

    private static (string, string)[] Contigs(JsonElement c) =>
        c.GetProperty("contigs").EnumerateArray().Select(x => (x[0].GetString()!, x[1].GetString()!)).ToArray();

    private static int Raw(MarkerHit h) => (int)Math.Round((h.BitScore * Math.Log(2) + Math.Log(P.K)) / P.Lambda);

    [Test]
    public void FindProteinMarkerHits_BestHit_MatchesTblastnDbGencodeAndBiopython_PerTable()
    {
        var cases = Load("tblastn");
        Assert.That(cases, Has.Count.GreaterThanOrEqualTo(40));
        var perTable = new Dictionary<int, int>();
        int n = 0, standardLower = 0;
        foreach (var c in cases)
        {
            int table = c.GetProperty("table").GetInt32();
            perTable[table] = perTable.GetValueOrDefault(table) + 1;
            string marker = c.GetProperty("marker").GetString()!;
            var contigs = Contigs(c);
            var b = c.GetProperty("best");
            var hits = FindProteinMarkerHits(marker, contigs, maxEValue: 10, geneticCode: GeneticCode.GetByTableNumber(table), extension: ProteinExtension.Exhaustive);
            var top = hits.OrderByDescending(h => h.BitScore).First();
            string ctx = $"case {n} table {table}";
            Assert.That(Raw(top), Is.EqualTo(b.GetProperty("score").GetInt32()), ctx + " tblastn score");
            Assert.That(Raw(top), Is.EqualTo(c.GetProperty("bp_best").GetInt32()), ctx + " biopython score");
            Assert.That(top.SequenceId, Is.EqualTo(b.GetProperty("sseqid").GetString()), ctx + " contig");
            int ss = b.GetProperty("sstart").GetInt32(), se = b.GetProperty("send").GetInt32();
            Assert.That(top.Strand, Is.EqualTo(ss <= se ? '+' : '-'), ctx + " strand");
            Assert.That((top.Start + 1, top.End + 1), Is.EqualTo((Math.Min(ss, se), Math.Max(ss, se))), ctx + " span");
            Assert.That(top.Identity, Is.EqualTo(1.0), ctx + " planted copy is exact under its own code");

            // Standard code (explicit and default) reproduces tblastn -db_gencode 1.
            int stdBest = c.GetProperty("std_best").GetInt32();
            var stdHits = FindProteinMarkerHits(marker, contigs, maxEValue: 10, extension: ProteinExtension.Exhaustive);
            var stdExplicit = FindProteinMarkerHits(marker, contigs, maxEValue: 10, geneticCode: GeneticCode.Standard, extension: ProteinExtension.Exhaustive);
            Assert.That(stdExplicit.Count, Is.EqualTo(stdHits.Count), ctx);
            Assert.That(stdHits.Count == 0 ? 0 : stdHits.Max(Raw), Is.EqualTo(stdBest), ctx + " standard score");
            Assert.That(c.GetProperty("bp_std_best").GetInt32(), Is.EqualTo(stdBest), ctx + " biopython standard");
            if (table is 2 or 4 && stdBest < Raw(top))
            {
                standardLower++;
                Assert.That(stdHits.OrderByDescending(h => h.BitScore).First().Identity, Is.LessThan(1.0), ctx + " standard code misreads TGA");
            }
            n++;
        }
        Assert.That(perTable.Keys.OrderBy(k => k), Is.EqualTo(new[] { 1, 2, 4, 11 }));
        Assert.That(perTable.Values, Is.All.GreaterThanOrEqualTo(12));
        Assert.That(standardLower, Is.GreaterThanOrEqualTo(20), "planted genes the Standard code cannot read exactly");
    }

    [Test]
    public void AssessProteinCompleteness_PlantedGene_CompleteUnderItsTable()
    {
        foreach (var c in Load("tblastn").Where(c => c.GetProperty("table").GetInt32() is 2 or 4))
        {
            int table = c.GetProperty("table").GetInt32();
            var markers = new[] { ("g", c.GetProperty("marker").GetString()!) };
            var r = AssessProteinCompleteness(Contigs(c), markers, geneticCode: GeneticCode.GetByTableNumber(table), extension: ProteinExtension.Exhaustive);
            Assert.That((r.Complete, r.CompleteSingleCopy), Is.EqualTo((1, 1)), $"table {table}");
            // The local alignment bridges a Standard-code stop (TGA scores like any mismatch), so the class stays Complete,
            // but the exact copy is only exact under its own table (as with tblastn -db_gencode 1: lower score, identity < 1).
            var stdHits = FindProteinMarkerHits(c.GetProperty("marker").GetString()!, Contigs(c), maxEValue: 10, extension: ProteinExtension.Exhaustive);
            if (c.GetProperty("std_best").GetInt32() < c.GetProperty("best").GetProperty("score").GetInt32())
                Assert.That(stdHits.Max(h => h.Identity * h.Coverage), Is.LessThan(1.0), $"table {table}: Standard code does not read the exact gene");
        }
    }

    [Test]
    public void FindOrfSegments_MatchBiopythonCodonTable_PerTable()
    {
        var cases = Load("orf");
        Assert.That(cases, Has.Count.GreaterThanOrEqualTo(24));
        int n = 0;
        foreach (var c in cases)
        {
            int table = c.GetProperty("table").GetInt32();
            var got = FindOrfSegments(Contigs(c), 1, GeneticCode.GetByTableNumber(table))
                .Select(o => $"{o.ContigId}|{o.Start}|{o.End}|{o.Strand}|{o.Frame}|{o.Protein}").OrderBy(x => x, StringComparer.Ordinal).ToList();
            var want = c.GetProperty("orfs").EnumerateArray()
                .Select(o => $"{o[0].GetString()}|{o[1].GetInt32()}|{o[2].GetInt32()}|{o[3].GetString()}|{o[4].GetInt32()}|{o[5].GetString()}")
                .OrderBy(x => x, StringComparer.Ordinal).ToList();
            Assert.That(got, Is.EqualTo(want), $"case {n} table {table}");
            n++;
        }
    }

    [Test]
    public void FindSplicedProteinHits_PlantedTwoExonGene_FoundWithItsTable_ScoresLowerUnderStandard()
    {
        var cases = Load("spliced");
        Assert.That(cases, Has.Count.GreaterThanOrEqualTo(24));
        int n = 0;
        foreach (var c in cases)
        {
            int table = c.GetProperty("table").GetInt32();
            string prot = c.GetProperty("protein").GetString()!;
            var contigs = Contigs(c);
            var ex = c.GetProperty("exons_fwd").EnumerateArray().Select(e => (S: e[0].GetInt32() - 1, E: e[1].GetInt32() - 1)).ToList();
            var hit = FindSplicedProteinHits(prot, contigs, geneticCode: GeneticCode.GetByTableNumber(table)).OrderByDescending(h => h.Score).First();
            string ctx = $"case {n} table {table}";
            Assert.That(hit.Hit.Strand, Is.EqualTo(c.GetProperty("strand").GetString()![0]), ctx);
            Assert.That(hit.Exons, Has.Count.EqualTo(2), ctx + " exons " + string.Join(";", hit.Exons) + " planted " + string.Join(";", ex) + " score " + hit.Score + " id " + hit.Hit.Identity + " cov " + hit.Hit.Coverage + " fs " + hit.Frameshifts);
            Assert.That(hit.Hit.Coverage, Is.GreaterThanOrEqualTo(0.95), ctx);
            Assert.That(hit.Hit.Identity, Is.GreaterThanOrEqualTo(0.95), ctx);
            Assert.That(hit.Hit.Start, Is.InRange(ex[0].S - 6, ex[0].S + 6), ctx + " start");
            Assert.That(hit.Hit.End, Is.InRange(ex[1].E - 6, ex[1].E + 6), ctx + " end");
            var std = FindSplicedProteinHits(prot, contigs).Select(h => h.Score).DefaultIfEmpty(0).Max();
            Assert.That(std, Is.LessThanOrEqualTo(hit.Score), ctx + " standard score");
            if (table is 2 or 4) Assert.That(std, Is.LessThan(hit.Score), ctx + " Standard code reads TGA as stop");
            var asm = AssessSplicedProteinCompleteness(contigs, new[] { ("g", prot) }, geneticCode: GeneticCode.GetByTableNumber(table));
            Assert.That((asm.Complete, asm.CompleteSingleCopy), Is.EqualTo((1, 1)), ctx + " complete");
            n++;
        }
    }

    // ---- hand-derived NCBI table checks -------------------------------------------------------------------------

    private static (string, string)[] One(string s) => new[] { ("c", s) };

    [Test]
    public void Table4_TgaIsTryptophan_OrfNotSplit()
    {
        // ATG AAA TGA GCT GCT : table 4 reads M K W A A (no stop); Standard reads M K * A A.
        var t4 = FindOrfSegments(One("ATGAAATGAGCTGCT"), 1, GeneticCode.GetByTableNumber(4)).Where(o => o.Frame == 1).ToList();
        var t1 = FindOrfSegments(One("ATGAAATGAGCTGCT"), 1).Where(o => o.Frame == 1).Select(o => o.Protein).ToList();
        Assert.That(t4.Select(o => o.Protein), Is.EqualTo(new[] { "MKWAA" }));
        Assert.That(t1, Is.EqualTo(new[] { "MK", "AA" }));
    }

    [Test]
    public void Table2_AgaAggAreStops_AtaIsMethionine_TgaIsTryptophan()
    {
        // ATA AGA TGA AGG ATG : table 2 reads M * W * M; Standard reads I R * R M.
        var t2 = FindOrfSegments(One("ATAAGATGAAGGATG"), 1, GeneticCode.VertebrateMitochondrial).Where(o => o.Frame == 1).Select(o => o.Protein).ToList();
        var t1 = FindOrfSegments(One("ATAAGATGAAGGATG"), 1).Where(o => o.Frame == 1).Select(o => o.Protein).ToList();
        Assert.That(t2, Is.EqualTo(new[] { "M", "W", "M" }));
        Assert.That(t1, Is.EqualTo(new[] { "IR", "RM" }));
    }

    [Test]
    public void Table11_SameAminoAcidsAsStandard_SearchIdentical()
    {
        var rng = new Random(11);
        string dna = string.Concat(Enumerable.Range(0, 600).Select(_ => "ACGT"[rng.Next(4)]));
        Assert.That(FindOrfSegments(One(dna), 1, GeneticCode.GetByTableNumber(11)), Is.EqualTo(FindOrfSegments(One(dna), 1)));
    }

    [Test]
    public void AlignProteinToWindow_Table4_TgaCodonAlignsAsTryptophan_StopPenaltyOnlyUnderStandard()
    {
        const string protein = "MKWAGLRSTPQ";
        string dna = "ATGAAATGAGCTGGTCTGCGTTCTACTCCTCAG";   // ATG AAA TGA GCT GGT CTG CGT TCT ACT CCT CAG
        var t4 = AlignProteinToWindow(protein, dna, 30, GeneticCode.GetByTableNumber(4))!;
        var t1 = AlignProteinToWindow(protein, dna, 30)!;
        Assert.That(t4.Identities, Is.EqualTo(protein.Length));
        Assert.That(t1.Score, Is.LessThan(t4.Score));
        Assert.That(t4.Score, Is.EqualTo(AlignProteinToWindow(protein, dna, 30, GeneticCode.GetByTableNumber(4))!.Score));
    }

    [Test]
    public void DefaultGeneticCode_IsStandard_ForEverySearch()
    {
        string dna = "ATGAAATGAGCTGGTCTGCGTTCT";
        Assert.That(FindOrfSegments(One(dna), 1, null), Is.EqualTo(FindOrfSegments(One(dna), 1, GeneticCode.Standard)));
        Assert.That(AlignProteinToWindow("MKWAGLRS", dna, 30)!.Score, Is.EqualTo(AlignProteinToWindow("MKWAGLRS", dna, 30, GeneticCode.Standard)!.Score));
    }
}
