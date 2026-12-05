using System.Reflection;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Chromosome;
using Seqeron.Genomics.Core;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-COMPLETE-001 (R3-WP6b, F231 / F383(b) follow-up): miniprot stop accounting of the spliced protein alignment.
/// miniprot <c>align.c</c> <c>mp_extra_cal</c> counts in-frame stop codons (<c>n_stop</c>) in match columns, deleted codons and
/// the joined codon of a residue split by a phase-1/2 intron; <c>mp_extra_stop</c> gives <c>dist_stop</c> (distance to the closest
/// in-frame stop downstream of the alignment); <c>mp_write_gff</c> emits a <c>stop_codon</c> feature when
/// <c>qe == qlen &amp;&amp; dist_stop == 0</c>. Expected values come from the independent oracle
/// tools/review/oracles/B10/spliced_protein_oracle.py (<c>--stops</c>: 48 genes with 0-2 planted internal stops, terminal stop
/// present / absent, a marker with a C-terminal tail the gene lacks, 0-3 introns, both strands). compleasm ignores stops
/// (<c>compleasm.py</c> parses Identity / Positive / frameshifts only), so the classification is unchanged.
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_SplicedProtein_Stop_Tests
{
    private sealed record Case(
        int Seed, char Strand, string Marker, string Gene, string Contig, int Score, int NStop, int[] ExonStops, int DistStop,
        bool HasTerminalStop, int NtEnd, int ResEnd, int ExonCount, int PlantedInternal, bool TerminalPlanted);

    private static IReadOnlyList<Case> Load()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith("spliced_protein_stops_oracle.jsonl", StringComparison.Ordinal)))!;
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
                r.GetProperty("seed").GetInt32(), r.GetProperty("strand").GetString()![0], r.GetProperty("marker").GetString()!,
                r.GetProperty("gene").GetString()!, r.GetProperty("contig").GetString()!,
                dp.GetProperty("score").GetInt32(), dp.GetProperty("n_stop").GetInt32(),
                dp.GetProperty("exon_stops").EnumerateArray().Select(x => x.GetInt32()).ToArray(),
                dp.GetProperty("dist_stop").GetInt32(), dp.GetProperty("has_terminal_stop").GetBoolean(),
                dp.GetProperty("nt_end").GetInt32(), dp.GetProperty("res_end").GetInt32(), dp.GetProperty("exons").GetArrayLength(),
                r.GetProperty("planted_internal").GetArrayLength(), r.GetProperty("terminal_planted").GetBoolean()));
        }
        return list;
    }

    private static readonly IReadOnlyList<Case> Cases = Load();

    public static IEnumerable<int> CaseIndices() => Enumerable.Range(0, Cases.Count);

    [Test]
    public void OracleCorpus_CoversInternalStops_TerminalPresentAndAbsent_BothStrands()
    {
        Assert.That(Cases, Has.Count.GreaterThanOrEqualTo(40));
        Assert.That(Cases.Count(c => c.PlantedInternal > 0), Is.GreaterThanOrEqualTo(10));
        Assert.That(Cases.Count(c => c.HasTerminalStop), Is.GreaterThanOrEqualTo(10));
        Assert.That(Cases.Count(c => !c.HasTerminalStop), Is.GreaterThanOrEqualTo(10));
        Assert.That(Cases.Count(c => c.Strand == '+'), Is.GreaterThanOrEqualTo(10));
        Assert.That(Cases.Count(c => c.Strand == '-'), Is.GreaterThanOrEqualTo(10));
        Assert.That(Cases.Select(c => c.ExonCount).Distinct().Count(), Is.GreaterThanOrEqualTo(3));
    }

    [TestCaseSource(nameof(CaseIndices))]
    public void AlignProteinToWindow_StopAccounting_EqualsPythonOracle(int index)
    {
        var c = Cases[index];
        var a = AlignProteinToWindow(c.Marker, c.Gene, DefaultSplicedMinIntron);
        Assert.That(a, Is.Not.Null);
        Assert.Multiple(() =>
        {
            Assert.That(a!.Score, Is.EqualTo(c.Score), "score");
            Assert.That(a.StopCodons, Is.EqualTo(c.NStop), "n_stop");
            Assert.That(a.ExonStopCodons, Is.EqualTo(c.ExonStops), "per-exon n_stop");
            Assert.That(a.DistStop, Is.EqualTo(c.DistStop), "dist_stop");
            Assert.That(a.HasTerminalStop, Is.EqualTo(c.HasTerminalStop), "has_stop");
            Assert.That(a.NucEnd, Is.EqualTo(c.NtEnd), "alignment end");
            Assert.That(a.ResidueEnd, Is.EqualTo(c.ResEnd), "residue end");
            Assert.That(a.StopCodons, Is.EqualTo(a.ExonStopCodons!.Sum()), "total = sum of exons");
            Assert.That(a.ExonStopCodons, Has.Count.EqualTo(a.Exons.Count));
            Assert.That(a.StopCodons, Is.GreaterThanOrEqualTo(c.PlantedInternal), "planted internal stops inside the alignment are all counted");
        });
    }

    [TestCaseSource(nameof(CaseIndices))]
    public void FindSplicedProteinHits_StopAccounting_BothStrands(int index)
    {
        var c = Cases[index];
        var hits = FindSplicedProteinHits(c.Marker, [("ctg", c.Contig)]);
        var h = hits.OrderByDescending(x => x.Score).First();
        int len = c.Contig.Length;
        // the oracle works in coding-strand (gene) coordinates; on the minus strand the contig is the reverse complement
        var expectedStop = !c.HasTerminalStop ? (SplicedExon?)null : c.Strand == '+'
            ? new SplicedExon(c.NtEnd + 1, c.NtEnd + 3, c.ResEnd + 1, c.ResEnd + 1)
            : new SplicedExon(len - 1 - (c.NtEnd + 3), len - 1 - (c.NtEnd + 1), c.ResEnd + 1, c.ResEnd + 1);
        Assert.Multiple(() =>
        {
            Assert.That(h.Hit.Strand, Is.EqualTo(c.Strand));
            Assert.That(h.Score, Is.EqualTo(c.Score));
            Assert.That(h.StopCodons, Is.EqualTo(c.NStop), "n_stop");
            Assert.That(h.ExonStopCodons, Is.EqualTo(c.ExonStops), "per-exon n_stop");
            Assert.That(h.TerminalStop, Is.EqualTo(expectedStop), "terminal stop_codon feature");
            if (c.HasTerminalStop)
                Assert.That(h.DistStop, Is.EqualTo(0));
            else
                Assert.That(h.DistStop == 0 && h.Hit.MarkerEnd + 1 == c.Marker.Length, Is.False, "no stop_codon feature unless qe == qlen and dist_stop == 0");
            if (h.TerminalStop is { } stop)
            {
                // the stop codon directly follows the last CDS exon on the coding strand and is not part of the hit span
                if (c.Strand == '+')
                    Assert.That(stop.Start, Is.EqualTo(h.Exons[^1].End + 1));
                else
                    Assert.That(stop.End, Is.EqualTo(h.Exons[^1].Start - 1)); // marker-order last exon is the lowest on the minus strand
                Assert.That(stop.End - stop.Start, Is.EqualTo(2));
                string codon = c.Strand == '+'
                    ? c.Contig.Substring(stop.Start, 3)
                    : DnaSequence.GetReverseComplementString(c.Contig.Substring(stop.Start, 3));
                Assert.That(codon, Is.AnyOf("TAA", "TAG", "TGA"));
            }
        });
    }

    [Test]
    public void StopAccounting_DoesNotChangeClassification_CompleasmIgnoresStops()
    {
        // a gene copy with a planted internal stop still classifies Complete: compleasm parses Identity / Positive / frameshifts only
        var c = Cases.First(x => x.PlantedInternal > 0 && x.ExonCount == 1);
        var result = AssessSplicedProteinCompleteness([("ctg", c.Contig)], [("g", c.Marker)]);
        Assert.That(result.Complete, Is.EqualTo(1));
    }

    private const string Protein = "MKVLAGRTEDNPQHWYSFICMKVLAGRTEDNPQHWYS";

    private static string BackTranslate(string protein)
    {
        var code = GeneticCode.Standard;
        var map = new Dictionary<char, string>();
        foreach (char b1 in "ACGT") foreach (char b2 in "ACGT") foreach (char b3 in "ACGT")
        {
            string codon = $"{b1}{b2}{b3}";
            char aa = code.Translate(codon);
            map.TryAdd(aa, codon);
        }
        return string.Concat(protein.Select(a => map[a]));
    }

    [Test]
    public void Window_TerminalStopPresent_IsReported()
    {
        string cds = BackTranslate(Protein);
        var a = AlignProteinToWindow(Protein, "GGCC" + cds + "TAAGGCC", DefaultSplicedMinIntron)!;
        Assert.Multiple(() =>
        {
            Assert.That(a.StopCodons, Is.EqualTo(0));
            Assert.That(a.DistStop, Is.EqualTo(0));
            Assert.That(a.HasTerminalStop, Is.True);
            Assert.That(a.NucEnd, Is.EqualTo(4 + cds.Length - 1));
        });
    }

    [Test]
    public void Window_NoStopAfterCds_NoTerminalStop()
    {
        string cds = BackTranslate(Protein);
        var a = AlignProteinToWindow(Protein, "GGCC" + cds + "GCCGCC", DefaultSplicedMinIntron)!;
        Assert.Multiple(() =>
        {
            Assert.That(a.DistStop, Is.EqualTo(-1));
            Assert.That(a.HasTerminalStop, Is.False);
        });
    }

    [Test]
    public void Window_DistStop_IsNucleotidesToNextInFrameStop()
    {
        string cds = BackTranslate(Protein);
        var a = AlignProteinToWindow(Protein, "GGCC" + cds + "GCCGCCGCCTGAGGC", DefaultSplicedMinIntron)!;
        Assert.That(a.DistStop, Is.EqualTo(9));
        Assert.That(a.HasTerminalStop, Is.False);
        // an out-of-frame TGA is not seen
        var b = AlignProteinToWindow(Protein, "GGCC" + cds + "GCTGAGCCGCC", DefaultSplicedMinIntron)!;
        Assert.That(b.DistStop, Is.EqualTo(-1));
    }

    [Test]
    public void Window_StopAfterUnalignedTail_IsNotATerminalStop()
    {
        // the marker has residues beyond the gene: qe != qlen, so miniprot emits no stop_codon (dist_stop is still 0)
        string cds = BackTranslate(Protein);
        var a = AlignProteinToWindow(Protein + "WWWWWW", "GGCC" + cds + "TAAGGCC", DefaultSplicedMinIntron)!;
        Assert.That(a.DistStop, Is.EqualTo(0));
        Assert.That(a.HasTerminalStop, Is.False);
    }

    [Test]
    public void Window_InternalInFrameStop_IsCountedInMatchColumn()
    {
        string cds = BackTranslate(Protein);
        string withStop = cds[..(3 * 10)] + "TAG" + cds[(3 * 11)..];
        var a = AlignProteinToWindow(Protein, "GGCC" + withStop + "TAAGGCC", DefaultSplicedMinIntron)!;
        Assert.That(a.StopCodons, Is.EqualTo(1));
        Assert.That(a.ExonStopCodons, Is.EqualTo(new[] { 1 }));
        Assert.That(a.HasTerminalStop, Is.True);
    }

    [Test]
    public void Window_InsertedStopCodon_IsCountedAsDeletedCodon()
    {
        // an extra in-frame stop codon between two codons is a D column; mp_extra_cal counts it
        string cds = BackTranslate(Protein);
        string withStop = cds[..(3 * 12)] + "TGA" + cds[(3 * 12)..];
        var a = AlignProteinToWindow(Protein, "GGCC" + withStop + "TAAGGCC", DefaultSplicedMinIntron)!;
        Assert.That(a.StopCodons, Is.EqualTo(1));
        Assert.That(a.Frameshifts, Is.EqualTo(0));
    }

    [Test]
    public void Window_AmbiguousCodon_IsNotAStop()
    {
        string cds = BackTranslate(Protein);
        var a = AlignProteinToWindow(Protein, "GGCC" + cds + "TNAGGCC", DefaultSplicedMinIntron)!;
        Assert.That(a.DistStop, Is.EqualTo(-1));
        Assert.That(a.HasTerminalStop, Is.False);
    }

    [Test]
    public void Window_GeneticCode4_TgaIsTryptophan_NotAStop()
    {
        string cds = BackTranslate(Protein);
        string window = "GGCC" + cds + "TGAGGCC";
        var standard = AlignProteinToWindow(Protein, window, DefaultSplicedMinIntron)!;
        var mycoplasma = AlignProteinToWindow(Protein, window, DefaultSplicedMinIntron, GeneticCode.GetByTableNumber(4))!;
        Assert.That(standard.HasTerminalStop, Is.True);
        Assert.That(mycoplasma.HasTerminalStop, Is.False);
        Assert.That(mycoplasma.DistStop, Is.EqualTo(-1));
    }

    [Test]
    public void Window_NoAlignment_HasNoStopFields()
    {
        Assert.That(AlignProteinToWindow("", "ACGTACGT", DefaultSplicedMinIntron), Is.Null);
    }
}
