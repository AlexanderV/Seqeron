using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>R10 (F816-F818): MCP surface of the removed-walk output of SGSmoothingVisitor (<c>variantsFasta</c> of process_sga_string_graph / process_sga_asqg) and of <c>sga_filter_reads</c>.
/// The graph is one of the 140 oracle graphs of <c>sga_variants_oracle.py</c> (21 reads, one SNP bubble removed in round 1).</summary>
[TestFixture]
public class SgaVariantsAndFilterToolsTests
{
    private const string Case = """
{"vertices":[["r00","TCGCCGCTCATTTGTGTCGCAACGAAAAAG",false],["r01","GGCCTTCGCGCCAGTACCTTCCCCCCCTGC",false],["r02","GGGGGGGAAGGTACTGGCGCGAAGGCCGAT",false],["r03","GAATTATGGTCAATCGGCCTTCGCGCCAGT",false],["r04","TGCGACACAAATGAGCGGCAAAGGCTGACC",false],["r05","AGGAGGGTGATAGAAGTAGCGACGAAAGGT",false],["r06","GGTACTGGCGCGAAGGCCGATTGACCATAA",false],["r07","GACACAAATGAGCGGCGAAGGCTGACCTTT",false],["r08","TGTGTCGCAACGAAAAAGGGCTACGCAGGG",false],["r09","GCCCTTTTTCGTTGCGACACAAATGAGCGG",false],["r10","AGGGTGATAGAAGTAGCGACGAAAGGTCAG",false],["r11","CACTGGACCTTTCGGCGTGTCTTGAGGAGG",false],["r12","GTCGCAACGAAAAAGGGCTACGCAGGGGGG",false],["r13","TGGACCTTTCGGCGTGTCTTGAGGAGGGTG",false],["r14","AACGATATACACTGGACCTTTCGGCGTGTC",false],["r15","GAAGTAGCGACGAAAGGTCAGCCTTCGCCG",false],["r16","CGCTACTTCTATCACCCTCCTCAAGACACG",false],["r17","AAAAAGGGCTACGCAGGGGGGGAAGGTACT",false],["r18","CGGCGTGTCTTGAGGAGGGTGATAGAAGTA",false],["r19","AAGGGCTACGCAGGGGGGGAAGGTACTGGC",false],["r20","GAGCGGCAAAGGCTGACCTTTCGTCGCTAC",false]],"overlaps":[["r04","r20",12,29,30,0,17,30,false,0],["r02","r06",9,29,30,0,20,30,false,0],["r09","r04",12,29,30,0,17,30,false,0],["r08","r12",3,29,30,0,26,30,false,0],["r06","r02",0,20,30,9,29,30,false,0],["r19","r01",9,29,30,9,29,30,true,0],["r00","r09",3,29,30,3,29,30,true,0],["r11","r14",0,20,30,9,29,30,false,0],["r04","r09",0,17,30,12,29,30,false,0],["r13","r11",0,26,30,3,29,30,false,0],["r13","r18",9,29,30,0,20,30,false,0],["r20","r10",12,29,30,12,29,30,true,0],["r18","r16",3,29,30,3,29,30,true,0],["r16","r05",0,20,30,0,20,30,true,0],["r15","r07",12,29,30,12,29,30,true,0],["r14","r11",9,29,30,0,20,30,false,0],["r17","r12",0,20,30,9,29,30,false,0],["r19","r17",0,26,30,3,29,30,false,0],["r01","r19",9,29,30,9,29,30,true,0],["r00","r07",0,17,30,0,17,30,true,0],["r01","r02",0,26,30,0,26,30,true,0],["r05","r10",3,29,30,0,26,30,false,0],["r07","r00",0,17,30,0,17,30,true,0],["r09","r08",0,20,30,0,20,30,true,0],["r11","r13",3,29,30,0,26,30,false,0],["r18","r13",0,20,30,9,29,30,false,0],["r12","r08",0,26,30,3,29,30,false,0],["r16","r18",3,29,30,3,29,30,true,0],["r20","r04",0,17,30,12,29,30,false,0],["r06","r03",3,29,30,3,29,30,true,0],["r05","r16",0,20,30,0,20,30,true,0],["r10","r15",9,29,30,0,20,30,false,0],["r17","r19",3,29,30,0,26,30,false,0],["r10","r20",12,29,30,12,29,30,true,0],["r10","r05",0,26,30,3,29,30,false,0],["r12","r17",9,29,30,0,20,30,false,0],["r03","r06",3,29,30,3,29,30,true,0],["r07","r15",12,29,30,12,29,30,true,0],["r15","r10",0,20,30,9,29,30,false,0],["r02","r01",0,26,30,0,26,30,true,0],["r09","r00",3,29,30,3,29,30,true,0],["r08","r09",0,20,30,0,20,30,true,0]],"errorRate":0.0,"minOverlap":12,"rounds":3,"variants":">variant-0/0 150\nAACGATATACACTGGACCTTTCGGCGTGTCTTGAGGAGGGTGATAGAAGTAGCGACGAAAGGTCAGCCTTCGCCGCTCAT\nTTGTGTCGCAACGAAAAAGGGCTACGCAGGGGGGGAAGGTACTGGCGCGAAGGCCGATTGACCATAATTC\n>variant-0/1 IGD:0 ITD:0.0238095 MID: 0 InternalCigar:42M 150\nAACGATATACACTGGACCTTTCGGCGTGTCTTGAGGAGGGTGATAGAAGTAGCGACGAAAGGTCAGCCTTTGCCGCTCAT\nTTGTGTCGCAACGAAAAAGGGCTACGCAGGGGGGGAAGGTACTGGCGCGAAGGCCGATTGACCATAATTC\n"}
""";

    private static (SgaVertexInputDto[] V, SgaOverlapInputDto[] O, JsonElement C) Load()
    {
        var c = JsonDocument.Parse(Case).RootElement;
        var v = c.GetProperty("vertices").EnumerateArray().Select(x => new SgaVertexInputDto(x[0].GetString()!, x[1].GetString()!, x[2].GetBoolean())).ToArray();
        var o = c.GetProperty("overlaps").EnumerateArray().Select(x => new SgaOverlapInputDto(
            x[0].GetString()!, x[1].GetString()!, x[2].GetInt32(), x[3].GetInt32(), x[4].GetInt32(), x[5].GetInt32(), x[6].GetInt32(), x[7].GetInt32(), x[8].GetBoolean(), x[9].GetInt32())).ToArray();
        return (v, o, c);
    }

    [Test]
    public void ProcessSgaStringGraph_ReturnsTheVariantsFastaOfTheSmoothingRounds()
    {
        var (v, o, c) = Load();
        var dto = AlignmentTools.ProcessSgaStringGraph(v, o, c.GetProperty("errorRate").GetDouble(), c.GetProperty("minOverlap").GetInt32(), exactMode: false, smoothingRounds: c.GetProperty("rounds").GetInt32(), fullAssemble: false);
        Assert.Multiple(() =>
        {
            Assert.That(dto.VariantsFasta, Is.EqualTo(c.GetProperty("variants").GetString()));
            Assert.That(dto.SimpleBubblesRemoved, Is.EqualTo(1));
            Assert.That(dto.VariantsFasta, Does.StartWith(">variant-0/0 150\n"));
            Assert.That(dto.VariantsFasta, Does.Contain(">variant-0/1 IGD:0 ITD:0.0238095 MID: 0 InternalCigar:42M 150\n"));
        });
    }

    [Test]
    public void ProcessSgaStringGraph_WithoutSmoothing_VariantsFastaIsEmpty()
    {
        var (v, o, c) = Load();
        var dto = AlignmentTools.ProcessSgaStringGraph(v, o, c.GetProperty("errorRate").GetDouble(), c.GetProperty("minOverlap").GetInt32(), exactMode: false, simplify: true, smoothingRounds: 0, fullAssemble: false);
        Assert.That(dto.VariantsFasta, Is.Empty);
    }

    [Test]
    public void ProcessSgaAsqg_CarriesTheVariantsFastaOfTheGraph()
    {
        var (v, o, c) = Load();
        string asqg = "HT\tVN:i:1\tER:f:0\tOL:i:" + c.GetProperty("minOverlap").GetInt32() + "\tTE:i:0\n"
            + string.Concat(v.Select(x => $"VT\t{x.Id}\t{x.Sequence}\n"))
            + string.Concat(o.Select(x => $"ED\t{x.Id1} {x.Id2} {x.Start1} {x.End1} {x.Length1} {x.Start2} {x.End2} {x.Length2} {(x.IsReverse ? 1 : 0)} {x.NumDiffs}\n"));
        var viaAsqg = AlignmentTools.ProcessSgaAsqg(asqg, exactMode: false, smoothingRounds: c.GetProperty("rounds").GetInt32(), fullAssemble: false);
        var direct = AlignmentTools.ProcessSgaStringGraph(v, o, 0, c.GetProperty("minOverlap").GetInt32(), hasTransitive: false, exactMode: false, smoothingRounds: c.GetProperty("rounds").GetInt32(), fullAssemble: false);
        Assert.That(viaAsqg.Graph.VariantsFasta, Is.EqualTo(direct.VariantsFasta).And.Not.Empty);
    }

    [Test]
    public void SgaFilterReads_Binding_DelegatesToCore()
    {
        var rng = new Random(5);
        string g = new(Enumerable.Range(0, 120).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var reads = Enumerable.Range(0, 30).Select(i => new SgaFilterReadInputDto("r" + i, g.Substring(rng.Next(0, 60), 50))).ToArray();
        var dto = AlignmentTools.SgaFilterReads(reads, kmerLength: 21, kmerThreshold: 2, checkLowComplexity: true);
        var core = SequenceAssembler.SgaFilterReads(reads.Select(r => new SgaFilterInput(r.Id, r.Sequence)).ToList(), new SgaFilterOptions(21, 2, CheckLowComplexity: true));
        Assert.Multiple(() =>
        {
            Assert.That(dto.Kept, Is.EqualTo(core.Kept));
            Assert.That(dto.Discarded, Is.EqualTo(core.Discarded));
            Assert.That(dto.PassFasta, Is.EqualTo(core.PassFasta));
            Assert.That(dto.DiscardFasta, Is.EqualTo(core.DiscardFasta));
            Assert.That(dto.Reads.Select(r => r.Passed), Is.EqualTo(core.Reads.Select(r => r.Passed)));
            Assert.That((dto.FailedKmer, dto.FailedDuplicate, dto.FailedHomopolymer, dto.FailedLowComplexity), Is.EqualTo((core.FailedKmer, core.FailedDuplicate, core.FailedHomopolymer, core.FailedLowComplexity)));
        });
    }

    [Test]
    public void SgaFilterReads_ReasonNamesAndFasta()
    {
        string a = "ACGTTGCAAGCTTAGCCGATTACGGATCCATGCAT";
        var reads = new[] { new SgaFilterReadInputDto("x", a), new SgaFilterReadInputDto("y", a), new SgaFilterReadInputDto("z", "ACGTACGTAC") };
        var dto = AlignmentTools.SgaFilterReads(reads, kmerLength: 21, kmerThreshold: 1);
        Assert.Multiple(() =>
        {
            Assert.That(dto.Reads.Select(r => r.Failure).ToArray(), Is.EqualTo(new[] { "none", "duplicate", "kmer" }), "x: every 21-mer seen twice (> 1) and first of its group; y duplicate of x; z shorter than k");
            Assert.That(dto.DiscardFasta, Does.Contain(">y,seqrank=1\n"));
            Assert.That(dto.PassFasta, Is.EqualTo(">x\n" + a + "\n"));
        });
    }

    [Test]
    public void SgaFilterReads_InvalidArguments_ThrowArgumentException()
    {
        Assert.Throws<ArgumentException>(() => AlignmentTools.SgaFilterReads(null!));
        Assert.Throws<ArgumentException>(() => AlignmentTools.SgaFilterReads(new[] { new SgaFilterReadInputDto("a", "ACGN") }));
        Assert.Throws<ArgumentException>(() => AlignmentTools.SgaFilterReads(new[] { new SgaFilterReadInputDto("a", "ACGT") }, kmerLength: 0));
        Assert.Throws<ArgumentException>(() => AlignmentTools.SgaFilterReads(new[] { new SgaFilterReadInputDto("a", "ACGT") }, kmerThreshold: 0));
    }
}
