using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// R13 (F1040-F1069): the MCP wrapper of the Pebble run exposes Velvet's <c>-reference</c> (references), <c>-longPaired</c> (longPairs, longInsertLength, longInsertStdDev), <c>-max_coverage</c> (maxCoverage)
/// and <c>-conserveLong</c> (conserveLong); it delegates to the core (oracle: real velveth/velvetg 1.2.10, velvet_reference_real_oracle.py).
/// </summary>
[TestFixture]
public class VelvetReferenceToolsTests
{
    private static string Rand(Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    private static (string Genome, string[] Shorts, string[] Longs) Reads(int seed)
    {
        var rng = new Random(seed);
        string rep = Rand(rng, 100);
        string genome = Rand(rng, 350) + rep + Rand(rng, 350) + Rand(rng, 150) + Rand(rng, 350) + rep + Rand(rng, 350);
        var shorts = new List<string>();
        for (int p = 0; p + 50 <= genome.Length; p += 6) shorts.Add(genome.Substring(p, 50));
        var longs = new List<string>();
        for (int p = 0; p + 600 <= genome.Length; p += 70) longs.Add(genome.Substring(p, 600));
        return (genome, shorts.ToArray(), longs.ToArray());
    }

    /// <summary>The real velvetg 1.2.10 contig of this input (reads cover two thirds of the reference, -exp_cov auto, -coverage_mask 1): covered part upper case, the rest lower case.</summary>
    [Test]
    public void References_Binding_EqualsRealVelvetg_AndDelegatesToCore()
    {
        string reference = "TTTCCGGGTATTGGCCGCTTGGCTAGTCGTCGGCACTGGCTGCTGATACATGCAGAGCTCCTGATAAGCTACCCGCTACGTGGCAGTCGCGCCTCCCCGAATTATCGGTGGTTAGCTTGTGCAGCCTTGACATAGAATTCCGGTGACTCGGGGACGGGCAGAGGCCGTACATGTATCCCGATGTCAGTGATTCCATTTTTCATAGAGGAGTTGTTGAACTCCCAAGAAGCCCGACAGGAGCAGGATTCACGGATCGTACCGAATAACAACTCCCTTATTGCCGCCTACGTCTTCTTTAGG";
        string[] reads = ["TTTCCGGGTATTGGCCGCTTGGCTAGTCGTCGGCAC", "CCGGGTATTGGCCGCTTGGCTAGTCGTCGGCACTGG", "GGTATTGGCCGCTTGGCTAGTCGTCGGCACTGGCTG", "ATTGGCCGCTTGGCTAGTCGTCGGCACTGGCTGCTG", "GGCCGCTTGGCTAGTCGTCGGCACTGGCTGCTGATA", "CGCTTGGCTAGTCGTCGGCACTGGCTGCTGATACAT", "TTGGCTAGTCGTCGGCACTGGCTGCTGATACATGCA", "GCTAGTCGTCGGCACTGGCTGCTGATACATGCAGAG", "AGTCGTCGGCACTGGCTGCTGATACATGCAGAGCTC", "CGTCGGCACTGGCTGCTGATACATGCAGAGCTCCTG", "CGGCACTGGCTGCTGATACATGCAGAGCTCCTGATA", "CACTGGCTGCTGATACATGCAGAGCTCCTGATAAGC", "TGGCTGCTGATACATGCAGAGCTCCTGATAAGCTAC", "CTGCTGATACATGCAGAGCTCCTGATAAGCTACCCG", "CTGATACATGCAGAGCTCCTGATAAGCTACCCGCTA", "ATACATGCAGAGCTCCTGATAAGCTACCCGCTACGT", "CATGCAGAGCTCCTGATAAGCTACCCGCTACGTGGC", "GCAGAGCTCCTGATAAGCTACCCGCTACGTGGCAGT", "GAGCTCCTGATAAGCTACCCGCTACGTGGCAGTCGC", "CTCCTGATAAGCTACCCGCTACGTGGCAGTCGCGCC", "CTGATAAGCTACCCGCTACGTGGCAGTCGCGCCTCC", "ATAAGCTACCCGCTACGTGGCAGTCGCGCCTCCCCG", "AGCTACCCGCTACGTGGCAGTCGCGCCTCCCCGAAT", "TACCCGCTACGTGGCAGTCGCGCCTCCCCGAATTAT", "CCGCTACGTGGCAGTCGCGCCTCCCCGAATTATCGG", "CTACGTGGCAGTCGCGCCTCCCCGAATTATCGGTGG", "CGTGGCAGTCGCGCCTCCCCGAATTATCGGTGGTTA", "GGCAGTCGCGCCTCCCCGAATTATCGGTGGTTAGCT", "AGTCGCGCCTCCCCGAATTATCGGTGGTTAGCTTGT", "CGCGCCTCCCCGAATTATCGGTGGTTAGCTTGTGCA", "GCCTCCCCGAATTATCGGTGGTTAGCTTGTGCAGCC", "TCCCCGAATTATCGGTGGTTAGCTTGTGCAGCCTTG", "CCGAATTATCGGTGGTTAGCTTGTGCAGCCTTGACA", "AATTATCGGTGGTTAGCTTGTGCAGCCTTGACATAG", "TATCGGTGGTTAGCTTGTGCAGCCTTGACATAGAAT", "CGGTGGTTAGCTTGTGCAGCCTTGACATAGAATTCC", "TGGTTAGCTTGTGCAGCCTTGACATAGAATTCCGGT", "TTAGCTTGTGCAGCCTTGACATAGAATTCCGGTGAC", "GCTTGTGCAGCCTTGACATAGAATTCCGGTGACTCG", "TGTGCAGCCTTGACATAGAATTCCGGTGACTCGGGG", "GCAGCCTTGACATAGAATTCCGGTGACTCGGGGACG", "GCCTTGACATAGAATTCCGGTGACTCGGGGACGGGC", "TTGACATAGAATTCCGGTGACTCGGGGACGGGCAGA", "ACATAGAATTCCGGTGACTCGGGGACGGGCAGAGGC", "TAGAATTCCGGTGACTCGGGGACGGGCAGAGGCCGT", "AATTCCGGTGACTCGGGGACGGGCAGAGGCCGTACA", "TCCGGTGACTCGGGGACGGGCAGAGGCCGTACATGT", "GGTGACTCGGGGACGGGCAGAGGCCGTACATGTATC", "GACTCGGGGACGGGCAGAGGCCGTACATGTATCCCG", "TCGGGGACGGGCAGAGGCCGTACATGTATCCCGATG", "AGTGCCGACGACTAGCCAAGCGGCCAATACCCGGAA", "AGCCAGTGCCGACGACTAGCCAAGCGGCCAATACCC", "CAGCAGCCAGTGCCGACGACTAGCCAAGCGGCCAAT", "GTATCAGCAGCCAGTGCCGACGACTAGCCAAGCGGC", "GCATGTATCAGCAGCCAGTGCCGACGACTAGCCAAG", "CTCTGCATGTATCAGCAGCCAGTGCCGACGACTAGC", "GGAGCTCTGCATGTATCAGCAGCCAGTGCCGACGAC", "ATCAGGAGCTCTGCATGTATCAGCAGCCAGTGCCGA", "GCTTATCAGGAGCTCTGCATGTATCAGCAGCCAGTG", "GGTAGCTTATCAGGAGCTCTGCATGTATCAGCAGCC", "AGCGGGTAGCTTATCAGGAGCTCTGCATGTATCAGC", "ACGTAGCGGGTAGCTTATCAGGAGCTCTGCATGTAT", "TGCCACGTAGCGGGTAGCTTATCAGGAGCTCTGCAT", "CGACTGCCACGTAGCGGGTAGCTTATCAGGAGCTCT", "GGCGCGACTGCCACGTAGCGGGTAGCTTATCAGGAG", "GGGAGGCGCGACTGCCACGTAGCGGGTAGCTTATCA", "TTCGGGGAGGCGCGACTGCCACGTAGCGGGTAGCTT", "ATAATTCGGGGAGGCGCGACTGCCACGTAGCGGGTA", "ACCGATAATTCGGGGAGGCGCGACTGCCACGTAGCG", "AACCACCGATAATTCGGGGAGGCGCGACTGCCACGT", "AGCTAACCACCGATAATTCGGGGAGGCGCGACTGCC", "CACAAGCTAACCACCGATAATTCGGGGAGGCGCGAC", "GCTGCACAAGCTAACCACCGATAATTCGGGGAGGCG", "CAAGGCTGCACAAGCTAACCACCGATAATTCGGGGA", "ATGTCAAGGCTGCACAAGCTAACCACCGATAATTCG", "TTCTATGTCAAGGCTGCACAAGCTAACCACCGATAA", "GGAATTCTATGTCAAGGCTGCACAAGCTAACCACCG", "CACCGGAATTCTATGTCAAGGCTGCACAAGCTAACC", "GAGTCACCGGAATTCTATGTCAAGGCTGCACAAGCT", "CCCCGAGTCACCGGAATTCTATGTCAAGGCTGCACA", "CCGTCCCCGAGTCACCGGAATTCTATGTCAAGGCTG", "CTGCCCGTCCCCGAGTCACCGGAATTCTATGTCAAG", "GCCTCTGCCCGTCCCCGAGTCACCGGAATTCTATGT", "TACGGCCTCTGCCCGTCCCCGAGTCACCGGAATTCT", "CATGTACGGCCTCTGCCCGTCCCCGAGTCACCGGAA", "GATACATGTACGGCCTCTGCCCGTCCCCGAGTCACC", "TCGGGATACATGTACGGCCTCTGCCCGTCCCCGAGT", "GACATCGGGATACATGTACGGCCTCTGCCCGTCCCC"];
        string[] real = ["TTTCCGGGTATTGGCCGCTTGGCTAGTCGTCGGCACTGGCTGCTGATACATGCAGAGCTCCTGATAAGCTACCCGCTACGTGGCAGTCGCGCCTCCCCGAATTATCGGTGGTTAGCTTGTGCAGCCTTGACATAGAATTCCGGTGACTCGGGGACGGGCAGAGGCCGTACATGTATCCCGATgtc"];
        var tool = AlignmentTools.ResolveRepeatsWithReadPairs([], 17, null, null, null, extraReads: reads, cleanGraph: true, coverageMask: 1, references: [reference]);
        var core = SequenceAssembler.ResolveRepeatsWithLibraries(reads, [new PebbleLibrary([], null, null)], 17, null, cleanGraph: true, coverageMask: 1, references: [reference]);
        Assert.That(tool.Contigs, Is.EqualTo(core));
        static string Canon(string s) { string r = new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', 'a' => 't', 'c' => 'g', 'g' => 'c', 't' => 'a', _ => c }).ToArray()); return string.CompareOrdinal(s.ToUpperInvariant(), r.ToUpperInvariant()) <= 0 ? s : r; }
        Assert.That(tool.Contigs.Select(Canon).OrderBy(x => x, StringComparer.Ordinal), Is.EqualTo(real.Select(Canon).OrderBy(x => x, StringComparer.Ordinal)));
        Assert.That(tool.Contigs.Any(c => c.Any(char.IsLower)), Is.True);
    }

    [Test]
    public void References_WithTheOlderModel_ThrowsArgumentException()
    {
        var (genome, shorts, _) = Reads(2);
        Assert.Throws<ArgumentException>(() => AlignmentTools.ResolveRepeatsWithReadPairs([], 21, null, null, 5.0, extraReads: shorts, velvetNodeGraph: false, references: [genome]));
    }

    [Test]
    public void LongPairs_MaxCoverage_ConserveLong_DelegateToCore()
    {
        var (_, shorts, longs) = Reads(8);
        var pairs = Enumerable.Range(0, shorts.Length / 2).Select(i => new ReadPairDto(shorts[2 * i], shorts[2 * i + 1])).ToArray();
        var longPairs = Enumerable.Range(0, longs.Length / 2).Select(i => new ReadPairDto(longs[2 * i], longs[2 * i + 1])).ToArray();
        var tool = AlignmentTools.ResolveRepeatsWithReadPairs(pairs, 21, 300, 30, null, cleanGraph: true, autoCoverageCutoff: true, longPairs: longPairs, longInsertLength: 900, longInsertStdDev: 90,
            maxCoverage: 4000, conserveLong: true);
        var reads = pairs.SelectMany(p => new[] { p.Read1, p.Read2 }).ToList();
        var allLong = longPairs.SelectMany(p => new[] { p.Read1, p.Read2 }).ToList();
        var core = SequenceAssembler.ResolveRepeatsWithLibraries(reads, [new PebbleLibrary(Enumerable.Range(0, pairs.Length).Select(i => (2 * i, 2 * i + 1)).ToList(), 300, 30)], 21, null,
            cleanGraph: true, autoCoverageCutoff: true, longReads: allLong, longReadLibrary: new PebbleLongReadLibrary(Enumerable.Range(0, longPairs.Length).Select(i => (2 * i, 2 * i + 1)).ToList(), 900, 90),
            maxCoverage: 4000, conserveLong: true);
        Assert.That(tool.Contigs, Is.EqualTo(core));
        Assert.That(tool.ContigCount, Is.GreaterThan(0));
        // a cut-off of 0 removes every covered node
        Assert.That(AlignmentTools.ResolveRepeatsWithReadPairs(pairs, 21, 300, 30, null, cleanGraph: true, maxCoverage: 0).ContigCount, Is.EqualTo(0));
    }
}
