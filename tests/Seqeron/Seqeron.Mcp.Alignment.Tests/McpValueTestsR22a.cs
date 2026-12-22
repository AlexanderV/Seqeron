using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// R16-WP19 (C3): value tests (expected numbers from independent oracles, not delegation) for <c>assemble_de_bruijn_multik</c>
/// and <c>nextseq_trim_index</c>. Oracle: tools/review/oracles/B10/mcp_value_oracle_r22a.py (multik_oracle.multik = node-centric
/// IDBA-UD k-mer-set transcription; cutadapt 5.2 qualtrim.nextseq_trim_index run on the same reads).
/// </summary>
[TestFixture]
public class McpValueTestsR22a
{
    /// <summary>31-bit LCG, identical to lcg_seq in the oracle script.</summary>
    internal static string Lcg(long seed, int n)
    {
        long x = seed;
        var chars = new char[n];
        for (int i = 0; i < n; i++)
        {
            x = (x * 1103515245L + 12345L) & 0x7FFFFFFFL;
            chars[i] = "ACGT"[(int)((x >> 16) & 3)];
        }
        return new string(chars);
    }

    private static string[] RepeatGenomeReads(out string genome)
    {
        string rep = Lcg(11, 14);
        genome = Lcg(12, 50) + rep + Lcg(13, 50) + rep + Lcg(14, 50);
        string g = genome;
        return Enumerable.Range(0, (g.Length - 40) / 3 + 1).Select(i => g.Substring(i * 3, 40)).ToArray();
    }

    [Test]
    public void AssembleDeBruijnMultiK_RepeatGenome_MatchesIdbaUdKmerSetOracle()
    {
        var reads = RepeatGenomeReads(out string genome);
        Assert.That(reads, Has.Length.EqualTo(47));

        string[] k9 =
        [
            "CATAAGTGCGCTAT",
            "TGCGCTATAAAAATTATTCCCGAGGAAGAGCAGTTGAATAGAGCCACGACGCGGACAA",
            "TGCGCTATGCGCTTGGCTCGCTCGCCTCGTTAACAGGCGGGGGTAGTATAGACCAAGTCATAAGTG",
            "TTCTCTCATGCTCCTCTTGATCAACACGCTAAGACGACGGGATTAAATTGCATAAGTG",
        ];
        string[] k9k15 =
        [
            "CATAAGTGCGCTATAAAAATTATTCCCGAGGAAGAGCAGTTGAATAGAGCCACGACGCGGACAA",
            "CATAAGTGCGCTATGCGCTTGGCTCGCTCGCCTCGTTAACAGGCGGGGGTAGTATAGACCAAGTCATAAGTGCGCTAT",
            "TTCTCTCATGCTCCTCTTGATCAACACGCTAAGACGACGGGATTAAATTGCATAAGTGCGCTAT",
        ];

        string[] Run(int[] ks) => AlignmentTools.AssembleDeBruijnMultiK(reads, ks, minContigLength: 0, includeReverseComplement: false,
            clipTips: false, removeBubbles: false, readAdjacencyEdges: false, correctReads: false)
            .Contigs.OrderBy(c => c, StringComparer.Ordinal).ToArray();

        Assert.Multiple(() =>
        {
            Assert.That(Run([9]), Is.EqualTo(k9), "first iteration k = 9 = plain unitigs");
            Assert.That(Run([9, 15]), Is.EqualTo(k9k15), "k = 15 joins what the reads span across the 14-base repeat");
            Assert.That(Run([9, 15, 21]), Is.EqualTo(new[] { genome }), "k = 21 spans the repeat: the genome in one contig");
        });
    }

    [Test]
    public void NextSeqTrimIndex_MixedQualityReads_MatchCutadapt52()
    {
        int Idx(string s, int[] q, int cutoff) => AlignmentTools.NextSeqTrimIndex(s, q, cutoff).Index;
        int[] Q(int n, int v) => Enumerable.Repeat(v, n).ToArray();
        Assert.Multiple(() =>
        {
            Assert.That(Idx("ACGTACGTAC", [.. Q(6, 40), .. Q(4, 2)], 20), Is.EqualTo(6));
            Assert.That(Idx("ACGTGGGGACGT", Q(12, 40), 20), Is.EqualTo(12), "an internal G run is not a 3' tail");
            Assert.That(Idx("ACGTACGTACGTACGT", [.. Q(8, 40), .. Q(4, 20), .. Q(4, 2)], 20), Is.EqualTo(10));
            Assert.That(Idx("TTTTGGGGGGGGGGGG", Q(16, 40), 10), Is.EqualTo(4), "terminal G run = no signal in two-colour chemistry");
            Assert.That(Idx("ACGTACGTAC", Q(10, 40), 20), Is.EqualTo(10));
            Assert.That(Idx("ACGTACGTAG", [.. Q(8, 40), 5, 40], 20), Is.EqualTo(8));
        });
    }
}
