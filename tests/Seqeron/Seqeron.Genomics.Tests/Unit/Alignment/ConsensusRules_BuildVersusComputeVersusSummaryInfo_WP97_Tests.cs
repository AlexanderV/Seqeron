// B09 WP97 F388 (answer to B10-to-B09-requests item 3): the consensus implementations of the library and what each one is.
//   * SequenceAssembler.ComputeConsensusCore  = Biopython dumb_consensus / gap_consensus column rule (unique maximum AND share >= threshold, else the ambiguous symbol).
//     Callers: SequenceAssembler.ComputeConsensus (OLC contigs, gapped overlap, MCP compute_consensus), MotifFinder.GenerateDumbConsensus, SummaryInfo.DumbConsensus / GapConsensus.
//     SummaryInfo.Consensus was a second, byte-for-byte copy of this loop (string ambiguous, countGaps flag): it now calls the core (item 3 dedup; pinned below).
//   * SequenceAligner.BuildConsensus = the column plurality of a multiple alignment (gap is a candidate symbol, never an ambiguity: a tie is resolved to a residue, then the smaller
//     letter; the DNA mode counts only A C G T and the gap). Callers: the progressive / MSA engines (ClustalW, T-Coffee, ProbCons, Kalign, MUSCLE, MAFFT, POA, exact MSA).
//     It is NOT dumb_consensus: it never emits an ambiguous symbol and has no threshold, so it can not be replaced by the core without a tie-break mode in a hot path of 15 callers.
//     What they share is pinned below: on columns whose maximum is unique, BuildConsensus(anySymbol) == the core with countGaps and threshold 0 (random differential).
//   * GappedOverlapConsensus (two-row overlap consensus with IUPAC output) and MotifFinder.GenerateConsensus / Cavener / EMBOSS cons are other, documented rules (IUPAC symbol, matrix).

using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Analysis;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class ConsensusRules_BuildVersusComputeVersusSummaryInfo_WP97_Tests
{
    private static MultipleSeqAlignment Msa(params string[] rows) => new(rows.Select((r, i) => new SeqRecord(r, id: "r" + i)));

    [Test]
    public void BuildConsensus_TieIsResolvedToResidue_ComputeConsensusIsAmbiguous()
    {
        // column 0: A,C,- (A and C tie); column 1: A,-,A; column 2: A,A,C (A holds 2/3 >= 0.5)
        var rows = new List<string> { "AAA", "C-A", "-AC" };
        Assert.That(SequenceAligner.BuildConsensus(rows, 3, anySymbol: true), Is.EqualTo("AAA"));
        Assert.That(SequenceAssembler.ComputeConsensus(rows, 0.5, 'N'), Is.EqualTo("NAA"));
        Assert.That(SequenceAligner.BuildConsensus(["A", "-", "-"], 1), Is.EqualTo("-"));
        Assert.That(SequenceAssembler.ComputeConsensus(["A", "-", "-"], 0.5, 'N'), Is.EqualTo("A"));
        Assert.That(SequenceAligner.BuildConsensus(["AC", "AC", "CC", "--", "--"], 2), Is.EqualTo("AC"));
    }

    [Test]
    public void BuildConsensus_DnaMode_CountsOnlyAcgtAndGap()
    {
        // 'N' is not a candidate in DNA mode, a residue in anySymbol mode (the core also counts it)
        var rows = new List<string> { "N", "N", "A" };
        Assert.That(SequenceAligner.BuildConsensus(rows, 1), Is.EqualTo("A"));
        Assert.That(SequenceAligner.BuildConsensus(rows, 1, anySymbol: true), Is.EqualTo("N"));
        Assert.That(SequenceAssembler.ComputeConsensus(rows, 0.5, 'X', requireMultiple: false, ignoreCase: false), Is.EqualTo("N"));
    }

    [Test]
    public void BuildConsensus_EqualsCore_OnColumnsWithUniqueMaximum_AndDiffersExactlyOnTies()
    {
        var rng = new Random(9701);
        int uniqueCols = 0, tieCols = 0;
        for (int t = 0; t < 3000; t++)
        {
            int n = rng.Next(1, 7);
            string alphabet = t % 2 == 0 ? "ACGT-" : "ACDEFGHIKLMNPQRSTVWY-";
            string row() => new([.. Enumerable.Range(0, 1).Select(_ => alphabet[rng.Next(alphabet.Length)])]);
            var rows = Enumerable.Range(0, n).Select(_ => row()).ToList();
            var counts = rows.GroupBy(r => r[0]).Select(g => g.Count()).OrderByDescending(c => c).ToList();
            bool unique = counts.Count == 1 || counts[0] > counts[1];
            string build = SequenceAligner.BuildConsensus(rows, 1, anySymbol: true);
            string core = SequenceAssembler.ComputeConsensusCore(rows, 0, "?", requireMultiple: false, ignoreCase: false, countGaps: true);
            if (unique)
            {
                uniqueCols++;
                Assert.That(build, Is.EqualTo(core), string.Join(",", rows));
            }
            else
            {
                tieCols++;
                Assert.That(core, Is.EqualTo("?"), string.Join(",", rows));
                Assert.That(build, Is.Not.EqualTo("?"));
            }
        }

        TestContext.Out.WriteLine($"unique-maximum columns {uniqueCols} (equal), tied columns {tieCols} (core ambiguous, BuildConsensus resolves)");
        Assert.That(uniqueCols, Is.GreaterThan(1000));
        Assert.That(tieCols, Is.GreaterThan(500));
    }

    [Test]
    public void SummaryInfo_DumbAndGapConsensus_AreTheCore()
    {
        var msa = Msa("AC-GT.", "ACTGTA", "AC-GAA", "ATTG-A", "acTGTA");
        var si = new SummaryInfo(msa);
        var seqs = msa.Select(r => r.Seq).ToList();
        foreach (double th in new[] { 0.0, 0.3, 0.5, 0.7, 0.9, 1.1 })
        foreach (bool multi in new[] { false, true })
        {
            Assert.That(si.DumbConsensus(th, "X", multi), Is.EqualTo(SequenceAssembler.ComputeConsensus(seqs, th, 'X', multi, ignoreCase: false)));
            Assert.That(si.GapConsensus(th, "X", multi), Is.EqualTo(SequenceAssembler.ComputeConsensusCore(seqs, th, "X", multi, false, countGaps: true)));
        }

        // case-sensitive as Biopython (a, A are different residues); a multi-character ambiguous string is appended as is
        Assert.That(si.DumbConsensus(0.7, "??").Length, Is.GreaterThan(msa.GetAlignmentLength()));
    }

    [Test]
    public void SummaryInfo_GapConsensus_CountsGapSymbolsAsResidues_DumbConsensusSkipsThem()
    {
        var si = new SummaryInfo(Msa("A-", "A-", "AC"));
        Assert.That(si.DumbConsensus(0.7, "X"), Is.EqualTo("AC"));
        Assert.That(si.GapConsensus(0.6, "X"), Is.EqualTo("A-"));
        Assert.That(si.GapConsensus(0.7, "X"), Is.EqualTo("AX"));
        Assert.That(si.DumbConsensus(0.7, "X", requireMultiple: true), Is.EqualTo("AX"));
    }

    [Test]
    public void SummaryInfo_NaNThreshold_IsNotRejected_AsInBiopython()
    {
        var si = new SummaryInfo(Msa("AC", "AC"));
        Assert.That(si.DumbConsensus(double.NaN, "X"), Is.EqualTo("XX"));
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.ComputeConsensus(["AC"], double.NaN, 'N'));
    }
}
