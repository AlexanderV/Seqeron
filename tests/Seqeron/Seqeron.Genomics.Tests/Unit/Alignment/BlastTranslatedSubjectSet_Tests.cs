using System.Text.Json;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Tests.Helpers;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>What <c>tblastn -subject</c> takes from the subjects as a whole (F4303), against NCBI BLAST+ 2.12.0
/// (<c>tools/review/oracles/B10/tblastn_subject_set_oracle.py</c>): the word and linking cut-offs come once from
/// max(shortest subject, 10) / 3 and the length adjustment of the linked E-values counts all subjects.</summary>
[TestFixture]
public class BlastTranslatedSubjectSet_Tests
{
    private const string Query =
        "NEEIIIHNDMCAGQARIIAKCNHDLHEVLQYHSLKCLNSCELLCCLRDQLLINCIREGTLTCHISMIIJFHWSKMPSNWMQQYNUVXECAACFVAANORSYTCCJLPEKITGDNGJIHALCMIDRNLKYTFCIWLCCWSVNSIYRHILPGCNVAUCWGCAPQMFVQCSJIRYLKKILCFCMCYLLMGACICCIPWNGRALPCGMIESFWICSLNXCCIHVCHJIPAMLQPAHAKCLETIKYMNNDD";

    // 350 nt: alone it gives cut-off length 116
    private const string Subject =
        "TTATTATTTCCACGGTTGATAAAACATCATCAGTTGCCAAGAATATTGATTATAAGCAACCCACATATGATGAACTTGCAGATTAAACAGATACAGAAAAGCAGAGGTACCAGACAGCAGATAACACATACAAAAACACAGAATTTTTTTCAGATAACGAATAGAAGAACATTGAACAAACATTTGCGGAGCACAAATCCAACAACAAGCAACATTACAACCCGGCAGAATATGACGATAAATAGAGGTAACAGAATTAGAAACAACACCATCCAGATGCCAGGTTTGCCAAACACCTTCCATATTGGTACAGGTCGGTTTCCAATCAATTTTATGATCTTCAATAACCC";

    // The weak HSP (raw 34) of frame -2 has two paths of equal score. The longer one (query 178-216) is found from a second
    // ungapped segment of score 28, so it is reported only when the ungapped cut-off is 28: E = 990 with 116 aa (BLAST+
    // switches between -evalue 989 and 990), E = 912 with a second subject of 276 nt (92 aa; between 911 and 912).
    [TestCase(989, 0, "178-193 265-206")]
    [TestCase(990, 0, "178-216 265-176")]
    [TestCase(911, 276, "178-193 265-206")]
    [TestCase(912, 276, "178-216 265-176")]
    public void CutoffsFollowTheShortestSubject(int evalue, int otherLength, string expected)
    {
        List<string> subjects = [Subject];
        if (otherLength > 0)
            subjects.Add(new string('A', otherLength));
        var options = new BlastTranslatedSearch.Options
        {
            WordSize = 3,
            MaxEValue = evalue,
            EffectiveDatabaseLength = 1_000_000,
        };

        var hit = BlastTranslatedSearch.Search([Query], subjects, options).Single(h => h.Frame == -2 && h.Score == 34);

        Assert.That($"{hit.QueryStart + 1}-{hit.QueryEnd + 1} {hit.SubjectStart}-{hit.SubjectEnd}", Is.EqualTo(expected));
    }

    [Test]
    public void RecordedBlast212Runs_AreReproduced()
    {
        var runs = OracleData.ReadRows("tblastn_subject_set_oracle.jsonl");

        Assert.Multiple(() =>
        {
            Assert.That(runs, Has.Count.GreaterThanOrEqualTo(10));
            foreach (var run in runs)
            {
                Assert.That(BlastSpecialResidues_Tests.Port(run), Is.EqualTo(BlastSpecialResidues_Tests.Reference(run)),
                    $"word {run.GetProperty("word").GetInt32()} query {run.GetProperty("query").GetString()}");
            }
        });
    }
}
