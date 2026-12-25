using NUnit.Framework;
using Seqeron.Genomics.Tests.Helpers;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// Tests for the <c>hmmalign</c> MCP tool. Expected values are the output of HMMER 3.4
/// <c>hmmalign --outformat Pfam PF00018_SH3_1.hmm q.fa</c> for the four sequences below.
/// </summary>
[TestFixture]
public class HmmAlignToolsTests
{
    private const string Src = "TFVALYDYESRTETDLSFKKGERLQIVNNTEGDWWLAHSLSTGQTGYIPSNYVAP";

    private static readonly HmmSearchTargetInput[] Sequences =
    [
        new("SRC_SH3", Src),
        new("insert", "MKKTFVALYDYESRTETDLSFKKGERLQIVGGGGGGNNTEGDWWLAHSLSTGQTGYIPSNYVAPMKK"),
        new("fragment", "GDWWLAHSLSTGQTGY"),
        new("polyA", new string('A', 30)),
    ];

    // Rows, #=GR PP and #=GC RF of the hmmalign output.
    private static readonly (string Row, string Pp)[] Rows =
    [
        (".............tfVALYDYESRTETDLSFKKGERLQIV......NNTEGDWWLAHSLSTGQTGYIPSnyvap.........",
         ".............**7************************......**********************8*****........."),
        ("..........mkktfVALYDYESRTETDLSFKKGERLQIVggggggNNTEGDWWLAHSLSTGQTGYIPSnyvapmkk......",
         "..........*****7************************66666556777*****************8********......"),
        ("..............g-------------------------......-----DWWLAHSLSTGQTGY---..............",
         "..............6....................................8*************8................."),
        ("aaaaaaaaaaaaaaa-------A-----------------......-----------------------aaaaaaaaaaaaaa",
         "*99988877666555.......0..............................................5566677888999*"),
    ];

    private const string Rf =
        "...............xxxxxxxxxxxxxxxxxxxxxxxxx......xxxxxxxxxxxxxxxxxxxxxxx..............";

    private static string Hmm() => OracleData.ReadAllText("PF00018_SH3_1.hmm");

    [Test]
    public void HmmAlign_Schema_ValidatesCorrectly()
    {
        string hmm = Hmm();
        HmmSearchTargetInput[] sequences = [new("t", "MKTAYIAKQR")];

        Assert.That(AnalysisTools.HmmAlign(hmm, sequences).Sequences, Has.Length.EqualTo(1));
        Assert.Throws<ArgumentException>(() => AnalysisTools.HmmAlign("", sequences));
        Assert.Throws<ArgumentException>(() => AnalysisTools.HmmAlign(null!, sequences));
        Assert.Throws<ArgumentException>(() => AnalysisTools.HmmAlign(hmm, []));
        Assert.Throws<ArgumentException>(() => AnalysisTools.HmmAlign(hmm, null!));
        Assert.Throws<ArgumentException>(() => AnalysisTools.HmmAlign(hmm, [new("empty", "")]));
        Assert.Throws<FormatException>(() => AnalysisTools.HmmAlign("not a profile", sequences));
        // hmmalign: "HMM file ... does not contain just one HMM".
        Assert.Throws<ArgumentException>(() => AnalysisTools.HmmAlign(hmm + hmm, sequences));
    }

    [Test]
    public void HmmAlign_Binding_EqualsHmmalignRows()
    {
        var result = AnalysisTools.HmmAlign(Hmm(), Sequences);

        Assert.Multiple(() =>
        {
            Assert.That((result.Name, result.Accession, result.Description, result.Length),
                Is.EqualTo(("SH3_1", "PF00018.35", "SH3 domain", 48)));
            Assert.That(result.Sequences.Select(s => s.Name), Is.EqualTo(Sequences.Select(s => s.Name)));
            foreach (var (item, (row, pp)) in result.Sequences.Zip(Rows))
            {
                var alignment = item.Alignment!;
                // Residues of the row with their PP code and whether they sit in a match (RF) column.
                var residues = row.Select((c, i) => (C: c, Pp: pp[i], Match: Rf[i] == 'x')).Where(r => r.C is not ('.' or '-')).ToList();
                int first = residues.FindIndex(r => r.Match), last = residues.FindLastIndex(r => r.Match);
                var region = residues.GetRange(first, last - first + 1);
                string matchColumns = new(row.Where((_, i) => Rf[i] == 'x').ToArray());

                Assert.That(alignment.MatchColumns, Is.EqualTo(matchColumns), item.Name);
                Assert.That((alignment.AlignmentStart, alignment.AlignmentEnd), Is.EqualTo((first + 1, last + 1)), item.Name);
                Assert.That((alignment.HmmFrom, alignment.HmmTo),
                    Is.EqualTo((matchColumns.IndexOf(region[0].C) + 1, matchColumns.LastIndexOf(region[^1].C) + 1)), item.Name);
                Assert.That(alignment.AlignedTarget.Replace("-", ""), Is.EqualTo(new string(region.Select(r => r.C).ToArray())), item.Name);
                Assert.That(alignment.PosteriorProbabilities.Replace(".", ""), Is.EqualTo(new string(region.Select(r => r.Pp).ToArray())), item.Name);
                Assert.That(alignment.StatePath.Replace("D", ""), Is.EqualTo(new string(region.Select(r => r.Match ? 'M' : 'I').ToArray())), item.Name);
            }
        });
    }

    // hmmalign has no row for a sequence that no path of the profile emits (it aborts: "forward score underflow").
    [Test]
    public void HmmAlign_Binding_SequenceWithoutResidues_HasNullAlignment()
    {
        var items = AnalysisTools.HmmAlign(Hmm(), [new("stop_only", "***"), new("SRC_SH3", Src)]).Sequences;

        Assert.That(items.Select(i => (i.Name, i.Alignment is null)), Is.EqualTo(new[] { ("stop_only", true), ("SRC_SH3", false) }));
    }
}
