// ASSEMBLY-MERGE-001 R33b: merger's protein matrices and its matrix choice by sequence type. Sources: EMBOSS emboss/merger.c and acd/merger.acd (6.6.0).
// Oracle: tools/review/oracles/B10/emboss_merger_real_oracle.py (the merger binary of the Debian/Ubuntu emboss 6.6.0 package).

using System.Text.Json;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Tests.Helpers;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_EmbossMerger_R33b_Tests
{
    [Test]
    public void MergeSequences_EqualsRealMerger_ProteinAndNucleotide()
    {
        int rows = 0, protein = 0, named = 0, refused = 0;
        var differences = new List<string>();
        foreach (var row in OracleData.ReadRows("emboss_merger_real_oracle.jsonl"))
        {
            string a = row.GetProperty("seq1").GetString()!, b = row.GetProperty("seq2").GetString()!;
            var m = row.GetProperty("matrix");
            string? matrix = m.ValueKind == JsonValueKind.Null ? null : m.GetString();
            double open = row.GetProperty("gapOpen").GetDouble(), extend = row.GetProperty("gapExtend").GetDouble();
            rows++;
            if (row.GetProperty("merged").ValueKind == JsonValueKind.Null)
            {
                refused++;
                Assert.Throws<ArgumentException>(() => MergeSequences(a, b, open, extend, matrix: matrix), row.GetProperty("name").GetString()!);
                continue;
            }

            string expected = row.GetProperty("merged").GetString()!;
            string got = MergeSequences(a, b, open, extend, matrix: matrix);
            if (!string.Equals(got, expected, StringComparison.OrdinalIgnoreCase))
                differences.Add($"{row.GetProperty("name").GetString()} {row.GetProperty("matrixUsed").GetString()} {open}/{extend} {a} {b}: {got} != {expected}");
            if (row.GetProperty("matrixUsed").GetString() != "EDNAFULL") protein++;
            if (matrix is not null) named++;
        }

        Assert.That(differences, Is.Empty, string.Join("\n", differences.Take(10)));
        Assert.That(rows, Is.GreaterThanOrEqualTo(700));
        Assert.That(protein, Is.GreaterThan(300));
        Assert.That(named, Is.GreaterThan(150));
    }

    [Test]
    public void ProteinMatrices_AreTheEmbossFiles_UnlabelledSymbolsScoreZero()
    {
        Assert.That(EmbossSubstitutionMatrices.ProteinNames, Has.Count.EqualTo(66));
        Assert.That(EmbossSubstitutionMatrices.Get("eblosum62")('W', 'W'), Is.EqualTo(11));
        Assert.That(EmbossSubstitutionMatrices.Get("EBLOSUM62")('J', 'J'), Is.EqualTo(0));
        Assert.That(EmbossSubstitutionMatrices.Get("EPAM250")('A', 'R'), Is.EqualTo(-2));
        Assert.That(EmbossSubstitutionMatrices.Get("EPAM250")('U', 'U'), Is.EqualTo(0));
        Assert.That(EmbossSubstitutionMatrices.Get("EBLOSUMN")('A', 'A'), Is.EqualTo(6));
        // Every protein matrix is symmetric over its 24 labels.
        foreach (string name in EmbossSubstitutionMatrices.ProteinNames)
        {
            var score = EmbossSubstitutionMatrices.Get(name);
            Assert.That(ProteinAligner.Labels.All(x => ProteinAligner.Labels.All(y => score(x, y) == score(y, x))), Is.True, name);
        }
    }

    [Test]
    public void DefaultMatrix_FollowsTheTypeOfTheFirstSequence()
    {
        // merger 6.6.0: protein MKVLACGT + ACGTWWW uses EBLOSUM62; gaps are stripped and a nucleotide X is N.
        Assert.That(MergeSequences("MKVLACGT", "ACGTWWW"), Is.EqualTo("MKVLACGTWWW"));
        Assert.That(MergeSequences("ACGT-ACGT", "ACGTTT"), Is.EqualTo("ACGTACGTTT"));
        Assert.That(MergeSequences("ACGTXACGT", "ACGTTT"), Is.EqualTo("ACGTNACGTTT"));
        Assert.Throws<ArgumentException>(() => MergeSequences("ACGTACGT", "ACGEFLT"));
        Assert.Throws<ArgumentException>(() => MergeSequences("ACGTACGT", "ACGEFLT", matrix: "EBLOSUM62"));
        Assert.That(MergeSequences("MKVLACGT", "ACGTWWW", matrix: "EDNAFULL"), Is.EqualTo("MKVLACGTWWW"));
    }
}
